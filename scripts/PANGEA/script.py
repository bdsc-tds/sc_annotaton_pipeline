import argparse
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

#######################################
#               Settings              #
#######################################

parser = argparse.ArgumentParser()
parser.add_argument("--inputs", nargs="+", required=True,
                    help="RDS, counts HDF5 plus metadata Parquet, or all three (RDS takes priority)")
parser.add_argument("--outputs", nargs=5, required=True,
                    metavar=("RDS", "REPORT", "UMAP", "COUNTS", "METADATA"))
parser.add_argument("--threads", type=int, required=True)
parser.add_argument("--seed", type=int, default=123)
parser.add_argument("--target-level", type=int, choices=(1, 2), default=2)
parser.add_argument("--majority-voting", choices=("true", "false"), default="true")
parser.add_argument("--use-gpu", choices=("true", "false"), default="false")
args = parser.parse_args()

rds_input = args.inputs[0] if len(args.inputs) in (1, 3) else ""

seed = args.seed
target_level = args.target_level
majority_voting = args.majority_voting == "true"
label_key = "majority_voting" if majority_voting else "predicted_labels"
rds_out, report_out, umap_out, counts_out, metadata_out = map(Path, args.outputs)

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[name] = str(args.threads)

#######################################
#          Execution logging          #
#######################################

Path("logs").mkdir(exist_ok=True)
log_file = open("logs/PANGEA.log", "w", buffering=1)
stdout, stderr = sys.stdout, sys.stderr
sys.stdout = sys.stderr = log_file

#######################################
#               Packages              #
#######################################

import anndata as ad
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.io import mmread, mmwrite
from pangeapy import CellAnnotator

np.random.seed(seed)
sc.settings.n_jobs = args.threads

#######################################
#             GPU or CPU              #
#######################################

use_gpu = False
if args.use_gpu == "true" and majority_voting:
    try:
        import cupy as cp
        import rapids_singlecell
        if cp.cuda.runtime.getDeviceCount() > 0:
            cp.zeros(1).sum().item()  # Verify that CUDA can actually run.
            use_gpu = True
        else:
            print("No CUDA GPU available; using CPU", flush=True)
    except Exception as error:
        print(f"GPU unavailable ({error}); using CPU", flush=True)
print("Using GPU for majority-voting clustering" if use_gpu else "Using CPU", flush=True)

# Seurat I/O runs in R; annotation and plotting run in Python.
def run_r(code, *paths):
    subprocess.run(["Rscript", "--vanilla", "-e", code, *map(str, paths)],
                   stdout=log_file, stderr=subprocess.STDOUT, check=True)

for path in args.outputs:
    Path(path).parent.mkdir(parents=True, exist_ok=True)

with tempfile.TemporaryDirectory(prefix="pangea-") as tmp:
    work = Path(tmp)

    #######################################
    #                Input                #
    #######################################

    if rds_input:
        run_r("""
        suppressPackageStartupMessages({library(Seurat); library(Matrix); library(arrow)})
        a <- commandArgs(TRUE)
        obj <- readRDS(a[1])
        counts <- LayerData(obj, assay = "RNA", layer = "counts")
        metadata <- obj[[]]
        metadata$cellid <- rownames(metadata)
        write_parquet(metadata, file.path(a[2], "metadata.parquet"))
        writeMM(counts, file.path(a[2], "counts.mtx"))
        writeLines(rownames(counts), file.path(a[2], "genes.txt"))
        if ("umap" %in% Reductions(obj)) {
          umap <- Embeddings(obj, "umap")[colnames(obj), 1:2]
          write.table(umap, file.path(a[2], "umap.tsv"), sep="\t", quote=FALSE,
                      row.names=FALSE, col.names=FALSE)
        }
        """, rds_input, work)

        raw_counts = mmread(work / "counts.mtx").T.tocsr()
        genes = (work / "genes.txt").read_text().splitlines()
        metadata = pd.read_parquet(work / "metadata.parquet").set_index("cellid", drop=False)
    else:
        counts = sc.read_10x_h5(args.inputs[0])
        raw_counts = counts.X.tocsr()
        genes = counts.var_names.tolist()
        metadata = pd.read_parquet(args.inputs[1])
        if "cellid" not in metadata:
            metadata["cellid"] = metadata["cell_id"]
        metadata = metadata.set_index("cellid", drop=False).loc[counts.obs_names]

    data = ad.AnnData(raw_counts.astype(np.float32), obs=metadata,
                      var=pd.DataFrame(index=genes))

    #######################################
    #          PANGEA annotation          #
    #######################################

    # PANGEA expects log1p expression normalized to 10,000 counts per cell
    sc.pp.normalize_total(data, target_sum=1e4)
    sc.pp.log1p(data)
    print(f"Annotating all {data.n_obs} cells together", flush=True)
    annotator = CellAnnotator(model_savedir="resources/pangea")
    for gpu in ([True, False] if use_gpu else [False]):
        try:
            np.random.seed(seed)
            predictions = annotator.annotate(
                data, target_level=target_level, majority_voting=majority_voting, anno_key=label_key,
                n_cutoff=50, score_cut=0.5, force_l2=False, sample_key=None,
                celltypist_kwargs={"use_GPU": gpu},
            )
            break
        except Exception as error:
            if not gpu:
                raise
            print(f"GPU annotation failed ({error}); retrying on CPU", flush=True)
    predictions = predictions.loc[data.obs_names]
    predictions["Sample"] = "combined"
    for column in predictions:
        data.obs[f"PANGEA_{column}"] = predictions[column]
    for level in range(1, target_level+1):
        labels = predictions.get(f"Level{level}|{label_key}",
                                 pd.Series("Unassigned", index=data.obs_names))
        data.obs[f"PANGEA_L{level}"] = labels.astype("string").fillna("Unassigned")
    data.obs["label"] = data.obs["PANGEA_L1"]
    data.obs["confidence"] = predictions["Level1|conf_score"]


    #######################################
    #                 UMAP                #
    #######################################

    # Reuse input UMAP coordinates, or compute them on variable genes.
    if (work / "umap.tsv").exists():
        data.obsm["X_umap"] = np.loadtxt(work / "umap.tsv")
    elif {"UMAP_1", "UMAP_2"}.issubset(metadata.columns):
        data.obsm["X_umap"] = metadata[["UMAP_1", "UMAP_2"]].to_numpy()
    else:
        sc.pp.highly_variable_genes(data, n_top_genes=min(2000, data.n_vars))
        reduced = data[:, data.var.highly_variable].copy()
        sc.pp.pca(reduced, n_comps=min(30, reduced.n_obs-1, reduced.n_vars-1), random_state=seed)
        sc.pp.neighbors(reduced, n_neighbors=min(15, reduced.n_obs-1), random_state=seed)
        sc.tl.umap(reduced, random_state=seed)
        data.obsm["X_umap"] = reduced.obsm["X_umap"]
    data.obs[["UMAP_1", "UMAP_2"]] = data.obsm["X_umap"]


    #######################################
    #             UMAP legends            #
    #######################################

    keys = [f"PANGEA_L{i}" for i in range(1, target_level+1)]
    palettes = {}
    for key in keys:
        data.obs[key] = data.obs[key].astype("category")
        palettes[key] = {label: sc.pl.palettes.default_102[i % 102]
                         for i, label in enumerate(data.obs[key].cat.categories)}
        if "Unassigned" in palettes[key]:
            palettes[key]["Unassigned"] = "#999999"
    columns = [1] + ([max(1, math.ceil(len(palettes["PANGEA_L2"]) / 28))] if target_level == 2 else [])
    rows = max(math.ceil(len(palettes[key]) / n) for key, n in zip(keys, columns))
    fig = plt.figure(figsize=(22 if target_level == 2 else 10, max(7, .25 * rows)))
    widths = [6, 3] + ([6, max(4, 3*columns[1])] if target_level == 2 else [])
    grid = fig.add_gridspec(1, 2*target_level, width_ratios=widths, wspace=.15)
    for i, (key, ncols) in enumerate(zip(keys, columns)):
        ax, legend = fig.add_subplot(grid[2*i]), fig.add_subplot(grid[2*i+1])
        legend.axis("off")
        sc.pl.umap(data, color=key, palette=palettes[key], ax=ax, size=5,
                   legend_loc=None, title=f"PANGEA level {i+1}", frameon=False, show=False)
        counts = data.obs[key].value_counts()
        handles = [Line2D([], [], marker="o", linestyle="", markersize=6,
                          color=color, label=f"{label} ({int(counts[label])})")
                   for label, color in palettes[key].items()]
        legend.legend(handles=handles, loc="center left", frameon=False, fontsize=9,
                      handletextpad=.4, labelspacing=.7, ncol=ncols, columnspacing=1)

    #######################################
    #             Save outputs            #
    #######################################

    data.obs.to_parquet(report_out, index=False)
    data.obs.to_parquet(metadata_out, index=False)
    fig.savefig(umap_out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    # Export unchanged raw counts as 10x-compatible HDF5.
    matrix = raw_counts.T.tocsc()
    with h5py.File(counts_out, "w") as file:
        group = file.create_group("matrix")
        for key, value in {"data": matrix.data, "indices": matrix.indices,
                           "indptr": matrix.indptr, "shape": matrix.shape}.items():
            group.create_dataset(key, data=value, compression="gzip")
        group.create_dataset("barcodes", data=np.asarray(data.obs_names, dtype="S"))
        features = group.create_group("features")
        for key, value in {"id": genes, "name": genes,
                           "feature_type": ["Gene Expression"] * len(genes),
                           "genome": [""] * len(genes)}.items():
            features.create_dataset(key, data=np.asarray(value, dtype="S"))

    if not rds_input:
        mmwrite(work / "counts.mtx", raw_counts.T)
        (work / "genes.txt").write_text("\n".join(genes) + "\n")

    run_r("""
    suppressPackageStartupMessages({library(Seurat); library(Matrix); library(arrow)})
    a <- commandArgs(TRUE)
    metadata <- as.data.frame(read_parquet(a[2]))
    rownames(metadata) <- metadata$cellid
    if (nzchar(a[1])) {
      obj <- readRDS(a[1])
      obj <- subset(obj, cells=metadata$cellid)
    } else {
      counts <- as(readMM(file.path(a[4], "counts.mtx")), "CsparseMatrix")
      rownames(counts) <- readLines(file.path(a[4], "genes.txt"))
      colnames(counts) <- metadata$cellid
      obj <- CreateSeuratObject(counts=counts, meta.data=metadata,
                                min.cells=0, min.features=0)
    }
    metadata <- metadata[colnames(obj), , drop=FALSE]
    obj <- AddMetaData(obj, metadata)
    umap <- as.matrix(metadata[, c("UMAP_1", "UMAP_2")])
    obj[["umap"]] <- CreateDimReducObject(embeddings=umap, key="UMAP_", assay="RNA")
    saveRDS(obj, a[3])
    """, rds_input, report_out, rds_out, work)

sys.stdout, sys.stderr = stdout, stderr
log_file.close()
