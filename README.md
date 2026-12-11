# Cell annotation pipeline

## Installation

Requires R, Rscript and uv. Run commands from the repository root.

### Python

```bash
uv venv --python 3.13 .venv
uv pip install --python .venv/bin/python snakemake

uv venv --python 3.11 .venv-magic
uv pip install --python .venv-magic/bin/python "numpy<2" magic-impute

uv venv --python 3.11 .venv-pangea
uv pip install --python .venv-pangea/bin/python \
  git+https://github.com/srkim727/pangeapy.git \
  scanpy anndata h5py pyarrow matplotlib leidenalg igraph
```

### R

Run in R, using the same installation as `Rscript`:

```r
options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 1200)
install.packages(c("remotes", "Seurat", "Matrix", "reticulate", "ggplot2", "arrow"))

# Archived dependencies required by scATOMIC.
remotes::install_version("Rmagic", version = "2.0.3", upgrade = "never")
remotes::install_version("tmcn", version = "0.2-13", upgrade = "never")
remotes::install_version("do", version = "2.0.0.1", upgrade = "never")
remotes::install_version("set", version = "1.2", upgrade = "never")
remotes::install_github("inofechm/cutoff.scATOMIC", upgrade = "never")
remotes::install_github("abelson-lab/scATOMIC", upgrade = "never")
```

## Inputs

The default input is `data/external_breast/seurat.rds`, a Seurat object containing:

- Raw counts in the RNA assay's `counts` layer, with human gene symbols.
- Cell metadata; scATOMIC uses `orig.ident` for sample IDs.

PANGEA also accepts a 10x-compatible `counts.h5` plus `metadata.parquet`.
Metadata must have a `cellid` column matching the HDF5 barcodes; rows are aligned
by cell ID. Set its `input.data` in `Snakefile` to either:

```python
data=["data/external_breast/seurat.rds"],
# or
data=["data/counts.h5", "data/metadata.parquet"],
```

Both input formats produce the Seurat object and the counts/metadata exports.
scATOMIC uses Seurat RDS input.

Change input/output paths in `Snakefile` and method settings in `config.yaml`.
PANGEA settings are `cores`, `seed`, `target_level` (1 or 2),
`majority_voting`, and `use_gpu`. Other settings remain fixed in its script.
Currently scATOMIC processes `CID3941` and `CID4461` separately;
PANGEA processes all cells together.

## Outputs

| File | Contents |
| --- | --- |
| `results/scATOMIC/seurat_scATOMIC.rds` | Annotated Seurat object. |
| `results/scATOMIC/scATOMIC_cell_results.parquet` | Per-cell predictions and scores. |
| `results/scATOMIC/scATOMIC_umap.png` | UMAP with cell-type counts in the legend. |
| `results/PANGEA/seurat_PANGEA.rds` | Annotated Seurat object with level-1 and level-2 predictions. |
| `results/PANGEA/PANGEA_cell_results.parquet` | Original metadata, predictions, scores and UMAP coordinates. |
| `results/PANGEA/PANGEA_umap.png` | Level-1 and level-2 UMAPs with `celltype (n)` legends and no axes. |
| `results/PANGEA/pyObj/counts_pangea.h5` | Raw counts in 10x-compatible HDF5. |
| `results/PANGEA/pyObj/metadata_PANGEA.parquet` | Cell metadata aligned to the exported counts. |
| `logs/scATOMIC.log` | scATOMIC execution log. |
| `logs/PANGEA.log` | PANGEA execution log. |

## Run

Run from the repository root. If needed, set `R_LIBS_USER` to the R library
where the packages were installed.

### scATOMIC

```bash
export RETICULATE_PYTHON="$PWD/.venv-magic/bin/python"
.venv/bin/python -m snakemake run_scATOMIC --cores 4 --scheduler greedy
```

### PANGEA

```bash
.venv/bin/python -m snakemake run_PANGEA --cores 4 --scheduler greedy
```

PANGEA downloads reference models to `resources/pangea` on first use.
With `use_gpu: true`, it attempts GPU clustering for majority voting and falls
back to CPU if unavailable or GPU annotation fails. `false` uses CPU.
GPU mode requires an NVIDIA CUDA GPU, CuPy and a compatible rapids-singlecell
installation. On a cluster, request a GPU through your scheduler. Prediction
and the separate UMAP calculation still use CPU.

PANGEA uses CellTypist to apply pretrained PANGEA reference models to new data;
it does not train models on your dataset. It runs a broad level-1 classifier,
then relevant level-2 subtype classifiers. With `majority_voting: true`, it also
clusters your cells to refine predictions.

A complete run can therefore take longer than a single XGBoost prediction.
Runtime also includes Seurat conversion, UMAP calculation when coordinates are
absent, plotting, and saving the large object and counts/metadata exports.
Set `majority_voting: false` to skip clustering-based refinement, or
`target_level: 1` to skip subtype prediction. These options change the analysis,
so compare equivalent settings when measuring prediction speed.

Run both methods:

```bash
export RETICULATE_PYTHON="$PWD/.venv-magic/bin/python"
.venv/bin/python -m snakemake run_scATOMIC run_PANGEA --cores 4 --scheduler greedy
```

Add `--dry-run` to preview a run.
