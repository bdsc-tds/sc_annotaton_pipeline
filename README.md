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
install.packages(c("remotes", "Seurat", "Matrix", "reticulate", "ggplot2", "arrow", "hdf5r"))

# Archived dependencies required by scATOMIC.
remotes::install_version("Rmagic", version = "2.0.3", upgrade = "never")
remotes::install_version("tmcn", version = "0.2-13", upgrade = "never")
remotes::install_version("do", version = "2.0.0.1", upgrade = "never")
remotes::install_version("set", version = "1.2", upgrade = "never")
remotes::install_github("inofechm/cutoff.scATOMIC", upgrade = "never")
remotes::install_github("abelson-lab/scATOMIC", upgrade = "never")
```

## Inputs

The default input is `data/lung_breast/seurat.rds`, a Seurat object containing:

- Raw counts in the RNA assay's `counts` layer, with human gene symbols.
- Cell metadata; sample IDs are in `sample_id_old`.

Both methods also accept a 10x-compatible `counts.h5` plus `metadata.parquet`.
Metadata must have a `cellid` or `cell_id` column matching the HDF5 barcodes; rows are aligned
by cell ID. For scATOMIC, metadata must also contain the configured sample
column (`sample_id_old` in this dataset). Set `DATA_DIR` in `Snakefile`.
Both rules automatically detect the available input formats:

- `seurat.rds` only: use RDS.
- `counts.h5` and `metadata.parquet` only: use the pair.
- Both formats present: use RDS.

A counts/metadata pair must contain both files. Supply at least one complete
input format. Missing files from the unused format do not block the workflow.

Both input formats produce the same method-specific outputs. scATOMIC requires
the R package `hdf5r` to read HDF5 input. PANGEA temporary conversions are deleted
after the run. PANGEA groups its annotated RDS and Python-friendly counts/metadata
in `results/PANGEA/outputObjs/`; the report and UMAP stay in `results/PANGEA/`.

Change `DATA_DIR` and output paths in `Snakefile` and method settings in `config.yaml`.
PANGEA settings are `cores`, `seed`, `target_level` (1 or 2),
`majority_voting`, and `use_gpu`.
scATOMIC uses `samples: "all"` and classifies every `sample_id_old` separately.
`known_cancer_type: null` avoids forcing one cancer-type label across the
mixed lung and breast dataset.
PANGEA always annotates all input cells together without sample filtering.

## Outputs

| File | Contents |
| --- | --- |
| `results/scATOMIC/outputObjs/seurat_scATOMIC.rds` | Annotated Seurat object. |
| `results/scATOMIC/scATOMIC_cell_results.parquet` | Per-cell predictions and scores. |
| `results/scATOMIC/scATOMIC_umap.png` | UMAP with cell-type counts in the legend. |
| `results/PANGEA/outputObjs/seurat_PANGEA.rds` | Annotated Seurat object with predictions up to `target_level`. |
| `results/PANGEA/PANGEA_cell_results.parquet` | Original metadata, predictions, scores and UMAP coordinates. |
| `results/PANGEA/PANGEA_umap.png` | UMAPs up to `target_level`, with `celltype (n)` legends and no axes. |
| `logs/scATOMIC.log` | scATOMIC execution log. |
| `results/PANGEA/outputObjs/counts_pangea.h5` | Raw counts in 10x-compatible HDF5. |
| `results/PANGEA/outputObjs/metadata_PANGEA.parquet` | Original metadata, PANGEA predictions and UMAP coordinates, aligned to the counts. |
| `logs/PANGEA.log` | PANGEA execution log. |
| `results/all/outputObJ/` | Combined Seurat RDS, raw counts HDF5 and metadata with both methods’ annotations. |
| `results/all/cell_results/` | Combined per-cell table and method reports, with optional detail fields. |
| `results/all/umaps/` | scATOMIC and PANGEA level-1/level-2 plots on the same UMAP coordinates. |
| `logs/all.log` | Combined-output execution log. |

scATOMIC alone exports an RDS, report and UMAP; it does not currently export
a separate counts/metadata pair. PANGEA and the combined workflow export both
Seurat and Python-friendly objects.

### Combined metadata columns

With both detail options set to `false`, the combined metadata contains the
following columns plus the original input metadata:

| Column | Meaning |
| --- | --- |
| `cellid` | Cell ID, aligned to the counts. |
| `UMAP_1`, `UMAP_2` | UMAP coordinates, when present in the source metadata. |
| `PANGEA_L1` | Final broad cell type (level 1). |
| `PANGEA_L2` | Final subtype (level 2); `Unassigned` for cells without an assignment, or missing when only level 1 was run. |
| `scATOMIC` | Final scATOMIC cell type. |
| `scATOMIC_CNV` | CNV status, when CNV analysis produces it. |
| `scATOMIC_annotated` | Present only when scATOMIC covers a subset; `false` means the cell was not processed. |

Original input metadata is retained, except the generic `label` and `confidence`
fields replaced by explicit method columns. Input `Level1`/`Level2` columns are
not PANGEA predictions.
In `config.yaml`, choose whether to include intermediate predictions and scores:

```yaml
combined:
  include_pangea_details: false
  include_scatomic_details: false
```

These switches affect the combined Seurat object, metadata and reports under
`results/all`. Final labels stay available; confidence fields follow the corresponding detail switch.
Duplicate PANGEA labels (`PANGEA_label`, `label`) and `scATOMIC_sample` are omitted. Original
method outputs under `results/PANGEA` and `results/scATOMIC` retain full details.

#### Optional detail columns

These columns are excluded when their detail option is `false`:

| Config option set to `true` | Additional confidence column |
| --- | --- |
| `include_pangea_details` | `PANGEA_confidence`: level-1 prediction confidence score. |
| `include_scatomic_details` | `scATOMIC_confidence`: confidence category. |

With PANGEA details enabled, `PANGEA_Level1|…` and `PANGEA_Level2|…` identify
the classifier level: `predicted_labels` is the individual prediction,
`over_clustering` the cluster ID, `majority_voting` the cluster-refined label,
`conf_score` the prediction confidence, and `cert_score` the certainty score.
`PANGEA_PG_annotations` and `PANGEA_PG_combined_score` contain the hierarchical
annotation and combined score. Available fields depend on the method settings.
With scATOMIC details enabled, `scATOMIC_layer_1` through `scATOMIC_layer_6`
contain successive classifier-layer predictions; `scATOMIC_median_score_layer_N`
is the corresponding layer score. The scATOMIC report under `results/all/cell_results/` uses the source report
names: `label`, `confidence`, `CNV_status`, `layer_N` and
`median_score_layer_N`; confidence and layer fields follow the detail switch. Scores from the two methods are not directly comparable.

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
With `majority_voting: false`, `use_gpu` has no effect.
GPU mode requires an NVIDIA CUDA GPU, CuPy and a compatible rapids-singlecell
installation. On a cluster, request a GPU through your scheduler. Prediction
and the separate UMAP calculation still use CPU.

PANGEA uses CellTypist to apply pretrained PANGEA reference models to new data;
it does not train models on your dataset. It runs a broad level-1 classifier,
then relevant level-2 subtype classifiers. With `majority_voting: true`, it also
clusters your cells to refine predictions.

A complete run can therefore take longer than a single XGBoost prediction.
Runtime also includes Seurat conversion, UMAP calculation when coordinates are
absent, plotting, and saving the annotated Seurat object, report and counts/metadata exports.
Set `majority_voting: false` to skip clustering-based refinement, or
`target_level: 1` to skip subtype prediction. These options change the analysis,
so compare equivalent settings when measuring prediction speed.

### Both methods and combined outputs

```bash
export RETICULATE_PYTHON="$PWD/.venv-magic/bin/python"
.venv/bin/python -m snakemake run_all --cores 4 --scheduler greedy
```

`run_all` runs scATOMIC and PANGEA from `DATA_DIR`, then `combine_results`
joins their annotations. No separate method runs are required beforehand.
Choose `run_scATOMIC` for scATOMIC alone, `run_PANGEA` for PANGEA alone, or
`run_all` for both methods plus combined outputs.

Snakemake reuses up-to-date results. To run **every step from the beginning**,
add `--forceall` (`-F`):

```bash
export RETICULATE_PYTHON="$PWD/.venv-magic/bin/python"
.venv/bin/python -m snakemake run_all -F --cores 4 --scheduler greedy
```

Add `--dry-run` to preview a run. `-f` forces only the requested rule;
`-F` forces its upstream method rules too.

The combined object retains all PANGEA cells. scATOMIC labels are matched by
cell ID and remain missing for cells outside its configured sample selection.
`scATOMIC_annotated` is included only for partial coverage, identifying which
cells scATOMIC processed. It is omitted when all cells were processed. Python
metadata contains the same annotations as the Seurat object; counts follow its
cell order.

### Workflow diagram (optional)

Install Graphviz (`brew install graphviz` on macOS), then run:

```bash
.venv/bin/python -m snakemake run_all --rulegraph | dot -Tsvg > pipeline.svg
```

Open `pipeline.svg` in a browser. Generating this diagram does not run the analysis.
