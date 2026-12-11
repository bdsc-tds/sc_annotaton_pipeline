# scATOMIC Snakemake pipeline

Annotate cells in a Seurat object with scATOMIC, 
export a per-cell results table, 
& generate a UMAP colored by the final labels

## Project structure

```text
.
├── Snakefile
├── config.yaml
├── scripts/
│   └── analysis.R
├── data/
│   └── seurat.rds    
├── logs/
│   └── scATOMIC.log
└── results/
    ├── seurat_scATOMIC.rds
    ├── scATOMIC_cell_results.parquet
    └── scATOMIC_umap.png
```

## Input

The example `data/seurat.rds` path is tissue-neutral. 
The folder and filename can be changed; use the actual file path in the `input.rds` field of `run_scATOMIC` in `Snakefile`. 
The current workflow may point to a dataset-specific subfolder.

The input is an RDS containing a Seurat object with:

- An `RNA` assay containing raw gene-by-cell counts in a single `counts` layer.
- Unique cell IDs.
- A metadata column identifying samples, configured through `sample_column`.
- Gene identifiers appropriate for scATOMIC's human reference, normally human gene symbols.

The input path is defined in the `run_scATOMIC` rule in `Snakefile`. 
Change it there when using a different input file.

## Linux server setup

Run commands in a Bash shell from the project root on the Linux server. 
Load your site's R module or activate its R environment first, if required. 
Both `R` and `Rscript` must resolve to the same R installation.

```bash
cd /path/to/scatomic-pipeline
command -v R Rscript uv
Rscript --version
```

Install `uv` using your server's supported installation method if it is unavailable. 
Recreate the Python environments on Linux; do not copy `.venv` or `.venv-magic` from another machine.

Source installation of R packages may require C/C++ and Fortran compilers, `make`, and development libraries for curl, OpenSSL, XML and graphics/font support. 
Use the server's supported software stack or ask its administrator to provide missing system dependencies.

### R user library

Use a writable library specific to the active R major/minor version. 
Run this before installing packages and before executing the workflow:

```bash
export R_LIBS_USER="$HOME/R/library/$(Rscript --vanilla -e 'cat(paste(R.version$major, strsplit(R.version$minor, ".", fixed = TRUE)[[1]][1], sep = "."))')"
mkdir -p "$R_LIBS_USER"
```

Reapply these environment variables in each new shell or batch job. 
Existing site-managed R libraries can be used instead if they already provide the required packages.

### Python environments

The current setup uses Python 3.13 for Snakemake and a separate Python 3.11 environment for MAGIC. 
With `uv` installed:

```bash
uv venv --python 3.13 .venv
uv pip install --python .venv/bin/python snakemake

uv venv --python 3.11 .venv-magic
uv pip install --python .venv-magic/bin/python "numpy<2" magic-impute
```

If these environments already exist and contain the required packages, skip this step.

### R packages

Start the same R installation used by `Rscript`:

```bash
R --vanilla
```

Run the following inside R. Stop and resolve any installation error before continuing.

```r
options(
  repos = c(CRAN = "https://cloud.r-project.org"),
  timeout = 1200
)

install.packages(c("remotes", "Seurat", "Matrix", "reticulate", "ggplot2", "arrow"))

# Archived packages needed by the current scATOMIC dependency chain.
remotes::install_version("Rmagic", version = "2.0.3", upgrade = "never")
remotes::install_version("tmcn", version = "0.2-13", upgrade = "never")
remotes::install_version("do", version = "2.0.0.1", upgrade = "never")
remotes::install_version("set", version = "1.2", upgrade = "never")

remotes::install_github("inofechm/cutoff.scATOMIC", upgrade = "never")
remotes::install_github("abelson-lab/scATOMIC", upgrade = "never")

sapply(
  c("Seurat", "Matrix", "reticulate", "ggplot2", "arrow", "scATOMIC", "Rmagic"),
  requireNamespace,
  quietly = TRUE
)
```

All package checks should return `TRUE`. 
If source compilation fails, inspect the first error for missing compilers or system development libraries.

## Configuration

Edit `config.yaml`:

```yaml
scATOMIC:
  cores: 4
  seed: 123
  use_cnvs: false
  known_cancer_type: "Breast Cancer Cell"
  analysis_mode: "per_sample"
  sample_column: "orig.ident"
  samples: ["CID3941"]
```

| Setting | Meaning |
| --- | --- |
| `cores` | Threads requested by the scATOMIC rule; the command-line core limit may reduce this. |
| `seed` | Random seed used for annotation and dimensional reduction. |
| `use_cnvs` | Enable CNV inference during summarization with `true`; disable with `false`. |
| `known_cancer_type` | Optional label used to replace cancer-related predictions. Use unquoted `null` when unknown. This setting does not train a new classifier. |
| `sample_column` | Seurat metadata column used to identify samples. |
| `analysis_mode` | `"per_sample"` (default): classify each selected sample separately; `"combined"`: classify all selected cells together. |
| `samples` | List of sample IDs to keep, or the string `"all"`. |

```yaml
# One sample
samples: ["CID3941"]

# Multiple samples
samples: ["CID3941", "CID4461"]

# All samples
samples: "all"
```

These entries belong inside the `scATOMIC` section, with the same indentation as `cores`.

**Sample selection and classification mode are independent.** 

`samples: "all"` discovers all sample IDs in `sample_column`; 
a list selects specific samples.

```yaml
# Classify every sample separately, then combine results.
samples: "all"
analysis_mode: "per_sample"
```

```yaml
# Classify all selected cells in a single scATOMIC call.
samples: ["CID3941", "CID4461"]
analysis_mode: "combined"
```

Both settings belong inside `scATOMIC`. 
In `per_sample` mode, one Snakemake job loops over samples sequentially. 
Each sample gets its own `run_scATOMIC()` and `create_summary_matrix()` calls using the configured threads. 
Results are combined by cell ID into one annotated Seurat object and one Parquet, followed by one joint UMAP with legend counts across the selected cells.

The authors recommend individual patient/biopsy classification because combining patients can affect cancer scoring and confidence. 
Use `combined` when intentional. Sample selection is checked before classification; unsupported modes, missing/empty selected sample IDs, and requested IDs absent from the input stop the analysis.

Output filenames remain fixed; a later run with different selections or mode can replace them. 
Copy outputs to another location if you need to retain both analyses.

## Run

From the project root, load the same R environment used for installation and set the environment variables:

```bash
export R_LIBS_USER="$HOME/R/library/$(Rscript --vanilla -e 'cat(paste(R.version$major, strsplit(R.version$minor, ".", fixed = TRUE)[[1]][1], sep = "."))')"
export RETICULATE_PYTHON="$PWD/.venv-magic/bin/python"
mkdir -p "$R_LIBS_USER" results logs
```

If packages were installed into a different library, use that path for `R_LIBS_USER`. 
Snakemake starts R with `--vanilla`, so settings defined only in an R startup file may not be applied.

Check that the selected R and Python environments work:

```bash
Rscript --vanilla -e 'library(scATOMIC); library(reticulate); py_config(); stopifnot(Rmagic::pymagic_is_available())'
```

Preview the workflow without running analysis:

```bash
.venv/bin/snakemake --dry-run --cores 4 --scheduler greedy
```

Run:

```bash
.venv/bin/snakemake --cores 4 --scheduler greedy
```

`--cores 4` limits the entire workflow to four cores; the rule's configured thread request may be reduced to this limit. 
The greedy scheduler selects jobs without the CBC solver and does not change scATOMIC's predictions.

### Running on a cluster

The commands above execute locally on the machine where Snakemake is started. 
On a shared cluster, run them inside an allocated compute job using your site's scheduler. 
Match `--cores` and `config.yaml` to the CPUs allocated to that job, and request enough RAM for the input object and scATOMIC. 
This repository does not currently provide a Slurm profile or submission script.

Set `R_LIBS_USER` and `RETICULATE_PYTHON` inside the batch job, load the same R environment, and change to the project root before running Snakemake. 
Package installation should be completed beforehand if compute nodes have no internet access.

## Analysis

The script:

1. Loads the Seurat object and selects configured samples.
2. Extracts raw RNA counts and applies the Rmagic/Seurat compatibility patch.
3. Calls `run_scATOMIC()` followed by `create_summary_matrix()` separately for each sample in `per_sample` mode, or once for all selected cells in `combined` mode. 
Then combines the results.
4. Matches predictions to the original cells by cell ID.
5. Builds the per-cell report.
6. Reuses an existing `umap` reduction, or computes normalization, variable features, scaling, PCA and UMAP when absent.
7. Saves the annotated Seurat object, Parquet and plot.

## Outputs

| File | Contents |
| --- | --- |
| `results/seurat_scATOMIC.rds` | Selected cells, original object content, final labels in `scATOMIC_label`, display labels with counts in `scATOMIC`, and UMAP coordinates. |
| `results/scATOMIC_cell_results.parquet` | One row per cell, aligned to the saved object's cell order. |
| `results/scATOMIC_umap.png` | Axis-free UMAP using the polychrome palette, with cell counts in a single-column legend; 9 × 7 inches at 300 dpi. |
| `logs/scATOMIC.log` | R output, messages, warnings and errors from the latest run. Overwritten on rerun. |

Parquet fields:

- `cellid`, `sample`, `confidence`, `label`.
- `layer_1` through `layer_6`.
- `median_score_layer_1` through `median_score_layer_6`.
- `CNV_status` when CNV inference is enabled and scATOMIC returns that column.

Confidence is a classification flag, not a numerical probability. 
Median scores summarize classification groups; they are not calibrated per-cell probabilities. 
Some confidence values can be unavailable. 
The report accesses scATOMIC columns directly, so a missing column may be omitted or cause an error.

The raw `predictions` object is currently kept only during execution and is not saved. 
The per-cell Parquet replaces the former cell-count report.

## Logs and reruns

Watch R progress from another terminal:

```bash
tail -f logs/scATOMIC.log
```

Press Ctrl+C to stop watching the log; this does not stop the workflow running in another terminal.

All three outputs belong to one rule. 
Changing its script/configuration or removing an output can rerun classification, including for plot-only edits. 
The workflow uses fixed output names and replaces them on rerun.

## Troubleshooting

- **Missing R package:** check the installation with `Rscript --vanilla`, using the same `R_LIBS_USER` as the workflow.
- **MAGIC unavailable:** verify `RETICULATE_PYTHON` points to `.venv-magic/bin/python` and that `magic-impute` is installed there. Restart an interactive R session before switching its initialized Python interpreter.
- **Defunct `slot` argument:** the script patches Rmagic's internal Seurat method to use `layer`; retain that block for the current package combination.
- **Multiple count layers:** select or join the appropriate layers before using this pipeline. The current script expects a single raw-count layer.
- **Unknown sample ID:** check `table(seuratObj[[]][["orig.ident"]])` in R, using your configured metadata column name.
- **No terminal progress:** R output is redirected to `logs/scATOMIC.log`; inspect that file.

## References

- [scATOMIC documentation and source](https://github.com/abelson-lab/scATOMIC)
- [scATOMIC publication](https://doi.org/10.1038/s41467-023-37353-8)
- [Snakemake documentation](https://snakemake.readthedocs.io/)

Read the per-cell report in R with:

```r
report <- arrow::read_parquet("results/scATOMIC_cell_results.parquet")
```
