# Settings from config.yaml through Snakemake.
seed <- snakemake@params[["seed"]]
use_cnvs <- snakemake@params[["use_cnvs"]]
known_cancer_type <- snakemake@params[["known_cancer_type"]]
sample_column <- snakemake@params[["sample_column"]]
samples <- snakemake@params[["samples"]]
analysis_mode <- snakemake@params[["analysis_mode"]]

#######################################
#          Execution logging          #
#######################################

dir.create("logs", recursive = TRUE, showWarnings = FALSE)
log_file <- file("logs/scATOMIC.log", open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")

#######################################
#              Packages               #
#######################################

suppressPackageStartupMessages({
  library(reticulate)
  library(Seurat)
  library(Matrix)
  library(scATOMIC)
  library(ggplot2)
})

py_require("magic-impute")

#######################################
#         Input and selection         #
#######################################

data_rds <- as.character(unlist(snakemake@input[["data_rds"]]))
data_py <- as.character(unlist(snakemake@input[["data_py"]]))
input_files <- if (length(data_rds)) data_rds else data_py

if (length(input_files) == 1) {
  seuratObj <- readRDS(input_files)
} else {
  counts <- Read10X_h5(input_files[[1]])
  metadata <- as.data.frame(arrow::read_parquet(input_files[[2]]))
  if (!"cellid" %in% names(metadata)) metadata$cellid <- metadata$cell_id
  rownames(metadata) <- metadata$cellid
  metadata <- metadata[colnames(counts), , drop = FALSE]
  seuratObj <- CreateSeuratObject(
    counts = counts, meta.data = metadata, min.cells = 0, min.features = 0
  )
  if (all(c("UMAP_1", "UMAP_2") %in% colnames(metadata))) {
    umap <- as.matrix(metadata[, c("UMAP_1", "UMAP_2")])
    seuratObj[["umap"]] <- CreateDimReducObject(
      embeddings = umap, key = "UMAP_", assay = "RNA"
    )
  }
}

samples <- as.character(unlist(samples))
analysis_mode <- match.arg(
  analysis_mode,
  c("per_sample", "combined")
)
stopifnot(sample_column %in% colnames(seuratObj[[]]))
sample_ids <- as.character(seuratObj[[]][[sample_column]])

if (identical(samples, "all")) {
  samples <- unique(sample_ids)
}
samples <- unique(samples)

seuratObj <- subset(
  seuratObj,
  cells = colnames(seuratObj)[which(sample_ids %in% samples)]
)
sample_ids <- as.character(seuratObj[[]][[sample_column]])

counts <- as(LayerData(seuratObj, assay = "RNA", layer = "counts"), "dgCMatrix")

#######################################
#       Seurat / Rmagic support       #
#######################################

magic_seurat <- getFromNamespace("magic.Seurat", "Rmagic")
body(magic_seurat) <- parse(text = gsub("slot =", "layer =", deparse(body(magic_seurat)), fixed = TRUE))[[1]]
registerS3method("magic", "Seurat", magic_seurat, envir = asNamespace("Rmagic"))

#######################################
#         scATOMIC annotation         #
#######################################

groups <- if (analysis_mode == "per_sample") {
  setNames(lapply(samples, function(sample) which(sample_ids == sample)), samples)
} else {
  list(combined = seq_len(ncol(counts)))
}

results <- vector("list", length(groups))
for (i in seq_along(groups)) {
  message("Running ", names(groups)[[i]], ": ", length(groups[[i]]), " cells")
  set.seed(seed)
  predictions <- scATOMIC::run_scATOMIC(
    counts[, groups[[i]], drop = FALSE],
    mc.cores = snakemake@threads
  )

  set.seed(seed)
  results[[i]] <- scATOMIC::create_summary_matrix(
    prediction_list = predictions,
    raw_counts = counts[, groups[[i]], drop = FALSE],
    use_CNVs = use_cnvs,
    mc.cores = snakemake@threads,
    known_cancer_type = known_cancer_type
  )
  results[[i]]$cell_names <- rownames(results[[i]])
}

labels <- dplyr::bind_rows(results)
rownames(labels) <- labels$cell_names

stopifnot(!anyDuplicated(rownames(labels)))
idx <- match(colnames(seuratObj), rownames(labels))
stopifnot(!anyNA(idx))

labels <- labels[idx, , drop = FALSE]
seuratObj$scATOMIC_label <- as.character(labels$scATOMIC_pred)

#######################################
#           Per-cell report           #
#######################################
report <- data.frame(
  cellid = colnames(seuratObj),
  sample = seuratObj[[]][[sample_column]],
  confidence = labels$classification_confidence,
  label = seuratObj$scATOMIC_label,
  stringsAsFactors = FALSE
)

for (layer in seq_len(6)) {
  report[[paste0("layer_", layer)]] <- labels[[paste0("layer_", layer)]]
  report[[paste0("median_score_layer_", layer)]] <-
    labels[[paste0("median_score_class_layer_", layer)]]
}

if (isTRUE(use_cnvs)) {
  report$CNV_status <- labels$CNV_status
}

#######################################
#                UMAP                 #
#######################################
if (!"umap" %in% Reductions(seuratObj)) {
  DefaultAssay(seuratObj) <- "RNA"
  seuratObj <- NormalizeData(seuratObj, verbose = FALSE)
  seuratObj <- FindVariableFeatures(seuratObj, verbose = FALSE)
  seuratObj <- ScaleData(seuratObj, features = VariableFeatures(seuratObj), verbose = FALSE)
  dims <- seq_len(min(30L, ncol(seuratObj) - 2L, length(VariableFeatures(seuratObj)) - 1L))
  seuratObj <- RunPCA(seuratObj, npcs = length(dims), seed.use = seed, verbose = FALSE)
  seuratObj <- RunUMAP(seuratObj, dims = dims, n.neighbors = min(30L, ncol(seuratObj) - 1L),
                 seed.use = seed, verbose = FALSE)
}

label_counts <- table(seuratObj$scATOMIC_label)

seuratObj$scATOMIC <- paste0(
  seuratObj$scATOMIC_label,
  " (", label_counts[seuratObj$scATOMIC_label], ")"
)

plot <- DimPlot(
  seuratObj,
  reduction = "umap",
  group.by = "scATOMIC",
  cols = "polychrome",
  pt.size = 0.7,
  raster = FALSE
) +
  theme_void(base_size = 13) +
  theme(
    legend.position = "right",
    legend.text = element_text(size = 11),
    legend.title = element_text(size = 12, face = "bold"),
    legend.key.height = grid::unit(0.45, "cm"),
    plot.title = element_text(face = "bold")
  ) +
  guides(color = guide_legend(
    ncol = 1,
    override.aes = list(size = 3.5, alpha = 1)
  ))

#######################################
#            Save outputs             #
#######################################
ggsave(
  filename = snakemake@output[["umap"]],
  plot = plot,
  width = 9,
  height = 7,
  units = "in",
  dpi = 300,
  bg = "white"
)

saveRDS(seuratObj, snakemake@output[["rds"]])
arrow::write_parquet(report, snakemake@output[["report"]])

sink(type = "message")
sink(type = "output")
close(log_file)
