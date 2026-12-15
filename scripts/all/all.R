#######################################
#          Execution logging          #
#######################################
dir.create("logs", showWarnings=FALSE)
log_file <- file("logs/all.log", open="wt")
sink(log_file, type="output")
sink(log_file, type="message")

#######################################
#              Packages               #
#######################################
suppressPackageStartupMessages({
  library(Seurat)
  library(arrow)
  library(ggplot2)
})

#######################################
#          Load method results        #
#######################################
message("Loading PANGEA and scATOMIC results")
obj <- readRDS(snakemake@input[["pangea_rds"]])
atomic_obj <- readRDS(snakemake@input[["atomic_rds"]])
pangea <- as.data.frame(read_parquet(snakemake@input[["pangea_report"]]))
atomic <- as.data.frame(read_parquet(snakemake@input[["atomic_report"]]))
cells <- colnames(obj)
stopifnot(!anyDuplicated(pangea$cellid), !anyDuplicated(atomic$cellid),
          identical(cells, pangea$cellid), identical(colnames(atomic_obj), atomic$cellid),
          all(atomic$cellid %in% cells))

#######################################
#        Align labels by cell ID      #
#######################################
# Keep final labels; scores and intermediate classifier fields are optional.
atomic$sample <- NULL
for (column in intersect(c("scATOMIC_sample", "PANGEA_label", "label", "confidence"), names(obj[[]]))) {
  obj[[column]] <- NULL
}
pangea$label <- NULL
if (snakemake@params[["include_pangea_details"]]) {
  obj$PANGEA_confidence <- pangea$confidence
  pangea$PANGEA_confidence <- pangea$confidence
}
pangea$confidence <- NULL
if (!snakemake@params[["include_pangea_details"]]) {
  details <- grep("^PANGEA_(Level[12]\\||PG_|Sample$)", names(obj[[]]), value=TRUE)
  for (column in details) obj[[column]] <- NULL
  pangea <- pangea[, !grepl("^PANGEA_(Level[12]\\||PG_|Sample$)", names(pangea)), drop=FALSE]
}
if (!snakemake@params[["include_scatomic_details"]]) {
  atomic <- atomic[, !grepl("^(confidence$|layer_|median_score_layer_)", names(atomic)), drop=FALSE]
  details <- grep("^scATOMIC_(confidence$|layer_|median_score_layer_)", names(obj[[]]), value=TRUE)
  for (column in details) obj[[column]] <- NULL
}

idx <- match(cells, atomic$cellid)
atomic_metadata <- atomic[idx, setdiff(names(atomic), "cellid"), drop=FALSE]
names(atomic_metadata) <- paste0("scATOMIC_", names(atomic_metadata))
names(atomic_metadata)[names(atomic_metadata) == "scATOMIC_label"] <- "scATOMIC"
names(atomic_metadata)[names(atomic_metadata) == "scATOMIC_CNV_status"] <- "scATOMIC_CNV"
for (column in intersect(c("scATOMIC_label", "scATOMIC_CNV_status"), names(obj[[]]))) {
  obj[[column]] <- NULL
}
rownames(atomic_metadata) <- cells
obj <- AddMetaData(obj, atomic_metadata)
if (anyNA(idx)) {
  obj$scATOMIC_annotated <- !is.na(idx)
} else if ("scATOMIC_annotated" %in% names(obj[[]])) {
  obj$scATOMIC_annotated <- NULL
}
if (!snakemake@params[["include_pangea_details"]] && "PANGEA_confidence" %in% names(obj[[]])) {
  obj$PANGEA_confidence <- NULL
}
if (!"PANGEA_L2" %in% names(obj[[]])) obj$PANGEA_L2 <- NA_character_

metadata <- obj[[]]
metadata$cellid <- cells
metadata <- metadata[, c("cellid", setdiff(names(metadata), "cellid")), drop=FALSE]
message("Combined cells: ", length(cells), "; scATOMIC annotations: ", sum(!is.na(idx)),
        "; PANGEA annotations: ", sum(!is.na(obj$PANGEA_L1)))

#######################################
#            Save cell results        #
#######################################
for (path in unlist(snakemake@output)) {
  dir.create(dirname(path), recursive=TRUE, showWarnings=FALSE)
}
write_parquet(metadata, snakemake@output[["report"]])
file.copy(snakemake@output[["report"]], snakemake@output[["metadata"]], overwrite=TRUE)
write_parquet(atomic, snakemake@output[["atomic_report"]])
write_parquet(pangea, snakemake@output[["pangea_report"]])

#######################################
#         UMAPs on common coordinates #
#######################################
embedding <- Embeddings(obj, "umap")[cells, 1:2]
plot_data <- data.frame(UMAP_1=embedding[,1], UMAP_2=embedding[,2])
for (key in c("scATOMIC", "PANGEA_L1", "PANGEA_L2")) {
  values <- as.character(metadata[[key]])
  values[is.na(values)] <- "Not annotated"
  plot_data$label <- values
  points <- plot_data[order(values != "Not annotated"), , drop=FALSE]
  counts <- table(values)
  colors <- setNames(grDevices::hcl.colors(length(counts), "Dark 3"), names(counts))
  if ("Not annotated" %in% names(colors)) colors["Not annotated"] <- "#BBBBBB"
  legend_columns <- max(1L, ceiling(length(counts)/25))
  plot <- ggplot(points, aes(UMAP_1, UMAP_2, color=label)) +
    geom_point(size=0.25, alpha=0.8) + coord_equal() +
    scale_color_manual(values=colors, breaks=names(counts),
                       labels=paste0(names(counts), " (", as.integer(counts), ")")) +
    theme_void(base_size=11) + labs(title=key, color=NULL) +
    theme(plot.title=element_text(face="bold"), legend.text=element_text(size=8)) +
    guides(color=guide_legend(ncol=legend_columns, override.aes=list(size=3, alpha=1)))
  output_key <- switch(key, scATOMIC="atomic_umap", PANGEA_L1="pangea_l1_umap", PANGEA_L2="pangea_l2_umap")
  ggsave(snakemake@output[[output_key]], plot, width=8+3*legend_columns,
         height=max(7, 0.25*ceiling(length(counts)/legend_columns)), dpi=300, bg="white")
}

#######################################
#        Save RDS and Python objects  #
#######################################
# PANGEA contains every input cell, so its raw counts already match the merged metadata.
file.copy(snakemake@input[["counts"]], snakemake@output[["counts"]], overwrite=TRUE)
message("Saving the combined Seurat object")
saveRDS(obj, snakemake@output[["rds"]])
message("Combined RDS, counts, metadata, reports and UMAPs saved")
sink(type="message")
sink(type="output")
close(log_file)
