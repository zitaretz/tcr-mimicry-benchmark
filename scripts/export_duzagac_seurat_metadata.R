suppressPackageStartupMessages({
  library(Seurat)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop(
    paste(
      "Usage: Rscript scripts/export_duzagac_seurat_metadata.R",
      "<seurat.rds> <metadata.tsv> <summary.tsv>"
    ),
    call. = FALSE
  )
}

rds_path <- args[[1]]
metadata_out <- args[[2]]
summary_out <- args[[3]]

object <- readRDS(rds_path)
metadata <- object[[]]
metadata <- data.frame(
  seurat_cell_id = rownames(metadata),
  metadata,
  row.names = NULL,
  check.names = FALSE
)

summary <- data.frame(
  object_class = paste(class(object), collapse = ";"),
  assay_count = length(Assays(object)),
  assays = paste(Assays(object), collapse = ";"),
  reduction_count = length(Reductions(object)),
  reductions = paste(Reductions(object), collapse = ";"),
  cell_count = ncol(object),
  feature_count = nrow(object),
  metadata_column_count = ncol(metadata),
  metadata_columns = paste(colnames(metadata), collapse = ";"),
  stringsAsFactors = FALSE
)

dir.create(dirname(metadata_out), recursive = TRUE, showWarnings = FALSE)
write.table(metadata, metadata_out, sep = "\t", quote = FALSE, row.names = FALSE)

dir.create(dirname(summary_out), recursive = TRUE, showWarnings = FALSE)
write.table(summary, summary_out, sep = "\t", quote = FALSE, row.names = FALSE)
