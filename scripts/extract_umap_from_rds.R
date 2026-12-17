#!/usr/bin/env Rscript
# Export UMAP-like coordinates from a Seurat object to CSV (rownames = cell barcodes).
# Usage: Rscript extract_umap_from_rds.R <rds_file> <out_csv> [reduction]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript extract_umap_from_rds.R <rds_file> <out_csv> [reduction]")
}

rds_file <- args[1]
out_csv <- args[2]
reduction <- if (length(args) >= 3) args[3] else "umap"

suppressPackageStartupMessages(library(Seurat))

if (!file.exists(rds_file)) {
  stop("RDS file not found: ", rds_file)
}

seu <- LoadSeuratRds(rds_file)
reductions <- names(seu@reductions)

resolve_reduction <- function(requested, available) {
  if (requested %in% available) {
    return(requested)
  }
  aliases <- c(requested, "umap", "ref.umap", "RNA.umap")
  for (name in unique(aliases)) {
    if (name %in% available) {
      return(name)
    }
  }
  NA_character_
}

meta_umap_matrix <- function(seu) {
  meta <- seu@meta.data
  umap_like <- grep("umap", colnames(meta), ignore.case = TRUE, value = TRUE)
  if (length(umap_like) == 0) {
    return(NULL)
  }
  pairs <- list(
    c("UMAP_1", "UMAP_2"),
    c("umap_1", "umap_2"),
    c("UMAP1", "UMAP2")
  )
  for (pair in pairs) {
    if (all(pair %in% colnames(meta))) {
      return(as.matrix(meta[, pair, drop = FALSE]))
    }
  }
  if (length(umap_like) >= 2) {
    return(as.matrix(meta[, umap_like[1:2], drop = FALSE]))
  }
  NULL
}

chosen <- resolve_reduction(reduction, reductions)
if (!is.na(chosen)) {
  emb <- Embeddings(seu, reduction = chosen)
  write.csv(emb, out_csv, quote = FALSE)
  cat(
    "Wrote ", nrow(emb), " cells x ", ncol(emb),
    " dims from reduction '", chosen, "' to ", out_csv, "\n", sep = ""
  )
  quit(save = "no", status = 0)
}

emb_meta <- meta_umap_matrix(seu)
if (!is.null(emb_meta)) {
  rownames(emb_meta) <- rownames(seu@meta.data)
  write.csv(emb_meta, out_csv, quote = FALSE)
  cat(
    "Wrote ", nrow(emb_meta), " cells x ", ncol(emb_meta),
    " dims from meta.data UMAP columns to ", out_csv, "\n", sep = ""
  )
  quit(save = "no", status = 0)
}

umap_meta_cols <- grep("umap", colnames(seu@meta.data), ignore.case = TRUE, value = TRUE)
stop(
  "No UMAP coordinates found. Reductions: [",
  paste(reductions, collapse = ", "),
  "]. meta.data umap-like columns: [",
  paste(umap_meta_cols, collapse = ", "),
  "]. Reference raw-counts RDS objects often have no umap; export from the broad SCT integrated .rds instead."
)
