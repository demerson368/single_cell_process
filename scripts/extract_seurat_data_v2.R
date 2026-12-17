library(Seurat)
library(Matrix)

args     <- commandArgs(trailingOnly = TRUE)
rds_file <- args[1]
run_id   <- args[2] # receive run_id from Python

tmp <- function(name) paste0(run_id, "_", name)

sct_layers_split <- function(seu, assay = "SCT") {
  if (!assay %in% Assays(seu)) {
    return(FALSE)
  }
  ly <- Layers(seu, assay = assay)
  any(grepl("^counts\\.\\d+$", ly)) || any(grepl("^data\\.\\d+$", ly))
}

align_sct_to_rna <- function(sct_data, genes, barcodes) {
  sct_data <- sct_data[, barcodes, drop = FALSE]
  missing_genes <- setdiff(genes, rownames(sct_data))
  if (length(missing_genes) > 0) {
    zeros <- Matrix(
      0,
      nrow = length(missing_genes),
      ncol = ncol(sct_data),
      sparse = TRUE
    )
    rownames(zeros) <- missing_genes
    sct_data <- rbind(sct_data, zeros)
  }
  sct_data[genes, barcodes, drop = FALSE]
}

seu <- LoadSeuratRds(rds_file)
seu <- JoinLayers(seu, assay = "RNA")

counts <- GetAssayData(seu, assay = "RNA", layer = "counts")
counts <- as(counts, "generalMatrix")
counts <- as(counts, "CsparseMatrix")
storage.mode(counts@x) <- "double"
counts@x <- round(counts@x)

genes    <- rownames(counts)
barcodes <- colnames(counts)
meta     <- seu@meta.data

writeMM(counts, tmp("temp_counts.mtx"))
writeLines(genes, tmp("temp_genes.txt"))
writeLines(barcodes, tmp("temp_barcodes.txt"))
write.csv(meta, tmp("temp_metadata.csv"), quote = FALSE)

if ("SCT" %in% Assays(seu)) {
  if (sct_layers_split(seu, "SCT")) {
    message("JoinLayers(SCT)...")
    seu <- JoinLayers(seu, assay = "SCT")
  }
  sct_data <- LayerData(seu, assay = "SCT", layer = "data")
  sct_data <- align_sct_to_rna(sct_data, genes, barcodes)
  sct_data <- as(sct_data, "CsparseMatrix")
  storage.mode(sct_data@x) <- "double"
  writeMM(sct_data, tmp("temp_sct_data.mtx"))
  message(
    "Exported SCT data layer: ",
    nrow(sct_data),
    " genes x ",
    ncol(sct_data),
    " cells"
  )
} else {
  message("No SCT assay in object; skipping temp_sct_data.mtx")
}

if ("umap" %in% names(seu@reductions)) {
  write.csv(Embeddings(seu, "umap"), tmp("temp_umap.csv"), quote = FALSE)
}
if ("pca" %in% names(seu@reductions)) {
  write.csv(Embeddings(seu, "pca"), tmp("temp_pca.csv"), quote = FALSE)
}

cat("R export complete. Run ID:", run_id, "\n")
