library(Seurat)
library(Matrix)

args     <- commandArgs(trailingOnly = TRUE)
rds_file <- args[1]
run_id   <- args[2] # receive run_id from Python

tmp <- function(name) paste0(run_id, "_", name)

write_export_kind <- function(kind) {
  writeLines(kind, tmp("export_kind.txt"))
}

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

load_rds_for_export <- function(path) {
  out <- tryCatch(
    LoadSeuratRds(path),
    error = function(e) {
      obj <- readRDS(path)
      if (inherits(obj, "Reference")) {
        return(list(kind = "Reference", obj = obj))
      }
      if (inherits(obj, "Seurat")) {
        message(
          "LoadSeuratRds failed (",
          conditionMessage(e),
          "); using readRDS"
        )
        return(list(kind = "Seurat", obj = obj))
      }
      stop(
        "Cannot load ",
        path,
        ": ",
        conditionMessage(e),
        ". Expected Seurat or spacexr Reference (v3 exporter)."
      )
    }
  )
  if (inherits(out, "Seurat")) {
    return(list(kind = "Seurat", obj = out))
  }
  out
}

export_spacexr_reference <- function(ref, run_id) {
  if (!requireNamespace("spacexr", quietly = TRUE)) {
    stop("spacexr is required to export Reference objects")
  }

  counts <- ref@counts
  counts <- as(counts, "CsparseMatrix")
  storage.mode(counts@x) <- "double"
  counts@x <- round(counts@x)

  genes    <- rownames(counts)
  barcodes <- colnames(counts)

  cell_types <- ref@cell_types
  if (is.null(names(cell_types))) {
  names(cell_types) <- barcodes
  }
  if (!all(barcodes %in% names(cell_types))) {
    stop("Reference cell_types names do not match counts colnames")
  }

  n_umi <- ref@nUMI
  if (length(n_umi) == 0 || all(is.na(n_umi))) {
    n_umi <- Matrix::colSums(counts)
    names(n_umi) <- barcodes
  } else if (is.null(names(n_umi))) {
    names(n_umi) <- barcodes
  }
  if (!all(barcodes %in% names(n_umi))) {
    stop("Reference nUMI names do not match counts colnames")
  }

  meta <- data.frame(
    cell_type = as.character(cell_types[barcodes]),
    nUMI = as.numeric(n_umi[barcodes]),
    row.names = barcodes,
    stringsAsFactors = FALSE
  )

  write_export_kind("Reference")
  writeMM(counts, tmp("temp_counts.mtx"))
  writeLines(genes, tmp("temp_genes.txt"))
  writeLines(barcodes, tmp("temp_barcodes.txt"))
  write.csv(meta, tmp("temp_metadata.csv"), quote = FALSE)

  message(
    "Exported spacexr Reference: ",
    nrow(counts),
    " genes x ",
    ncol(counts),
    " cells"
  )
}

export_seurat_object <- function(seu) {
  seu <- JoinLayers(seu, assay = "RNA")

  counts <- GetAssayData(seu, assay = "RNA", layer = "counts")
  counts <- as(counts, "generalMatrix")
  counts <- as(counts, "CsparseMatrix")
  storage.mode(counts@x) <- "double"
  counts@x <- round(counts@x)

  genes    <- rownames(counts)
  barcodes <- colnames(counts)
  meta     <- seu@meta.data

  write_export_kind("Seurat")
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
}

loaded <- load_rds_for_export(rds_file)
if (loaded$kind == "Reference") {
  export_spacexr_reference(loaded$obj, run_id)
} else {
  export_seurat_object(loaded$obj)
}

cat("R export complete. Run ID:", run_id, "\n")