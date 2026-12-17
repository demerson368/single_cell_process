#!/usr/bin/env Rscript
# CellChat inference on Seurat objects (merged scRNA or spatial bins, Seurat v4/v5).
#
# Prepares log-normalized expression from RNA or Spatial assay (--assay auto|RNA|Spatial),
# JoinLayers when split counts.N/data.N exist, then standard CellChat. --dir/--file for any RDS.
#
# Smoke test (8-sample GFP merge, dry run):
#   Rscript scripts/run_cellchat_merged.R \
#     --dir /path/to/merged_dJ33_J51_D87_J58_J59_J61_D85_J52/ \
#     --file integrated_dJ33_J51_D87_J58_J59_J61_D85_J52_broad_ambient_corrected_v2_mito_doublet_removal_SCT_update.rds \
#     --group.by seurat_clusters --dry.run 1
#
# Fast inference test (downsampled):
#   Rscript scripts/run_cellchat_merged.R --dir ... --file ... --group.by cell_type \
#     --max.cells.per.group 500 --outdir /path/to/cellchat_out/
#
# Full run example:
#   Rscript scripts/run_cellchat_merged.R --dir ... --file ... --group.by cell_type
#
# Spatial geometry (CellChat datatype=spatial, distance-weighted computeCommunProb):
#   h5ad->Seurat FOV coords live in seu@images (e.g. slice1); auto tries images then meta.
#   Rscript scripts/run_cellchat_merged.R --dir ... --file spatial_*_008um_*.rds \
#     --group.by cellestimate --assay Spatial --spatial.mode auto --spatial.bin.um 8 --interaction.range 250
#   Override coords: --spatial.coords seurat | array_row,array_col
#
# Plots: *_net_circle.pdf, *_net_bubble_top_pathways.png, *_signaling_role_heatmap.png
# Spatial provenance: *_spatial_config.tsv, *_spatial_coord_head.tsv (5-row sanity check)

suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(GetoptLong)
  library(future)
  library(Matrix)
})

# GetoptLong resets unspecified numerics to logical FALSE; treat that as unset.
getopt_numeric <- function(x, default, allow_zero = FALSE) {
  if (is.logical(x)) {
    return(default)
  }
  if (length(x) != 1L) {
    return(default)
  }
  val <- suppressWarnings(as.numeric(x))
  if (!is.finite(val)) {
    return(default)
  }
  if (allow_zero) {
    if (val < 0) {
      return(default)
    }
  } else if (val <= 0) {
    return(default)
  }
  val
}

getopt_integer <- function(x, default) {
  if (is.logical(x)) {
    return(default)
  }
  val <- suppressWarnings(as.integer(x))
  if (!is.finite(val)) {
    return(default)
  }
  val
}

dir <- ""
file <- ""
outdir <- ""
label <- ""
group_by <- "cell_type"
species <- "mouse"
min_cells_group <- 10L
min_cells_filter <- 10L
max_cells_per_group <- 0L
subset_batch <- ""
subset_col <- ""
subset_value <- ""
dry_run <- 0L
plots_only <- 0L
cellchat_rds <- ""
workers <- 1L
seed <- 1L
assay <- "auto"
spatial_mode <- "auto"
spatial_coords <- "auto"
spatial_ratio <- 1
spatial_tol <- 0
spatial_bin_um <- 0
interaction_range <- 0L
interaction_length <- 0L
contact_range <- 0
contact_dependent <- 0L
distance_use <- 1L
scale_distance <- NA_real_
k_min <- 10L

# Defaults restored immediately after parse (GetoptLong pre-assignments are ignored).
suppressWarnings(GetoptLong(
  "dir=s", "directory containing Seurat .rds",
  "file=s", "Seurat object filename (.rds)",
  "outdir=s", "output directory (default: dir)",
  "label=s", "output file prefix (default: file without .rds)",
  "group_by|group.by=s", "metadata column for cell groups (default: cell_type)",
  "species=s", "mouse or human (default: mouse)",
  "min_cells_group|min.cells.group=i", "drop groups with fewer cells before inference (default: 10)",
  "min_cells_filter|min.cells.filter=i", "filterCommunication min.cells (default: 10)",
  "max_cells_per_group|max.cells.per.group=i", "max cells per group; 0 = no cap (default: 0)",
  "subset_batch|subset.batch=s", "if set, keep cells where meta$batch equals this value",
  "subset_col|subset.col=s", "optional metadata column for subsetting",
  "subset_value|subset.value=s", "value to keep when subset.col is set",
  "dry_run|dry.run=i", "1 = join/normalize/QC only; 0 = run CellChat (default: 0)",
  "plots_only|plots.only=i", "1 = load --cellchat.rds and regenerate plots only (default: 0)",
  "cellchat_rds|cellchat.rds=s", "CellChat .rds for --plots.only (default: outdir/label_cellchat.rds)",
  "assay=s", "expression assay: auto, RNA, or Spatial (default: auto)",
  "spatial_mode|spatial.mode=s", "auto|scrna|spatial: use coordinates for CellChat (default: auto)",
  "spatial_coords|spatial.coords=s", "auto, seurat, or meta col1,col2 e.g. x,y (default: auto)",
  "spatial_ratio|spatial.ratio=f", "coord units to microns (1 if coords already in um; default: 1)",
  "spatial_tol|spatial.tol=f", "CellChat tol in um; 0 = half of --spatial.bin.um or 4 (default: 0)",
  "spatial_bin_um|spatial.bin.um=i", "bin/spot size in um for default tol e.g. 8 (default: 0)",
  "interaction_range|interaction.range=i", "max ligand diffusion range in um for spatial mode (default: 250)",
  "interaction_length|interaction.length=i", "alias for --interaction.range (legacy)",
  "contact_range|contact.range=i", "juxtacrine contact range in um; 0 = CellChat default unless contact.dependent (default: 0)",
  "contact_dependent|contact.dependent=i", "1 = contact-dependent L-R; 0 = secreted/diffusible (default: 0)",
  "distance_use|distance.use=i", "1 = weight comm prob by distance in spatial mode (default: 1)",
  "scale_distance|scale.distance=f", "spatial scale.distance (float); unset = auto (0.01 + retry); e.g. 2.66",
  "k_min|k.min=i", "min adjacent bin pairs per group pair in spatial mode (default: 10)",
  "workers=i", "future multicore workers; 1 = sequential (default: 1)",
  "seed=i", "random seed for downsampling (default: 1)"
))

spatial_ratio <- getopt_numeric(spatial_ratio, 1)
spatial_tol <- getopt_numeric(spatial_tol, 0, allow_zero = TRUE)
spatial_bin_um <- getopt_numeric(spatial_bin_um, 0, allow_zero = TRUE)
scale_distance_parsed <- getopt_numeric(scale_distance, NA_real_)
interaction_range <- getopt_integer(interaction_range, 0L)
interaction_length <- getopt_integer(interaction_length, 0L)
contact_range <- getopt_numeric(contact_range, 0, allow_zero = TRUE)
k_min <- getopt_integer(k_min, 10L)
workers <- getopt_integer(workers, 1L)
seed <- getopt_integer(seed, 1L)
if (k_min <= 0L) {
  k_min <- 10L
}
if (workers <= 0L) {
  workers <- 1L
}
if (!is.finite(scale_distance_parsed) || scale_distance_parsed <= 0) {
  scale_distance_cli <- NA_real_
  scale.distance <- 0.01
} else {
  scale_distance_cli <- scale_distance_parsed
  scale.distance <- scale_distance_parsed
}

group.by <- group_by
min.cells.group <- min_cells_group
min.cells.filter <- min_cells_filter
max.cells.per.group <- max_cells_per_group
subset.batch <- subset_batch
subset.col <- subset_col
subset.value <- subset_value
dry.run <- dry_run != 0L
plots.only <- plots_only != 0L
spatial.mode <- tolower(trimws(spatial_mode))
spatial.coords <- trimws(spatial_coords)
if (interaction_range > 0L) {
  interaction.range <- as.integer(interaction_range)
} else if (interaction_length > 0L) {
  interaction.range <- as.integer(interaction_length)
} else {
  interaction.range <- 250L
}
contact.dependent <- getopt_integer(contact_dependent, 0L) != 0L
contact.range <- if (is.finite(contact_range) && contact_range > 0) {
  as.numeric(contact_range)
} else {
  NA_real_
}
distance.use <- getopt_integer(distance_use, 1L) != 0L
k.min <- k_min

format_scale_distance_cli <- function(cli_val) {
  if (is.finite(cli_val) && cli_val > 0) {
    as.character(cli_val)
  } else {
    "auto"
  }
}

if (!plots.only && (!nzchar(dir) || !nzchar(file))) {
  stop("Required: --dir and --file (unless --plots.only 1)")
}

if (!nzchar(outdir)) {
  outdir <- dir
}
if (!nzchar(label)) {
  label <- sub("\\.rds$", "", file)
}

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

if (!plots.only) {
  rds_path <- paste0(dir, file)
  if (!file.exists(rds_path)) {
    stop("RDS not found: ", rds_path)
  }
}

# Load a Seurat object from path. Uses LoadSeuratRds when possible, else readRDS.
# Returns a Seurat object; stops if the file is not Seurat.
load_seurat_rds <- function(path) {
  out <- tryCatch(
    LoadSeuratRds(path),
    error = function(e) {
      message("LoadSeuratRds failed (", conditionMessage(e), "); using readRDS")
      readRDS(path)
    }
  )
  if (!inherits(out, "Seurat")) {
    stop("Object is not a Seurat object: ", path)
  }
  out
}

# Human-readable group labels from a metadata column (factor-safe, named by cell barcode).
meta_group_labels <- function(seu, column) {
  if (!column %in% colnames(seu@meta.data)) {
    stop("Column '", column, "' not in meta.data")
  }
  x <- seu@meta.data[[column]]
  if (is.data.frame(x)) {
    x <- x[, 1]
  }
  names(x) <- rownames(seu@meta.data)
  if (is.factor(x)) {
    labs <- as.character(x)
  } else if (is.numeric(x)) {
    labs <- as.character(as.integer(x))
    labs[is.na(x)] <- NA_character_
  } else {
    labs <- as.character(x)
  }
  labs
}

# Pick RNA or Spatial (or explicit assay) for CellChat expression input.
resolve_expression_assay <- function(seu, assay_choice) {
  available <- Assays(seu)
  choice <- tolower(trimws(assay_choice))
  if (choice == "auto") {
    if ("RNA" %in% available) {
      return("RNA")
    }
    if ("Spatial" %in% available) {
      return("Spatial")
    }
    stop(
      "No RNA or Spatial assay for --assay auto. Available: ",
      paste(available, collapse = ", ")
    )
  }
  if (choice == "rna") {
    choice <- "RNA"
  }
  if (choice == "spatial") {
    choice <- "Spatial"
  }
  if (!choice %in% available) {
    stop(
      "Assay '", assay_choice, "' not in object. Available: ",
      paste(available, collapse = ", ")
    )
  }
  choice
}

# TRUE if assay has per-sample split layers (counts.N / data.N) after merge.
assay_layers_split <- function(seu, assay) {
  if (!assay %in% Assays(seu)) {
    return(FALSE)
  }
  ly <- Layers(seu, assay = assay)
  any(grepl("^counts\\.\\d+$", ly)) || any(grepl("^data\\.\\d+$", ly))
}

# Log which batch label(s) map to each split counts.i layer (requires meta$batch).
# Side-effect only; no return value used by the pipeline.
log_split_layer_batches <- function(seu, assay) {
  if (!assay_layers_split(seu, assay) || !"batch" %in% colnames(seu@meta.data)) {
    return(invisible(NULL))
  }
  ly <- Layers(seu, assay = assay)
  idx <- as.integer(sub("^counts\\.", "", grep("^counts\\.\\d+$", ly, value = TRUE)))
  idx <- sort(unique(idx))
  message("Split ", assay, " layers (batch column):")
  for (i in idx) {
    lyr <- paste0("counts.", i)
    mat <- LayerData(seu, assay = assay, layer = lyr)
    has_counts <- Matrix::colSums(mat) > 0
    cells <- colnames(mat)[has_counts]
    bat <- unique(as.character(seu$batch[cells]))
    message("  ", lyr, ": ", paste(bat, collapse = ", "), " n=", length(cells))
  }
}

# Prepare log-normalized expression for CellChat: JoinLayers if split, NormalizeData.
# Returns list(seu = ..., data.input = genes x cells matrix).
prepare_expression_for_cellchat <- function(seu, assay) {
  if (!assay %in% Assays(seu)) {
    stop(
      "Assay '", assay, "' not in object. Available: ",
      paste(Assays(seu), collapse = ", ")
    )
  }
  DefaultAssay(seu) <- assay
  if (assay_layers_split(seu, assay)) {
    message("JoinLayers(", assay, ")...")
    seu <- JoinLayers(seu, assay = assay)
  }
  message("NormalizeData(", assay, ")...")
  seu <- NormalizeData(seu, assay = assay, verbose = FALSE)
  data.input <- LayerData(seu, assay = assay, layer = "data")
  if (ncol(data.input) != ncol(seu)) {
    stop(
      assay, " data matrix ncol (", ncol(data.input),
      ") != number of cells (", ncol(seu), ")"
    )
  }
  list(seu = seu, data.input = data.input)
}

# Subset cells using CLI subset.batch and/or subset.col + subset.value (from script env).
# Returns subsetted Seurat object.
apply_subset <- function(seu) {
  if (nzchar(subset.batch)) {
    if (!"batch" %in% colnames(seu@meta.data)) {
      stop("subset.batch requested but meta.data has no 'batch' column")
    }
    keep <- as.character(seu$batch) == subset.batch
    message("Subsetting batch == ", subset.batch, ": ", sum(keep), " cells")
    seu <- subset(seu, cells = colnames(seu)[keep])
  }
  if (nzchar(subset.col)) {
    if (!nzchar(subset.value)) {
      stop("subset.col set but subset.value is empty")
    }
    if (!subset.col %in% colnames(seu@meta.data)) {
      stop("subset.col '", subset.col, "' not in meta.data")
    }
    col <- seu[[subset.col]][, 1]
    keep <- as.character(col) == subset.value
    message(
      "Subsetting ", subset.col, " == ", subset.value, ": ",
      sum(keep), " cells"
    )
    seu <- subset(seu, cells = colnames(seu)[keep])
  }
  seu
}

# QC cell groups before inference: drop labels with < min.cells.group cells; optionally
# cap cells per group (max.cells.per.group, seed). Returns list(seu, group_sizes data.frame).
# Distinct from CellChat filterCommunication(min.cells) applied after L-R inference.
filter_and_downsample_groups <- function(seu, group.by, min.cells.group, max.cells.per.group, seed) {
  if (!group.by %in% colnames(seu@meta.data)) {
    stop(
      "group.by '", group.by, "' not found. Columns: ",
      paste(head(names(seu@meta.data), 30), collapse = ", "),
      if (length(names(seu@meta.data)) > 30) " ..." else ""
    )
  }
  groups <- meta_group_labels(seu, group.by)
  tab <- sort(table(groups, useNA = "no"), decreasing = TRUE)
  drop <- names(tab)[tab < min.cells.group]
  if (length(drop) > 0) {
    message(
      "Dropping ", length(drop), " groups with < ", min.cells.group,
      " cells: ", paste(head(drop, 15), collapse = ", "),
      if (length(drop) > 15) " ..." else ""
    )
    keep_cells <- !groups %in% drop
    seu <- subset(seu, cells = colnames(seu)[keep_cells])
    groups <- meta_group_labels(seu, group.by)
    tab <- sort(table(groups, useNA = "no"), decreasing = TRUE)
  }
  if (max.cells.per.group > 0L) {
    set.seed(seed)
    cells <- colnames(seu)
    groups <- meta_group_labels(seu, group.by)
    keep <- unlist(lapply(split(cells, groups), function(x) {
      if (length(x) <= max.cells.per.group) {
        x
      } else {
        sample(x, max.cells.per.group)
      }
    }), use.names = FALSE)
    message(
      "Downsampled to max ", max.cells.per.group,
      " cells per group: ", length(keep), " cells total"
    )
    seu <- subset(seu, cells = keep)
    groups <- meta_group_labels(seu, group.by)
    tab <- sort(table(groups, useNA = "no"), decreasing = TRUE)
  }
  group_sizes <- data.frame(n_cells = as.integer(tab), stringsAsFactors = FALSE)
  group_sizes[[group.by]] <- names(tab)
  group_sizes <- group_sizes[, c(group.by, "n_cells")]
  list(seu = seu, group_sizes = group_sizes)
}

# Select CellChat ligand-receptor database from species string (mouse or human).
cellchat_db <- function(species) {
  sp <- tolower(species)
  if (sp %in% c("mouse", "mm", "mus")) {
    return(CellChatDB.mouse)
  }
  if (sp %in% c("human", "hs", "homo")) {
    return(CellChatDB.human)
  }
  stop("species must be mouse or human, got: ", species)
}

# Add meta$samples if missing (CellChat spatial / multi-sample conventions).
ensure_meta_samples <- function(meta) {
  if (!("samples" %in% colnames(meta))) {
    meta$samples <- factor("sample1")
  } else if (!is.factor(meta$samples)) {
    meta$samples <- factor(as.character(meta$samples))
  }
  meta
}

# Minimum fraction of cells with valid coords to accept a coordinate source.
SPATIAL_COORD_MIN_VALID_FRAC <- 0.9

# Parse bin size (um) from RDS filename, e.g. _008um_ -> 8.
infer_bin_um_from_name <- function(label, file) {
  nm <- paste(label, file, sep = " ")
  m_tight <- regexec("_([0-9]+)um_", nm, ignore.case = TRUE, perl = TRUE)
  cap <- regmatches(nm, m_tight)[[1L]]
  if (length(cap) >= 2L) {
    val <- suppressWarnings(as.numeric(cap[2L]))
    if (is.finite(val) && val > 0) {
      return(val)
    }
  }
  m <- regexpr("(\\d+)um", nm, ignore.case = TRUE, perl = TRUE)
  if (m[1L] < 0L) {
    return(NA_real_)
  }
  raw <- substr(nm, m[1L], m[1L] + attr(m, "match.length") - 1L)
  digits <- sub("um$", "", raw, ignore.case = TRUE)
  val <- suppressWarnings(as.numeric(digits))
  if (!is.finite(val) || val <= 0) {
    return(NA_real_)
  }
  val
}

# Align coordinate matrix to cell barcodes; reject if too few valid rows.
align_coords_to_cells <- function(
  coords,
  cells,
  min_valid_frac = SPATIAL_COORD_MIN_VALID_FRAC
) {
  coords <- as.data.frame(coords)
  if (nrow(coords) == 0L || ncol(coords) < 2L) {
    return(list(
      ok = FALSE,
      coordinates = NULL,
      cells = character(),
      frac_valid = 0
    ))
  }
  if (is.null(rownames(coords)) || !any(cells %in% rownames(coords))) {
    if (nrow(coords) == length(cells)) {
      rownames(coords) <- cells
    } else {
      return(list(
        ok = FALSE,
        coordinates = NULL,
        cells = character(),
        frac_valid = 0
      ))
    }
  }
  aligned <- coords[cells, seq_len(2L), drop = FALSE]
  v1 <- suppressWarnings(as.numeric(aligned[[1L]]))
  v2 <- suppressWarnings(as.numeric(aligned[[2L]]))
  valid <- !is.na(v1) & !is.na(v2) & is.finite(v1) & is.finite(v2)
  frac <- if (length(cells) > 0L) sum(valid) / length(cells) else 0
  if (frac < min_valid_frac) {
    return(list(
      ok = FALSE,
      coordinates = NULL,
      cells = character(),
      frac_valid = frac
    ))
  }
  cells_keep <- cells[valid]
  aligned <- aligned[cells_keep, , drop = FALSE]
  list(
    ok = TRUE,
    coordinates = as.matrix(aligned),
    cells = cells_keep,
    frac_valid = frac
  )
}

# Candidate (x,y) column pairs in meta.data for spatial coordinates.
spatial_coord_column_pairs <- function(col_names) {
  fixed <- list(
    c("array_row", "array_col"),
    c("x", "y"),
    c("X", "Y"),
    c("x_cent", "y_cent"),
    c("center_x", "center_y"),
    c("centroid_x", "centroid_y"),
    c("spatial_x", "spatial_y"),
    c("imagerow", "imagecol")
  )
  out <- list()
  for (p in fixed) {
    if (all(p %in% col_names)) {
      out[[length(out) + 1L]] <- p
    }
  }
  out
}

# Parse --spatial.coords into mode auto|seurat|columns.
parse_spatial_coords_spec <- function(spec) {
  s <- tolower(trimws(spec))
  if (!nzchar(s) || s == "auto") {
    return(list(mode = "auto"))
  }
  if (s %in% c("seurat", "tissue")) {
    return(list(mode = "seurat"))
  }
  parts <- trimws(strsplit(spec, ",", fixed = TRUE)[[1]])
  if (length(parts) != 2L || !all(nzchar(parts))) {
    stop(
      "spatial.coords must be auto, seurat, or two comma-separated column names; got: ",
      spec
    )
  }
  list(mode = "columns", cols = parts)
}

# Normalize a 2-col coordinate data.frame and align to cells; NULL if validation fails.
finalize_image_coord_df <- function(tc, cells, source, coord_units = "microns") {
  if (is.null(tc) || ncol(tc) < 2L) {
    return(NULL)
  }
  tc <- as.data.frame(tc)
  if (all(c("x", "y") %in% names(tc))) {
    tc <- tc[, c("x", "y"), drop = FALSE]
  } else if (all(c("imagerow", "imagecol") %in% names(tc))) {
    tc <- tc[, c("imagerow", "imagecol"), drop = FALSE]
  } else {
    tc <- tc[, seq_len(2L), drop = FALSE]
    names(tc) <- c("x", "y")
  }
  aligned <- align_coords_to_cells(tc, cells)
  if (!aligned$ok) {
    return(NULL)
  }
  list(
    coordinates = aligned$coordinates,
    cells = aligned$cells,
    source = source,
    coord_units = coord_units,
    frac_valid = aligned$frac_valid
  )
}

# Direct read: seu@images$<FOV>@centroids@coords (matches h5ad obsm["spatial"]).
coords_from_fov_centroids <- function(seu, img, cells) {
  fov <- tryCatch(seu[[img]], error = function(e) NULL)
  if (is.null(fov)) {
    return(NULL)
  }
  cen <- tryCatch(fov@centroids, error = function(e) NULL)
  if (is.null(cen)) {
    return(NULL)
  }
  mat <- tryCatch(as.matrix(cen@coords), error = function(e) NULL)
  if (is.null(mat) || ncol(mat) < 2L || nrow(mat) == 0L) {
    return(NULL)
  }
  tc <- as.data.frame(mat[, seq_len(2L), drop = FALSE])
  names(tc) <- c("x", "y")
  rn <- rownames(tc)
  if (is.null(rn) || !any(cells %in% rn)) {
    seu_cells <- colnames(seu)
    if (nrow(tc) == length(seu_cells)) {
      rownames(tc) <- seu_cells
    } else if (nrow(tc) == length(cells)) {
      rownames(tc) <- cells
    }
  }
  finalize_image_coord_df(
    tc,
    cells,
    source = paste0("image:", img, ":centroids"),
    coord_units = "microns"
  )
}

# Two-column coords from Seurat FOV / images slot (e.g. slice1 from h5ad conversion).
coords_from_seurat_images <- function(seu, cells) {
  if (!requireNamespace("Seurat", quietly = TRUE)) {
    return(NULL)
  }
  imgs <- tryCatch(Seurat::Images(seu), error = function(e) character())
  if (length(imgs) == 0L) {
    return(NULL)
  }
  for (img in imgs) {
    out <- coords_from_fov_centroids(seu, img, cells)
    if (is.null(out) && requireNamespace("SeuratObject", quietly = TRUE)) {
      tc <- tryCatch(
        as.data.frame(SeuratObject::GetCentroids(seu[[img]])),
        error = function(e) NULL
      )
      out <- finalize_image_coord_df(
        tc,
        cells,
        source = paste0("image:", img, ":GetCentroids"),
        coord_units = "microns"
      )
    }
    if (is.null(out)) {
      tc <- tryCatch(
        Seurat::GetTissueCoordinates(
          seu,
          image = img,
          scale = NULL,
          cols = c("x", "y")
        ),
        error = function(e) NULL
      )
      if (is.null(tc) || ncol(tc) < 2L) {
        tc <- tryCatch(
          Seurat::GetTissueCoordinates(seu, image = img, scale = NULL),
          error = function(e) NULL
        )
      }
      out <- finalize_image_coord_df(
        tc,
        cells,
        source = paste0("image:", img),
        coord_units = "microns"
      )
    }
    if (!is.null(out)) {
      message(
        "Using spatial coordinates from ", out$source,
        " (frac_valid=", round(out$frac_valid, 3), ")"
      )
      return(out)
    }
  }
  NULL
}

# Default GetTissueCoordinates (no image name); validated before accept.
coords_from_seurat_default_gtc <- function(seu, cells) {
  if (!requireNamespace("Seurat", quietly = TRUE)) {
    return(NULL)
  }
  tc <- tryCatch(
    Seurat::GetTissueCoordinates(seu, scale = NULL, cols = c("imagerow", "imagecol")),
    error = function(e) NULL
  )
  if (is.null(tc) || nrow(tc) == 0L) {
    tc <- tryCatch(
      Seurat::GetTissueCoordinates(seu, scale = NULL),
      error = function(e) NULL
    )
  }
  if (is.null(tc) || ncol(tc) < 2L) {
    return(NULL)
  }
  tc <- as.data.frame(tc)
  if (all(c("x", "y") %in% names(tc))) {
    tc <- tc[, c("x", "y"), drop = FALSE]
  } else if (all(c("imagerow", "imagecol") %in% names(tc))) {
    tc <- tc[, c("imagerow", "imagecol"), drop = FALSE]
  } else {
    tc <- tc[, seq_len(2L), drop = FALSE]
  }
  aligned <- align_coords_to_cells(tc, cells)
  if (!aligned$ok) {
    return(NULL)
  }
  list(
    coordinates = aligned$coordinates,
    cells = aligned$cells,
    source = "GetTissueCoordinates",
    coord_units = "microns",
    frac_valid = aligned$frac_valid
  )
}

# Meta column pair -> validated coordinate result or NULL.
coords_from_meta_cols <- function(seu, cells, col_x, col_y) {
  meta <- seu@meta.data
  if (!all(c(col_x, col_y) %in% colnames(meta))) {
    return(NULL)
  }
  vals <- meta[cells, c(col_x, col_y), drop = FALSE]
  if (!all(vapply(vals, is.numeric, logical(1L)))) {
    vals <- data.frame(
      lapply(vals, function(v) as.numeric(v)),
      check.names = FALSE
    )
  }
  rownames(vals) <- cells
  aligned <- align_coords_to_cells(vals, cells)
  if (!aligned$ok) {
    return(NULL)
  }
  if (aligned$frac_valid < 1) {
    n_drop <- length(cells) - length(aligned$cells)
    message(
      "Dropping ", n_drop, " cells with NA spatial coordinates (of ",
      length(cells), ")"
    )
  }
  units <- if (identical(c(col_x, col_y), c("array_row", "array_col"))) {
    "grid"
  } else {
    "microns"
  }
  list(
    coordinates = aligned$coordinates,
    cells = aligned$cells,
    source = paste(col_x, col_y, sep = ","),
    coord_units = units,
    frac_valid = aligned$frac_valid
  )
}

# Extract two-column coordinates for cells (rownames = cell barcodes).
extract_spatial_coordinates <- function(seu, cells, spec) {
  parsed <- parse_spatial_coords_spec(spec)
  cells <- intersect(cells, colnames(seu))
  if (length(cells) == 0L) {
    stop("No cells left for spatial coordinate extraction")
  }

  try_sources <- function(fns) {
    for (fn in fns) {
      out <- fn()
      if (!is.null(out)) {
        return(out)
      }
    }
    NULL
  }

  if (parsed$mode == "seurat") {
    return(try_sources(list(
      function() coords_from_seurat_images(seu, cells),
      function() coords_from_seurat_default_gtc(seu, cells)
    )))
  }
  if (parsed$mode == "columns") {
    return(coords_from_meta_cols(seu, cells, parsed$cols[1], parsed$cols[2]))
  }

  # auto: images/FOV first, then default GTC, then meta pairs
  try_sources(list(
    function() coords_from_seurat_images(seu, cells),
    function() coords_from_seurat_default_gtc(seu, cells),
    function() {
      for (p in spatial_coord_column_pairs(colnames(seu@meta.data))) {
        out <- coords_from_meta_cols(seu, cells, p[1], p[2])
        if (!is.null(out)) {
          return(out)
        }
      }
      NULL
    }
  ))
}

# Build CellChat spatial.factors data.frame (ratio, tol in microns).
build_spatial_factors <- function(ratio, tol, bin_um) {
  ratio <- as.numeric(ratio)
  if (!is.finite(ratio) || ratio <= 0) {
    stop("spatial.ratio must be a positive number, got: ", ratio)
  }
  tol <- as.numeric(tol)
  if (!is.finite(tol) || tol <= 0) {
    bin_um <- as.numeric(bin_um)
    if (is.finite(bin_um) && bin_um > 0) {
      tol <- bin_um / 2
    } else {
      tol <- 4
    }
    message("spatial.tol not set; using tol = ", tol, " um")
  }
  data.frame(ratio = ratio, tol = tol, stringsAsFactors = FALSE)
}

# Map internal coord source code to human-readable Seurat access path.
seurat_path_from_coord_source <- function(source) {
  if (length(source) != 1L || is.na(source) || !nzchar(source)) {
    return(list(seurat_path = NA_character_, fov_name = NA_character_))
  }
  if (grepl("^image:[^:]+:centroids$", source)) {
    img <- sub("^image:([^:]+):centroids$", "\\1", source)
    return(list(
      seurat_path = paste0("seu@images$", img, "$centroids@coords"),
      fov_name = img
    ))
  }
  if (grepl("^image:[^:]+:GetCentroids$", source)) {
    img <- sub("^image:([^:]+):GetCentroids$", "\\1", source)
    return(list(
      seurat_path = paste0(
        "SeuratObject::GetCentroids(seu[[\"", img, "\"]])"
      ),
      fov_name = img
    ))
  }
  if (grepl("^image:[^:]+$", source)) {
    img <- sub("^image:", "", source)
    return(list(
      seurat_path = paste0(
        "Seurat::GetTissueCoordinates(seu, image = \"", img, "\")"
      ),
      fov_name = img
    ))
  }
  if (identical(source, "GetTissueCoordinates")) {
    return(list(
      seurat_path = "Seurat::GetTissueCoordinates(seu)",
      fov_name = NA_character_
    ))
  }
  if (grepl(",", source, fixed = TRUE)) {
    cols <- trimws(strsplit(source, ",", fixed = TRUE)[[1]])
    return(list(
      seurat_path = paste0(
        "seu@meta.data$", paste(cols, collapse = " / seu@meta.data$")
      ),
      fov_name = NA_character_
    ))
  }
  list(seurat_path = as.character(source), fov_name = NA_character_)
}

# Write spatial_config + optional 5-row coord head TSVs; return paths for logging.
write_spatial_provenance_outputs <- function(
  spatial_cfg,
  outdir,
  label,
  spatial_mode,
  spatial_coords_cli,
  spatial_ratio,
  spatial_tol,
  spatial_bin_um,
  interaction_range,
  contact_dependent,
  contact_range_applied,
  distance_use,
  scale_distance_cli,
  scale_distance_applied = NA_real_,
  k_min
) {
  path_info <- seurat_path_from_coord_source(spatial_cfg$source)
  seurat_path <- if (
    !is.null(spatial_cfg$seurat_path) && length(spatial_cfg$seurat_path) == 1L &&
      !is.na(spatial_cfg$seurat_path) && nzchar(spatial_cfg$seurat_path)
  ) {
    spatial_cfg$seurat_path
  } else {
    path_info$seurat_path
  }
  fov_name <- if (
    !is.null(spatial_cfg$fov_name) && length(spatial_cfg$fov_name) == 1L &&
      !is.na(spatial_cfg$fov_name) && nzchar(spatial_cfg$fov_name)
  ) {
    spatial_cfg$fov_name
  } else {
    path_info$fov_name
  }
  n_coords <- if (!is.null(spatial_cfg$cells)) {
    length(spatial_cfg$cells)
  } else {
    NA_integer_
  }
  ratio_out <- NA_real_
  tol_out <- NA_real_
  if (!is.null(spatial_cfg$spatial.factors)) {
    ratio_out <- spatial_cfg$spatial.factors$ratio
    tol_out <- spatial_cfg$spatial.factors$tol
  }
  cfg_df <- data.frame(
    coord_source = ifelse(is.na(spatial_cfg$source), "", spatial_cfg$source),
    seurat_path = ifelse(is.na(seurat_path), "", seurat_path),
    fov_name = ifelse(is.na(fov_name), "", fov_name),
    coord_units = ifelse(is.na(spatial_cfg$coord_units), "", spatial_cfg$coord_units),
    datatype = spatial_cfg$datatype,
    spatial_mode = spatial_mode,
    spatial_coords_cli = spatial_coords_cli,
    spatial_ratio = spatial_ratio,
    spatial_ratio_applied = ratio_out,
    spatial_tol = spatial_tol,
    spatial_tol_applied = tol_out,
    spatial_bin_um = spatial_bin_um,
    interaction_range = interaction_range,
    contact_dependent = contact_dependent,
    contact_range = ifelse(
      is.null(contact_range_applied) || length(contact_range_applied) != 1L ||
        !is.finite(contact_range_applied),
      "",
      as.character(contact_range_applied)
    ),
    distance_use = distance_use,
    scale_distance_cli = ifelse(
      is.finite(scale_distance_cli) && scale_distance_cli > 0,
      as.character(scale_distance_cli),
      "auto"
    ),
    scale_distance_applied = ifelse(
      is.finite(scale_distance_applied) && scale_distance_applied > 0,
      as.character(scale_distance_applied),
      ""
    ),
    k_min = k_min,
    n_cells_with_coords = n_coords,
    frac_valid = spatial_cfg$frac_valid,
    stringsAsFactors = FALSE
  )
  config_path <- file.path(outdir, paste0(label, "_spatial_config.tsv"))
  write_cellchat_tsv(cfg_df, config_path)

  if (identical(spatial_cfg$datatype, "spatial") &&
      !is.null(spatial_cfg$coordinates)) {
    coord_mat <- spatial_cfg$coordinates
    n_show <- min(5L, nrow(coord_mat))
    if (n_show > 0L) {
      head_df <- data.frame(
        cell_barcode = rownames(coord_mat)[seq_len(n_show)],
        x = coord_mat[seq_len(n_show), 1],
        y = coord_mat[seq_len(n_show), 2],
        stringsAsFactors = FALSE
      )
      write_cellchat_tsv(
        head_df,
        file.path(outdir, paste0(label, "_spatial_coord_head.tsv"))
      )
    }
  }

  list(
    config_path = config_path,
    seurat_path = seurat_path,
    n_coords = n_coords,
    frac_valid = spatial_cfg$frac_valid
  )
}

log_spatial_provenance <- function(prov) {
  if (length(prov$seurat_path) != 1L || is.na(prov$seurat_path) ||
      !nzchar(prov$seurat_path)) {
    message(
      "Spatial coordinate provenance: geometry not used (RNA mode) -> see ",
      prov$config_path
    )
    return(invisible(NULL))
  }
  fv <- prov$frac_valid
  fv_txt <- if (length(fv) == 1L && is.finite(fv)) {
    as.character(round(fv, 3))
  } else {
    "NA"
  }
  message(
    "Spatial coordinate provenance: ", prov$seurat_path,
    " (n=", prov$n_coords, ", frac_valid=", fv_txt,
    ") -> see ", prov$config_path
  )
  invisible(NULL)
}

# Decide whether to run CellChat spatial mode and return coordinates + factors.
resolve_spatial_cellchat <- function(
  seu,
  expr_assay,
  cells,
  spatial_mode,
  spatial_coords,
  spatial_ratio,
  spatial_tol,
  spatial_bin_um
) {
  mode <- tolower(trimws(spatial_mode))
  if (!mode %in% c("auto", "scrna", "spatial", "rna")) {
    stop("spatial.mode must be auto, scrna, or spatial; got: ", spatial_mode)
  }
  if (mode %in% c("scrna", "rna")) {
    return(list(
      datatype = "RNA",
      coordinates = NULL,
      spatial.factors = NULL,
      cells = cells,
      source = NA_character_,
      frac_valid = NA_real_,
      coord_units = NA_character_,
      seurat_path = NA_character_,
      fov_name = NA_character_
    ))
  }

  want_spatial <- mode == "spatial" ||
    (mode == "auto" && expr_assay == "Spatial")

  if (!want_spatial) {
    return(list(
      datatype = "RNA",
      coordinates = NULL,
      spatial.factors = NULL,
      cells = cells,
      source = NA_character_,
      frac_valid = NA_real_,
      coord_units = NA_character_,
      seurat_path = NA_character_,
      fov_name = NA_character_
    ))
  }

  ext <- extract_spatial_coordinates(seu, cells, spatial_coords)
  if (is.null(ext)) {
    if (mode == "spatial") {
      stop(
        "spatial.mode=spatial but no coordinates found. Set --spatial.coords ",
        "(e.g. seurat, array_row,array_col) or ensure seu@images FOV (slice1) exists."
      )
    }
    message(
      "spatial.mode=auto: no coordinates found; running CellChat as scRNA (no geometry)"
    )
    return(list(
      datatype = "RNA",
      coordinates = NULL,
      spatial.factors = NULL,
      cells = cells,
      source = NA_character_,
      frac_valid = NA_real_,
      coord_units = NA_character_,
      seurat_path = NA_character_,
      fov_name = NA_character_
    ))
  }

  ratio_use <- as.numeric(spatial_ratio)
  if (!is.finite(ratio_use) || ratio_use <= 0) {
    ratio_use <- 1
  }
  if (identical(ext$coord_units, "grid") && ratio_use == 1) {
    bin_um <- as.numeric(spatial_bin_um)
    if (is.finite(bin_um) && bin_um > 0) {
      ratio_use <- bin_um
      message(
        "Grid coordinates (", ext$source, "): spatial.ratio set to bin size ",
        ratio_use, " um"
      )
    }
  }
  sf <- build_spatial_factors(ratio_use, spatial_tol, spatial_bin_um)
  path_info <- seurat_path_from_coord_source(ext$source)
  list(
    datatype = "spatial",
    coordinates = ext$coordinates,
    spatial.factors = sf,
    cells = ext$cells,
    source = ext$source,
    frac_valid = ext$frac_valid,
    coord_units = ext$coord_units,
    seurat_path = path_info$seurat_path,
    fov_name = path_info$fov_name
  )
}

# Resolve contact.range for spatial runs (NULL = omit; CellChat uses its default).
resolve_contact_range <- function(
  contact_dependent,
  contact_range_cli,
  spatial_bin_um,
  is_spatial
) {
  if (!is_spatial || !isTRUE(contact_dependent)) {
    return(NULL)
  }
  if (is.finite(contact_range_cli) && contact_range_cli > 0) {
    return(as.numeric(contact_range_cli))
  }
  if (is.finite(spatial_bin_um) && spatial_bin_um > 0) {
    return(as.numeric(spatial_bin_um))
  }
  NULL
}

# Call computeCommunProb with only formals supported by the installed CellChat.
call_compute_commun_prob <- function(
  cellchat,
  type = "triMean",
  distance.use = TRUE,
  interaction.range = 250L,
  interaction.length = NULL,
  scale.distance = 0.01,
  k.min = 10L,
  contact.dependent = FALSE,
  contact.range = NULL
) {
  cc_formals <- names(formals(computeCommunProb))
  range_val <- interaction.range
  if ((!is.finite(range_val) || range_val <= 0L) &&
      !is.null(interaction.length) &&
      is.finite(interaction.length) && interaction.length > 0L) {
    range_val <- as.integer(interaction.length)
  }
  args <- list(
    object = cellchat,
    type = type,
    distance.use = distance.use,
    scale.distance = scale.distance,
    k.min = k.min
  )
  if ("interaction.range" %in% cc_formals) {
    args$interaction.range <- range_val
  } else if ("interaction.length" %in% cc_formals) {
    args$interaction.length <- range_val
  }
  if ("contact.dependent" %in% cc_formals) {
    args$contact.dependent <- isTRUE(contact.dependent)
  }
  if (isTRUE(contact.dependent) &&
      !is.null(contact.range) &&
      is.finite(contact.range) &&
      contact.range > 0 &&
      "contact.range" %in% cc_formals) {
    args$contact.range <- contact.range
  }
  args <- args[names(args) %in% cc_formals]
  if ("interaction.range" %in% names(args) ||
      "interaction.length" %in% names(args) ||
      "contact.range" %in% names(args)) {
    log_bits <- character()
    if ("interaction.range" %in% names(args)) {
      log_bits <- c(log_bits, paste0("interaction.range=", args$interaction.range))
    } else if ("interaction.length" %in% names(args)) {
      log_bits <- c(log_bits, paste0("interaction.length=", args$interaction.length))
    }
    if ("contact.dependent" %in% names(args)) {
      log_bits <- c(log_bits, paste0("contact.dependent=", args$contact.dependent))
    }
    if ("contact.range" %in% names(args)) {
      log_bits <- c(log_bits, paste0("contact.range=", args$contact.range))
    }
    log_bits <- c(log_bits, paste0("scale.distance=", args$scale.distance))
    message("computeCommunProb spatial args: ", paste(log_bits, collapse = ", "))
  }
  run_ccp <- function(a) {
    list(
      object = do.call(computeCommunProb, a),
      scale.distance = a$scale.distance
    )
  }
  tryCatch(
    run_ccp(args),
    error = function(e) {
      msg <- conditionMessage(e)
      if (!grepl("slighly smaller than", msg, fixed = TRUE)) {
        stop(e)
      }
      remainder <- sub(".*slighly smaller than\\s+", "", msg, perl = TRUE)
      cap_match <- regexpr("^[0-9]+\\.?[0-9]*", remainder, perl = TRUE)
      cap <- if (cap_match[1L] >= 1L) {
        suppressWarnings(as.numeric(substr(remainder, cap_match[1L], cap_match[1L] + attr(cap_match, "match.length") - 1L)))
      } else {
        NA_real_
      }
      if (!is.finite(cap) || cap <= 0) {
        stop(e)
      }
      scale_adj <- cap * 0.95
      message(
        "scale.distance=", args$scale.distance,
        " yields min scaled distance < 1; retrying with scale.distance=",
        signif(scale_adj, 4),
        " (CellChat suggests slightly below ", signif(cap, 4), ")"
      )
      args$scale.distance <- scale_adj
      run_ccp(args)
    }
  )
}

# Run CellChat 2.x inference: createCellChat through netAnalysis_computeCentrality.
# Returns list(cellchat = CellChat object, scale.distance.applied = numeric or NA).
run_cellchat_inference <- function(
  data.input,
  meta,
  group.by,
  db,
  min.cells.filter,
  workers,
  datatype = "RNA",
  coordinates = NULL,
  spatial.factors = NULL,
  distance.use = TRUE,
  interaction.range = 250L,
  scale.distance = 0.01,
  k.min = 10L,
  contact.dependent = FALSE,
  contact.range = NULL
) {
  if (workers > 1L) {
    message("future plan: multicore, workers = ", workers)
    plan("multicore", workers = workers)
  } else {
    plan("sequential")
  }

  meta <- ensure_meta_samples(meta)
  if (datatype == "spatial") {
    if (is.null(coordinates) || is.null(spatial.factors)) {
      stop("Internal error: spatial datatype requires coordinates and spatial.factors")
    }
    message(
      "createCellChat spatial: n coords = ", nrow(coordinates),
      ", ratio = ", spatial.factors$ratio,
      ", tol = ", spatial.factors$tol
    )
    cellchat <- createCellChat(
      object = data.input,
      meta = meta,
      group.by = group.by,
      datatype = "spatial",
      coordinates = coordinates,
      spatial.factors = spatial.factors
    )
  } else {
    cellchat <- createCellChat(
      object = data.input,
      meta = meta,
      group.by = group.by
    )
  }
  cellchat@DB <- db
  cellchat <- subsetData(cellchat)
  # Standard Wilcoxon (no presto required); install presto for do.fast = TRUE
  cellchat <- identifyOverExpressedGenes(cellchat, do.fast = TRUE)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  ccp_res <- call_compute_commun_prob(
    cellchat,
    type = "triMean",
    distance.use = distance.use,
    interaction.range = interaction.range,
    scale.distance = scale.distance,
    k.min = k.min,
    contact.dependent = contact.dependent,
    contact.range = contact.range
  )
  cellchat <- ccp_res$object
  scale.distance.applied <- ccp_res$scale.distance
  cellchat <- filterCommunication(cellchat, min.cells = min.cells.filter)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
  list(
    cellchat = cellchat,
    scale.distance.applied = scale.distance.applied
  )
}

# Write a CellChat results table as TSV (tab-separated, no quotes).
write_cellchat_tsv <- function(df, path) {
  utils::write.table(
    df,
    file = path,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
}

# Format subsetCommunication output: character source/target, record group.by column used.
format_communications_tsv <- function(comm, group.by) {
  if (is.null(comm) || nrow(comm) == 0) {
    return(comm)
  }
  out <- as.data.frame(comm, stringsAsFactors = FALSE)
  if ("source" %in% names(out)) {
    out$source <- as.character(out$source)
  }
  if ("target" %in% names(out)) {
    out$target <- as.character(out$target)
  }
  out$group_by_column <- group.by
  out
}

# Summarize pathway-level communication strength (sum of netP probability matrices).
# Returns data.frame with columns pathway, total_prob.
export_pathway_strength <- function(cellchat) {
  empty <- data.frame(pathway = character(), total_prob = numeric())
  if (is.null(cellchat@netP) || is.null(cellchat@netP$prob)) {
    return(empty)
  }
  probs <- cellchat@netP$prob
  pathways <- cellchat@netP$pathways
  sum_mat <- function(m) sum(m, na.rm = TRUE)

  # Named list of pathway matrices (classic CellChat layout)
  if (is.list(probs) && length(probs) > 0 && !is.null(names(probs)) && any(nzchar(names(probs)))) {
    return(data.frame(
      pathway = names(probs),
      total_prob = vapply(probs, sum_mat, numeric(1)),
      stringsAsFactors = FALSE
    ))
  }

  # Unnamed list aligned with netP$pathways
  if (is.list(probs) && length(pathways) > 0 && length(probs) == length(pathways)) {
    return(data.frame(
      pathway = pathways,
      total_prob = vapply(probs, sum_mat, numeric(1)),
      stringsAsFactors = FALSE
    ))
  }

  # 3D array: pathways x cell groups x cell groups (CellChat 2.x)
  if (length(pathways) > 0 && is.array(probs) && length(dim(probs)) == 3L &&
      dim(probs)[1L] == length(pathways)) {
    totals <- apply(probs, 1L, sum_mat)
    return(data.frame(
      pathway = pathways,
      total_prob = as.numeric(totals),
      stringsAsFactors = FALSE
    ))
  }

  message(
    "export_pathway_strength: skipping unrecognized netP$prob structure (",
    paste(class(probs), collapse = "/"),
    if (is.array(probs)) paste0(", dim=", paste(dim(probs), collapse = "x")) else paste0(", length=", length(probs)),
    ")"
  )
  empty
}

# True if plot file exists and is non-trivial (avoids logging corrupt empty PDFs).
plot_ok <- function(path, min_bytes = 2048L) {
  if (!file.exists(path)) {
    return(FALSE)
  }
  sz <- file.info(path)$size
  if (is.na(sz) || sz < min_bytes) {
    return(FALSE)
  }
  if (grepl("\\.pdf$", path, ignore.case = TRUE)) {
    pages <- tryCatch(
      {
        out <- system2("pdfinfo", shQuote(path), stdout = TRUE, stderr = FALSE)
        line <- out[grep("^Pages:", out)]
        if (length(line) == 0L) {
          NA_integer_
        } else {
          as.integer(sub("^Pages:\\s*", "", line[1L]))
        }
      },
      warning = function(w) NA_integer_,
      error = function(e) NA_integer_
    )
    if (!is.na(pages) && pages < 1L) {
      return(FALSE)
    }
  }
  TRUE
}

log_plot_written <- function(path) {
  if (plot_ok(path)) {
    message("Wrote ", path)
  } else {
    if (file.exists(path)) {
      unlink(path)
    }
    warning("Plot skipped or empty: ", path, call. = FALSE)
  }
}

safe_close_device <- function() {
  while (grDevices::dev.cur() > 1L) {
    grDevices::dev.off()
  }
}

# CellChat 2.x plot helpers return ggplot / ComplexHeatmap objects without drawing.
render_cellchat_visual <- function(x) {
  if (is.null(x)) {
    return(invisible(NULL))
  }
  if (inherits(x, "ggplot")) {
    print(x)
    return(invisible(x))
  }
  if (requireNamespace("ComplexHeatmap", quietly = TRUE) &&
      inherits(x, "Heatmap")) {
    ComplexHeatmap::draw(x)
    return(invisible(x))
  }
  print(x)
  invisible(x)
}

# Circle plot PDF; bubble + signaling-role heatmaps as PNG.
save_plots <- function(cellchat, outdir, label) {
  groupSize <- as.numeric(table(cellchat@idents))

  pdf_path <- file.path(outdir, paste0(label, "_net_circle.pdf"))
  grDevices::pdf(pdf_path, width = 12, height = 6)
  par(mfrow = c(1, 2), xpd = TRUE)
  netVisual_circle(
    cellchat@net$count,
    vertex.weight = groupSize,
    weight.scale = TRUE,
    label.edge = FALSE,
    title.name = "Number of interactions"
  )
  netVisual_circle(
    cellchat@net$weight,
    vertex.weight = groupSize,
    weight.scale = TRUE,
    label.edge = FALSE,
    title.name = "Interaction strength"
  )
  safe_close_device()
  log_plot_written(pdf_path)

  pathways <- cellchat@netP$pathways
  if (length(pathways) > 0) {
    n_show <- min(10L, length(pathways))
    pw <- pathways[seq_len(n_show)]
    bubble_png <- file.path(outdir, paste0(label, "_net_bubble_top_pathways.png"))
    bubble_res <- tryCatch(
      {
        bubble_obj <- netVisual_bubble(
          cellchat,
          sources.use = NULL,
          targets.use = NULL,
          signaling = pw
        )
        if (!inherits(bubble_obj, "ggplot")) {
          stop("netVisual_bubble did not return a ggplot object")
        }
        if (requireNamespace("ggplot2", quietly = TRUE)) {
          ggplot2::ggsave(
            bubble_png,
            plot = bubble_obj,
            width = 10,
            height = 8,
            dpi = 300,
            limitsize = FALSE
          )
        } else {
          grDevices::png(bubble_png, width = 3000, height = 2400, res = 300)
          render_cellchat_visual(bubble_obj)
          safe_close_device()
        }
        list(
          ok = TRUE,
          err = NA_character_,
          obj_class = paste(class(bubble_obj), collapse = ",")
        )
      },
      error = function(e) {
        safe_close_device()
        if (file.exists(bubble_png)) {
          unlink(bubble_png)
        }
        list(ok = FALSE, err = conditionMessage(e), obj_class = NA_character_)
      }
    )
    if (isTRUE(bubble_res$ok)) {
      log_plot_written(bubble_png)
    } else {
      warning(
        "Bubble plot skipped: ",
        bubble_res$err,
        call. = FALSE
      )
    }

    n_groups <- length(levels(cellchat@idents))
    png_h <- max(1600L, 120L * n_show)
    png_w <- max(2000L, 80L * max(n_groups, 5L))
    hm_path <- file.path(outdir, paste0(label, "_signaling_role_heatmap.png"))
    hm_res <- tryCatch(
      {
        grDevices::png(hm_path, width = png_w, height = png_h, res = 300)
        hm_obj <- netAnalysis_signalingRole_heatmap(
          cellchat,
          signaling = pw,
          width = 8,
          height = 10
        )
        render_cellchat_visual(hm_obj)
        safe_close_device()
        list(
          ok = plot_ok(hm_path),
          err = NA_character_,
          obj_class = paste(class(hm_obj), collapse = ",")
        )
      },
      error = function(e) {
        safe_close_device()
        if (file.exists(hm_path)) {
          unlink(hm_path)
        }
        message("signalingRole_heatmap skipped: ", conditionMessage(e))
        list(ok = FALSE, err = conditionMessage(e), obj_class = NA_character_)
      }
    )
    hm_ok <- isTRUE(hm_res$ok)
    if (hm_ok) {
      message("Wrote ", hm_path)
    } else if (file.exists(hm_path)) {
      unlink(hm_path)
      warning("Plot skipped or empty: ", hm_path, call. = FALSE)
    }
  }
}

# Main script flow ----
# load RDS -> log split layers -> apply_subset -> filter_and_downsample_groups ->
# prepare_expression_for_cellchat -> (dry.run: group_sizes only) or run_cellchat_inference ->
# save RDS/tables/plots

if (plots.only) {
  cc_path <- if (nzchar(cellchat_rds)) {
    cellchat_rds
  } else {
    file.path(outdir, paste0(label, "_cellchat.rds"))
  }
  if (!file.exists(cc_path)) {
    stop("CellChat RDS not found: ", cc_path)
  }
  if (!nzchar(label)) {
    label <- sub("_cellchat\\.rds$", "", basename(cc_path))
  }
  message("plots.only: loading ", cc_path)
  cellchat <- readRDS(cc_path)
  save_plots(cellchat, outdir, label)
  message("Done. Plots in ", outdir)
  quit(status = 0)
}

message("Loading ", rds_path)
seu <- load_seurat_rds(rds_path)
message("Cells: ", ncol(seu), " | Assays: ", paste(Assays(seu), collapse = ", "))
expr_assay <- resolve_expression_assay(seu, assay)
message("Expression assay for CellChat: ", expr_assay)
log_split_layer_batches(seu, expr_assay)

seu <- apply_subset(seu)

fd <- filter_and_downsample_groups(
  seu,
  group.by,
  min.cells.group,
  max.cells.per.group,
  seed
)
seu <- fd$seu
group_sizes <- fd$group_sizes

message("Groups (", group.by, ") after QC:")
print(group_sizes)

prep <- prepare_expression_for_cellchat(seu, expr_assay)
seu <- prep$seu
data.input <- prep$data.input
meta <- seu@meta.data
meta[[group.by]] <- meta_group_labels(seu, group.by)

effective_bin_um <- suppressWarnings(as.numeric(spatial_bin_um))
if (!is.finite(effective_bin_um) || effective_bin_um <= 0) {
  effective_bin_um <- 0
}
inferred_um <- infer_bin_um_from_name(label, file)
if (is.finite(inferred_um) && inferred_um > 0) {
  if (effective_bin_um <= 0) {
    effective_bin_um <- inferred_um
    message("Inferred spatial.bin.um = ", effective_bin_um, " from filename")
  } else if (effective_bin_um < inferred_um) {
    message(
      "Replacing spatial.bin.um ", effective_bin_um,
      " with ", inferred_um, " inferred from filename"
    )
    effective_bin_um <- inferred_um
  }
}

img_names <- tryCatch(Seurat::Images(seu), error = function(e) character())
if (length(img_names) > 0L) {
  message("Seurat images (FOV): ", paste(img_names, collapse = ", "))
} else {
  message("Seurat images (FOV): none")
}

spatial_cfg <- resolve_spatial_cellchat(
  seu = seu,
  expr_assay = expr_assay,
  cells = colnames(data.input),
  spatial_mode = spatial.mode,
  spatial_coords = spatial.coords,
  spatial_ratio = spatial_ratio,
  spatial_tol = spatial_tol,
  spatial_bin_um = effective_bin_um
)
if (!identical(spatial_cfg$cells, colnames(data.input))) {
  keep <- spatial_cfg$cells
  message(
    "Aligning expression to ", length(keep), " cells with valid coordinates ",
    "(dropped ", ncol(data.input) - length(keep), ")"
  )
  data.input <- data.input[, keep, drop = FALSE]
  meta <- meta[keep, , drop = FALSE]
  seu <- subset(seu, cells = keep)
  meta[[group.by]] <- meta_group_labels(seu, group.by)
}

contact_range_cli <- if (is.finite(contact.range) && contact.range > 0) {
  contact.range
} else {
  0
}
contact_range_applied <- resolve_contact_range(
  contact_dependent = contact.dependent,
  contact_range_cli = contact_range_cli,
  spatial_bin_um = effective_bin_um,
  is_spatial = identical(spatial_cfg$datatype, "spatial")
)

spatial_prov <- write_spatial_provenance_outputs(
  spatial_cfg = spatial_cfg,
  outdir = outdir,
  label = label,
  spatial_mode = spatial.mode,
  spatial_coords_cli = spatial.coords,
  spatial_ratio = spatial_ratio,
  spatial_tol = spatial_tol,
  spatial_bin_um = effective_bin_um,
  interaction_range = interaction.range,
  contact_dependent = contact.dependent,
  contact_range_applied = contact_range_applied,
  distance_use = distance.use,
  scale_distance_cli = scale_distance_cli,
  scale_distance_applied = NA_real_,
  k_min = k.min
)
log_spatial_provenance(spatial_prov)

if (dry.run) {
  message(
    "dry.run: ", expr_assay, " prepared; ncol(data) = ", ncol(data.input),
    " nrow = ", nrow(data.input)
  )
  message(
    "dry.run: CellChat datatype = ", spatial_cfg$datatype,
    if (spatial_cfg$datatype == "spatial") {
      paste0(
        " (coords from ", spatial_cfg$source,
        ", frac_valid=", round(spatial_cfg$frac_valid, 3),
        ", ratio=", spatial_cfg$spatial.factors$ratio,
        ", tol=", spatial_cfg$spatial.factors$tol,
        " um, interaction.range=", interaction.range,
        " um, contact.dependent=", contact.dependent,
        if (!is.null(contact_range_applied)) {
          paste0(", contact.range=", contact_range_applied)
        } else {
          ""
        },
        ", scale.distance=", format_scale_distance_cli(scale_distance_cli),
        ", distance.use=", distance.use, ")"
      )
    } else {
      ""
    }
  )
  message("dry.run: stopping before CellChat inference")
  write_cellchat_tsv(
    group_sizes,
    file.path(outdir, paste0(label, "_group_sizes.tsv"))
  )
  quit(status = 0)
}

if (nrow(group_sizes) < 2L) {
  stop("Need at least 2 cell groups after filtering; got ", nrow(group_sizes))
}

db <- cellchat_db(species)
message(
  "Running CellChat (", species, ", group.by=", group.by,
  ", datatype=", spatial_cfg$datatype, ")..."
)
if (spatial_cfg$datatype == "spatial") {
  message(
    "Spatial params: coords=", spatial_cfg$source,
    ", ratio=", spatial_cfg$spatial.factors$ratio,
    ", tol=", spatial_cfg$spatial.factors$tol,
    " um, interaction.range=", interaction.range,
    ", contact.dependent=", contact.dependent,
    if (!is.null(contact_range_applied)) {
      paste0(", contact.range=", contact_range_applied)
    } else {
      ""
    },
    ", scale.distance=", format_scale_distance_cli(scale_distance_cli),
    " (first attempt ", scale.distance, ")",
    ", k.min=", k.min,
    ", distance.use=", distance.use
  )
}
inference_res <- run_cellchat_inference(
  data.input = data.input,
  meta = meta,
  group.by = group.by,
  db = db,
  min.cells.filter = min.cells.filter,
  workers = workers,
  datatype = spatial_cfg$datatype,
  coordinates = spatial_cfg$coordinates,
  spatial.factors = spatial_cfg$spatial.factors,
  distance.use = distance.use,
  interaction.range = interaction.range,
  scale.distance = scale.distance,
  k.min = k.min,
  contact.dependent = contact.dependent,
  contact.range = contact_range_applied
)
cellchat <- inference_res$cellchat
scale.distance.applied <- inference_res$scale.distance.applied
if (identical(spatial_cfg$datatype, "spatial") &&
    is.finite(scale.distance.applied)) {
  message("scale.distance applied: ", scale.distance.applied)
  write_spatial_provenance_outputs(
    spatial_cfg = spatial_cfg,
    outdir = outdir,
    label = label,
    spatial_mode = spatial.mode,
    spatial_coords_cli = spatial.coords,
    spatial_ratio = spatial_ratio,
    spatial_tol = spatial_tol,
    spatial_bin_um = effective_bin_um,
    interaction_range = interaction.range,
    contact_dependent = contact.dependent,
    contact_range_applied = contact_range_applied,
    distance_use = distance.use,
    scale_distance_cli = scale_distance_cli,
    scale_distance_applied = scale.distance.applied,
    k_min = k.min
  )
}

saveRDS(cellchat, file = file.path(outdir, paste0(label, "_cellchat.rds")))

comm <- subsetCommunication(cellchat)
if (!is.null(comm) && nrow(comm) > 0) {
  comm_out <- format_communications_tsv(comm, group.by)
  write_cellchat_tsv(
    comm_out,
    file.path(outdir, paste0(label, "_communications.tsv"))
  )
}

pw_df <- export_pathway_strength(cellchat)
write_cellchat_tsv(
  pw_df,
  file.path(outdir, paste0(label, "_pathway_strength.tsv"))
)

write_cellchat_tsv(
  group_sizes,
  file.path(outdir, paste0(label, "_group_sizes.tsv"))
)

save_plots(cellchat, outdir, label)
message("Done. Outputs in ", outdir)
