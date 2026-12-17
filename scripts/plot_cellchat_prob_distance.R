#!/usr/bin/env Rscript
# Plot CellChat communication probability vs cluster-level source–target distance.
#
# Run after spatial CellChat (run_cellchat_merged.R). Each point is one L–R row for a
# (source, target) cell group pair. distance_um is the same for all L–R pairs sharing
# that source/target (CellChat cluster geometry), not bin-to-bin distance.
#
# Examples:
#   Rscript scripts/plot_cellchat_prob_distance.R \
#     --cellchat.rds /path/out/spatial_sample_cellchat.rds \
#     --ligand Col1a1 --receptor Sdc4 --log.prob 1
#
#   Rscript scripts/plot_cellchat_prob_distance.R \
#     --cellchat.rds /path/out/spatial_sample_cellchat.rds \
#     --all.pairs 1 --pathway COLLAGEN

suppressPackageStartupMessages({
  library(CellChat)
  library(ggplot2)
  library(GetoptLong)
})

cellchat_rds <- ""
communications <- ""
outdir <- ""
label <- ""
ligand <- ""
receptor <- ""
pathway <- ""
source_filter <- ""
target_filter <- ""
all_pairs <- 0L
log_prob <- 1L
min_prob <- 0

suppressWarnings(GetoptLong(
  "cellchat_rds|cellchat.rds=s", "CellChat .rds from spatial run (required)",
  "communications=s", "communications TSV (default: same dir as RDS, label_communications.tsv)",
  "outdir=s", "output directory (default: dirname of cellchat.rds)",
  "label=s", "output prefix (default: stem of *_cellchat.rds)",
  "ligand=s", "ligand symbol for one pair (with --receptor)",
  "receptor=s", "receptor symbol for one pair (with --ligand)",
  "all_pairs|all.pairs=i", "1 = plot all L–R pairs after filters (default: 0)",
  "pathway=s", "optional filter on pathway_name column",
  "source_filter|source=s", "optional filter on source group",
  "target_filter|target=s", "optional filter on target group",
  "log_prob|log.prob=i", "1 = log10(prob) on y-axis (default: 1)",
  "min_prob|min.prob=f", "drop rows with prob below this (default: 0)"
))

if (!nzchar(cellchat_rds)) {
  stop("Required: --cellchat.rds")
}
if (!file.exists(cellchat_rds)) {
  stop("CellChat RDS not found: ", cellchat_rds)
}

pair_mode <- nzchar(trimws(ligand)) && nzchar(trimws(receptor))
all_mode <- all_pairs != 0L
if (pair_mode + all_mode != 1L) {
  stop("Specify exactly one mode: (--ligand AND --receptor) OR --all.pairs 1")
}

if (!nzchar(label)) {
  base <- basename(cellchat_rds)
  label <- sub("_cellchat\\.rds$", "", base, ignore.case = TRUE)
  if (identical(label, base)) {
    label <- sub("\\.rds$", "", base, ignore.case = TRUE)
  }
}

if (!nzchar(outdir)) {
  outdir <- dirname(normalizePath(cellchat_rds, mustWork = FALSE))
}
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

if (!nzchar(communications)) {
  communications <- file.path(outdir, paste0(label, "_communications.tsv"))
}

normalize_gene <- function(x) {
  toupper(trimws(as.character(x)))
}

# Cluster distance matrix -> long data.frame(source, target, distance_um).
extract_cluster_distance <- function(cellchat) {
  imgs <- cellchat@images
  if (is.null(imgs)) {
    return(NULL)
  }
  dist_mat <- imgs$distance
  if (is.null(dist_mat)) {
    dist_mat <- imgs$d.spatial
  }
  if (is.null(dist_mat) || length(dist_mat) == 0L) {
    return(NULL)
  }
  if (!is.matrix(dist_mat) && !is.data.frame(dist_mat)) {
    dist_mat <- as.matrix(dist_mat)
  }
  rn <- rownames(dist_mat)
  cn <- colnames(dist_mat)
  if (is.null(rn) || is.null(cn)) {
    stop("Distance matrix has no row/column names (source/target labels)")
  }
  long <- as.data.frame(as.table(dist_mat), stringsAsFactors = FALSE)
  names(long) <- c("source", "target", "distance_um")
  long$source <- as.character(long$source)
  long$target <- as.character(long$target)
  long$distance_um <- as.numeric(long$distance_um)
  long[!is.finite(long$distance_um), "distance_um"] <- NA_real_
  long
}

assert_spatial_cellchat <- function(cellchat) {
  dt <- cellchat@options$datatype
  if (length(dt) != 1L || is.na(dt) || !identical(as.character(dt), "spatial")) {
    stop(
      "CellChat object is not spatial (options$datatype = ",
      paste(dt, collapse = ", "),
      "). prob vs distance requires a spatial CellChat run."
    )
  }
}

load_communications_table <- function(cellchat, comm_path) {
  if (nzchar(comm_path) && file.exists(comm_path)) {
    message("Loading communications from ", comm_path)
    comm <- utils::read.delim(comm_path, stringsAsFactors = FALSE)
  } else {
    message("communications TSV not found; using subsetCommunication(cellchat)")
    comm <- subsetCommunication(cellchat)
    if (is.null(comm) || nrow(comm) == 0L) {
      stop("No communications in RDS and no TSV at: ", comm_path)
    }
    comm <- as.data.frame(comm, stringsAsFactors = FALSE)
  }
  req <- c("source", "target", "prob")
  miss <- setdiff(req, names(comm))
  if (length(miss) > 0L) {
    stop("communications table missing columns: ", paste(miss, collapse = ", "))
  }
  comm$source <- as.character(comm$source)
  comm$target <- as.character(comm$target)
  comm$prob <- as.numeric(comm$prob)
  if ("ligand" %in% names(comm)) {
    comm$ligand <- as.character(comm$ligand)
  }
  if ("receptor" %in% names(comm)) {
    comm$receptor <- as.character(comm$receptor)
  }
  comm
}

merge_comm_distance <- function(comm, dist_df) {
  out <- merge(comm, dist_df, by = c("source", "target"), all.x = FALSE, all.y = FALSE)
  if (nrow(out) == 0L) {
    stop(
      "No rows after joining communications with distances. ",
      "Check that source/target labels match between TSV and RDS."
    )
  }
  out$autocrine <- out$source == out$target
  out
}

apply_filters <- function(
  df,
  ligand = "",
  receptor = "",
  pathway = "",
  source_filter = "",
  target_filter = "",
  min_prob = 0
) {
  if (is.finite(min_prob) && min_prob > 0) {
    df <- df[is.finite(df$prob) & df$prob >= min_prob, , drop = FALSE]
  }
  if (nzchar(pathway) && "pathway_name" %in% names(df)) {
    pw <- trimws(pathway)
    df <- df[!is.na(df$pathway_name) & df$pathway_name == pw, , drop = FALSE]
  }
  if (nzchar(source_filter)) {
    sf <- trimws(source_filter)
    df <- df[df$source == sf, , drop = FALSE]
  }
  if (nzchar(target_filter)) {
    tf <- trimws(target_filter)
    df <- df[df$target == tf, , drop = FALSE]
  }
  if (nzchar(ligand) && "ligand" %in% names(df)) {
    lg <- normalize_gene(ligand)
    df <- df[normalize_gene(df$ligand) == lg, , drop = FALSE]
  }
  if (nzchar(receptor) && "receptor" %in% names(df)) {
    rc <- normalize_gene(receptor)
    df <- df[normalize_gene(df$receptor) == rc, , drop = FALSE]
  }
  df
}

write_tsv <- function(df, path) {
  utils::write.table(
    df,
    file = path,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
}

plot_prob_distance <- function(
  df,
  title,
  log_prob = TRUE,
  color_by = "pathway_name",
  facet_interactions = FALSE,
  facet_cap = 30L
) {
  if (nrow(df) == 0L) {
    stop("No rows to plot after filtering")
  }
  plot_df <- df
  if (isTRUE(log_prob)) {
    plot_df$y_val <- log10(pmax(plot_df$prob, .Machine$double.xmin))
    y_lab <- "log10(communication prob)"
  } else {
    plot_df$y_val <- plot_df$prob
    y_lab <- "Communication prob"
  }
  color_col <- NULL
  if (color_by %in% names(plot_df)) {
    n_unique <- length(unique(plot_df[[color_by]][!is.na(plot_df[[color_by]])]))
    if (n_unique > 1L) {
      color_col <- color_by
    }
  }
  p <- ggplot(plot_df, aes(x = .data$distance_um, y = .data$y_val))
  if (!is.null(color_col)) {
    p <- p + aes(color = .data[[color_col]])
  }
  p <- p +
    geom_point(alpha = 0.75, size = 2.5) +
    labs(
      title = title,
      x = "Cluster center distance (um)",
      y = y_lab,
      color = if (!is.null(color_col)) color_col else NULL
    ) +
    theme_bw(base_size = 11)
  if (isTRUE(facet_interactions) && "interaction_name" %in% names(plot_df)) {
    n_inter <- length(unique(plot_df$interaction_name))
    if (n_inter > 1L && n_inter <= facet_cap) {
      p <- p + facet_wrap(~ interaction_name, scales = "free_y")
    }
  }
  p
}

message("Loading ", cellchat_rds)
cellchat <- readRDS(cellchat_rds)
assert_spatial_cellchat(cellchat)

dist_df <- extract_cluster_distance(cellchat)
if (is.null(dist_df) || nrow(dist_df) == 0L) {
  stop(
    "No cluster distance matrix in cellchat@images$distance (or d.spatial). ",
    "Was computeCommunProb run in spatial mode with distance.use = TRUE?"
  )
}

comm <- load_communications_table(cellchat, communications)
merged <- merge_comm_distance(comm, dist_df)

merged_path <- file.path(outdir, paste0(label, "_comm_with_distance.tsv"))
write_tsv(merged, merged_path)
message("Wrote ", merged_path, " (n = ", nrow(merged), " rows)")

plot_df <- apply_filters(
  merged,
  ligand = if (pair_mode) ligand else "",
  receptor = if (pair_mode) receptor else "",
  pathway = pathway,
  source_filter = source_filter,
  target_filter = target_filter,
  min_prob = min_prob
)

if (pair_mode) {
  slug <- paste0(normalize_gene(ligand), "_", normalize_gene(receptor))
  plot_title <- paste0("Prob vs distance: ", ligand, " -> ", receptor)
  out_stub <- paste0(label, "_prob_vs_distance_", slug)
} else {
  plot_title <- "Prob vs distance: all L–R pairs"
  if (nzchar(pathway)) {
    plot_title <- paste0(plot_title, " (", pathway, ")")
  }
  out_stub <- paste0(label, "_prob_vs_distance_all")
}

use_log <- log_prob != 0L
p <- plot_prob_distance(
  plot_df,
  title = plot_title,
  log_prob = use_log,
  color_by = "pathway_name",
  facet_interactions = all_mode
)

png_path <- file.path(outdir, paste0(out_stub, ".png"))
pdf_path <- file.path(outdir, paste0(out_stub, ".pdf"))
ggplot2::ggsave(png_path, plot = p, width = 9, height = 6, dpi = 300)
ggplot2::ggsave(pdf_path, plot = p, width = 9, height = 6)
message("Wrote ", png_path)
message("Wrote ", pdf_path)

message(
  "Plot rows: ", nrow(plot_df),
  " | distance_um range: ",
  paste(range(plot_df$distance_um, na.rm = TRUE), collapse = " – ")
)
if (pair_mode && nrow(plot_df) > 0L) {
  top <- plot_df[order(-plot_df$prob), , drop = FALSE][1L, , drop = FALSE]
  message(
    "Top prob: ", signif(top$prob, 3),
    " (", top$source, " -> ", top$target,
    ", distance_um = ", signif(top$distance_um, 4), ")"
  )
}

invisible(list(
  comm_with_distance = merged_path,
  plot_png = png_path,
  plot_pdf = pdf_path,
  n_plot_rows = nrow(plot_df)
))
