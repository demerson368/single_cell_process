library(Seurat)
library(ggplot2)
library(readxl)
library(GetoptLong)

#plot umap of cell_type column in seurat object. WARNING: script is assuming cell types from mm.brain.v2.xlsx
#(Sheet1 cellName column)


setwd("/research/groups/mackgrp/home/demerson/single_cell_process/")


mmv2_ref_dir <- "/research/groups/mackgrp/home/demerson/CellTypeEstimate/db/"
mmv2_file <- paste0(mmv2_ref_dir,"mm.brain.v2.xlsx")

mmv2_reference <- read_excel(mmv2_file, sheet = "Sheet1")

mmv2_cell_names <- unique(mmv2_reference$cellName)
subclass_cols <- setNames(
  grDevices::colorRampPalette(c(
    "#F21D1D", "#F23F1D", "#F2601D", "#F2821D", "#F2A41D", "#F2C51D",
    "#F2E71D", "#DCF21D", "#BAF21D", "#98F21D", "#77F21D", "#55F21D",
    "#34F21D", "#1DF228", "#1DF24A", "#1DF26C", "#1DF28D", "#1DF2AF",
    "#1DF2D1", "#1DF2F2", "#1DD1F2", "#1DAFF2", "#1D8DF2", "#1D6CF2",
    "#1D4AF2", "#1D28F2", "#341DF2", "#551DF2", "#771DF2", "#981DF2",
    "#BA1DF2", "#DC1DF2", "#F21DE7", "#F21DC5", "#F21DA4", "#F21D82",
    "#F21D60", "#F21D3F"
  ))(length(mmv2_cell_names)),
  mmv2_cell_names
)

make_subclass_cols_n <- function(seu, group = "cell_type", base_cols = subclass_cols) {
  cell_counts <- sort(table(seu[[group]][, 1]), decreasing = TRUE)
  labels_n <- paste0(names(cell_counts), " (n=", cell_counts, ")")
  cols <- base_cols[names(cell_counts)]
  names(cols) <- labels_n
  list(
    cols = cols,
    labels = labels_n,
    counts = cell_counts
  )
}

dir <- "/Volumes/groups/mackgrp/home/common/Analysis/seqData.Tuyu/RABV_scRNAseq_202507/Dan_Emerson_analysis/merged_comprehensive_v1/"
file <- "integrated_comprehensive_v1_mmv2_ambient_corrected_v2_mito_doublet_removal_SCT_update.rds"


GetoptLong(
    "dir=s",       "directory of seurat obj",
    "file=s",         "seurat object .rds"
)
label <- sub("\\.rds$", "", file)
file <- paste0(dir,file)

seu_final <- LoadSeuratRds(file)
pal <- make_subclass_cols_n(seu_final)
seu_final$cell_type_n <- factor(
  paste0(seu_final$cell_type, " (n=", pal$counts[seu_final$cell_type], ")"),
  levels = pal$labels
)
p <- DimPlot(seu_final, reduction = "umap", group.by = "cell_type_n",
             label = TRUE, label.size = 4, cols = pal$cols, repel = TRUE) +
  NoLegend()

legend_df <- data.frame(
  cell = factor(pal$labels, levels = pal$labels),
  x = 1,
  y = seq_along(pal$labels)
)
p_legend <- ggplot(legend_df, aes(x, y, color = cell)) +
  geom_point(size = 2) +
  scale_color_manual(values = pal$cols, name = "cell_type") +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 6),
    legend.text = element_text(size = 4),
    legend.key.size = unit(0.2, "cm"),
    legend.spacing.y = unit(0.05, "cm")
  ) +
  guides(color = guide_legend(override.aes = list(size = 2), ncol = 1))

legend_grob <- ggplotGrob(p_legend)
legend_idx <- which(grepl("^guide-box", legend_grob$layout$name))
if (length(legend_idx) == 0) {
  stop("Could not extract legend from plot")
}
legend_only <- legend_grob$grobs[[legend_idx[1]]]

output <- paste0(dir, "umap_", label, ".png")
ggsave(filename = output, plot = p, width = 10, height = 8, dpi = 300)

legend_output <- paste0(dir, "umap_", label, "_legend.png")
ggsave(
  filename = legend_output,
  plot = legend_only,
  width = 4,
  height = max(8, 0.12 * length(pal$labels)),
  dpi = 300,
  limitsize = FALSE
)





