library(Seurat)
library(ggplot2)
library(readxl)
library(GetoptLong)

#plot umap of cell_type column in seurat object. WARNING: script is assuming class + immune subclass from allen 
#(Yao_et_al_mouse_format_addendum.xlsx)


setwd("/research/groups/mackgrp/home/demerson/single_cell_process/")


allen_ref_dir <- "/research/groups/mackgrp/home/demerson/CellTypeEstimate/db/"
allen_file <- paste0(allen_ref_dir,"Yao_et_al_mouse_format_addendum.xlsx")

allen_reference <- read_excel(allen_file, sheet = "subsclass_immune")

subclass_cols <- c(
  "IT-ET Glut"     = "#F21D1D",
  "NP-CT-L6b Glut" = "#F23F1D",
  "OB-CR Glut"     = "#F2601D",
  "DG-IMN Glut"    = "#F2821D",
  "OB-IMN GABA"    = "#F2A41D",
  "CTX-CGE GABA"   = "#F2C51D",
  "CTX-MGE GABA"   = "#F2E71D",
  "CNU-MGE GABA"   = "#DCF21D",
  "CNU-LGE GABA"   = "#BAF21D",
  "CNU-HYa GABA"   = "#98F21D",
  "LSX GABA"       = "#77F21D",
  "HY GABA"        = "#55F21D",
  "CNU-HYa Glut"   = "#34F21D",
  "HY Glut"        = "#1DF228",
  "HY Gnrh1 Glut"  = "#1DF24A",
  "HY MM Glut"     = "#1DF26C",
  "MH-LH Glut"     = "#1DF28D",
  "TH Glut"        = "#1DF2AF",
  "MB Glut"        = "#1DF2D1",
  "MB GABA"        = "#1DF2F2",
  "MB Dopa"        = "#1DD1F2",
  "MB-HB Sero"     = "#1DAFF2",
  "P Glut"         = "#1D8DF2",
  "MY Glut"        = "#1D6CF2",
  "Pineal Glut"    = "#1D4AF2",
  "P GABA"         = "#1D28F2",
  "MY GABA"        = "#341DF2",
  "CB GABA"        = "#551DF2",
  "CB Glut"        = "#771DF2",
  "Astro-Epen"     = "#981DF2",
  "OPC-Oligo"      = "#BA1DF2",
  "OEC"            = "#DC1DF2",
  "Vascular"       = "#F21DE7",
  "Microglia NN"   = "#F21DC5",
  "BAM NN"         = "#F21DA4",
  "Monocytes NN"   = "#F21D82",
  "DC NN"          = "#F21D60",
  "Lymphoid NN"    = "#F21D3F"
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

dir <- "/Volumes/groups/mackgrp/home/common/Analysis/seqData.Tuyu/RABV_scRNAseq_202507/Dan_Emerson_analysis/merged_dJ33_J51_D87_J58_J59_J61_D85_J52_J53/"
file <- "integrated_dJ33_J51_D87_J58_J59_J61_D85_J52_J53_ambient_corrected_v2_mito_doublet_removal_SCT_update.rds"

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
             label = TRUE, label.size = 4, cols = pal$cols, repel = TRUE)

output <- paste0(dir,"umap_",label,".png")
ggsave(filename = output,plot = p,width = 10,height = 8,dpi = 300)





