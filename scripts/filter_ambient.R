library(SoupX)

# build SoupX object from Cell Ranger dirs
sc <- load10X(
  rawDir      = "path/to/outs/raw_feature_bc_matrix",
  filtDir     = "path/to/outs/filtered_feature_bc_matrix"
)

# optionally use Seurat clusters to refine contamination estimate
seu <- LoadSeuratRds("J58_GFP/outs/J58_GFP.rds")
seu <- NormalizeData(seu)
seu <- FindVariableFeatures(seu)
seu <- ScaleData(seu)
seu <- RunPCA(seu)
seu <- FindNeighbors(seu, dims = 1:20)
seu <- FindClusters(seu, resolution = 0.5)

sc <- setClusters(sc, setNames(
  object = seu$seurat_clusters,
  nm     = colnames(seu)
))

sc <- autoEstCont(sc)
clean_counts <- adjustCounts(sc)

# replace counts in Seurat with decontaminated matrix
seu[["RNA"]]@counts <- clean_counts
seu <- NormalizeData(seu)  # re-normalize after replacement


