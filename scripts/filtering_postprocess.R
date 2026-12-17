library(Seurat)
library(SoupX)
library(DoubletFinder)
library(DropletQC)
library(GetoptLong)
library(ggplot2)


# Non-interactive graphics settings for HPC
#Increase future globals limit to 3GB - seurat obj = 500 mb
options(future.globals.maxSize = 3 * 1024^3,bitmapType = "cairo")
pdf.options(useDingbats = FALSE)

# Close any stale devices
while(dev.cur() > 1) dev.off()


# Seurat object creation and basic QC ----

db <- "Yao_et_al_mouse_format_addendum"
cf <- "Yao_et_al_mouse_format"
sheet <- "subsclass_immune"
one_class_split <- "TRUE"

GetoptLong(
    "outs_path=s",       "output directory pathway from 10x",	   
    "filtered_file=s",         "filtered 10x matrix (filtered_feature_bc_matrix)",
    "raw_file=s",       "raw 10x matrix (raw_feature_bc_matrix)",
    "proj_name=s",        "project output name",
    "db=s",         "biomarker set excel file",
    "cf=s",         "naming for db",
    "sheet=s",         "sheet",
    "one_class_split=s",    "whether to split singular class"
)


filtered_file <- paste0(outs_path,"/",filtered_file)
print(filtered_file)
raw_file <- paste0(outs_path,"/",raw_file)
print(raw_file)

filtered <- Read10X(data.dir = filtered_file)
raw      <- Read10X(data.dir = raw_file)  # for ambient RNA tools


#calculate nuclear fraction: intronic/(intronic + exonic), low fraction = empty droplet/lysed cell. NF > 0.05 seems to be common threshold for non empty cell

seu <- CreateSeuratObject(counts = filtered, project = proj_name)
nf <- nuclear_fraction_tags(outs_path,cores = 1)

seu$nuclear_fraction <- nf[match(colnames(seu), rownames(nf)), "nuclear_fraction"]

#FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "nuclear_fraction")

output <- paste0(outs_path,"/",proj_name,"_raw.rds")

SaveSeuratRds(seu, file = output)

#no difference between min.cells = 3, min.features = 200 and none for %mito? all appear zero?
seu <- CreateSeuratObject(counts = filtered, project = proj_name, min.cells = 3, min.features = 200)

#seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-") #MT = human, mt = mouse
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^mt-")

#second subset filter
seu <- subset(
  seu,
  subset = nFeature_RNA > 200 &
  nFeature_RNA < 6000 &
  percent.mt < 10
)

seu$nuclear_fraction <- nf[match(colnames(seu), rownames(nf)), "nuclear_fraction"]

#check cell number with nuclear fraction above threshold.  
#Otherwise bam file does not have intragenic and exonic read calc
if (sum(seu$nuclear_fraction > 0.05, na.rm = TRUE) > 0) {
  seu <- subset(seu, subset = nuclear_fraction > 0.05)
} else {
  warning("No cells passed NF > 0.05 threshold. No subset")
}


output <- paste0(outs_path,"/",proj_name,".rds")
SaveSeuratRds(seu, file = output) #must have second subset filter



# Ambient RNA removal ----


#normalization for cluster finding for soupX
print("ambient removal")

input <- paste0(outs_path,"/",proj_name,"_raw.rds")
seu <- LoadSeuratRds(input)
## optionally use Seurat clusters to refine contamination estimate
print("normalize")
seu <- NormalizeData(seu)
seu <- FindVariableFeatures(seu)
print("scale")
seu <- ScaleData(seu)
print("PCA")
seu <- RunPCA(seu)
seu <- FindNeighbors(seu, dims = 1:20)
print("clusters for SoupX")
seu <- FindClusters(seu) #FindClusters(seu, resolution = 0.5)


sc <- SoupChannel(raw,filtered)

sc <- setClusters(sc, setNames(
  object = seu$seurat_clusters,
  nm     = colnames(seu)
))

#Estimate contamination fraction
#output <- paste0(outs_path,"/",proj_name,"_contamination_fraction_soupX.pdf")
#pdf(output, width=8, height=6)
#sc <- autoEstCont(sc,doPlot = TRUE)
sc <- autoEstCont(sc)
#dev.off()

#Corrected counts
clean_counts <- adjustCounts(sc)

#correct based on nuclear_fraction > 0.05:
#cells_to_keep <- colnames(subset(seu, subset = nuclear_fraction > 0.05))
if (sum(seu$nuclear_fraction > 0.05, na.rm = TRUE) > 0) {
  cells_to_keep <- colnames(subset(seu, subset = nuclear_fraction > 0.05))	
} else {
  warning("No cells passed NF > 0.05 threshold. No subset")
  cells_to_keep <- colnames(seu)
}



seu <- CreateSeuratObject(counts = clean_counts)
seu[["RNA"]]@layers[["counts"]] <- clean_counts

seu <- subset(seu, cells = cells_to_keep)

seu <- NormalizeData(seu) #renormalize after replacement

output <- paste0(outs_path,"/",proj_name,"_ambient_corrected_v2.rds")
SaveSeuratRds(seu, file = output)


#basic QC

# mitochondrial percentage (adapt pattern to your organism)
#seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^mt-")


#summary(seu$percent.mt)
#VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

#filter thresholds: tune per dataset
seu <- subset(
  seu,
  subset = nFeature_RNA > 200 &
           nFeature_RNA < 6000 &
           percent.mt < 10
)

seu <- NormalizeData(seu)

output <- paste0(outs_path,"/",proj_name,"_ambient_corrected_v2_mito.rds")
#SaveSeuratRds(seu, file = output)

## Doublet removal ----

print("rerunning cluster normalization")

seu <- NormalizeData(seu)
seu <- FindVariableFeatures(seu)
seu <- ScaleData(seu)
seu <- RunPCA(seu)
seu <- RunUMAP(seu, dims = 1:20)
seu <- FindNeighbors(seu, dims = 1:20)
seu <- FindClusters(seu) #FindClusters(seu, resolution = 0.5)
seu[["SCT"]] <- NULL

print("sweep")
sweep.res <- paramSweep(seu, PCs = 1:20, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn <- find.pK(sweep.stats)

# choose pK from bcmvn, define expected doublet rate
nExp <- round(ncol(seu) * 0.05) #308 for 6169 size
nExp <- as.integer(nExp)


print("running doublet finder")


pK_optimal <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))

seu <- doubletFinder(
  seu,
  PCs        = 1:20,
  pN         = 0.25,
  pK         = pK_optimal, #0.1,   #0.01 # example; use your chosen value
  nExp       = nExp,
  reuse.pANN = NULL,
  sct        = FALSE
)

# DoubletFinder adds a classification column, e.g. "DF.classifications_0.25_0.01_XXX"
df_col <- grep("^DF.classifications", colnames(seu@meta.data), value = TRUE)

p <- DimPlot(
  seu,
  reduction = "umap",
  group.by = df_col,
  label = TRUE,
  repel = TRUE,
  label.size = 4
)

output <- paste0(outs_path,"/",proj_name,"_umap_DF_classifications.pdf")
#ggsave(output,plot = p,width = 8,height = 6,dpi = 150)
#png(output, width = 2400, height = 1800, res = 150)

pdf(output, width =8, height = 6)
print(p)
dev.off()

output <- paste0(outs_path,"/",proj_name,"_ambient_corrected_v2_mito.rds")
SaveSeuratRds(seu, file = output)


print("subset")
seu <- subset(seu, subset = !!as.name(df_col) == "Singlet")

#recalculate mito %
#seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^mt-")

#removal
seu <- subset(seu, subset = nFeature_RNA > 200 & percent.mt < 10)

output <- paste0(outs_path,"/",proj_name,"_ambient_corrected_v2_mito_doublet_removal.rds")
SaveSeuratRds(seu, file = output)


# SCtransform and final check  ----

seu <- SCTransform(
  seu,
  vars.to.regress = c("percent.mt", "nCount_RNA"),
  verbose = FALSE
)
seu <- RunPCA(seu, verbose = FALSE)
seu <- RunUMAP(seu, dims = 1:30)
seu <- FindNeighbors(seu, dims = 1:30)
seu <- FindClusters(seu, resolution = 0.5)



output <- paste0(outs_path,"/",proj_name,"_ambient_corrected_v2_mito_doublet_removal_SCT_update.rds")
print(output)
SaveSeuratRds(seu, file = output)

rscript_path <- file.path(R.home("bin"), "Rscript")

cell_type_script <- "/research/groups/mackgrp/home/demerson/CellTypeEstimate/cte4so.R"

#db <- Yao_et_al_mouse_format_addendum
#cf <- Yao_et_al_mouse_format
print(paste(rscript_path, cell_type_script, ' --rds ',output,' --assay SCT --db ', db,' --cf ', cf,' --sheet ', sheet, '--one_class_split',one_class_split))
system(paste(rscript_path, cell_type_script, ' --rds ',output,' --assay SCT --db ',db,' --cf ',cf,' --sheet ', sheet,'--one_class_split',one_class_split))



