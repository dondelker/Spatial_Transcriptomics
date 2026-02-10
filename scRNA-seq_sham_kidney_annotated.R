# Read in single cell and atlas  data

# Load libraries
library(ggplot2)
library(dplyr)
library(Seurat)
library(patchwork)
library(DoubletFinder)

# Load single cell sham RNA-seq and atlas data
sham <- readRDS("sham_scRNA_filtered.rds")
atlas <- readRDS("mouse_kidney_atlas.rds")

# Create single cell RNA UMAP
DimPlot(sham, reduction = "umap", label = FALSE, pt.size = 1) + 
        ggtitle("Renal Cell Clusters")
      
# Find anchors between mouse atlas reference and scRNA expression data 
kid_anchors <- FindTransferAnchors(reference = atlas, query = sham, 
                                    dims=1:30, reference.reduction = "pca",
                                    normalization.method = "SCT")
predictions <- TransferData(anchorset = kid_anchors, 
                            refdata = atlas$annotation, dims = 1:30)
sham <- AddMetaData(sham, metadata = predictions)

# Write annotated sham control metadata to file
saveRDS(sham,"sham_scRNA_annotated.rds")