# Read in and QC Visium CytAssist spatial data

# Load libraries
library(ggplot2)
library(dplyr)
library(Seurat)
library(patchwork)
library(DoubletFinder)
library(sctransform)

# Load spatial and single cell RNA-seq data files
sham_dir = "G://PublicData/spatial/mouse_sham/outs/"

# Convert to Seurat object
sham.kid <- Load10X_Spatial(data.dir = sham_dir, 
                              filename = "filtered_feature_bc_matrix.h5", 
                              assay = "Spatial", slice = "mouse_sham", 
                              filter.matrix = TRUE)

# Load atlas data
atlas <- readRDS("mouse_kidney_atlas.rds")

# SCT transform Visium spatial data, run PCA and get clusters
sham.kid <- SCTransform(sham.kid, assay = "Spatial", verbose = FALSE)
sham.kid <- RunPCA(sham.kid, assay = "SCT", verbose = FALSE)
sham.kid <- FindNeighbors(sham.kid, reduction = "pca", dims = 1:30)
sham.kid <- FindClusters(sham.kid, verbose = FALSE)
sham.kid <- RunUMAP(sham.kid, reduction = "pca", dims = 1:30)

# Create spatial UMAP
DimPlot(sham.kid, reduction = "umap", label = FALSE, pt.size = 1) + 
  ggtitle("Spatial Clusters")

## Make spatial plots using only mouse atlas as reference
# Find anchors between mouse atlas reference and spatial data 
kid_anchors <- FindTransferAnchors(reference = atlas, query = sham.kid, 
                                   dims=1:30, reference.reduction = "pca",
                                   normalization.method = "SCT")
predictions <- TransferData(anchorset = kid_anchors, 
                            refdata = atlas$annotation, dims = 1:30)
sham.kid <- AddMetaData(sham.kid, metadata = predictions)

# Create annotated spatial plot
SpatialFeaturePlot(sham.kid, features = c("prediction.score.proximal.tubule",
                                          "prediction.score.fibroblast",
                                          "prediction.score.endothelial", 
                                          "prediction.score.loop.of.Henle"), 
                  pt.size.factor = 2.5, ncol = 2, crop = TRUE)

# Print metadata to file
sham.meta <- as.data.frame(sham.kid@meta.data)
write.table(sham.meta,"Spatial_sham_atlas_annotated.txt", sep = "\t")