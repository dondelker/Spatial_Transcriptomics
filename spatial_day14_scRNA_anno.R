# Read in and QC Visium CytAssist spatial data

# Load libraries
library(ggplot2)
library(dplyr)
library(Seurat)
library(patchwork)
library(DoubletFinder)
library(sctransform)

# Load spatial and single cell RNA-seq data files
day14_dir = "G://PublicData/spatial/mouse_day14/outs/"

# Convert to Seurat object
day14.kid <- Load10X_Spatial(data.dir = day14_dir, 
                            filename = "filtered_feature_bc_matrix.h5", 
                            assay = "Spatial", slice = "mouse_day14", 
                            filter.matrix = TRUE)

# Load scRNA-seq data and atlas data
sham <- readRDS("sham_scRNA_annotated.rds") 
injury <- readRDS("injured_scRNA_annotated.rds")        

# SCT transform Visium spatial data, run PCA and get clusters
day14.kid <- SCTransform(day14.kid, assay = "Spatial", verbose = FALSE)
day14.kid <- RunPCA(day14.kid, assay = "SCT", verbose = FALSE)
day14.kid <- FindNeighbors(day14.kid, reduction = "pca", dims = 1:30)
day14.kid <- FindClusters(day14.kid, verbose = FALSE)
day14.kid <- RunUMAP(day14.kid, reduction = "pca", dims = 1:30)

# Create spatial UMAP
DimPlot(day14.kid, reduction = "umap", label = FALSE, pt.size = 1) + 
  ggtitle("Spatial Clusters")

# Find anchors between atlas annotated scRNA-seq reference and spatial data 
kid_anchors <- FindTransferAnchors(reference = injury, query = day14.kid, 
                                   dims=1:30, reference.reduction = "pca",
                                   normalization.method = "SCT")
predictions <- TransferData(anchorset = kid_anchors, 
                            refdata = injury$predicted.id, dims = 1:30)
day14.kid <- AddMetaData(day14.kid, metadata = predictions)

# Create annotated spatial plot
SpatialFeaturePlot(day14.kid, features = c("prediction.score.proximal.tubule",
                                          "prediction.score.fibroblast",
                                          "prediction.score.endothelial", 
                                          "prediction.score.loop.of.Henle"), 
                   pt.size.factor = 2.5, ncol = 2, crop = TRUE)

# Print metadata to file
day14.meta <- as.data.frame(day14.kid@meta.data)
write.table(day14.meta,"Spatial_Day14_injury_annotated.txt", sep = "\t")