# Read in and QC Visium CytAssist spatial data

# Load libraries
library(ggplot2)
library(dplyr)
library(Seurat)
library(patchwork)
library(DoubletFinder)
library(sctransform)

# Load spatial and single cell RNA-seq data files
day2_dir = "G://PublicData/spatial/mouse_day2/outs/"

# Convert to Seurat object
day2.kid <- Load10X_Spatial(data.dir = day2_dir, 
                            filename = "filtered_feature_bc_matrix.h5", 
                            assay = "Spatial", slice = "mouse_day2", 
                            filter.matrix = TRUE)

# Load scRNA-seq data and atlas data
sham <- readRDS("sham_scRNA_annotated.rds") 
injury <- readRDS("injured_scRNA_annotated.rds")        
atlas <- readRDS("mouse_kidney_atlas.rds")

# SCT transform Visium spatial data, run PCA and get clusters
day2.kid <- SCTransform(day2.kid, assay = "Spatial", verbose = FALSE)
day2.kid <- RunPCA(day2.kid, assay = "SCT", verbose = FALSE)
day2.kid <- FindNeighbors(day2.kid, reduction = "pca", dims = 1:30)
day2.kid <- FindClusters(day2.kid, verbose = FALSE)
day2.kid <- RunUMAP(day2.kid, reduction = "pca", dims = 1:30)

# Create spatial UMAP
DimPlot(day2.kid, reduction = "umap", label = FALSE, pt.size = 1) + 
  ggtitle("Spatial Clusters")

# Find anchors between atlas annotated scRNA-seq reference and spatial data 
kid_anchors <- FindTransferAnchors(reference = sham, query = day2.kid, 
                                   dims=1:30, reference.reduction = "pca",
                                   normalization.method = "SCT")
predictions <- TransferData(anchorset = kid_anchors, 
                            refdata = sham$predicted.id, dims = 1:30)
day2.kid <- AddMetaData(day2.kid, metadata = predictions)

# Create annotated spatial plot
SpatialFeaturePlot(day2.kid, features = c("prediction.score.proximal.tubule",
                                          "prediction.score.fibroblast",
                                          "prediction.score.endothelial", 
                                          "prediction.score.loop.of.Henle"), 
                   pt.size.factor = 2.5, ncol = 2, crop = TRUE)

# Print metadata to file
day2.meta <- as.data.frame(day2.kid@meta.data)
write.table(day2.meta,"Spatial_Day2_sham_annotated.txt", sep = "\t")