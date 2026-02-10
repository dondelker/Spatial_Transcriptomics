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
sham.data <- Read10X(data.dir = "G://PublicData/spatial/singleCell/injury/KS/")

# Convert to Seurat object
sham.kid <- Load10X_Spatial(data.dir = sham_dir, 
                              filename = "filtered_feature_bc_matrix.h5", 
                              assay = "Spatial", slice = "mouse_sham", 
                              filter.matrix = TRUE)
sham.data <- CreateSeuratObject(sham.data, project = "kidney", min.cells = 3, 
                               min.features = 200)                        

# Remove low quality cells from single cell data and replot
sham.data[["percent.mt"]] <- PercentageFeatureSet(sham.data, pattern = "^mt-")
VlnPlot(sham.data, features = "percent.mt", pt.size = 1) + 
        theme(axis.text = element_text(size = 10)) + NoLegend()
sce.sub <- subset(sham.data, subset = nFeature_RNA > 200 & nFeature_RNA < 3000 & 
                  nCount_RNA > 600 & nCount_RNA < 7500 & percent.mt < 10)
VlnPlot(sce.sub, features = "nCount_RNA", pt.size = 1) + 
        theme(axis.text = element_text(size = 10)) + NoLegend()
VlnPlot(sce.sub, features = "nFeature_RNA", pt.size = 1) + 
        theme(axis.text = element_text(size = 10)) + NoLegend()

# Extract and plot feature distribution across cells 
myfeatures <- as.data.frame(sce.sub@meta.data[["nFeature_RNA"]])
names(myfeatures) = "genes"
ggplot(myfeatures, aes(x=genes)) + geom_histogram()

# SCT transform single cell RNA-seq data, run PCA and get clusters
sce.sub <- SCTransform(sce.sub, ncells = 3000, verbose = FALSE)
sce.sub <- RunPCA(sce.sub, assay = "SCT", verbose = FALSE)
sce.sub <- FindNeighbors(sce.sub, reduction = "pca", dims = 1:30)
sce.sub <- FindClusters(sce.sub, resolution = 0.8, verbose = FALSE)
sce.sub <- RunUMAP(sce.sub, reduction = "pca", dims = 1:30)

# Create single cell RNA UMAP
DimPlot(sce.sub, reduction = "umap", label = FALSE, pt.size = 1) + 
        ggtitle("Renal Cell Clusters")
        
# Process mouse kidney atlas single cell data, add cluster number to metadata
kidney.data <- read.delim("mouse_kidney_matrix.txt", header = TRUE, 
                          row.names = 1)
atlas_cluster <- t(kidney.data[1,])
kid.mat <- kidney.data[-1,]
seu_kidney <- CreateSeuratObject(counts = kid.mat, project = "atlas", 
                                 assay = "RNA")
seu_kidney <- AddMetaData(seu_kidney, atlas_cluster)
seu_kidney <- SCTransform(seu_kidney)
seu_kidney <- RunPCA(seu_kidney)
seu_kidney <- RunUMAP(seu_kidney, dims = 1:30)

# Create UMAP of mouse kidney atlas data
DimPlot(seu_kidney, reduction = "umap", group.by = "orig.ident",
        label = FALSE, pt.size = 1) + ggtitle("Renal Cell Clusters")

# Add atlas annotations
new_cluster_ids <- c("1"="endothelial","2"="podocyte","3"="proximal tubule",
                     "4"="loop of Henle","5"="distal convoluted tubule",
                     "6"="collecting duct principal cell",
                     "7"="collecting duct intercalated cell",
                     "8"="collecting duct transitional cell","9"="Novel1",
                     "10"="fibroblast","11"="macrophage","12"="neutrophil",
                     "13"="B lymphocyte","14"="T lymphocyte",
                     "15"="natural killer cell","16"="Novel2")
seu_kidney@meta.data[["orig.ident"]] <- new_cluster_ids[seu_kidney$Cluster_Number]
seu_kidney@meta.data[["annotation"]] <- seu_kidney@meta.data[["orig.ident"]]

# Find anchors between mouse atlas reference and scRNA expression data 
kid_anchors <- FindTransferAnchors(reference = seu_kidney, query = sce.sub, 
                                    dims=1:30, reference.reduction = "pca",
                                    normalization.method = "SCT")
predictions <- TransferData(anchorset = kid_anchors, 
                            refdata = seu_kidney$annotation, dims = 1:30)
sce.sub <- AddMetaData(sce.sub, metadata = predictions)

# SCT transform Visium spatial data, run PCA and get clusters
sham.kid <- SCTransform(sham.kid, assay = "Spatial", verbose = FALSE)
sham.kid <- RunPCA(sham.kid, assay = "SCT", verbose = FALSE)
sham.kid <- FindNeighbors(sham.kid, reduction = "pca", dims = 1:30)
sham.kid <- FindClusters(sham.kid, verbose = FALSE)
sham.kid <- RunUMAP(sham.kid, reduction = "pca", dims = 1:30)

# Create spatial UMAP
DimPlot(sham.kid, reduction = "umap", label = FALSE, pt.size = 1) + 
        ggtitle("Spatial Clusters")

# Annotate spatial data with scRNA-seq reference data
anchors <- FindTransferAnchors(reference = sce.sub, query = sham.kid, 
                               normalization.method = "SCT")
predictions.assay <- TransferData(anchorset = anchors, prediction.assay = TRUE,
                            refdata = sce.sub$predicted.id, dims = 1:30)
sham.kid[["predictions"]] <- predictions.assay

# Create annotated spatial plot
DefaultAssay(sham.kid) <- "predictions"
SpatialFeaturePlot(sham.kid, features = c("proximal tubule","loop of Henle",
                                          "distal convoluted tubule",
                                          "endothelial"), 
                  pt.size.factor = 2.5, ncol = 2, crop = TRUE)

# Explore predicted cell types
sham.anno <- as.data.frame(t(sham.kid@assays[["predictions"]]@data))