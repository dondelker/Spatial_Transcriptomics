# Read in and QC Visium CytAssist spatial data

# Load libraries
library(ggplot2)
library(dplyr)
library(Seurat)
library(patchwork)

# Load spatial and single cell RNA-seq data files
AS1_dir = "I://NS20154-DeMayo-Li/A1_SL1/outs/"
AS1.data <- Read10X_h5(filename = "I://spatial_ddelker/oil_ctrl/outs/filtered_feature_bc_matrix.h5",
            use.names = TRUE)

# Convert to Seurat object
as1.plac <- Load10X_Spatial(data.dir = AS1_dir, 
                              filename = "filtered_feature_bc_matrix.h5", 
                              assay = "Spatial", slice = "A1_SL1", 
                              filter.matrix = TRUE)
as1.data <- CreateSeuratObject(AS1.data, project = "plac", min.cells = 3, 
                               min.features = 200)                        

# Create violin plot and image of counts and gene features
VlnPlot(as1.plac, features = "nCount_Spatial", pt.size = 1) + 
        theme(axis.text = element_text(size = 10)) + NoLegend()
VlnPlot(as1.plac, features = "nFeature_Spatial", pt.size = 1) + 
        theme(axis.text = element_text(size = 10)) + NoLegend()
VlnPlot(as1.data, features = "nCount_RNA", pt.size = 1) + 
        theme(axis.text = element_text(size = 10)) + NoLegend()
VlnPlot(as1.data, features = "nFeature_RNA", pt.size = 1) + 
        theme(axis.text = element_text(size = 10)) + NoLegend()

# Extract and plot feature distribution across cells 
myfeatures <- as.data.frame(as1.data@meta.data[["nFeature_RNA"]])
names(myfeatures) = "genes"
ggplot(myfeatures, aes(x=genes)) + geom_histogram()

# Remove low quality cells from single cell data and replot
as1.data[["percent.mt"]] <- PercentageFeatureSet(as1.data, pattern = "^mt-")
VlnPlot(as1.data, features = "percent.mt", pt.size = 1) + 
        theme(axis.text = element_text(size = 10)) + NoLegend()
sce.sub <- subset(as1.data, subset = nFeature_RNA > 500 & nFeature_RNA < 8000 & 
                  nCount_RNA > 1000 & nCount_RNA < 60000 & percent.mt < 10)
VlnPlot(sce.sub, features = "nCount_RNA", pt.size = 1) + 
        theme(axis.text = element_text(size = 10)) + NoLegend()
VlnPlot(sce.sub, features = "nFeature_RNA", pt.size = 1) + 
        theme(axis.text = element_text(size = 10)) + NoLegend()

# Filter for low expressing spots in spatial data and replot
spa.sub <- subset(as1.plac, subset = nCount_Spatial > 1000 & 
                  nFeature_Spatial > 500)
VlnPlot(spa.sub, features = "nCount_Spatial", pt.size = 1) + 
        theme(axis.text = element_text(size = 10)) + NoLegend()
VlnPlot(spa.sub, features = "nFeature_Spatial", pt.size = 1) + 
        theme(axis.text = element_text(size = 10)) + NoLegend()

# SCT transform single cell RNA-seq data, run PCA and get clusters
sce.sub <- SCTransform(sce.sub, ncells = 3000, verbose = FALSE)
sce.sub <- RunPCA(sce.sub, assay = "SCT", verbose = FALSE)
sce.sub <- FindNeighbors(sce.sub, reduction = "pca", dims = 1:30)
sce.sub <- FindClusters(sce.sub, resolution = 0.4, verbose = FALSE)
sce.sub <- RunUMAP(sce.sub, reduction = "pca", dims = 1:30)

# Create single cell RNA UMAP
DimPlot(sce.sub, reduction = "umap", label = FALSE, pt.size = 1) + 
        ggtitle("Placental Cell Clusters")

# Find anchors between mouse atlas reference and scRNA expression data 
plac_cells <- readRDS("placenta.rds")
plac_anchors <- FindTransferAnchors(reference = plac_cells, query = sce.sub, 
                                    dims=1:30, reference.reduction = "pca",
                                    normalization.method = "SCT")
predictions <- TransferData(anchorset = plac_anchors, 
                            refdata = plac_cells$Annotation, dims = 1:30)
sce.sub <- AddMetaData(sce.sub, metadata = predictions)

# SCT transform Visium spatial data, run PCA and get clusters
spa.sub <- SCTransform(spa.sub, assay = "Spatial", verbose = FALSE)
spa.sub <- RunPCA(spa.sub, assay = "SCT", verbose = FALSE)
spa.sub <- FindNeighbors(spa.sub, reduction = "pca", dims = 1:30)
spa.sub <- FindClusters(spa.sub, verbose = FALSE)
spa.sub <- RunUMAP(spa.sub, reduction = "pca", dims = 1:30)

# Create spatial UMAP
DimPlot(spa.sub, reduction = "umap", label = FALSE, pt.size = 1) + 
        ggtitle("Spatial Clusters")

# Annotate spatial data with scRNA-seq reference data
anchors <- FindTransferAnchors(reference = sce.sub, query = spa.sub, 
                               normalization.method = "SCT")
predictions.assay <- TransferData(anchorset = anchors, prediction.assay = TRUE,
                            refdata = sce.sub$predicted.id, dims = 1:30)
spa.sub[["predictions"]] <- predictions.assay

# Create annotated spatial plot
DefaultAssay(spa.sub) <- "predictions"
SpatialFeaturePlot(spa.sub, features = c("Decidual stromal cell","NK cell",
                  "Progenitor trophoblast-Gjb3 high","Erythroblast-Hbb-y high",
                  "Stromal cell-Acta2 high","Labyrinthine trophoblast"), 
                  pt.size.factor = 1.6, ncol = 2, crop = TRUE)

# Calculate spatially variable features and plot
spa.sub <- FindSpatiallyVariableFeatures(spa.sub, assay = "predictions", 
                                        selection.method = "moransi",
                                        features = rownames(spa.sub), 
                                        r.metric = 5, layer = "data")
top.clusters <- head(SpatiallyVariableFeatures(spa.sub, 
                                               selection.method = "moransi"), 6)
SpatialPlot(spa.sub, features = top.clusters, ncol = 3)

# Get spreadsheet of cell types by barcode and print to file
sce.meta <- sce.sub@meta.data
spa.meta <- spa.sub@meta.data
write.table(sce.meta, "single_cell_annotations.txt", sep = "\t", row.names = TRUE)
write.table(spa.meta, "spatial_cell_annotations.txt", sep = "\t", row.names = TRUE)

# Find single cell RNA markers and write to file
sce.markers <- FindAllMarkers(sce.sub, only.pos = TRUE)
write.table(sce.markers, "scRNA-seq_31cluster_markers.txt", sep = "\t", 
            row.names = TRUE)

# Add custom cluster annotations
cluster_anno <- c("decidua_stroma","decidua_stroma","stromal_cell",
                  "decidua_stroma","decidua_stroma","decidua_stroma",
                  "decidua_stroma","decidua_stroma","progenitor_trophoblast",
                  "mixed_trophoblast","endothelial_cell","monocyte",
                  "erythroblast","endothelial_cell","decidua_stroma","macrophage",
                  "NK_cell","stromal_cell","stromal_cell","decidua_stroma",
                  "erythroblast","labyrinthine_trophoblast","granulocyte","HSPC",
                  "NK_cell","stromal_cell","megakaryocyte","endothelial_cell",
                  "B_cell","decidua_stroma","PE_lineage")
names(cluster_anno) <- levels(sce.sub)
sce.sub <- RenameIdents(sce.sub, cluster_anno)
DimPlot(sce.sub, reduction = "umap", label = TRUE, pt.size = 0.5, 
        label.size = 6) + theme(axis.text = element_text(size = 14))


