# Read in and QC NanoString DSP spatial data

# Load libraries
library(GeomxTools)
library(Seurat)
library(SpatialDecon)
library(patchwork)
library(NanoStringNCTools)
library(GeoMxWorkflows)
library(ggplot2)
library(knitr)
library(scales)
library(reshape2)
library(cowplot)
library(umap)
library(Rtsne)
library(pheatmap)
library(dplyr)

# Load data files
datadir = "J:/spatial_delker/Shaw_analysis/DCC_files/JZ"
DCC_files <- dir(datadir, pattern = ".dcc$", full.names = TRUE)
PKC_file <- file.path(datadir, "Mm_R_NGS_WTA_v1.0.pkc")
Annotation_file <- file.path(datadir,"MertJZ_LabWorksheet.xlsx")

# Create GeoMx object
demoData <- readNanoStringGeoMxSet(dccFiles = DCC_files, pkcFiles = PKC_file,
                phenoDataFile = Annotation_file, 
                phenoDataSheet = "mert90",
                phenoDataDccColName = "Sample_ID", 
                protocolDataColNames = c("animal","genotype","tissue","roi","aoi"))

# Create transcriptome object
pkcs <- annotation(demoData)
modules <- gsub(".pkc", "", pkcs)
kable(data.frame(PKCs = pkcs, modules = modules))

# QC data
mertData <- shiftCountsOne(demoData, useDALogic=TRUE)
QC_params <-
  list(minSegmentReads = 1000, # Minimum number of reads (1000)
       percentTrimmed = 80,    # Minimum % of reads trimmed (80%)
       percentStitched = 80,   # Minimum % of reads stitched (80%)
       percentAligned = 75,    # Minimum % of reads aligned (80%)
       percentSaturation = 45, # Minimum sequencing saturation (50%)
       minNegativeCount = 5,   # Minimum negative control counts (10)
       minNuclei = 10,         # Minimum # of nuclei estimated (100)
       maxNTCCount = 1000,     # Maximum counts observed in NTC well (1000)
       minArea = 5000)         # Minimum segment area (5000)
mertData <- setSegmentQCFlags(mertData, qcCutoffs = QC_params)

# Collate QC Results
QCResults <- protocolData(mertData)[["QCFlags"]]
flag_columns <- colnames(QCResults)
QC_Summary <- data.frame(Pass = colSums(!QCResults[, flag_columns]),
                         Warning = colSums(QCResults[, flag_columns]))
QCResults$QCStatus <- apply(QCResults, 1L, function(x) {
  ifelse(sum(x) == 0L, "PASS", "WARNING")
})
QC_Summary["TOTAL FLAGS", ] <-
  c(sum(QCResults[, "QCStatus"] == "PASS"),
    sum(QCResults[, "QCStatus"] == "WARNING"))

# Calculate negative geometric means for each module
negativeGeoMeans <- 
  esBy(negativeControlSubset(mertData), 
       GROUP = "Module", 
       FUN = function(x) { 
         assayDataApply(x, MARGIN = 2, FUN = ngeoMean, elt = "exprs") 
       }) 
protocolData(mertData)[["NegGeoMean"]] <- negativeGeoMeans

# Copy negative geoMeans from sData to pData
negCols <- paste0("NegGeoMean_", modules)
pData(mertData)[, negCols] <- sData(mertData)[["NegGeoMean"]]

# Detatch neg_geomean columns ahead of aggregateCounts call
pData(mertData) <- pData(mertData)[, !colnames(pData(mertData)) %in% negCols]

# Get QC Summary Table and remove low quality samples
kable(QC_Summary, caption = "QC Summary Table for each Segment")
mertData <- mertData[, QCResults$QCStatus == "PASS"]

# Generally keep the qcCutoffs parameters unchanged. Set removeLocalOutliers to 
# FALSE if you do not want to remove local outliers
mertData <- setBioProbeQCFlags(mertData, 
                               qcCutoffs = list(minProbeRatio = 0.1,
                                                percentFailGrubbs = 20), 
                               removeLocalOutliers = TRUE)
ProbeQCResults <- fData(mertData)[["QCFlags"]]

# Define QC table for Probe QC
data.frame(Passed = sum(rowSums(ProbeQCResults[, -1]) == 0),
            Global = sum(ProbeQCResults$GlobalGrubbsOutlier),
            Local = sum(rowSums(ProbeQCResults[, -2:-1]) > 0
            & !ProbeQCResults$GlobalGrubbsOutlier))

# Subset object to exclude all that did not pass Ratio & Global testing
ProbeQCPassed <- 
  subset(mertData, 
         fData(mertData)[["QCFlags"]][,c("LowProbeRatio")] == FALSE &
           fData(mertData)[["QCFlags"]][,c("GlobalGrubbsOutlier")] == FALSE)
mertData <- ProbeQCPassed 

# Check how many unique targets and collapse to targets
length(unique(featureData(mertData)[["TargetName"]]))
target_mertData <- aggregateCounts(mertData)
exprs(target_mertData)[1:5, 1:2]

# Define LOQ SD threshold and minimum value
cutoff <- 2
minLOQ <- 2

# Calculate LOQ per module tested
LOQ <- data.frame(row.names = colnames(target_mertData))
for(module in modules) {
  vars <- paste0(c("NegGeoMean_", "NegGeoSD_"),
                 module)
  if(all(vars[1:2] %in% colnames(pData(target_mertData)))) {
    LOQ[, module] <-
      pmax(minLOQ,
           pData(target_mertData)[, vars[1]] * 
             pData(target_mertData)[, vars[2]] ^ cutoff)
  }
}
pData(target_mertData)$LOQ <- LOQ

# Determine # of genes detected
LOQ_Mat <- c()
for(module in modules) {
  ind <- fData(target_mertData)$Module == module
  Mat_i <- t(esApply(target_mertData[ind, ], MARGIN = 1,
                     FUN = function(x) {
                       x > LOQ[, module]
                     }))
  LOQ_Mat <- rbind(LOQ_Mat, Mat_i)
}

# Ensure ordering since this is stored outside of the GeoMx object
LOQ_Mat <- LOQ_Mat[fData(target_mertData)$TargetName, ]

# Save detection rate information to phenotype data
pData(target_mertData)$GenesDetected <- 
  colSums(LOQ_Mat, na.rm = TRUE)
pData(target_mertData)$GeneDetectionRate <-
  pData(target_mertData)$GenesDetected / nrow(target_mertData)

# Determine detection thresholds: 1%, 5%, 10%, 15%, >15%
pData(target_mertData)$DetectionThreshold <- 
  cut(pData(target_mertData)$GeneDetectionRate,
      breaks = c(0, 0.01, 0.05, 0.1, 0.15, 1),
      labels = c("<1%", "1-5%", "5-10%", "10-15%", ">15%"))

# Calculate detection rate:
LOQ_Mat <- LOQ_Mat[, colnames(target_mertData)]
fData(target_mertData)$DetectedSegments <- rowSums(LOQ_Mat, na.rm = TRUE)
fData(target_mertData)$DetectionRate <-
  fData(target_mertData)$DetectedSegments / nrow(pData(target_mertData))

# Subset to target genes detected in at least 10% of the samples
# Include the negative control probe, for downstream use
negativeProbefData <- subset(fData(target_mertData), CodeClass == "Negative")
neg_probes <- unique(negativeProbefData$TargetName)
target_mertData <- 
  target_mertData[fData(target_mertData)$DetectionRate >= 0.1 |
                    fData(target_mertData)$TargetName %in% neg_probes, ]

# Q3 norm (75th percentile) for WTA/CTA  with or without custom spike-ins
target_mertData <- normalize(target_mertData, norm_method = "quant", 
                             desiredQuantile = .75, toElt = "q_norm")

# Convert test variables to factors
pData(target_mertData)[["animal"]] <-
  factor(target_mertData@protocolData@data[["animal"]])
assayDataElement(object = target_mertData, elt = "log_q") <-
  assayDataApply(target_mertData, 2, FUN = log, base = 2, elt = "q_norm")
pData(target_mertData)$testClass <-
  factor(target_mertData@protocolData@data[["genotype"]], c("WT", "KI"))

# Convert GeoMx object to Seurat object
mertSeurat <- as.Seurat(target_mertData, normData = "q_norm", ident = "genotype",
                        coordinates = c("Xcoord","Ycoord"))

# Get count matrix for DESeq2 and save to file
genes_GeoMx <- as.data.frame(target_mertData@assayData[["exprs"]])

# Create violin plots of counts
vlncounts <- VlnPlot(mertSeurat, features = "nCount_GeoMx", pt.size = 2, 
        group.by = "genotype", split.by = "animal")
vlncounts <- as.data.frame(vlncounts[[1]][["data"]])
write.table(vlncounts, "JZ_ROI_counts_q3norm.txt", sep = "\t")

# Perform standard Seurat Workflow
mertSeurat <- FindVariableFeatures(mertSeurat)
mertSeurat <- ScaleData(mertSeurat)
mertSeurat <- RunPCA(mertSeurat, npcs = 15, assay = "GeoMx", verbose = FALSE)
mertSeurat <- FindNeighbors(mertSeurat, reduction = "pca", dims = seq_len(15))
mertSeurat <- FindClusters(mertSeurat, verbose = FALSE)
mertSeurat <- RunUMAP(mertSeurat, reduction = "pca", dims = seq_len(15))

# Create UMAP of cell clusters split by cell type
DimPlot(mertSeurat, reduction = "umap", label = TRUE, pt.size = 2, 
        group.by = "animal", split.by = "genotype")

# Perform differential expression
Idents(mertSeurat) <- "genotype"
jz.markers <- FindMarkers(mertSeurat, ident.1 = "WT", ident.2 = "KI", 
                          test.use = "negbinom")
write.table(jz.markers, "JZ_negbinom_markers.txt", sep = "\t")