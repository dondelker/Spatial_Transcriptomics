# Read in and QC NanoString DSP spatial data

# Load libraries
library(GeomxTools)
library(SpatialDecon)
library(knitr)
library(standR)
library(SpatialExperiment)
library(limma)
library(edgeR)

# Load data files
datadir = "J:/spatial_delker/Shaw_analysis/DCC_files/labyrinth"
DCC_files <- dir(datadir, pattern = ".dcc$", full.names = TRUE)
PKC_file <- file.path(datadir, "Mm_R_NGS_WTA_v1.0.pkc")
Annotation_file <- file.path(datadir,"MertLabyrinth_LabWorksheet.xlsx")

# Create GeoMx object
demoData <- readNanoStringGeoMxSet(dccFiles = DCC_files, pkcFiles = PKC_file,
                phenoDataFile = Annotation_file, 
                phenoDataSheet = "mert90",
                phenoDataDccColName = "Sample_ID", 
                protocolDataColNames = c("animal","genotype","tissue","roi","aoi"))

# Set segment QC flags
mertData <- shiftCountsOne(demoData, useDALogic=TRUE)
QC_params <-
  list(minSegmentReads = 1000, # Minimum number of reads (1000)
       percentTrimmed = 80,    # Minimum % of reads trimmed (80%)
       percentStitched = 80,   # Minimum % of reads stitched (80%)
       percentAligned = 75,    # Minimum % of reads aligned (80%)
       percentSaturation = 45, # Minimum sequencing saturation (50%)
       minNegativeCount = 10,   # Minimum negative control counts (10)
       minNuclei = 10,         # Minimum # of nuclei estimated (100)
       maxNTCCount = 1000,     # Maximum counts observed in NTC well (1000)
       minArea = 5000)         # Minimum segment area (5000)
mertData <- setSegmentQCFlags(mertData, qcCutoffs = QC_params)

# Set sample QC flags and filter out low quality samples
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
kable(QC_Summary, caption = "QC Summary Table for each Segment")
mertData <- mertData[, QCResults$QCStatus == "PASS"]
dim(mertData)

# Set probe QC flags and filter out low quality probes
mertData <- setBioProbeQCFlags(mertData, qcCutoffs = list(minProbeRatio = 0.1,
                              percentFailGrubbs = 20), removeLocalOutliers = TRUE)
ProbeQCPassed <- subset(mertData, 
        fData(mertData)[["QCFlags"]][,c("LowProbeRatio")] == FALSE &
        fData(mertData)[["QCFlags"]][,c("GlobalGrubbsOutlier")] == FALSE)
dim(ProbeQCPassed)
mertData <- ProbeQCPassed 

# Collapse to targets
target_mertData <- aggregateCounts(mertData)
dim(target_mertData)

# Format GeoMx dataset for converting to spatial experiment object
countFile <- as.data.frame(target_mertData@assayData[["exprs"]])
sampleAnnoFile <- cbind(target_mertData@phenoData@data,
                        target_mertData@protocolData@data)
featureAnnoFile <- target_mertData@featureData@data
countFile <- cbind(TargetName = rownames(countFile), countFile, row.names = NULL)
sampleAnnoFile <- cbind(SegmentDisplayName = rownames(sampleAnnoFile), 
                        sampleAnnoFile, row.names = NULL)
sampleAnnoFile$slide_name <- gsub(" ", "", sampleAnnoFile$slide_name)
row.names(featureAnnoFile) <- NULL

# Create spatial experiment object
new_mertData <- readGeoMx(countFile, sampleAnnoFile, 
                          featureAnnoFile = featureAnnoFile, rmNegProbe = TRUE,
                          colnames.as.rownames = c("TargetName",
                                                   "SegmentDisplayName",
                                                   "TargetName"),
                          coord.colnames = c("Xcoord","Ycoord"))

# TMM normalization
mert_tmm <- geomxNorm(new_mertData, method = "TMM")
normf <- mert_tmm@metadata[["norm.factor"]]
d <- mert_tmm@assays@data@listData[["counts"]]
dn <- sweep(d, 2, normf, '*')

# Print to file raw and TMM normalized counts
write.table(d, "labyrinth_raw_counts_20k.txt", row.names = TRUE, sep = "\t")
write.table(dn, "labyrinth_tmm_counts_20k.txt", row.names = TRUE, sep = "\t")

# Plot sample dimensions
slide <- mert_tmm@colData@listData[["slide_name"]]
genotype <- mert_tmm@colData@listData[["genotype"]]
group <- interaction(slide, genotype)
plotMDS(dn, col = as.numeric(group))

# Voom transformation
mm <- model.matrix(~0 + group)
y <- voom(dn, mm, plot = T)

# Fitting linear model
fit <- lmFit(y, mm)
head(coef(fit))

# Perform contrasts and differential expression
contr <- makeContrasts(group615L5WT615L1KI.KI - group615L5WT615L1KI.WT, 
                       levels = colnames(coef(fit)))
tmp <- contrasts.fit(fit, contr)
tmp <- eBayes(tmp)
top.table <- topTable(tmp, sort.by = "P", n = Inf)
length(which(top.table$adj.P.Val < 0.05))
top.table$Gene <- rownames(top.table)
top.table <- top.table[,c("Gene", names(top.table)[1:6])]
write.table(top.table, file = "615L5KI_vs_615L5WT.txt", row.names = FALSE, 
            sep = "\t", quote = FALSE)



