# Read in and QC NanoString DSP spatial data

# Load libraries
library(GeomxTools)
library(SpatialDecon)
library(knitr)
library(Seurat)

# Load data files
datadir = "J:/spatial_delker/Shaw_analysis/DCC_files/decidua"
DCC_files <- dir(datadir, pattern = ".dcc$", full.names = TRUE)
PKC_file <- file.path(datadir, "Mm_R_NGS_WTA_v1.0.pkc")
Annotation_file <- file.path(datadir,"MertDecidua_LabWorksheet.xlsx")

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

# Perform Q3 norm (75th percentile)
target_mertData <- normalize(target_mertData, norm_method = "quant", 
                             desiredQuantile = .75, toElt = "q_norm")

# Get Q3 normalized count matrix and save to file
q3_counts <- as.data.frame(target_mertData@assayData[["q_norm"]])
write.table(q3_counts,"Decidua_Q3_counts.txt", sep = "\t")
