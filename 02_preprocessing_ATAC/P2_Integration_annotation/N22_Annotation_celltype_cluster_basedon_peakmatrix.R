##################################################
## Project: BrainVar2 ATAC
## Script purpose: second-clustering for cell type based on peak matrix
## Date: 2024-Jan-15 
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
.libPaths(c("/gpfs/gibbs/project/sestan/yl2699/R/4.3", .libPaths()))
setwd("/gpfs/gibbs/pi/sestan/yl2699/BrainVar2-ATAC")

# data
library(ArchR)
library(GenomicFeatures)
library(BSgenome.Hsapiens.UCSC.hg38)
set.seed(1)


# format
library(data.table)
library(tidyverse)


# ArchR
genomeAnnotation.hg <- readRDS('data/ArchrGenomeAnotation_custom_GRCh38v41-ARC.rds')
geneAnnotaion.hg <- readRDS('data/ArchrGeneAnnotation_custom_GRCh38v41-ARC.rds')
addArchRThreads(threads = 20) 


## Section: load data
##################################################
projname <- "P12-filterdoublet-lowquality_ExN_filterlowquality"
proj <- loadArchRProject(path = paste0('ArchRProj/mergebyPeriod/', projname))





## Section: call peaks
##################################################
addGC <- function(){
  proj <-
    addGroupCoverages(
      ArchRProj = proj,
      groupBy = "Cluster_TileLSI_harmony_res.0.2",
      minCells = 200,
      maxCells = 1696, 
      maxFragments = 500*10^6,
      minReplicates = 3,
      maxReplicates = 18,
      force = T
    )
  
  proj <- saveArchRProject(proj, load = T)
}

proj <- addReproduciblePeakSet(
  ArchRProj = proj,
  groupBy = "Cluster_TileLSI_harmony_res.0.2",
  genomeSize = 2.7e09,
  pathToMacs2 = '/vast/palmer/apps/avx2/software/MACS2/2.2.7.1-foss-2020b-Python-3.8.6/bin/macs2',
  minCells = 200,
  cutOff = 0.05,
  force = TRUE
)
proj <- addPeakMatrix(proj, binarize = TRUE, force = TRUE)  

proj <- saveArchRProject(proj, load = T)



## Section: LSI on peaks
##################################################
proj <- addIterativeLSI(
  ArchRProj = proj,
  useMatrix = "PeakMatrix",
  name = "IterativeLSI_peak",
  varFeatures = 50000, 
  sampleCellsPre = NULL,
  projectCellsPre = TRUE, 
  force = TRUE
)

## Section: batch effect
##################################################
proj <- addHarmony(
  ArchRProj = proj,
  reducedDims = "IterativeLSI_peak",
  name = "Harmony_peak",
  groupBy = "Sample", 
  force = TRUE
)


## Section: clustering
##################################################

for (i in seq(0.2, 1, 0.2)) {
  proj <- addClusters(
    input = proj,
    reducedDims = "Harmony_peak",
    name = str_c("Cluster_HarmonyPeak_res.", i),
    resolution = i,
    force = TRUE, 
    corCutOff = 0.5, 
    maxClusters = NULL
  ) 
  
  proj <- addClusters(
    input = proj,
    reducedDims = "IterativeLSI_peak",
    name = str_c("Cluster_NoHarmonyPeak_res.", i),
    resolution = i,
    force = TRUE,
    corCutOff = 0.5, 
    maxClusters = NULL
  ) 
}



## Section:  dimension reduction 
##################################################
proj %<>% addUMAP(
  ArchRProj = .,
  reducedDims = "Harmony_peak",
  nNeighbors = 40,
  name = "UMAP_HarmonyPeak",
  force = TRUE
)  %>% addUMAP(
  ArchRProj = .,
  reducedDims = "IterativeLSI_peak",
  nNeighbors = 40,
  name = "UMAP_NoHarmonyPeak",
  force = TRUE
)





## Section: save proj after first-round clustering
##################################################
saveArchRProject(ArchRProj = proj, load = FALSE)

