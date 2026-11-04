##################################################
## Project: BrainVar2 scATAC --QC
## Script purpose: generate archrproj for all P12 libs
## Date: 2023-Nov-25 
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

# format
library(data.table)
library(tidyverse)


## Section: generate ArchR proj
##################################################
#genomeAnnotation.hg <- readRDS('data/ArchrGenomeAnotation_custom_GRCh38v41-ARC.rds')
#geneAnnotaion.hg <- readRDS('data/ArchrGeneAnnotation_custom_GRCh38v41-ARC.rds')
addArchRThreads(threads = 20) 


proj <- loadArchRProject('ArchRProj/mergebyPeriod/P4/P4_R0/')

## Section: harmony
##################################################
proj <- addHarmony(
  ArchRProj = proj,
  reducedDims = "IterativeLSI",
  name = "Harmony",
  groupBy = "Sample"
)

## Section: clustering based on harmony dim
##################################################
for (i in seq(0.2, 1, 0.2)) {
  proj <- addClusters(
    input = proj,
    reducedDims = 'Harmony',
    name = str_c("Cluster_TileLSI_harmony_res.", i),
    resolution = i,
    knn = 50, 
    corCutOff = 0.75,
    force = TRUE, 
    maxClusters = NULL
  ) 
  
}



## Section:  dimension reduction based on harmony dim
##################################################
proj %<>% addUMAP(
  ArchRProj = .,
  reducedDims = "Harmony", 
  name = 'UMAP_harmony',
  nNeighbors = 30, 
  force = TRUE
)

proj <- saveArchRProject(proj)


