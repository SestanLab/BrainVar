##################################################
## Project: bv atac
## Script purpose: merge P3-P15 by major class
## Date: 2024-07-23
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
genomeAnnotation.hg <- readRDS('data/ArchrGenomeAnotation_custom_GRCh38v41-ARC.rds')
geneAnnotaion.hg <- readRDS('data/ArchrGeneAnnotation_custom_GRCh38v41-ARC.rds')
addArchRThreads(threads = 20) 


# subset blood cells
proj2 <- loadArchRProject('ArchRProj/mergealllib/Nonneuronal/P3-P15_NNC_R1/')
cell.sel <- getCellNames(proj2)[which(proj2$Cluster_TileLSI_res.0.2 == 'C2')]




proj <- proj2[cell.sel,]
proj


## Section: run lsi
##################################################
proj <- addIterativeLSI(
  ArchRProj = proj,
  useMatrix = "TileMatrix",
  #sampleCellsPre = 100000,
  #sampleCellsFinal = 2e05,
  #projectCellsPre = TRUE, 
  varFeatures = 50000,
  force = TRUE, 
  iterations = 4
)


## Section: clustering 
##################################################
for (i in seq(0.2, 1, 0.2)) {
  proj <- addClusters(
    input = proj,
    reducedDims = 'IterativeLSI',
    name = str_c("Cluster_TileLSI_res.", i),
    resolution = i,
    knn = 50, 
    corCutOff = 0.75,
    force = TRUE, 
    maxClusters = NULL
  ) 
  
}



## Section:  dimension reduction 
##################################################
proj %<>% addUMAP(
  ArchRProj = .,
  reducedDims = "IterativeLSI", 
  name = 'UMAP',
  nNeighbors = 30, 
  force = TRUE
)



proj <- saveArchRProject(proj, outputDirectory = 'ArchRProj/mergealllib/Nonneuronal/P3-P15_blood_R1/')


getharmony <- function(){
  ## Section: harmony
  ##################################################
  proj <- addHarmony(
    ArchRProj = proj,
    reducedDims = "IterativeLSI",
    name = "Harmony",
    groupBy = "Sample", 
    force = TRUE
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
  
  
  proj <- saveArchRProject(proj, outputDirectory = 'ArchRProj/mergealllib/Nonneuronal/P3-P15_blood_R1/')
  
}
