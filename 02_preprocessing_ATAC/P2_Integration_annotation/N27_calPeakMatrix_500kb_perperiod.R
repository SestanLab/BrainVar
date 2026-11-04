##################################################
## Project: bv2 atac
## Script purpose: retrieve 500kb tile matrix per period
## Date: 2024-06-26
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



## Section: load period data
##################################################
proj <- loadArchRProject('ArchRProj/mergebyPeriod/P3/P3_R0/')

proj@genomeAnnotation@metadata

seqlen <- end(genomeAnnotation.hg$chromSizes)
names(seqlen) <- seqnames(genomeAnnotation.hg$chromSizes)

bin.gr <- unlist(tileGenome(seqlen, tilewidth = 5e05))

proj <- addPeakSet(proj, bin.gr, genomeAnnotation = genomeAnnotation.hg)
proj <- addPeakMatrix(proj)

saveArchRProject(proj)



ct <- getMatrixFromProject(proj, useMatrix = "PeakMatrix" )


## Section: clustering based on 500kb tile
##################################################
## Section: run lsi
##################################################
proj <- addIterativeLSI(
  ArchRProj = proj,
  useMatrix = "PeakMatrix",
  name = 'LSI_peak',
  sampleCellsPre = 30000,
  projectCellsPre = TRUE, 
  force = TRUE, 
  iterations = 4
)


## Section: clustering 
##################################################

  proj <- addClusters(
    input = proj,
    reducedDims = 'LSI_peak',
    name = str_c("Cluster_peak_res.", 0.2),
    resolution = 0.2,
    knn = 50, 
    corCutOff = 0.75,
    force = TRUE, 
    maxClusters = NULL
  ) 




## Section:  dimension reduction 
##################################################
proj %<>% addUMAP(
  ArchRProj = .,
  reducedDims = "LSI_peak", 
  name = 'UMAP_peak',
  nNeighbors = 30, 
  force = TRUE
)

