##################################################
## Project: BrainVar2 scATAC --QC
## Script purpose: generate archrproj per lib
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
genomeAnnotation.hg <- readRDS('data/ArchrGenomeAnotation_custom_GRCh38v41-ARC.rds')
geneAnnotaion.hg <- readRDS('data/ArchrGeneAnnotation_custom_GRCh38v41-ARC.rds')
addArchRThreads(threads = 20) 


period = 'P8'
inputfile.ls <- list.files(path = paste0('Arrow/', period), pattern = '.arrow', full.names = T)


getArchProj <- function(inputfile){
  sampleid <- str_replace_all(basename(inputfile), '.arrow', '')
  
  
  # generate obj
  proj <- ArchRProject(
    ArrowFiles = inputfile,
    outputDirectory = paste0('ArchRProj/perlib/', period, '/', sampleid),
    copyArrows = FALSE,
    geneAnnotation = geneAnnotaion.hg,
    genomeAnnotation = genomeAnnotation.hg
  )
  
  
  
  
  ## Section: run lsi
  ##################################################
  proj <- addIterativeLSI(
    ArchRProj = proj,
    useMatrix = "TileMatrix",
    sampleCellsPre = NULL,
    projectCellsPre = TRUE, 
    force = TRUE, 
    iterations = 4
  )
  
  
  ## Section: clustering 
  ##################################################
  for (i in seq(0.1, 0.5, 0.1)) {
    proj <- addClusters(
      input = proj,
      reducedDims = 'IterativeLSI',
      name = str_c("Cluster_TileLSI_res.", i),
      resolution = i,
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
  
  
  saveArchRProject(proj)
  
}


map(inputfile.ls[8], getArchProj)