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
genomeAnnotation.hg <- readRDS('data/ArchrGenomeAnotation_custom_GRCh38v41-ARC.rds')
geneAnnotaion.hg <- readRDS('data/ArchrGeneAnnotation_custom_GRCh38v41-ARC.rds')
addArchRThreads(threads = 20) 

previous <- function(){
  
  inputfile.ls <- list.files(path = 'Arrow/P5', pattern = '.arrow', full.names = T)
  # exclude low quality libraries
  #pattern.arrow = '00379|H456DFCm.arrow|H480DFCm.arrow' # P12
  #pattern.arrow = 'H618DFCm.arrow|H425DFCm.arrow' # P4
  #pattern.arrow = 'H594DFCm.arrow|H675DFCm.arrow|H107DFCm.arrow' # P6
  #pattern.arrow = 'H608DFCm.arrow|H637DFCm.arrow|H645DFCm.arrow|H634DFCm.arrow'
  #pattern.arrow = 'H453DFCm.arrow|H482DFCm.arrow' # P8
  #pattern.arrow = 'H818DFCm.arrow' # P13
  #pattern.arrow = '00373N.arrow|00377N.arrow' # P14
  #pattern.arrow = '00385N.arrow' # P15
  
  #inputfile.ls <- grep(pattern.arrow, inputfile.ls, invert = T, value = T)
  
  samplename.ls <- str_replace_all(basename(inputfile.ls), '.arrow', '')
  
}

inputfile.ls <- list.files(path = 'Arrow/P5', pattern = '.arrow', full.names = T)
pattern.arrow <- readRDS('data/BVar2_filtered_atac_libs.rds')
pattern.arrow <- paste(paste0(pattern.arrow, '.arrow'), collapse = '|')
inputfile.ls <- grep(pattern.arrow, inputfile.ls, invert = T, value = T)

samplename.ls <- str_replace_all(basename(inputfile.ls), '.arrow', '')


# generate obj
proj <- ArchRProject(
  ArrowFiles = inputfile.ls,
  outputDirectory = 'ArchRProj/mergebyPeriod/P5/P5_R0',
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



proj <- saveArchRProject(proj)


