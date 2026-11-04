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


## Section: load data
##################################################
#projname <- 'P9_R0'
#proj1 <- loadArchRProject(path = paste0('ArchRProj/mergebyPeriod/P9/', projname))


# P3 R0
#proj <- loadArchRProject('ArchRProj/mergebyPeriod/P3/P3_R0/')
#dl.cells <- rownames(proj@cellColData)[which(proj$Cluster_TileLSI_res.0.4 == 'C14')]
#saveRDS(dl.cells, file = 'ArchRProj/mergebyPeriod/P3/P3_R0_doublet_cellid.rds')

# P7
#dl.cells <- rownames(proj1@cellColData)[which(proj1$Cluster_TileLSI_res.0.6 %in% paste0('C', c(4,5,8,21)))]
#saveRDS(dl.cells, file = 'ArchRProj/mergebyPeriod/P7/P7_R0_doublet_cellid.rds')
#dl.cells <- rownames(proj1@cellColData)[which(proj1$sdf_class == 'Doublet')]
#saveRDS(dl.cells, file = 'ArchRProj/mergebyPeriod/P7/P7_R0_allpredicted_doublet_cellid.rds')

# P8
#proj <- loadArchRProject('ArchRProj/mergebyPeriod/P8/P8_R0/')
#dl.cells <- rownames(proj@cellColData)[which(proj$Cluster_TileLSI_res.0.2 %in% paste0('C', c(7)))]
#saveRDS(dl.cells, file = 'ArchRProj/mergebyPeriod/P8/P8_R0_doublet_cellid.rds')


# P9
#dl.cells <- rownames(proj1@cellColData)[which(proj1$Cluster_TileLSI_res.0.8 %in% paste0('C', c(17:20,27:30)))]
#saveRDS(dl.cells, file = 'ArchRProj/mergebyPeriod/P9/P9_R0_doublet_cellid.rds')

# P10
#dl.cells <- rownames(proj@cellColData)[which(proj$Cluster_TileLSI_res.0.6 %in% paste0('C', c(14,16,21,22,33,34,8)))]
#saveRDS(dl.cells, file = 'ArchRProj/mergebyPeriod/P10/P10_R0_doublet_cellid.rds')


# P11
#dl.cells <- rownames(proj@cellColData)[which(proj$Cluster_TileLSI_res.0.2 %in% paste0('C', c(9:11)))]
#saveRDS(dl.cells, file = 'ArchRProj/mergebyPeriod/P11/P11_R0_doublet_cellid.rds')

# P13 it's difficult to remove the doublets by clusters, so remove all the predicted doublets
#proj = loadArchRProject('ArchRProj/mergebyPeriod/P13/P13_R1_filterlowquality/')
#dl.cells <- rownames(proj@cellColData)[unique(c(which(proj$sdf_class == 'Doublet'), which(proj$Cluster_TileLSI_res.0.2 %in% c('C8', 'C11'))))]
#saveRDS(dl.cells, file = 'ArchRProj/mergebyPeriod/P13/P13_R1_doublet_cellid.rds')

# P14 
#dl.cells <- rownames(proj@cellColData)[which(proj$Cluster_TileLSI_res.0.8 %in% paste0('C', c(9,24,25,11:15)))]
#saveRDS(dl.cells, file = 'ArchRProj/mergebyPeriod/P14/P14_R0_doublet_cellid.rds')


# P15
#dl.cells <- rownames(proj@cellColData)[which(proj$Cluster_TileLSI_res.0.8 %in% paste0('C', c(3,4,5,17,12,21,11)))]
#saveRDS(dl.cells, file = 'ArchRProj/mergebyPeriod/P15/P15_R0_doublet_cellid.rds')


## Section: generate ArchR proj
##################################################
genomeAnnotation.hg <- readRDS('data/ArchrGenomeAnotation_custom_GRCh38v41-ARC.rds')
geneAnnotaion.hg <- readRDS('data/ArchrGeneAnnotation_custom_GRCh38v41-ARC.rds')
addArchRThreads(threads = 20) 


inputfile.ls <- list.files(path = 'Arrow/P8', pattern = '.arrow', full.names = T)
pattern.arrow <- readRDS('data/BVar2_filtered_atac_libs.rds')
pattern.arrow <- paste(paste0(pattern.arrow, '.arrow'), collapse = '|')
inputfile.ls <- grep(pattern.arrow, inputfile.ls, invert = T, value = T)

samplename.ls <- str_replace_all(basename(inputfile.ls), '.arrow', '')




# generate obj
proj <- ArchRProject(
  ArrowFiles = inputfile.ls,
  outputDirectory = 'ArchRProj/mergebyPeriod/P8/P8_R1_filterdoublet',
  copyArrows = FALSE,
  geneAnnotation = geneAnnotaion.hg,
  genomeAnnotation = genomeAnnotation.hg
)


## Section: remove doublet cluster celss
##################################################
cell.sel <- readRDS('ArchRProj/mergebyPeriod/P8/P8_R0_doublet_cellid.rds')

proj <- proj[setdiff(proj$cellNames, cell.sel) ]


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
