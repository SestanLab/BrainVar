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



# load meta
period.ls <- paste0('P', 3:15)

meta.ls <- period.ls %>% map(~{
  meta <- readRDS(paste0('ArchRProj/mergebyPeriod/', .x, '_meta.rds'))
  meta <- unique(meta$Sample)
  return(meta)
})
meta <- unlist(meta.ls)


# select libs
inputfile.ls <- list.files(path = 'Arrow/', pattern = '.arrow', full.names = T, recursive = T)
inputfile.ls <- grep(paste(unique(meta), collapse  = "|"), inputfile.ls,  value = T)



# generate obj
proj <- ArchRProject(
  ArrowFiles = inputfile.ls,
  outputDirectory = 'ArchRProj/mergealllib/ExN/P3-P15_R1',
  copyArrows = FALSE,
  geneAnnotation = geneAnnotaion.hg,
  genomeAnnotation = genomeAnnotation.hg
)


# subset cells
meta.pre <- readRDS('ArchRProj/mergealllib/P3-P6_R2_filterlq_filterdoulbet_meta.rds')
cell.pre <- rownames(meta.pre)[which(meta.pre$celltype.atac.prenatal %in% c('Ex-Newborn', 'IT-Immature', 'nIP', 
                                                                            'NonIT-Immature', 'RG'))]

meta.post <- readRDS('ArchRProj/mergealllib/P8-P15-ExN_R1_meta.rds')
cell.post <- rownames(meta.post)

meta.p7 <- readRDS('ArchRProj/mergealllib/P7_R2_meta.rds')
cell.p7 <- rownames(meta.p7)[which(meta.p7$celltype.atac.prenatal %in% c('Ex-Newborn', 'gIP', 'IT-Immature', 
                                                                         'L2/3 IT', 'L4/5 IT', 'L6 IT', 'NonIT'))]

cell.sel <- unique(c(cell.pre, cell.p7, cell.post))


proj
proj <- proj[cell.sel,]
proj


## Section: run lsi
##################################################
proj <- addIterativeLSI(
  ArchRProj = proj,
  useMatrix = "TileMatrix",
  #sampleCellsPre = 100000,
  #sampleCellsFinal = 2e05,
  varFeatures = 50000,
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
    maxClusters = NULL,
    sampleCells = 50000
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
    maxClusters = NULL,
    sampleCells = 50000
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

