##################################################
## Project: BrainVar2 scATAC --QC
## Script purpose: remove low quality cluster per majorclass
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
addArchRThreads(threads = 20) 
#proj1 <- loadArchRProject('ArchRProj/mergebyPeriod/P12-filterdoublet-lowquality/')
#cell.sel1 <- rownames(proj1@cellColData)[which(proj1$majorclass.atac == 'ExN' )]
#cell.sel2 <- rownames(proj1@cellColData)[c(which(proj1$majorclass.rna == 'ExN'), which(is.na(proj1$majorclass.rna)))]
#cell.sel <- intersect(cell.sel1, cell.sel2)
#plotEmbedding(proj1, highlightCells = cell.sel, name = 'majorclass.rna')
#saveRDS(cell.sel, file = 'ArchRProj/mergebyPeriod/P12-filterdoublet-lowquality_ExN_cellid.rds')

#proj1 <- loadArchRProject('ArchRProj/mergebyPeriod/P12-filterdoublet-lowquality_ExN/')
#cell.sel <- rownames(proj1@cellColData)[which(proj1$Cluster_TileLSI_harmony_res.0.8 == 'C16')]
#saveRDS(cell.sel, file = 'ArchRProj/mergebyPeriod/P12-filterdoublet-lowquality_ExN_lowquality_cellid.rds')


## Section: generate ArchR proj
##################################################
genomeAnnotation.hg <- readRDS('data/ArchrGenomeAnotation_custom_GRCh38v41-ARC.rds')
geneAnnotaion.hg <- readRDS('data/ArchrGeneAnnotation_custom_GRCh38v41-ARC.rds')
addArchRThreads(threads = 20) 


inputfile.ls <- list.files(path = 'Arrow/P12/', pattern = '.arrow', full.names = T)
# exclude low quality libraries
inputfile.ls <- grep('00379|H456DFCm.arrow|H480DFCm.arrow', inputfile.ls, invert = T, value = T)

samplename.ls <- str_replace_all(basename(inputfile.ls), '.arrow', '')


# generate obj
proj <- ArchRProject(
  ArrowFiles = inputfile.ls,
  outputDirectory = 'ArchRProj/mergebyPeriod/P12-filterdoublet-lowquality_ExN_filterlowquality/',
  copyArrows = FALSE,
  geneAnnotation = geneAnnotaion.hg,
  genomeAnnotation = genomeAnnotation.hg
)


## Section: remove doublet cluster celss
##################################################
cell.sel <- readRDS('ArchRProj/mergebyPeriod/P12-filterdoublet-lowquality_ExN_cellid.rds')
cell.filter <- readRDS('ArchRProj/mergebyPeriod/P12-filterdoublet-lowquality_ExN_lowquality_cellid.rds')
cell.sel <- setdiff(cell.sel, cell.filter)
proj <- proj[cell.sel, ]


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







