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
addArchRThreads(threads = 20) 






## Section: filter clusters with high pct of doublets
##################################################
# C8 average score ==1
# C14 doublet
#proj1 <- loadArchRProject('ArchRProj/mergebyPeriod/P12-filterdoublet/')
#cell.fl <- rownames(proj1@cellColData)[which( proj1$Cluster_TileLSI_res.0.8 %in% paste0('C', c(8,14)))]
#saveRDS(cell.fl, file = 'ArchRProj/mergebyPeriod/P12-lowquality-cellid.rds')

#  P7_R1_filterdoublet
#proj1 <- loadArchRProject('ArchRProj/mergebyPeriod/P7/P7_R1_filterdoublet/')
#cells <- rownames(proj1@cellColData)[which(proj1$Cluster_TileLSI_res.0.2 == 'C5')]
#saveRDS(cells, file = 'ArchRProj/mergebyPeriod/P7/P7_R1_lowquality_cellid.rds')

# P13_R0
#proj <- loadArchRProject('ArchRProj/mergebyPeriod/P13/P13_R0/')
#cells <- rownames(proj@cellColData)[which(proj$Cluster_TileLSI_res.0.2 %in% c( 'C11', 'C12'))]
#saveRDS(cells, file = 'ArchRProj/mergebyPeriod/P13/P13_R0_lowquality_cellid.rds')

# R13_R2
#proj <- loadArchRProject('ArchRProj/mergebyPeriod/P13/P13_R2_filterdoublet-lowquality/')
#cells <- rownames(proj@cellColData)[which(proj$Cluster_TileLSI_res.0.8 == 'C18')]
#saveRDS(cells, file = 'ArchRProj/mergebyPeriod/P13/p13_R2_lowquality_cellid.rds')

# P14_R1
#cells <- rownames(proj@cellColData)[which(proj$Cluster_TileLSI_res.0.2 %in% c( 'C5'))]
#saveRDS(cells, file = 'ArchRProj/mergebyPeriod/P14/P14_R1_lowquality_cellid.rds')

# P15
#cells <- rownames(proj@cellColData)[which(proj$Cluster_TileLSI_res.0.6 %in% c( 'C15'))]
#saveRDS(cells, file = 'ArchRProj/mergebyPeriod/P15/P15_R1_lowquality_cellid.rds')


## Section: generate ArchR proj
##################################################
genomeAnnotation.hg <- readRDS('data/ArchrGenomeAnotation_custom_GRCh38v41-ARC.rds')
geneAnnotaion.hg <- readRDS('data/ArchrGeneAnnotation_custom_GRCh38v41-ARC.rds')
addArchRThreads(threads = 20) 


previous <- function(){
  inputfile.ls <- list.files(path = 'Arrow/P15/', pattern = '.arrow', full.names = T)
  # exclude low quality libraries
  #pattern.arrow = 'H818DFCm.arrow' # P13
  #pattern.arrow = '00373N.arrow|00377N.arrow' # P14
  pattern.arrow = '00385N.arrow' # P15
  inputfile.ls <- grep(pattern.arrow, inputfile.ls, invert = T, value = T)
  
  #inputfile.ls <- grep('00379|H456DFCm.arrow|H480DFCm.arrow', inputfile.ls, invert = T, value = T)
  samplename.ls <- str_replace_all(basename(inputfile.ls), '.arrow', '')
  
}


inputfile.ls <- list.files(path = 'Arrow/P13', pattern = '.arrow', full.names = T)
pattern.arrow <- readRDS('data/BVar2_filtered_atac_libs.rds')
pattern.arrow <- paste(paste0(pattern.arrow, '.arrow'), collapse = '|')
inputfile.ls <- grep(pattern.arrow, inputfile.ls, invert = T, value = T)

samplename.ls <- str_replace_all(basename(inputfile.ls), '.arrow', '')


# generate obj
proj <- ArchRProject(
  ArrowFiles = inputfile.ls,
  outputDirectory = 'ArchRProj/mergebyPeriod/P13/P13_R3_filterdoublet-lowquality',
  copyArrows = FALSE,
  geneAnnotation = geneAnnotaion.hg,
  genomeAnnotation = genomeAnnotation.hg
)


## Section: remove doublet and lq cluster
##################################################
cell.c1 <- readRDS('ArchRProj/mergebyPeriod/P13/P13_R0_lowquality_cellid.rds')
cell.c2 <- readRDS('ArchRProj/mergebyPeriod/P13/P13_R1_doublet_cellid.rds')
cell.c3 <- readRDS('ArchRProj/mergebyPeriod/P13/p13_R2_lowquality_cellid.rds')
cell.sel <- unique(c(cell.c1, cell.c2, cell.c3))

#cell.c1 <- readRDS('ArchRProj/mergebyPeriod/P15/P15_R0_doublet_cellid.rds')
#cell.c2 <- readRDS('ArchRProj/mergebyPeriod/P15/P15_R1_lowquality_cellid.rds')
#cell.sel <- unique(c(cell.c1, cell.c2))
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
