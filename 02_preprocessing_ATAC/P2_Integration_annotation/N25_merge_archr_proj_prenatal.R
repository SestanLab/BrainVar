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


inputfile.ls <- list.files(path = 'Arrow/', pattern = '.arrow', full.names = T, recursive = T)
period.ls <- paste0('P', 3:6)
sample.ls <- period.ls %>% map(~{
  meta <- readRDS(paste0('ArchRProj/mergebyPeriod/', .x, '_meta.rds'))
  sample.vec <- unique(meta$Sample)
  return(sample.vec)
})
inputfile.ls <- grep(paste(unlist(sample.ls), collapse  = "|"), inputfile.ls,  value = T)

#samplename.ls <- str_replace_all(basename(inputfile.ls), '.arrow', '')


# generate obj
proj <- ArchRProject(
  ArrowFiles = inputfile.ls,
  outputDirectory = 'ArchRProj/mergealllib/P3-P6_R2_filterlq_filterdoulbet',
  copyArrows = FALSE,
  geneAnnotation = geneAnnotaion.hg,
  genomeAnnotation = genomeAnnotation.hg
)


## Section: remove doublet cluster celss
##################################################
cell.sel1 <- readRDS('ArchRProj/mergealllib/P3-P6_R0_lowquality_cellid.rds')
cell.sel2 <- readRDS('ArchRProj/mergealllib/P3-P6_R1_lowquality_doublets_cellid.rds')
cell.sel <- unique(c(cell.sel1, cell.sel2))
proj <- proj[setdiff(proj$cellNames, cell.sel) ]


# filter low quality cells
# P3-P6 R0
#proj2 <- loadArchRProject('ArchRProj/mergealllib/P3-P6/')
#dl.cells = getCellNames(proj2)[which(proj2$Cluster_TileLSI_res.0.6 == 'C28')]
#saveRDS(dl.cells, file = 'ArchRProj/mergealllib/P3-P6_R0_lowquality_cellid.rds')


# P3-P6 R1
#proj <- loadArchRProject('ArchRProj/mergealllib/P3-P6_R1_filterlq/')
#dl.cells <- getCellNames(proj)[unique(c(which(proj$Cluster_TileLSI_res.0.2 == 'C7'), which(proj$Cluster_TileLSI_res.0.4 == 'C15'))) ]
#saveRDS(dl.cells, file = 'ArchRProj/mergealllib/P3-P6_R1_lowquality_doublets_cellid.rds')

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
for (i in seq(0.2, 0.6, 0.2)) {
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





