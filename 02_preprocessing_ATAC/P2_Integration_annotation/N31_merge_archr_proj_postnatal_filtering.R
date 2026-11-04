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



# load meta
period.ls <- paste0('P', 8:15)

meta.ls <- period.ls %>% map(~{
  meta <- readRDS(paste0('ArchRProj/mergebyPeriod/', .x, '_meta.rds'))
  meta <- meta[, c('Sample',  'majorclass.atac')]
  return(meta)
})
meta <- do.call('rbind', meta.ls)


# select libs
inputfile.ls <- list.files(path = 'Arrow/', pattern = '.arrow', full.names = T, recursive = T)
inputfile.ls <- grep(paste(unique(meta$Sample), collapse  = "|"), inputfile.ls,  value = T)

# select non-neural cells
cell.sel <- rownames(meta)[which(meta$majorclass.atac %in% c('InN', 'ExN'))]


# generate obj
proj <- ArchRProject(
  ArrowFiles = inputfile.ls,
  outputDirectory = 'ArchRProj/mergealllib/P8-P15-ExNInN_R2_filterlq_filterdoublet',
  copyArrows = FALSE,
  geneAnnotation = geneAnnotaion.hg,
  genomeAnnotation = genomeAnnotation.hg
)

# subset cells
proj
proj <- proj[cell.sel, ]
proj

# filter cells
#proj <- loadArchRProject('ArchRProj/mergealllib/P8-P15-ExNInN_R1/')
#cell.fl <- getCellNames(proj)[which(proj$rna_sdf_class == 'Doublet' | proj$Cluster_TileLSI_res.0.6 %in% c('C8', 'C13'))]
#saveRDS(cell.fl, file = 'ArchRProj/mergealllib/P8-P15-ExNInN_R1_doubletlowquality_cellid.rds')

# subset cells
cell.fl <- readRDS('ArchRProj/mergealllib/P8-P15-ExNInN_R1_doubletlowquality_cellid.rds')
proj <- proj[setdiff(proj$cellNames, cell.fl) ]
proj

## Section: run lsi
##################################################
proj <- addIterativeLSI(
  ArchRProj = proj,
 # sampleCellsPre = NULL,
#  projectCellsPre = TRUE, 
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





