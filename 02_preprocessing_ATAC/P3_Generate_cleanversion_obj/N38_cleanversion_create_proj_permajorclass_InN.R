##################################################
## Project: bv atac
## Script purpose: generate proj per majorclass
## Date: 2024-07-25
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
.libPaths(c("/gpfs/gibbs/project/sestan/yl2699/R/4.3", .libPaths()))
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-ATAC")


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




pre <- function(){
  # select libs
  meta <- readRDS('data/BVar2_atac_cellpassingfiltering_P3-P15_meta.rds')
  celltype.sel <- c("CGE-Immature", "MGE-Immature", 'Sst', "Pvalb" , "Lamp5 Lhx6",     "Vip",  "Lamp5"  ,        "Pax6" ,          "Chandelier",     "Sncg" ,   "Sst Chodl" )
  meta <- meta[which(meta$atac_celltype_v2 %in% celltype.sel), ]
  
  
  inputfile.ls <- list.files(path = 'Arrow/', pattern = '.arrow', full.names = T, recursive = T)
  inputfile.ls <- grep(paste(unique(meta$library), collapse  = "|"), inputfile.ls,  value = T)
  
  
  
  # generate obj
  proj <- ArchRProject(
    ArrowFiles = inputfile.ls,
    outputDirectory = 'ArchRProj/mergebyMajorclass/P3-P15_InN_R1',
    copyArrows = FALSE,
    geneAnnotation = geneAnnotaion.hg,
    genomeAnnotation = genomeAnnotation.hg
  )
  
  
  # subset cells, add meta
  
  cell.share <- intersect(proj$cellNames, rownames(meta))
  
  
  print(paste0('Number of detected cell before filtering ', length(proj$cellNames)))
  proj <- proj[cell.share, ]
  print(paste0('Number of detected cell after filtering ', length(proj$cellNames)))
  
  meta <- meta[match(proj$cellNames, rownames(meta)),]
  proj@cellColData <- DataFrame(cbind(proj@cellColData, meta))
  
  print("step1 createing project is done")
  
  
  #proj$celltype_period <- paste(proj$atac_celltype_v2, paste0('P', proj$Period), sep = ':' )
  
  
  ## Section: create pseudobulk
  ##################################################
  proj <-
    addGroupCoverages(
      proj,
      groupBy = 'atac_celltype_v2',
      sampleLabels = 'Period',
      minCells = 200,
      maxCells = max(table(proj$Period, proj$atac_celltype_v2)),
      maxReplicates = length(unique(proj$Period)),
      minReplicates = 2,
      maxFragments = 5000*10^6
    )
  
  
  proj <- saveArchRProject(proj, load = T)
  print('step2 Groupcoverage is done')
  
}


proj <- loadArchRProject('ArchRProj/mergebyMajorclass/P3-P15_InN_R1/')


## Section: call peaks
##################################################
proj <- addReproduciblePeakSet(
  ArchRProj = proj,
  groupBy = 'atac_celltype_v2',
  genomeSize = 2.7e09,
  pathToMacs2 = '/vast/palmer/apps/avx2/software/MACS2/2.2.7.1-foss-2020b-Python-3.8.6/bin/macs2',
  minCells = 200,
  cutOff = 0.05,
  force = TRUE, 
  reproducibility = "2"
)


proj <- addPeakMatrix(proj, binarize = TRUE, force = TRUE)  

proj <- saveArchRProject(proj, load = T)

print('step3 call peak is done')


## Section: LSI on peaks
##################################################
proj <- addIterativeLSI(
  ArchRProj = proj,
  useMatrix = "PeakMatrix",
  name = "IterativeLSI_peak",
  varFeatures = 50000, 
  sampleCellsPre = NULL,
  projectCellsPre = TRUE, 
  force = TRUE, 
  iterations = 4
)

## Section: batch effect
##################################################
proj <- addHarmony(
  ArchRProj = proj,
  reducedDims = "IterativeLSI_peak",
  name = "Harmony_peak",
  groupBy = "Sample", 
  force = TRUE
)


## Section: clustering
##################################################

for (i in seq(0.2, 1, 0.2)) {
  proj <- addClusters(
    input = proj,
    reducedDims = "Harmony_peak",
    name = str_c("Cluster_HarmonyPeak_res.", i),
    resolution = i,
    force = TRUE, 
    corCutOff = 0.5, 
    maxClusters = NULL
  ) 
  
  proj <- addClusters(
    input = proj,
    reducedDims = "IterativeLSI_peak",
    name = str_c("Cluster_NoHarmonyPeak_res.", i),
    resolution = i,
    force = TRUE,
    corCutOff = 0.5, 
    maxClusters = NULL
  ) 
}



## Section:  dimension reduction 
##################################################
proj %<>% addUMAP(
  ArchRProj = .,
  reducedDims = "Harmony_peak",
  nNeighbors = 40,
  name = "UMAP_HarmonyPeak",
  force = TRUE
)  %>% addUMAP(
  ArchRProj = .,
  reducedDims = "IterativeLSI_peak",
  nNeighbors = 40,
  name = "UMAP_NoHarmonyPeak",
  force = TRUE
)





## Section: save proj after first-round clustering
##################################################
saveArchRProject(ArchRProj = proj, load = FALSE)


proj <- saveArchRProject(proj)


