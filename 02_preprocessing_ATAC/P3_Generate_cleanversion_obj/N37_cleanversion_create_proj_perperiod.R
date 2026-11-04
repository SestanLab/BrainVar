##################################################
## Project: bv atac
## Script purpose: generate proj per period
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



# get period from command line
#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)
period <- args[1]

pre <- function(){
  meta <- readRDS('data/BVar2_atac_cellpassingfiltering_P3-P15_meta.rds')
  meta <- meta[which(meta$Period == str_replace_all(period,'P', '')),]
  
  inputfile.ls <- list.files(path = paste0('Arrow/', period), pattern = '.arrow', full.names = T)
  inputfile.ls <- grep(paste(paste0(unique(meta$Sample), '.arrow'), collapse = '|'), inputfile.ls, value = T)
  
  
  # generate obj
  proj <- ArchRProject(
    ArrowFiles = inputfile.ls,
    outputDirectory = paste0('ArchRProj/mergebyPeriod/', period),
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
  
  
  ## Section: create pseudobulk
  ##################################################
  proj <-
    addGroupCoverages(
      proj,
      groupBy = 'atac_celltype_v2',
      minCells = 200,
      maxCells = max(table(proj$Sample, proj$atac_celltype_v2)),
      maxReplicates = length(unique(proj$Sample)),
      maxFragments = 500*10^6
    )
  
  
  proj <- saveArchRProject(proj, load = T)
  print('step2 Groupcoverage is done')
  
  
}


proj <- loadArchRProject(paste0('ArchRProj/mergebyPeriod/', period))

## Section: call peaks
##################################################
proj <- addReproduciblePeakSet(
  ArchRProj = proj,
  groupBy = "atac_celltype_v2",
  genomeSize = 2.7e09,
  pathToMacs2 = '/vast/palmer/apps/avx2/software/MACS2/2.2.7.1-foss-2020b-Python-3.8.6/bin/macs2',
  minCells = 200,
  cutOff = 0.05,
  additionalParams = "--nomodel",
  force = TRUE, 
  #reproducibility = as.character(max(c(ceiling(length(unique(proj$Sample))/5), 2)))
  reproducibility = "2" # for p5/8/12, if set reproducibility too high, some of the cell types with only two replicates will be detected none peaks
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
  iterations = 4,
  force = TRUE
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

for (i in seq(0.2, 0.4, 0.2)) {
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





