##################################################
## Project: bv
## Script purpose: create project for RNA-ATAC-shared cells, try to use the annotation of RNA_celltype_v2 for prenatal samples
## Date: July 28, 2025
## Author: Yuting Liu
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


## Section: load arrow files
##################################################
period <- 'P5'

createproj <- function(){
  
  # get library list
  meta <- data.table::fread(sprintf('data/multiome_sharedcells/%s_atac_peakmatrix_peakbyperiod_sharedcells_meta.tsv', period))
  rownames(meta) <- meta$V1
  
  
  
  inputfile.ls <- list.files(path = paste0('Arrow/', period), pattern = '.arrow', full.names = T)
  inputfile.ls <- grep(paste(paste0(unique(meta$Sample), '.arrow'), collapse = '|'), inputfile.ls, value = T)
  
  
  # generate obj
  proj <- ArchRProject(
    ArrowFiles = inputfile.ls,
    outputDirectory = paste0('ArchRProj/mergebyPeriod_sharedcells/', period),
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
  
  
  ## Section: call peak
  ##################################################
  table(proj$rna_celltype_v2)
  
  ## Section: create pseudobulk
  ##################################################
  proj <-
    addGroupCoverages(
      proj,
      groupBy = 'rna_celltype_v2',
      minCells = 200,
      maxCells = max(table(proj$Sample, proj$rna_celltype_v2)),
      maxReplicates = length(unique(proj$Sample)),
      maxFragments = 500*10^6
    )
  
  
  proj <- saveArchRProject(proj, load = T)
  print('step2 Groupcoverage is done')
  
  
  
  
  ## Section: call peaks
  ##################################################
  proj <- addReproduciblePeakSet(
    ArchRProj = proj,
    groupBy = "rna_celltype_v2",
    genomeSize = 2.7e09,
    pathToMacs2 = '/vast/palmer/apps/avx2/software/MACS2/2.2.7.1-foss-2020b-Python-3.8.6/bin/macs2',
    minCells = 200,
    cutOff = 0.05,
    force = TRUE, 
    reproducibility = as.character(max(c(ceiling(length(unique(proj$Sample))/5), 2)))
  )
  
  
  proj <- addPeakMatrix(proj, binarize = TRUE, force = TRUE)  
  
  proj <- saveArchRProject(proj, load = T)
  
  print('step3 call peak is done')
  
  
}

## Section: add bigwig
##################################################
proj <- loadArchRProject('ArchRProj/mergebyPeriod_sharedcells/P5/')
getGroupBW(
  ArchRProj = proj,
  groupBy = "rna_celltype_v2",
  normMethod = "ReadsInTSS",
  tileSize = 100,
  maxCells = 1e05,
  ceiling = 4,
  verbose = TRUE,
  threads = getArchRThreads(),
  logFile = createLogFile("getGroupBW")
)
