##################################################
## Project: brainvar2 atac -- QC
## Script purpose: generate .arrow files and retrieve QC metrix for given samples
## Date: 2023-11-21
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
.libPaths(c("/gpfs/gibbs/project/sestan/yl2699/R/4.3", .libPaths()))
options(warn=-1)
setwd("/gpfs/gibbs/pi/sestan/yl2699/BrainVar2-ATAC")

# data
library(ArchR)
library(GenomicFeatures)
library(BSgenome.Hsapiens.UCSC.hg38)

# format
library(data.table)
library(tidyverse)




## Section: set ArchR param
##################################################
addArchRThreads(10)
genomeAnnotation.hg <- readRDS('data/ArchrGenomeAnotation_custom_GRCh38v41-ARC.rds')
geneAnnotaion.hg <- readRDS('data/ArchrGeneAnnotation_custom_GRCh38v41-ARC.rds')


## Section: create arrow file
##################################################
# random select 20 samples, check the nFrags distribution
# cellular barcode vs non-cellular barcode

set.seed(100)

meta.df <- fread('data/BVar2_ATAC_cellranger_summary_brief_lyt_20231120.csv')
#meta.df <- meta.df[-sample.int(nrow(meta.df), 20, replace = F),]
meta.df <- meta.df[which(meta.df$Period == 12),]

getArrow <- function(SampleID){
  arrow.file <- paste0('/gpfs/gibbs/pi/sestan/SestanCommonData/BrainVar2/cellranger_output/', SampleID, 
                       '/', SampleID, '_ARC/outs/atac_fragments.tsv.gz')
  if(file.exists(arrow.file)){
    ArrowFile <- createArrowFiles(
      inputFiles = arrow.file,
      sampleNames = paste0(SampleID, '.nofilter'),
      geneAnnotation = geneAnnotaion.hg,
      genomeAnnotation = genomeAnnotation.hg,
      QCDir = 'QualityControl_nofilter/',
      minTSS = 0,
      minFrags = 0,
      addTileMat = FALSE,
      addGeneScoreMat = FALSE
      
    )
  }else{
    print(paste0('Fragment file for ', SampleID, ' does not exit'))
  }
  
  
}

sample.ls <- meta.df$Sample.ID

map(sample.ls, getArrow)

