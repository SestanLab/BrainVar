##################################################
## Project: brainvar2 atac -- QC
## Script purpose: generate .arrow files and add doublet scores 
## Date: 2023-11-21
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




## Section: set ArchR param
##################################################
addArchRThreads(20)
genomeAnnotation.hg <- readRDS('data/ArchrGenomeAnotation_custom_GRCh38v41-ARC.rds')
geneAnnotaion.hg <- readRDS('data/ArchrGeneAnnotation_custom_GRCh38v41-ARC.rds')


## Section: create arrow file
##################################################
# random select 20 samples, check the nFrags distribution
# cellular barcode vs non-cellular barcode

#set.seed(100)
period.sel = 1

meta.df <- fread('data/BVar2_ATAC_cellranger_summary_brief_lyt_20231120.csv')
meta.df <- meta.df[which(meta.df$Period == period.sel),]
sample.ls <- meta.df$Sample.ID

getArrow <- function(SampleID){
  arrow.file <- paste0('/gpfs/gibbs/pi/sestan/SestanCommonData/BrainVar2/cellranger_output/', SampleID, 
                       '/', SampleID, '_ARC/outs/atac_fragments.tsv.gz')
  if(file.exists(arrow.file)){
    ArrowFile <- createArrowFiles(
      inputFiles = arrow.file,
      sampleNames = SampleID,
     # outputNames = paste0('Arrow/P', period.sel, '/', SampleID),
      geneAnnotation = geneAnnotaion.hg,
      genomeAnnotation = genomeAnnotation.hg,
      QCDir = paste0('QualityControl/P', period.sel),
      minTSS = 4,
      minFrags = 1000,
      addTileMat = TRUE,
      addGeneScoreMat = TRUE
      
    )
  }else{
    print(paste0('Fragment file for ', SampleID, ' does not exit'))
  }
  
  
}



map(sample.ls[3], getArrow)



## Section: add doublet score
##################################################
addDoublet <- function(SampleID){
  arrow.file <- paste0('Arrow/P12/', SampleID, '.arrow')
  if(file.exists(arrow.file)){
   doubScore <- addDoubletScores(
     input = arrow.file,
     outDir = 'QualityControl/P12/'
      
    )
  }else{
    print(paste0('Arrow file for ', SampleID, ' does not exit'))
  }
  
  
}

#sample.ls <- meta.df$Sample.ID

#map(sample.ls[1:2], addDoublet)


