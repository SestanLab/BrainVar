##################################################
## Project: BrainVar2 ATAC --QC
## Script purpose: within library filtering, exploring doublet
## Date: 2023-Nov-24 
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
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
addArchRThreads(4)
genomeAnnotation.hg <- readRDS('data/ArchrGenomeAnotation_custom_GRCh38v41-ARC.rds')
geneAnnotaion.hg <- readRDS('data/ArchrGeneAnnotation_custom_GRCh38v41-ARC.rds')


inputfile <- 'Arrow/P12/H471DFCm.arrow'

# generate obj
proj <- ArchRProject(
  ArrowFiles = inputfile,
  outputDirectory = 'tmp/ArchRProject_H471DFCm_test',
  copyArrows = F,
  geneAnnotation = geneAnnotaion.hg,
  genomeAnnotation = genomeAnnotation.hg
)

# subset 
proj <- proj[sample.int(9746, 100, replace = F),]
doubScore <- addDoubletScores({
  input = proj
})
