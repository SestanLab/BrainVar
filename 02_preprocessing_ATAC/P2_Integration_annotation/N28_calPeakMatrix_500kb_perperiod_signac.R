##################################################
## Project: bv atac
## Script purpose: calculate peak matrix per period by signac
## Date: 2024-06-26
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
.libPaths(c("/gpfs/gibbs/project/sestan/yl2699/R/4.3", .libPaths()))
setwd("/gpfs/gibbs/pi/sestan/yl2699/BrainVar2-ATAC")

# data
library(ArchR)
library(Signac)
library(GenomicFeatures)
library(BSgenome.Hsapiens.UCSC.hg38)

# format
library(data.table)
library(tidyverse)


## Section: generate signac obj
##################################################
proj.tmp <- loadArchRProject('ArchRProj/mergebyPeriod/P3/P3_R0/')

frag.obj <- unique(proj.tmp$Sample) %>% map(~{
  fragpath <- paste0('/gpfs/gibbs/pi/sestan/SestanCommonData/BrainVar2/cellranger_output/', .x,
                     '/', .x, '_ARC/outs/atac_fragments.tsv.gz')
  frags <- CreateFragmentObject(path = fragpath)
  return(frags)
})


# 500kb tile
seqlen <- end(proj.tmp@genomeAnnotation$chromSizes)
names(seqlen) <- seqnames(proj.tmp@genomeAnnotation$chromSizes)

bin.gr <- unlist(tileGenome(seqlen, tilewidth = 5e05))


# create count matrix
counts <- FeatureMatrix(fragments = frag.obj, features = bin.gr, cells = getCellNames(proj.tmp))

# 
