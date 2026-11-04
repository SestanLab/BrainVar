##################################################
## Project: brainvar2 atac -- QC
## Script purpose: generate custom gene annotation
## Date: 2023-11-21
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
options(warn=-1)
setwd("/gpfs/gibbs/pi/sestan/yl2699/BrainVar2-ATAC")

# data
library(ArchR)
library(GenomicFeatures)

# format
library(data.table)
library(tidyverse)

addArchRGenome('hg38')


## Section: generate ArchRGenome using the same gtf file for RNA-seq mapping
##################################################
# load gtf file
txdb.hg <- makeTxDbFromGFF(file = '/gpfs/gibbs/pi/sestan/SestanCommonData/BrainVar2/reference/GRCh38v41_ARC/genes/genes.gtf.gz',
                           dataSource = 'Genecode')

# remove chrM and non-standard chromosome 
seqlevels(txdb.hg) <- paste0('chr', c(1:22, 'X', 'Y'))

# get genes
genes.hg <- GenomicFeatures::genes(txdb.hg)
genes.hg <- sort(sortSeqlevels(genes.hg), ignore.strand = TRUE)

# add gene symbol
gff.hg <- rtracklayer::import('/gpfs/gibbs/pi/sestan/SestanCommonData/BrainVar2/reference/GRCh38v41_ARC/genes/genes.gtf.gz')
gff.hg <- gff.hg[which(gff.hg$type == 'gene'),]
gff.hg <- gff.hg[match(genes.hg$gene_id, gff.hg$gene_id),]
genes.hg$symbol <- gff.hg$gene_name


# get exons
extractExon <- function(TxDb) {
  exons <- unlist(GenomicFeatures::exonsBy(TxDb, by = "tx"))
  exons$tx_id <- names(exons)
  mcols(exons)$gene_id <-
    suppressMessages(AnnotationDbi::select(
      TxDb,
      keys = paste0(mcols(exons)$tx_id),
      column = "GENEID",
      keytype = "TXID"
    )[, "GENEID"])
  exons <- exons[!is.na(mcols(exons)$gene_id),]
  #mcols(exons)$symbol <- suppressMessages(AnnotationDbi::mapIds(OrgDb,
  #                                                              keys = mcols(exons)$gene_id, column = "SYMBOL", keytype = annoStyle,
  #                                                              multiVals = "first"))
  #mcols(exons)$symbol[is.na(mcols(exons)$symbol)] <- paste0("NA_",
  #                                                          mcols(exons)$gene_id)[is.na(mcols(exons)$symbol)]
  mcols(exons)$symbol <- mcols(exons)$gene_id
  names(exons) <- NULL
  mcols(exons)$exon_id <- NULL
  mcols(exons)$exon_name <- NULL
  mcols(exons)$exon_rank <- NULL
  mcols(exons)$tx_id <- NULL
  exons <- sort(sortSeqlevels(exons), ignore.strand = TRUE)
}

exons.hg <- extractExon(txdb.hg)
tss.hg <-
  unique(GenomicRanges::resize(
    GenomicFeatures::transcripts(txdb.hg),
    width = 1,
    fix = "start"
  ))

geneAnnotation.hg <-
  createGeneAnnotation(genes = genes.hg, exons = exons.hg, TSS = tss.hg)


# genome annotation
genome = getGenomeAnnotation()


# save
saveRDS(genome, file = 'data/ArchrGenomeAnotation_custom_GRCh38v41-ARC.rds')
saveRDS(geneAnnotation.hg, file = 'data/ArchrGeneAnnotation_custom_GRCh38v41-ARC.rds')



