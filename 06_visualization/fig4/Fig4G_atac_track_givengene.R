############################################################
## Project: bvar
## Script: show track for given regions
## Description: 
## Date: April 30, 2026
## Author: Yuting Liu
############################################################


## Section: set env
############################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RA")




suppressPackageStartupMessages({
  library(Gviz)
  library(EnsDb.Hsapiens.v86)
  library(GenomeInfoDb)
})


## -----------------------------
## 1. Input
## -----------------------------
## BigWig dirs by period



## -----------------------------
## Match bigWig files
## -----------------------------
bw.base.shared <- "/gpfs/ycga/work/sestan/yl2699/BrainVar2-ATAC/ArchRProj/mergebyPeriod_sharedcells"
bw.base.all    <- "/gpfs/ycga/work/sestan/yl2699/BrainVar2-ATAC/ArchRProj/mergebyPeriod"

periods <- c( "P5", "P8", "P10", "P12")
celltype <- "L2.3.IT"

track.cols <- setNames(
  rep("#1F78B4", length(periods)),
  periods
)

region <- list(
  chr = "chr2",
  start = 77.3e6,
  end = 77.9e06,
  name = "LRRTM4"
)

get_bw_period <- function(period, celltype) {
  
  ## extract numeric part (works for "P3", "P10", etc.)
  period.num <- as.integer(gsub("^P", "", period))
  
  ## -----------------------------
  ## 1. decide celltype
  ## -----------------------------
  ct <- if (period.num <= 6) {
    "IT.Immature"
  } else {
    celltype
  }
  
  ## -----------------------------
  ## 2. decide directory
  ## -----------------------------
  if (period.num <= 6) {
    bw.dir <- file.path(
      bw.base.shared,
      period,
      "GroupBigWigs",
      "rna_celltype_v2"
    )
  } else {
    bw.dir <- file.path(
      bw.base.all,
      period,
      "GroupBigWigs",
      "atac_celltype_v2"
    )
  }
  
  ## -----------------------------
  ## 3. find bw file
  ## -----------------------------
  all.bw <- list.files(bw.dir, pattern = "\\.bw$", full.names = TRUE)
  
  f <- all.bw[grepl(
    paste0("^", ct, "-TileSize-100"),
    basename(all.bw)
  )]
  
  if (length(f) == 0) {
    stop("Missing: ", ct, " in ", period, "\nDir: ", bw.dir)
  }
  
  f[1]
}
bw.files <- setNames(
  lapply(periods, get_bw_period, celltype = celltype),
  periods
)

bw.files


## check
bw.files
## -----------------------------
## 3. Tracks
## -----------------------------
axis.track <- GenomeAxisTrack()

data.tracks <- lapply(names(bw.files), function(p) {
  DataTrack(
    range = bw.files[[p]],
    genome = "hg38",
    chromosome = region$chr,
    from = region$start,
    to = region$end,
    type = "histogram",
    name = paste0(celltype, "_", p),
    col.histogram = track.cols[[p]],
    fill.histogram = track.cols[[p]],
    background.title = "white",
    col.title = "black",
    cex.title = 0.8
  )
})

## Gene track

## -----------------------------
## Gene track: all genes in region
## -----------------------------

library(Gviz)
library(rtracklayer)
library(GenomicRanges)

gtf.file <- "data/gencode.v49.basic.annotation.gtf.gz"

gtf <- import(gtf.file)

## keep only standard chromosomes
keep.chr <- paste0("chr", c(1:22, "X", "Y", "M"))
gtf <- gtf[as.character(seqnames(gtf)) %in% keep.chr]

## keep exons only
exon.gr <- gtf[gtf$type == "exon"]

## restrict to region
exon.gr <- exon.gr[
  as.character(seqnames(exon.gr)) == region$chr &
    start(exon.gr) <= region$end &
    end(exon.gr) >= region$start
]

## remove incomplete records
exon.gr <- exon.gr[
  !is.na(exon.gr$gene_id) &
    !is.na(exon.gr$transcript_id)
]

## IMPORTANT: create Gviz-recognized columns
exon.gr$gene <- as.character(exon.gr$gene_id)
exon.gr$transcript <- as.character(exon.gr$transcript_id)

exon.gr$symbol <- as.character(exon.gr$gene_name)
exon.gr$symbol[is.na(exon.gr$symbol) | exon.gr$symbol == ""] <-
  exon.gr$gene[is.na(exon.gr$symbol) | exon.gr$symbol == ""]

exon.gr$feature <- "exon"

## sanity check
table(exon.gr$symbol)

gene.track <- GeneRegionTrack(
  range = exon.gr,
  genome = "hg38",
  chromosome = region$chr,
  name = "Genes",
  col = "grey65",
  fill = "#F4C46A",
  col.line = "grey75",
  col.arrow = "grey75",
  background.title = "grey85",
  col.title = "white",
  fontcolor.title = "white",
  cex.group = 0.75
)

displayPars(gene.track) <- list(
  collapseTranscripts = "meta",
  shape = "arrow",
  transcriptAnnotation = "symbol",
  exonAnnotation = NULL,
  showFeatureId = FALSE,
  stacking = "squish"
)


## -----------------------------
## 4. Plot
## -----------------------------
pdf(paste0("../BrainVar2-RNA-V2/result/fig4/N9_atac_track_givegene_crossages/", region$name, "_tracks.pdf"),
    width = 12,
    height = 2 + length(data.tracks) * 0.5)

plotTracks(
  c(list(axis.track), data.tracks, list(gene.track)),
  from = region$start,
  to = region$end,
  chromosome = region$chr,
  sizes = c(0.5, rep(1, length(data.tracks)), 3),
  background.panel = "white"
)


dev.off()

