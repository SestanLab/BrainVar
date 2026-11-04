##################################################
## Project: bv atac
## Script purpose: try signac for integration
## Date: 2024-06-10
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
.libPaths(c("/gpfs/gibbs/project/sestan/yl2699/R/4.3", .libPaths()))
setwd("/gpfs/gibbs/pi/sestan/yl2699/BrainVar2-ATAC")

# data
library(ArchR)
library(GenomicFeatures)
library(Signac)
library(BSgenome.Hsapiens.UCSC.hg38)

# format
library(data.table)
library(tidyverse)


## Section: generate ArchR proj
##################################################
genomeAnnotation.hg <- readRDS('data/ArchrGenomeAnotation_custom_GRCh38v41-ARC.rds')
geneAnnotaion.hg <- readRDS('data/ArchrGeneAnnotation_custom_GRCh38v41-ARC.rds')
addArchRThreads(threads = 20) 


## Section: count 500kb tile matrix
##################################################
fragpath <- '/gpfs/gibbs/pi/sestan/SestanCommonData/BrainVar2/cellranger_output/H476DFCm/H476DFCm_ARC/outs/atac_fragments.tsv.gz'

# 
total_counts <- CountFragments(fragpath)
cutoff <- 1000 # Change this number depending on your dataset!
barcodes <- total_counts[total_counts$frequency_count > cutoff, ]$CB


# Create a fragment object
frags <- CreateFragmentObject(path = fragpath, cells = barcodes)


# tile 500kb
# Load the hg38 genome
hg38 <- BSgenome.Hsapiens.UCSC.hg38
seqlengths <- seqlengths(hg38)
bin_size <- 500000
create_bins <- function(chr, len, bin_size) {
  starts <- seq(1, len, by = bin_size)
  ends <- pmin(starts + bin_size - 1, len)
  GRanges(seqnames = chr, ranges = IRanges(start = starts, end = ends))
}
gr_list <- lapply(names(seqlengths)[1:24], function(chr) {
  create_bins(chr, seqlengths[chr], bin_size)
})

gr <- do.call(c, gr_list)

# quantify fragments in each tile
counts <- FeatureMatrix(fragments = frags, features = gr, cells = barcodes)

# meta
proj <- loadArchRProject('ArchRProj/perlib/P8/H476DFCm/')


chrom_assay <- CreateChromatinAssay(
  counts = counts,
  sep = c(":", "-"),
  fragments = fragpath,
  min.cells = 0,
  min.features = 0
)

pbmc <- CreateSeuratObject(
  counts = chrom_assay,
  assay = "peaks"
)


# annotatio
library(EnsDb.Hsapiens.v79)
# extract gene annotations from EnsDb
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v79)
gr <- data.frame(annotations)
gr$seqnames <- paste0('chr', gr$seqnames)
annotations <- makeGRangesFromDataFrame(gr, keep.extra.columns = T)
# change to UCSC style since the data was mapped to hg38
seqlevels(annotations, pruning.mode = "coarse") <-  seqlevels(annotations)[1:24]
genome(annotations) <- "hg38"
Annotation(pbmc) <- annotations


# compute nucleosome signal score per cell
pbmc <- NucleosomeSignal(object = pbmc)

# compute TSS enrichment score per cell
pbmc <- TSSEnrichment(object = pbmc, fast = TRUE)

# add blacklist ratio and fraction of reads in peaks
#pbmc$pct_reads_in_peaks <- pbmc$peak_region_fragments / pbmc$passed_filters * 100
# not run
pbmc$blacklist_ratio <- FractionCountsInRegion(
  object = pbmc, 
  assay = 'peaks',
  regions = blacklist_hg38
)
pbmc$blacklist_ratio <- pbmc$blacklist_region_fragments / pbmc$peak_region_fragments



VlnPlot(
  object = pbmc,
  features = c('nCount_peaks', 'TSS.enrichment', 'blacklist_ratio', 'nucleosome_signal', 'pct_reads_in_peaks'),
  pt.size = 0.1,
  ncol = 5
)


pbmc <- subset(
  x = pbmc,
  subset = 
    blacklist_ratio < 0.2 &
    TSS.enrichment > 3
)
pbmc

length(intersect(pbmc$cellid, proj$cellNames))


pbmc <- RunTFIDF(pbmc)
pbmc <- FindTopFeatures(pbmc, min.cutoff = 'q0')
pbmc <- RunSVD(pbmc)

DepthCor(pbmc)


pbmc <- RunUMAP(object = pbmc, reduction = 'lsi', dims = 2:30)
pbmc <- FindNeighbors(object = pbmc, reduction = 'lsi', dims = 2:30)
pbmc <- FindClusters(object = pbmc, verbose = FALSE, algorithm = 3)
DimPlot(object = pbmc, label = TRUE) + NoLegend()
