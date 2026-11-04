##################################################
## Project: bv 
## Script purpose: identify temporal-dynamic genes
## Date: 2025-03-10
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA")


library(Seurat)
library(SingleCellExperiment)
library(WGCNA)
library(tradeSeq)
library(edgeR)
library(stringr)



## Section: load data
##################################################
args <- commandArgs(trailingOnly = TRUE)

# Access arguments
celltype1 <- args[1]
celltype2 <- args[2]



combined1 <- readRDS(paste0('data/genemodule/', celltype1, '_allperiods_pseudobulk_library_seurat_D250308.rds'))
combined1$celltype <- celltype1

combined2 <- readRDS(paste0('data/genemodule/', celltype2, '_allperiods_pseudobulk_library_seurat_D250308.rds'))
combined2$celltype <- celltype2

combined <- merge(combined1, combined2)
combined <- JoinLayers(combined)


## Section: filter lowly expressed genes
##################################################
ct <- as.matrix(combined@assays$RNA@layers$counts)
colnames(ct) <- colnames(combined)
rownames(ct) <- rownames(combined)
dim(ct)


#y <- DGEList(counts = ct, group =factor(paste0(combined2$period, combined$celltype)))
#keep <- filterByExpr(y, group = factor(paste0(combined2$period, combined$celltype)))
#table(keep)
#keep.gn <- rownames(y)[keep]

trad1 <- readRDS(paste0('data/genemodule/tradseq_modeling/', celltype1, '_allperiods_tradseq_fitgam_byperiod.rds'))
trad2 <- readRDS(paste0('data/genemodule/tradseq_modeling/', celltype2, '_allperiods_tradseq_fitgam_byperiod.rds'))
keep.gn <- unique(c(rownames(trad1), rownames(trad2)))

ct <- ct[keep.gn, ]
dim(ct)



## Section: filter temporally-static gene
##################################################
# tradseq para
pseudotime <- cbind(as.numeric(as.character(combined$period)), as.numeric(as.character(combined$period))) # Pseudotime vector
cellWeights <- cbind(rep(c(1,0), times = c(ncol(combined1), ncol(combined2))),
                     rep(c(0,1), times = c(ncol(combined1), ncol(combined2)))) # All samples in a single lineage


# Fit GAM:
sce <- fitGAM(counts = ct,
              pseudotime = pseudotime,
              cellWeights = cellWeights)

saveRDS(sce, file = paste0('data/genemodule/tradseq_modeling/CompLineage_', celltype1, 'vs', celltype2, '_tradseq_fitgam_byperiod.rds'))


patternRes <- patternTest(sce, nPoints = 13)
patternRes$p.adjust <- p.adjust(patternRes$pvalue, method = 'BH')
saveRDS(patternRes, file = paste0('data/genemodule/tradseq_modeling/CompLineage_', celltype1, 'vs', celltype2, '_tradseq_fitgam_byperiod_patterntest.rds'))

print(paste0(celltype1, ' vs ', celltype2, ' is done'))

selGene <- function(){
  # select significant genes
  patternRes <- patternTest(sce, nPoints = 13)
  patternRes$p.adjust <- p.adjust(patternRes$pvalue, method = 'BH')
  
  gene.sel <- rownames(patternRes)[which(patternRes$p.adjust < 0.05 & patternRes$fcMedian > 1)]
  
  
  oPat <- patternRes[order(patternRes$waldStat, decreasing = T),]
  head(rownames(patternRes)[oPat])
  plotSmoothers(sce, ct, gene = rownames(patternRes)[oPat][1])
  
  
}


