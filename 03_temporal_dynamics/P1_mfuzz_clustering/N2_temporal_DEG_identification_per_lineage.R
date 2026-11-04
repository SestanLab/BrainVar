##################################################
## Project: bv 
## Script purpose: identify temporal-dynamic genes
## Date: 2025-03-10
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")


library(Seurat)
library(SingleCellExperiment)
library(WGCNA)
library(tradeSeq)
library(edgeR)
library(stringr)



## Section: load data
##################################################
combined <- readRDS('data/genemodule/lineage-seurat/L6IT_allperiods_pseudobulk_library_seurat_D250308.rds')




## Section: filter lowly expressed genes
##################################################
ct <- as.matrix(combined@assays$RNA@layers$counts)
colnames(ct) <- combined$library
rownames(ct) <- rownames(combined[['RNA']])
dim(ct)


y <- DGEList(counts = ct, group =factor(combined$period))
keep <- filterByExpr(y, group = factor(combined$period))
table(keep)
keep.gn <- rownames(y)[keep]

ct <- ct[keep.gn, ]
dim(ct)



## Section: filter temporally-static gene
##################################################
# tradseq para
pseudotime <- as.numeric(as.character(combined$period)) # Pseudotime vector
cellWeights <- matrix(1, nrow = ncol(ct), ncol = 1) # All samples in a single lineage


# Fit GAM:
sce <- fitGAM(counts = ct,
              pseudotime = pseudotime,
              cellWeights = cellWeights)

saveRDS(sce, file = 'data/genemodule/tradseq_modeling/L6IT_allperiods_tradseq_fitgam_byperiod.rds')


# select significant genes
sce2 <- readRDS('data/genemodule/tradseq_modeling/L6IT_allperiods_tradseq_fitgam_byperiod.rds')
assoRes2 <- associationTest(sce2)
assoRes2$p.adjust <- p.adjust(assoRes2$pvalue, method = 'BH')
gene.sel2 <- rownames(assoRes2)[which(assoRes2$p.adjust < 0.05 & assoRes2$meanLogFC > log2(1.25))]

saveRDS(assoRes2, file = 'data/genemodule/tradseq_modeling/L6IT_allperiods_tradseq_fitgam_byperiod_associatedtest.rds')



