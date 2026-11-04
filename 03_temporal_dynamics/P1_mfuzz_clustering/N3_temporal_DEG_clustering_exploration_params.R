##################################################
## Project: BV
## Script purpose: clustering of temporal DEG
## Date: 2025-03-14
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")

library(Seurat)
library(ArchR)
library(SingleCellExperiment)
library(DESeq2)
library(edgeR)
library(clusterProfiler)
library(org.Hs.eg.db)
library(Mfuzz)

library(tidyverse)
library(paletteer)
library(pheatmap)
library(RColorBrewer)
library(ggrepel)



set.seed(1)



## Section: des
##################################################
# Aim: find pattern of temporal DEG in all lineages
# method: try to clustering based on temporal gene expression matrix, combine all lineage together
# mfuzz clustering



## Section: load data
##################################################
# gene expression matrix per lineage
celltype.sel <- c('L23IT', 'L4IT', 'L5IT', 'L6IT', 'L56NP', 'L6CT', 'L6b',
                  'Pvalb','Sst',  'Lamp5', 'Vip', 
                  'OPC', 'Astrocyte', 'Micro')
getPseudobulk <- function(celltype){
  combined <- readRDS(paste0('data/genemodule/lineage-seurat/', celltype, '_allperiods_pseudobulk_library_seurat_D250308.rds'))
  combined <- subset(combined, subset = library %ni% c('00374N', '00389N', 'H515DFCm1','H515DFCm2',
                                                         'H463DFCm', 'H511DFCm', 'H817DFCm1', 'H470DFCm', 'H619DFCm',
                                                       'H332DFCm', 'H594DFCm'))
  
  # get pseudobulk by library
  combined2 <- AggregateExpression(combined, group.by = 'period', return.seurat = T)
  combined2 <- NormalizeData(combined2)

  return(combined2)
  
  
}

obj.ls <- lapply(celltype.sel, getPseudobulk)
names(obj.ls) <- celltype.sel


# DEG per lineage
getDEG <- function(celltype){
  assores <- readRDS(paste0('data/genemodule/tradseq_modeling/', celltype, '_allperiods_tradseq_fitgam_byperiod_associatedtest.rds'))
  deg.tradseq <- rownames(assores)[which(assores$p.adjust < 0.05 & assores$meanLogFC > 0.25)]
  return(deg.tradseq)
}

deg.ls <- lapply(celltype.sel, getDEG)
names(deg.ls) <- celltype.sel


## Section: prepare mat for mfuzz clustering
##################################################
# get combined gex matrix
cts.ls <- 1:length(obj.ls) %>% map(~{
  cts <- obj.ls[[.x]]@assays$RNA@layers$data
  colnames(cts) <- colnames(obj.ls[[.x]])
  rownames(cts) <- rownames(obj.ls[[.x]])
  
  deg <- deg.ls[[.x]]
  
  cts <- cts[deg, ]
  
  rownames(cts) <- paste0(names(obj.ls)[.x], "_", rownames(cts))
  
  return(cts)
  
})

df.ls <- lapply(cts.ls[-13], as.data.frame) # remove astrocyte without p3 data
count_matrix <- as.matrix(bind_rows(df.ls))
count_matrix <- count_matrix[, paste0('g',3:15)]
count_matrix[1:3,]

# clustering
eset <- ExpressionSet(count_matrix)
eset <- filter.NA(eset)  # Remove NAs
eset <- standardise(eset)  # Standardize expression levels


## Section: # Determine optimal number of clusters
##################################################
# ---- Step 1: Estimate fuzzification parameter m ----
m_opt <- mestimate(eset)
message(sprintf("Estimated m (fuzzifier): %.3f", m_opt))

# ---- Step 2: Evaluate a range of cluster numbers c with cselection() ----
crange <- 2:20
dmin_vec <- numeric(length(crange))
names(dmin_vec) <- crange

for (i in seq_along(crange)) {
  tmp <- mfuzz(eset, c = crange[i], m = m_opt)
  cent <- tmp$centers
  d <- as.matrix(dist(cent))         # pairwise distances between cluster centers
  d[upper.tri(d, diag = TRUE)] <- NA
  dmin_vec[i] <- min(d, na.rm = TRUE)
}


pdf('result/genemodule/N3_temporal_DEG_clustering/C_selection_visu.pdf', width = 5, height = 5)
# Plot Dmin vs c
plot(crange, dmin_vec, type = "b", pch = 19,
     xlab = "Number of clusters (c)", ylab = "Dmin (min centroid distance)",
     main = "Mfuzz: Dmin vs number of clusters")

dev.off()





