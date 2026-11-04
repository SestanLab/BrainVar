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
# Aim: quick-check of the temporalDEG clustering for all lineages
# check the GEX dynamic plot and GO


## Section: load data
##################################################
# gene expression matrix per lineage
celltype.sel <- c('L23IT', 'L4IT', 'L5IT', 'L6IT', 'L56NP', 'L6CT', 'L6b',
                  'Pvalb','Sst',  'Lamp5', 'Vip', 
                  'OPC',  'Micro')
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


## Section: mfuzz clustering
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

df.ls <- lapply(cts.ls, as.data.frame) # remove astrocyte without p3 data
count_matrix <- as.matrix(bind_rows(df.ls))
count_matrix <- count_matrix[, paste0('g',3:15)]
count_matrix[1:3,]

# clustering
eset <- ExpressionSet(count_matrix)
eset <- filter.NA(eset)  # Remove NAs
eset <- standardise(eset)  # Standardize expression levels

# Determine optimal number of clusters
m_opt <- mestimate(eset)
message(sprintf("m = %.3f", m_opt))



## Section: evaluate by random seed
##################################################
get_cl <- function(sed){
  set.seed(sed)
  cl <- mfuzz(eset, c = 10, m = m_opt)  # c is the number of clusters, m is fuzziness
  
  
  # Get the cluster assignments for each gene
  membership <- cl$membership
  clusters <- apply(membership, 1, which.max)  # Assign each gene to the cluster with highest membership
  return(clusters)
}

clusters.v1 <- get_cl(1)
clusters.v2 <- get_cl(2)
table(clusters.v1, clusters.v2)



## Section: evaluate by gene memebership score
##################################################
set.seed(1)
cl <- mfuzz(eset, c = 10, m = m_opt)  # c is the number of clusters, m is fuzziness


avg_membership <- tapply(apply(cl$membership,1,max), cl$cluster, mean)
pdf('result/genemodule/N6_clustering_robust_evaluate/Avg_memebership_percluster_m10_barplot.pdf', width = 5, height = 3)
barplot(avg_membership, main="Average membership per cluster", xlab = 'cluster', ylab = 'Avg memebership')
dev.off()



## Section: evaluate by bootstrap
##################################################
library(Mfuzz)
library(flexclust)   # for Rand index

# Assume eset is your ExpressionSet
set.seed(1)
nboot <- 20
ari_vals <- numeric(nboot)

for (i in 1:nboot) {
  genes <- sample(1:nrow(exprs(eset)), replace=TRUE)
  eset_sub <- eset[genes,]
  cl_sub <- mfuzz(eset_sub, c=10, m = m_opt)
  ari_vals[i] <- randIndex(cl$cluster[genes], cl_sub$cluster)
}


mean(ari_vals)
sd(ari_vals)
hist(ari_vals, main="Bootstrap cluster stability", xlab="Adjusted Rand Index")



## Section: evaulate by public datasets
##################################################
source('../BrainVar2-RNA/script/genemodule/Function_visu_temporalGEX.R')
source('../BrainVar2-RNA/script/genemodule/Function_visu_temporalGEX_threedatasets.R')
combined.sc <- readRDS('../BrainVar2-RNA/data/gex-matrix/WangHerringMa_combined_humanPFC_celltypev2_lineagepseudobulk_seurat_D250325.rds')



# DEG module assignment
deg.ls <- readRDS('data/genemodule/mfuzz_clustering/TemporalDEG_mfuzzclustering_geneassignment_woAstrocyte_cluster10.rds')
deg.ls <- deg.ls$L23IT


pdf('result/genemodule/N6_clustering_robust_evaluate/TemporalGEX_BV_and_public_L23IT_m10.pdf', width = 7, height = 7)
deg.ls %>% imap(~{
  gn.ofi <- .x
  module <- .y
  g1 <- temporalGEX_donorcelltype(gn.ofi, gn.name = paste0('BV ', module), sel.lineage = 'L2/3 IT')
  g2 <- temporalGEX_donorcelltype(gn.ofi, gn.name = paste0('public ', module), sel.lineage = 'L2/3 IT', combined = combined.sc)
  g3 <- temporalGEX_brainspan(gn.ofi, gn.name = paste0('Kang ', module), plot.type = 'area', sel.region = 'DFC')
  g4 <- temporalGEX_brainspan(gn.ofi, gn.name = paste0('Li ', module), plot.type = 'area', sel.region = 'DFC', combined = combined.li)
  print(g1+g2+g3+g4)
})
dev.off()




## Section: evaluate by memeber gene overlapping
##################################################
celltype.sel <- c('L23IT', 'L4IT', 'L5IT', 'L6IT', 'L56NP', 'L6CT', 'L6b',
                  'Pvalb','Sst',  'Lamp5', 'Vip', 
                  'OPC',  'Micro')


deg.ls <- readRDS('../BrainVar2-RNA/data/genemodule/tradseq_modeling/TemporalDEG_mfuzzclustering_geneassignment_withastrocyte_m10.rds')
deg.ls %<>% map(~{
  
  names(.x) <-  mgsub::mgsub(names(.x), 
                             pattern = paste0('M',1:10), 
                             replacement = paste0('T', c(8,2,4,1,7,5,6,3,9,10)))
  .x <- .x[paste0('T',1:10)]
  return(.x)
})


deg.ls2 <- readRDS('data/genemodule/mfuzz_clustering/TemporalDEG_mfuzzclustering_geneassignment_combined_cluster10.rds')
deg.ls2 %<>% map(~{
  
  names(.x) <-  mgsub::mgsub(names(.x), 
                             pattern = paste0('M',1:10), 
                             replacement = paste0('T', c(8,2,4,1,7,5,6,3,9,10)))
  .x <- .x[paste0('T',1:10)]
  return(.x)
})


# overlapping
get_overlapmat <- function(celltype){
  deg1 <- deg.ls[[celltype]]
  deg2 <- deg.ls2[[celltype]]
  
  
  
  # Function to compute Jaccard similarity
  jaccard_index <- function(set1, set2) {
    #length(intersect(set1, set2)) / length(union(set1, set2))
    length(intersect(set1, set2)) / length(set2)
  }
  
  # Compute confusion matrix of overlap
  overlap_matrix <- matrix(0, nrow = length(deg1), ncol = length(deg2),
                           dimnames = list(names(deg1), names(deg2)))
  
  for (i in names(deg1)) {
    for (j in names(deg2)) {
      overlap_matrix[i, j] <- jaccard_index(deg1[[i]], deg2[[j]])
    }
  }
  
  # Convert matrix to long format for ggplot
  overlap_df <- melt(overlap_matrix)
  
  # Plot heatmap using ggplot2
  g <- ggplot(overlap_df, aes(Var1, Var2, fill = value)) +
    geom_tile(color = "white") +
    scale_fill_gradient(low = "white", high = "red") +
    geom_text(aes(label = round(value, 2)), color = "black", size = 3) +  # <-- add value text
    labs(title = paste0('Member gene overlapping ', celltype),
         y = "new cluster", x = "old cluster", fill = "Jaccard Index") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  return(g)
}

print(get_overlapmat('Astrocyte'))
