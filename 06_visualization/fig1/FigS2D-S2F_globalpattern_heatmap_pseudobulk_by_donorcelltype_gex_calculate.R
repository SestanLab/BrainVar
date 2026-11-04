##################################################
## Project: bv
## Script purpose: check global pattern of T/S changes during one cell type development
## Date: 2025-03-11
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")


library(Seurat)
library(destiny)
library(phateR)
library(SingleCellExperiment)
library(WGCNA)
library(hdWGCNA)

library(paletteer)
library(reticulate)
library(pheatmap)
library(RColorBrewer)
library(ComplexHeatmap)
library(circlize)
library(reshape2)
library(dplyr)
library(ggdendro)
library(ggplot2)





## Section: description
##################################################
# aim: check the global T/S dynamics during lineage development
# I. umap of one cell type across periods [diffusion map]
# II. clustering measuring the similarity per donor/lib
# III. correlation btw other periods and period 13 (take as mature state), trace the maturing pace
# IV. may need to remove same simple outlier

# for this code, calculate the correlation matrix for visu

## Section: prepare data
##################################################


c( 'L23IT', 'L4IT', 'L5IT', 'L6IT', 'L56NP', 'L6CT', 'L6b', 'Lamp5', 'Micro', 'OPC',
   'Astrocyte', 'Pvalb', 'Sst', 'Vip') %>% map(~{
  celltype <- .x
  combined.library = readRDS(paste0('data/genemodule/lineage-seurat/', celltype, '_allperiods_pseudobulk_library_seurat_D250308.rds'))
  


  # normalzied expression matrix per library
  cts.nom <- as.matrix(combined.library@assays$RNA@layers$data)
  colnames(cts.nom) <- colnames(combined.library)
  rownames(cts.nom) <- rownames(combined.library)
  
  
  ## step1 calculate period pairwise correlation
  # subset p5 and p12
  set.seed(1)
  lib.sel1 <- sample(combined.library$library[which(combined.library$period == 5)], length(which(combined.library$period == 5))-10)
  lib.sel2 <- sample(combined.library$library[which(combined.library$period == 12)], length(which(combined.library$period == 12))-10)
  lib.sel <- c(lib.sel1, lib.sel2)
  
  combined.tmp <- subset(combined.library, subset = library %in% lib.sel, invert = T)
  combined.tmp <- FindVariableFeatures(combined.tmp, nfeatures = 10000)
  hvg <- VariableFeatures(combined.tmp)
  
  cor.mat <- cor(cts.nom[hvg, ], method = 'pearson')
  
  
  
  ## Section II: period-level cor
  ##################################################
  samples <- rownames(cor.mat)  # Get sample names
  periods <- combined.library@meta.data$period # Extract period info for each sample
  
  # Create an empty data frame to store aggregated period correlations
  unique_periods <- sort(unique(periods))
  period_cor.mat <- matrix(NA, nrow = length(unique_periods), ncol = length(unique_periods),
                           dimnames = list(unique_periods, unique_periods))
  
  # Compute mean correlation between periods
  for (p1 in unique_periods) {
    for (p2 in unique_periods) {
      sample_p1 <- samples[periods == p1]
      sample_p2 <- samples[periods == p2]
      
      if (length(sample_p1) > 0 & length(sample_p2) > 0) {
        cor_values <- cor.mat[sample_p1, sample_p2, drop = FALSE]  # Extract relevant correlations
        period_cor.mat[as.character(p1), as.character(p2)] <- mean(cor_values, na.rm = TRUE)
      }
    }
  }
  
  ## step2. heatmap visu
  # Convert to data frame for visualization or export
  period_cor.df <- as.data.frame(period_cor.mat)
  colnames(period_cor.df) <- rownames(period_cor.df) <- paste0('P', colnames(period_cor.df))
  per.sel <- intersect(paste0('P',3:15), colnames(period_cor.df))
  period_cor.df <- period_cor.df[per.sel, per.sel]
  period_cor.df.complete <- period_cor.df
  
  
  
  
  
  
  
  ## Section: III. calculate the relative similarity btw periods and period 13
  ##################################################
  # Extract period information
  sample_periods <- combined.library@meta.data$period
  names(sample_periods) <- rownames(combined.library@meta.data)
  
  # Extract sample names belonging to period 13
  period_13_samples <- names(sample_periods[sample_periods == 13])
  
  # Initialize dataframe to store period-pairwise correlations
  period_cor_df <- data.frame()
  
  # Loop through all periods (except 13) to compute average correlation per sample
  for (period in sort(unique(sample_periods))) {
    
    # Extract sample names belonging to the current period
    period_samples <- names(sample_periods[sample_periods == period])
    
    # Compute mean correlation for each sample in this period against all period 13 samples
    avg_correlation <- rowMeans(cor.mat[period_samples, period_13_samples, drop = FALSE], na.rm = TRUE)
    
    # Store results in dataframe
    period_cor_df <- rbind(period_cor_df, data.frame(
      library = period_samples,
      Period = period,  # Ensure correct period order
      Correlation = avg_correlation
    ))
    
  }
  
  period_cor_df$Period <- as.numeric(as.character(period_cor_df$Period))
  period_cor_df$log2pcd <- as.numeric(as.character(combined.library$log2pcd[match(period_cor_df$library, combined.library$orig.ident)]))
  
  
  
  # save cor mat
  saveRDS(list('cor.lib' = cor.mat, 'cor.period' = period_cor.df.complete, 'cor.p13' = period_cor_df), 
          file = paste0('data/genemodule/lib_correation/', celltype, '_allperiods_seurat_libcorrelation_D250308.rds'))
  
})
