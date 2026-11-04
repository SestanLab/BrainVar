## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")

library(Seurat)
library(SingleCellExperiment)
library(ArchR)
library(WGCNA)
library(hdWGCNA)
library(NetRep)


library(ggplot2)
library(dplyr)
library(paletteer)
library(gridExtra)
library(tidyverse)
library(patchwork)



## Section: des
##################################################
# Aim: check the module preservation in public datasets


## Section: load data
##################################################
celltype.sel <- c( 'L4IT', 'L5IT', 'L6IT', 'L56NP', 'L6CT', 'L6b',
                  'Pvalb','Sst',  'Lamp5', 'Vip', 
                  'OPC', 'Astrocyte',  'Micro')

celltype.sel %>% map(~{
  celltype <- .x
  seurat_ref <- readRDS(paste0('data/genemodule/WGCNA_modules/L23IT_mfuzzm10_seurat_wgcna_D250910.rds'))
  seurat_query <- readRDS(paste0('data/genemodule/WGCNA_modules/', celltype, '_mfuzzm10_seurat_wgcna_D250910.rds'))
  
  
  
  ## Section: project modules
  ##################################################
  # Project modules from query to reference dataset
  seurat_query <- ProjectModules(
    seurat_obj = seurat_query,
    seurat_ref = seurat_ref,
    wgcna_name_proj="projected", 
    overlap_proportion = 0.3
  )
  
  
  
  
  ## Section: preservation calculation
  ##################################################
  # set expression matrix for ref and query
  # set expression matrix for ref and query
  
  setExp <- function(seurat_obj){
    wgcna_name <- seurat_obj@misc$active_wgcna
    genes_use <- GetWGCNAGenes(seurat_obj, wgcna_name)
    
    combined2 <- AggregateExpression(seurat_obj, group.by = 'library', return.seurat = T, features = genes_use)
    combined2 <- NormalizeData(combined2)
    combined2 <- subset(combined2, subset = library %ni% c('00374N', '00389N', 'H515DFCm1','H515DFCm2',
                                                           'H463DFCm', 'H511DFCm', 'H817DFCm1', 'H470DFCm', 'H619DFCm',
                                                           'H332DFCm', 'H594DFCm'))
    
    
    cpm <- t(as.matrix(combined2@assays$RNA@layers$data))
    rownames(cpm) <- combined2$library
    colnames(cpm) <- rownames(combined2[['RNA']])
    
    
    
    seurat_obj <- SetDatExpr(
      seurat_obj,
      mat = cpm
    )
    
    return(seurat_obj)
  }
  
  #seurat_ref <- setExp(seurat_ref)
  seurat_query <- setExp(seurat_query)
  
  
  
  # run module preservation function
  seurat_query <- ModulePreservation(
    seurat_query,
    seurat_ref = seurat_ref,
    name=celltype,
    verbose=3,
    n_permutations=250 # n_permutations=20 used for the tutorial
  )
  
  
  
  # visu
  
  plot_list1 <- PlotModulePreservation(
    seurat_query,
    name=celltype,
    statistics = "summary"
  )
  
  
  
  # plot ranking stats
  plot_list2 <- PlotModulePreservation(
    seurat_query,
    name=celltype,
    statistics = "rank"
  )
  
  
  pdf(paste0('result/genemodule/N14_wgcna_module_conversation_Zsummary/', celltype, '_moduleperservation_vsL23IT_wgcna.pdf'), width = 8, height = 4)
  print(wrap_plots(plot_list1, ncol=2))
  print(wrap_plots(plot_list2, ncol=2))
  dev.off()
  
  
  
  
  ## Section: try netrep
  ##################################################
  # run NetRep module preservation
  seurat_query <- ModulePreservationNetRep(
    seurat_query,
    seurat_ref,
    name = 'testing_NetRep',
    n_permutations = 5000,
    n_threads=15, # number of threads to run in Parallel
    TOM_use=paste0(celltype, "_mfuzzm10") # specify the name of the hdWGCNA experiment that contains the TOM for the query dataset

  )
  
  
  

  
  # get the module preservation results
  mod_pres <- GetModulePreservation(seurat_query, 'testing_NetRep', 'projected')
  
  # get the names of the statistics to plot
  plot_features <- c('average', colnames(mod_pres$p.value))
  
  # loop through each statistic 
  plot_list <- list()
  for(cur_feature in plot_features){
    plot_list[[cur_feature]] <- PlotModulePreservationLollipop(
      seurat_query, 
      name='testing_NetRep',
      features=cur_feature,
      fdr=FALSE,
      wgcna_name='projected'
    ) + RotatedAxis() + NoLegend()
  }
  
  
  pdf(paste0('result/genemodule/N14_wgcna_module_conversation_Zsummary/', celltype, '_moduleperservation_vsL23IT_netrep.pdf'), width = 12, height = 8)
  # assemble the final plot
  print(wrap_plots(plot_list, ncol=4))
  dev.off()
  
  
  saveRDS(seurat_query@misc$projected$module_preservation, file = paste0('data/genemodule/module_perservation/', celltype, '_moduleperservation_vsL23IT.rds'))
  
})