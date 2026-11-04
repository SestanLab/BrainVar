##################################################
## Project: BrainVar2 prenatal explore
## Script purpose: integrate per period
## Date: 2024-Jan-18 
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
.libPaths(c("/gpfs/gibbs/project/sestan/yl2699/R/4.3", .libPaths()))
setwd( "/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA")



library(Seurat)
library(tidyverse)
library(magrittr)
library(purrr)
library(SingleCellExperiment)
library(SeuratWrappers)
library(batchelor)



## Section: load data
##################################################

getInt <- function(period){

  
  # convert ann to seurat
  ann_f = paste0("/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/pre_and_post_preprocessing/sample_data/by_period/BrainVar_level_2_period_",period,".h5ad")
  sce <- zellkonverter::readH5AD(ann_f)
  

  # filter lowquality cells
  print(paste0('before subseting: ', ncol(sce)))
  test = read.csv('/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/pre_and_post_preprocessing/data/wholedata_ii_with_wang_labels_05_06_2024.csv')
  sce <- sce[, intersect(test$cell_id, colnames(sce))]
  print(paste0('after subsetting: ',ncol(sce)))
  
  # change rownames to gene symbol
  rownames(sce) <- make.unique(as.character(rowData(sce)$Symbol))
  combined <- as.Seurat(sce, counts = 'X', data = NULL)
  combined = RenameAssays(combined, 'originalexp', new.assay.name = 'RNA')
  
  
  # preprocessing
  obj.ls <- SplitObject(combined, split.by = 'orig.ident')
  for(i in 1:length(obj.ls)){
    obj.ls[[i]] <- NormalizeData(obj.ls[[i]])
    obj.ls[[i]] <- FindVariableFeatures(obj.ls[[i]])
  }
  
  features <- SelectIntegrationFeatures(obj.ls)
 
  
  obj.ls %<>% map(~{
    tmp <- ScaleData(.x, features = features)
    tmp <- RunPCA(tmp)
    return(tmp)
  })
  
  
  # find int anchors
  anchors <- FindIntegrationAnchors(object.list = obj.ls, reduction = 'cca')
 # saveRDS(anchors, file = paste0('data/integrate-by-period-D240507/Int_period', period, '_Anchor_D240409.rds'))
  
  
  # integrate
  integrated <- IntegrateData(anchorset = anchors)
  
  # clustering based on integration
  integrated %<>% ScaleData() %>%
    RunPCA( npcs = 30) %>%
    FindNeighbors(dims = 1:30) %>%
    FindClusters(resolution = c(0.2, 0.4, 0.6, 0.8, 1, 2),
                 cluster.name = paste0('cca_clusters.res.', c(0.2, 0.4, 0.6, 0.8, 1, 2))) %>%
    RunUMAP( dims = 1:30)
  
  
  saveRDS(integrated, file = paste0('data/integrate-by-period-D240507/Int_level2_filtering_period', period, '_Seurat_D240507.rds'))
}


args <- commandArgs(trailingOnly = TRUE)
print(paste0('CCA integration for period ', args[1]))

getInt(period = args[1])
