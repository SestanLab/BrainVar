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

getobj <- function(period){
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
  
  return(combined)
}

obj.ls <- lapply(3:7, getobj)

combined <- merge(obj.ls[[1]], obj.ls[2:length(obj.ls)])
  
# preprocessing
combined[['RNA']] <- split(combined[['RNA']], f = combined$period)
combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined, nfeatures = 2000)
combined <- ScaleData(combined)
combined <- RunPCA(combined)
combined <- RunUMAP(combined, dims = 1:30, reduction = "pca", reduction.name = "umap.unintegrated")

mnn <- function(){
  
  # integrate
  combined <- IntegrateLayers(
    object = combined,
    method = FastMNNIntegration,
    new.reduction = "integrated.mnn",
    verbose = TRUE
  )
  
  # clustering based on integration
  combined <- FindNeighbors(combined, reduction = "integrated.mnn", dims = 1:30)
  combined <-
    FindClusters(
      combined,
      resolution = c(0.2, 0.4, 0.6, 0.8, 1, 2),
      cluster.name = paste0('mnn_clusters.res.', c(0.2, 0.4, 0.6, 0.8, 1, 2))
    )
  combined <- RunUMAP(combined, dims = 1:30, reduction = "integrated.mnn", reduction.name = "umap.mnn")
  
}

# integrate
combined <- IntegrateLayers(
  object = combined,
  method = CCAIntegration,
  orig.reduction = "pca", 
  new.reduction = "integrated.cca",
  verbose = TRUE
)

# clustering based on integration
combined <- FindNeighbors(combined, reduction = "integrated.cca", dims = 1:30)
combined <-
  FindClusters(
    combined,
    resolution = c(0.2, 0.4, 0.6, 0.8, 1, 2),
    cluster.name = paste0('cca_clusters.res.', c(0.2, 0.4, 0.6, 0.8, 1, 2))
  )
combined <- RunUMAP(combined, dims = 1:30, reduction = "integrated.cca", reduction.name = "umap.cca")


saveRDS(combined, file = paste0('data/integrate-by-period-D240507/Int_P3-P7_cca_Seurat_D240507.rds'))


