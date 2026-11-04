##################################################
## Project: BrainVar2 prenatal explore
## Script purpose: integrate per period
## Date: 2024-Jan-18 
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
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
# get ExN cell ids
# P3-P6
meta1 <- readRDS('data/integrate-by-period-D240507/Int_P3-P6_mnn_Meta_D240507.rds')
sel.cell1 <- meta1$cell_id[which(meta1$celltype_prenatal %in% c(paste0('Ex_', 0:3), 'nIPC', 'RG', 'CajRetz'))]

# P7
meta2 <- readRDS('data/integrate-by-period-D240507/Int_level2_filtering_period7_Meta_D240507.rds')
sel.cell2 <- meta2$cell_id[which(meta2$celltype_period %in% c(paste0('Ex_', 0:3)))]

# P8-P15
test = read.csv('/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/pre_and_post_preprocessing/data/wholedata_ii_with_wang_labels_05_06_2024.csv')
test = test[which(test$period >7),]
sel.cell3 <- test$cell_id[which(test$revised_allen_label %in% c('L2/3 IT','L4 IT', 'L5 ET',  'L5 IT',  'L5/6 NP',  'L6 CT', 'L6 IT', 'L6 IT Car3', 'L6b'))]

sel.cell = c(sel.cell1, sel.cell2, sel.cell3)


# filter dl
dl.vec1 <- readRDS('data/integrate-by-period-D240507/Int_level2_filtering_period4_doubletcellid_D240507.rds')
dl.vec2 <- readRDS('data/integrate-by-period-D240507/Int_period5_doubletcellid_D240507.rds')
dl.vec <- c(dl.vec1, dl.vec2)
sel.cell <- setdiff(sel.cell, dl.vec)


getobj <- function(period){
  # convert ann to seurat
  ann_f = paste0("/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/pre_and_post_preprocessing/sample_data/by_period/BrainVar_level_2_period_",period,".h5ad")
  sce <- zellkonverter::readH5AD(ann_f)
  
  
  # only keep hvg
  hvg <- read.csv('~/wkproject/tmp/test-scanpy/P3_P15_ExN_hvg2k.csv')
  hvg <- hvg$X[which(hvg$highly_variable == "True")]
  sce <- sce[hvg,]
  
  
  # filter lowquality cells
  print(paste0('before subseting: ', ncol(sce)))
  sce <- sce[, intersect(sel.cell, colnames(sce))]
  print(paste0('after subsetting: ',ncol(sce)))
  
  
  

  # change rownames to gene symbol
  rownames(sce) <- make.unique(as.character(rowData(sce)$Symbol))
  combined <- as.Seurat(sce, counts = 'X', data = NULL)
  combined = RenameAssays(combined, 'originalexp', new.assay.name = 'RNA')
  
  return(combined)
}

obj.ls <- lapply(3:15, getobj)

combined <- merge(obj.ls[[1]], obj.ls[2:length(obj.ls)])
  
# preprocessing
# preprocessing
combined[['RNA']] <- split(combined[['RNA']], f = combined$period)
combined <- NormalizeData(combined)
#combined <- FindVariableFeatures(combined, nfeatures = 3000)
VariableFeatures(combined) <- rownames(combined[['RNA']])
combined <- ScaleData(combined)
combined <- RunPCA(combined)
combined <- RunUMAP(combined, dims = 1:30, reduction = "pca", reduction.name = "umap.unintegrated")


# integrate
combined <- IntegrateLayers(
  object = combined,
  method = FastMNNIntegration,
  new.reduction = "integrated.mnn",
  merge.order = list(list(1:4), list(5,6,7), list(8:13)),
  features = rownames(combined[['RNA']]),
  verbose = TRUE
)

# clustering based on integration
combined <- FindNeighbors(combined, reduction = "integrated.mnn", dims = 1:30)
combined <-
  FindClusters(
    combined,
    resolution = c(0.2, 0.4, 0.6),
    cluster.name = paste0('mnn_clusters.res.', c(0.2, 0.4, 0.6))
  )
combined <- RunUMAP(combined, dims = 1:30, reduction = "integrated.mnn", reduction.name = "umap.mnn")



saveRDS(combined, file = paste0('data/integrate-by-period-D240507/explore-doublet-D241009/Int_P3-P15_ExN_mnn_filterdl_Seurat_D241009.rds'))


