##################################################
## Project: BrainVar2 prenatal explore
## Script purpose: integrate p3-p6 ExN lineage, try downsample p5 
## Date: 2024-Jan-18 
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
.libPaths(c("/gpfs/gibbs/project/sestan/yl2699/R/4.3", .libPaths()))
setwd( "/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA")



library(Seurat)
library(SingleCellExperiment)
library(SeuratWrappers)
library(batchelor)

library(tidyverse)

## Section: load data
##################################################

getobj <- function(period){
  # convert ann to seurat
  ann_f = paste0("/gpfs/gibbs/pi/sestan/SestanCommonData/BrainVar2/preprocessed_data/ASBG_by_period/BrainVar_v1_anno_period_",period,".h5ad")
  sce <- zellkonverter::readH5AD(ann_f)
  
  

  # change rownames to gene symbol
  #rownames(sce) <- make.unique(as.character(rowData(sce)$Symbol))
  combined <- as.Seurat(sce, counts = 'X', data = NULL)
  combined = RenameAssays(combined, 'originalexp', new.assay.name = 'RNA')
  
  return(combined)
}

obj.ls <- lapply(3:6, getobj)


# for period 5, randomly select libraries
sample.vec <- unique(meta$library[which(meta$period == 5)])
sample.vec <- sample.vec[sample.int(length(sample.vec), 8, replace = F)]
obj.ls[[3]] <- subset(obj.ls[[3]], subset = library %in% sample.vec)


combined <- merge(obj.ls[[1]], obj.ls[2:length(obj.ls)])

# preprocessing
combined[['RNA']] <- split(combined[['RNA']], f = combined$period)
combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined, nfeatures = 2100)

hvg <- VariableFeatures(combined)
var_regex = '^HLA-|^IG[HJKL]|^RNA|^MT|^RP' # remove HLA, immunoglobulin, RNA, MT, and RP genes based on HUGO gene names
hvg = grep(var_regex, hvg, invert=T, value=T)

combined <- ScaleData(combined, features = hvg)
combined <- RunPCA(combined)
combined <- RunUMAP(combined, dims = 1:20, reduction = "pca", reduction.name = "umap.unintegrated")
combined <- FindNeighbors(combined, reduction = 'pca', dims = 1:20)
combined <- FindClusters(combined, resolution = seq(0.2, 0.6, 0.2))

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
      resolution = c(0.2, 0.4, 0.6),
      cluster.name = paste0('mnn_clusters.res.', c(0.2, 0.4, 0.6))
    )
  combined <- RunUMAP(combined, dims = 1:30, reduction = "integrated.mnn", reduction.name = "umap.mnn")
  
}

cca <- function(){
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
  
}

saveRDS(combined, file = paste0('data/integrate-by-period-D240507/Int_P3-P6_cca_Seurat_D240507.rds'))


