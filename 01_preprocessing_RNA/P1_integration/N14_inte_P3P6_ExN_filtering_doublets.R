##################################################
## Project: BrainVar2 prenatal explore
## Script purpose: integrate p3-p6, after filtering the potential doublest from p4 and p5
## Date: 2024-Jan-18 
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
#.libPaths(c("/gpfs/gibbs/project/sestan/yl2699/R/4.3", .libPaths()))
setwd( "/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA")



library(Seurat)


library(tidyverse)
library(magrittr)
library(purrr)
library(data.table)


library(SingleCellExperiment)
library(SeuratWrappers)
library(batchelor)



## Section: load data
##################################################

getobj <- function(period){
  # convert ann to seurat
  ann_f = paste0("/gpfs/gibbs/pi/sestan/SestanCommonData/BrainVar2/preprocessed_data/ASBG_by_period/BrainVar_v1_anno_period_",period,".h5ad")
  sce <- zellkonverter::readH5AD(ann_f)
  
  # change rownames to gene symbol
  combined <- as.Seurat(sce, counts = 'X', data = NULL)
  combined = RenameAssays(combined, 'originalexp', new.assay.name = 'RNA')
  
  return(combined)
}

obj.ls <- lapply(3:6, getobj)



## Section: filter dl from p4 and p5
##################################################
dl.vec1 <- readRDS('data/integrate-by-period-D240507/Int_level2_filtering_period4_doubletcellid_D240507.rds')
dl.vec2 <- readRDS('data/integrate-by-period-D240507/Int_period5_doubletcellid_D240507.rds')

obj.ls[[2]] <- subset(obj.ls[[2]], cells = setdiff(rownames(obj.ls[[2]]@meta.data), dl.vec1))
obj.ls[[3]] <- subset(obj.ls[[3]], cells = setdiff(rownames(obj.ls[[3]]@meta.data), dl.vec2))




## Section: merge data
##################################################
combined <- merge(obj.ls[[1]], obj.ls[2:length(obj.ls)])


# preprocessing
combined[['RNA']] <- split(combined[['RNA']], f = combined$period)
combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined, nfeatures = 2100)

hvg <- VariableFeatures(combined)
var_regex = '^HLA-|^IG[HJKL]|^RNA|^MT|^RP' # remove HLA, immunoglobulin, RNA, MT, and RP genes based on HUGO gene names
hvg = grep(var_regex, hvg, invert=T, value=T)


ndims <- 20
res <- seq(0.2, 0.6, 0.2)

combined %<>%
  ScaleData(features = hvg) %>%
  RunPCA(features = hvg) %>%
  FindNeighbors(dims = 1:ndims) %>%
  FindClusters(resolution = res) %>%
  RunUMAP(dims = 1:ndims) 

# meta
meta <- fread('/gpfs/gibbs/pi/sestan/SestanCommonData/BrainVar2/preprocessed_data/BrainVar2_complete_meta.csv')
meta <- meta[match(rownames(combined@meta.data), meta$cell_id),]
combined$revised_wang_label <- meta$revised_wang_label

## Section: integrate
##################################################

  
# integrate
combined <- IntegrateLayers(
  object = combined,
  method = FastMNNIntegration,
  new.reduction = "integrated.mnn",
  verbose = TRUE
)

# clustering based on integration
combined <-
  FindNeighbors(combined, reduction = "integrated.mnn", dims = 1:30)
combined <-
  FindClusters(
    combined,
    resolution = c(0.2, 0.4, 0.6),
    cluster.name = paste0('mnn_clusters.res.', c(0.2, 0.4, 0.6))
  )
combined <-
  RunUMAP(
    combined,
    dims = 1:30,
    reduction = "integrated.mnn",
    reduction.name = "umap.mnn"
  )



saveRDS(combined, file = 'data/integrate-by-period-D240507/explore-doublet-D241009/Int_P3-P6_mnn_Seurat_D241009.rds')
