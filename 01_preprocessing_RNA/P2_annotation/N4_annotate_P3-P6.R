##################################################
## Project: bv2
## Script purpose: annotate P3-P7 
## Date: 2024-05-08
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
combined <- readRDS('data/integrate-by-period-D240507/Int_P3-P6_mnn_Seurat_D240507.rds')


combined <- FindNeighbors(combined, reduction = "pca", dims = 1:30)
combined <-
  FindClusters(
    combined,
    resolution = c(0.6, 0.8, 1, 2),
    cluster.name = paste0('unintegrated_clusters.res.', c( 0.6, 0.8, 1, 2))
  )

saveRDS(combined@meta.data, file = 'Int_P3-P6_mnn_Meta_D240507.rds')
rm(list = ls())


meta <- readRDS('data/integrate-by-period-D240507/Int_P3-P6_mnn_Meta_D240507.rds')
combined <- AddMetaData(combined, meta)

# cell type annotation based on period-wise integration
meta.ls <- list.files('data/integrate-by-period-D240507/', pattern = "Meta", full.names = T)
#meta.ls <- meta.ls[grep('period', meta.ls)]
meta.ls <- meta.ls[c(1:3,13)]
meta.ls

meta.ls %<>% map(~{
  tmp <- readRDS(.x)
  vec <- tmp$celltype_period
  names(vec) <- rownames(tmp)
  return(vec)
})
celltype.vec <- unlist(meta.ls)
celltype.vec <- celltype.vec[match(rownames(combined@meta.data), names(celltype.vec))]

# curated
celltype.vec[which(celltype.vec == 'IPC')] <- 'nIPC'
celltype.vec[which(celltype.vec == 'InGEM')] <- 'InMGE'
celltype.vec[which(celltype.vec == 'ExN_0')] <- 'Ex_0'
celltype.vec[which(celltype.vec == 'ExN_1')] <- 'Ex_1'
celltype.vec[which(celltype.vec == 'Micro/Vas')] <- 'Micro'

combined$celltype_period <- celltype.vec



DimPlot(combined, group.by = c('period', 'lg_subclass', 'wang_subclass',  'celltype_period'), reduction = 'umap.unintegrated', label = T)



## Section: meta check
##################################################
period = '3-6'

meta.sel <- c('period', 'lg_subclass', 'revised_wang_label', 'celltype_period',
              paste0('unintegrated_clusters.res.', seq(0.2, 1, 0.2)))
mk.sel <- c('nCount_RNA', 'nFeature_RNA', 'percent_ribo', 'percent_mt',
            'PAX6','SOX2','VIM','EOMES','MKI67','TOP2A','EGFR','OLIG2','AQP4',
            'SATB2', 'NEUROD2','NEUROD6','NRP1', 'CUX2', 'FOXP2', 'BCL11B',
            'CRYM', 'CDH18', 'GAD2', 'ADARB2', 'LHX6', 'PTPRC', 'FN1')

# marker gene
gp.ls2 <- mk.sel %>% map( ~ {
  tmp <-
    FeaturePlot(combined, .x, order = T, raster = F, reduction = 'umap.unintegrated') + theme(aspect.ratio = 1, plot.margin = margin(0,0,0,0, "cm")) + NoLegend()
  return(tmp)
})

# meta visu
gp.ls1 <- meta.sel %>% map(~{
  if(.x %in% c('lg_subclass', 'wang_subclass')){
    tmp <- DimPlot(combined, group.by = .x, label = T, label.size = 2, reduction = 'umap.unintegrated') + theme(aspect.ratio = 1)
  }else{
    tmp <- DimPlot(combined, group.by = .x, label = T, reduction = 'umap.unintegrated') + theme(aspect.ratio = 1) + NoLegend()
  }
  return(tmp)
})


gp.ls <- append(gp.ls1, gp.ls2)

gp.ls3 <- meta.sel[1:4] %>% map(~{
  tmp <- DimPlot(combined, group.by = .x, label = T, label.size = 2, reduction = 'umap.unintegrated') 
  
  return(tmp)
})


# meta and marker gene visu
png(paste0('result/integrate-by-period-D240507/N4_annotate_P3-P6/Int_period', period, '_meta_MKG_v2.png'), width = 3.5*6, height = 3.5*6, unit = 'in', res = 300 )
gridExtra::grid.arrange(grobs = gp.ls, ncol = 6)
dev.off()

png(paste0('result/integrate-by-period-D240507/N4_annotate_P3-P6/Int_period', period, '_meta_v2.png'), width = 6*2, height = 5*2, unit = 'in', res = 300 )
gridExtra::grid.arrange(grobs = gp.ls3, ncol = 2)
dev.off()

gp.ls1[[2]] + gp.ls1[[8]]

DimPlot(combined, group.by = c('revised_wang_label'))


## Section: annotate
##################################################

# unintegrated umap
vec <- as.character(combined$celltype_period)
vec[which(combined$unintegrated_clusters.res.0.6 == 29)] <- 'Micro'
vec[which(combined$unintegrated_clusters.res.0.6 %in% c(28,30))] <- 'Vas'
vec[which(combined$unintegrated_clusters.res.0.6 %in% c(23))] <- 'gIP'
vec[which(combined$unintegrated_clusters.res.0.6 %in% c(24))] <- 'OPC'
vec[which(vec == 'RG/nIPC/gIPC')] <- 'RG'
vec[which(vec == 'gIPC')] <- 'gIP'
vec[which(vec == 'CajRetz ')] <- 'Vas'
combined$celltype_prenatal <- vec

DimPlot(combined, group.by = c('period', 'celltype_period', 
                               'celltype_prenatal', 'revised_wang_label'), label = T)

test = data.table::fread('/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/pre_and_post_preprocessing/data/wholedata_ii_with_wang_labels_05_06_2024.csv')
test.sub = test[match(rownames(combined@meta.data), test$cell_id),]
combined$revised_wang_label = test.sub$revised_wang_label

saveRDS(combined@meta.data, file = 'data/integrate-by-period-D240507/Int_P3-P6_mnn_Meta_D240507.rds')
