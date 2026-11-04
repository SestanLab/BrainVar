##################################################
## Project: bv2 
## Script purpose: annotation v1 per period
## Date: 2024-05-07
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
period = 4

combined <- readRDS(paste0('data/integrate-by-period-D240507/Int_level2_filtering_period', period, '_Seurat_D240507.rds'))
DefaultAssay(combined) <- 'RNA'

## Section: meta check
##################################################
meta.sel <- c('library', 'lg_subclass', 'wang_subclass', paste0('cca_clusters.res.', seq(0.2, 1, 0.2)))
mk.sel <- c('nCount_RNA', 'nFeature_RNA', 'percent_ribo', 'percent_mt',
              'PAX6','SOX2','VIM','EOMES','MKI67','TOP2A','EGFR','OLIG2','AQP4',
            'SATB2', 'NEUROD2','NEUROD6','NRP1', 'CUX2', 'FOXP2', 'BCL11B',
            'CRYM', 'CDH18', 'GAD2', 'ADARB2', 'LHX6', 'PTPRC', 'FN1')

# marker gene
gp.ls2 <- mk.sel %>% map( ~ {
  tmp <-
    FeaturePlot(combined, .x, order = T, raster = F, reduction = 'umap') + theme(aspect.ratio = 1, plot.margin = margin(0,0,0,0, "cm")) + NoLegend()
  return(tmp)
})

# meta visu
gp.ls1 <- meta.sel %>% map(~{
  if(.x %in% c('lg_subclass', 'wang_subclass')){
    tmp <- DimPlot(combined, group.by = .x, label = T, label.size = 2, reduction = 'umap') + theme(aspect.ratio = 1)
  }else{
    tmp <- DimPlot(combined, group.by = .x, label = T, reduction = 'umap') + theme(aspect.ratio = 1) + NoLegend()
  }
  return(tmp)
})


gp.ls <- append(gp.ls1, gp.ls2)

gp.ls3 <- meta.sel[2:3] %>% map(~{
  tmp <- DimPlot(combined, group.by = .x, label = T, label.size = 2, reduction = 'umap') 
  
  return(tmp)
})


# meta and marker gene visu
png(paste0('result/integrate-by-period-D240507/N3_annotate_perperiod/Int_splitobjcca_period', period, '_meta_MKG.png'), width = 3.5*5, height = 3.5*7, unit = 'in', res = 300 )
gridExtra::grid.arrange(grobs = gp.ls, ncol = 5)
dev.off()

png(paste0('result/integrate-by-period-D240507/N3_annotate_perperiod/Int_splitobjcca_period', period, '_meta.png'), width = 6*2, height = 5, unit = 'in', res = 300 )
gridExtra::grid.arrange(grobs = gp.ls3, ncol = 2)
dev.off()

gp.ls1[[2]] + gp.ls1[[8]]


## Section: annotate
##################################################

vec <- as.character(combined$cca_clusters.res.1)
vec[which(vec %in% c(17))] <- 'RG'
vec[which(vec %in% c(19,12))] <- 'nIPC'
vec[which(vec %in% c(25))] <- 'gIPC'
vec[which(vec %in% c(4))] <- 'ExN_0'
vec[which(vec %in% c(5,2))] <- 'ExN_1'
vec[which(vec %in% c(0,1,22,7,20,11))] <- 'Ex_2'
vec[which(vec %in% c(16,6,8,9,3,14,13,18))] <- 'Ex_3'
#vec[which(vec %in% c(17))] <- 'CajRetz'

vec[which(vec %in% c(21))] <- 'OPC'
vec[which(vec %in% c(23))] <- 'Micro'
vec[which(vec %in% c(24))] <- 'Vas'

vec[which(vec %in% c(15))] <- 'InCGE'
vec[which(vec %in% c(10))] <- 'InMGE'


combined$celltype_period <- vec
DimPlot(combined, group.by = c('celltype_period', 'lg_subclass', 'wang_subclass'), label = T)

saveRDS(combined@meta.data, file =paste0('data/integrate-by-period-D240507/Int_level2_filtering_period', period, '_Meta_D240507.rds'))

