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
period = 13

combined <- readRDS(paste0('data/integrate-by-period-D240507/Int_period',period,'_Seurat_D240507.rds'))
combined <- RunUMAP(combined, reduction = "integrated.cca", dims = 1:30, reduction.name = "umap.cca")


## Section: meta check
##################################################
if(period < 8){
  meta.sel <- c('library', 'lg_subclass', 'wang_subclass', paste0('cca_clusters.res.', seq(0.2, 1, 0.2)))
  mk.sel <- c('nCount_RNA', 'nFeature_RNA', 'percent_ribo', 'percent_mt',
              'PAX6','SOX2','VIM','EOMES','MKI67','TOP2A','EGFR','OLIG2','AQP4',
              'SATB2', 'NEUROD2','NEUROD6','NRP1', 'CUX2', 'FOXP2', 'BCL11B',
              'CRYM', 'CDH18', 'GAD2', 'ADARB2', 'LHX6', 'PTPRC', 'FN1')
  
}else{
  meta.sel <- c('library', 'revised_sestan_label', 'revised_allen_label', paste0('cca_clusters.res.', seq(0.2, 1, 0.2)))
  mk.sel <- c('nCount_RNA', 'nFeature_RNA', 'percent_ribo', 'percent_mt',
              'SATB2','CUX2','RORB','OPRK1','HTR2C','SYT6','NR4A2', 'POU3F1','FEZF2','BCL11B',
              'GAD2','LHX6', 'LAMP5','VIP', 'ADARB2','KCNG1', 'SST','PVALB','AQP4','OLIG2','MOBP', 'PTPRC','FN1')
}


# marker gene
gp.ls2 <- mk.sel %>% map( ~ {
  tmp <-
    FeaturePlot(combined, .x, order = T, raster = F, reduction = 'umap.cca') + theme(aspect.ratio = 1, plot.margin = margin(0,0,0,0, "cm")) + NoLegend()
  return(tmp)
})

# meta visu
gp.ls1 <- meta.sel %>% map(~{
  if(.x %in% c('lg_subclass', 'wang_subclass', 'revised_sestan_label', 'revised_allen_label')){
    tmp <- DimPlot(combined, group.by = .x, label = T, label.size = 2, reduction = 'umap.cca') + theme(aspect.ratio = 1) + NoLegend()
  }else{
    tmp <- DimPlot(combined, group.by = .x, label = T, reduction = 'umap.cca') + theme(aspect.ratio = 1) + NoLegend()
  }
  return(tmp)
})

gp.ls3 <- meta.sel[2:3] %>% map(~{
  tmp <- DimPlot(combined, group.by = .x, label = T, label.size = 2, reduction = 'umap.cca') 

  return(tmp)
})

gp.ls <- append(gp.ls1, gp.ls2)


# meta and marker gene visu
png(paste0('result/integrate-by-period-D240507/N3_annotate_perperiod/Int_period', period, '_meta_MKG.png'), width = 3.5*5, height = 3.5*7, unit = 'in', res = 300 )
gridExtra::grid.arrange(grobs = gp.ls, ncol = 5)
dev.off()

png(paste0('result/integrate-by-period-D240507/N3_annotate_perperiod/Int_period', period, '_meta.png'), width = 6*2, height = 5, unit = 'in', res = 300 )
gridExtra::grid.arrange(grobs = gp.ls3, ncol = 2)
dev.off()


gp.ls1[[2]] + gp.ls1[[3]] +  gp.ls1[[5]]



## Section: annotate
##################################################
vec <- as.character(combined$cca_clusters.res.0.4)
vec[which(vec %in% c(2,25,15))] <- 'Astrocyte'
vec[which(vec %in% c(4,20))] <- 'Micro'
vec[which(vec %in% c(22))] <- 'Immune'
vec[which(vec %in% c(18))] <- 'VLMC/SMC'
vec[which(vec %in% c(9))] <- 'Endo'
vec[which(vec %in% c(14))] <- 'PC'
vec[which(vec %in% c(5))] <- 'OPC'
vec[which(vec %in% c(0,6))] <- 'Oligo'

vec[which(vec %in% c(8))] <- 'SST'
vec[which(vec %in% c(10))] <- 'PVALB'
vec[which(vec %in% c(21))] <- 'Chandelier'

vec[which(vec %in% c(7))] <- 'VIP'
vec[which(vec %in% c(13))] <- 'PAX6/SNCG'
vec[which(vec %in% c(17))] <- 'LAMP5'
#vec[which(combined$cca_clusters.res.0.8 == 30)] <- 'LAMP5/LHX6'

vec[which(vec %in% c(19))] <- 'L6B/L6CT'
#vec[which(vec %in% c(16))] <- 'L6 CT'
vec[which(vec %in% c(23))] <- 'L5-6 NP'
#vec[which(vec %in% c(9,19))] <- 'L5-6 '
vec[which(combined$cca_clusters.res.0.8 == 31)] <- 'L5 ET'

vec[which(vec %in% c(3,1))] <- 'L2-3 IT'
vec[which(vec %in% c(12,24))] <- 'L3-5 IT-1/2'
vec[which(vec %in% c(11))] <- 'L3-5 IT-3'
vec[which(vec %in% c(16))] <- 'L6 IT'
vec[which(combined$cca_clusters.res.0.8 == 28)] <- 'L6 IT Car3'

combined$celltype_period <- vec
DimPlot(combined, group.by = c('celltype_period', 'revised_sestan_label', 'revised_allen_label'), label = T) & NoLegend()

saveRDS(combined, file =  paste0('data/integrate-by-period-D240507/Int_period',period,'_Seurat_D240507.rds'))
saveRDS(combined@meta.data, file = paste0('data/integrate-by-period-D240507/Int_period',period,'_Meta_D240507.rds'))

