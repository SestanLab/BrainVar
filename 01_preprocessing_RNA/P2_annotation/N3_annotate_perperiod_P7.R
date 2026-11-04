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
period = 7

combined <- readRDS(paste0('data/integrate-by-period-D240507/Int_level2_filtering_period', period, '_Seurat_D240507.rds'))
DefaultAssay(combined) <- 'RNA'

## Section: meta check
##################################################
meta.sel <- c('library', 'lg_subclass', 'wang_subclass', paste0('cca_clusters.res.', seq(0.2, 1, 0.2)))
mk.sel <- c('nCount_RNA', 'nFeature_RNA', 'percent_ribo', 'percent_mt',
              'PAX6','SOX2','VIM','EOMES','MKI67','TOP2A','EGFR','OLIG2','AQP4',
            'SATB2', 'NEUROD2','NEUROD6','NRP1', 'CUX2', 'FOXP2', 'BCL11B',
            'CRYM', 'CDH18', 'GAD2', 'ADARB2', 'LHX6', 'PTPRC', 'FN1')

meta.sel <- c('library', 'revised_sestan_label', 'revised_allen_label', paste0('cca_clusters.res.', seq(0.2, 1, 0.2)))
mk.sel <- c('nCount_RNA', 'nFeature_RNA', 'percent_ribo', 'percent_mt',
            'SATB2','CUX2','RORB','OPRK1','HTR2C','SYT6','NR4A2', 'POU3F1','FEZF2','BCL11B',
            'GAD2','LHX6', 'LAMP5','VIP', 'ADARB2','KCNG1', 'SST','PVALB','AQP4','OLIG2','MOBP', 'PTPRC','FN1')

# marker gene
gp.ls2 <- mk.sel %>% map( ~ {
  tmp <-
    FeaturePlot(combined, .x, order = T, raster = F, reduction = 'umap') + theme(aspect.ratio = 1, plot.margin = margin(0,0,0,0, "cm")) + NoLegend()
  return(tmp)
})

# meta visu
gp.ls1 <- meta.sel %>% map(~{
  if(.x %in% c('lg_subclass', 'wang_subclass', 'revised_sestan_label', 'revised_allen_label')){
    tmp <- DimPlot(combined, group.by = .x, label = T, label.size = 2, reduction = 'umap') + theme(aspect.ratio = 1) + NoLegend()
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
png(paste0('result/integrate-by-period-D240507/N3_annotate_perperiod/Int_splitobjcca_period', period, '_meta_MKG_v2.png'), width = 3.5*5, height = 3.5*7, unit = 'in', res = 300 )
gridExtra::grid.arrange(grobs = gp.ls, ncol = 5)
dev.off()

png(paste0('result/integrate-by-period-D240507/N3_annotate_perperiod/Int_splitobjcca_period', period, '_meta_v2.png'), width = 6*2, height = 5, unit = 'in', res = 300 )
gridExtra::grid.arrange(grobs = gp.ls3, ncol = 2)
dev.off()

gp.ls1[[2]] + gp.ls1[[3]] + gp.ls1[[5]] 


## Section: annotate
##################################################

vec <- as.character(combined$cca_clusters.res.0.4)

vec[which(vec %in% c(7))] <- 'ExN_0'
vec[which(vec %in% c(6))] <- 'ExN_1'
vec[which(vec %in% c(0,2,17,24,3,11))] <- 'Ex_2'
vec[which(vec %in% c(12,15,20,21))] <- 'Ex_3'


vec[which(vec %in% c(1))] <- 'Astorcyte'
vec[which(vec %in% c(10))] <- 'gIPC'
vec[which(vec %in% c(9))] <- 'OPC'
vec[which(vec %in% c(25))] <- 'oligo'
vec[which(vec %in% c(18))] <- 'Micro'
vec[which(vec %in% c(16))] <- 'Endo'
vec[which(vec %in% c(19))] <- 'VLMC'


vec[which(vec %in% c(23,14,5))] <- 'InCGE'
vec[which(vec %in% c(4,13,8,22))] <- 'InGEM'


combined$celltype_period <- vec
DimPlot(combined, group.by = c('celltype_period', 'revised_sestan_label', 'revised_allen_label'), label = T)

saveRDS(combined@meta.data, file =paste0('data/integrate-by-period-D240507/Int_level2_filtering_period', period, '_Meta_D240507.rds'))


# major class
meta$celltype_period[which(meta$celltype_period == 'Astorcyte')] <- 'Astrocyte'
meta$celltype_period[which(meta$celltype_period == 'InGEM')] <- 'InMGE'
meta$celltype_period[which(meta$celltype_period == 'ExN_1')] <- 'Ex_1'
meta$celltype_period[which(meta$celltype_period == 'ExN_0')] <- 'Ex_0'

vec = meta$celltype_period
vec[which(vec %in% c('Astrocyte', 'Endo', 'gIPC', 'Micro', 'oligo', 'OPC', 'VLMC'))] <- 'NNC'
vec[which(vec %in% c('InCGE', 'InMGE'))] <- 'InN'
vec[which(vec %in% c('Ex_1', 'Ex_0', 'Ex_2', 'Ex_3', 'Ex_4' ))] <- 'ExN'

meta$majorclass_period <- vec
saveRDS(meta, file =paste0('data/integrate-by-period-D240507/Int_level2_filtering_period', period, '_Meta_D240507.rds'))



# postnatal
meta <- readRDS('data/integrate-by-period-D240507/Int_level2_filtering_period7_Meta_D240507.rds')
vec = as.character(meta$celltype_period)

loci = which(meta$celltype_period %in%  c('Ex_1', 'Ex_0', 'Ex_2', 'Ex_3', 'Ex_4' ) )
vec[intersect(loci, which(meta$cca_clusters.res.0.2 %in% c(3,1)))] <- 'L2/3 IT'
vec[intersect(loci, which(meta$cca_clusters.res.0.2 %in% c(5)))] <- 'L4 IT'
vec[intersect(loci, which(meta$cca_clusters.res.0.2 %in% c(9)))] <- 'L5 IT'
vec[intersect(loci, which(meta$cca_clusters.res.0.2 %in% c(6)))] <- 'L6 IT'
vec[intersect(loci, which(meta$revised_allen_label == 'L6 IT Car3'))] <- 'L6 IT Car3'
vec[intersect(loci, which(meta$cca_clusters.res.0.2 %in% c(14)))] <- 'L5 ET'
vec[intersect(loci, which(meta$cca_clusters.res.0.2 %in% c(8)))] <- 'L6 CT'
vec[intersect(loci, which(meta$cca_clusters.res.0.2 %in% c(10)))] <- 'L6b'
vec[intersect(loci, which(meta$cca_clusters.res.0.4 %in% c(20)))] <- 'L5/6 NP'
vec[intersect(loci, which(meta$cca_clusters.res.0.4 %in% c(7)))] <- 'Immature'
vec[which(vec == 'Ex_2')] <- 'L2/3 IT'
vec[which(vec == 'Ex_3')] <- 'L2/3 IT'
meta$celltype_postnatal <- vec

saveRDS(meta, file =paste0('data/integrate-by-period-D240507/Int_level2_filtering_period', period, '_Meta_D240507.rds'))









