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
combined <- readRDS('data/integrate-by-period-D240507/Int_P8-P15_mnn_Seurat_D240507.rds')


combined <- FindNeighbors(combined, reduction = "pca", dims = 1:30)
combined <-
  FindClusters(
    combined,
    resolution = c(0.2, 0.4, 0.6, 0.8, 1, 2),
    cluster.name = paste0('unintegrated_clusters.res.', c(0.2, 0.4, 0.6, 0.8, 1, 2))
  )

saveRDS(combined@meta.data, file = 'data/integrate-by-period-D240507/Int_P8-P15_mnn_Meta_D240507.rds')
#rm(list = ls())



# cell type annotation based on period-wise integration
meta.ls <- list.files('data/integrate-by-period-D240507/', pattern = "Meta", full.names = T)
#meta.ls <- meta.ls[grep('period', meta.ls)]
meta.ls <- meta.ls[c(7:12,15:16)]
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
celltype.vec[which(celltype.vec == 26)] <- 'Immune'
combined$celltype_period <- celltype.vec



g0 = DimPlot(combined, group.by = c('period', 'revised_sestan_label', 'revised_allen_label',  'celltype_period'), reduction = 'umap.mnn', label = T)



## Section: meta check
##################################################
period = '8-15'

meta.sel <- c('period', 'revised_sestan_label', 'revised_allen_label', 'celltype_period',
              paste0('mnn_clusters.res.', seq(0.2, 1, 0.2)))
mk.sel <-    c('nCount_RNA', 'nFeature_RNA', 'percent_ribo', 'percent_mt',
              'SATB2','CUX2','RORB','OPRK1','HTR2C','SYT6','NR4A2', 'POU3F1','FEZF2','BCL11B',
              'GAD2','LHX6', 'LAMP5','VIP', 'ADARB2','KCNG1', 'SST','PVALB','AQP4','OLIG2','MOBP', 'PTPRC',
              'FN1', 'CLDN5', 'GRM8','ACTA2','SLC4A4','COL1A2')
mk.sel <- intersect(mk.sel, rownames(combined[['RNA']]))

# marker gene
gp.ls2 <- mk.sel %>% map( ~ {
  tmp <-
    FeaturePlot(combined, .x, order = T, raster = F, reduction = 'umap.mnn') + theme(aspect.ratio = 1, plot.margin = margin(0,0,0,0, "cm")) + NoLegend()
  return(tmp)
})

# meta visu
gp.ls1 <- meta.sel %>% map(~{
  if(.x %in% c('lg_subclass', 'wang_subclass')){
    tmp <- DimPlot(combined, group.by = .x, label = T, label.size = 2, reduction = 'umap.mnn') + theme(aspect.ratio = 1)
  }else{
    tmp <- DimPlot(combined, group.by = .x, label = T, reduction = 'umap.mnn') + theme(aspect.ratio = 1) + NoLegend()
  }
  return(tmp)
})


gp.ls <- append(gp.ls1, gp.ls2)

gp.ls3 <- meta.sel[1:4] %>% map(~{
  tmp <- DimPlot(combined, group.by = .x, label = T, label.size = 2, reduction = 'umap.mnn') 
  
  return(tmp)
})


# meta and marker gene visu
png(paste0('result/integrate-by-period-D240507/N4_annotate_P3-P6/Int_period', period, '_meta_MKG_v2.png'), width = 3.5*5, height = 3.5*6, unit = 'in', res = 300 )
gridExtra::grid.arrange(grobs = gp.ls, ncol = 5)
dev.off()

png(paste0('result/integrate-by-period-D240507/N4_annotate_P3-P6/Int_period', period, '_meta_v2.png'), width = 6*2, height = 5*2, unit = 'in', res = 300 )
gridExtra::grid.arrange(grobs = gp.ls3, ncol = 2)
dev.off()

gp.ls1[[2]] + gp.ls1[[8]]

DimPlot(combined, group.by = c('revised_wang_label'))


## Section: annotate
##################################################

# unintegrated umap
vec <- as.character(combined$mnn_clusters.res.0.4)
vec[which(vec %in% c(1,29))] <- 'Astrocyte'
vec[which(vec %in% c(31,4,21,25))] <- 'OPC'
vec[which(vec %in% c(0,26,27))] <- 'Oligo'
vec[which(vec %in% c(3,24))] <- 'Micro/PVM'
vec[which(vec %in% c(13))] <- 'Endo'
vec[which(vec %in% c(15,14))] <- 'VLMC'

vec[which(vec %in% c(2,32,5))] <- 'L2/3 IT'
vec[which(vec %in% c(10))] <- 'L4 IT'
vec[which(vec %in% c(7))] <- 'L5 IT'
vec[which(vec %in% c(11))] <- 'L6 IT'
vec[which(vec %in% c(30))] <- 'L5 ET'
vec[which(vec %in% c(19))] <- 'L5/6 NP'
vec[which(vec %in% c(12,23))] <- 'L6 CT/L6B'


vec[which(vec %in% c(9))] <- 'PVALB'
vec[which(vec %in% c(6))] <- 'SST'
vec[which(vec %in% c(20))] <- 'Chandelier'
vec[which(vec %in% c(22,16,28,17,8))] <- 'InCGE'


vec.c18 = combined$revised_allen_label[which(vec == 18)]
vec.c18[which(vec.c18 %in% c('Astro', 'Lamp5', 'Micro/PVM',      'Oligo' ,       'OPC' ,     'Pvalb', 'L6 CT'))] <- 'L2/3 IT'
vec.c18[which(vec.c18 %in% c('L6 IT Car3'))] <- 'L6 IT'
vec[which(vec == 18)] <- vec.c18
vec[which(vec == 'Sst')] <- 'SST'

combined$celltype_postnatal <- vec

DimPlot(combined, group.by = c('period', 'celltype_period', 
                               'celltype_postnatal', 'revised_allen_label','revised_wang_label'), label = T, reduction = 'umap.mnn')

test = data.table::fread('/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/pre_and_post_preprocessing/data/wholedata_ii_with_wang_labels_05_06_2024.csv')
test.sub = test[match(rownames(combined@meta.data), test$cell_id),]
combined$revised_wang_label = test.sub$revised_wang_label

saveRDS(combined@meta.data, file = 'data/integrate-by-period-D240507/Int_P8-P15_mnn_Meta_D240507.rds')
