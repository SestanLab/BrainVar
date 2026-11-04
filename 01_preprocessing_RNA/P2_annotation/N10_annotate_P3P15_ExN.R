##################################################
## Project: bv
## Script purpose: annotate the NNC from P3 to P15
## Date: 2024-05-14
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
combined <- readRDS('data/integrate-by-period-D240507/Int_P3-P15_ExN_mnn_Seurat_D240507.rds')

# load meta
# P3-P6
meta1 <- readRDS('data/integrate-by-period-D240507/Int_P3-P6_mnn_Meta_D240507.rds')
vec1 <- meta1$celltype_prenatal
names(vec1) <- meta1$cell_id

# P7
meta2 <- readRDS('data/integrate-by-period-D240507/Int_level2_filtering_period7_Meta_D240507.rds')
vec2 <- meta2$celltype_postnatal
names(vec2) <- meta2$cell_id

# P8-P15
meta3 <- readRDS('data/integrate-by-period-D240507/Int_P8-P15_ExN_cca_meta_D240507.rds')
vec3 = meta3$celltype_postnatal
names(vec3) <- meta3$cell_id

vec = c(vec1, vec2, vec3)

vec = vec[match(rownames(combined@meta.data), names(vec))]

combined$celltype_period <- vec


test = read.csv('/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/pre_and_post_preprocessing/data/wholedata_ii_with_wang_labels_05_06_2024.csv')
test = test[match(rownames(combined@meta.data), test$cell_id),]
combined$revised_wang_label  = test$revised_wang_label

DimPlot(combined, group.by = c('period', 'celltype_period', 'revised_allen_label',  'lg_subclass'), reduction = 'umap.mnn', label = T)



## Section: annotate
##################################################
meta.sel <- c('period', 'revised_sestan_label', 'revised_allen_label',  'celltype_period', 'revised_wang_label', 'lg_subclass',
              paste0('mnn_clusters.res.', seq(0.2, 1, 0.2)))
mk.sel <- c('nCount_RNA', 'nFeature_RNA', 'percent_ribo', 'percent_mt',
            'SATB2','SLC17A7',
            'CUX2','PCDH8', 'RORB',
            'OPRK1', 'THEMIS', 'SMYD1', 'NR4A2', 'RGS6',
            'POU3F1', 'SCN4B', 'FEZF2', 'BCL11B', 'HTR2C', 'SYT6',
            'PAX6','SOX2','VIM','EOMES','MKI67','TOP2A','EGFR','OLIG2','AQP4',
            'SATB2', 'NEUROD2','NEUROD6','NRP1')
mk.sel <- intersect(mk.sel, rownames(combined[['RNA']]))

# marker gene
gp.ls2 <- mk.sel %>% map( ~ {
  tmp <-
    FeaturePlot(combined, .x, order = F, raster = F, reduction = 'umap.mnn') + theme(aspect.ratio = 1, plot.margin = margin(0,0,0,0, "cm")) + NoLegend()
  return(tmp)
})

# meta visu
gp.ls1 <- meta.sel %>% map(~{
  if(.x %in% c( 'revised_sestan_label', 'revised_allen_label', 'celltype_period')){
    tmp <- DimPlot(combined, group.by = .x, label = T, label.size = 2, reduction = 'umap.mnn') + theme(aspect.ratio = 1) + NoLegend()
  }else{
    tmp <- DimPlot(combined, group.by = .x, label = T, reduction = 'umap.mnn') + theme(aspect.ratio = 1) + NoLegend()
  }
  return(tmp)
})


gp.ls <- append(gp.ls1, gp.ls2)


# meta and marker gene visu
png(paste0('result/integrate-by-period-D240507/N10_annotate_P3P15_NNC/Int_P3-P15_ExN_mnn_meta_MKG.png'), width = 3.5*5, height = 3.5*6, unit = 'in', res = 300 )
gridExtra::grid.arrange(grobs = gp.ls, ncol = 5)
dev.off()



## Section: adjust annotate
##################################################
vec = as.character(combined$celltype_period)
loci = which(combined$celltype_period %in% c('Ex_0', 'Ex_1', 'Ex_2', 'Ex_3', 'Immature'))
vec[which(vec == 'CajRetz')] <- 'Ex_3'
vec[intersect(loci, which(combined$mnn_clusters.res.0.4 %in% c(0,21)))] <- 'L2/3 IT'
vec[intersect(loci, which(combined$mnn_clusters.res.0.4 %in% c(19,9)))] <- 'L4 IT'
vec[intersect(loci, which(combined$mnn_clusters.res.0.4 %in% c(8)))] <- 'L5 IT'
vec[intersect(loci, which(combined$mnn_clusters.res.0.4 %in% c(12)))] <- 'L6 IT'
vec[intersect(loci, which(combined$mnn_clusters.res.0.4 %in% c(20)))] <- 'L6 IT Car3'

vec[intersect(loci, which(combined$mnn_clusters.res.0.4 %in% c(18)))] <- 'L5/6 NP'
vec[intersect(loci, which(combined$mnn_clusters.res.0.4 %in% c(16)))] <- 'L6 CT'
vec[intersect(loci, which(combined$mnn_clusters.res.0.4 %in% c(14)))] <- 'L6b'


vec[intersect(loci, which(combined$mnn_clusters.res.0.4 %in% c(1,3)))] <- 'IT-Immature'
vec[intersect(loci, which(combined$mnn_clusters.res.0.4 %in% c(11,5,4,17,10,13,6)))] <- 'NonIT-Immature'
vec[intersect(loci, which(combined$mnn_clusters.res.0.4 %in% c(2)))] <- 'Ex-Newborn'
vec[which(combined$celltype_period == 'Ex_0' & combined$mnn_clusters.res.0.4 == 13)] <- 'Ex-Newborn'
vec[which(vec == 'Ex_0')] <- 'Ex-Newborn'
vec[which(vec == 'Ex_1')] <- 'IT-Immature'
vec[which(vec == 'Ex_2')] <- 'IT-Immature'
vec[which(vec == 'Ex_3')] <- 'NonIT-Immature'
vec[which(vec == 'Immature')] <- 'L2/3 IT'



combined$celltype_v1 <- vec

saveRDS(combined@meta.data, file = 'data/integrate-by-period-D240507/Int_P3-P15_ExN_mnn_meta_D240507.rds')


