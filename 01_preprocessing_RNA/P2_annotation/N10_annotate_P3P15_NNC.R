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
combined <- readRDS('data/integrate-by-period-D240507/Int_P3-P15_NNC_mnn_Seurat_D240507.rds')

# load meta
# P3-P6
meta1 <- readRDS('data/integrate-by-period-D240507/Int_P3-P6_mnn_Meta_D240507.rds')
vec1 <- meta1$celltype_prenatal
names(vec1) <- meta1$cell_id

# P7
meta2 <- readRDS('data/integrate-by-period-D240507/Int_level2_filtering_period7_Meta_D240507.rds')
vec2 <- meta2$celltype_period
names(vec2) <- meta2$cell_id

# P8-P15
meta3 <- readRDS('data/integrate-by-period-D240507/Int_P8-P15_NNC_mnn_meta_D240507.rds')
vec3 = meta3$celltype_postnatal
names(vec3) <- meta3$cell_id

vec = c(vec1, vec2, vec3)

vec = vec[match(rownames(combined@meta.data), names(vec))]

combined$celltype_period <- vec


test = read.csv('/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/pre_and_post_preprocessing/data/wholedata_ii_with_wang_labels_05_06_2024.csv')
test = test[match(rownames(combined@meta.data), test$cell_id),]
combined$revised_wang_label  = test$revised_wang_label

DimPlot(combined, group.by = c('period', 'celltype_period', 'revised_allen_label', 'revised_wang_label'), reduction = 'umap.mnn', label = T)


## Section: annotate
##################################################
meta.sel <- c('period', 'revised_sestan_label', 'revised_allen_label',  'celltype_period',
              paste0('mnn_clusters.res.', seq(0.2, 1, 0.2)))
mk.sel <- c('nCount_RNA', 'nFeature_RNA', 'percent_ribo', 'percent_mt',
            'EGFR', 
            'AQP4', 'FABP7', 'SPARC', 'NFASC', 'ADAMTSL3','GFAP',
            'PDGFRA', 'OLIG2', 'MOBP', 'MBP', 'PLP1',
            'PTPRC', 'C1QC', 'P2RY12', 'F13A1','COLEC12','SKAP1','CD247', 'HBA1',
            'FN1', 'CLDN5', 'FLT1', 'GRM8', 'ACTA2', 'SLC4A4', 'COL1A2')


# marker gene
gp.ls2 <- mk.sel %>% map( ~ {
  tmp <-
    FeaturePlot(combined, .x, order = T, raster = F, reduction = 'umap.mnn') + theme(aspect.ratio = 1, plot.margin = margin(0,0,0,0, "cm")) + NoLegend()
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
png(paste0('result/integrate-by-period-D240507/N10_annotate_P3P15_NNC/Int_P3-P15_NNC_mnn_meta_MKG.png'), width = 3.5*5, height = 3.5*8, unit = 'in', res = 300 )
gridExtra::grid.arrange(grobs = gp.ls, ncol = 5)
dev.off()


## Section: adjust annotate
##################################################
vec = combined$celltype_period
vec[which(vec == 'oligo')] <- 'Oligo'
vec[which(vec == 'gIPC')] <- 'gIP'

vec[which(vec == 'Vas' & combined$mnn_clusters.res.0.2 == 1)] <- 'Astrocyte'
vec[which(vec == 'Vas' & combined$mnn_clusters.res.0.2 == 17)] <- 'unknown'
vec[which(vec == 'Vas' & combined$mnn_clusters.res.0.2 == 3)] <- 'Micro'
vec[which(vec == 'Vas' & combined$mnn_clusters.res.0.2 == 4)] <- 'PC'
vec[which(vec == 'Vas' & combined$mnn_clusters.res.0.2 == 5)] <- 'Endo'
vec[which(vec == 'Vas' & combined$mnn_clusters.res.0.2 == 6)] <- 'VLMC'
vec[which(vec == 'Vas' & combined$mnn_clusters.res.0.2 == 7)] <- 'Immune'
vec[which(vec == 'Vas' & combined$mnn_clusters.res.0.2 == 9)] <- 'gIP'

combined$majorclass_v1 <- vec

saveRDS(combined@meta.data, file = 'data/integrate-by-period-D240507/Int_P3-P15_NNC_mnn_meta_D240507.rds')


