##################################################
## Project: bv2
## Script purpose: annotate postnatal NNC
## Date: 2024-05-13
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
combined  = readRDS('data/integrate-by-period-D240507/Int_P8-P15_ExN_cca_Seurat_D240507.rds')

test = read.csv('/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/pre_and_post_preprocessing/data/wholedata_ii_with_wang_labels_05_06_2024.csv')
test = test[match(rownames(combined@meta.data), test$cell_id),]
combined$revised_wang_label  = test$revised_wang_label


DimPlot(combined, group.by = c('revised_sestan_label', 'revised_allen_label', 'revised_wang_label', 'period'), 
        reduction = 'umap.unintegrated', label = T)

DimPlot(combined, group.by = c('revised_sestan_label', 'revised_allen_label', 'revised_wang_label', 'period'), 
        reduction = 'umap.cca', label = T)

## Section: visu
##################################################
meta.sel <- c('period', 'revised_sestan_label', 'revised_allen_label', 'revised_wang_label',
              paste0('cca_clusters.res.', seq(0.2, 1, 0.2)))
mk.sel <- c('nCount_RNA', 'nFeature_RNA', 'percent_ribo', 'percent_mt',
            'SATB2','SLC17A7',
            'CUX2','PCDH8', 'RORB',
            'OPRK1', 'THEMIS', 'SMYD1', 'NR4A2', 'RGS6',
            'POU3F1', 'SCN4B', 'FEZF2', 'BCL11B', 'HTR2C', 'SYT6')


# marker gene
gp.ls2 <- mk.sel %>% map( ~ {
  tmp <-
    FeaturePlot(combined, .x, order = T, raster = F, reduction = 'umap.cca') + theme(aspect.ratio = 1, plot.margin = margin(0,0,0,0, "cm")) + NoLegend()
  return(tmp)
})

# meta visu
gp.ls1 <- meta.sel %>% map(~{
  if(.x %in% c( 'revised_sestan_label', 'revised_allen_label')){
    tmp <- DimPlot(combined, group.by = .x, label = T, label.size = 2, reduction = 'umap.cca') + theme(aspect.ratio = 1) + NoLegend()
  }else{
    tmp <- DimPlot(combined, group.by = .x, label = T, reduction = 'umap.cca') + theme(aspect.ratio = 1) + NoLegend()
  }
  return(tmp)
})


gp.ls <- append(gp.ls1, gp.ls2)


# meta and marker gene visu
png(paste0('result/integrate-by-period-D240507/N8_annotate_postnal_InN/Int_P8-P15_ExN_cca_meta_MKG.png'), width = 3.5*5, height = 3.5*6, unit = 'in', res = 300 )
gridExtra::grid.arrange(grobs = gp.ls, ncol = 5)
dev.off()



# adjust based on P8-P15 integration
vec <- as.character(combined$cca_clusters.res.0.2)
vec[which(vec %in% c(9,5,0,2,13))] <- 'L2/3 IT'
vec[which(vec %in% c(3,6,11))] <- 'L4 IT'
vec[which(vec %in% c(1))] <- 'L5 IT'
vec[which(vec %in% c(4))] <- 'L6 IT'
vec[which(vec %in% c(12))] <- 'L6 IT Car3'

vec[which(vec %in% c(14))] <- 'L5 ET'
vec[which(vec %in% c(10))] <- 'L5/6 NP'
vec[which(vec %in% c(7))] <- 'L6b'
vec[which(vec %in% c(8))] <- 'L6 CT'

vec[which(combined$cca_clusters.res.0.2 == 13 & combined$revised_allen_label == 'L6 CT')] <- 'L6 CT'

combined$celltype_postnatal = vec
DimPlot(combined, group.by = c('celltype_postnatal', 'revised_allen_label'), raster = F, reduction = 'umap.cca')

saveRDS(combined@meta.data, file = 'data/integrate-by-period-D240507/Int_P8-P15_ExN_cca_meta_D240507.rds')
