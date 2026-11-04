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
combined  = readRDS('data/integrate-by-period-D240507/Int_P8-P15_NNC_mnn_Seurat_D240507.rds')

test = read.csv('/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/pre_and_post_preprocessing/data/wholedata_ii_with_wang_labels_05_06_2024.csv')
test = test[match(rownames(combined@meta.data), test$cell_id),]
combined$revised_wang_label  = test$revised_wang_label


DimPlot(combined, group.by = c('revised_sestan_label', 'revised_allen_label', 'revised_wang_label', 'period'), 
        reduction = 'umap.unintegrated', label = T)

DimPlot(combined, group.by = c('revised_sestan_label', 'revised_allen_label', 'revised_wang_label', 'period'), 
        reduction = 'umap.mnn', label = T)

## Section: visu
##################################################
meta.sel <- c('period', 'revised_sestan_label', 'revised_allen_label', 'revised_wang_label',
              paste0('mnn_clusters.res.', seq(0.2, 1, 0.2)))
mk.sel <- c('nCount_RNA', 'nFeature_RNA', 'percent_ribo', 'percent_mt',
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
  if(.x %in% c( 'revised_sestan_label', 'revised_allen_label')){
    tmp <- DimPlot(combined, group.by = .x, label = T, label.size = 2, reduction = 'umap.mnn') + theme(aspect.ratio = 1) + NoLegend()
  }else{
    tmp <- DimPlot(combined, group.by = .x, label = T, reduction = 'umap.mnn') + theme(aspect.ratio = 1) + NoLegend()
  }
  return(tmp)
})


gp.ls <- append(gp.ls1, gp.ls2)


# meta and marker gene visu
png(paste0('result/integrate-by-period-D240507/N8_annotate_postnal_InN/Int_P8-P15_NNC_mnn_meta_MKG.png'), width = 3.5*5, height = 3.5*8, unit = 'in', res = 300 )
gridExtra::grid.arrange(grobs = gp.ls, ncol = 5)
dev.off()



# adjust based on P8-P15 integration
vec <- as.character(combined$mnn_clusters.res.0.2)
vec[which(vec %in% c(3,10))] <- 'Micro'
vec[which(vec %in% c(9))] <- 'Immune'
vec[which(vec %in% c(1,4,12))] <- 'Astrocyte'
vec[which(vec %in% c(11,2,8))] <- 'OPC'
vec[which(vec %in% c(0))] <- 'Oligo'
vec[which(combined$mnn_clusters.res.0.4 == 12)] <- 'Oligo'


vec[which(vec %in% c(5))] <- 'Endo'
vec[which(vec %in% c(6))] <- 'PC'
vec[which(vec %in% c(7))] <- 'VLMC'
vec[which(combined$mnn_clusters.res.0.2 == 7 & combined$mnn_clusters.res.0.4 == 14)] <- 'SMC'
vec[which(vec %in% c(13,14))] <- 'Unknown'


combined$celltype_postnatal = vec
DimPlot(combined, group.by = c('celltype_postnatal', 'revised_allen_label'), raster = F, reduction = 'umap.mnn')

saveRDS(combined@meta.data, file = 'data/integrate-by-period-D240507/Int_P8-P15_NNC_mnn_meta_D240507.rds')
