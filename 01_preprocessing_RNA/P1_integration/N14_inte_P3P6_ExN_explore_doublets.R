##################################################
## Project: bv
## Script purpose: test the impact of potential dl in umap
## Date: October 09, 2024
## Author: Yuting Liu
##################################################


## Section:  set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA")

library(Seurat)

library(tidyverse)
library(data.table)

library(ggplot2)
library(gridExtra)


## Section: load data
##################################################
combined <- readRDS('data/integrate-by-period-D240507/Int_period5_Seurat_D240507.rds')
DefaultAssay(combined) <- 'RNA'

meta <- fread('/gpfs/gibbs/pi/sestan/SestanCommonData/BrainVar2/preprocessed_data/BrainVar2_complete_meta.csv')
meta <- meta[match(rownames(combined@meta.data), meta$cell_id),]
combined$celltype_v1 <- meta$celltype_v1
combined$revised_wang_label <- meta$revised_wang_label

DimPlot(combined, group.by = c('celltype_v1', 'revised_wang_label', 'prenatal_sdf_class'), label = T) + NoLegend()




## Section: test potential doublets
##################################################
Idents(combined) <- 'cca_clusters.res.0.4'
DotPlot(combined, c('NRP1', 'CUX2', 'FOXP2', 'RORB', 'TLE4', 'BCL11B'))
VlnPlot(combined, c('nCount_RNA', 'nFeature_RNA', 'percent_mito'), pt.size = 0, ncol = 1)


freq.df <- data.table(table(combined$revised_wang_label))
freq.df <- freq.df[which(freq.df$N > 100),]
freq.df <- freq.df[grep('^EN', freq.df$V1),]
gp.ls <- freq.df$V1 %>% map(~{
  g <- DimPlot(combined, cells.highlight = rownames(combined@meta.data)[which(combined$revised_wang_label == .x)], 
               pt.size = 0.01, sizes.highlight = 0.01) + ggtitle(.x)
  return(g)
})
grid.arrange(grobs = gp.ls, ncol = 4)


mk.c0 <- FindMarkers(combined, ident.1 = c(0,3,1), min.diff.pct = 0.3, only.pos = T, ident.2 = c(4,11,13,14))
mk.c2 <- FindMarkers(combined, ident.1 = c(4,11,14,13), min.diff.pct = 0.3, only.pos = T, ident.2 = c(0,1,3))
mk.c3 <- FindMarkers(combined, ident.1 = 3,min.diff.pct = 0.3, only.pos = T)


DotPlot(combined, c(rownames(mk.c0)[1:15], rownames(mk.c2)[1:15]), idents = c(0,1,3,4,11,14,13,6) ) + coord_flip()


## Section: try filter dl
##################################################
cells.dl <- rownames(combined@meta.data)[which(combined$cca_clusters.res.0.2 == 3)]
saveRDS(cells.dl, file = 'data/integrate-by-period-D240507/Int_level2_filtering_period4_doubletcellid_D240507.rds')


cells.dl <- rownames(combined@meta.data)[which(combined$cca_clusters.res.0.4 == 6)]
saveRDS(cells.dl, file = 'data/integrate-by-period-D240507/Int_period5_doubletcellid_D240507.rds')




