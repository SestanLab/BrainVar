##################################################
## Project: bv fig1
## Script purpose: check global gex change per lineage
## Date: November 05, 2025
## Author: Yuting Liu
##################################################


## Section: set evn
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2")

library(Seurat)
library(tidyverse)
library(data.table)
library(scales)

source('../Functions/Seuart/BV_colorpalette.R')
source('../Functions/Seuart/Custom_theme.R')



## Section: load data
##################################################
combined = readRDS('../BrainVar2-RNA/data/genemodule/L6CT_allperiods_pseudobulk_library_seurat_D250308.rds')


# downsample for p5 and p12
set.seed(1)
lib.p5 <- unique(combined$library[which(combined$period == 5)])
lib.fl1 <- lib.p5[sample.int(length(lib.p5), size = length(lib.p5)-10, replace = F)]

lib.p12 <- unique(combined$library[which(combined$period == 12)])
lib.fl2 <- lib.p12[sample.int(length(lib.p12), size = length(lib.p12)-10, replace = F)]
lib.fl <- c(lib.fl1, lib.fl2)

combined <- subset(combined, subset = library %in% lib.fl, invert = T)
combined <- subset(combined, subset = library %in% c('00374N', '00389N'), invert = T)



combined %<>%
  NormalizeData() %>%
  FindVariableFeatures(nfeatures = 3000) %>%
  ScaleData() %>%
  RunPCA(npcs = 20) 

ElbowPlot(combined)
DimPlot(combined, group.by = c( 'period'), label = T, reduction = 'pca') & NoLegend()
combined <- RunUMAP(combined, dims = 1:6)

g <- DimPlot(combined, group.by = 'period', label = F, pt.size = 2) + 
  theme_rect_blank(legend_position = 'right', base_line_size = 1.5, base_size = 10) + 
  scale_color_manual(values = pal.period) +
scale_y_reverse() #+ 
#scale_x_reverse()

g2 <- DimPlot(combined, group.by = 'period', label = T, pt.size = 2) + 
  theme_rect_blank(legend_position = 'right', base_line_size = 1.5, base_size = 10) + 
  scale_color_manual(values = pal.period) +
scale_y_reverse() #+ 
#scale_x_reverse()

pdf('result/fig1/N5_globalpattern_umap_pseudobulk_by_celltype//Clustering_RNA_pseudobulk_by_celltype_L6CT_umap_dim6.pdf', width = 3.8, height = 3.5)
g
g2
dev.off()



