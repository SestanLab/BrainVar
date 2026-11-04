##################################################
## Project: bv
## Script purpose: check kME per trend
## Date: September 11, 2025
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")


library(Seurat)
library(SingleCellExperiment)
library(WGCNA)
library(hdWGCNA)
library(ggplot2)
library(dplyr)
library(enrichR)
library(paletteer)
library(gridExtra)
library(tidyverse)
library(ggrastr)

source('../Functions/Seuart/Custom_theme.R')
source('../Functions/Seuart/BV_colorpalette.R')



## Section: description
##################################################
## check module epigengene per module 




## Section: selected modules
##################################################
celltype <- 'L23IT'
seurat_obj <- readRDS(paste0('data/genemodule/WGCNA_modules/', celltype, '_mfuzzm10_seurat_wgcna_D250910.rds'))


# modify module colors
mod_colors <- paletteer_d("ggsci::category10_d3")[c(4,2,5,3,1,6:10)]
#mod_colors <- setNames(mod_colors, paste0('T',1:10))

seurat_obj <- ResetModuleColors(seurat_obj, new_colors = list('T1' = mod_colors[1],
                                                              'T2' = mod_colors[2],
                                                              'T3' = mod_colors[3],
                                                              'T4' = mod_colors[4],
                                                              'T5' = mod_colors[5],
                                                              'T6' = mod_colors[6],
                                                              'T7' = mod_colors[7],
                                                              'T8' = mod_colors[8],
                                                              'T9' = mod_colors[9],
                                                              'T10' = mod_colors[10]))



paste0('T', 1:10) %>% map(~{

  g1 <- ModuleFeaturePlot(
    seurat_obj,
    module_names = .x,
    raster = F, 
    point_size = 0.001,
    features='MEs', # plot the hMEs
    order=TRUE # order so the points with highest hMEs are on top
  )+ theme_blank()
  
  
  png(paste0('result/genemodule/N9_wgcna_kME_visu/', celltype, '_wgcna_ME_', .x, '_umap.png'),
      width = 10, height = 10, units = 'in', res = 300)
  print(g1)
  dev.off()
})

# 
gp.ls <- paste0('T', 1:10) %>% map(~{
  
  g1 <- ModuleFeaturePlot(
    seurat_obj,
    module_names = .x,
    raster = F, 
    point_size = 0.001,
    features='MEs', # plot the hMEs
    order=TRUE # order so the points with highest hMEs are on top
  )+ theme_blank()
  
  return(g1)
})



png(paste0('result/genemodule/N9_wgcna_kME_visu/', celltype, '_wgcna_ME_alltrends_umap.png'),
    width = 3.5*5, height = 3.5*2, units = 'in', res = 300)
grid.arrange(grobs = gp.ls, ncol = 5)
dev.off()


g2 <- DimPlot(seurat_obj, group.by = 'period', label = F, cols = pal.period, raster = F, pt.size = 0.001)  + theme_blank()

png(paste0('result/genemodule/N9_wgcna_kME_visu/', celltype, '_wgcna_meta_period.png'),
    width = 12, height = 12, units = 'in', res = 300)
g2
dev.off()



g1 <- DimPlot(seurat_obj, group.by = 'period', label = T, cols = pal.period)  + theme_arrow() + ggtitle('period') 

pdf(paste0('result/genemodule/N9_wgcna_kME_visu/', celltype, '_wgcna_meta_period_withlabel.pdf'), width = 3.5, height = 3.5)
print(g1)
dev.off()
