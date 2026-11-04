##################################################
## Project: bv
## Script purpose: visu of the annotation pipeline
## Date: 2024-05-15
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


source('~/wkproject/Functions/Seuart/Custom_theme.R')
source('~/wkproject/Functions/Seuart/Seurat_Processing.R')
load('~/wkproject//Functions/Seuart/prettyrainbow-colpalette.RData')


pal.ATAC <- rev(paletteer_c("grDevices::Reds 3", 10))
pal.ATAC[1] <- "#e0ecf4"



## Section: per period
##################################################
combined = readRDS('data/integrate-by-period-D240507/Int_period5_Seurat_D240507.rds')
meta = readRDS('data/integrate-by-period-D240507/Int_period5_Meta_D240507.rds')
combined <- AddMetaData(combined, meta)

combined$celltype_period <- mgsub::mgsub(combined$celltype_period, pattern = c('ExN_0', 'ExN_1'), replacement = c('Ex_0', 'Ex_1'))
combined$lg_subclass <- mgsub::mgsub(combined$lg_subclass, pattern = c(paste0('ExN_', 0:3), 'OPC/Oligo',
                                                                       'InN_MGE', 'InN_CGE'), 
                                     replacement = c(paste0('Ex_', 0:3), 'OPC', 'MGE', 'CGE'))


g0 = DimPlot(combined,
             group.by = 'library',
             label = F,
             pt.size = 0.001, raster = F)  +
 # scale_color_manual(values = pal.sample) +
  theme_arrow(base_size = 10)  + theme( plot.title = element_text(size=12)) + NoLegend()

g00 = DimPlot(combined,
             group.by = 'cca_clusters.res.0.2',
             label = T,
             pt.size = 0.001,
             raster = F)  +
  # scale_color_manual(values = pal.sample) +
  theme_arrow(base_size = 10)  + theme( plot.title = element_text(size=12)) + NoLegend()



g1 = DimPlot(combined,
             group.by = 'lg_subclass',
             label = T,
             pt.size = 0.001,
             raster = F)  +
   scale_color_manual(values = colorRampPalette(prettyrainbow)(n=12)) +
  theme_arrow(base_size = 10)  + theme( plot.title = element_text(size=12)) + NoLegend()

g2 = DimPlot(combined,
             group.by = 'celltype_period',
             label = T,
             pt.size = 0.001,
             raster = F)  +
  scale_color_manual(values = colorRampPalette(prettyrainbow)(n=12)) +
  theme_arrow(base_size = 10)  + theme( plot.title = element_text(size=12)) + NoLegend()


png('result/integrate-by-period-D240507/N12_visu_annotation/PerPeriod_P5_meta.png', width = 4.5*2, height = 4.5*2, units = 'in', res = 300)
gridExtra::grid.arrange(g0, g00, g1,g2, ncol = 2)
dev.off()



## Section: P3-P6, P8-P15
##################################################
combined = readRDS('data/integrate-by-period-D240507/Int_P8-P15_ExN_cca_Seurat_D240507.rds')
meta <- readRDS('data/integrate-by-period-D240507/Int_P8-P15_ExN_cca_meta_D240507.rds')
combined <- AddMetaData(combined, meta)

# met
meta.ls = list.files('data/integrate-by-period-D240507/', pattern = 'Meta', full.names = T)
meta.ls = meta.ls[c(7:16)]
vec.ls <- meta.ls %>% map(~{
  tmp = readRDS(.x)
  vec = tmp$celltype_period
  names(vec) <- tmp$cell_id
  return(vec)
})
vec <- unlist(vec.ls)
vec <- vec[match(rownames(combined@meta.data), names(vec))]
combined$celltype_period <- vec

redim = 'umap.cca'

g0 = DimPlot(combined,
             group.by = 'period',
             label = F,
             #pt.size = 0.001, 
             raster = T, reduction = redim)  +
  # scale_color_manual(values = pal.sample) +
  theme_arrow(base_size = 10)  + theme( plot.title = element_text(size=12)) 

g00 = DimPlot(combined,
              group.by = 'cca_clusters.res.0.2',
              label = T,
              #pt.size = 0.001,
              raster = T, reduction = redim)  +
  # scale_color_manual(values = pal.sample) +
  theme_arrow(base_size = 10)  + theme( plot.title = element_text(size=12)) + NoLegend()



g1 = DimPlot(combined,
             group.by = 'revised_allen_label',
             label = T,
            # pt.size = 0.001,
             raster = T, reduction = redim)  +
  scale_color_manual(values = colorRampPalette(prettyrainbow)(n=28)) +
  theme_arrow(base_size = 10)  + theme( plot.title = element_text(size=12)) + NoLegend()

g2 = DimPlot(combined,
             group.by = 'celltype_postnatal',
             label = T,
             #pt.size = 0.001,
             raster = T, reduction = redim)  +
  scale_color_manual(values = colorRampPalette(prettyrainbow)(n=28)) +
  theme_arrow(base_size = 10)  + theme( plot.title = element_text(size=12)) + NoLegend()


png('result/integrate-by-period-D240507/N12_visu_annotation/PerPeriod_P8P15_ExN_meta.png', width = 4.5*2, height = 4.5*2, units = 'in', res = 300)
gridExtra::grid.arrange(g0, g00, g1,g2, ncol = 2)
dev.off()


