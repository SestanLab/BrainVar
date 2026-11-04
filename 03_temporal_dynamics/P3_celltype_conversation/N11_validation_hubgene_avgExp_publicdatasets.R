##################################################
## Project: bv
## Script purpose: check temporal pattern of trends in public datasets
## Date: September 15, 2025
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")


library(Seurat)
library(WGCNA)
library(hdWGCNA)
library(ggplot2)
library(dplyr)

library(paletteer)
library(gridExtra)
library(grid)
library(tidyverse)
library(ggrastr)
library(magrittr)
library(purrr)

source('../Functions/Seuart/Custom_theme.R')
source('../Functions/Seuart/BV_colorpalette.R')
pal.celltype['L23IT'] <- pal.celltype['L2/3 IT']
pal.celltype['L4IT'] <- pal.celltype['L4 IT']
pal.celltype['L5IT'] <- pal.celltype['L5 IT']
pal.celltype['L6IT'] <- pal.celltype['L6 IT']
pal.celltype['L56NP'] <- pal.celltype['L5/6 NP']
pal.celltype['L6CT'] <- pal.celltype['L6 CT']


source('../BrainVar2-RNA/script/genemodule/Function_visu_temporalGEX_threedatasets.R')
source('../BrainVar2-RNA/script/genemodule/Function_visu_temporalGEX.R')
combined.sc <- readRDS('../BrainVar2-RNA/data/gex-matrix/WangHerringMa_combined_humanPFC_celltypev2_lineagepseudobulk_seurat_D250325.rds')



## Section: load data
##################################################
# all module genes
deg.ls <- readRDS('data/genemodule/mfuzz_clustering/TemporalDEG_mfuzzclustering_geneassignment_combined_cluster10.rds')
deg.ls %<>% map(~{
  
  names(.x) <-  mgsub::mgsub(names(.x), 
                             pattern = paste0('M',1:10), 
                             replacement = paste0('T', c(8,2,4,1,7,5,6,3,9,10)))
  .x <- .x[paste0('T',1:10)]
  return(.x)
})



## Section: check gex
##################################################
celltype.sel <- c('L23IT', 'L4IT', 'L5IT', 'L6IT', 'L56NP', 'L6CT', 'L6b',
                  'Pvalb','Sst',  'Lamp5', 'Vip', 
                   'Astrocyte', 'OPC', 'Micro')
celltype.level <- c('L2/3 IT', 'L4 IT', 'L5 IT', 'L6 IT', 'L5/6 NP', 'L6 CT', 'L6b', 
                    'Pvalb', 'Sst', 'Lamp5', 'Vip', 
                     'Astrocyte', 'OPC', 'Micro')

1:length(celltype.sel) %>% map(~{
  celltype.md <-  celltype.sel[.x]
  celltype <- celltype.level[.x]
  
  pdf(paste0('result/genemodule/N11_validation_hubgene_avgExp_publicdatasets/', celltype.md, '_modules_avgexp_multiple_datasets_curveplot.pdf'), 
      width = 3.5*2, height = 3*2)
  lapply(paste0('T',1:10), function(module){
    
    gn.ofi <- deg.ls[[celltype.md]][[module]]
    gn.ofi <- intersect(gn.ofi, rownames(combined1))
    gn.ofi <- intersect(gn.ofi, rownames(combined.sc))
    gn.ofi <- intersect(gn.ofi, rownames(combined.kang))
    gn.ofi <- intersect(gn.ofi, rownames(combined.li))
    
    g1 <- temporalGEX_donorcelltype(gn.ofi, sel.lineage = celltype, facet = F, gn.name = paste0('BV ', module))
    g2 <- temporalGEX_donorcelltype(gn.ofi, sel.lineage = celltype, facet = F, combined = combined.sc, gn.name = paste0('public sc ', module))
    g3 <- temporalGEX_brainspan(gn.ofi, plot.type = 'area', sel.region = 'DFC', combined = combined.kang, gn.name = paste0('Kang DFC', module))
    g4 <- temporalGEX_brainspan(gn.ofi, plot.type = 'area', sel.region = 'DFC', combined = combined.li, gn.name = paste0('Li DFC ', module))
    
    grid.arrange(g1,g2,g3,g4, ncol = 2)
  })
  dev.off()
  
})





## Section: check gex per gene
##################################################

1:length(celltype.sel) %>% map(~{
  celltype.md <-  celltype.sel[.x]
  celltype <- celltype.level[.x]
  
  
  deg.ls <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')
  hub.ls <- deg.ls[[celltype.md]]
  hub.ls <- hub.ls[order(hub.ls$kME, decreasing = T),]
  hub.ls <- split(hub.ls$gene_name, hub.ls$module)
  
  lapply(paste0('T', 1:5), function(module){
    pdf(paste0('result/genemodule/N11_validation_hubgene_avgExp_publicdatasets/', celltype.md, '_module_avgexp_multiple_datasets_pergene_curveplot_hub200_', module,'.pdf'),
        width = 3.5*4, height = 3)
    
    hub.ls[[module]] %>% map(~{
      gn.ofi <- .x
      g1 <- temporalGEX_donorcelltype(gn.ofi, sel.lineage = celltype, facet = F, gn.name = paste0('BV ', .x))
      if(gn.ofi %in% rownames(combined.sc)){
        g2 <- temporalGEX_donorcelltype(gn.ofi, sel.lineage = celltype, facet = F, combined = combined.sc, gn.name = paste0('public sc ', .x))
      }else{
        g2 <- ggplot()
      }
      if(gn.ofi %in% rownames(combined.kang)){
        g3 <- temporalGEX_brainspan(gn.ofi, plot.type = 'area', sel.region = 'DFC', combined = combined.kang, gn.name = paste0('Kang DFC', .x))
      }else{
        g3 <- ggplot()
      }
      if(gn.ofi %in% rownames(combined.li)){
        g4 <- temporalGEX_brainspan(gn.ofi, plot.type = 'area', sel.region = 'DFC', combined = combined.li, gn.name = paste0('Li DFC ', .x))
      }else{
        g4 <- ggplot()
      }
      
      grid.arrange(g1,g2,g3,g4, ncol = 4)
    })
    
    dev.off()
  })
  
})



1:length(celltype.sel) %>% map(~{
  celltype.md <-  celltype.sel[.x]
  celltype <- celltype.level[.x]
  
  
  deg.ls <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')
  hub.ls <- deg.ls[[celltype.md]]
  hub.ls <- hub.ls[order(hub.ls$kME, decreasing = T),]
  hub.ls <- split(hub.ls$gene_name, hub.ls$module)
  
  lapply(paste0('T', 1:5), function(module){
    pdf(paste0('result/genemodule/N11_validation_hubgene_avgExp_publicdatasets/', celltype.md, '_hub200_avgexp_pergene_curveplot_', module,'.pdf'),
        width = 3.5*10, height = 3*20)
    
    gp.ls <- hub.ls[[module]] %>% map(~{
      gn.ofi <- .x
      g1 <- temporalGEX_donorcelltype(gn.ofi, sel.lineage = celltype, facet = F, gn.name = paste0('BV ', .x))
      return(g1)
    })
    
    grid.arrange(grobs = gp.ls, ncol = 10)
    dev.off()
  })
  
})