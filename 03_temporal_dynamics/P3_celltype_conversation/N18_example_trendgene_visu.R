## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA")

library(Seurat)
library(SingleCellExperiment)
library(ArchR)
library(WGCNA)
library(hdWGCNA)
library(NetRep)


library(ggplot2)
library(dplyr)
library(paletteer)
library(gridExtra)
library(tidyverse)
library(patchwork)


source('../Functions/Seuart/Custom_theme.R')
source('../Functions/Seuart/BV_colorpalette.R')
pal.celltype['L23IT'] <- pal.celltype['L2/3 IT']
pal.celltype['L4IT'] <- pal.celltype['L4 IT']
pal.celltype['L5IT'] <- pal.celltype['L5 IT']
pal.celltype['L6IT'] <- pal.celltype['L6 IT']
pal.celltype['L56NP'] <- pal.celltype['L5/6 NP']
pal.celltype['L6CT'] <- pal.celltype['L6 CT']


source('script/genemodule/Function_visu_temporalGEX_threedatasets.R')
source('script/genemodule/Function_visu_temporalGEX.R')
combined.sc <- readRDS('data/gex-matrix/WangHerringMa_combined_humanPFC_celltypev2_lineagepseudobulk_seurat_D250325.rds')


## Section: des
##################################################
# Aim: select genes for psychencode GA
mk <- c('ARHGAP44', 'ERC2', 'PTPRF', 'GABRA2', 'GRIN2B', 'EPHA4', 'CDH10', 'UNC13C',
        'CPNE6', 'NLGN1', 'PDZRN3') 
mk <- c('PPFIA4', 'CHRNA7', 'CDH6', 'IL1RAPL2', 'PAFAH1B1', 'PAK3', 'GAP43', 'CTNND2', 
        'GABRG1', 'FILIP1', 'GRM5', 'SEPTIN11')
mk <- c('PPFIA2', 'LRRTM2', 'SLITRK4', 'C1QL1', 'FRRS1L', 'CDH9',
        'LGMN', 'CLSTN1', 'CACNA2D2', 'GABRG3', 'SLITRK2', 'PCDH17', 'DNM3')

mk <- c('NF1', 'NEFL', 'ASAP1', 'DIP2A', 'SLC8A3', 'NRXN1', 'SLITRK5', 'NTRK2', 'FARP1')


mk <- c('EPHA4', 'CDH9', 'CDH6', 'IL1RAPL2')

pdf('result/genemodule/N18_example_trendgene_visu/T4_synapseorganization_celltypespecific_gene_trend.pdf', 
    width = 3.5, height = 2)
mk %>% map(~{
  temporalGEX_donorcelltype(
    gn.ofi = .x,
    facet = F,
    facetby = 'lineage',
    shade = T,
    gn.name = paste0(.x, ' BV'),
    addperiod = F, 
    point = F,
    sel.lineage = c('L2/3 IT', 'L6 IT', 'L6 CT', 'Pvalb')
  )
  
})
dev.off()
