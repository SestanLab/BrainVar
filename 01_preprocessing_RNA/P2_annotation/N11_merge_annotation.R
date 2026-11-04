##################################################
## Project: bv annotation
## Script purpose: merge preminilary ann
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


## Section: load data
##################################################
meta1 <- readRDS('data/integrate-by-period-D240507/Int_P3-P15_ExN_mnn_meta_D240507.rds')
meta2 <- readRDS('data/integrate-by-period-D240507/Int_P3-P15_InN_mnn_meta_D240507.rds')
meta3 <- readRDS('data/integrate-by-period-D240507/Int_P3-P15_NNC_mnn_meta_D240507.rds')
meta3$celltype_v1 = meta3$majorclass_v1

meta <- rbind(meta1, meta2, meta3)
meta$celltype_v1[which(meta$celltype_v1 == 'unknown')] <- 'Unknown'
meta$celltype_v1[which(meta$celltype_v1 == 'nIPC')] <- 'nIP'


meta$majorclass_v1 <- 'ExN-IT'
meta$majorclass_v1[which(meta$celltype_v1 %in% c('L5/6 NP', 'L6 CT', 'L6b', 'L5 ET'))] <- 'ExN-NonIT'
meta$majorclass_v1[which(meta$celltype_v1 %in% c('Ex-Newborn'))] <- 'ExN-Newborn'
meta$majorclass_v1[which(meta$celltype_v1 %in% c('IT-Immature'))] <- 'IT-Immature'
meta$majorclass_v1[which(meta$celltype_v1 %in% c('NonIT-Immature'))] <- 'NonIT-Immature'

meta$majorclass_v1[which(meta$celltype_v1 %in% c('CGE-Immature'))] <- 'InN-CGE-Immature'
meta$majorclass_v1[which(meta$celltype_v1 %in% c('MGE-Immature'))] <- 'InN-MGE-Immature'
meta$majorclass_v1[which(meta$celltype_v1 %in% c('Vip', 'Pax6', 'Sncg', 'Lamp5', 'Lamp5 Lhx6'))] <- 'InN-CGE'
meta$majorclass_v1[which(meta$celltype_v1 %in% c('Chandelier', 'Pvalb', 'Sst', 'Sst Chodl'))] <- 'InN-MGE'



meta$majorclass_v1[which(meta$celltype_v1 %in% c('gIP', 'nIP', 'RG'))] <- 'Progenitor'


meta$majorclass_v1[which(meta$celltype_v1 %in% c('Astrocyte', 'Micro', 'Oligo', 'OPC'))] <- 'Glia'
meta$majorclass_v1[which(meta$celltype_v1 %in% c('Endo', 'Immune', 'PC', 'SMC', 'Unknown', 'VLMC'))] <- 'NNC'


saveRDS(meta, file = 'data/integrate-by-period-D240507/Int_P3-P15_mnn_meta_D240515.rds')
write.csv(meta, file = 'data/integrate-by-period-D240507/Int_P3-P15_mnn_meta_D240515.csv')
