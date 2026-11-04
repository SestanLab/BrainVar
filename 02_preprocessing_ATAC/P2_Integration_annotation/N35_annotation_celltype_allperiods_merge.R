##################################################
## Project: BrainVar2 scATAC --QC
## Script purpose: add major class for merged lib
## Date: 2023-Nov-27 
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
setwd("/gpfs/gibbs/pi/sestan/yl2699/BrainVar2-ATAC")

# data
library(ArchR)


# format
library(data.table)
library(tidyverse)

load('../Functions/Seuart/prettyrainbow-colpalette.RData')
source('../Functions/Seuart/Custom_theme.R')




## Section: load data
##################################################
projname <- 'P3-P15_NNC_R1'
proj <- loadArchRProject(path = paste0('ArchRProj/mergealllib/Nonneuronal/', projname))



## Section: add meta info from scRNA-seq
##################################################
# retrieve rna meta info
meta.rna <- readRDS('~/ycga_work/BrainVar2-RNA/data/integrate-by-period-D240507/Int_P3-P15_mnn_meta_D240515.rds')
meta.rna$sdf_score <- meta.rna$prenatal_sdf_score
meta.rna$sdf_class <- meta.rna$prenatal_sdf_class
meta.rna <- meta.rna[, c(
  'cell_id',
  'sdf_score',
  'sdf_class',
  'celltype_v1',
  'majorclass_v1',
  'library',
  'period'
)]

colnames(meta.rna)[2:5] <- paste0('rna_', colnames(meta.rna)[2:5])

# curated cell id name format
meta.rna$cell_id_curated <- str_replace_all(meta.rna$cell_id, '_', '#')
meta.rna$cell_id_curated <- paste0(meta.rna$cell_id_curated, '-1')

length(intersect(meta.rna$cell_id_curated, getCellNames(proj)))

meta.rna.order <- meta.rna[match(rownames(proj@cellColData), meta.rna$cell_id_curated),]
rownames(meta.rna.order) <- rownames(proj@cellColData)

proj@cellColData <- DataFrame(cbind(proj@cellColData, meta.rna.order))
proj$rna_sdf_class <- mgsub::mgsub(proj$rna_sdf_class, pattern = c(0,1), replacement = c('Singlet', 'Doublet'))




## Section: add annotation
##################################################

# P3-P15 ExN
vec <- proj$Cluster_TileLSI_harmony_res.1

vec[which(vec %in% paste0('C', c(3:6)))] <- 'RG'
vec[which(vec %in% paste0('C', c(11)))] <- 'nIP'
vec[which(vec %in% paste0('C', c(1,2)))] <- 'gIP'

vec[which(vec %in% paste0('C', c(12:17)))] <- 'Ex-Newborn'
vec[which(vec %in% paste0('C', c(24,25,26,29)))] <- 'IT-Immature'
vec[which(vec %in% paste0('C', c(20,21,34,36,37,38,33,35)))] <- 'NonIT-Immature'

vec[which(vec %in% paste0('C', c(27,19,23,22)))] <- 'L2/3 IT'
vec[which(vec %in% paste0('C', c(31,28)))] <- 'L4 IT'
vec[which(vec %in% paste0('C', c(32)))] <- 'L5 IT'
vec[which(vec %in% paste0('C', c(30)))] <- 'L6 IT'
vec[which(vec %in% paste0('C', c(18)))] <- 'L6 IT Car3'

vec[which(vec %in% paste0('C', c(8)))] <- 'L5 ET'
vec[which(vec %in% paste0('C', c(7)))] <- 'L5/6 NP'
vec[which(vec %in% paste0('C', c(9)))] <- 'L6 CT'
vec[which(vec %in% paste0('C', c(10)))] <- 'L6b'




proj$atac_celltype_v1 <- vec
saveRDS(proj@cellColData, file = 'ArchRProj/mergealllib/ExN/P3-P15_ExN_R1_meta.rds')



# P3-P15 InN
vec <- proj$Cluster_TileLSI_harmony_res.1

vec[which(vec %in% paste0('C', c(25,13)))] <- 'MGE-Immature'
vec[which(vec %in% paste0('C', c(15,14)))] <- 'Chandelier'
vec[which(vec %in% paste0('C', c(16,17,27)))] <- 'Pvalb'
vec[which(vec %in% paste0('C', c(23,24,22,19,18,20,26,28)))] <- 'Sst'
vec[which(vec %in% paste0('C', c(21)))] <- 'Sst Chodl'

meta <- readRDS('ArchRProj/mergealllib/InN/P3-P15_InN_R2_filterlq_CGE_meta.rds')
vec[match(rownames(meta), proj$cellNames)] <- meta$atac_celltype_v1

proj$atac_celltype_v1 = vec
saveRDS(proj@cellColData, file = 'ArchRProj/mergealllib/InN/P3-P15_InN_R2_filterlq_meta.rds')


# P3-P15 blood
vec <- proj$Cluster_TileLSI_res.0.2
vec[which(vec %in% paste0('C', c(2)))] <- 'Endo'
vec[which(vec %in% paste0('C', c(8,7)))] <- 'PC'
vec[which(vec %in% paste0('C', c(6)))] <- 'SMC'
vec[which(vec %in% paste0('C', c(4,5)))] <- 'VLMC'
vec[which(vec %in% paste0('C', c(3)))] <- 'Unknown'
vec[which(vec %in% paste0('C', c(1)))] <- 'VLMC/Astrocyte'

proj$atac_celltype_v1 <- vec
saveRDS(proj@cellColData, file = 'ArchRProj/mergealllib/Nonneuronal/P3-P15_blood_R1_meta.rds')


# P3-P15 Non-neuronal cells
vec <- proj$Cluster_TileLSI_res.0.2

vec[which(vec %in% paste0('C', c(8)))] <- 'Astrocyte'
vec[which(vec %in% paste0('C', c(1)))] <- 'Micro'
vec[which(vec %in% paste0('C', c(3)))] <- 'Immune'
vec[which(vec %in% paste0('C', c(4:6)))] <- 'Oligo'
vec[which(vec %in% paste0('C', c(7)))] <- 'OPC'

meta <- readRDS('ArchRProj/mergealllib/Nonneuronal/P3-P15_blood_R1_meta.rds')
vec[match(rownames(meta), getCellNames(proj))] <- meta$atac_celltype_v1 
vec[which(vec == 'VLMC/Astrocyte')] <- 'VLMC'
vec[which(vec == 'Unknown')] <- 'VLMC'

loci.bl <- match(rownames(meta), getCellNames(proj))
vec[intersect(loci.bl, which(proj$Cluster_TileLSI_res.0.6 %in% paste0('C', c(5,8))))] <- 'Astrocyte'


proj$atac_celltype_v1 <- vec
saveRDS(proj@cellColData, file = 'ArchRProj/mergealllib/Nonneuronal/P3-P15_NNC_R1_meta.rds')


# P3-P15 CGE
vec <- proj$Cluster_TileLSI_harmony_res.0.2
vec[which(vec %in% paste0('C', c(1,2,3)))] <- 'Vip'
vec[which(vec %in% paste0('C', c(5)))] <- 'CGE-Immature'
vec[which(vec %in% paste0('C', c(7,8)))] <- 'Pax6'
vec[which(vec %in% paste0('C', c(6)))] <- 'Sncg'
vec[which(vec == 'C4')] <- 'Lamp5'
vec[which(proj$Cluster_TileLSI_harmony_res.0.2 == 'C4' & proj$Cluster_TileLSI_harmony_res.0.6 == 'C7')] <- 'Lamp5 Lhx6'
vec[which(proj$Cluster_TileLSI_harmony_res.0.2 == 'C6' & proj$Cluster_TileLSI_harmony_res.0.6 == 'C12')] <- 'Lamp5'

proj$atac_celltype_v1 = vec
saveRDS(proj@cellColData, file = 'ArchRProj/mergealllib/InN/P3-P15_InN_R2_filterlq_CGE_meta.rds')
