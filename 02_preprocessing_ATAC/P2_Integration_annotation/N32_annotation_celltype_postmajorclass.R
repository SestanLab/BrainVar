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
projname <- 'P3-P6_R2_filterlq_filterdoulbet'
proj <- loadArchRProject(path = paste0('ArchRProj/mergealllib/', projname))


projname <- 'P7_R2'
proj <- loadArchRProject('ArchRProj/mergebyPeriod/P7/P7_R2_filterdoublet-lowquality/')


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
# P8-P15 blood
vec <- proj$Cluster_TileLSI_res.0.6
vec[which(vec %in% paste0('C', c(1,2)))] <- 'Immune'
vec[which(vec %in% paste0('C', c(14,13,3)))] <- 'VLMC'

vec[which(vec %in% paste0('C', c(8)))] <- 'SMC'
vec[which(vec %in% paste0('C', c(6,7,11,10,9)))] <- 'PC'
vec[which(vec %in% paste0('C', c(5,4)))] <- 'Endo'
vec[which(vec %in% paste0('C', c(12)))] <- 'Unknown'


# P8-P15 ExN
vec <- proj$Cluster_TileLSI_res.0.8
vec[which(vec %in% paste0('C', c(3,13,12,24,25,5,6,30,9,10,7)))] <- 'L2/3 IT'
vec[which(vec %in% paste0('C', c(26,27,17,23,1)))] <- 'L4 IT'
vec[which(vec %in% paste0('C', c(28,18,16)))] <- 'L5 IT'
vec[which(vec %in% paste0('C', c(29,14,15,2)))] <- 'L6 IT'
vec[which(vec %in% paste0('C', c(22)))] <- 'L6 IT Car3'
vec[which(vec %in% paste0('C', c(20)))] <- 'L5 ET'
vec[which(vec %in% paste0('C', c(11)))] <- 'L5/6 NP'
vec[which(vec %in% paste0('C', c(21)))] <- 'L6 CT'
vec[which(vec %in% paste0('C', c(19,4,8)))] <- 'L6b'


# P8-P15 Non neuronal cell
vec <- proj$Cluster_TileLSI_res.0.2
vec[which(vec %in% paste0('C', c(1)))] <- 'Micro'
vec[which(vec %in% paste0('C', c(9)))] <- 'Astrocyte'
vec[which(vec %in% paste0('C', c(8)))] <- 'OPC'
vec[which(vec %in% paste0('C', c(5,7,6,4)))] <- 'Oligo'

nnc.cell <- getCellNames(proj)[which(vec %in% paste0('C', c(2,3)))] 
nnc.meta <- readRDS('ArchRProj/mergealllib/P8-P15-blood_R1_meta.rds')
vec.nnc <- nnc.meta$celltype.atac.postnatal[match(nnc.cell, rownames(nnc.meta))]

vec[which(vec %in% paste0('C', c(2,3)))] <- as.character(vec.nnc)




# P8-P15 InN
vec <- proj$Cluster_TileLSI_res.0.4
vec[which(vec %in% paste0('C', c(1,8,6,7)))] <- 'Pvalb'
vec[which(vec %in% paste0('C', c(2,3,4)))] <- 'Sst'
vec[which(vec %in% paste0('C', c(5)))] <- 'Chandelier'
vec[which(vec %in% paste0('C', c(9,13)))] <- 'Lamp5'
vec[which(vec %in% paste0('C', c(10,11)))] <- 'Vip'
vec[which(vec %in% paste0('C', c(14,12)))] <- 'Sncg'


#proj <- saveArchRProject(proj)
proj$celltype.atac.postnatal <- vec
saveRDS(proj@cellColData, file = 'ArchRProj/mergealllib/P8-P15-InN_R1_meta.rds')


# P3-P6 
vec <- proj$Cluster_TileLSI_res.0.6
vec[which(vec %in% paste0('C', c(2,3,4)))] <- 'RG'
vec[which(vec %in% paste0('C', c(1)))] <- 'gIP/OPC'
vec[which(vec %in% paste0('C', c(22)))] <- 'nIP'
vec[which(vec %in% paste0('C', c(27,28,29,24,30,32,24,23)))] <- 'Ex-Newborn'
vec[which(vec %in% paste0('C', c(14,16,31,11,15,19,20,18,17)))] <- 'NonIT-Immature'
vec[which(vec %in% paste0('C', c(9,8,7,10,5,6,12,13)))] <- 'IT-Immature'
vec[which(vec %in% paste0('C', c(26)))] <- 'MGE-Immature'
vec[which(vec %in% paste0('C', c(25)))] <- 'CGE-Immature'
vec[which(vec %in% paste0('C', c(21)))] <- 'Mirco/NNC'

proj$celltype.atac.prenatal <- vec
saveRDS(proj@cellColData, file = 'ArchRProj/mergealllib/P3-P6_R2_filterlq_filterdoulbet_meta.rds')


# P7
vec <- proj$Cluster_TileLSI_harmony_res.0.6
vec[which(vec %in% paste0('C', c(5)))] <- 'Astorycte'
vec[which(vec %in% paste0('C', c(3,4)))] <- 'gIP'
vec[which(vec %in% paste0('C', c(1,2)))] <- 'OPC'
vec[which(vec %in% paste0('C', c(20)))] <- 'Endo'
vec[which(vec %in% paste0('C', c(21)))] <- 'VLMC'
vec[which(vec %in% paste0('C', c(18,19,17)))] <- 'Micro'

vec[which(vec %in% paste0('C', c(6)))] <- 'Ex-Newborn'
vec[which(vec %in% paste0('C', c(7)))] <- 'IT-Immature'
vec[which(vec %in% paste0('C', c(9,10)))] <- 'L2/3 IT'
vec[which(vec %in% paste0('C', c(12)))] <- 'L4/5 IT'
vec[which(vec %in% paste0('C', c(11)))] <- 'L6 IT'
vec[which(vec %in% paste0('C', c(8)))] <- 'NonIT'
vec[which(vec %in% paste0('C', c(13)))] <- 'CGE'
vec[which(vec %in% paste0('C', c(14)))] <- 'CGE-Immature'
vec[which(vec %in% paste0('C', c(15)))] <- 'MGE'
vec[which(vec %in% paste0('C', c(16)))] <- 'MGE-Immature'

proj$celltype.atac.prenatal <- vec
saveRDS(proj@cellColData, file = 'ArchRProj/mergealllib/P7_R2_meta.rds')
