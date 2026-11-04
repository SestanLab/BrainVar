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
projname <- "P7_R2"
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
vec <- proj$Cluster_TileLSI_res.0.4
vec[which(vec %in% paste0('C', c(10:12)))] <- 'InN'
vec[which(vec %in% paste0('C', c(4:9)))] <- 'ExN'
#vec[which(vec %in% paste0('C', c(9)))] <- 'NonNeural'
#vec[which(vec %in% paste0('C', c(2)))] <- 'RG'
#vec[which(vec %in% paste0('C', c(3,4)))] <- 'IPC'

vec[which(vec %in% paste0('C', c(15)))] <- 'Astro'
vec[which(vec %in% paste0('C', c(13)))] <- 'OPC'
vec[which(vec %in% paste0('C', c(14)))] <- 'gIP'
vec[which(vec %in% paste0('C', c(1)))] <- 'Micro/Immune'
vec[which(vec %in% paste0('C', c(2,3)))] <- 'Endo/PC/VLMC'

proj$majorclass.atac <- vec

# modify majorclass based on scRNA
#vec <- proj$class_clusterpred
vec <- proj$rna_celltype_v1
vec[which(proj$rna_majorclass_v1 %in% c( 'ExN-IT', 'ExN-Newborn', 'ExN-NonIT',  'IT-Immature', 'NonIT-Immature'))] <- 'ExN'
vec[which(proj$rna_majorclass_v1 %in% c('InN-CGE', 'InN-CGE-Immature' , 'InN-MGE', 'InN-MGE-Immature'))] <- 'InN'
vec[which(vec %in% c( 'Astrocyte'))] <- 'Astro'
vec[which(vec %in% c( 'OPC'))] <- 'OPC'
vec[which(vec %in% c( 'Oligo'))] <- 'Oligo'
vec[which(vec %in% c( 'gIP'))] <- 'gIP'
vec[which(vec %in% c( 'Micro', 'Immune'))] <- 'Micro/Immune'
vec[which(vec %in% c( 'Endo', 'PC', 'VLMC', 'SMC', 'Vas'))] <- 'Endo/PC/VLMC'
proj$majorclass.rna <- vec

# level
celltype.level <- c('RG', 'nIP', 'ExN', 'InN', 'gIP',  'OPC', 'Oligo', 'Astro', 'Micro/Immune', 'Endo/PC/VLMC', 'NonNeural')
pal.celltype <- colorRampPalette(prettyrainbow)(length(celltype.level))
names(pal.celltype) <- celltype.level

proj <- saveArchRProject(proj)
saveRDS(proj@cellColData, file = 'ArchRProj/mergebyPeriod/P7_meta.rds')

proj$majorclass.atac <- factor(proj$majorclass.atac, levels = celltype.level)
proj$majorclass.rna <- factor(proj$majorclass.rna, levels = celltype.level)



## Section: meta visu
##################################################
# transfer to seurat obj
ct <- matrix(0, ncol = nrow(proj@cellColData), nrow = 2)
colnames(ct) <- rownames(proj@cellColData)

sce <- CreateSeuratObject(counts = ct)
emb.mat <- as.matrix(getEmbedding(proj))
sce[['umap']] <- CreateDimReducObject(embeddings = emb.mat, key = 'UMAP_')

sce <- AddMetaData(sce, data.frame(proj@cellColData))


g1 = DimPlot(sce, group.by = 'majorclass.atac',  raster = F, label = T) + 
  scale_color_manual(values = pal.celltype) +
  ggtitle('Major Class by ATAC') +
  theme_rect()

g2 = DimPlot(sce, group.by = 'majorclass.rna',  raster = F, label = T) + 
  scale_color_manual(values = pal.celltype) +
  ggtitle('Major Class by RNA') +
  theme_rect()


pdf(paste0('results/N15_Annotation_majorclass_perperiod.R/', projname, '_majorclass_metavisu.pdf'), width = 3.5*2, height = 3.5)
grid.arrange(g1,g2, ncol = 2)
dev.off()




