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
projname <- "P12-filterdoublet-lowquality_ExN_filterlowquality"
proj <- loadArchRProject(path = paste0('ArchRProj/mergebyPeriod/', projname))


## Section: add meta info from scRNA-seq
##################################################
# retrieve rna meta info
if(length(grep('P4|P5|P6|P2|P3', projname)) == 0){
  meta.rna <- fread('/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/agg_files_10_2023/meta/sestan_level_2a_reparsed_meta.csv')
  meta.rna <- meta.rna[, c(
    'cell_id',
    'sdf_score',
    'sdf_class',
    'class_clusterpred',
    'subclass_clusterpred',
    'library'
  )]
} else{
  meta.rna <- fread('/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/agg_files_10_2023/meta/sestan_period_4_5_6_level_0_cell_meta.csv')
  meta.rna <- meta.rna[, c(
    'cell_id',
    'sdf_score',
    'sdf_class'
  )]
}





# curated cell id name format
meta.rna$cell_id_curated <- str_replace_all(meta.rna$cell_id, '_', '#')
meta.rna$cell_id_curated <- paste0(meta.rna$cell_id_curated, '-1')

length(intersect(meta.rna$cell_id_curated, getCellNames(proj)))

meta.rna.order <- meta.rna[match(rownames(proj@cellColData), meta.rna$cell_id_curated),]
rownames(meta.rna.order) <- rownames(proj@cellColData)

proj@cellColData <- DataFrame(cbind(proj@cellColData, meta.rna.order))
proj$sdf_class <- mgsub::mgsub(proj$sdf_class, pattern = c(0,1), replacement = c('Singlet', 'Doublet'))


## Section: add subclass annotation based on ATAC
##################################################
vec <- proj$Cluster_HarmonyPeak_res.0.4
vec[which(vec %in% c('C1'))] <- 'L5-6 NP'
vec[which(vec %in% c('C2'))] <- 'L5 ET'
vec[which(vec %in% c('C3'))] <- 'L6B'
vec[which(vec %in% c('C4'))] <- 'L6 CT'
vec[which(vec %in% c('C5'))] <- 'L6 IT-2'
vec[which(vec %in% c('C6'))] <- 'L6 IT-1'
vec[which(vec %in% c('C7', 'C8'))] <- 'L2-3 IT'
vec[which(vec %in% c('C9'))] <- 'L3-5 IT-3'
vec[which(vec %in% c('C10', 'C11'))] <- 'L3-5 IT-2'
vec[which(vec %in% c('C12', 'C13'))] <- 'L3-5 IT-1'

proj$celltype.atac <- vec
proj$celltype.rna <- proj$subclass_clusterpred
proj <- saveArchRProject(proj)


# level
celltype.level <- c("L2-3 IT", 'L3-5 IT-1', 'L3-5 IT-2', 'L3-5 IT-3', 'L6 IT-1', 'L6 IT-2', 'L5 ET', 'L5-6 NP', 'L6 CT', 'L6B')
pal.celltype <- colorRampPalette(prettyrainbow)(length(celltype.level))
names(pal.celltype) <- celltype.level


proj$celltype.atac <- factor(proj$celltype.atac, levels = celltype.level)
proj$celltype.rna <- factor(proj$celltype.rna, levels = celltype.level)

## Section: meta visu
##################################################
# transfer to seurat obj
ct <- matrix(0, ncol = nrow(proj@cellColData), nrow = 2)
colnames(ct) <- rownames(proj@cellColData)

sce <- CreateSeuratObject(counts = ct)
emb.mat <- as.matrix(getEmbedding(proj, embedding = 'UMAP_HarmonyPeak'))
sce[['umap_harmnoy']] <- CreateDimReducObject(embeddings = emb.mat, key = 'UMAP_')

sce <- AddMetaData(sce, data.frame(proj@cellColData))





g1 = DimPlot(sce, group.by = 'celltype.atac',  raster = F, label = T) + 
  scale_color_manual(values = pal.celltype) +
  ggtitle('Cell Type by ATAC') +
  theme_rect()

g2 = DimPlot(sce, group.by = 'celltype.rna',  raster = F, label = T) + 
  scale_color_manual(values = pal.celltype) +
  ggtitle('Cell Type by RNA') +
  theme_rect()


pdf(paste0('results/N21_Annotation_celltype_perperiod_metavisu/', projname, '_ClusterOnPeak_celltype_metavisu.pdf'), width = 3.5*2, height = 3.5)
grid.arrange(g1,g2, ncol = 2)
dev.off()


name.ls <- c('Sample',  'Cluster by ATAC', 'Cell Type by ATAC', 'Cell Type by RNA')
meta.ls <- c('Sample',  'Cluster_HarmonyPeak_res.0.4', 'celltype.atac', 'celltype.rna')
gp.ls <- 1:4 %>% map(~{
  if(.x == 1){
    g <- DimPlot(sce, group.by = meta.ls[.x],  raster = F, label = F, reduction = 'umap_harmnoy') + 
      ggtitle(name.ls[.x]) +
      theme_rect()
  }else{
    g <- DimPlot(sce, group.by = meta.ls[.x],  raster = F, label = T, reduction = 'umap_harmnoy') + 
      ggtitle(name.ls[.x]) +
      theme_rect()
  }
 
})


png(paste0('results/N21_Annotation_celltype_perperiod_metavisu/', projname, '_ClusterOnPeak_celltype_metavisu.png'), width = 3.5*3, height = 3.5, units = 'in', res = 300)
plot_grid(plotlist = gp.ls[1:3], align = 'hv', ncol = 3)
dev.off()

png(paste0('results/N21_Annotation_celltype_perperiod_metavisu/', projname, '_ClusterOnPeak_celltype_metavisu_v2.png'), width = 3.5*2, height = 3.5, units = 'in', res = 300)
plot_grid(plotlist = gp.ls[3:4], align = 'hv', ncol = 2)
dev.off()

