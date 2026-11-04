##################################################
## Project: figure 2 progenitor
## Script purpose: check pre-opc gene expression
## Date: 2022-10-17
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
.libPaths(c("/gpfs/gibbs/project/sestan/yl2699/R/4.3", .libPaths()))
setwd("/gpfs/gibbs/pi/sestan/yl2699/BrainVar2-ATAC")

library(Seurat)
library(tidyverse)
library(ArchR)
library(paletteer)
library(parallel)

source('../Functions/ArchR/ArchR_Function_Extract_SCE.R')

# theme
load('../Functions/Seuart/Theme_param_220916.RData')
load('../Functions/Seuart/prettyrainbow-colpalette.RData')


addArchRThreads(20)





## Section: load data
##################################################
#projname <- "P15_R2_filterdoublet-lowquality"
projname <- "P8_R1_filterdoublet"
#projname <- 'P8_R0'
proj <- loadArchRProject(path = paste0('ArchRProj/mergebyPeriod/P8/', projname))



## Section: add meta info from scRNA-seq
##################################################
premeta <- function(){
  # retrieve rna meta info
  if(length(grep('P4|P5|P6|P2|P3', projname)) == 0){
    meta.rna <- fread('/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/agg_files_10_2023/meta/sestan_level_0_cell_meta.csv')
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
  
}

meta.rna <- readRDS('~/ycga_work/BrainVar2-ATAC/data/RNA_P3-P15_mnn_meta_D240515.rds')

meta.rna$sdf_score <- ifelse(meta.rna$period <7, meta.rna$prenatal_sdf_score, meta.rna$postnatal_sdf_score)
meta.rna$sdf_class <- ifelse(meta.rna$period <7, meta.rna$prenatal_sdf_class, meta.rna$postnatal_sdf_class)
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

# keep barcodes detected by atac
meta.rna.order <- meta.rna[match(rownames(proj@cellColData), meta.rna$cell_id_curated),]
rownames(meta.rna.order) <- rownames(proj@cellColData)

# add rna meta to archr proj
proj@cellColData <- DataFrame(cbind(proj@cellColData, meta.rna.order))
proj$rna_sdf_class <- mgsub::mgsub(proj$rna_sdf_class, pattern = c(0,1), replacement = c('Singlet', 'Doublet'))

# curated non-overlapping cells
proj$rna_celltype_v1[which(is.na(proj$rna_celltype_v1))] <- 'None'
proj$rna_majorclass_v1[which(is.na(proj$rna_majorclass_v1))] <- 'None'
proj$rna_sdf_class[which(is.na(proj$rna_sdf_class))] <- 'None'



## Section: create seurat obj based on gene score matrix
##################################################
mk <- c('SOX9', 'PAX6', 'VIM', 'EOMES', 
        'NEUROD2', 'NEUROD6', 'SATB2', 'BCL11B', 'FOXP2',
        'GAD1','DLX2', 'GAD2',
        'AQP4',  'OLIG2', 'PTPRC', 'CLDN5')


# extract gene score matrix
sce.h <- getSCE(proj, genesUse = mk, useMatrix = 'GeneScoreMatrix')
sce.h <- ScaleData(sce.h)

# add embedding
emb.mat <- as.matrix(getEmbedding(proj))
rownames(emb.mat) <- rownames(sce.h@meta.data)

sce.h[['umap']] <- CreateDimReducObject(embeddings = emb.mat, key = 'UMAP_')
meta.df <- data.frame(proj@cellColData)
rownames(meta.df) <- rownames(sce.h@meta.data)
sce.h <- AddMetaData(sce.h, meta.df)




## Section: gene score visu check per specie
##################################################
#pal.ATAC <- rev(paletteer_c("grDevices::Blues 3", 10))
#pal.ATAC <- rev(paletteer_c("grDevices::Greens 3", 10))
#pal.ATAC <- rev(paletteer_c("grDevices::Purples 3", 10))
pal.ATAC <- rev(paletteer_c("grDevices::Reds 3", 10))

pal.ATAC[1] <- "#e0ecf4"
#show_col(pal.ATAC)

baseSize = 12


# for all genes
pdf(file = paste0('results/N12_QC_explore_QC_perperiod_GEX/', projname, '_MarkerGene_ImputatedGeneScore_umap.pdf'),
    width = 3.5 ,
    height = 3.5
)
mk %>% map(~{
  FeaturePlot(sce.h, features = .x, slot = 'data', raster = F) +
    scale_colour_gradientn(colours = pal.ATAC) +
    theme(
      aspect.ratio = 1,
      text = element_text(size = baseSize),
      panel.border = element_rect(fill = NA, color = 'black'),
      axis.line = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      plot.title = element_text(hjust = 0.5, size = baseSize)
    ) +
    theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"))
})

dev.off()


# for selected gene
mk.sel <- c('VIM', 'EOMES', 'NEUROD6', 'SATB2', 'BCL11B', 'GAD1')
#mk.sel <- c('SATB2', 'GAD2', 'AQP4','OLIG2','PTPRC', 'CLDN5' )
p.ls1 <- mk.sel %>% map(~{
  FeaturePlot(sce.h, features = .x, slot = 'data', raster = F) +
    scale_colour_gradientn(colours = pal.ATAC) +
    theme(
      aspect.ratio = 1,
      text = element_text(size = baseSize),
      panel.border = element_rect(fill = NA, color = 'black'),
      axis.line = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      plot.title = element_text(hjust = 0.5, size = baseSize)
    ) +
    theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"))
})




g0 = plotEmbedding(ArchRProj = proj,
                     colorBy = "cellColData",
                     name = 'rna_majorclass_v1', 
                     size = 0.01, 
                   #  pal = c('Singlet' = 'gray', 'Doublet' = 'red', 'NA' = 'lightgray',
                    #         'ExN' = prettyrainbow[7], 'Glia' = prettyrainbow[4], 'NA' = 'gray',
                    #         'InN' = prettyrainbow[2], 'NNC' = prettyrainbow[1]), 
                     rastr = TRUE) + 
    
    ggtitle('Cluster by RNA') +
    guides(color = guide_legend( 
      override.aes=list(shape = 15, size =3))) +
    theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"))



pdf(file = paste0('results/N12_QC_explore_QC_perperiod_GEX/', projname, '_MarkerGene_ImputatedGeneScore_umap_combined.pdf'),
  width = 3.5 * 3,
  height = 3.5 * 2
)
grid.arrange(g0, p.ls1[[1]], p.ls1[[2]], p.ls1[[3]], p.ls1[[4]], p.ls1[[5]], ncol = 3)
dev.off()


# combined into one plot
png(file = paste0('results/N12_QC_explore_QC_perperiod_GEX/', projname, '_MarkerGene_ImputatedGeneScore_umap_combined.png'),
    width = 3.5 * 3,
    height = 3.5 * 2, units = 'in', res = 300
)
grid.arrange(g0, p.ls1[[1]], p.ls1[[2]], p.ls1[[3]], p.ls1[[4]], p.ls1[[5]], ncol = 3)
dev.off()



## only gene score umap
png(file = paste0('results/N12_QC_explore_QC_perperiod_GEX/', projname, '_MarkerGene_ImputatedGeneScore_umap_combined_onlyGeneScaled.png'),
    width = 3.5 * 3,
    height = 3.5 * 2, units = 'in', res = 300
)

grid.arrange(grobs = p.ls1, ncol = 3)

dev.off()

