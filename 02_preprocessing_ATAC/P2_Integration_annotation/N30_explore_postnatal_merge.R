##################################################
## Project: BrainVar2 scATAC --QC
## Script purpose: meta visu for merged by period
## Date: 2023-Nov-27 
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
setwd("/gpfs/gibbs/pi/sestan/yl2699/BrainVar2-ATAC")

# data
library(ArchR)
library(Seurat)
library(parallel)

# format
library(data.table)
library(tidyverse)

# plot
library(paletteer)



source('../Functions/ArchR/ArchR_Function_Extract_SCE.R')

# theme
load('../Functions/Seuart/Theme_param_220916.RData')
load('../Functions/Seuart/prettyrainbow-colpalette.RData')


## Section: load data
##################################################
projname <- 'P3-P15_InN_R1'
proj <- loadArchRProject(path = paste0('ArchRProj/mergealllib/InN/', projname))


## Section: add meta info from scRNA-seq
##################################################
meta.rna <- readRDS('~/ycga_work/BrainVar2-RNA/data/integrate-by-period-D240507/Int_P3-P15_mnn_meta_D240515.rds')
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

proj$period <- meta.rna$period[match(proj$Sample, meta.rna$library)]



## Section: meta visu
##################################################

meta.ls <- c( 'Sample',  'log10(nFrags)',  'TSSEnrichment', 'BlacklistRatio',
              'rna_sdf_score', 'rna_sdf_class', 'rna_celltype_v1', 'rna_majorclass_v1',
              'period',
              paste0('Cluster_TileLSI_res.', seq(0.2, 1, 0.2)))




umap.sel = 'UMAP'
plotMeta <- function(meta.sel){
  if (meta.sel %in% c('rna_sdf_score', 'DoubletScore', 'DoubletEnrichment', 'period')) {
    plotEmbedding(
      ArchRProj = proj,
      colorBy = "cellColData",
      name = meta.sel,
      quantCut = NULL,
      size = 0.01, 
      rastr = TRUE, 
      embedding = umap.sel
    ) + ggtitle(meta.sel) +
      theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"))
  }else{
    plotEmbedding(ArchRProj = proj,
                  colorBy = "cellColData",
                  name = meta.sel, 
                  size = 0.01, 
                  embedding = umap.sel,
                  rastr = TRUE) + 
      theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"))
  }
  
  
  
}

plotMetaNolegend <- function(meta.sel){
  if (meta.sel %in% c('rna_sdf_score','DoubletScore', 'DoubletEnrichment', 'period')){
    plotEmbedding(
      ArchRProj = proj,
      colorBy = "cellColData",
      name = meta.sel,
      quantCut = NULL,
      size = 0.01, 
      baseSize = 0,
      embedding = umap.sel,
      rastr = TRUE
    ) + ggtitle(meta.sel) +
      theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"), legend.position = 'none') 
  }else{
    plotEmbedding(ArchRProj = proj,
                  colorBy = "cellColData",
                  name = meta.sel, 
                  size = 0.01, 
                  embedding = umap.sel,
                  rastr = TRUE) + 
      theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"), legend.position = 'none')  
  }
  
  
  
  
  
}



# check meta 
pdf(paste0('results/N30_explore_postnatal_merge/',projname ,'_metavisu.pdf'), width = 6, height = 6)
map(meta.ls, plotMeta)
dev.off()



## Section: create seurat obj based on gene score matrix
##################################################
mk <- unique(c('SOX9', 'PAX6', 'VIM', 'EOMES', 
               'NEUROD2', 'NEUROD6', 'SATB2', 'BCL11B', 'FOXP2','FEZF2', 'NRP1', 'TLE4',
               'NR4A2', 'RORB', 'CUX2', 'HTR2C', 'SYT6',  'OPRK1','POU3F1', 
               'GAD1','GAD2','DLX2', 'VIP', 'LHX6', 'LAMP5','ADARB2', 'SST', 'PVALB',
               'AQP4', 'PDGFRA', 'OLIG2', 'MOBP', 'MBP', 'PLP1', 'PTPRC', 'C1AQC', 'P2RY12',
               'F13A1', 'COLEC12', 'SKAP1', 'CD247', 'HBA1', 'FN1',
               'CLDN5', 'FLT1', 'GRM8', 'ACTA2', 'SLC4A4', 'SLC47A1', 'COL1A2')
)

mk <- unique(c('NEUROD2', 'NEUROD6', 'SATB2', 'BCL11B', 'FOXP2','FEZF2', 'NRP1', 'TLE4',
               'NR4A2', 'RORB', 'CUX2', 'HTR2C', 'SYT6',  'OPRK1','POU3F1', 
               'GAD1','AQP4', 'PDGFRA','PTPRC', 'FN1')
)

mk <- unique(c('GAD1','GAD2','DLX2', 'VIP', 'LHX6', 'LAMP5','ADARB2', 'SST', 'PVALB', 'SATB2','AQP4', 'PDGFRA','PTPRC', 'FN1'))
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
pal.ATAC <- rev(paletteer_c("grDevices::Reds 3", 10))

pal.ATAC[1] <- "#e0ecf4"
#show_col(pal.ATAC)

baseSize = 12


# for all genes
pdf(file = paste0('results/N30_explore_postnatal_merge/', projname, '_MarkerGene_ImputatedGeneScore_umap.pdf'),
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





## Section: combined meta and marker gene expression
##################################################
# for selected gene
mk.sel <- c('SATB2', 'CUX2', 'RORB', 'OPRK1',
            'POU3F1', 'HTR2C', 'SYT6', 'NR4A2',
            'GAD2', 'LAMP5', 'VIP', 'SST', 'PVALB',
            'AQP4','OLIG2','PTPRC',  'FN1')

mk.sel <- c('AQP4', 'PDGFRA', 'OLIG2', 'MOBP', 'MBP',  'PTPRC', 'P2RY12',
            'F13A1', 'COLEC12', 'SKAP1', 'CD247', 'HBA1', 'FN1',
            'CLDN5', 'FLT1', 'GRM8', 'ACTA2', 'SLC4A4', 'SLC47A1', 'COL1A2')

mk.sel <- c('SATB2', 'BCL11B', 'FOXP2','FEZF2', 'NRP1', 'TLE4',
            'NR4A2', 'RORB', 'CUX2', 'HTR2C', 'SYT6',  'OPRK1','POU3F1')



mk.sel <- c('GAD1','GAD2','DLX2', 'VIP', 'LHX6', 'LAMP5','ADARB2', 'SST', 'PVALB')


gp.ls2 <- mk.sel %>% map(~{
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


# for selected meta
gp.ls1 <- map(meta.ls, plotMetaNolegend)

gp.ls <- append(gp.ls1, gp.ls2)


# combined figures in one plot
png(paste0('results/N30_explore_postnatal_merge/', projname ,'_metaMK_combined.png'), width = 4.5*5, height = 4.5*5,
    units = 'in', res = 300)
grid.arrange(grobs = gp.ls, ncol = 5)
dev.off()



## Section: # violin plot, QC per cluster
##################################################
meta.ls <- paste0('Cluster_TileLSI_res.', seq(0.2, 1, 0.2))
#meta.ls <- paste0('Cluster_TileLSI_harmony_res.', seq(0.2, 1, 0.2))

visuQC <- function(meta.sel){
  g3 <- plotEmbedding(ArchRProj = proj, colorBy = "cellColData", name = meta.sel, embedding = umap.sel)   + ggtitle(projname) 
  g4 <- plotGroups(ArchRProj = proj, groupBy = meta.sel, colorBy = "cellColData", name = 'log10(nFrags)', plotAs = 'violin')
  g5 <- plotGroups(ArchRProj = proj, groupBy = meta.sel, colorBy = "cellColData", name = 'TSSEnrichment', plotAs = 'violin')
  
  grid.arrange(g3,g4,g5, ncol=3)
}
visuQC2 <- function(meta.sel){
  g3 <- plotEmbedding(ArchRProj = proj, colorBy = "cellColData", name = meta.sel, embedding = umap.sel)   + ggtitle(projname)  + NoLegend()
  g4 <- plotGroups(ArchRProj = proj, groupBy = meta.sel, colorBy = "cellColData", name = 'log10(nFrags)', plotAs = 'violin')
  g5 <- plotGroups(ArchRProj = proj, groupBy = meta.sel, colorBy = "cellColData", name = 'TSSEnrichment', plotAs = 'violin')
  
  grid.arrange(g3,g4,g5, ncol=3)
}

pdf(file = paste0('results/N30_explore_postnatal_merge/', projname , '_log10nFrag-TSSenrichment_percluster_violin.pdf'), width = 3.5*3, height = 3.5)
map(meta.ls, visuQC2)
map(meta.ls, visuQC)
dev.off()










