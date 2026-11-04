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


# format
library(data.table)
library(tidyverse)

load('../Functions/Seuart/prettyrainbow-colpalette.RData')

## Section: load data
##################################################
#projname <- "P12-filterdoublet-lowquality"
#projname <- 'P15_R2_filterdoublet-lowquality'
projname <- 'P5_R0'
#projname <- 'P14_R2_filterdoublet-lowquality'
proj <- loadArchRProject(path = paste0('ArchRProj/mergebyPeriod/P5/', projname))


## Section: add meta info from scRNA-seq
##################################################
premeta <- function(){
  # retrieve rna meta info
  if(length(grep('P2|P3|P4|P5|P6', projname)) == 0){
    # postnatal
    meta.rna <- fread('/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/agg_files_10_2023/meta/sestan_level_0_cell_meta.csv')
    meta.rna <- meta.rna[, c(
      'cell_id',
      'sdf_score',
      'sdf_class',
      'class_clusterpred',
      'subclass_clusterpred',
      'library'
    )]
  }else{
    # prenatal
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



## Section: meta visu
##################################################

  # fetal
  meta.ls <- c(  'log10(nFrags)', 'rna_sdf_score', 'rna_sdf_class', 'TSSEnrichment',  'rna_majorclass_v1',  'Sample',
                 paste0('Cluster_TileLSI_res.', seq(0.2, 1, 0.2)))


#meta.ls <- c( 'log10(nFrags)', 'sdf_class',  'class_clusterpred')


umap.sel = 'UMAP'
plotMeta <- function(meta.sel){
  if (meta.sel %in% c('rna_sdf_score', 'rna_sdf_class')) {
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
  } else if(meta.sel %in% c( 'class_clusterpred')){
    plotEmbedding(ArchRProj = proj,
                  colorBy = "cellColData",
                  name = meta.sel, 
                  size = 0.01, 
                  embedding = umap.sel,
                  pal = c('Singlet' = 'gray', 'Doublet' = 'red', 'NA' = 'lightgray',
                          'ExN' = prettyrainbow[7], 'Glia' = prettyrainbow[4], 'NA' = 'gray',
                          'InN' = prettyrainbow[2], 'NNC' = prettyrainbow[1]), 
                  rastr = TRUE) + 
      
      ggtitle(str_replace_all(meta.sel, 'TileLSI_', '')) +
      guides(color = guide_legend( 
        override.aes=list(shape = 15, size =3))) +
      theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"))
    
  } else{
    plotEmbedding(ArchRProj = proj,
                  colorBy = "cellColData",
                  name = meta.sel, 
                  size = 0.01, 
                  embedding = umap.sel,
                  rastr = TRUE) + 
      
      ggtitle(str_replace_all(meta.sel, 'TileLSI_', '')) +
      theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"))
    
  }
}
 
plotMetaNolegend <- function(meta.sel){
  if (meta.sel %in% c( 'rna_sdf_score', 'rna_sdf_class')) {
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
  } else if(meta.sel %in% c( 'class_clusterpred')){
    plotEmbedding(ArchRProj = proj,
                  colorBy = "cellColData",
                  name = meta.sel, 
                  size = 0.01, 
                  pal = c('Singlet' = 'gray', 'Doublet' = 'red', 'NA' = 'lightgray',
                          'ExN' = prettyrainbow[7], 'Glia' = prettyrainbow[4], 'NA' = 'gray',
                          'InN' = prettyrainbow[2], 'NNC' = prettyrainbow[1]), 
                  embedding = umap.sel,
                  rastr = TRUE) + 
      
      ggtitle(str_replace_all(meta.sel, 'TileLSI_', '')) +
      guides(color = guide_legend( 
        override.aes=list(shape = 15, size =3))) +
      theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"), legend.position = 'none') 
    
  } else{
    plotEmbedding(ArchRProj = proj,
                  colorBy = "cellColData",
                  name = meta.sel, 
                  size = 0.01, 
                  embedding = umap.sel,
                  rastr = TRUE) + 
      
      ggtitle(str_replace_all(meta.sel, 'TileLSI_', '')) +
      theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"), legend.position = 'none') 
    
    
  }
  
}



# combined figures in one plot
png(paste0('results/N11_QC_explore_QC_perperiod_metavisu/', projname ,'_metavisu_combined.png'), width = 4.5*5, height = 4.5*2,
    units = 'in', res = 300)
#gp.ls <- map(meta.ls, plotMeta)
#grid.arrange(grobs = gp.ls, ncol = 3)
gp.ls <- map(meta.ls, plotMetaNolegend)
grid.arrange(grobs = gp.ls, ncol = 5)
dev.off()


pdf(paste0('results/N11_QC_explore_QC_perperiod_metavisu/',projname ,'_metavisu.pdf'), width = 5, height = 5)
map(meta.ls, plotMeta)
#map(meta.ls, plotMetaNolegend)
dev.off()





# violin plot, QC per cluster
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

pdf(file = paste0('results/N11_QC_explore_QC_perperiod_metavisu/', projname , '_log10nFrag-TSSenrichment_percluster_violin.pdf'), width = 3.5*3, height = 3.5)
map(meta.ls, visuQC2)
map(meta.ls, visuQC)
dev.off()



