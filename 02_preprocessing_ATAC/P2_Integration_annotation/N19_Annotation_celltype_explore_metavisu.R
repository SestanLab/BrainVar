##################################################
## Project: BrainVar2 ATAC QC
## Script purpose: meta visu of cell type
## Date: 2024-Jan-15 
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
projname <- "P12-filterdoublet-lowquality_ExN_filterlowquality"
proj <- loadArchRProject(path = paste0('ArchRProj/mergebyPeriod/', projname))



## Section: add meta info from scRNA-seq
##################################################
# retrieve rna meta info
if(length(grep('P2|P3|P4|P5|P6', projname)) == 0){
  # postnatal
  meta.rna <- fread('/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/agg_files_10_2023/meta/sestan_level_2a_reparsed_meta.csv')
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




# curated cell id name format
meta.rna$cell_id_curated <- str_replace_all(meta.rna$cell_id, '_', '#')
meta.rna$cell_id_curated <- paste0(meta.rna$cell_id_curated, '-1')

length(intersect(meta.rna$cell_id_curated, getCellNames(proj)))

meta.rna.order <- meta.rna[match(rownames(proj@cellColData), meta.rna$cell_id_curated),]
rownames(meta.rna.order) <- rownames(proj@cellColData)

proj@cellColData <- DataFrame(cbind(proj@cellColData, meta.rna.order))
proj$sdf_class <- mgsub::mgsub(proj$sdf_class, pattern = c(0,1), replacement = c('Singlet', 'Doublet'))


# only update meta from RNA
vec <- proj$class_clusterpred
vec[which(proj$subclass_clusterpred %in% c( 'Astro'))] <- 'Astro'
vec[which(proj$subclass_clusterpred %in% c( 'OPC'))] <- 'OPC'
vec[which(proj$subclass_clusterpred %in% c( 'Oligo'))] <- 'Oligo'
vec[which(proj$subclass_clusterpred %in% c( 'Micro', 'Immune'))] <- 'Micro/Immune'
vec[which(proj$subclass_clusterpred %in% c( 'Endo', 'PC', 'VLMC', 'SMC', 'Vas'))] <- 'Endo/PC/VLMC'
proj$majorclass.rna <- vec



## Section: meta visu
##################################################
umap.sel = 'UMAP_harmony'
umap.sel = 'UMAP_HarmonyPeak'

# group by prenatal/postnatal and harmony/non-harmony
if(length(grep('P2|P3|P4|P5|P6', projname)) == 0){
  # postnatal and P7
  
  if(length(grep('_Harmony', umap.sel)) == 0){
    meta.ls <- c(  'log10(nFrags)', 'sdf_score', 'sdf_class', 'TSSEnrichment', 'subclass_clusterpred',  'Sample',
                   paste0('Cluster_NoHarmonyPeak_res.', seq(0.2, 0.8, 0.2)))
  }else{
    meta.ls <- c(  'log10(nFrags)', 'sdf_score', 'sdf_class', 'TSSEnrichment', 'subclass_clusterpred',  'Sample',
                   paste0('Cluster_HarmonyPeak_res.', seq(0.2, 0.8, 0.2)))
  }
  
}else{
  # fetal
  if(length(grep('_Harmony', umap.sel)) == 0){
    meta.ls <- c(  'log10(nFrags)', 'sdf_score', 'sdf_class', 'TSSEnrichment',   'Sample',
                   paste0('Cluster_NoHarmonyPeak_res.', seq(0.2, 1, 0.2)))
  }else{
    meta.ls <- c(  'log10(nFrags)', 'sdf_score', 'sdf_class', 'TSSEnrichment',   'Sample',
                   paste0('Cluster_HarmonyPeak_res.', seq(0.2, 1, 0.2)))
  }
 
}



plotMeta <- function(meta.sel){
  if (meta.sel == 'sdf_score') {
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
  } else if(meta.sel %in% c('sdf_class', 'class_clusterpred')){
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
  if (meta.sel == 'sdf_score') {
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
  } else if(meta.sel %in% c('sdf_class', 'class_clusterpred')){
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

pdf(paste0('results/N19_Annotation_explore_celltype_perperiod_metavisu/',projname ,'_ClusterOnPeak_harmony_metavisu.pdf'), width = 4, height = 4)
map(meta.ls, plotMeta)
map(meta.ls, plotMetaNolegend)
dev.off()


# combined figures in one plot
png(paste0('results/N19_Annotation_explore_celltype_perperiod_metavisu/', projname ,'_ClusterOnPeak_harmony_metavisu_combined.png'), width = 3.5*5, height = 3.5*2,
    units = 'in', res = 300)
gp.ls <- map(meta.ls, plotMetaNolegend)
grid.arrange(grobs = gp.ls, ncol = 5)
dev.off()



# combined selected figures in one plot
png(paste0('results/N19_Annotation_celltype_perperiod_metavisu/', projname ,'_ClusterOnPeak_harmony_metavisu_combined_v2.png'), width = 3.5*3, height = 3.5,
    units = 'in', res = 300)
gp.ls <- meta.ls[c(6,5,7)] %>% map(~{
  plotEmbedding(ArchRProj = proj,
                colorBy = "cellColData",
                name = .x, 
                size = 0.01, 
                embedding = umap.sel,
                rastr = TRUE, baseSize = 0) + 
    
    ggtitle(str_replace_all(.x, 'TileLSI_', '')) +
    theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"), legend.position = 'none') 
})
dev.off()



# violin plot, QC per cluster
if(length(grep('harmony', umap.sel)) == 0){
  meta.ls <- paste0('Cluster_TileLSI_res.', seq(0.2, 1, 0.2))
  
}else{
  meta.ls <- paste0('Cluster_TileLSI_harmony_res.', seq(0.2, 1, 0.2))
  
}

visuQC <- function(meta.sel){
  g3 <- plotEmbedding(ArchRProj = proj, colorBy = "cellColData", name = meta.sel, embedding = umap.sel)   + ggtitle(projname) 
  g4 <- plotGroups(ArchRProj = proj, groupBy = meta.sel, colorBy = "cellColData", name = 'log10(nFrags)', plotAs = 'violin')
  g5 <- plotGroups(ArchRProj = proj, groupBy = meta.sel, colorBy = "cellColData", name = 'TSSEnrichment', plotAs = 'violin')
  
  grid.arrange(g3,g4,g5, ncol=3)
}
visuQC2 <- function(meta.sel){
  g3 <- plotEmbedding(ArchRProj = proj, colorBy = "cellColData", name = meta.sel, embedding = umap.sel)   + ggtitle(projname)  + 
    
    
    NoLegend()
  g4 <- plotGroups(ArchRProj = proj, groupBy = meta.sel, colorBy = "cellColData", name = 'log10(nFrags)', plotAs = 'violin')
  g5 <- plotGroups(ArchRProj = proj, groupBy = meta.sel, colorBy = "cellColData", name = 'TSSEnrichment', plotAs = 'violin')
  
  grid.arrange(g3,g4,g5, ncol=3)
}

pdf(file = paste0('results/N19_Annotation_celltype_perperiod_metavisu/', projname , '_harmony_log10nFrag-TSSenrichment_percluster_violin.pdf'), width = 3.5*3, height = 3.5)
map(meta.ls, visuQC2)
map(meta.ls, visuQC)
dev.off()




