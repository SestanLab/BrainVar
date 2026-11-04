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





## Section: load proj
##################################################
period = 'P8'
proj.ls <- list.dirs(path = paste0('ArchRProj/perlib/', period), recursive = F)

# postnatal
getGEX <- function(inputfile){
  sampleid <- basename(inputfile)
  proj <- loadArchRProject(inputfile)
  #proj <- addImputeWeights(proj)
  
  
  # some libraries do not exist in snRNA meta info
  if(sampleid %ni% c('H456DFCm','H480DFCm', 'H482DFCm', 'H472DFCm', 'H818DFCm', '00377N')){
    ## Section: add meta info from scRNA-seq
    ##################################################
    # retrieve rna meta info
    meta.rna <- fread('/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/agg_files_10_2023/meta/sestan_level_0_cell_meta.csv')
    meta.rna <- meta.rna[which(meta.rna$library == sampleid), c('cell_id', 'sdf_score', 'sdf_class', 
                                                                'class_clusterpred',
                                                                'subclass_clusterpred', 'library')]
    
    # curated cell id name format
    meta.rna$cell_id_curated <- str_replace_all(meta.rna$cell_id, '_', '#')
    meta.rna$cell_id_curated <- paste0(meta.rna$cell_id_curated, '-1')
    
    length(intersect(meta.rna$cell_id_curated, getCellNames(proj)))
    
    meta.rna.order <- meta.rna[match(rownames(proj@cellColData), meta.rna$cell_id_curated),]
    rownames(meta.rna.order) <- rownames(proj@cellColData)
    
    proj@cellColData <- DataFrame(cbind(proj@cellColData, meta.rna.order))
    proj$sdf_class <- mgsub::mgsub(proj$sdf_class, pattern = c(0,1), replacement = c('Singlet', 'Doublet'))
    
    
    g0 = plotEmbedding(ArchRProj = proj,
                       colorBy = "cellColData",
                       name = 'class_clusterpred', 
                       size = 0.01, 
                       pal = c('Singlet' = 'gray', 'Doublet' = 'red', 'NA' = 'lightgray',
                               'ExN' = prettyrainbow[7], 'Glia' = prettyrainbow[4], 'NA' = 'gray',
                               'InN' = prettyrainbow[2], 'NNC' = prettyrainbow[1]), 
                       rastr = FALSE) + 
      
      ggtitle('Cluster by RNA') +
      guides(color = guide_legend( 
        override.aes=list(shape = 15, size =3))) +
      theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"))
  }
  
  
  
  ## Section: create seurat obj based on gene score matrix
  ##################################################
  mk <- c('SATB2', 'GAD1', 'AQP4',  'OLIG2', 'PTPRC')
  
  
  # extract gene score matrix
  sce.h <- getSCE(proj, genesUse = mk, useMatrix = 'GeneScoreMatrix')
  sce.h <- ScaleData(sce.h)
  
  # add embedding
  emb.mat <- as.matrix(getEmbedding(proj))
  rownames(emb.mat) <- mgsub::mgsub(rownames(emb.mat), c('#', '-'), c('.', '.'))
  if(length(grep('^X', rownames(sce.h@meta.data)[1])) == 1){
    rownames(emb.mat) <- paste0('X', rownames(emb.mat))
  }
  sce.h[['umap']] <- CreateDimReducObject(embeddings = emb.mat, key = 'UMAP_')
  
  
  
  
  ## Section: gene score visu check per specie
  ##################################################
  #pal.ATAC <- rev(paletteer_c("grDevices::Blues 3", 10))
  #pal.ATAC <- rev(paletteer_c("grDevices::Greens 3", 10))
  #pal.ATAC <- rev(paletteer_c("grDevices::Purples 3", 10))
  pal.ATAC <- rev(paletteer_c("grDevices::Reds 3", 10))
  
  pal.ATAC[1] <- "#e0ecf4"
  #show_col(pal.ATAC)
  
  baseSize = 12
  p.ls1 <- mk %>% map(~{
     FeaturePlot(sce.h, features = .x, pt.size = 0.01) +
      scale_colour_gradientn(colours = pal.ATAC) +
      theme(
        aspect.ratio = 1,
        text = element_text(size = baseSize),
        panel.border = element_rect(fill = NA, color = 'black'),
        axis.line = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5, size = baseSize)
      )
  })
  
  
  if(sampleid %ni% c('H456DFCm','H480DFCm', 'H482DFCm', 'H472DFCm', 'H818DFCm', '00377N')){
    pdf(file = paste0('results/N8_QC_explore_QC_perlib/', period,'/', period, '_', sampleid, '_MarkerGene_ImputatedGeneScore_umap.pdf'), width = 3.5*3, height = 3.5*2)
    grid.arrange(g0, p.ls1[[1]], p.ls1[[2]], p.ls1[[3]], p.ls1[[4]], p.ls1[[5]], ncol = 3)
    dev.off()
  }else {
    pdf(file = paste0('results/N8_QC_explore_QC_perlib/', period,'/',period, '_', sampleid, '_MarkerGene_ImputatedGeneScore_umap.pdf'), width = 3.5*3, height = 3.5*2)
    grid.arrange(grobs = p.ls1, ncol = 3)
    dev.off()
  }
  
  

}

# prenatal
getGEX.fetal <- function(inputfile){
  sampleid <- basename(inputfile)
  proj <- loadArchRProject(inputfile)
  proj <- addImputeWeights(proj)
  
  
  ## Section: create seurat obj based on gene score matrix
  ##################################################
  mk <- c('PAX6', 'SATB2', 'NEUROD2', 'GAD1', 'OLIG1')
  
  
  # extract gene score matrix
  sce.h <- getSCE(proj, genesUse = mk, useMatrix = 'GeneScoreMatrix')
  sce.h <- ScaleData(sce.h)
  
  # add embedding
  emb.mat <- as.matrix(getEmbedding(proj))
  rownames(emb.mat) <- mgsub::mgsub(rownames(emb.mat), c('#', '-'), c('.', '.'))
  if(length(grep('^X', rownames(sce.h@meta.data)[1])) == 1){
    rownames(emb.mat) <- paste0('X', rownames(emb.mat))
  }
  sce.h[['umap']] <- CreateDimReducObject(embeddings = emb.mat, key = 'UMAP_')
  
  
  ## Section: clustering
  ##################################################
  g0 = plotEmbedding(ArchRProj = proj,
                     colorBy = "cellColData",
                     name = 'Cluster_TileLSI_res.0.2', 
                     size = 0.01, 
                     rastr = FALSE) + 
    
    ggtitle('Cluster res.0.2') +
    guides(color = guide_legend( 
      override.aes=list(shape = 15, size =3))) +
    theme(legend.position = 'none')

  
  ## Section: gene score visu check per specie
  ##################################################
  #pal.ATAC <- rev(paletteer_c("grDevices::Blues 3", 10))
  #pal.ATAC <- rev(paletteer_c("grDevices::Greens 3", 10))
  #pal.ATAC <- rev(paletteer_c("grDevices::Purples 3", 10))
  pal.ATAC <- rev(paletteer_c("grDevices::Reds 3", 10))
  
  pal.ATAC[1] <- "#e0ecf4"
  #show_col(pal.ATAC)
  
  baseSize = 12
  p.ls1 <- mk %>% map(~{
    FeaturePlot(sce.h, features = .x, pt.size = 0.01) +
      scale_colour_gradientn(colours = pal.ATAC) +
      theme(
        aspect.ratio = 1,
        text = element_text(size = baseSize),
        panel.border = element_rect(fill = NA, color = 'black'),
        axis.line = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5, size = baseSize)
      )
  })
  
  

    pdf(file = paste0('results/N8_QC_explore_QC_perlib/',period,'/', period, '_', sampleid, '_MarkerGene_ImputatedGeneScore_umap_V2.pdf'), width = 3.5*3, height = 3.5*2)
    grid.arrange(g0, p.ls1[[1]], p.ls1[[2]], p.ls1[[3]], p.ls1[[4]], p.ls1[[5]], ncol = 3)
    dev.off()

  
  
  
}


map(proj.ls[8], getGEX)

