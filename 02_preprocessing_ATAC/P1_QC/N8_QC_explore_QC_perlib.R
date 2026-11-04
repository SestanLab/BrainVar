##################################################
## Project: BrainVar2 scATAC --QC
## Script purpose: exploration QC per library 
## Date: 2023-Nov-25 
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
.libPaths(c("/gpfs/gibbs/project/sestan/yl2699/R/4.3", .libPaths()))
setwd("/gpfs/gibbs/pi/sestan/yl2699/BrainVar2-ATAC")

# data
library(ArchR)
library(Seurat)


# format
library(data.table)
library(tidyverse)

load('../Functions/Seuart/prettyrainbow-colpalette.RData')
addArchRThreads(4)

## Section: load proj
##################################################
period <- 'P8'
proj.ls <- list.dirs(path = paste0('ArchRProj/perlib/', period), recursive = F)


# postnatal
QC <- function(inputfile){
  sampleid <- basename(inputfile)
  
  proj <- loadArchRProject(inputfile)
  #proj <- addImputeWeights(proj)
  
  # using less ndims to make the embedding compact
  #proj %<>% addUMAP(
  #  ArchRProj = .,
  #  reducedDims = "IterativeLSI", 
  #  name = 'UMAP',
  #  nNeighbors = 30, 
  #  force = TRUE, 
  #  dimsToUse = 2:20
  #)
  
  #proj <- saveArchRProject(proj)
  
  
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
  
  
  ## Section: meta visu
  ##################################################
  # umap, meta info
  meta.ls <- c(  'log10(nFrags)', 'sdf_score', 'sdf_class', 'TSSEnrichment', 'class_clusterpred',
                 paste0('Cluster_TileLSI_res.', seq(0.1, 0.5, 0.1)))
  
  gp.ls <- map(meta.ls, ~ {
    if (.x == 'sdf_score') {
      plotEmbedding(
        ArchRProj = proj,
        colorBy = "cellColData",
        name = .x,
        quantCut = NULL,
        size = 0.01, 
        rastr = FALSE
      ) + ggtitle(.x) +
        theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"))
    } else if(.x %in% c('sdf_class', 'class_clusterpred')){
      plotEmbedding(ArchRProj = proj,
                    colorBy = "cellColData",
                    name = .x, 
                    size = 0.01, 
                    pal = c('Singlet' = 'gray', 'Doublet' = 'red', 'NA' = 'lightgray',
                            'ExN' = prettyrainbow[7], 'Glia' = prettyrainbow[4], 'NA' = 'gray',
                            'InN' = prettyrainbow[2], 'NNC' = prettyrainbow[1]), 
                    rastr = FALSE) + 
        
        ggtitle(str_replace_all(.x, 'TileLSI_', '')) +
        guides(color = guide_legend( 
          override.aes=list(shape = 15, size =3))) +
        theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"))
      
    } else{
      plotEmbedding(ArchRProj = proj,
                    colorBy = "cellColData",
                    name = .x, 
                    size = 0.01, 
                    rastr = FALSE) + 
        
        ggtitle(str_replace_all(.x, 'TileLSI_', '')) +
        theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"))
      
    }
    
  }) 
  gp.ls2 <- map(meta.ls, ~ {
    if (.x == 'sdf_score') {
      plotEmbedding(
        ArchRProj = proj,
        colorBy = "cellColData",
        name = .x,
        quantCut = NULL,
        size = 0.01, 
        rastr = FALSE
      ) + ggtitle(.x) +
        theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"), legend.position = 'none') 
    } else if(.x %in% c('sdf_class', 'class_clusterpred')){
      plotEmbedding(ArchRProj = proj,
                    colorBy = "cellColData",
                    name = .x, 
                    size = 0.01, 
                    pal = c('Singlet' = 'gray', 'Doublet' = 'red', 'NA' = 'lightgray',
                            'ExN' = prettyrainbow[7], 'Glia' = prettyrainbow[4], 'NA' = 'gray',
                            'InN' = prettyrainbow[2], 'NNC' = prettyrainbow[1]), 
                    rastr = FALSE) + 
        
        ggtitle(str_replace_all(.x, 'TileLSI_', '')) +
        guides(color = guide_legend( 
          override.aes=list(shape = 15, size =3))) +
        theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"), legend.position = 'none') 
      
    } else{
      plotEmbedding(ArchRProj = proj,
                    colorBy = "cellColData",
                    name = .x, 
                    size = 0.01, 
                    rastr = FALSE) + 
        
        ggtitle(str_replace_all(.x, 'TileLSI_', '')) +
        theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"), legend.position = 'none') 
      
      
    }
    
  }) 
  
  pdf(file = paste0('results/N8_QC_explore_QC_perlib/', period,'/', period, '_', sampleid, '_Metainfo_umap.pdf'), width = 4*5, height = 4*2)
  #do.call(cowplot::plot_grid, c(list(ncol = 5),gp.ls))
  grid.arrange(grobs = gp.ls, ncol = 5)
  grid.arrange(grobs = gp.ls2, ncol = 5)
  dev.off()
  
  
  # violin plot, QC per cluster
  meta.ls <- paste0('Cluster_TileLSI_res.', seq(0.1, 0.5, 0.1))
  
  visuQC <- function(meta.sel){
    g3 <- plotEmbedding(ArchRProj = proj, colorBy = "cellColData", name = meta.sel)   + ggtitle(sampleid) 
    g4 <- plotGroups(ArchRProj = proj, groupBy = meta.sel, colorBy = "cellColData", name = 'log10(nFrags)', plotAs = 'violin')
    g5 <- plotGroups(ArchRProj = proj, groupBy = meta.sel, colorBy = "cellColData", name = 'TSSEnrichment', plotAs = 'violin')
    
    grid.arrange(g3,g4,g5, ncol=3)
  }
  visuQC2 <- function(meta.sel){
    g3 <- plotEmbedding(ArchRProj = proj, colorBy = "cellColData", name = meta.sel)   + ggtitle(sampleid)  + NoLegend()
    g4 <- plotGroups(ArchRProj = proj, groupBy = meta.sel, colorBy = "cellColData", name = 'log10(nFrags)', plotAs = 'violin')
    g5 <- plotGroups(ArchRProj = proj, groupBy = meta.sel, colorBy = "cellColData", name = 'TSSEnrichment', plotAs = 'violin')
    
    grid.arrange(g3,g4,g5, ncol=3)
  }
  
  pdf(file = paste0('results/N8_QC_explore_QC_perlib/', period,'/', period,'_', sampleid, '_log10nFrag-TSSenrichment_percluster_violin.pdf'), width = 3.5*3, height = 3.5)
  map(meta.ls, visuQC2)
  map(meta.ls, visuQC)
  dev.off()
  
  

   
  
  
}

# prenatal
QC.fetal <- function(inputfile){
  sampleid <- basename(inputfile)
  
  proj <- loadArchRProject(inputfile)

  ## Section: meta visu
  ##################################################
  # umap, meta info
  meta.ls <- c(  'log10(nFrags)',  'TSSEnrichment', 
                 paste0('Cluster_TileLSI_res.', seq(0.1, 0.5, 0.1)))
  
  gp.ls <- map(meta.ls, ~ {
    
      plotEmbedding(ArchRProj = proj,
                    colorBy = "cellColData",
                    name = .x, 
                    size = 0.01, 
                    rastr = FALSE) + 
        
        ggtitle(str_replace_all(.x, 'TileLSI_', '')) +
        theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"))
      

    
  }) 
  gp.ls2 <- map(meta.ls, ~ {
    
      plotEmbedding(ArchRProj = proj,
                    colorBy = "cellColData",
                    name = .x, 
                    size = 0.01, 
                    rastr = FALSE) + 
        
        ggtitle(str_replace_all(.x, 'TileLSI_', '')) +
        theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"), legend.position = 'none') 
      
      

    
  }) 
  
  pdf(file = paste0('results/N8_QC_explore_QC_perlib/', period,'/' ,period,'_', sampleid, '_Metainfo_umap.pdf'), width = 4*4, height = 4*2)
  grid.arrange(grobs = gp.ls, ncol = 4)
  grid.arrange(grobs = gp.ls2, ncol = 4)
  dev.off()
  
  
  # violin plot, QC per cluster
  meta.ls <- paste0('Cluster_TileLSI_res.', seq(0.1, 0.5, 0.1))
  
  visuQC <- function(meta.sel){
    g3 <- plotEmbedding(ArchRProj = proj, colorBy = "cellColData", name = meta.sel)   + ggtitle(sampleid) 
    g4 <- plotGroups(ArchRProj = proj, groupBy = meta.sel, colorBy = "cellColData", name = 'log10(nFrags)', plotAs = 'violin')
    g5 <- plotGroups(ArchRProj = proj, groupBy = meta.sel, colorBy = "cellColData", name = 'TSSEnrichment', plotAs = 'violin')
    
    grid.arrange(g3,g4,g5, ncol=3)
  }
  visuQC2 <- function(meta.sel){
    g3 <- plotEmbedding(ArchRProj = proj, colorBy = "cellColData", name = meta.sel)   + ggtitle(sampleid)  + NoLegend()
    g4 <- plotGroups(ArchRProj = proj, groupBy = meta.sel, colorBy = "cellColData", name = 'log10(nFrags)', plotAs = 'violin')
    g5 <- plotGroups(ArchRProj = proj, groupBy = meta.sel, colorBy = "cellColData", name = 'TSSEnrichment', plotAs = 'violin')
    
    grid.arrange(g3,g4,g5, ncol=3)
  }
  
  pdf(file = paste0('results/N8_QC_explore_QC_perlib/', period,'/', period,'_', sampleid, '_log10nFrag-TSSenrichment_percluster_violin.pdf'), width = 3.5*3, height = 3.5)
  map(meta.ls, visuQC2)
  map(meta.ls, visuQC)
  dev.off()
  
  
  
  
  
  
}

map(proj.ls[8], QC)


