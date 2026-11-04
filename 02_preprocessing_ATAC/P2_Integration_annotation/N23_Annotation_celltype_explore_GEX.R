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
projname <- "P12-filterdoublet-lowquality_ExN_filterlowquality"
proj <- loadArchRProject(path = paste0('ArchRProj/mergebyPeriod/', projname))




## Section: create seurat obj based on gene score matrix
##################################################
mk <- c('SLC17A1', 'SATB2', 'CUX2', 'PCDH8', 'RORB', 'OPRK1', 'THEMIS', 'SMYD1', 
        'NR4A2', 'RGS6','POU3F1', 'SCN4B', 'FEZF2', 'BCL11B', 'HTR2C', 'SYT6', 'CTGF', 'NRF4A2')


# extract gene score matrix
sce.h <- getSCE(proj, genesUse = mk, useMatrix = 'GeneScoreMatrix')
sce.h <- ScaleData(sce.h)


# add embedding
emb.mat <- as.matrix(getEmbedding(proj, embedding = 'UMAP_HarmonyPeak'))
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
pdf(file = paste0('results/N23_Annotation_celltype_explore_GEX//', projname, '_MarkerGene_ImputatedGeneScore_UMAP_HarmonyPeak.pdf'),
    width = 3.5 ,
    height = 3.5
)
intersect(mk, rownames(sce.h[['RNA']])) %>% map(~{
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
mk.sel <- c('CUX2','RORB','OPRK1', 'FEZF2','POU3F1','HTR2C',  'SYT6', 'NR4A2' )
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
      axis.title = element_blank(),
      plot.title = element_text(hjust = 0.5, size = baseSize),
      legend.position = 'none'
    ) +
    theme(plot.margin = unit(c(0,0,0,0), "cm"))
})








## only gene score umap
png(file = paste0('results/N23_Annotation_celltype_explore_GEX/', projname, '_MarkerGene_ImputatedGeneScore_UMAP_HarmonyPeak_combined.png'),
    width = 3.5 * 4,
    height = 3.5 * 2, units = 'in', res = 300
)

plot_grid(plotlist = p.ls1, align = 'hv', ncol = 4)

dev.off()




## Section: track visu
##################################################
source('../Functions/ArchR/peak2genelink.R')
source('../Functions/ArchR/plotbrowsertrack.R')

select.celltype.level = celltype.level

outdir <- 'results/N23_Annotation_celltype_explore_GEX/'
sample <- projname

mk.sel %>% map(~{
  groupBy <- "celltype.atac"
  geneSymbol <- .x
  upstream <- 50000
  downstream <- 50000
  ymax <- 0.2
  
  p <- plotBrowserTrack_modifyStyle(
    ArchRProj = proj,
    normMethod = 'ReadsInTSS',
    groupBy = groupBy,
    geneSymbol = geneSymbol,
    tileSize = 250,
    upstream = upstream,
    downstream = downstream,
    useGroups = select.celltype.level,
    plotSummary = c("bulkTrack",  "geneTrack"),
    sizes = c(7, 1),
    
    # bulktracks 
    ylim = c(0,1),
    ylim.bar = c(0, ymax),
    pal = pal.celltype,
    remove.strip = TRUE,
    
    # looptracks
    #loop = getPeak2GeneLinks(proj.r, resolution = 1000, corCutOff = 0.5),
    # loop tracks correlaiton color
    colmax = 1, 
    colmin = 0.4,
    legend = FALSE,
    
    # feature tracks
    features = NULL,
    
    # remove label
    facetbaseSize = 0,
    baseSize = 0,
    tickWidth = 0, 
    
    # gene tracks
    #gtf = human_anno,
    plot = TRUE
  )
  
  p2 <- plotBrowserTrack_modifyStyle(
    ArchRProj = proj,
    normMethod = 'ReadsInTSS',
    groupBy = groupBy,
    geneSymbol = geneSymbol,
    tileSize = 250,
    upstream = upstream,
    downstream = downstream,
    useGroups = select.celltype.level,
    plotSummary = c("bulkTrack",  "geneTrack"),
    sizes = c(7, 1),
    
    # bulktracks 
    ylim = c(0,1),
    ylim.bar = c(0, ymax),
    pal = pal.celltype,
    remove.strip = TRUE,
    
    # looptracks
    #loop = getPeak2GeneLinks(proj.r, resolution = 1000, corCutOff = 0.5),
    # loop tracks correlaiton color
    colmax = 1, 
    colmin = 0.4,
    legend = FALSE,
    
    # feature tracks
    features = NULL,
    
    # remove label
    facetbaseSize = 5,
    baseSize = 5,
    tickWidth = 0, 
    
    # gene tracks
    #gtf = human_anno,
    plot = TRUE
  )
  
  
  
  # custom track
  pdf(paste0(outdir, sample, '_', geneSymbol, '_celltype_normbyReadsInPeaks_tilesize250bp_ext50kb.pdf'), width = 3.5, height = 3)
  
  grid.newpage()
  grid.draw(p[[1]])
  grid.newpage()
  grid.draw(p2[[1]])
  
  dev.off()
  
})


