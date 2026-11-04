##################################################
## Project: BrainVar2 ATAC
## Script purpose: check the cell type annotation consistence between atac and rna
## Date: 2024-Jan-16 
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
setwd("/gpfs/gibbs/pi/sestan/yl2699/BrainVar2-ATAC")
library(Seurat)
library(tidyverse)
library(magrittr)
library(cowplot)
library(networkD3)
library(htmlwidgets)
library(ComplexHeatmap)
library(circlize)




## Section: load data
##################################################
projname <- "P12-filterdoublet-lowquality_ExN_filterlowquality"
proj <- loadArchRProject(path = paste0('ArchRProj/mergebyPeriod/', projname))





celltype.ls <- list('ATAC' = proj$celltype.atac,
                    'RNA' = proj$celltype.rna)



# count by row
calFreq <- function(i,j){
  
  celltype1 <- celltype.ls[[i]]
  celltype2 <- celltype.ls[[j]]
  
  
  freq.mat <- celltype1 %>% map(~{
    
    celltype.h <- .x
    
    vec1 <- meta.cluster1[which(meta.celltype1 == celltype.h)]
    
    freq.vec <- celltype2 %>% map(~{
      celltype.r <- .x
      vec2 <- meta.cluster2[which(meta.celltype2 == celltype.r)]
      
      freq.1 <- table(vec1)/length(vec1)
      
      
      return(max(freq))
    })
    
    freq.vec <- unlist(freq.vec)
    return(freq.vec)
  })
  
  
  freq.mat.merge <- matrix(unlist(freq.mat), ncol = length(celltype2), byrow = T)
  
  colnames(freq.mat.merge) <- celltype2
  rownames(freq.mat.merge) <- celltype1
  
  
  return(freq.mat.merge)
}


## Section: heatmap 
##################################################
# color 

meta_data <- calFreq(2,1)
col_fun2 <- colorRamp2(breaks = c(min(meta_data),max(meta_data)),colors = c("#F1F1F1",'black'))

# annotation 

col_anno <- HeatmapAnnotation(celltype = colnames(meta_data),
                              col = list(celltype = col.pal$celltype.v2[colnames(meta_data)]),
                              which = 'column',gp = gpar(color = 'black'),
                              show_legend = FALSE, show_annotation_name = FALSE)

row_anno = rowAnnotation(celltype = rownames(meta_data), 
                         col = list(celltype= col.pal$celltype.v2[rownames(meta_data)]), 
                         show_annotation_name = F)



pdf(paste0(outprefix, 'macaque-human.pdf'), width = 6, height = 4)
Heatmap(matrix = meta_data, 
        #cluster_columns = cl, 
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        col = col_fun2,
        #  width = unit(8,'inches'),height = unit(8/22*7,'inches'),name = 'enrichment',
        top_annotation = col_anno, 
        left_annotation = row_anno,
        column_names_rot = 45) 

dev.off()
