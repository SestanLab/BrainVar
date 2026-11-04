##################################################
## Project: bv
## Script purpose: check kME per trend
## Date: September 11, 2025
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")


library(Seurat)
library(WGCNA)
library(hdWGCNA)
library(ggplot2)
library(dplyr)

library(paletteer)
library(gridExtra)
library(grid)
library(tidyverse)
library(ggrastr)
library(magrittr)
library(purrr)

source('../Functions/Seuart/Custom_theme.R')
source('../Functions/Seuart/BV_colorpalette.R')




## Section: load data
##################################################
## Section: load data
##################################################
celltype.sel <- c('L23IT', 'L4IT', 'L5IT', 'L6IT', 'L56NP', 'L6CT', 'L6b',
                  'Pvalb','Sst',  'Lamp5', 'Vip', 
                  'OPC', 'Astrocyte',  'Micro')

# gene expression matrix, library-pseudobulk
obj.ls <- celltype.sel %>% map(~{
  celltype <- .x
  combined <- readRDS(paste0('data/genemodule/lineage-seurat/', celltype, '_allperiods_pseudobulk_library_seurat_D250308.rds'))
  combined <- subset(combined, subset = library %in% c('00374N', '00389N', 'H515DFCm1','H515DFCm2',
                                                       'H463DFCm', 'H511DFCm', 'H817DFCm1', 'H470DFCm', 'H619DFCm',
                                                       'H332DFCm', 'H594DFCm'), invert = T)
  return(combined)
})
names(obj.ls) <- celltype.sel

# hubs module assignment
hub.ls <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')
deg.ls <- hub.ls %>% map(~{
  deg <- .x
  deg = split(deg$gene_name, deg$module)
  return(deg)
})
names(deg.ls) <- names(hub.ls)


# all module genes
deg.ls <- readRDS('data/genemodule/mfuzz_clustering/TemporalDEG_mfuzzclustering_geneassignment_combined_cluster10.rds')
deg.ls %<>% map(~{

  names(.x) <-  mgsub::mgsub(names(.x), 
               pattern = paste0('M',1:10), 
               replacement = paste0('T', c(8,2,4,1,7,5,6,3,9,10)))
  .x <- .x[paste0('T',1:10)]
  return(.x)
})


# assign mod colors
mod_colors <- paletteer_d("ggsci::category10_d3")[c(4,2,5,3,1,6:10)]
mod_colors <- setNames(mod_colors, paste0('T',1:10))


## Section: def visu function
##################################################

# ME: module epigene 
# MS: module score by seurat
# GEX: average gene expression

PlotExp <- function(seurat_obj, deg, mod_colors,addperiod = T, type = 'MS'){
  # Load required packages
  library(dplyr)
  
  if(type == 'MS'){
    # get the average expression for each module
    ME_matrix <- AddModuleScore(seurat_obj, features = deg, name = 'T')
    
    # Extract module eigengene (ME) matrix
    ME_matrix <- as.matrix(ME_matrix@meta.data[, grep('T', colnames(ME_matrix@meta.data))])
    
  }
  if(type == 'GEX'){
    # Extract the normalized expression matrix
    expr_matrix <- GetAssayData(seurat_obj, slot = "data")  # "data" slot for normalized values
    
    # Initialize an empty list to store the mean expression per gene set
    avg_expr_list <- lapply(names(deg), function(gene_set) {
      genes <- deg[[gene_set]]  # Extract genes in the current gene set
      genes <- genes[genes %in% rownames(expr_matrix)]  # Keep only genes present in the Seurat object
      
      if (length(genes) > 0) {
        return(Matrix::colMeans(expr_matrix[genes, , drop = FALSE]))  # Compute mean expression per cell
      } else {
        return(rep(NA, ncol(expr_matrix)))  # If no valid genes, return NA
      }
    })
    
    # Convert the list to a matrix (cells x gene sets)
    ME_matrix <- do.call(cbind, avg_expr_list)
    colnames(ME_matrix) <- names(deg)  # Set column names as M1, M2, ..., M10
    rownames(ME_matrix) <- colnames(seurat_obj)  # Row names as cell barcodes
  }
  
  
  
  
  # Extract metadata with library information
  meta_data <- seurat_obj@meta.data
  
  # Ensure row names match between ME_matrix and meta_data
  common_cells <- intersect(rownames(ME_matrix), rownames(meta_data))
  ME_matrix <- ME_matrix[common_cells, ]
  meta_data <- meta_data[common_cells, ]
  
  
  # visu format
  exp.ls <- as.list(as.data.frame(ME_matrix))
  age.vec <- seurat_obj$log2pcd[match(rownames(ME_matrix), seurat_obj$library)]
  period.vec <- seurat_obj$period[match(rownames(ME_matrix), seurat_obj$library)]
  
  
  # period intervals
  intercepts <- c(log2(c(28, 56, 70, 91, 112, 19*7, 24*7, 38*7)), log2(38*7+ c(6*30, 365, 365*6, 12*365, 20*365, 40*365, 60*365, 100*365)))
  labels <- 1:15
  midpoints <- (intercepts[-1] + intercepts[-length(intercepts)]) / 2
  midpoint_labels <- paste0('P',1:15)
  
  # coarse label
  intercepts.short <- c(log2(c( 56,  91, 24*7, 38*7)), log2(38*7+ c( 365, 12*365, 20*365)))
  
  # visu
  df <- data.frame(cbind('gene' = rep(names(exp.ls), each = length(age.vec)),
                         #'library' = rep(as.character(combined$library), times = length(exp.ls)),
                         'period' = rep(period.vec, times = length(exp.ls)),
                         'age' = rep(age.vec, times = length(exp.ls)),
                         'ME' = unlist(exp.ls)))
  
  
  # add sample age
  df$age <- as.numeric(as.character(df$age))
  df$period <- as.numeric(as.character(df$period))
  df$ME <- as.numeric(as.character(df$ME))
  df$gene <- factor(df$gene, levels = paste0('T',1:length(unique(df$gene))))
  
  # periods
  annotation_data <- expand.grid(gene = unique(df$gene), x = midpoints) %>%
    mutate(y = max(df$ME)*0.9, label = rep(midpoint_labels, each = length(unique(df$gene))))
  
  

  
  # Base plot
  gp.ls <- paste0('T',1:10) %>% map(~{
    g <- ggplot(df[which(df$gene == .x),], aes(x = age, y = ME, fill = gene)) +
      geom_smooth(method = 'gam', se = TRUE, aes(color = gene)) +
      geom_point(size = 1, aes(color = gene)) +
      scale_x_continuous(limits = c(log2(10 * 7), log2(100 * 365 + 38 * 7)), expand = c(0, 0.1)) +
      scale_fill_manual(values = mod_colors) +
      scale_color_manual(values = mod_colors) +
      #geom_vline(xintercept = intercepts[-16], linetype = "dashed", color = "gray25", size = 0.25) +
      geom_vline(xintercept = intercepts.short, linetype = "dashed", color = "gray35", size = 0.25) +
      geom_vline(xintercept = 8.055282, linetype = "solid", color = "black", size = 0.25) +
      labs( x = "log2(PCD)", title = .x, y = ifelse(type == 'MS', 'Module score', 'Avg Exp'))+
      theme_bw() +
      theme(
        legend.position = 'none',
        panel.grid = element_blank(),
        #axis.ticks.x = element_blank(),
        aspect.ratio = 1 / 1.5
       # axis.title.x = element_blank(),
      #  axis.text.x = element_blank()
      ) 
    
    # Add period annotations if specified
    if (addperiod && !is.null(annotation_data)) {
      g <- g + geom_text(data = annotation_data, aes(x = x, y = y, label = label), color = "black", size = 2)
    }
    
    return(g)
    
  })
  
  return(gp.ls)
}





# per cell type module score
pdf('result/genemodule/N10_wgcna_avgExp_curveplot_visu/Temporaldynamic_modulescore_permodule_percelltype_allgenes.pdf', width = 3*5, height = 2*2)
celltype.sel %>% map(~{
  gp.ls <- PlotExp(obj.ls[[.x]], deg.ls[[.x]], mod_colors, addperiod = F, type = 'MS')
  grid.arrange(grobs = gp.ls, ncol = 5, top = textGrob(.x, gp = gpar(fontface = "bold", fontsize = 12)))
})

dev.off()


# per cell type avg gex
pdf('result/genemodule/N10_wgcna_avgExp_curveplot_visu/Temporaldynamic_avgexp_permodule_percelltype_allgenes.pdf', width = 3*5, height = 2*2)
celltype.sel %>% map(~{
  gp.ls <- PlotExp(obj.ls[[.x]], deg.ls[[.x]], mod_colors, addperiod = F, type = 'GEX')
  grid.arrange(grobs = gp.ls, ncol = 5, top = textGrob(.x, gp = gpar(fontface = "bold", fontsize = 12)))
})

dev.off()





## Section: in public sc
##################################################
combined <- readRDS('../BrainVar2-RNA/data/gex-matrix/WangHerringMa_combined_humanPFC_celltypev2_lineagepseudobulk_seurat_D250325.rds')
combined$library <- rownames(combined@meta.data)
celltype.sel.level <- c('L2/3 IT', 'L4 IT', 'L5 IT', 'L6 IT', 'L5/6 NP', 'L6 CT', 'L6b', 'Pvalb', 'Sst', 'Lamp5', 'Vip', 'OPC', 'Astrocyte', 'Micro')
obj.ls <- celltype.sel.level %>% map(~{
  obj <- subset(combined, subset = lineage == .x)
  return(obj)
})
names(obj.ls) <- celltype.sel

# per cell type module score
pdf('result/genemodule/N10_wgcna_avgExp_curveplot_visu/Temporaldynamic_modulescore_permodule_percelltype_allgenes_publicsc.pdf', width = 3*5, height = 2*2)
celltype.sel %>% map(~{
  gp.ls <- PlotExp(obj.ls[[.x]], deg.ls[[.x]], mod_colors, addperiod = F, type = 'MS')
  grid.arrange(grobs = gp.ls, ncol = 5, top = textGrob(.x, gp = gpar(fontface = "bold", fontsize = 12)))
})

dev.off()


# per cell type avg gex
pdf('result/genemodule/N10_wgcna_avgExp_curveplot_visu/Temporaldynamic_avgexp_permodule_percelltype_allgenes_publicsc.pdf', width = 3*5, height = 2*2)
celltype.sel %>% map(~{
  gp.ls <- PlotExp(obj.ls[[.x]], deg.ls[[.x]], mod_colors, addperiod = F, type = 'GEX')
  grid.arrange(grobs = gp.ls, ncol = 5, top = textGrob(.x, gp = gpar(fontface = "bold", fontsize = 12)))
})

dev.off()