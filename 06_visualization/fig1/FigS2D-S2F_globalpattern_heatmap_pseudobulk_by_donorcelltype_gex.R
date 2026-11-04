##################################################
## Project: bv
## Script purpose: check global pattern of T/S changes during one cell type development
## Date: 2025-03-11
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")


library(Seurat)
library(destiny)
library(phateR)
library(SingleCellExperiment)
library(WGCNA)
library(hdWGCNA)

library(paletteer)
library(reticulate)
library(pheatmap)
library(RColorBrewer)
library(ComplexHeatmap)
library(circlize)
library(reshape2)
library(dplyr)
library(ggdendro)
library(ggplot2)



source('../Functions/Seuart/Custom_theme.R')
source('../Functions/Seuart/BV_colorpalette.R')
source('../Functions/Seuart/Seurat_Processing.R')

## Section: description
##################################################
# aim: check the global T/S dynamics during lineage development
# I. umap of one cell type across periods [diffusion map]
# II. clustering measuring the similarity per donor/lib
# III. correlation btw other periods and period 13 (take as mature state), trace the maturing pace
# IV. may need to remove same simple outlier

# ref to N7_global_pattern_gex_percelltype.R
# now visu the T/S dynamic across cell types



## Section: def visu function
##################################################

plotHeatmap <- function(period_cor.df, celltype){
  
  # Convert matrix to a symmetric form with NAs in the bottom-right triangle
  period_cor.df[lower.tri(period_cor.df)] <- NA  
  period_cor.df <- period_cor.df[, ncol(period_cor.df):1]
  
  
  # Define row and column annotations using period colors
  period_colors <- pal.period
  names(period_colors) <- paste0('P', names(pal.period))
  
  
  # Create row annotation (ensure levels are in the correct order)
  row_ha <- rowAnnotation(
    Period = rownames(period_cor.df),
    col = list(Period = period_colors),
    annotation_legend_param = NULL,
    show_annotation_name = FALSE,
    show_legend = FALSE, 
    width = unit(0.02, 'in')
  )
  
  # Create column annotation (aligned with column order)
  col_ha <- HeatmapAnnotation(
    Period = colnames(period_cor.df),
    col = list(Period = period_colors),
    annotation_legend_param = NULL,
    show_annotation_name = FALSE,
    show_legend = FALSE,
    height = unit(0.02, 'in')
  )
  
  
  # Create heatmap
  ht <- Heatmap(period_cor.df,
               col = colorRamp2(seq(0.4, 1, length.out = 30), rev(paletteer_c("grDevices::Grays", 30))),
                #col =  colorRamp2(seq(0.4, 1, length.out = 30), rev(paletteer_c("grDevices::Blue-Yellow", 30))),
                cluster_rows = FALSE, cluster_columns = FALSE,  # Prevent clustering
                show_row_dend = FALSE, show_column_dend = FALSE,
                show_column_names = TRUE, show_row_names = TRUE,
                row_names_side = "left",
                column_names_side = "top",
                row_names_gp = gpar(fontsize = 8),
                column_names_gp = gpar(fontsize = 8),
                column_names_rot = 45,  # Keep column names horizontal
                column_names_centered = TRUE,
                name = celltype, 
                column_title = celltype,
                left_annotation = row_ha,
                top_annotation = col_ha,
                na_col = "white",  # Ensure missing values are white
                rect_gp = gpar(col = NA), # Remove grid lines
                width = unit(1.5, 'in'),
                height = unit(1.5, 'in')
  )
  
  #g <- grid.grabExpr(draw(ht))
  return(ht)
  
}

plotCluster <- function(period_cor.df.complete, celltype){
  ## step3. clustering visu
  # Ensure period_cor.df is a symmetric correlation matrix
  # Convert to distance matrix (1 - correlation to get dissimilarity)
  dist_matrix <- as.dist(1 - period_cor.df.complete)
  
  # Perform hierarchical clustering
  hc <- hclust(dist_matrix, method = "average")  # You can change the method: "complete", "ward.D2", etc.
  
  # Convert to dendrogram object for ggplot2
  dend <- as.dendrogram(hc)
  dend_data <- ggdendro::dendro_data(dend)
  
  # Define node colors based on the period names
  pal.period2 <- pal.period
  names(pal.period2) <- paste0('P', names(pal.period))
  node_colors <- pal.period2[dend_data$labels$label]
  
  # Plot the dendrogram
  g3 <- ggplot() +
    geom_segment(data = dend_data$segments, aes(x = x, y = y, xend = xend, yend = yend), color = "black") +
    scale_y_continuous(expand = expansion(mult = 0.4))+
    geom_point(data = dend_data$labels, aes(x = x, y = y - 0.01, color = label), 
               size = 3.5, shape = 16) +  # Circle nodes with black border
    scale_color_manual(values = node_colors) +  # Set node colors
    geom_text(data = dend_data$labels, aes(x = x, y = y-0.05 , label = label), 
              size = 4, angle = 45, hjust = 0.5, color = "black") + 
    theme_minimal() +
    theme(axis.text = element_blank(),
          axis.ticks = element_blank(),
          panel.grid = element_blank(),
          axis.title = element_blank(),
          aspect.ratio = 1/2,
          legend.position = 'none') +
    ggtitle(celltype) 
  
}

plotCurve <- function(period_cor_df, celltype){
  # period intervals
  intercepts <- c(log2(c(28, 56, 70, 91, 112, 19*7, 24*7, 38*7)), log2(38*7+ c(6*30, 365, 365*6, 12*365, 20*365, 40*365, 60*365, 100*365)))
  labels <- paste0('P',1:15) 
  midpoints <- (intercepts[-1] + intercepts[-length(intercepts)]) / 2
  midpoint_labels <- labels[1:length(midpoints)]
  
  
  # Plot with smooth trend line and confidence interval (置信区间)
  g4 <- ggplot(period_cor_df, aes(x = log2pcd, y = Correlation)) +
    geom_jitter(width = 0.2, alpha = 0.5, color = "black", size = 1, shape = 16) +  # Individual sample-wise correlation
    geom_smooth(method = "loess", se = TRUE, color = "blue", fill = "lightblue", size = 1) +  # Smooth trend with CI
    #scale_x_continuous(limits = c(log2(70), log2(60*365+38*4)), expand = c(0, 0.1), labels = midpoint_labels, breaks = midpoints) +
    scale_x_continuous(limits = c(log2(70), log2(100*365+38*4)), expand = c(0, 0.1)) +
    scale_y_continuous( limits = c(0,1)) +
    geom_vline(xintercept = intercepts[-c(1, 15)], linetype = "dashed", color = "gray25", size = 0.25) +
    geom_vline(xintercept = 8.055282, linetype = "solid", color = "gray25", size = 0.25) +
    scale_color_manual(values = prettyrainbow[1:6]) +
    scale_fill_manual(values = prettyrainbow[1:6]) +
    xlab("log2(PCD)") +
    ylab("Correlation") +
    ggtitle(paste0(celltype, " Cor. with P13"))+
    theme_bw() +
    theme(legend.text = element_text(size = 5),
          panel.grid = element_blank(),
          #axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          aspect.ratio = 1/1.5
    ) +
    annotate("text", x = midpoints,  y = 0.99, label = midpoint_labels, size = 3, hjust = 0.5)
  
}



## Section: load data
##################################################
file.ls <- list.files('data/genemodule/lib_correation/', pattern = 'libcorrelation', full.names = T)
names(file.ls) <- str_replace_all(basename(file.ls), '_.*', '')
names(file.ls)




file.ls <- file.ls[c('L23IT', 'L4IT', 'L5IT', 'L56NP', 'L6IT', 'L6CT', 'L6b', 
                     'Pvalb', 'Sst', 'Lamp5', 'Vip',
                     'OPC', 'Astrocyte', 'Micro')]
majorclass <- 'ExNInNGlia'

cor.period.ls <- file.ls %>% map(~{
  tmp <- readRDS(.x)
  return(tmp$cor.period)
})

cor.p13.ls <- file.ls %>% imap(~{
  tmp <- readRDS(.x)
  tmp <- tmp$cor.p13
  tmp$celltype <- .y
  return(tmp)
})



## Section: visu for all celltypes
##################################################
unlist(cor.period.ls %>% map(~{
  return(min(.x, na.rm = T))
}))
unlist(cor.period.ls %>% map(~{
  return(max(.x, na.rm = T))
}))


heatmap.ls <- cor.period.ls %>% imap(~{
  g <- plotHeatmap(.x, .y)
  g <- grid.grabExpr(draw(g))
  return(g)
})

pdf(paste0('result/fig1/N5_globalpattern_heatmap_pseudobulk_by_donorcelltype_gex//Period_pairwise_cor_heatmap_', majorclass, '_heatmap_grays.pdf'), width = 2.8*4, height = 2.5*4)
gridExtra::grid.arrange(grobs = heatmap.ls, ncol = 4)
dev.off()



cluster.ls <- cor.period.ls %>% imap(~{
  g <- plotCluster(.x, .y)
  return(g)
})

pdf(paste0('result/fig1/N5_globalpattern_heatmap_pseudobulk_by_donorcelltype_gex//Period_pairwise_cor_heatmap_', majorclass, '_clustering.pdf'), width = 4*4, height = 2*4)
gridExtra::grid.arrange(grobs = cluster.ls, ncol = 4)
dev.off()




# curveplot
unlist(cor.p13.ls %>% map(~{
  return(min(.x$Correlation))
}))
unlist(cor.p13.ls %>% map(~{
  return(max(.x$Correlation))
}))



# merge
cor.p13 <- do.call('rbind', cor.p13.ls)
# period intervals
intercepts <- c(log2(c(28, 56, 70, 91, 112, 19*7, 24*7, 38*7)), log2(38*7+ c(6*30, 365, 365*6, 12*365, 20*365, 40*365, 60*365, 100*365)))
labels <- paste0('P',1:15) 
midpoints <- (intercepts[-1] + intercepts[-length(intercepts)]) / 2
midpoint_labels <- labels[1:length(midpoints)]
intercepts.short <- c(log2(c( 56,  91, 24*7, 38*7)), log2(38*7+ c( 365, 12*365, 20*365)))


pal.celltype['L23IT'] <- pal.celltype['L2/3 IT']
pal.celltype['L4IT'] <- pal.celltype['L4 IT']
pal.celltype['L5IT'] <- pal.celltype['L5 IT']
pal.celltype['L6IT'] <- pal.celltype['L6 IT']
pal.celltype['L6CT'] <- pal.celltype['L6 CT']
pal.celltype['L56NP'] <- pal.celltype['L5/6 NP']


cor.p13$celltype <- factor(cor.p13$celltype, levels = c('L23IT', 'L4IT', 'L5IT', 'L56NP', 'L6IT', 'L6CT', 'L6b',
                                                        'Sst', 'Pvalb', 'Lamp5', 'Vip',
                                                        'OPC', 'Astrocyte', 'Micro'))


pal.celltype2 <- setNames(nm = c('L23IT', 'L4IT', 'L5IT', 'L56NP', 'L6IT', 'L6CT', 'L6b',
                                 'Sst', 'Pvalb', 'Lamp5', 'Vip',
                                 'OPC', 'Astrocyte', 'Micro'), 
                          object = c(paletteer_c("ggthemes::Blue", 7), paletteer_c("ggthemes::Green", 4), paletteer_c("ggthemes::Orange", 3)))


gp.ls <- c('ExN', 'InN', 'Glia') %>% map(~{
  
  majorclass <- .x
  
  if(majorclass == 'ExN'){
    celltype.sel <- c('L23IT', 'L4IT', 'L5IT', 'L56NP', 'L6IT', 'L6CT', 'L6b')
  }
  if(majorclass == 'InN'){
    celltype.sel <- c('Pvalb', 'Sst', 'Lamp5', 'Vip')
  }
  if(majorclass == 'Glia'){
    celltype.sel <-  c('OPC', 'Astrocyte', 'Micro')
  }
  
  
  g1 <- ggplot(cor.p13[which(cor.p13$celltype %in% celltype.sel),], aes(x = log2pcd, y = Correlation)) +
    #geom_jitter(width = 0.2, alpha = 0.5, color = "black", size = 1, shape = 16) +  # Individual sample-wise correlation
    geom_smooth(method = "loess", se = FALSE, aes(color = celltype))+
    # color = "blue", fill = "lightblue", size = 1) +  # Smooth trend with CI
    #scale_x_continuous(limits = c(log2(70), log2(60*365+38*4)), expand = c(0, 0.1), labels = midpoint_labels, breaks = midpoints) +
    #scale_x_continuous(limits = c(log2(70), log2(100*365+38*7)), expand = c(0, 0.1)) +
    scale_x_continuous(limits = c(log2(24*7), log2(20*365+38*7)), expand = c(0, 0.1))+
    scale_y_continuous( limits = c(0.48,1)) +
    geom_vline(xintercept = intercepts.short, linetype = "dashed", color = "gray25", size = 0.25) +
    geom_vline(xintercept = 8.055282, linetype = "solid", color = "gray25", size = 0.25) +
    scale_color_manual(values = pal.celltype) +
    scale_fill_manual(values = pal.celltype) +
    #scale_color_manual(values = prettyrainbow[1:length(cor.p13.ls)]) +
    #scale_fill_manual(values = prettyrainbow[1:length(cor.p13.ls)]) +
    xlab("log2(PCD)") +
    ylab("Correlation with P13") +
    ggtitle(paste0( "Maturation rate ", majorclass))+
    theme_bw() +
    theme(legend.text = element_text(size = 5),
          panel.grid = element_blank(),
          #axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          aspect.ratio = 1/1.5
    ) 
  #+ annotate("text", x = midpoints,  y = 0.99, 
  #               label = midpoint_labels, 
  #               size = 2, hjust = 0.5)
  
  return(g1)
})



pdf(paste0('result/fig1/N5_globalpattern_heatmap_pseudobulk_by_donorcelltype_gex//Period13_cor_', majorclass, '_curvplot_combined_v1_zoomin.pdf'), width = 10, height = 3)
gridExtra::grid.arrange(grobs = gp.ls, ncol = 3)
dev.off()



