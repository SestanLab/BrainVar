## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")

library(Seurat)
library(SingleCellExperiment)
library(ArchR)
library(WGCNA)
library(hdWGCNA)
library(NetRep)


library(ggplot2)
library(dplyr)
library(paletteer)
library(gridExtra)
library(tidyverse)
library(patchwork)

source('../Functions/Seuart/Custom_theme.R')
source('../Functions/Seuart/BV_colorpalette.R')

## Section: des
##################################################
# Aim: visualize the module preservation across cell types


## Section: load data
##################################################
celltype.sel <- c('L4IT',    'L6CT', 'Pvalb')

# sed colors
pal.celltype['L4IT'] <- pal.celltype['L4 IT']
pal.celltype['L6CT'] <- pal.celltype['L6 CT']


# assign mod colors
mod_colors <- paletteer_d("ggsci::category10_d3")[c(4,2,5,3,1,6:10)]
mod_colors <- setNames(mod_colors, paste0('T',1:10))



# load zsummary results
df.ls <- celltype.sel %>% map(~{
  df <- readRDS(paste0('data/genemodule/module_perservation/', .x, '_moduleperservation_vsL23IT.rds'))
  #df <- df[[1]]$Z
  #df <- df[paste0('T', 1:10), 'Zsummary.pres']
  df <- df[[1]]$obs
  df <- df[paste0('T', 1:10), 'medianRank.pres']
  return(df)
  
})

df <- data.frame(do.call('cbind', df.ls))
rownames(df) <- paste0('T', 1:10)
colnames(df) <- celltype.sel


## Section: visu check zsummary
##################################################

library(ggplot2)
library(dplyr)
library(tidyr)
library(forcats)

# Add a column for module names
df$Module <- rownames(df)

# Reshape to long format
df_long <- df %>%
  pivot_longer(cols = -Module, names_to = "Celltype", values_to = "Value")

# Make sure Module is a factor with color info
df_long$Module <- factor(df_long$Module, levels = names(mod_colors))
df_long$Value <- as.numeric(df_long$Value)

# For each Celltype, sort modules by decreasing value
df_long <- df_long %>%
  group_by(Celltype) %>%
  mutate(Module_sorted = fct_reorder(Module, Value, .desc = TRUE)) %>%
  ungroup()

# Plot

# Z summary
gp.ls <- celltype.sel %>% map(~ {
  ct <- .x
  
  df_long2 <- df_long %>%
    filter(Celltype == ct) %>%
    mutate(Module = fct_reorder(Module, Value, .desc = FALSE)) %>%
    ungroup()
  
  
  g <-  #ggplot(df_long2, aes(y = Module, x = Value, fill = Module)) +
    ggplot(df_long2, aes(y = Module, x = Value)) +
    geom_bar(stat = "identity", fill = "#1F77B4FF") +
   # scale_fill_manual(values = mod_colors) +
    #scale_fill_manual(values = pal.celltype) +
    coord_cartesian(xlim = c(-2.5, 32.5))+
    geom_vline(xintercept = c(2,10), linetype = "dashed", color = "grey50", linewidth = 0.7) +  
    labs(title = paste("Module per L23IT vs", ct),
         y = "Module", 
         x = "Z summary") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), aspect.ratio = 1.2/1) + NoLegend()
  
  
  
  return(g)  # Plot in console
  
  
})

# rank
gp.ls <- celltype.sel %>% map(~ {
  ct <- .x
  
  df_long2 <- df_long %>%
    filter(Celltype == ct) %>%
    mutate(Module = fct_reorder(Module, Value, .desc = T)) %>%
    ungroup()
  
  
  g <-  ggplot(df_long2, aes(y = Module, x = 12-Value)) +
    geom_bar(stat = "identity", fill = "#1F77B4FF") +
    labs(title = paste("Module per L23IT vs", ct),
         y = "Module", 
         x = "Reverse medianRank") +
    coord_cartesian(xlim = c(1,11))+
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), aspect.ratio = 1.2/1) + NoLegend()
  
  return(g)  # Plot in console
  
  
})

pdf('result/fig3/N1_wgcna_module_perservation_celltype/WGCNA_medianRankPre_vsL23IT_barplot.pdf', width = 3.5*3, height = 3.5)
grid.arrange(grobs = gp.ls, ncol =3)
dev.off()

