##################################################
## Project: bv
## Script purpose: get the hub200 per trend
## Date: September 11, 2025
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")


library(Seurat)
library(WGCNA)
library(hdWGCNA)
library(tidyverse)
library(paletteer)



## Section: description
##################################################
## check module epigengene per module 



## Section: get hubs per cell type
##################################################
celltype.sel <- c('L23IT', 'L4IT', 'L5IT', 'L6IT', 'L56NP', 'L6CT', 'L6b',
                  'Pvalb','Sst',  'Lamp5', 'Vip', 
                  'Astrocyte',  'OPC',  'Micro')


n_ct <- length(celltype.sel)
hub.ls.1h <- setNames(vector("list", n_ct), celltype.sel)
hub.ls.2h <- setNames(vector("list", n_ct), celltype.sel)
hub.ls.3h <- setNames(vector("list", n_ct), celltype.sel)
hub.ls.4h <- setNames(vector("list", n_ct), celltype.sel)
hub.ls.5h <- setNames(vector("list", n_ct), celltype.sel)

celltype.sel %>% map(~{
  celltype <- .x
  seurat_obj <- readRDS(paste0('data/genemodule/WGCNA_modules/', celltype, '_mfuzzm10_seurat_wgcna_D250910.rds'))
  
  me.df <- seurat_obj@misc$Micro_mfuzzm10$wgcna_modules
  
  hubs <- GetHubGenes(seurat_obj, n_hubs = 100)
  hubs$celltype <- celltype
  hub.ls.1h[[celltype]] <<- hubs
  
  
  hubs <- GetHubGenes(seurat_obj, n_hubs = 200)
  hubs$celltype <- celltype
  hub.ls.2h[[celltype]] <<- hubs
  
  hubs <- GetHubGenes(seurat_obj, n_hubs = 300)
  hubs$celltype <- celltype
  hub.ls.3h[[celltype]] <<- hubs
  
  hubs <- GetHubGenes(seurat_obj, n_hubs = 400)
  hubs$celltype <- celltype
  hub.ls.4h[[celltype]] <<- hubs

  hubs <- GetHubGenes(seurat_obj, n_hubs = 500)
  hubs$celltype <- celltype
  hub.ls.5h[[celltype]] <<- hubs
})

celltype.sel %>% map(~{
  celltype <- .x
  seurat_obj <- readRDS(paste0('data/genemodule/WGCNA_modules/', celltype, '_mfuzzm10_seurat_wgcna_D250910.rds'))
  
  me.df <- seurat_obj@misc$Micro_mfuzzm10$wgcna_modules
  
  hubs <- GetHubGenes(seurat_obj, n_hubs = 100)
  hubs$celltype <- celltype
  hub.ls.1h[[celltype]] <<- hubs
  
  saveRDS(me.df, file = paste0('data/genemodule/WGCNA_hubs/', celltype, '_wgcna_modules_D250910.rds'))
})

# save
saveRDS(hub.ls.1h, file = 'data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub100_D250910.rds')
#saveRDS(hub.ls.2h, file = 'data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')
#saveRDS(hub.ls.3h, file = 'data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub300_D250910.rds')
#saveRDS(hub.ls.4h, file = 'data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub400_D250910.rds')
#saveRDS(hub.ls.5h, file = 'data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub500_D250910.rds')



## Section: save hub genes as excel
##################################################
hub.ls <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')


# install.packages("writexl")  # run once if not installed
library(writexl)

# Ensure each element is a data.frame/tibble
sheets <- lapply(hub.ls, as.data.frame)



# Write all sheets into one workbook
write_xlsx(sheets, path = "data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.xlsx")



## Section: visu hub genes ranking by kME
##################################################
hub.ls <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')



# modify module colors
mod_colors <- paletteer_d("ggsci::category10_d3")[c(4,2,5,3,1,6:10)]
mod_colors <- setNames(mod_colors, paste0('T',1:10))
mods_to_plot <- paste0('T', 1:10)




# Plot function for one module
plot_one_module_v0 <- function(m) {
  df <- hub_top %>%
    filter(module == m) %>%
    arrange(kME)
  
  ggplot(df, aes(x = kME, y = reorder(gene_name, kME))) +
    geom_col(fill = mod_colors[m]) +
    labs(
      title = paste0(m, "hub 25"),
      x = "kME",
      y = NULL
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold"),
      #axis.text.y = element_text(size = 8)
      axis.text.y = element_blank(),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank()
     
    ) 
}


# Plot function for one module, with gene names inside bars
plot_one_module <- function(m) {
  df <- hub_top %>%
    filter(module == m) %>%
    arrange(kME)
  
  ggplot(df, aes(x = kME, y = reorder(gene_name, kME))) +
    geom_col(fill = mod_colors[m]) +
    geom_text(aes(x = 0, label = gene_name), 
              color = "black", size = 2, hjust = 0, nudge_x = 0.02) +
    labs(
      title = paste0(m),
      x = "kME",
      y = NULL
    ) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold"),
      axis.text.y = element_blank(),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank()
    )
}



lapply(names(hub.ls), function(celltype){
  hub <- hub.ls[[celltype]]
  
  # Top 25 per module (avoid ties for consistent 25)
  hub_top <- hub %>%
    filter(module %in% mods_to_plot) %>%
    group_by(module) %>%
    slice_max(order_by = kME, n = 25, with_ties = FALSE) %>%
    ungroup()
  
  
  # Make all module plots
  plots <- setNames(lapply(mods_to_plot, plot_one_module), mods_to_plot)
  
  
  pdf(paste0('result/genemodule/N9_wgcna_kME_visu/', celltype, '_wgcna_kME_top25_barplot.pdf'), width = 7, height = 6)
  grid.arrange(grobs = plots, ncol = 5)
  dev.off()
  
})


