## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA")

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
pal.celltype['L23IT'] <- pal.celltype['L2/3 IT']
pal.celltype['L4IT'] <- pal.celltype['L4 IT']
pal.celltype['L5IT'] <- pal.celltype['L5 IT']
pal.celltype['L6IT'] <- pal.celltype['L6 IT']
pal.celltype['L56NP'] <- pal.celltype['L5/6 NP']
pal.celltype['L6CT'] <- pal.celltype['L6 CT']

## Section: des
##################################################
# Aim: check the module preservation in public datasets


## Section: load data
##################################################
celltype.sel <- c('L23IT', 'L4IT', 'L5IT', 'L6IT', 'L56NP', 'L6CT', 'L6b',
                  'Pvalb','Sst',  'Lamp5', 'Vip', 
                  'OPC', 'Astrocyte',  'Micro')

celltype.sel[-3] %>% map(~{
  celltype <- .x
  seurat_ref <- readRDS(paste0('data/genemodule/WGCNA_modules/', celltype, '_mfuzzclusering_seurat_wgcna_D250316.rds'))
  seurat_query <- readRDS(paste0('data/gex-matrix/WangHerringMa_combined_humanPFC/WangHerringMa_combined_humanPFC_', celltype, '_seurat_D250324.rds'))
  
  
  
  ## Section: project modules
  ##################################################
  # Project modules from query to reference dataset
  seurat_query <- ProjectModules(
    seurat_obj = seurat_query,
    seurat_ref = seurat_ref,
    wgcna_name_proj="projected", 
    overlap_proportion = 0.4
  )
  
  
  
  
  ## Section: preservation calculation
  ##################################################
  # set expression matrix for ref and query
  
  setExp <- function(seurat_obj){
    wgcna_name <- seurat_obj@misc$active_wgcna
    genes_use <- GetWGCNAGenes(seurat_obj, wgcna_name)
    
    combined2 <- AggregateExpression(seurat_obj, group.by = 'library', return.seurat = T, features = genes_use)
    combined2 <- NormalizeData(combined2)
    
    
    cpm <- t(as.matrix(combined2@assays$RNA@layers$data))
    rownames(cpm) <- combined2$library
    colnames(cpm) <- rownames(combined2[['RNA']])
    
    
    
    seurat_obj <- SetDatExpr(
      seurat_obj,
      mat = cpm
    )
    
    return(seurat_obj)
  }
  
  #seurat_ref <- setExp(seurat_ref)
  seurat_query <- setExp(seurat_query)
  
  
  # run module preservation function
  seurat_query <- ModulePreservation(
    seurat_query,
    seurat_ref = seurat_ref,
    name=celltype,
    verbose=3,
    n_permutations=250 # n_permutations=20 used for the tutorial
  )
  
  
  
  # visu
  
  plot_list1 <- PlotModulePreservation(
    seurat_query,
    name=celltype,
    statistics = "summary"
  )
  
  
  
  # plot ranking stats
  plot_list2 <- PlotModulePreservation(
    seurat_query,
    name=celltype,
    statistics = "rank"
  )
  
  
  pdf(paste0('result/genemodule/N15_wgcna_module_conversation/', celltype, '_moduleperservation_vsPublicSC_wgcna.pdf'), width = 8, height = 4)
  print(wrap_plots(plot_list1, ncol=2))
  print(wrap_plots(plot_list2, ncol=2))
  dev.off()
  
  
  
  
  ## Section: try netrep
  ##################################################
  genes_use <- GetWGCNAGenes(seurat_ref)
  genes_use <- intersect(genes_use, seurat_query@misc$projected$wgcna_genes)
  
  seurat_query <- SetupForWGCNA(
    seurat_query,
    features = genes_use,
    wgcna_name = celltype
  )
  
  #seurat_ref <- setExp(seurat_ref)
  seurat_query <- setExp(seurat_query)
  
  
  # Test different soft powers:
  seurat_query <- TestSoftPowers(
    seurat_query,
    networkType = 'signed'
  )
  
  # determine softpower
  power_tables <- GetPowerTable(seurat_query) 
  min_power <- 3
  soft_power <- power_tables %>% subset(SFT.R.sq >= 0.8 & Power > min_power) %>% .$Power %>% min
  
  if(is.infinite(soft_power)){
    soft_power <- 30
  }
  
  
  # construct co-expression network:
  seurat_query <- ConstructNetwork(
    seurat_query, 
    soft_power = soft_power,
    tom_name = paste0(celltype, '_wang'),
    overwrite_tom=TRUE, 
    tom_outdir = 'data/genemodule/TOM/' 
  )
  
  
  # run NetRep module preservation
  seurat_query <- ModulePreservationNetRep(
    seurat_query,
    seurat_ref,
    name = 'testing_NetRep',
    n_permutations = 5000,
    n_threads=8, # number of threads to run in Parallel
    TOM_use=celltype, # specify the name of the hdWGCNA experiment that contains the TOM for the query dataset
    wgcna_name = 'projected'
  )
  
  
  
  # access statistics for each module:
  
  
  PlotModulePreservationLollipop(
    seurat_query, 
    name='testing_NetRep',
    features='average',
    wgcna_name='projected'
  ) + RotatedAxis() + NoLegend()
  
  
  
  # get the module preservation results
  mod_pres <- GetModulePreservation(seurat_query, 'testing_NetRep', 'projected')
  
  # get the names of the statistics to plot
  plot_features <- c('average', colnames(mod_pres$p.value))
  
  # loop through each statistic 
  plot_list <- list()
  for(cur_feature in plot_features){
    plot_list[[cur_feature]] <- PlotModulePreservationLollipop(
      seurat_query, 
      name='testing_NetRep',
      features=cur_feature,
      fdr=FALSE,
      wgcna_name='projected'
    ) + RotatedAxis() + NoLegend()
  }
  
  
  pdf(paste0('result/genemodule/N15_wgcna_module_conversation/', celltype, '_moduleperservation_vsPublicSC_netrep.pdf'), width = 12, height = 8)
  # assemble the final plot
  print(wrap_plots(plot_list, ncol=4))
  dev.off()
  
  
  saveRDS(seurat_query@misc$projected$module_preservation, file = paste0('data/genemodule/module_perservation/', celltype, '_moduleperservation_vsPublicSC.rds'))
  
})




## Section: visu zsummary
##################################################
# load data
file.ls <- list.files('data/genemodule/module_perservation/', pattern = 'Public', full.names = T)

df.ls <- file.ls %>% map(~{
  celltype <- str_replace_all(basename(.x), '_module.*', '')
  df <- readRDS(.x)
  df <- df[[1]]$Z
  meta <- data.frame(cbind('Modules' = rownames(df), 'Zsummary.pres' = df$Zsummary.pres), 'Celltype' = rep(celltype, nrow(df)))
  meta <- meta[2:11,]
  return(meta)
  
})

df <- do.call('rbind', df.ls)

# order
df$Modules <- factor(df$Modules, levels = paste0('M', 1:10))
df$Celltype <- factor(df$Celltype, levels = celltype.sel)
df$Zsummary.pres <- as.numeric(as.character(df$Zsummary.pres))


# radar plot
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggradar)
library(scales)


gp.ls <- c('ExN', 'InN', 'Glial') %>% map(~{
  
  if(.x == 'ExN'){
    df <- df[which(df$Celltype %in% c('L23IT', 'L4IT', 'L5IT', 'L6IT', 'L56NP', 'L6CT', 'L6b')),]
  }
  if(.x == 'InN'){
    df <- df[which(df$Celltype %in% c('Pvalb','Sst',  'Lamp5', 'Vip')),]
  }
  
  if(.x == 'Glial'){
    df <- df[which(df$Celltype %in% c('OPC', 'Astrocyte',  'Micro')),]
  }
  # Pivot to wide format: each row is a Celltype, each column is a Module (M1 to M10)
  df_wide <- df %>%
    pivot_wider(names_from = Modules, values_from = Zsummary.pres)
  
  # Prepare for ggradar
  df_radar <- as.data.frame(df_wide)
  rownames(df_radar) <- df_radar$Celltype
  df_radar$Celltype <- NULL
  df_radar <- tibble::rownames_to_column(df_radar, var = "group")
  
  # ggradar requires numeric columns only (besides 'group')
  # If needed, convert everything to numeric
  df_radar[,-1] <- lapply(df_radar[,-1], as.numeric)
  df_radar <- df_radar[, c('group', paste0('M', 1:10))]
  #df_radar$group <- factor(df_radar$group, levels = celltype.sel[which(celltype.sel %in% df_radar$group)])
  
  # Plot (you can adjust grid.max if values are large)
  g <- ggradar(df_radar,
          grid.min = 0,
          grid.mid = 2,
          grid.max = 37,  # adjust based on your Zsummary.pres range
          values.radar = c('','', ''),
          

          group.line.width = 0.8,
          group.point.size = 1.25,
          base.size = 1,
          axis.label.size = 3,
          legend.text.size = 7,

          
          background.circle.colour = "white",
          axis.line.colour = "gray60",
          
          gridline.min.colour = "gray60",
          gridline.mid.colour = "gray60",
          gridline.max.colour = "gray60", 
          
          gridline.min.linetype = 1,
          gridline.mid.linetype = 1,
          gridline.max.linetype = 1,
          
          group.colours = pal.celltype[match(unique(df_radar$group), names(pal.celltype))], 
          
          legend.title = "Celltype",
          legend.position = "bottom",
          plot.title = .x) +
    theme(
      plot.title = element_text(size = 12),
      legend.title = element_text(size = 12),
      legend.position = 'none'
    ) 
  
  return(g)
  
  
  
})


pdf('result/genemodule/N15_wgcna_module_conversation/WGCNA_Zsummary_BV_vs_PublicSc_radarplot.pdf', width = 7.5, height = 2.5)
grid.arrange(grobs = gp.ls, ncol = 3)
dev.off()


gp.ls2 <- celltype.sel %>% map(~{
  
  
  
  
  df <- df[which(df$Celltype %in% .x),]

  # Pivot to wide format: each row is a Celltype, each column is a Module (M1 to M10)
  df_wide <- df %>%
    pivot_wider(names_from = Modules, values_from = Zsummary.pres)
  
  # Prepare for ggradar
  df_radar <- as.data.frame(df_wide)
  rownames(df_radar) <- df_radar$Celltype
  df_radar$Celltype <- NULL
  df_radar <- tibble::rownames_to_column(df_radar, var = "group")
  
  # ggradar requires numeric columns only (besides 'group')
  # If needed, convert everything to numeric
  df_radar[,-1] <- lapply(df_radar[,-1], as.numeric)
  df_radar <- df_radar[, c('group', paste0('M', 1:10))]
  #df_radar$group <- factor(df_radar$group, levels = celltype.sel[which(celltype.sel %in% df_radar$group)])
  
  # Plot (you can adjust grid.max if values are large)
  g <- ggradar(df_radar,
               grid.min = 0,
               grid.mid = 2,
               grid.max = 37,  # adjust based on your Zsummary.pres range
               values.radar = c('','', ''),
               
               
               group.line.width = 0.8,
               group.point.size = 1.5,
               base.size = 1,
               axis.label.size = 3,
               legend.text.size = 7,
               
               
               background.circle.colour = "white",
               axis.line.colour = "gray60",
               
               gridline.min.colour = "gray60",
               gridline.mid.colour = "gray60",
               gridline.max.colour = "gray60", 
               
               gridline.min.linetype = 1,
               gridline.mid.linetype = 1,
               gridline.max.linetype = 1,
               
               group.colours = pal.celltype[match(unique(df_radar$group), names(pal.celltype))], 
               
               legend.title = "Celltype",
               legend.position = "bottom",
               plot.title = .x) +
    theme(
      plot.title = element_text(size = 12),
      legend.title = element_text(size = 12),
      legend.position = 'none'
    ) 
  
  return(g)
  
  
  
})


pdf('result/genemodule/N15_wgcna_module_conversation/WGCNA_Zsummary_BV_vs_PublicSc_radarplot_percelltype.pdf', width = 2.5*4, height = 2.5*4)
grid.arrange(grobs = gp.ls2, layout_matrix = rbind(1:4,  
                                                   c(5:7, NA), 8:11, c(12:14, NA)))
dev.off()

