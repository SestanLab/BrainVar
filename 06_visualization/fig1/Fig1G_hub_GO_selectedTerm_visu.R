##################################################
## Project: BV
## Script purpose: clustering of temporal DEG
## Date: 2025-03-14
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")

library(Seurat)
library(ArchR)
library(SingleCellExperiment)
library(hdWGCNA)
library(DESeq2)
library(edgeR)
library(clusterProfiler)
library(org.Hs.eg.db)
library(Mfuzz)

library(tidyverse)
library(paletteer)
library(pheatmap)
library(RColorBrewer)
library(ggrepel)

source('../Functions/Seuart/Custom_theme.R')
load('../Functions/Seuart/prettyrainbow-colpalette.RData')
source('../Functions/Seuart/BV_colorpalette.R')


set.seed(1)



## Section: des
##################################################
# Aim: quick-check of the temporalDEG clustering for all lineages
# check the GEX dynamic plot and GO


## Section: load data
##################################################
celltype.sel <- 'L23IT'
trend.sel <- paste0('T', c(1:5))

# hubs module assignment
hub.df <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')
hub.df <- hub.df[[celltype.sel]]
hub.ls <- split(hub.df$gene_name, hub.df$module)


# assign mod colors
mod_colors <- paletteer_d("ggsci::category10_d3")[c(4,2,5,3,1,6:10)]
mod_colors <- setNames(mod_colors, paste0('T',1:10))


## Section: GO 
##################################################
# Load necessary libraries
library(clusterProfiler)
library(org.Hs.eg.db)  # Use correct organism database
library(enrichplot)  # For dotplot visualization
library(ggplot2)
library(dplyr)


gores.ls <- trend.sel %>% map(~{
  mods <- .x
  
  # Convert gene symbols to Entrez IDs for each set
  gene_entrez_sets <- bitr(hub.ls[[mods]], fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID
  
  
  # Perform GO enrichment analysis for each gene set
  
  go.res <- enrichGO(
    gene = gene_entrez_sets,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",  # Choose ontology: BP = Biological Process, CC = Cellular Component, MF = Molecular Function
    #pvalueCutoff = 0.05,
    qvalueCutoff = 0.05
  )
  
  
  return(go.res)
})  

names(gores.ls) <- trend.sel



## Section: selected term
##################################################
ego <- gores.ls$T3
g1 <- barplot(ego, showCategory = 20)

ego2 <- clusterProfiler::simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)
g2 <- barplot(ego2)

g3 <- treeplot(pairwise_termsim(ego)) 

g1 +g2
g3

#ego = setReadable(ego, "org.Hs.eg.db", "ENTREZID") 
#cnetplot(ego, showCategory = 10) 


ego2 = setReadable(ego2, "org.Hs.eg.db", "ENTREZID") 
cnetplot(ego2, showCategory = 20) 

df <- data.frame(ego2)



# for L23IT, select term
godf.ls <- gores.ls %>% imap(~{
  #ego2 <- clusterProfiler::simplify(.x, cutoff = 0.7, by = "p.adjust", select_fun = min)
  #ego2 = setReadable(ego2, "org.Hs.eg.db", "ENTREZID") 
  ego2 = setReadable(.x, "org.Hs.eg.db", "ENTREZID") 
  df <- as.data.frame(ego2)
  
  if(.y == 'T1'){
    # M4
    df <- df[c(1:4,7),]
  }
  if(.y == 'T2'){
    # M2
    df <- df[c(1,2,3,12,14),]
  }
  if(.y == 'T3'){
    # M3
    df <- df[c(1:4,6),]
    
  }
  if(.y == 'T4'){
    # M6
    df <- df[c(1,2,4,5,13),]
  }
  if(.y == 'T5'){
    df <- df[c(1,3,6,7,17),]
  }
  if(.y == 'T6'){
    df <- df[c(1,3, 8, 9, 11),]
  }
  if(.y == 'T7'){
    df <- df[c(1,2,7,8,10),]
  }
  if(.y == 'T8'){
    df <- df[c(1,2,4,10,14),]
  }
  return(df)
})

# for astrocyte, select term
godf.ls <- gores.ls %>% imap(~{
  #ego2 <- clusterProfiler::simplify(.x, cutoff = 0.7, by = "p.adjust", select_fun = min)
  ego2 = setReadable(.x, "org.Hs.eg.db", "ENTREZID") 
  df <- as.data.frame(ego2)
  
  if(.y == 'T1'){
    # M4
    df <- df[c(1:4,7),]
  }
  if(.y == 'T2'){
    # M2
    df <- df[c(1:5),]
  }
  if(.y == 'T4'){
    # M3
    df <- df[c(1,2,4,5,18),]
    
  }
  if(.y == 'T5'){
    # M6
    df <- df[c(1:5),]
  }
  
  return(df)
})

# for OPC, select term
godf.ls <- gores.ls %>% imap(~{
  #ego2 <- clusterProfiler::simplify(.x, cutoff = 0.7, by = "p.adjust", select_fun = min)
  ego2 = setReadable(.x, "org.Hs.eg.db", "ENTREZID") 
  df <- as.data.frame(ego2)
  
  if(.y == 'T1'){
    # M4
    df <- df[c(1,2,4,5,6),]
  }
  if(.y == 'T2'){
    # M2
    df <- df[c(1,2,5,6,10),]
  }
  if(.y == 'T4'){
    # M3
    df <- df[c(1,2,3,5,8),]
    
  }
  if(.y == 'T5'){
    # M6
    df <- df[c(1,4,6,8,9),]
  }
  
  return(df)
})



## Section: visu by barplot
##################################################


# simplify and visu
gp.ls <- godf.ls %>% imap(~{
  df <- .x
  mods <- .y
  mods.color <- mod_colors[.y]
  
  
  
  
  # Prepare label: GO term + ID
  #df$TermLabel <- paste0(df$Description, "\n(", df$ID, ")")
  df$TermLabel <- df$Description
  #df <- df[which(df$TermLabel != 'cytoplasmic translation'),]
  
  # You can also optionally wrap text to fit better
  df$TermLabel <- stringr::str_wrap(df$TermLabel, width = 40)
  
  # Order by p.adjust or log score
  df <- df %>%
    mutate(logScore = -log10(p.adjust)) %>%
    arrange(desc(logScore)) %>%
    #slice_head(n = 20) %>%  # top 10 terms
    mutate(TermLabel = factor(TermLabel, levels = rev(TermLabel)))  # maintain order
  
  # Plot
  g <- ggplot(df, aes(x = logScore, y = TermLabel)) +
    geom_bar(stat = "identity", fill = mods.color, width = 0.8) +
    geom_text(
      aes(label = TermLabel),
      x=0.2, color='black', size=2.5, hjust='left'
    ) +
    scale_x_continuous(expand = c(0, 0)) +
    coord_cartesian(xlim = c(0, ifelse(max(df$logScore) > 10, 10, NA) ))+
    labs(
      title = paste0(mods, " in ", celltype.sel),
      x = "Enrichment -log10(p.adjust)",
      y = NULL
    ) +
    theme_classic()+
    theme(
      aspect.ratio = 1/1.35,
      panel.grid.major=element_blank(),
      panel.grid.minor=element_blank(),
      legend.title = element_blank(),
      axis.ticks.y=element_blank(),
      axis.text.y=element_blank(),
      plot.title = element_text(hjust = 0.5),
      axis.line.y=element_blank(),axis.text.x = element_text(colour = 'black')
    )
  
  return(g)
})


pdf(paste0('result/fig2/N2_hub_GO_selectedTerm_visu/Selected_modules_selected_GOterm_BP_', celltype.sel, '_barplot.pdf'),
    height = 2.2, width = 2.2*1.35*length(gp.ls))
grid.arrange(grobs = gp.ls, ncol = length(gp.ls))
dev.off()








## Section: check temporal gex
##################################################
gn.sel <- godf.ls %>% map(~{
  df <- .x
  gn.vec <- unique(unlist(str_split(df$geneID, '/')))
  return(gn.vec)
})


source('../Functions/Seuart/Custom_theme.R')
source('../Functions/Seuart/BV_colorpalette.R')
pal.celltype['L23IT'] <- pal.celltype['L2/3 IT']
pal.celltype['L4IT'] <- pal.celltype['L4 IT']
pal.celltype['L5IT'] <- pal.celltype['L5 IT']
pal.celltype['L6IT'] <- pal.celltype['L6 IT']
pal.celltype['L56NP'] <- pal.celltype['L5/6 NP']
pal.celltype['L6CT'] <- pal.celltype['L6 CT']


source('../BrainVar2-RNA/script/genemodule/Function_visu_temporalGEX_threedatasets.R')
source('../BrainVar2-RNA/script/genemodule/Function_visu_temporalGEX.R')
combined.sc <- readRDS('../BrainVar2-RNA/data/gex-matrix/WangHerringMa_combined_humanPFC_celltypev2_lineagepseudobulk_seurat_D250325.rds')


unlist(lapply(gn.sel, length))
celltype.sel.md <- 'L2/3 IT'


gn.sel %>% imap(~{
  gn.vec <- .x
  mods <- .y
  
  pdf(paste0('result/fig2/N2_hub_GO_selectedTerm_visu/Selected_modules_selected_GOterm_BP_', celltype.sel, '_', mods,  '_gex.pdf'), 
      width = 3.5*4, height = 3.5)
  gn.vec %>% map(~{
    g1 <- temporalGEX_donorcelltype(gn.ofi =.x,  sel.lineage = celltype.sel.md, facet = F)
    if(.x %in% rownames(combined.sc)){
      g2 <- temporalGEX_donorcelltype(gn.ofi =.x,  sel.lineage = celltype.sel.md, facet = F, combined = combined.sc)
    }else{
      g2 <- ggplot() + 
        theme_void() 
    }
    if(.x %in% rownames(combined.kang)){
      g3 <-
        temporalGEX_brainspan(
          gn.ofi = .x,
          gn.name = paste0(.x, ' Kang DFC'),
          combined = combined.kang,
          method = 'avg',
          plot.type = 'area',
          sel.region = 'DFC', 
          addperiod = T
        )
    }else{
      g3 <- ggplot() + theme_void() 
    }
    
    if(.x %in% rownames(combined.li)){
      g4 <-
        temporalGEX_brainspan(
          gn.ofi = .x,
          gn.name = paste0(.x, ' Li DFC'),
          combined = combined.li,
          method = 'avg',
          plot.type = 'area',
          sel.region = 'DFC', 
          addperiod = T
        ) 
    }else{
      g4 <- ggplot() + theme_void() 
    }
    
    
    
    grid.arrange(grobs = list(g1,g2,g3,g4), ncol = 4)
    
  })
  dev.off()
})




## Section: network for selected modules
##################################################


lapply(1:length(gores.ls), function(x){
  ego2 <- gores.ls[[x]]
  df <- godf.ls[[x]]
  ego2@result <- df
  
  mod <- trend.sel[x]
  
  
  pdf(paste0('result/fig2/N2_hub_GO_selectedTerm_visu/Selected_modules_selected_GOterm_BP_', celltype.sel, '_network_', mod,'.pdf'),
      width = 7.5, height = 5.5)
  print(cnetplot(ego2, color_category='#FF7F0EFF', 
           color_gene='steelblue'))
  dev.off()
  
})

