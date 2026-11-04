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
celltype.sel <- c('L23IT', 'L4IT', 'L5IT', 'L6IT', 'L56NP', 'L6CT', 'L6b',
                  'Pvalb','Sst',  'Lamp5', 'Vip', 
                   'OPC',  'Micro')

# gene expression matrix, library-pseudobulk
obj.ls <- celltype.sel %>% map(~{
  celltype <- .x
  combined <- readRDS(paste0('data/genemodule/lineage-seurat/', celltype, '_allperiods_pseudobulk_library_seurat_D250308.rds'))
  combined <- subset(combined, subset = library %ni% c('00374N', '00389N', 'H515DFCm1','H515DFCm2',
                                                       'H463DFCm', 'H511DFCm', 'H817DFCm1', 'H470DFCm', 'H619DFCm',
                                                       'H332DFCm', 'H594DFCm'))
  return(combined)
})
names(obj.ls) <- celltype.sel





## Section: gene expression dynamic visu
##################################################
#celltype <- 'L23IT'
#combined <- obj.ls[[celltype]]
#deg <- deg.ls[[celltype]]
#PlotExp(combined, deg, celltype)


PlotExp <- function(seurat_obj, deg, gtitle, facet = T, addperiod = T, module_name = NULL){
  # Load required packages
  library(dplyr)
  
  # get the average expression for each module
  ME_matrix <- AddModuleScore(seurat_obj, features = deg, name = 'Modules')
  
  # Extract module eigengene (ME) matrix
  ME_matrix <- as.matrix(ME_matrix@meta.data[, grep('Modules', colnames(ME_matrix@meta.data))])
  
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
  df$gene <- factor(df$gene, levels = paste0('Modules',1:length(unique(df$gene))))
  
  if(!is.null(module_name)){
    df <- df[which(df$gene == module_name),]
  }else{
    module_name = ""
  }
  
  
  # periods
  annotation_data <- expand.grid(gene = unique(df$gene), x = midpoints) %>%
    mutate(y = max(df$ME)*0.9, label = rep(midpoint_labels, each = length(unique(df$gene))))
  
  # module colors
  # Create an empty list to store data
  df_list <- lapply(names(deg), function(module) {
    data.frame(gene = deg[[module]], module = module, stringsAsFactors = FALSE)
  })
  
  # Combine all module-specific dataframes into one
  modules <- do.call(rbind, df_list)
  modules$module <- str_replace_all(modules$module, 'M', 'Modules')
  
  #mod_colors <- paletteer_d("ggsci::category10_d3")[1:length(unique(df$gene))]
  mod_colors <- viridis::viridis(length(unique(df$gene)), option = "D") 
  mod_colors <- setNames(mod_colors, unique(modules$module))
  
  
  # Create a mapping of module names to the number of genes in each module
  module_gene_counts <- as.data.frame(table(modules$module)) %>%
    rename(module = Var1, gene_count = Freq) %>%
    mutate(title = paste0(module, ":", gene_count))  # Format as "module:gene_count"
  
  # Merge with df to ensure each facet has the correct title
  df <- df %>%
    left_join(module_gene_counts, by = c("gene" = "module"))
  
  
  # Base plot
  g <- ggplot(df, aes(x = age, y = ME, fill = gene)) +
    geom_smooth(method = 'gam', se = TRUE, aes(color = gene)) +
    geom_point(size = 1, aes(color = gene)) +
    scale_x_continuous(limits = c(log2(10 * 7), log2(100 * 365 + 38 * 7)), expand = c(0, 0.1)) +
    scale_fill_manual(values = mod_colors) +
    scale_color_manual(values = mod_colors) +
    geom_vline(xintercept = intercepts[-16], linetype = "dashed", color = "gray25", size = 0.25) +
    geom_vline(xintercept = 8.055282, linetype = "solid", color = "gray25", size = 0.25) +
    xlab("log2(PCD)") +
    ylab("Normalized Counts") +
    theme_bw() +
    theme(
      legend.position = 'none',
      panel.grid = element_blank(),
      axis.ticks.x = element_blank(),
      aspect.ratio = 1 / 1.5
    ) +
    ggtitle(paste0(gtitle, ": ", length(unlist(deg)) ))
  
  # Apply facet wrap with updated module titles
  if (facet) {
    g <- g + facet_wrap(~title, scales = "free_y", ncol = 1) + NoLegend()
  }
  
  # Add period annotations if specified
  if (addperiod && !is.null(annotation_data)) {
    g <- g + geom_text(data = annotation_data, aes(x = x, y = y, label = label), color = "black", size = 2.5)
  }
  
  return(g)
}


# DEG module assignment
deg.ls <- readRDS('data/genemodule/mfuzz_clustering/TemporalDEG_mfuzzclustering_geneassignment_woAstrocyte_cluster9.rds')


gp.ls <- 1:length(celltype.sel) %>% map(~{
  g <- PlotExp(obj.ls[[.x]], deg.ls[[.x]], celltype.sel[.x])
  return(g)
})

pdf('result/genemodule/N5_temporal_DEG_clustering_select_clusternumber/TemporalDEG_mfuzzclustering_gex_allcelltype_cluster9.pdf',
    width = 28, height = 20)
grid.arrange(grobs = gp.ls, ncol = length(celltype.sel))
dev.off()




## Section: GO visu
##################################################

# Load necessary libraries
library(clusterProfiler)
library(org.Hs.eg.db)  # Use correct organism database
library(enrichplot)  # For dotplot visualization
library(ggplot2)
library(dplyr)


deg.ls <- readRDS('data/genemodule/mfuzz_clustering/TemporalDEG_mfuzzclustering_geneassignment_combined_cluster10.rds')

# Assume `deg.ls` is a list where each element (cell type) contains gene sets (M1-M10)
gene_set_names <- names(deg.ls[[1]])  # Extract gene set names (M1 to M10)

# Function to perform `compareCluster()` for a given gene set across all cell types
perform_compare_cluster <- function(gene_set) {
  # Create a list of gene sets per cell type for the given gene set (M1, M2, ..., M10)
  gene_list_per_cell_type <- lapply(names(deg.ls), function(cell_type) {
    deg.ls[[cell_type]][[gene_set]]
  })
  
  # Name the list with cell type names
  names(gene_list_per_cell_type) <- names(deg.ls)
  
  # Remove NULL or empty entries
  gene_list_per_cell_type <- gene_list_per_cell_type[!sapply(gene_list_per_cell_type, is.null)]
  
  # Convert gene symbols to Entrez IDs for each cell type
  gene_list_per_cell_type <- lapply(gene_list_per_cell_type, function(genes) {
    entrez_ids <- bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
    return(entrez_ids$ENTREZID)
  })
  
  # Remove cell types with no valid Entrez IDs
  gene_list_per_cell_type <- gene_list_per_cell_type[!sapply(gene_list_per_cell_type, is.null)]
  
  # Run `compareCluster()` for GO Biological Process enrichment
  compare_result <- compareCluster(geneClusters = gene_list_per_cell_type, 
                                   fun = "enrichGO", 
                                   OrgDb = org.Hs.eg.db, 
                                   ont = "BP", 
                                   pAdjustMethod = "BH", 
                                   pvalueCutoff = 0.05)
  
  # Generate dot plot visualization
  g <- dotplot(compare_result, showCategory = 10) + 
    ggtitle(paste("GO Enrichment for Gene Set", gene_set))
  return(g)
}



# Perform GO analysis for all gene sets and store plots
pdf('result/genemodule/N5_temporal_DEG_clustering_select_clusternumber/TemporalDEG_mfuzzclustering_m10_GO_allcelltype.pdf', width = 18, height = 18)
gene_set_names %>% map(~{
  g <- perform_compare_cluster(.x)
  print(g)
})
dev.off()


## Section: GO per cell type per cluster
##################################################
deg.ls <- readRDS('data/genemodule/mfuzz_clustering/TemporalDEG_mfuzzclustering_geneassignment_woAstrocyte_cluster10.rds')
deg.ls <- deg.ls$L23IT
names(deg.ls)


# Convert gene symbols to Entrez IDs for each set
gene_entrez_sets <- lapply(deg.ls, function(genes) {
  bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID
})
names(gene_entrez_sets)

# Perform GO enrichment analysis for each gene set

gores.ls <- 1:length(gene_entrez_sets) %>% map(~{
  go.res <- enrichGO(
    gene = gene_entrez_sets[[.x]],
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",  # Choose ontology: BP = Biological Process, CC = Cellular Component, MF = Molecular Function
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05
  )
  
  return(go.res)
})

names(gores.ls) <- names(gene_entrez_sets)


pdf(paste0('result/genemodule/N5_temporal_DEG_clustering_select_clusternumber/L23IT_GO_bycluster_m10.pdf'), width = 10, height = 10)
1:length(gores.ls) %>% map(~{
  
  if(nrow(gores.ls[[.x]]) >0){
    g <- dotplot(gores.ls[[.x]], showCategory = 15) + 
      ggtitle(paste("GO Enrichment M", names(gores.ls)[.x] ))
    print(g)
    
    if(nrow(gores.ls[[.x]]) > 5){
      edox2 <- pairwise_termsim(gores.ls[[.x]])
      g2 <- treeplot(edox2)
      print(g2)
    }
    
  }
  
})
dev.off()
