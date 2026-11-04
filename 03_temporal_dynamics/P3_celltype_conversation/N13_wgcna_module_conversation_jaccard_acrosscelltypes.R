## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")

library(Seurat)
library(SingleCellExperiment)
library(ArchR)
library(WGCNA)
library(hdWGCNA)
library(ggplot2)
library(dplyr)
library(enrichR)
library(paletteer)
library(gridExtra)
library(tidyverse)

source('../Functions/Seuart/Custom_theme.R')
source('../Functions/Seuart/BV_colorpalette.R')

## Section: des
##################################################
# Aim: check the overlap of modules across cell types


## Section: load hub genes
##################################################
celltype.sel <- c('L23IT', 'L4IT', 'L5IT', 'L6IT', 'L56NP', 'L6CT', 'L6b',
                  'Pvalb','Sst',  'Lamp5', 'Vip', 
                  'OPC', 'Astrocyte',  'Micro')



## Section: load data
##################################################
deg_lists <- readRDS('data/genemodule/mfuzz_clustering/TemporalDEG_mfuzzclustering_geneassignment_combined_cluster10.rds')
deg_lists %<>% map(~{
  
  names(.x) <-  mgsub::mgsub(names(.x), 
                             pattern = paste0('M',1:10), 
                             replacement = paste0('T', c(8,2,4,1,7,5,6,3,9,10)))
  .x <- .x[paste0('T',1:10)]
  return(.x)
})


# load hub genes
deg_lists <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')
deg_lists %<>% map(~{
  hub <- .x
  hub <- split(hub$gene_name, f = hub$module)
  return(hub)
})

# Load required packages
library(pheatmap)
library(gridExtra)
library(grid)

# Function to compute Jaccard Index
jaccard_index <- function(set1, set2) {
  length(intersect(set1, set2)) / length(union(set1, set2))
}

# Function to compute Jaccard matrix for a given module (e.g., "M1")
compute_jaccard_matrix <- function(deg_lists, module) {
  # Extract the module from each cell type
  module_genes <- lapply(deg_lists, function(cell_type) cell_type[[module]])
  
  # Get cell type names
  cell_types <- names(module_genes)
  n <- length(cell_types)
  
  # Initialize Jaccard similarity matrix
  jaccard_matrix <- matrix(0, nrow = n, ncol = n, dimnames = list(cell_types, cell_types))
  
  # Compute Jaccard similarity for all pairs
  for (i in 1:n) {
    for (j in 1:n) {
      jaccard_matrix[i, j] <- jaccard_index(module_genes[[i]], module_genes[[j]])
    }
  }
  
  return(jaccard_matrix)
}

# Generate heatmaps for all 10 modules
module_names <- paste0("T", 1:10)
heatmap_list <- list()

for (module in module_names) {
  jaccard_matrix <- compute_jaccard_matrix(deg_lists, module)
  
  # Create a heatmap
  heatmap_list[[module]] <- pheatmap(
    jaccard_matrix,
    #color = colorRampPalette(c("white", "red"))(100),
    color = colorRampPalette(c("#F1F1F1", "black"))(100),
    breaks = seq(0, 1, length.out = 101),  # Ensure breaks cover full [0,1] range
   # display_numbers = TRUE,
   border_color = NA,
   cellwidth = 15,
   cellheight = 15,
    main = paste("Jaccard Similarity of", module),
    silent = TRUE,
    legend_breaks = seq(0, 1, 0.2)  # Set visible legend values (0, 0.2, ..., 1)
  )
  
}

pdf('result/genemodule/N13_wgcna_module_conversation_jaccard/Hub200Gene_overlap_btwcelltype_heatmap_v2.pdf', 
    width = 5*2, height = 5*5)
# Arrange all heatmaps into a single plot
grid.arrange(grobs = lapply(heatmap_list, function(x) x$gtable), 
             ncol = 2, 
             nrow = 5,
             top = "Jaccard Similarity Across Cell Types for hub200")
dev.off()



## Section: compared jarccard index
##################################################

jaccard.ls <- module_names %>% map(~{
  module <- .x
  jaccard_matrix <- compute_jaccard_matrix(deg_lists, module)
  #diag(jaccard_matrix) <- NA
  
  upper_vals <- jaccard_matrix[upper.tri(jaccard_matrix)]
  
  # within ExN
  #mat1 <- jaccard_matrix[1:7,1:7]
  #upper_vals1 <- mat1[upper.tri(mat1)]
  
  # within InN
  #mat2 <- jaccard_matrix[8:11,8:11]
  #upper_vals2 <- mat2[upper.tri(mat2)]
  
  # within glial
  #mat3 <- jaccard_matrix[12:14,12:14]
  #upper_vals3 <- mat3[upper.tri(mat3)]
  
  
  
  return(upper_vals)
})
names(jaccard.ls) <- module_names



# Convert list to data frame (long format)
df_jaccard <- stack(jaccard.ls)
colnames(df_jaccard) <- c("Jaccard", "Module")

# Plot
g <- ggplot(df_jaccard, aes(x = Module, y = Jaccard)) +
  geom_boxplot(color = "#3FA4D9", outliers = F) +
  #geom_jitter(shape=16, position=position_jitter(0.2), color = "#3FA4D9", size = 1) +
  labs(title = "Jaccard Index per Module",
       x = "Module",
       y = "Jaccard Index") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), aspect.ratio = 1/1.5) 


pdf('result/genemodule/N13_wgcna_module_conversation_jaccard/Hub200Gene_overlap_btwcelltype_jaccarindex_boxplot.pdf', 
    width = 5, height = 3)
g
dev.off()
