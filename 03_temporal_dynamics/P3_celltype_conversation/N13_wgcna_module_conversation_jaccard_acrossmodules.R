## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA")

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
# Aim: check the overlap of all modules btw two cell types


## Section: load hub genes
##################################################
celltype.sel <- c('L23IT', 'L4IT', 'L5IT', 'L6IT', 'L56NP', 'L6CT', 'L6b',
                  'Pvalb','Sst',  'Lamp5', 'Vip', 
                  'OPC', 'Astrocyte',  'Micro')



# get hub genes
modules.ls <- celltype.sel %>% map(~{
  df <- readRDS(paste0('data/genemodule/WGCNA_modules/', .x, '_mfuzzclusering_seurat_wgcna_modules_D250316.rds'))
  
  return(df)
})
names(modules.ls) <- celltype.sel

n_hubs <- 200
deg_lists <- modules.ls %>% map(~{
  modules <- .x
  mods <- paste0('M', 1:10)
  
  hub_df <- do.call(rbind, lapply(mods, function(cur_mod) {
    cur <- subset(modules, module == cur_mod)
    cur <- cur[, c("gene_name", "module", paste0("kME_", 
                                                 cur_mod))]
    names(cur)[3] <- "kME"
    cur <- dplyr::arrange(cur, desc(kME))
    cur %>% dplyr::slice_max(n = n_hubs, order_by = kME)
  }))
  rownames(hub_df) <- 1:nrow(hub_df)
  hub_df$module <- mgsub::mgsub(as.character(hub_df$module), 
                                pattern = paste0('M',1:10), 
                                replacement = paste0('T', c(8,2,4,1,7,5,6,3,9,10)))
  hub.ls <- split(hub_df$gene_name, f = hub_df$module)
  hub.ls <- hub.ls[paste0('T', 1:10)]
  return(hub.ls)
})
names(deg_lists) <- celltype.sel



## Section: load data
##################################################
# Load required packages
library(gridExtra)
library(grid)
library(ComplexHeatmap)
library(circlize)


# Choose two cell types
# Define target and comparison cell types
ct1 <- "L23IT"
ct2_list <- c("L4IT", "L5IT", "L6IT", "L6CT", "L6b")

# Initialize list to hold Jaccard matrices
jaccard_list <- list()

# Extract L23IT gene sets once
gs1 <- deg_lists[[ct1]]

# Loop through each comparison cell type
for (ct2 in ct2_list) {
  gs2 <- deg_lists[[ct2]]
  
  # Initialize matrix for this pair
  mat <- matrix(NA, nrow = length(gs1), ncol = length(gs2),
                dimnames = list(names(gs1), names(gs2)))
  
  # Compute Jaccard index for each gene set pair
  for (i in names(gs1)) {
    for (j in names(gs2)) {
      intersection <- length(intersect(gs1[[i]], gs2[[j]]))
      union <- length(union(gs1[[i]], gs2[[j]]))
      mat[i, j] <- intersection / union
    }
  }
  
  jaccard_list[[ct2]] <- mat  # Store the matrix
}



# Generate heatmaps for all 10 modules
heatmap_list <- list()

for (ct2 in names(jaccard_list)) {
  mat <- jaccard_list[[ct2]]
  
  heatmap_list[[ct2]] <- Heatmap(mat,
                                 name = "Jaccard Index",
                                 col = colorRamp2(c(0, 0.75), c("white", "steelblue")),
                                 row_title = ct1,
                                 column_title = ct2,
                                 cluster_rows = FALSE,
                                 cluster_columns = FALSE)
}



library(gridExtra)
library(grid)

library(gridGraphics)
library(gridExtra)

# Grab grobs by evaluating draw() inside grid.grabExpr
grob_list <- lapply(heatmap_list, function(hm) {
  grid.grabExpr(draw(hm))
})

# Arrange them in a grid layout (e.g., 2 rows × 3 columns)
do.call(grid.arrange, c(grob_list, ncol = 3))


