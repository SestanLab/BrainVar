##################################################
## Project: bv fig1
## Script purpose: check gex of example genes for specific biological process
## Date: October 01, 2025
## Author: Yuting Liu
##################################################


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
names(pal.period) = paste0('P', names(pal.period))



## Section: load module hub genes 
############################################################
hub.ls <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')
hub.df <- hub.ls$L23IT
hub.df <- hub.df[which(hub.df$module %in% paste0('T', 1:5)),]


combined = readRDS('data/genemodule/lineage-seurat/L23IT_allperiods_pseudobulk_library_seurat_D250308.rds')
combined$period = paste0('P', combined$period)

## Section: visu top 50 genes per treand, avg by period
############################################################
library(Seurat)
library(dplyr)
library(ComplexHeatmap)
library(circlize)
library(paletteer)
library(grid)

# ----------------------------
# settings
# ----------------------------
period.level <- paste0('P', 3:15)
top.n <- 50

# pal.period should be a named vector:
# names(pal.period) = as.character(3:15)
# Example:
# pal.period <- setNames(paletteer_d("ggsci::default_igv", length(period.level)), period.level)

# ----------------------------
# 1. subset top 20 hub genes per module
# ----------------------------
hub.top <- hub.df %>%
  filter(module %in% paste0("T", 1:5)) %>%   # remove empty T6-T10
  group_by(module) %>%
  arrange(desc(kME), .by_group = TRUE) %>%
  slice_head(n = top.n) %>%
  ungroup()

genes.use <- unique(hub.top$gene_name)

# keep genes present in Seurat object
genes.use <- genes.use[genes.use %in% rownames(combined)]

hub.top <- hub.top %>%
  filter(gene_name %in% genes.use) %>%
  mutate(
    module = factor(module, levels = paste0("T", 1:5)),
    gene_name = factor(gene_name, levels = genes.use)
  )

# ----------------------------
# 2. calculate average expression per period
# ----------------------------
Idents(combined) <- factor(combined$period, levels = period.level)

avg.exp <- AverageExpression(
  combined,
  features = genes.use,
  group.by = "period",
  assays = "RNA",
  slot = "data"
)$RNA

# make sure columns are P3-P15 order
avg.exp <- avg.exp[, period.level, drop = FALSE]

# ----------------------------
# 3. scale by gene / row
# ----------------------------
mat <- as.matrix(avg.exp)

mat.z <- t(scale(t(mat)))
mat.z[is.na(mat.z)] <- 0

# keep row order based on hub.top
gene.order <- hub.top$gene_name
mat.z <- mat.z[as.character(gene.order), period.level, drop = FALSE]

row.split <- hub.top$module
names(row.split) <- as.character(hub.top$gene_name)

# ----------------------------
# 4. annotations
# ----------------------------
pal.period <- pal.period[period.level]

ha.col <- HeatmapAnnotation(
  Period = factor(period.level, levels = period.level),
  col = list(Period = pal.period),
  annotation_name_side = "left"
)

# heatmap color
hm.cols <- as.character(rev(paletteer_c("grDevices::YlGnBu", 30)))

col.fun <- colorRamp2(
  seq(-2, 2, length.out = length(hm.cols)),
  hm.cols
)

# ----------------------------
# 5. plot heatmap
# ----------------------------
ht <- Heatmap(
  mat.z,
  name = "Z-score",
  col = col.fun,
  
  top_annotation = ha.col,
  
  cluster_columns = FALSE,
  column_order = period.level,
  
  row_split = row.split,
  cluster_rows = TRUE,
  cluster_row_slices = FALSE,
  
  show_row_names = FALSE,
  row_names_gp = gpar(fontsize = 7),
  show_column_names = TRUE,
  column_names_rot = 0,
  show_row_dend = FALSE,
  
  row_title_gp = gpar(fontsize = 11, fontface = "bold"),
  column_title = "Average expression across periods",
  column_title_gp = gpar(fontsize = 12, fontface = "bold"),
  
  heatmap_legend_param = list(
    title = "Expression\nZ-score",
    at = c(-2, 0, 2)
  )
)

draw(ht)

pdf('result/fig1/N9_visu_trendgenes_givencelltype_heatmap/L23IT_top50hub_period_avgexp_heatmap.pdf', width = 4, height = 4.5)
draw(ht)
dev.off()





