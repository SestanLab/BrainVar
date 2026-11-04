##################################################
## Project: bv
## Script purpose: visu cell type shared and specific trend 
## Date: July 23, 2025
## Author: Yuting Liu
##################################################  


## Section: set env
##################################################
setwd("/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2")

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


#source('script/genemodule/Function_visu_temporalGEX_threedatasets.R')
source('../BrainVar2-RNA/script/genemodule/Function_visu_temporalGEX.R')
combined.sc <- readRDS('../BrainVar2-RNA/data/gex-matrix/WangHerringMa_combined_humanPFC_celltypev2_lineagepseudobulk_seurat_D250325.rds')



## Section: load data
##################################################
celltype1 <- 'L23IT'
celltype2 <- 'L6CT'

gn.df <- openxlsx::read.xlsx('data/genemodule/L23ITvsL6CT_trendgene.xlsx')
gn.df$Trend <- str_replace_all(gn.df$Trend, 'trend', 'T')
gn.df <- gn.df[-5,]

gn.df <- gn.df[which(gn.df$Type == 'L6CT'),]


## Section: visu all trend genes
##################################################
library(Seurat)
library(dplyr)
library(ComplexHeatmap)
library(circlize)
library(paletteer)

# ---------- Helper function: scale each row to [-1, 1] ----------
rescale_matrix <- function(mat) {
  t(apply(mat, 1, function(x) {
    if (length(unique(x)) == 1) return(rep(0, length(x)))
    2 * (x - min(x)) / (max(x) - min(x)) - 1
  }))
}

# ---------- Step 1: Get all genes and metadata ----------
genes.all <- gn.df$Gene
rownames(gn.df) <- gn.df$Gene  # Ensure consistent indexing
gn.df <- gn.df[genes.all, ]

# ---------- Step 2: Get scaled expression matrices ----------
get_scaled_expr <- function(combined, lineage.sel, genes) {
  obj <- subset(combined, subset = lineage == lineage.sel)
  obj <- AggregateExpression(obj, group.by = "period", return.seurat = TRUE)
  obj <- NormalizeData(obj)
  obj <- ScaleData(obj, features = genes)
  mat <- GetAssayData(obj, layer = "scale.data")[genes, , drop = FALSE]
  mat <- mat[, match(paste0("g", 3:15), colnames(mat))]
  colnames(mat) <- paste0("P", 3:15)
  mat <- rescale_matrix(mat)
  return(mat)
}

mat.l23 <- get_scaled_expr(combined1, "L2/3 IT", genes.all)
mat.l6 <- get_scaled_expr(combined1, "L6 CT", genes.all)

# ---------- Step 3: Combine matrices ----------
colnames(mat.l23) <- paste0("L23_P", 3:15)
colnames(mat.l6) <- paste0("L6_P", 3:15)
mat.all <- cbind(mat.l23, mat.l6)

# Match row metadata
gn.df <- gn.df[rownames(mat.all), ]

# ---------- Step 4: Row annotations ----------
type_levels <- unique(gn.df$Type)
trend_levels <- unique(gn.df$Trend)

#type_colors <- setNames(c('#7F000DFF', '#00366CFF'), c('L23', 'L6CT'))
type_colors <- setNames(c('#00366CFF', '#004616FF'), c('L23', 'L6CT'))
trend_colors <- setNames(paletteer_d("ggsci::category10_d3", length(trend_levels)), trend_levels)

# Create interaction factor: Trend_Type
row_groups <- interaction(gn.df$Trend, gn.df$Type, sep = "_", drop = TRUE)

# Define the custom order: for each Trend, L2/3 IT first, then L6 CT
trend_order <- unique(gn.df$Trend)
type_order <- c("L23", "L6CT")
group_levels <- as.vector(t(outer(trend_order, type_order, paste, sep = "_")))

# Re-factor with desired order
row_groups <- factor(row_groups, levels = group_levels)

# Row annotation (same as before)
row_anno <- rowAnnotation(
  Trend = factor(gn.df$Trend, levels = trend_order),
  Type = factor(gn.df$Type, levels = type_order),
  col = list(
    Trend = trend_colors,
    Type = type_colors
  ),
  show_annotation_name = TRUE,
  annotation_name_side = "top"
)

# Split combined matrix into L2/3 and L6CT matrices
mat_l23 <- mat.all[, grepl("^L23_", colnames(mat.all))]
mat_l6ct <- mat.all[, grepl("^L6_", colnames(mat.all))]
# Define color palettes
col_fun_l23 <- rev(paletteer_c("grDevices::Reds 2", 30))
col_fun_l6ct <- rev(paletteer_c("grDevices::Blues 3", 30))

# Define color palettes
col_fun_l23 <- rev(paletteer_c("grDevices::Blues", 30))
col_fun_l6ct <- rev(paletteer_c("grDevices::Greens", 30))

col_fun_l6ct = c(
  "grey85",  
  paletteer_c("grDevices::Greens", 5)[2]
)
col_fun_l23 <- c(
  c('grey85', rev(paletteer_c("grDevices::YlGnBu", 5))[4])
)
# ---------- Step 5: Draw combined heatmap ----------

# Create heatmaps
ht_l23 <- Heatmap(
  mat_l23,
  name = "L2/3 IT",
  cluster_columns = FALSE,
  cluster_rows = FALSE,
  #show_row_names = FALSE,
  show_row_names = T,
  column_names_rot = 45,
  col = colorRamp2(seq(-1, 1, length.out = length(col_fun_l23)), col_fun_l23),
  row_split = row_groups,
  left_annotation = row_anno,
  row_title_rot = 0
)

ht_l6ct <- Heatmap(
  mat_l6ct,
  name = "L6 CT",
  cluster_columns = FALSE,
  cluster_rows = FALSE,
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 9),
  row_names_side = 'right',
  column_names_rot = 45,
  col = colorRamp2(seq(-1, 1, length.out = length(col_fun_l6ct)), col_fun_l6ct),
  row_split = row_groups,
  row_title_rot = 0
)

# Draw side-by-side heatmaps
draw(ht_l23 + ht_l6ct)

pdf('result/fig3/N4_celltype_specific_trends//Crosslineage_L23ITvsL6CT_diffTrendGenes_casegene_heatmap_v5_L23IT_D261012.pdf', width = 4, height = 8)
draw( ht_l23)
dev.off()


pdf('result/fig3/N4_celltype_specific_trends//Crosslineage_L23ITvsL6CT_diffTrendGenes_casegene_heatmap_v5_L6CT_D261012.pdf', width = 4, height = 8)
draw( ht_l6ct)
dev.off()

