############################################################
## Project: bvar
## Script: check co-expression of rarb/thrb in human/macaque/mouse
## Description: 
## Date: April 29, 2026
## Author: Yuting Liu
############################################################


## Section: set env
############################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RA")


library(Seurat)
library(ggplot2)

source('../Functions/Seuart/BV_colorpalette.R')
source('../Functions/Seuart/Custom_theme.R')


## Section: load data
############################################################
combined = readRDS('../BrainVar2-RNA/data/whole_dataset_files/seurat_obj/BV_P8_seurat_D250801.rds')
combined$celltype_v1[which(combined$celltype_v1 == 'L6 IT Car3')] = 'L6 IT'



# meta visu
g1 = DimPlot(combined, group.by = 'celltype_v1', reduction = 'umap.mnn', raster = F, pt.size = 0.001, cols = pal.celltype, label = F) + theme_blank()
png('results/co-expression/N1_coexp_human/Human_bvar_period10_meta_umap.png', width = 4, height = 4, unit = 'in', res = 300)
g1
dev.off()

g11 = DimPlot(combined, group.by = 'celltype_v1', reduction = 'umap.mnn', raster = F, pt.size = 0.001, cols = pal.celltype, label = T) 
png('results/co-expression/N1_coexp_human/Human_bvar_period10_meta_umap_wlegend.png', width = 8, height = 4, unit = 'in', res = 300)
g11
dev.off()





pal_purple <- c(
  "grey85",  
  "#F6E1E1", "#F4A3B4", "#D81B60", "#7A0177"
)



g1 = FeaturePlot(
  combined,
  c('RARB'),
  order = T,
  reduction = 'umap.mnn',
  raster = F,
  pt.size = 0.001
) + scale_color_gradientn(colours = pal_purple) + theme_blank()

g2 = FeaturePlot(
  combined,
  c('RARB'),
  order = T,
  reduction = 'umap.mnn',
  raster = F,
  pt.size = 0.001
) + scale_color_gradientn(colours = pal_purple)

png('results/co-expression/N1_coexp_human/Human_bvar_period10_rarb_gex.png', width = 4, height = 4, unit = 'in', res = 300)
g1
dev.off()

png('results/co-expression/N1_coexp_human/Human_bvar_period10_rarb_gex_wlegend.png', width = 6, height = 4, unit = 'in', res = 300)
g2
dev.off()


pal_green <- c(
   c('grey85', rev(paletteer_c("grDevices::YlGnBu", 5)))
)

#pal_green <- c(
#  c('grey85',  paletteer_c("ggthemes::Blue", 4))
#)


#pal_green <- c('grey85', rev(paletteer_c("grDevices::Blues", 5)))
g1 = FeaturePlot(
  combined,
  c('THRB'),
  order = T,
  reduction = 'umap.mnn',
  raster = F,
  pt.size = 0.001
) + scale_color_gradientn(colours = pal_green) + theme_blank()

g2 = FeaturePlot(
  combined,
  c('THRB'),
  order = T,
  reduction = 'umap.mnn',
  raster = F,
  pt.size = 0.001
) + scale_color_gradientn(colours = pal_green)

png('results/co-expression/N1_coexp_human/Human_bvar_period10_thrb_gex.png', width = 4, height = 4, unit = 'in', res = 300)
g1
dev.off()

png('results/co-expression/N1_coexp_human/Human_bvar_period10_thrb_gex_wlegend.png', width = 6, height = 4, unit = 'in', res = 300)
g2
dev.off()




g2 = FeaturePlot(combined, c('RARB', 'THRB'), order = T, blend = T, reduction = 'umap.mnn', raster = F, pt.size = 0.001,  cols = c(
  "lightgrey",   # no/low expression
  pal_purple[4],     # gene1 only, magenta/pink
  pal_green[5]     # gene2 only, blue
)) & theme_blank()

png('results/co-expression/N1_coexp_human/Human_bvar_period8_coexp_umap.png', width = 6*4, height = 6, unit = 'in', res = 300)
g2
dev.off()


## Section: co-expression barplot
############################################################
library(Seurat)
library(dplyr)
library(ggplot2)
library(tidyr)

genes <- c("RARB", "THRB")

df <- FetchData(
  combined,
  vars = c(genes, "celltype_v1")
)

df_sum <- df %>%
  dplyr::mutate(
    RARB_pos = RARB > 1,
    THRB_pos = THRB > 1,
    group = dplyr::case_when(
      RARB_pos & THRB_pos  ~ "RARB+/THRB+",
      RARB_pos & !THRB_pos ~ "RARB+ only",
      !RARB_pos & THRB_pos ~ "THRB+ only",
      TRUE                 ~ "RARB-/THRB-"
    )
  ) %>%
  dplyr::count(celltype_v1, group, name = "n") %>%
  dplyr::group_by(celltype_v1) %>%
  dplyr::mutate(
    percent = n / sum(n) * 100
  ) %>%
  dplyr::ungroup()

df_sum <- df_sum[which(df_sum$celltype_v1 %in% setdiff(names(pal.celltype), c('IT-Immature', 'NonIT-Immature', 'Sst Chodl', 'SMC'))),]
df_sum$group <- factor(
  df_sum$group,
  levels = rev( c("RARB-/THRB-", "RARB+ only", "THRB+ only", "RARB+/THRB+"))
)

df_sum$celltype_v1 <- factor(df_sum$celltype_v1, levels = names(pal.celltype))
df_sum = df_sum[which(df_sum$celltype_v1 %in% names(pal.celltype)[c(5:8,11:14)]),]

g = ggplot(df_sum, aes(x = celltype_v1, y = percent, fill = group)) +
  geom_bar(
    stat = "identity",
    width = 0.75,
    linewidth = 0.25
  ) +
  scale_fill_manual(values = c(
    "RARB-/THRB-" = "grey85",
    "RARB+ only"  = '#FE6D7C',
    "THRB+ only"  ='#219EBC',
    "RARB+/THRB+" = '#6A4C93'
  )) +
  scale_y_continuous(
    expand = c(0, 0),
    limits = c(0, 100)
  ) +
  labs(
    x = NULL,
    y = "Percentage of cells (%)",
    fill = NULL
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    legend.position = "right"
  )


pdf('result/RA_TH_interaction/N3_RARBTHRB_coexp_human_bvar//Human_bvar_period8_coexp_barplot.pdf', width = 4, height = 3)
g
dev.off()



## Section: co-expression by class
############################################################
plot_coexp_class <- function(
    seu,
    gene1,
    gene2,
    cutoff1,
    cutoff2,
    assay = NULL,
    layer = "data",
    reduction = "umap",
    dims = c(1, 2),
    point.size = 1.2,
    alpha = 0.9,
    reverse.y = FALSE,
    col.none = "#E6E6E6",
    col.gene1 = "#D95A87",
    col.gene2 = "#1FA8B8",
    col.both = "#7B3",
    title = NULL
) {
  
  requireNamespace("Seurat", quietly = TRUE)
  requireNamespace("ggplot2", quietly = TRUE)
  requireNamespace("dplyr", quietly = TRUE)
  
  if (!is.null(assay)) {
    DefaultAssay(seu) <- assay
  }
  
  # Check genes
  genes.missing <- setdiff(
    c(gene1, gene2),
    rownames(seu[[DefaultAssay(seu)]])
  )
  
  if (length(genes.missing) > 0) {
    stop(
      "The following genes were not found in assay ",
      DefaultAssay(seu),
      ": ",
      paste(genes.missing, collapse = ", ")
    )
  }
  
  # Check reduction
  if (!reduction %in% Reductions(seu)) {
    stop(
      "Reduction '", reduction, "' was not found. Available reductions: ",
      paste(Reductions(seu), collapse = ", ")
    )
  }
  
  # Get expression
  expr <- FetchData(
    object = seu,
    vars = c(gene1, gene2),
    layer = layer
  )
  
  expr[[gene1]][is.na(expr[[gene1]])] <- 0
  expr[[gene2]][is.na(expr[[gene2]])] <- 0
  
  # Get dimensional-reduction coordinates
  coord <- Embeddings(
    object = seu,
    reduction = reduction
  )
  
  if (length(dims) != 2) {
    stop("`dims` must contain exactly two dimensions, for example c(1, 2).")
  }
  
  if (any(dims > ncol(coord)) || any(dims < 1)) {
    stop(
      "Invalid `dims`. Reduction '", reduction,
      "' contains ", ncol(coord), " dimensions."
    )
  }
  
  coord <- coord[, dims, drop = FALSE]
  colnames(coord) <- c("dim1", "dim2")
  
  # Keep cells shared between expression and embedding matrices
  cells.use <- intersect(rownames(coord), rownames(expr))
  
  if (length(cells.use) == 0) {
    stop("No matching cells were found between expression and reduction data.")
  }
  
  coord <- coord[cells.use, , drop = FALSE]
  expr <- expr[cells.use, , drop = FALSE]
  
  df <- cbind(
    as.data.frame(coord),
    as.data.frame(expr)
  )
  
  df$coexp_group <- dplyr::case_when(
    df[[gene1]] >= cutoff1 & df[[gene2]] >= cutoff2 ~
      paste0(gene1, "+", gene2),
    
    df[[gene1]] >= cutoff1 & df[[gene2]] < cutoff2 ~
      paste0(gene1, " only"),
    
    df[[gene1]] < cutoff1 & df[[gene2]] >= cutoff2 ~
      paste0(gene2, " only"),
    
    TRUE ~ "None"
  )
  
  group.levels <- c(
    "None",
    paste0(gene1, " only"),
    paste0(gene2, " only"),
    paste0(gene1, "+", gene2)
  )
  
  df$coexp_group <- factor(
    df$coexp_group,
    levels = group.levels
  )
  
  cols.use <- c(
    "None" = col.none,
    setNames(col.gene1, paste0(gene1, " only")),
    setNames(col.gene2, paste0(gene2, " only")),
    setNames(col.both, paste0(gene1, "+", gene2))
  )
  
  if (is.null(title)) {
    title <- paste0(
      gene1, " / ", gene2,
      " co-expression\n",
      gene1, " cutoff = ", cutoff1,
      "; ", gene2, " cutoff = ", cutoff2
    )
  }
  
  p <- ggplot(
    df,
    aes(x = dim1, y = dim2)
  ) +
    geom_point(
      aes(color = coexp_group),
      size = point.size,
      alpha = alpha
    ) +
    scale_color_manual(
      values = cols.use,
      name = NULL,
      drop = FALSE
    ) +
    coord_fixed() +
    theme_void() +
    ggtitle(title) +
    theme(
      plot.title = element_text(
        face = "bold.italic",
        size = 16
      ),
      legend.position = "none"
    )
  
  if (reverse.y) {
    p <- p + scale_y_reverse()
  }
  
  return(p)
}


p <- plot_coexp_class(
  seu = combined,
  gene1 = "RARB",
  gene2 = "THRB",
  cutoff1 = 1,
  cutoff2 = 1,
  point.size = 0.01,
  title = '', 
  reduction = 'umap.mnn'
)


png('result/RA_TH_interaction/N3_RARBTHRB_coexp_human_bvar//Human_bvar_period8_rarbthrb_coexp_byclass_umap.png', 
    width = 8, height = 8, unit = 'in', res = 300)
p
dev.off()
