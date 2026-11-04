############################################################
## Project: bvar
## Script: clean public macaque sn and spatial data
## Description: 
## Date: May 01, 2026
## Author: Yuting Liu
############################################################


## Section: set env
############################################################
setwd("/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2")

library(Seurat)
library(patchwork)
library(ggplot2)

source('../Functions/Seuart/BV_colorpalette.R')


## Section: load data
############################################################
combined = readRDS('../Publicdata/Macaque/GSE305245_PFC_sn_spatial/GSE305245_macaque_spatial_0Y.rds')
DefaultAssay(combined) <- "predSCT"

# check gene names first
grep("^(THRB|RARB|NOTCH2|RORB|CUX2)$", rownames(combined), value = TRUE, ignore.case = TRUE)




pal_purple <- c(
  "grey85",  
  "#F6E1E1", "#F4A3B4", "#D81B60", "#7A0177"
)
pal_green <- c(
  c('grey85', rev(paletteer_c("grDevices::YlGnBu", 5)))
)

pal_green <- c(
  c('grey85', rev(paletteer_c("grDevices::YlGnBu", 5))[4])
)
pal_green <- c(
  c('grey85',  paletteer_c("ggthemes::Blue", 4))
)


p2 <- Seurat::SpatialFeaturePlot(
  combined,
  features = "THRB",
  images = "fov",
  #cols = pal_green,
  pt.size.factor = 0.5,
  alpha = c(0.05, 1)
) + scale_fill_gradientn(colors = pal_green) +
  ggtitle("THRB")

p1 <- SpatialFeaturePlot(
  combined,
  features = "RARB",
  images = "fov",
  pt.size.factor = 0.5,
  alpha = c(0.05, 1)
) + scale_fill_gradientn(colors = pal_purple) +
  ggtitle("RARB") 


png('results/co-expression/N4_macaque_spatial/Macaque_PFC_05Y_THRBRARB_spatial_umap_legend_v2.png', width = 10, height = 4, units = 'in', res = 300)
p1 | p2
dev.off()





p4 <- SpatialFeaturePlot(
  combined,
  features = "THRB",
  images = "fov",
  #cols = pal_green,
  pt.size.factor = 0.5,
  alpha = c(0.05, 1)
) + scale_fill_gradientn(colors = pal_green) + NoLegend()

p3 <- SpatialFeaturePlot(
  combined,
  features = "RARB",
  images = "fov",
  pt.size.factor = 0.5,
  alpha = c(0.05, 1)
) + scale_fill_gradientn(colors = pal_purple) + NoLegend()


png('results/co-expression/N4_macaque_spatial/Macaque_PFC_05Y_THRBRARB_spatial_umap_v2.png', width = 10, height = 4, units = 'in', res = 300)
p3 | p4
dev.off()


## Section: check co-expression by class
############################################################
library(Seurat)
library(ggplot2)
library(dplyr)

plot_spatial_coexp_class <- function(
    seu,
    gene1,
    gene2,
    cutoff1,
    cutoff2,
    assay = NULL,
    slot = "data",
    image = NULL,
    point.size = 1.2,
    alpha = 0.9,
    reverse.y = TRUE,
  #  col.none = "#E6E6E6",
  #  col.gene1 = "#D95A87",
  #  col.gene2 = "#7B3",
   # col.both  = "#1FA8B8",
    col.none  = "#D9D9D9",
    col.gene1 = "#C92FD7",  # THRB
    col.gene2 =  "#32C766",  # RARB
    col.both  = "#55DDE0" , # THRB+/RARB+
    title = NULL
) {
  if (!is.null(assay)) {
    DefaultAssay(seu) <- assay
  }
  
  expr <- FetchData(seu, vars = c(gene1, gene2), layer = slot)
  
  expr[[gene1]][is.na(expr[[gene1]])] <- 0
  expr[[gene2]][is.na(expr[[gene2]])] <- 0
  
  coord <- if (is.null(image)) {
    GetTissueCoordinates(seu)
  } else {
    GetTissueCoordinates(seu, image = image)
  }
  
  cn <- colnames(coord)
  
  if (all(c("imagecol", "imagerow") %in% cn)) {
    xcol <- "imagecol"
    ycol <- "imagerow"
  } else if (all(c("x", "y") %in% cn)) {
    xcol <- "x"
    ycol <- "y"
  } else if (all(c("col", "row") %in% cn)) {
    xcol <- "col"
    ycol <- "row"
  } else if (all(c("pxl_col_in_fullres", "pxl_row_in_fullres") %in% cn)) {
    xcol <- "pxl_col_in_fullres"
    ycol <- "pxl_row_in_fullres"
  } else {
    stop("Cannot find coordinate columns: ", paste(cn, collapse = ", "))
  }
  
  df <- cbind(coord, expr)
  
  df$coexp_group <- case_when(
    df[[gene1]] >= cutoff1 & df[[gene2]] >= cutoff2 ~ paste0(gene1, "+", gene2),
    df[[gene1]] >= cutoff1 & df[[gene2]] <  cutoff2 ~ paste0(gene1, " only"),
    df[[gene1]] <  cutoff1 & df[[gene2]] >= cutoff2 ~ paste0(gene2, " only"),
    TRUE ~ "None"
  )
  
  df$coexp_group <- factor(
    df$coexp_group,
    levels = c(
      "None",
      paste0(gene1, " only"),
      paste0(gene2, " only"),
      paste0(gene1, "+", gene2)
    )
  )
  
  cols.use <- c(
    "None" = col.none,
    setNames(col.gene1, paste0(gene1, " only")),
    setNames(col.gene2, paste0(gene2, " only")),
    setNames(col.both,  paste0(gene1, "+", gene2))
  )
  
  if (is.null(title)) {
    title <- paste0(
      gene1, " / ", gene2,
      " co-expression\n",
      gene1, " cutoff = ", cutoff1,
      "; ", gene2, " cutoff = ", cutoff2
    )
  }
  
  p <- ggplot(df, aes(x = .data[[xcol]], y = .data[[ycol]])) +
    geom_point(aes(color = coexp_group), size = point.size, alpha = alpha) +
    scale_color_manual(values = cols.use, name = NULL, drop = FALSE) +
    coord_fixed() +
    theme_void() +
    ggtitle(title) +
    theme(
      plot.title = element_text(face = "bold.italic", size = 16),
      legend.position = "none"
    )
  
  if (reverse.y) {
    p <- p + scale_y_reverse()
  }
  
  return(p)
}

p <- plot_spatial_coexp_class(
  seu = combined,
  gene1 = "RARB",
  gene2 = "THRB",
  cutoff1 = 0.5,
  cutoff2 = 1,
  point.size = 0.01,
  title = ''
)

p

png('result/RA_TH_interaction/N3_RARBTHRB_coexp_macaque_spatial/Macaque_PFC_0Y_THRBRARB_spatial_coexpByclass_umap.png', 
    width = 8, height = 8, units = 'in', res = 300)
p
dev.off()

## Section: cell type meta visu
############################################################
library(Seurat)
library(ggplot2)
library(ggthemes)
library(paletteer)
library(dplyr)

## 1. create subtype_v2
combined$subtype_v2 <- as.character(combined$subtype)

combined$subtype_v2[combined$subtype %in% c("AST_FB", "AST_IL", "AST_PP")] <- "Astrocyte"
combined$subtype_v2[combined$subtype %in% c("MOL", "NOL")] <- "Oligo"

combined$subtype_v2[combined$subtype %in% c("ExN_L2_IT")] <- "ExN_L2/3_IT"
combined$subtype_v2[combined$subtype %in% c("ExN_L3/4_IT")] <- "ExN_L4_IT"
combined$subtype_v2[combined$subtype %in% c("ExN_L4/5_IT")] <- "ExN_L5_IT"
combined$subtype_v2[combined$subtype %in% c("ExN_L5/6_IT")] <- "ExN_L6_IT"

combined$subtype_v2 <- factor(combined$subtype_v2)

table(combined$subtype_v2)

## 2. define cell type order
subtype_v2.level <- c(
  "ExN_L2_IT", "ExN_L2/3_IT", "ExN_L3/4_IT", "ExN_L4_IT",
  "ExN_L4/5_IT", "ExN_L5_IT", "ExN_L5/6_IT", "ExN_L6_IT",
  "ExN_L5_PT", "ExN_L5/6_NP", "ExN_L6_CT", "ExN_L6b",
  "InN_ID2", "InN_PV", "InN_SST", "InN_VIP",
  "Astrocyte", "OPC", "Oligo", "Microglia",
  "Endothelial Cell", "others"
)
subtype_v2.level <- c(
   "ExN_L2/3_IT",  "ExN_L4_IT", "ExN_L5_IT",  "ExN_L6_IT",
  "ExN_L5_PT", "ExN_L5/6_NP", "ExN_L6_CT", "ExN_L6b",
  "InN_ID2", "InN_PV", "InN_SST", "InN_VIP",
  "Astrocyte", "OPC", "Oligo", "Microglia",
  "Endothelial Cell", "others"
)


combined$subtype_v2 <- factor(combined$subtype_v2, levels = subtype_v2.level)


## 3. generate new palette, similar logic to original pal.celltype

pal.subtype_v2 <- setNames(
  object = c(
    ## IT excitatory neurons: blue family
    paletteer_c("ggthemes::Blue", 8),
    
    ## non-IT excitatory neurons: green family
    paletteer_c("ggthemes::Green", 4),
    
    ## inhibitory neurons: red / purple family
    paletteer_c("ggthemes::Red", 4),
    
    ## glia and vascular: orange / gray family
    paletteer_c("ggthemes::Orange", 4),
    paletteer_c("ggthemes::Gray", 2)
    

  ),
  nm = subtype_v2.level
)

pal.subtype_v2 <- setNames(object = pal.celltype[c(5:8,11:14,16,18,22,23,27, 28, 29, 30, 32, 35)], nm = subtype_v2.level)

pal.subtype_v2

library(paletteer)

pal.subtype_v2 <- c(
  # ===== ExN IT (warm → cool gradient) =====
  "ExN_L2_IT"   = "#C51B8A",
  "ExN_L2/3_IT" = "#CE6DBD",
  "ExN_L3/4_IT" = "#D9A300",
  "ExN_L4_IT"   = "#E17C05",
  "ExN_L4/5_IT" = "#7A2E5C",
  "ExN_L5_IT"   = "#253494",
  "ExN_L5_PT"   = "#1546B7",
  "ExN_L5/6_NP" = "#5AA0DC",
  
  # ===== deep layer / non-IT =====
  "ExN_L5/6_IT" = "#2B6C7B",
  "ExN_L6_IT"   = "#7A00B4",
  "ExN_L6_CT"   = "#9C62C5",
  "ExN_L6b"     = "#6B4C7A",
  
  # ===== inhibitory =====
  "InN_SST" = "#B1120A",
  "InN_PV"  = "#E5746B",
  "InN_VIP" = "#6C85D9",
  "InN_ID2" = "#0B7A1E",
  
  # ===== glia =====
  "OPC" = "#88B4A2",
  "Oligo" = "#B7C7CF",

  

  "Astrocyte" = "#A894A6",
 
  
  # ===== others =====
  "Microglia"         = "#C07B6B",
  "Endothelial Cell"  = "#A7A06B",
  "others" = 'grey'
)

#combined = subset(combined, subset = subtype_v2 != 'others')

## 4. visualize spatial cell type
p1 <- SpatialDimPlot(
  combined,
  group.by = "subtype_v2",
  images = "fov",
  cols = pal.subtype_v2,
  pt.size.factor = 0.5,
  label = FALSE
) +
  ggtitle("Subtype v2") +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5)
  )

p2 <- SpatialDimPlot(
  combined,
  group.by = "subtype_v2",
  images = "fov",
  cols = pal.subtype_v2,
  pt.size.factor = 0.5,
  label = FALSE
) + NoLegend()


png('result/RA_TH_interaction/N3_RARBTHRB_coexp_macaque_spatial//Macaque_PFC_0Y_celltype_umap_legend_v4.png', width = 8, height = 5, units = 'in', res = 300)
p1
dev.off()

png('result/RA_TH_interaction/N3_RARBTHRB_coexp_macaque_spatial//Macaque_PFC_0Y_celltype_umap_v4.png', width = 5, height = 4, units = 'in', res = 300)
p2
dev.off()


## Section: co-expression barplot
############################################################
library(Seurat)
library(dplyr)
library(ggplot2)
library(tidyr)

genes <- c("RARB", "THRB")

group.level <- rev(c(
  "RARB-/THRB-",
  "RARB+ only",
  "THRB+ only",
  "RARB+/THRB+"
))

df <- FetchData(
  combined,
  vars = c(genes, "subtype_v2")
)


df_sum <- df %>%
  dplyr::mutate(
    subtype_v2 = as.character(subtype_v2),
    RARB_pos = RARB > 0.4,
    THRB_pos = THRB > 1,
    group = dplyr::case_when(
      RARB_pos & THRB_pos  ~ "RARB+/THRB+",
      RARB_pos & !THRB_pos ~ "RARB+ only",
      !RARB_pos & THRB_pos ~ "THRB+ only",
      TRUE                 ~ "RARB-/THRB-"
    )
  ) %>%
  dplyr::count(subtype_v2, group, name = "n") %>%
  tidyr::complete(
    subtype_v2,
    group = group.level,
    fill = list(n = 0)
  ) %>%
  dplyr::group_by(subtype_v2) %>%
  dplyr::mutate(
    total = sum(n),
    percent = dplyr::if_else(
      total > 0,
      n / total * 100,
      0
    )
  ) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    subtype_v2 = factor(
      subtype_v2,
      levels = subtype_v2.level
    ),
    group = factor(
      group,
      levels = group.level
    )
  )


df_sum = df_sum[which(df_sum$subtype_v2 %in% c( "ExN_L2/3_IT",  "ExN_L4_IT", "ExN_L5_IT",  "ExN_L6_IT",
                                                "ExN_L5_PT", "ExN_L5/6_NP", "ExN_L6_CT", "ExN_L6b")),]

df_sum$subtype_v2 = str_replace_all(df_sum$subtype_v2, "ExN_", "")
g = ggplot(df_sum, aes(x = subtype_v2, y = percent, fill = group)) +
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


pdf('result/RA_TH_interaction/N3_RARBTHRB_coexp_macaque_spatial/Macaque_PFC_0Y_THRBRARB_spatial_coexpression_histogram_v2.pdf', 
    width = 4, height = 3)
g
dev.off()



