##################################################
## Project: bvar
## Script purpose: test corr btw trends and electrophsiologicla maturation
## Date: 2026-06-09
## Author: Yuting Liu
##################################################


##################################################
## Section: set env
##################################################
setwd("/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2")


library(tidyverse)
library(openxlsx)



##################################################
## Section: load data
##################################################
# hubs module assignment

combined = readRDS("../BrainVar2-RNA/data/dynamic-get-pattern/BrainVar2_level_2_celltype_2_lineagepsedobulk_seurat_D241217.rds")

psd.df <- read.xlsx('../Publicdata/Human_DevPFC_PSD_proteom_Wang2023/Supplementary Table 2.xlsx', startRow = 2)
hub.df <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')
axis.gene = psd.df$Gene.name



##################################################
## Section: check the overlapping of psd protein with modules cross cell types
##################################################

library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(paletteer)

celltype.level = names(hub.df)
pal_green <- c(
  c('grey85', rev(paletteer_c("grDevices::YlGnBu", 5)))
)

modules.use <- paste0("T", 1:5)

## background: all expressed genes in combined
DefaultAssay(combined) <- "RNA"
bg.genes <- rownames(combined)

expr.avg <- Matrix::rowMeans(
  GetAssayData(combined, layer  = "data")
)

bg.genes <- names(sort(expr.avg, decreasing = TRUE))[
  1:floor(length(expr.avg) * 0.5)
]

axis.gene.use <- intersect(axis.gene, bg.genes)

overlap.df <- lapply(names(hub.df), function(ct) {
  df <- hub.df[[ct]] %>%
    filter(module %in% modules.use) %>%
    mutate(gene_name = as.character(gene_name))
  
  lapply(modules.use, function(m) {
    module.genes <- unique(df$gene_name[df$module == m])
    module.genes <- intersect(module.genes, bg.genes)
    
    a <- length(intersect(axis.gene.use, module.genes))
    b <- length(setdiff(axis.gene.use, module.genes))
    c <- length(setdiff(module.genes, axis.gene.use))
    d <- length(setdiff(bg.genes, union(axis.gene.use, module.genes)))
    
    ft <- fisher.test(
      matrix(c(a, b, c, d), nrow = 2),
      alternative = "greater"
    )
    
    data.frame(
      celltype = ct,
      module = m,
      n_overlap = a,
      n_axis = length(axis.gene.use),
      n_module = length(module.genes),
      odds_ratio = unname(ft$estimate),
      pvalue = ft$p.value,
      overlap_genes = paste(intersect(axis.gene.use, module.genes), collapse = ",")
    )
  }) %>% bind_rows()
}) %>%
  bind_rows() %>%
  mutate(
    padj = p.adjust(pvalue, method = "BH"),
    sig = case_when(
      padj < 0.001 ~ "***",
      padj < 0.01  ~ "**",
      padj < 0.05  ~ "*",
      TRUE ~ ""
    )
  ) %>%
  complete(
    celltype = celltype.level,
    module = modules.use,
    fill = list(
      n_overlap = 0,
      n_axis = length(axis.gene.use),
      n_module = 0,
      odds_ratio = NA_real_,
      pvalue = NA_real_,
      padj = NA_real_,
      sig = "",
      overlap_genes = ""
    )
  ) %>%
  mutate(
    celltype = factor(celltype, levels = celltype.level),
    module = factor(module, levels = modules.use)
  ) %>%
  arrange(celltype, module)

mat <- overlap.df %>%
  select(celltype, module, n_overlap) %>%
  pivot_wider(names_from = module, values_from = n_overlap) %>%
  as.data.frame()

rownames(mat) <- mat$celltype
mat$celltype <- NULL
mat <- as.matrix(mat)

sig.mat <- overlap.df %>%
  select(celltype, module, sig) %>%
  pivot_wider(names_from = module, values_from = sig) %>%
  as.data.frame()

rownames(sig.mat) <- sig.mat$celltype
sig.mat$celltype <- NULL
sig.mat <- as.matrix(sig.mat)

col_fun <- colorRamp2(
  seq(0, max(mat, na.rm = TRUE), length.out = length(pal_green)),
  pal_green
)

## row split
row.group <- c(
  rep("IT", sum(grepl("IT", celltype.level))),
  rep("ET", sum(grepl("ET|CT|NP|L6b", celltype.level))),
  rep("Interneuron", sum(celltype.level %in%
                           c("Lamp5", "Vip", "Sst", "Pvalb"))),
  rep("Glial", sum(celltype.level %in%
                     c("Astrocyte", "OPC", "Oligo", "Micro", "Endo")))
)

names(row.group) <- celltype.level

row.split <- factor(
  row.group[rownames(mat)],
  levels = c("IT", "ET", "Interneuron", "Glial")
)


res1 = Heatmap(
  mat,
  name = "Overlap\ncount",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_side = "left",
  column_title = "Axis genes vs module hub genes",
  row_title = "Cell type",
  rect_gp = gpar(col = NA),
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(
      paste0(mat[i, j], sig.mat[i, j]),
      x, y,
      gp = gpar(fontsize = 9)
    )
  }
)

res2 = Heatmap(
  mat,
  name = "Overlap\ncount",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_side = "left",
  column_title = "Axis genes vs module hub genes",
  row_title = "Cell type",
  rect_gp = gpar(col = NA),
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(
      sig.mat[i, j],
      x, y,
      gp = gpar(fontsize = 9)
    )
  }
)


res3 = Heatmap(
  mat,
  name = "Overlap\ncount",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_side = "left",
  column_title = "Axis genes vs module hub genes",
  row_title = "Cell type",
  row_split = row.split,   ## split rows
  rect_gp = gpar(col = NA),
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(
      sig.mat[i, j],
      x, y,
      gp = gpar(fontsize = 9)
    )
  }
)

pdf('result/fig1/N13_correlation_with_protein//Overlapping_PSDproteins_hub200genes_heatmap.pdf', width = 6, height = 3)
res1
res2
res3
dev.off()


##################################################
## Section: check temporal dynamic for the protein level of trends
##################################################
meta.df = read.xlsx('../Publicdata/Human_DevPFC_PSD_proteom_Wang2023/Supplementary Table 1.xlsx', startRow = 2)


library(tidyverse)
library(ggplot2)

temporalPSD_geneset <- function(
    gn.ofi,
    set.name = NULL,
    psd.df = psd.df,
    meta.df = meta.df,
    gene.col = "Gene.name",
    sample.col = "Label",
    age.col = "Estimated.post-conceptional.age.(day)",
    method = "avg",
    shade = TRUE,
    point = TRUE
){
  
  if(is.null(set.name)){
    set.name <- paste0(gn.ofi, collapse = "|")
  }
  
  gn.ofi <- unique(gn.ofi)
  
  gn.use <- intersect(gn.ofi, psd.df[[gene.col]])
  
  if(length(gn.use) == 0){
    stop("No genes found in psd.df")
  }
  
  message("Found genes: ", paste(gn.use, collapse = ", "))
  message("Missing genes: ", paste(setdiff(gn.ofi, gn.use), collapse = ", "))
  
  sample.cols <- intersect(as.character(meta.df[[sample.col]]), colnames(psd.df))
  
  if(length(sample.cols) == 0){
    stop("No sample columns in psd.df match meta.df$", sample.col)
  }
  
  mat <- psd.df %>%
    filter(.data[[gene.col]] %in% gn.use) %>%
    select(all_of(sample.cols)) %>%
    as.data.frame()
  
  mat <- as.matrix(mat)
  storage.mode(mat) <- "numeric"
  
  # important: works for one gene or multiple genes
  if(length(gn.use) == 1){
    score <- as.numeric(mat[1, ])
    names(score) <- colnames(mat)
  } else {
    if(method == "avg"){
      score <- colMeans(mat, na.rm = TRUE)
    } else if(method == "sum"){
      score <- colSums(mat, na.rm = TRUE)
    } else {
      stop("method must be 'avg' or 'sum'")
    }
  }
  
  df <- data.frame(
    Label = names(score),
    PSD_score = as.numeric(score)
  )
  
  df <- merge(
    df,
    meta.df,
    by = sample.col,
    all.x = TRUE
  )
  
  if(!age.col %in% colnames(df)){
    stop(
      paste0(
        "Cannot find age column: ", age.col,
        "\nAvailable columns:\n",
        paste(colnames(df), collapse = "\n")
      )
    )
  }
  
  df$PCD <- as.numeric(as.character(df[[age.col]]))
  
  df <- df[!is.na(df$PCD) & !is.na(df$PSD_score), ]
  df$log2PCD <- log2(df$PCD)
  
  intercepts.short <- c(
    log2(c(56, 91, 24*7, 38*7)),
    log2(38*7 + c(365, 12*365, 20*365))
  )
  
  
  g <- ggplot(df, aes(x = log2PCD, y = PSD_score)) +
    scale_x_continuous(
      limits = c(log2(10*7), log2(100*365 + 38*7)),
      expand = c(0, 0.1)
    ) +
   # scale_y_continuous(limits = c(0, NA))+
    geom_vline(
      xintercept = intercepts.short,
      linetype = "dashed",
      color = "gray25",
      linewidth = 0.25
    ) +
    geom_vline(
      xintercept = 8.055282,
      linetype = "solid",
      color = "gray25",
      linewidth = 0.25
    ) +
    geom_smooth(
      method = "gam",
      formula = y ~ s(x, k = 5),
      se = shade,
      color = "darkgreen",
      fill = "darkseagreen"
    ) +
    {
      if(point) geom_point(size = 1.8, color = "darkgreen")
    } +
    xlab("log2(PCD)") +
    ylab("Protein abundance") +
    ggtitle(set.name) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      axis.ticks.x = element_blank(),
     # axis.title = element_blank(),
      aspect.ratio = 1 / 1.8
    )
  
  return(g)
}

hub.l23 <- hub.df$L23IT
hub.ls <- split(hub.l23$gene_name, f = hub.l23$module)
hub.ls = hub.ls[paste0('T', 1:5)]


gp.ls <- hub.ls %>% imap(~{
  
  synapse.genes = intersect(axis.gene, .x)
  
  g = temporalPSD_geneset(
    gn.ofi = synapse.genes,
    set.name = paste0('L23 IT PSD in ', .y),
    psd.df = psd.df,
    meta.df = meta.df,
    method = "avg"
  )
  return(g)
  
})


pdf('result/fig1/N13_correlation_with_protein/Temporaldynamic_PSDproteins_in_L23IT_trendgenes_curveplot_withlegend_D261019_v2.pdf', width = 4, height = 3.5*5)
gridExtra::grid.arrange(grobs = gp.ls, ncol = 1)

dev.off()


temporalPSD_geneset(
  gn.ofi = .x,
  set.name = paste0('PFC PSD ', .x),
  psd.df = psd.df,
  meta.df = meta.df,
  method = "avg"
)
