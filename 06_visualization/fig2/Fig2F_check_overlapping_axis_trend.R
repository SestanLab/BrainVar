##################################################
## Project: bv fig1
## Script purpose: check gex of example genes for specific biological process
## Date: October 01, 2025
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
setwd("/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2")


library(Seurat)

library(tidyverse)
library(paletteer)
library(pheatmap)
library(RColorBrewer)
library(ggrepel)

source('../Functions/Seuart/Custom_theme.R')
load('../Functions/Seuart/prettyrainbow-colpalette.RData')
source('../Functions/Seuart/BV_colorpalette.R')


set.seed(1)

##################################################
## Section: load trend and axis genes
##################################################
# hubs module assignment
hub.df <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')

## cell type specific  genes
gn.df <- openxlsx::read.xlsx('../BrainVar2-RNA/data/genemodule/L23ITvsL6CT_trendgene.xlsx')
gn.df$Trend <- str_replace_all(gn.df$Trend, 'trend', 'T')
gn.df <- gn.df[-5,]



# mind axis
axis.df <- openxlsx::read.xlsx('data/MIND/Stringent.conserved.prenatal.GM.xlsx')
axis.gene = axis.df$GeneSymbol[which(axis.df$Type == 'Af')]

axis.df <- openxlsx::read.xlsx('data/MIND/Human.Kang2011.prenatal.GM.xlsx')
axis.gene = axis.df$GeneSymbol[which(axis.df$Type == 'Af')]

combined = readRDS("../BrainVar2-RNA/data/dynamic-get-pattern/BrainVar2_level_2_celltype_2_lineagepsedobulk_seurat_D241217.rds")

##################################################
## Section: overlapping
##################################################
celltype.level = names(hub.df)
pal_green <- c(
  c('grey85', rev(paletteer_c("grDevices::YlGnBu", 5)))
)

pal_green = colorRampPalette(c('#F8F8F8', '#383838'))(30)

pal_green = paletteer_c("ggthemes::Gray", 30)

library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(circlize)
library(grid)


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

pdf('result/MIND/N2_overlapping_axis_trend/Overlapping_Kang_Af_trend_hub200genes_heatmap_graycolor.pdf', width = 3, height = 3)
res1
res2
res3
dev.off()



##################################################
## Section: case check
##################################################
hub.l23.axis.df = hub.df$L23IT[which(hub.df$L23IT$gene_name %in% axis.gene),]
hub.l6ct.axis.df = hub.df$L6CT[which(hub.df$L6CT$gene_name %in% axis.gene),]




# prepare data
rs.order <- rev(c('OFC','MFC','DFC','VFC','M1C','S1C','IPC','V1C','A1C','STC', 'ITC','AMY',"HIP"))
# load data
# kang11
exon11 <- read.table('data/MIND/mind_heatmap/nature105213.GENE1346_nosnp_Log2-expression_value.txt',header = T)%>%
  mutate(Geneid=paste(ID, Gene.Symbol, sep="|"))  
meta11 <- readRDS("data/MIND/mind_heatmap/meta.kang2011.rds")



hp.colors <- c(colorRampPalette(c("white",  "#7A0177"))(50)[c(1:6 ,10,15,20,30,40,50)])
hp.colors <- c(colorRampPalette(c("white",  paletteer_c("grDevices::YlGnBu", 5)[2]))(50)[c(1:6 ,10,15,20,30,40,50)])

hp.colors <- c(
  c('grey85', rev(paletteer_c("grDevices::YlGnBu", 5)))
)
hp.colors = c(
  c('white', rev(paletteer_c("grDevices::YlGnBu", 5))[4])
)

hp.colors = c('white',"#7A0177") 





## load bvar data
combined = readRDS("../BrainVar2-RNA/data/dynamic-get-pattern/BrainVar2_level_2_celltype_2_lineagepsedobulk_seurat_D241217.rds")
celltype.level = intersect(names(pal.celltype), combined$lineage)[-c(5,15)]


module.gene.list <- list("Cent" = "THRB")
g.hps.p3to9 <- get.gene.with.p3to15.normal2D.heatmap.kang11(module.gene.list=module.gene.list, 
                                                            rs.order=rs.order, 
                                                            kang11.expr=exon11, 
                                                            kang11.meta=meta11, 
                                                            ht.colors = hp.colors)
res.region = g.hps.p3to9[[1]]

res <- plot_gene_celltype_period_time_heatmap(
  combined = combined,
  gene = "THRB",
  celltype_col = "lineage",
  period_col = "period",
  celltype.level = rev(celltype.level),
  hp.colors = hp.colors
)

pdf('result/MIND/N2_overlapping_axis_trend/Brainspan_brainvar_expression_heatmap_THRB_V4.pdf', width = 8, height = 4)
res.region + res
dev.off()



get.gene.with.p3to15.normal2D.heatmap.kang11 <- function(module.gene.list=NULL, rs.order=NULL, kang11.expr=NULL, kang11.meta=NULL, ht.colors = NULL){
  hp.plots <- list()
  for(module in names(module.gene.list)){
    print(module)
    gs <- module.gene.list[[module]]
    # gs.missing <- setdiff(gs, kang11.expr$Gene.Symbol)
    # gs.share <- intersect(gs, kang11.expr$Gene.Symbol)
    gs.share <- gs
    
    
    m.hps <- lapply(gs.share, function(gene){
      print(gene)
      
      # intercepts <- log2(c(70, 91, 112, 19*7, 24*7, 38*7,(38*7+ c(6*30, 365))))
      # labels <- 3:9
      # intercepts.labels <- intercepts[-length(intercepts)]%>%setNames(labels)
      # width.labels <- (intercepts[-1] - intercepts[-length(intercepts)]) %>%setNames(labels)
      # age_label <- c("10PCW",13, 16, 19, "24PCW", "Birth", "0.5yr")
      # midpoints <- ((intercepts[-1] + intercepts[-length(intercepts)]) / 2 )%>% setNames(labels)
      # midpoint_labels <- labels[1:length(midpoints)]
      intercepts <- log2(c(70, 91, 112, 19*7, 24*7, 38*7,(38*7+ c(6*30, 365, 365*6, 12*365, 20*365, 40*365, 60*365, 100*365))))
      labels <- 3:15
      intercepts.labels <- intercepts[-length(intercepts)]%>%setNames(labels)
      width.labels <- (intercepts[-1] - intercepts[-length(intercepts)]) %>%setNames(labels)
      age_label <- c("10PCW",13, 16, 19, "24PCW", "Birth", "0.5yr",1,6,12,20,40,"60yrs")
      midpoints <- ((intercepts[-1] + intercepts[-length(intercepts)]) / 2 )%>% setNames(labels)
      midpoint_labels <- labels[1:length(midpoints)]
      
      rs.order.y <- 1:13 %>%setNames(rs.order)
      
      # kang11
      gene.ori <- gene
      gene.dic <- c("ZNF238", "MORN5", "SLC22A23", "MEX3B")%>%setNames(c("ZBTB18", "C9orf18","C6orf85","RKHD3"))
      if(gene%in%c("ZBTB18", "C9orf18","C6orf85","RKHD3")){
        gene=gene.dic[gene]
      }
      
      exon11.gene <- kang11.expr%>%dplyr::filter(grepl(gene, Gene.Symbol))%>%
        pivot_longer(cols=grep("X[0-9]*",colnames(.),value = T), names_to = "Sample", values_to = "log2expr")
      exon11.df <- kang11.meta%>%left_join(exon11.gene,by="Sample",relationship = "many-to-many")%>%
        mutate(Period=as.numeric(Period))%>%
        dplyr::filter(Regioncode%in%rs.order, Period>2, Period<16)%>%
        group_by(Period, Regioncode)%>%
        mutate(log2expr_mean=median(log2expr))%>%
        dplyr::select(Period, Regioncode,log2expr_mean)%>%
        distinct()%>%ungroup()%>%
        mutate(Regioncode=factor(Regioncode, levels=rs.order))%>%
        dplyr::select(Period, Regioncode,log2expr_mean)%>%
        mutate(
          Period_x=midpoints[as.character(Period)]
        )
      df_loess <- exon11.df %>%
        group_by(Regioncode) %>%
        do({
          model <- loess(log2expr_mean ~ Period_x, data = ., span = 0.5)
          grid  <- seq(min(.$Period_x), max(.$Period_x), length.out = 1000)
          tibble(Period_x = grid,
                 log2expr_smooth = predict(model, newdata = data.frame(Period_x = grid)),
                 Regioncode = unique(.$Regioncode))
        }) %>%
        ungroup()
      df_loess.x <- unique(df_loess$Period_x)
      width.x <- c(df_loess.x[-1]-df_loess.x[-length(df_loess.x)], (df_loess.x[length(df_loess.x)]-df_loess.x[length(df_loess.x)-1]))
      
      WH.df <- data.frame(Period_x=df_loess.x,
                          width_x=width.x)
      
      df_loess <- df_loess%>%left_join(WH.df, by="Period_x")
      
      ## add a blank space between ITC and AMY
      # desired order
      lev <- rs.order
      # make continuous y positions; add a 0.5 gap AFTER "ITC"
      gap_after <- "ITC"
      gap_h <- 0.5
      pos <- seq_along(lev)
      i_gap <- match(gap_after, lev)
      pos[(i_gap):length(lev)] <- pos[(i_gap):length(lev)] + gap_h
      
      pos_map <- tibble(Regioncode = lev, y_pos = pos)
      
      df_pos <- df_loess %>%
        mutate(Regioncode = factor(Regioncode, levels = lev)) %>%
        left_join(pos_map, by = "Regioncode")
      
      # y-axis breaks/labels and limits so nothing gets clipped
      y_breaks <- pos
      y_labels <- lev
      y_limits <- c(min(pos) - 0.5, max(pos) + 0.5)
      
      kang11.hp <- ggplot(df_pos, aes(x = Period_x, y = y_pos, fill = log2expr_smooth)) +
        geom_tile(aes(width = width_x, height = 1)) +                  # normal row height
        scale_fill_gradientn(colors = hp.colors, na.value = "white") +
        scale_x_continuous(limits = c(intercepts[1], tail(intercepts,1)),
                           expand = c(0,0.1),
                           labels = midpoint_labels, breaks = midpoints) +
        scale_y_continuous(breaks = y_breaks, labels = y_labels, limits = y_limits,
                           expand = c(0,0)) +
        annotate(geom = "text", y = Inf, x = intercepts[1:(length(intercepts)-1)],
                 label = age_label, size = 2.5, vjust = 1.5, hjust = .25) +
        geom_vline(xintercept = intercepts[-c(1, length(intercepts))],
                   linetype = "dashed", color = "gray25", linewidth = 0.25) +
        geom_vline(xintercept = 8.055282, linetype = "solid",
                   color = "gray25", linewidth = 0.25) +
        theme_bw() +
        labs(title = paste0("kang11: ", paste0(unique(c(gene.ori,gene)), collapse = "/")),
             x = "Period", y = NULL) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              axis.ticks = element_blank(),
              panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              panel.border = element_blank(),
              legend.position = "right", 
              aspect.ratio = 1/1.5)
      return(kang11.hp)
    })
    # append plots
    hp.plots <- append(hp.plots, m.hps)
  }
  return(hp.plots)
  
}
plot_gene_celltype_period_time_heatmap <- function(
    combined,
    gene,
    celltype_col = "lineage",
    period_col = "period",
    celltype.level,
    hp.colors,
    assay = "RNA",
    layer = "data"
){
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  
  DefaultAssay(combined) <- assay
  
  intercepts <- log2(c(
    70, 91, 112, 19 * 7, 24 * 7, 38 * 7,
    38 * 7 + c(
      6 * 30, 365, 365 * 6, 12 * 365,
      20 * 365, 40 * 365, 60 * 365, 100 * 365
    )
  ))
  
  labels <- 3:15
  
  width.labels <- setNames(
    intercepts[-1] - intercepts[-length(intercepts)],
    labels
  )
  
  midpoints <- setNames(
    (intercepts[-1] + intercepts[-length(intercepts)]) / 2,
    labels
  )
  
  age_label <- c(
    "10PCW", 13, 16, 19, "24PCW", "Birth",
    "0.5yr", 1, 6, 12, 20, 40, "60yrs"
  )
  
  df <- FetchData(
    combined,
    vars = c(gene, celltype_col, period_col),
    layer = layer
  )
  
  colnames(df)[1:3] <- c("expr", "celltype", "period")
  
  plot.df <- df %>%
    dplyr::mutate(
      period = as.numeric(period),
      celltype = as.character(celltype)
    ) %>%
    dplyr::filter(
      celltype %in% celltype.level,
      period %in% labels
    ) %>%
    dplyr::group_by(celltype, period) %>%
    dplyr::mutate(
      expr_mean = median(expr, na.rm = TRUE),
      n_cells = length(expr)
    ) %>%
    dplyr::ungroup() %>%
    dplyr::select(celltype, period, expr_mean, n_cells) %>%
    dplyr::distinct() %>%
    tidyr::complete(
      celltype = celltype.level,
      period = labels,
      fill = list(expr_mean = NA_real_, n_cells = 0)
    ) %>%
    dplyr::mutate(
      celltype = factor(celltype, levels = celltype.level),
      Period_x = midpoints[as.character(period)],
      width_x = width.labels[as.character(period)]
    )
  
  lev <- celltype.level
  pos <- seq_along(lev)
  
  pos_map <- tibble::tibble(
    celltype = lev,
    y_pos = pos
  )
  
  plot.df <- plot.df %>%
    dplyr::mutate(celltype_chr = as.character(celltype)) %>%
    dplyr::left_join(pos_map, by = c("celltype_chr" = "celltype"))
  
  p <- ggplot(plot.df, aes(x = Period_x, y = y_pos, fill = expr_mean)) +
    geom_tile(aes(width = width_x, height = 1)) +
    scale_fill_gradientn(colors = hp.colors, na.value = "white") +
    scale_x_continuous(
      limits = c(intercepts[1], tail(intercepts, 1)),
      expand = c(0, 0.1),
      labels = labels,
      breaks = midpoints
    ) +
    scale_y_continuous(
      breaks = pos,
      labels = lev,
      limits = c(min(pos) - 0.5, max(pos) + 0.5),
      expand = c(0, 0)
    ) +
    annotate(
      geom = "text",
      y = Inf,
      x = intercepts[1:(length(intercepts) - 1)],
      label = age_label,
      size = 2.5,
      vjust = 1.5,
      hjust = 0.25
    ) +
    geom_vline(
      xintercept = intercepts[-c(1, length(intercepts))],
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
    theme_bw() +
    labs(
      title = paste0("Bvar:", gene),
      x = "Period",
      y = NULL,
      fill = "Expression"
    ) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      axis.ticks = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      aspect.ratio = 1/1.5
    )
  

  
  return(p)
}

