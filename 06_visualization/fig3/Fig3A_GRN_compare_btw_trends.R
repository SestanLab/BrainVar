##################################################
## Project: BrainVar2 SCENIC+ Analysis
## Script purpose: Load SCENIC+ results in R and visualize TF activity
## Date: 2025-03-04
## Author: Yuting Liu
##################################################

## Section: Set Environment
##################################################
setwd("/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2")


library(reshape2)

library(dplyr)
library(ggplot2)
library(ComplexHeatmap)


# Required packages
library(tidyverse)
library(ggraph)
library(tidygraph)
library(data.table)
library(dplyr)

set.seed(100)

#------------------#
# Load GRN per period
#------------------#
get_grn <- function(period) {
  fread(paste0("../BrainVar2-ATAC/data/scenicplus/res_peakbyperiod/", period, "/outs/scplus_pipeline/Snakemake/eRegulon_direct.tsv")) %>%
    filter(str_detect(eRegulon_name, "\\+/\\+")) %>%
    dplyr::select(Gene, TF, eRegulon_name, importance_TF2G, regulation, rho_TF2G) %>%
    distinct()
}

#------------------#
# Load trend genes
#------------------#
hub.ls <- readRDS('../BrainVar2-RNA-V2/data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')
celltype <- 'L23IT'
deg.ls <- hub.ls$L23IT
deg.ls <- split(deg.ls$gene_name, f = deg.ls$module)


all_gene.sel <- map(paste0('T',1:5), ~ deg.ls[[.x]]) %>% set_names(paste0('T', 1:5))
gene.trend.df <- bind_rows(lapply(names(all_gene.sel), function(tr) {
  tibble(name = all_gene.sel[[tr]], trend = tr)
})) %>% distinct()


pal.trend <- setNames(object = c('#D73027', '#E67E22', '#756BB1', '#1A9850', "#0C7BDC", 'gray70'),
                      
                      nm = c(paste0('T',1:5), 'Other'))


## Section: retrieve grn given period and trend genes
##################################################
plot_grn <- function(period, trend.list){
  #------------------#
  # Preprocessing
  #------------------#
  all_gene.sel <- map(trend.list, ~ deg.ls[[.x]]) %>% set_names(trend.list)
  gene.trend.df <- bind_rows(lapply(names(all_gene.sel), function(tr) {
    tibble(name = all_gene.sel[[tr]], trend = tr)
  })) %>% distinct()
  
  #------------------#
  # GRN construction
  #------------------#
  gr <- get_grn(period) %>% filter(Gene %in% gene.trend.df$name)
  edges <- gr %>% dplyr::select(from = TF, to = Gene)
  tf_sizes <- dplyr::count(edges, from, name = "size")
 # tfs_to_keep <- tf_sizes %>% filter(size > 5) %>% pull(from)
  # keep top tfs
  tfs_to_keep <- tf_sizes %>%
    arrange(desc(size)) %>%
    head(20) %>%
    pull(from)
  edges_filtered <- edges %>% filter(from %in% tfs_to_keep)
  tf_sizes_filtered <- dplyr::count(edges_filtered, from, name = "size")
  
  # Unified node list
  all_nodes <- union(edges_filtered$from, edges_filtered$to)
  is_tf <- all_nodes %in% edges_filtered$from
  nodes_filtered <- tibble(name = all_nodes) %>%
    mutate(
      type = if_else(is_tf, "TF", "Gene"),
      label = if_else(type == "TF", name, NA_character_),
      size = if_else(type == "TF", tf_sizes_filtered$size[match(name, tf_sizes_filtered$from)], 1.5), # indicate number of target genes
      trend = gene.trend.df$trend[match(name, gene.trend.df$name)] %>% replace_na("Other"),
      border = type == 'TF' & name %in% gene.trend.df$name,  # indicate whether TF belongs to corresponding trend
      # border_color = if_else(border, "black", NA_character_),
      stroke = if_else(border, 1.2, 0)
      
    )
  
  # Graph and plot
  graph_filtered <- tbl_graph(nodes = nodes_filtered, edges = edges_filtered, directed = TRUE)
  
  g1 <- ggraph(graph_filtered, layout = "fr") +
    geom_edge_link(alpha = 0.3, color = "lightgray", width = 0.3) +
    
    # TF nodes with border (shape 21, filled)
    geom_node_point(
      data = function(df) filter(df, type == "TF"),
      aes( size = size, stroke = stroke, fill = type),
      shape = 21,
      color = 'black',
    ) +
    # Gene nodes (filled color by trend, no stroke)
    geom_node_point(
      data = function(df) filter(df, type == "Gene"),
      aes(fill = type),
      size = 0.5,
      shape = 21,
      color = "gray",
      stroke = 0.5
    ) +
    
    geom_node_text(aes(label = ifelse(type == "TF", label, NA)), repel = TRUE, size = 1.5) +
    scale_fill_manual(values = c('TF' = 'red', 'Gene' = 'gray')) +
    scale_color_manual(values = c('TRUE' = 'black', 'FALSE' = 'red')) +
   # scale_size_continuous(name = "Node Size", range = c(2,10)) +
    scale_size_continuous(name = "Node Size", range = c(1.5,5)) + # for small plot regions
    theme_void() +
    ggtitle(paste0(celltype, " ", paste(trend.list, collapse = ","), " ", period))
  
  return(g1)
}


period.ls <- paste0('P', c(3,5,7,8,10))
trend.ls <- paste0('T',1:5)

gp.ls <- 1:5 %>% map(~{
  g <- plot_grn(period.ls[.x], trend.ls[.x])
  return(g)
})


pdf(paste0('../BrainVar2-RNA-V2/result/fig4/N2_GRN_compare_btw_trends/', celltype, '_regulon_for_each_trend_igraph_top20TFs.pdf'), 
    width = 4.5*3, height = 4*2)
grid.arrange(grobs = gp.ls, ncol = 3)
dev.off()



## Section: retrive top regulons per trend: binary
##################################################
get_grn_subset <- function(period, trend.list){
  #------------------#
  # Preprocessing
  #------------------#
  all_gene.sel <- map(trend.list, ~ deg.ls[[.x]]) %>% set_names(trend.list)
  gene.trend.df <- bind_rows(lapply(names(all_gene.sel), function(tr) {
    tibble(name = all_gene.sel[[tr]], trend = tr)
  })) %>% distinct()
  
  #------------------#
  # GRN construction
  #------------------#
  gr <- get_grn(period) %>% filter(Gene %in% gene.trend.df$name)
  edges <- gr %>% dplyr::select(from = TF, to = Gene)
  tf_sizes <- dplyr::count(edges, from, name = "size")
  #tfs_to_keep <- tf_sizes %>% filter(size > 5) %>% pull(from)
  
  tfs_to_keep <- tf_sizes %>%
    arrange(desc(size)) %>%
    slice_head(n = 10) %>%
    pull(from)
  
  
  return(tfs_to_keep)
}

period.ls <- paste0('P', c(3,5,7,8,10))
trend.ls <- paste0('T',1:5)

tf.ls <- 1:5 %>% map(~{
  tf.vec <- get_grn_subset(period.ls[.x], trend.ls[.x])
  return(tf.vec)
})
names(tf.ls) <- trend.ls


# Required libraries
library(ComplexHeatmap)

# Step 1: Create binary matrix from tf.ls
all_tfs <- unique(unlist(tf.ls))
trend_names <- names(tf.ls)
tf_matrix <- sapply(tf.ls, function(trend) all_tfs %in% trend)
rownames(tf_matrix) <- all_tfs
colnames(tf_matrix) <- trend_names
tf_matrix <- tf_matrix * 1  # Convert to numeric (0/1)

# Step 2: Plot with ComplexHeatmap
Heatmap(tf_matrix,
        name = "Presence",
        col = c("0" = "gray100", "1" = "gray40"),
        cluster_rows = TRUE,
        cluster_columns = F,
        show_row_names = TRUE,
        show_column_names = TRUE,
        row_names_gp = gpar(fontsize = 6),
        column_names_gp = gpar(fontsize = 10),
        column_title = "Trend",
        row_title = "TF")


## Section: retrive TF contributions to trend genes, scaled by number of target genes
##################################################
library(tidyverse)
library(ComplexHeatmap)
library(circlize)

# Step 1: Get TF lists for each trend (already done)
# tf.ls <- list of TFs per trend with ≥5 targets

# Step 2: Union of all selected TFs
all_tfs <- unique(unlist(tf.ls))
trend.ls <- paste0("T", 1:5)
period.ls <- paste0("P", c(3, 5, 7, 8, 10))

# Step 3: Build TF contribution matrix
# Initialize empty matrix
tf_contrib <- matrix(0, nrow = length(all_tfs), ncol = length(trend.ls),
                     dimnames = list(all_tfs, trend.ls))

# Step 4: Calculate contribution
for (i in seq_along(trend.ls)) {
  trend <- trend.ls[i]
  period <- period.ls[i]
  
  # Get target genes for this trend
  trend_genes <- deg.ls[[trend]]
  
  # Get GRN subset for this period
  gr <- get_grn(period) %>% filter(Gene %in% trend_genes)
  
  # For each TF, compute number of targets / total trend genes
  tf_counts <- gr %>% count(TF) %>% filter(TF %in% all_tfs)
  tf_contrib[tf_counts$TF, trend] <- tf_counts$n / length(trend_genes)
}

# Step 5: Plot with ComplexHeatmap
re1 <- Heatmap(tf_contrib,
               name = "Contribution",
               col = colorRamp2(c(0, max(tf_contrib)), c("white", "red")),
               cluster_rows = TRUE,
               cluster_columns = F,
               show_row_names = TRUE,
               show_column_names = TRUE,
               clustering_method_rows = 'ward.D',
               row_names_gp = gpar(fontsize = 6),
               column_names_gp = gpar(fontsize = 10),
               column_title = "Trend",
               row_title = "TF",
               heatmap_legend_param = list(title = "Fraction of Targets"))



# scaled by trends
tf_contrib_scaled <- t(scale(t(tf_contrib*200)))

# Step 5: Plot with ComplexHeatmap
re2 <- Heatmap(tf_contrib_scaled,
               name = "Contribution",
               col = colorRamp2(c(0, max(tf_contrib)), c("white", "red")),
               cluster_rows = TRUE,
               cluster_columns = F,
               show_row_names = TRUE,
               show_column_names = TRUE,
               clustering_method_rows = 'ward.D',
               row_names_gp = gpar(fontsize = 6),
               column_names_gp = gpar(fontsize = 10),
               column_title = "Trend",
               row_title = "TF",
               heatmap_legend_param = list(title = "Relative contribution"))


pdf(paste0('../BrainVar2-RNA-V2/result/fig4/N2_GRN_compare_btw_trends/', celltype, '_regulon_contribution_for_alltrends_heatmap_top10_flip.pdf'), width = 5, height = 5)
re1
re2
dev.off()



## Section: visu contribution and expression
############################################################
combined = readRDS('../BrainVar2-RNA-V2/data/genemodule/lineage-seurat/L23IT_allperiods_pseudobulk_library_seurat_D250308.rds')

show_col(paletteer_c("grDevices::YlGnBu", 5))

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)

sel.periods <- c(3, 5, 7, 8, 10)
names(sel.periods) <- paste0("T", 1:5)
trend.level <- paste0("T", 1:5)

tf.list <- intersect(rownames(tf_contrib), rownames(combined))

## avg expression
avg.exp <- AverageExpression(
  combined,
  features = tf.list,
  group.by = "period",
  assays = DefaultAssay(combined),
  slot = "data"
)[[DefaultAssay(combined)]]

avg.exp <- avg.exp[, paste0('g', as.character(sel.periods)), drop = FALSE]
colnames(avg.exp) <- trend.level

## scale expression by TF
avg.exp.scaled <- t(scale(t(avg.exp)))
avg.exp.scaled[is.na(avg.exp.scaled)] <- 0

## expression dataframe: dot size = scaled expression
df.exp <- as.data.frame(avg.exp.scaled) %>%
  tibble::rownames_to_column("TF") %>%
  pivot_longer(
    cols = all_of(trend.level),
    names_to = "Trend",
    values_to = "avg_exp_scaled"
  )

## contribution dataframe: color = tf_contrib
df.contrib <- as.data.frame(tf_contrib[tf.list, trend.level, drop = FALSE]) %>%
  tibble::rownames_to_column("TF") %>%
  pivot_longer(
    cols = all_of(trend.level),
    names_to = "Trend",
    values_to = "tf_contrib"
  )

df.plot <- left_join(df.exp, df.contrib, by = c("TF", "Trend"))

## cluster TFs based on tf_contrib
mat.contrib <- tf_contrib[tf.list, trend.level, drop = FALSE]

mat.contrib.scaled <- t(scale(t(mat.contrib)))
mat.contrib.scaled[is.na(mat.contrib.scaled)] <- 0

tf.order <- c(
  "MEF2C","ZBTB18","RARB","BCL11A","ZNF519","PHTF1","THRB",
  "PBX1","NFIB","E2F3","ZNF385D","ZNF704","BACH2",
  "LHX2","YBX1","MAZ","RFX3","DRAP1","ATF4",
  "TCF4","MEIS2","NFIA","POU3F3","PAX6","EMX2",
  "NFIX","POU2F2","NR2F1","PKNOX2","NEUROD2","BHLHE22","KLF7"
)

df.plot$TF <- factor(df.plot$TF, levels = rev(tf.order))
df.plot$Trend <- factor(df.plot$Trend, levels = trend.level)

## because scaled expression has negative values,
## rescale to positive range for dot size
df.plot <- df.plot %>%
  mutate(avg_exp_size = scales::rescale(avg_exp_scaled, to = c(0, 1)))

p <- ggplot(df.plot, aes(x = Trend, y = TF)) +
  geom_tile(aes(fill = tf_contrib), color = "white", linewidth = 0.25) +
  geom_point(aes(size = avg_exp_size), color = "black",  shape = 21,      # circle with border
             fill = NA) +
  scale_fill_gradientn(
    colors =  c("#F7FBFF", paletteer_c("grDevices::YlGnBu", 5)[2]),
    name = "TF contribution"
  ) +
  scale_size(
    range = c(0.2, 5),
    name = "Scaled avg expression"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank()
  )

p


##################################################
## Section: polish heatmap
##################################################

library(ComplexHeatmap)
library(circlize)
library(grid)

## transpose
library(scales)

## avg.exp.scaled:
## rows = TFs
## columns = Trends (T1–T5)

## Match expression matrix to contribution matrix
avg.exp.scaled.use <- avg.exp.scaled[
  rownames(mat.contrib),
  colnames(mat.contrib),
  drop = FALSE
]

## Convert scaled expression to dot radius, e.g. 0.5–5 pt
mat.exp.size <- matrix(
  scales::rescale(
    as.numeric(avg.exp.scaled.use),
    to = c(0.5, 5)
  ),
  nrow = nrow(avg.exp.scaled.use),
  ncol = ncol(avg.exp.scaled.use),
  dimnames = dimnames(avg.exp.scaled.use)
)

## Trends × TFs, matching mat.contrib.t

mat.contrib.t <- t(mat.contrib)
mat.exp.size.t <- t(mat.exp.size)

## cluster (still based on TF, now columns)
mat.contrib.scaled <- t(scale(t(mat.contrib)))
mat.contrib.scaled[is.na(mat.contrib.scaled)] <- 0
hc.tf <- hclust(dist(mat.contrib.scaled))

## contribution color


ht <- Heatmap(
  mat.contrib.t,
  name = "TF contribution",
  col = rev(paletteer_c("grDevices::YlGnBu", 5)),
  
  cluster_columns = TRUE,
  cluster_rows = FALSE,
  
  show_column_dend = TRUE,
  column_dend_side = "top",
  
  column_names_side = "bottom",
  row_names_side = "left",
  column_names_rot = 45,
  
  column_title = "TF",
  row_title = "Trend",
  
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.circle(
      x = x,
      y = y,
      r = unit(mat.exp.size.t[i, j], "pt"),
      gp = gpar(fill = NA, col = "black", lwd = 0.6)
    )
  }
)

## -----------------------------
## create dot size legend
## -----------------------------
size.breaks <- c(
  min(mat.exp.size.t),
  median(mat.exp.size.t),
  max(mat.exp.size.t)
)

lgd.size <- Legend(
  title = "Scaled expression",
  at = round(size.breaks, 2),
  type = "points",
  pch = 21,
  size = unit(size.breaks, "pt"),
  legend_gp = gpar(col = "black", fill = NA)
)

## draw with legend


pdf('../BrainVar2-RNA-V2/result/fig4/N2_GRN_compare_btw_trends/L23IT_regulon_contribution_for_alltrends_heatmap_top10.pdf', width = 8, height = 3)
draw(
  ht,
  annotation_legend_list = list(lgd.size)
)
dev.off()



##################################################
## Section: polish heatmap, flipped
##################################################
## TF x Trend
mat.contrib.flip <- mat.contrib
mat.exp.size.flip <- mat.exp.size

ht.flip <- Heatmap(
  mat.contrib.flip,
  name = "TF contribution",
  col = rev(paletteer_c("grDevices::YlGnBu", 5)),
  
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  
  show_row_dend = TRUE,
  row_dend_side = "left",
  
  row_names_side = "right",
  column_names_side = "top",
  
  column_names_rot = 45,
  
  row_title = "TF",
  column_title = "Trend",
  
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.circle(
      x = x,
      y = y,
      r = unit(mat.exp.size.flip[i, j], "pt"),
      gp = gpar(fill = NA, col = "black", lwd = 0.6)
    )
  }
)

size.breaks <- c(
  min(mat.exp.size.flip),
  median(mat.exp.size.flip),
  max(mat.exp.size.flip)
)

lgd.size <- Legend(
  title = "Scaled expression",
  at = round(size.breaks, 2),
  type = "points",
  pch = 21,
  size = unit(size.breaks, "pt"),
  legend_gp = gpar(col = "black", fill = NA)
)

pdf('../BrainVar2-RNA-V2/result/fig4/N2_GRN_compare_btw_trends/L23IT_regulon_contribution_for_alltrends_heatmap_top10_flip.pdf', width = 6, height = 6)
draw(
  ht.flip,
  annotation_legend_list = list(lgd.size)
)
dev.off()

