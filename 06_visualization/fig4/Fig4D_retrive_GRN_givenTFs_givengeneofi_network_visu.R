##################################################
## Project: BrainVar2 SCENIC+ Analysis
## Script purpose: Load SCENIC+ results in R and visualize TF activity
## Date: 2025-03-04
## Author: Yuting Liu
##################################################

## Section: Set Environment
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")


library(hdWGCNA)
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
library(paletteer)

set.seed(100)

source('../Functions/Seuart/BV_colorpalette.R')

#------------------#
# Load GRN per period
#------------------#
get_grn <- function(period) {
  fread(paste0("../BrainVar2-ATAC/data/scenicplus/res_peakbyperiod/", period, "/outs/scplus_pipeline/Snakemake/eRegulon_direct.tsv")) %>%
    filter(str_detect(eRegulon_name, "\\+/\\+")) %>%
    dplyr::select(Gene, TF, eRegulon_name, importance_TF2G, regulation, rho_TF2G) %>%
    distinct()
}


celltype.sel = 'L23IT'
hub.df <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')
hub.df <- hub.df[[celltype.sel]]
hub.ls <- split(hub.df$gene_name, f = hub.df$module)


hub.df <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')
hub.df = do.call('rbind', hub.df)
hub.df = hub.df[which(hub.df$module %in% paste0('T', 3:5)),]
hub.df = hub.df[which(hub.df$celltype %in% c('L23IT', 'L4IT')),]
hub.gene = unique(hub.df$gene_name)

## Section: grn for given TFs
##################################################
## Plot regulons for given TFs (TF -> target genes)
plot_regulons_from_tfs_igraph <- function(period,
                                          tf_set,
                                          target_genes = NULL,
                                          top_n_targets = 50,
                                          min_importance = NULL,
                                          seed = 100,
                                          edge.alpha = 0.25,
                                          vertex.label.cex = 0.7,
                                          tf.vertex.size = 8,
                                          gene.vertex.size = 3) {
  
  set.seed(seed)
  
  gr <- get_grn(period)
  
  edges <- gr %>%
    filter(TF %in% tf_set)
  
  if (!is.null(target_genes)) {
    edges <- edges %>%
      filter(Gene %in% target_genes)
  }
  
  edges <- edges %>%
    select(from = TF, to = Gene, importance_TF2G) %>%
    distinct()
  
  if (!is.null(min_importance)) {
    edges <- edges %>%
      filter(importance_TF2G >= min_importance)
  }
  
  if (!is.null(top_n_targets)) {
    edges <- edges %>%
      group_by(from) %>%
      slice_max(
        order_by = importance_TF2G,
        n = top_n_targets,
        with_ties = FALSE
      ) %>%
      ungroup()
  }
  
  if (nrow(edges) == 0) {
    stop("No TF-target edges left after filtering.")
  }
  
  nodes <- tibble(name = unique(c(edges$from, edges$to))) %>%
    mutate(
      type = if_else(name %in% tf_set, "TF", "Gene"),
      color = if_else(type == "TF", "red", "gray80"),
      size = if_else(type == "TF", tf.vertex.size, gene.vertex.size),
      label = if_else(type == "TF", name, name),
      fontcolor = "black"
    )
  
  g <- igraph::graph_from_data_frame(
    d = edges,
    directed = TRUE,
    vertices = nodes
  )
  
  l <- igraph::layout_nicely(g)
  
  plot(
    g,
    layout = l,
    edge.color = adjustcolor("gray50", alpha.f = edge.alpha),
    edge.width = scales::rescale(
      igraph::E(g)$importance_TF2G,
      to = c(0.3, 2)
    ),
    edge.arrow.size = 0.25,
    edge.curved = 0,
    vertex.color = igraph::V(g)$color,
    vertex.frame.color = NA,
    vertex.size = igraph::V(g)$size,
    vertex.label = igraph::V(g)$label,
    vertex.label.color = igraph::V(g)$fontcolor,
    vertex.label.family = "Helvetica",
    vertex.label.font = ifelse(igraph::V(g)$type == "TF", 2, 1),
    vertex.label.cex = vertex.label.cex,
    main = paste0("Regulons for TFs - ", period)
  )
  
  invisible(g)
}

tf_set = c('RARB', 'THRA', 'THRB')
period = 'P8'

pdf('results_scenic/N13_regulon_for_givenGenes/PutativeTargets_for_THRB_RARB_network.pdf', width = 5, height = 5)

plot_regulons_from_tfs_igraph(
    period = period,
    tf_set = tf_set,          # <-- define tf_set before this call
   target_genes = hub.gene,
    top_n_targets = 1000,       # adjust as you like
    min_importance = NULL
  )

dev.off()


celltype <- 'L23IT'
combined <- readRDS(paste0('data/genemodule/WGCNA_modules/', celltype, '_mfuzzm10_seurat_wgcna_D250910.rds'))

plot_regulon_hub_style <- function(seurat_obj,
                                   period,
                                   tf,
                                   target_genes,
                                   top_n_targets = 50,
                                   wgcna_name = NULL,
                                   seed = 100,
                                   edge.alpha = 0.35,
                                   tf.edge.alpha = 0.45,
                                   vertex.label.cex = 0.8,
                                   tf.vertex.size = 8,
                                   gene.vertex.size = 4,
                                   layout = c("nicely", "fr")) {
  
  layout <- match.arg(layout)
  set.seed(seed)
  
  if (is.null(wgcna_name)) {
    wgcna_name <- seurat_obj@misc$active_wgcna
  }
  
  #------------------#
  # GRN targets
  #------------------#
  gr <- get_grn(period) %>%
    dplyr::filter(TF %in% tf, Gene %in% target_genes) %>%
    dplyr::arrange(dplyr::desc(importance_TF2G))
  
  if (!is.null(top_n_targets)) {
    gr <- gr %>% dplyr::slice_head(n = top_n_targets)
  }
  
  genes.use <- unique(gr$Gene)
  
  #------------------#
  # TOM + module info
  #------------------#
  modules <- GetModules(seurat_obj, wgcna_name)
  TOM <- GetTOM(seurat_obj, wgcna_name)
  
  genes.use <- intersect(genes.use, rownames(TOM))
  genes.use <- intersect(genes.use, modules$gene_name)
  
  if (length(genes.use) < 3) {
    stop("Too few target genes overlap with TOM/modules.")
  }
  
  subset_TOM <- TOM[genes.use, genes.use]
  
  #------------------#
  # TOM edges
  #------------------#
  edge_cutoff <- min(sapply(seq_len(nrow(subset_TOM)), function(i) {
    max(subset_TOM[i, ], na.rm = TRUE)
  }))
  
  edge_df <- reshape2::melt(subset_TOM) %>%
    dplyr::filter(Var1 != Var2, value >= edge_cutoff) %>%
    dplyr::mutate(
      Var1 = as.character(Var1),
      Var2 = as.character(Var2)
    ) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(pair = paste(sort(c(Var1, Var2)), collapse = "_")) %>%
    dplyr::ungroup() %>%
    dplyr::distinct(pair, .keep_all = TRUE) %>%
    dplyr::transmute(
      from = Var1,
      to = Var2,
      value = value,
      edge_type = "TOM",
      color = "#FA8072",
      width = scales::rescale(value, to = c(0.2, 1.5))
    )
  
  #------------------#
  # TF -> target edges
  #------------------#
  tf_edges <- gr %>%
    dplyr::filter(Gene %in% genes.use) %>%
    dplyr::select(from = TF, to = Gene, importance_TF2G) %>%
    dplyr::mutate(
      value = importance_TF2G,
      edge_type = "TF_target",
      color = "blue",
      width = scales::rescale(value, to = c(1, 3))
    ) %>%
    dplyr::select(from, to, value, edge_type, color, width)
  
  edge_df <- dplyr::bind_rows(edge_df, tf_edges)
  
  
  # filter edges
  tom_cutoff <- 0.006
  edge_df <- edge_df %>%
    filter(value >= tom_cutoff) 
    #group_by(from) %>%
    #slice_max(value, n = 5) %>%
    #ungroup()
  
  #------------------#
  # Nodes, including TF
  #------------------#
  gene_nodes <- modules %>%
    dplyr::filter(gene_name %in% genes.use) %>%
    dplyr::mutate(
      name = gene_name,
      type = "Gene",
      size = gene.vertex.size,
      label = gene_name,
      color = "red",
      fontcolor = "black"
    ) %>%
    dplyr::select(name, type, size, label, color, fontcolor)
  
  tf_node <- tibble::tibble(
    name = tf,
    type = "TF",
    size = tf.vertex.size,
    label = tf,
    color = "yellow",
    fontcolor = "black"
  )
  
  nodes <- dplyr::bind_rows(gene_nodes, tf_node) %>%
    dplyr::distinct(name, .keep_all = TRUE)
  
  #------------------#
  # Build graph
  #------------------#
  g <- igraph::graph_from_data_frame(
    d = edge_df,
    directed = TRUE,
    vertices = nodes
  )
  
  # layout
  if (layout == "nicely") {
    l <- igraph::layout_nicely(g)
  } else {
    l <- igraph::layout_with_fr(g)
  }
  
  # optionally force TF closer to center
  tf.idx <- which(igraph::V(g)$name == tf)
  if (length(tf.idx) == 1) {
    l[tf.idx, ] <- c(0, 0)
  }
  
  # edge alpha by type
  edge_col <- ifelse(
    igraph::E(g)$edge_type == "TF_target",
    adjustcolor(igraph::E(g)$color, alpha.f = tf.edge.alpha),
    adjustcolor(igraph::E(g)$color, alpha.f = edge.alpha)
  )
  
  #------------------#
  # Plot
  #------------------#
  plot(
    g,
    layout = l,
    
    edge.color = edge_col,
    edge.width = igraph::E(g)$width,
    edge.curved = 0.25,
    edge.arrow.size = ifelse(igraph::E(g)$edge_type == "TF_target", 0.25, 0),
    
    vertex.color = igraph::V(g)$color,
    vertex.frame.color = NA,
    vertex.size = igraph::V(g)$size,
    
    vertex.label = igraph::V(g)$label,
    vertex.label.family = "Helvetica",
    vertex.label.font = ifelse(igraph::V(g)$type == "TF", 2, 3),
    vertex.label.color = igraph::V(g)$fontcolor,
    vertex.label.cex = vertex.label.cex,
    
    main = paste0(tf, " regulon hub-style network - ", period)
  )
  
  invisible(list(
    graph = g,
    edges = edge_df,
    nodes = nodes,
    targets = genes.use,
    grn = gr
  ))
}

plot_regulon_hub_style <- function(seurat_obj,
                                   period,
                                   tf,
                                   target_genes,
                                   top_n_targets = 50,
                                   wgcna_name = NULL,
                                   seed = 100,
                                   edge.alpha = 0.25,
                                   tf.edge.alpha = 0.55,
                                   vertex.label.cex = 0.8,
                                   tf.vertex.size = 9,
                                   gene.vertex.size = 4,
                                   shared.vertex.size = 5,
                                   tom_cutoff = 0.006,
                                   layout = c("nicely", "fr")) {
  
  layout <- match.arg(layout)
  set.seed(seed)
  
  if (is.null(wgcna_name)) {
    wgcna_name <- seurat_obj@misc$active_wgcna
  }
  
  tf <- unique(tf)
  
  #------------------#
  # TF colors
  #------------------#
  tf.cols <- c(
    RARB = "#E41A1C",
    THRB = "#377EB8",
    NR4A2 = "#4DAF4A",
    SOX5 = "#984EA3"
  )
  tf.cols2 <- c(
    RARB = 'red',
    THRB = 'blue'
  )
  
  missing.cols <- setdiff(tf, names(tf.cols))
  if (length(missing.cols) > 0) {
    extra.cols <- grDevices::rainbow(length(missing.cols))
    names(extra.cols) <- missing.cols
    tf.cols <- c(tf.cols, extra.cols)
  }
  
  tf.cols <- tf.cols[tf]
  shared.col <- "#FFD92F"
  gene.default.col <- "gray80"
  tom.edge.col <- "#FA8072"
  
  #------------------#
  # GRN targets: top N per TF
  #------------------#
  gr_all <- get_grn(period) %>%
    dplyr::filter(TF %in% tf)
  
  gr <- gr_all %>%
    dplyr::filter(Gene %in% target_genes) %>%
    dplyr::arrange(TF, dplyr::desc(importance_TF2G))
  
  if (!is.null(top_n_targets)) {
    gr_top <- gr %>%
      dplyr::group_by(TF) %>%
      dplyr::slice_max(
        order_by = importance_TF2G,
        n = top_n_targets,
        with_ties = FALSE
      ) %>%
      dplyr::ungroup()
    
    # 🔥 force include CBLN2 from full GRN
    gr_cbln2 <- gr_all %>%
      dplyr::filter(Gene == "CBLN2")
    
    gr <- dplyr::bind_rows(gr_top, gr_cbln2) %>%
      dplyr::distinct()
  }
  
  if (nrow(gr) == 0) {
    stop("No GRN edges found after filtering.")
  }
  
  # target annotation
  target_anno <- gr %>%
    dplyr::distinct(TF, Gene) %>%
    dplyr::group_by(Gene) %>%
    dplyr::summarise(
      n_tf = dplyr::n_distinct(TF),
      tf_hit = paste(sort(unique(TF)), collapse = "/"),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      target_class = ifelse(n_tf > 1, "Shared", tf_hit)
    )
  
  genes.use <- unique(gr$Gene)
  
  #------------------#
  # TOM + module info
  #------------------#
  modules <- GetModules(seurat_obj, wgcna_name)
  TOM <- GetTOM(seurat_obj, wgcna_name)
  
  genes.use <- intersect(genes.use, rownames(TOM))
  genes.use <- intersect(genes.use, modules$gene_name)
  
  if (length(genes.use) < 3) {
    stop("Too few target genes overlap with TOM/modules.")
  }
  
  gr <- gr %>% dplyr::filter(Gene %in% genes.use)
  target_anno <- target_anno %>% dplyr::filter(Gene %in% genes.use)
  
  subset_TOM <- TOM[genes.use, genes.use]
  
  #------------------#
  # TOM edges
  #------------------#
  edge_df <- reshape2::melt(subset_TOM) %>%
    dplyr::filter(
      Var1 != Var2,
      value >= tom_cutoff
    ) %>%
    dplyr::mutate(
      Var1 = as.character(Var1),
      Var2 = as.character(Var2)
    ) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(pair = paste(sort(c(Var1, Var2)), collapse = "_")) %>%
    dplyr::ungroup() %>%
    dplyr::distinct(pair, .keep_all = TRUE) %>%
    dplyr::transmute(
      from = Var1,
      to = Var2,
      value = value,
      edge_type = "TOM",
      color = tom.edge.col,
      width = scales::rescale(value, to = c(0.2, 1.5))
    )
  
  #------------------#
  # TF -> target edges
  #------------------#
  tf_edges <- gr %>%
    dplyr::filter(Gene %in% genes.use) %>%
    dplyr::select(from = TF, to = Gene, importance_TF2G) %>%
    dplyr::mutate(
      value = importance_TF2G,
      edge_type = "TF_target",
      color = tf.cols[from],
      width = scales::rescale(value, to = c(1, 3))
    ) %>%
    dplyr::select(from, to, value, edge_type, color, width)
  
  edge_df <- dplyr::bind_rows(edge_df, tf_edges)
  
  #------------------#
  # Nodes
  #------------------#
  gene_nodes <- modules %>%
    dplyr::filter(gene_name %in% genes.use) %>%
    dplyr::left_join(target_anno, by = c("gene_name" = "Gene")) %>%
    dplyr::mutate(
      name = gene_name,
      type = "Gene",
      size = ifelse(target_class == "Shared", shared.vertex.size, gene.vertex.size),
      label = gene_name,
      color = dplyr::case_when(
        target_class == "Shared" ~ shared.col,
        target_class %in% names(tf.cols) ~ tf.cols2[target_class],
        TRUE ~ gene.default.col
      ),
      fontcolor = "black"
    ) %>%
    dplyr::select(name, type, size, label, color, fontcolor, target_class)
  
  tf_nodes <- tibble::tibble(
    name = tf,
    type = "TF",
    size = tf.vertex.size,
    label = tf,
    color = tf.cols[tf],
    fontcolor = "black",
    target_class = "TF"
  )
  
  nodes <- dplyr::bind_rows(gene_nodes, tf_nodes) %>%
    dplyr::distinct(name, .keep_all = TRUE)
  
  #------------------#
  # Build graph
  #------------------#
  g <- igraph::graph_from_data_frame(
    d = edge_df,
    directed = TRUE,
    vertices = nodes
  )
  
  if (layout == "nicely") {
    l <- igraph::layout_nicely(g)
  } else {
    l <- igraph::layout_with_fr(g)
  }
  
  # put TFs closer to center
  tf.idx <- which(igraph::V(g)$name %in% tf)
  if (length(tf.idx) > 0) {
    angles <- seq(0, 2 * pi, length.out = length(tf.idx) + 1)[-length(tf.idx) - 1]
    l[tf.idx, 1] <- cos(angles) * 0.15
    l[tf.idx, 2] <- sin(angles) * 0.15
  }
  
  edge_col <- ifelse(
    igraph::E(g)$edge_type == "TF_target",
    adjustcolor(igraph::E(g)$color, alpha.f = tf.edge.alpha),
    adjustcolor(igraph::E(g)$color, alpha.f = edge.alpha)
  )
  
  #------------------#
  # Plot
  #------------------#
  plot(
    g,
    layout = l,
    
    edge.color = edge_col,
    edge.width = igraph::E(g)$width,
    edge.curved = 0.25,
    edge.arrow.size = ifelse(igraph::E(g)$edge_type == "TF_target", 0.25, 0),
    
    vertex.color = igraph::V(g)$color,
    vertex.frame.color = NA,
    vertex.size = igraph::V(g)$size,
    
    vertex.label = igraph::V(g)$label,
    vertex.label.family = "Helvetica",
    vertex.label.font = ifelse(igraph::V(g)$type == "TF", 2, 3),
    vertex.label.color = igraph::V(g)$fontcolor,
    vertex.label.cex = vertex.label.cex,
    
    main = paste0(paste(tf, collapse = " + "), " regulon hub-style network - ", period)
  )
  
  invisible(list(
    graph = g,
    edges = edge_df,
    nodes = nodes,
    targets = genes.use,
    target_anno = target_anno,
    grn = gr,
    tf_colors = tf.cols
  ))
}

hub.gene <- unique(c(hub.ls$T5, hub.ls$T4))



pdf('result/fig4/N8_retrive_GRN_givenTFs_givengeneofi_network/L23IT_RARBTHRB_target_in_T4T5_network.pdf', width = 18, height = 18)
res <- plot_regulon_hub_style(
  seurat_obj = combined,
  period = "P10",
  tf = c("RARB", "THRB"),
  target_genes = hub.gene,
  top_n_targets = 50,
  layout = "nicely",
  tom_cutoff = 0.006, 
  tf.vertex.size = 4, 
  gene.vertex.size = 2, 
  shared.vertex.size = 2
)


dev.off()


res <- plot_regulon_hub_style(
  seurat_obj = combined,
  period = "P10",
  tf = c("RARB", "THRB"),
  target_genes = hub.gene,
  top_n_targets = 50,
  layout = "nicely",
  tom_cutoff = 0.006, 
  tf.vertex.size = 4, 
  gene.vertex.size = 2, 
  shared.vertex.size = 2, 
  edge.alpha = 0
)


pdf('result/fig4/N8_retrive_GRN_givenTFs_givengeneofi_network/L23IT_RARBTHRB_target_in_T4T5_network_rotate_v2.pdf', width = 18, height = 18)
g <- res$graph
# make only TF_target visible
edge_col <- rep(NA, igraph::ecount(g))
edge_wid <- rep(0,  igraph::ecount(g))

is_tf <- igraph::E(g)$edge_type == "TF_target"

edge_col[is_tf] <- adjustcolor(igraph::E(g)$color[is_tf], alpha.f = 0.7)
edge_wid[is_tf] <- igraph::E(g)$width[is_tf]


l <- igraph::layout_nicely(g)

# optional rotate first
 l <- cbind(l[, 2], -l[, 1])

# center RARB / THRB
center_tfs <- c("RARB", "THRB")
tf.idx <- match(center_tfs, igraph::V(g)$name)
tf.idx <- tf.idx[!is.na(tf.idx)]

l[tf.idx, ] <- matrix(
  c(
    -0.15, 0,
    0.15, 0
  ),
  ncol = 2,
  byrow = TRUE
)[seq_along(tf.idx), ]

plot(
  g,
  layout = l,
  edge.color = edge_col,
  edge.width = edge_wid,
  edge.curved = ifelse(is_tf, 0.25, 0),
  edge.arrow.size = ifelse(is_tf, 0.25, 0),
  
  vertex.color = igraph::V(g)$color,
  vertex.frame.color = NA,
  vertex.size = 1.2,
  
  vertex.label = igraph::V(g)$label,
  vertex.label.family = "Helvetica",
  vertex.label.font = ifelse(igraph::V(g)$type == "TF", 2, 3),
  vertex.label.color = igraph::V(g)$fontcolor,
  vertex.label.cex = 0.8
)
dev.off()




##################################################
## Section: visu network 
##################################################

library(tidyverse)
library(tidygraph)
library(ggraph)
library(igraph)
library(ggforce)

library(tidyverse)
library(tidygraph)
library(ggraph)
library(ggforce)

library(tidyverse)
library(tidygraph)
library(ggraph)

plot_tf_target_radial <- function(period,
                                  tf = c("RARB", "THRB"),
                                  target_genes,
                                  top_n_targets = 50,
                                  seed = 100,
                                  tf_gap = 4.4,
                                  gene_radius = 1.4,
                                  shared_height = 1.8) {
  
  set.seed(seed)
  tf <- unique(tf)
  
  #------------------#
  # Retrieve GRN
  #------------------#
  gr_all <- get_grn(period) %>%
    dplyr::filter(
      TF %in% tf,
      Gene %in% target_genes
    ) %>%
    dplyr::arrange(TF, dplyr::desc(importance_TF2G))
  
  if (!is.null(top_n_targets)) {
    gr <- gr_all %>%
      dplyr::group_by(TF) %>%
      dplyr::slice_max(
        order_by = importance_TF2G,
        n = top_n_targets,
        with_ties = FALSE
      ) %>%
      dplyr::ungroup()
  } else {
    gr <- gr_all
  }
  
  if (nrow(gr) == 0) {
    stop("No TF-target edges found after filtering.")
  }
  
  #------------------#
  # Target annotation
  #------------------#
  target_anno <- gr %>%
    dplyr::distinct(TF, Gene) %>%
    dplyr::group_by(Gene) %>%
    dplyr::summarise(
      n_tf = dplyr::n_distinct(TF),
      tf_hit = paste(sort(unique(TF)), collapse = "/"),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      target_class = dplyr::case_when(
        n_tf > 1 ~ "Shared",
        TRUE ~ tf_hit
      )
    )
  
  #------------------#
  # Edges
  #------------------#
  edges <- gr %>%
    dplyr::select(from = TF, to = Gene, importance_TF2G) %>%
    dplyr::left_join(target_anno, by = c("to" = "Gene")) %>%
    dplyr::mutate(
      edge_class = from,
      edge_type = dplyr::case_when(
        from == to ~ "self_loop",
        TRUE ~ "TF_target"
      )
    )
  
  #------------------#
  # Nodes
  #------------------#
  nodes <- tibble::tibble(name = unique(c(edges$from, edges$to))) %>%
    dplyr::left_join(target_anno, by = c("name" = "Gene")) %>%
    dplyr::mutate(
      type = ifelse(name %in% tf, "TF", "Gene"),
      target_class = dplyr::case_when(
        type == "TF" ~ "TF",
        is.na(target_class) ~ "Other",
        TRUE ~ target_class
      )
    )
  
  #------------------#
  # Manual layout
  #------------------#
  tf_pos <- tibble::tibble(
    name = tf,
    x = seq(-tf_gap / 2, tf_gap / 2, length.out = length(tf)),
    y = 0
  )
  
  rarb_genes <- target_anno %>%
    dplyr::filter(target_class == "RARB") %>%
    dplyr::filter(!Gene %in% tf) %>%
    dplyr::arrange(Gene) %>%
    dplyr::pull(Gene)
  
  rarb_pos <- NULL
  if (length(rarb_genes) > 0) {
    angles <- seq(pi * 0.55, pi * 1.45, length.out = length(rarb_genes))
    rarb_center <- tf_pos %>% dplyr::filter(name == "RARB")
    
    rarb_pos <- tibble::tibble(
      name = rarb_genes,
      x = rarb_center$x + gene_radius * cos(angles),
      y = rarb_center$y + gene_radius * sin(angles)
    )
  }
  
  thrb_genes <- target_anno %>%
    dplyr::filter(target_class == "THRB") %>%
    dplyr::filter(!Gene %in% tf) %>%
    dplyr::arrange(Gene) %>%
    dplyr::pull(Gene)
  
  thrb_pos <- NULL
  if (length(thrb_genes) > 0) {
    angles <- seq(-pi * 0.45, pi * 0.45, length.out = length(thrb_genes))
    thrb_center <- tf_pos %>% dplyr::filter(name == "THRB")
    
    thrb_pos <- tibble::tibble(
      name = thrb_genes,
      x = thrb_center$x + gene_radius * cos(angles),
      y = thrb_center$y + gene_radius * sin(angles)
    )
  }
  
  shared_genes <- target_anno %>%
    dplyr::filter(target_class == "Shared") %>%
    dplyr::filter(!Gene %in% tf) %>%
    dplyr::arrange(Gene) %>%
    dplyr::pull(Gene)
  
  shared_pos <- NULL
  if (length(shared_genes) > 0) {
    shared_pos <- tibble::tibble(
      name = shared_genes,
      x = 0,
      y = seq(shared_height, -shared_height, length.out = length(shared_genes))
    )
  }
  
  layout_df <- dplyr::bind_rows(
    tf_pos,
    rarb_pos,
    thrb_pos,
    shared_pos
  ) %>%
    dplyr::distinct(name, .keep_all = TRUE)
  
  nodes <- nodes %>%
    dplyr::left_join(layout_df, by = "name")
  
  missing_idx <- which(is.na(nodes$x) | is.na(nodes$y))
  if (length(missing_idx) > 0) {
    nodes$x[missing_idx] <- rnorm(length(missing_idx), 0, 0.2)
    nodes$y[missing_idx] <- rnorm(length(missing_idx), 0, 0.2)
  }
  
  #------------------#
  # Colors
  #------------------#
  node_cols <- c(
    "TF" = "#E41A1C",
    "Shared" = "#FFD92F",
    "RARB" = "#E68613",
    "THRB" = "#3B6FB6",
    "Other" = "gray80"
  )
  
  edge_cols <- c(
    "RARB" = "#E68613",
    "THRB" = "#3B6FB6"
  )
  
  #------------------#
  # Build graph
  #------------------#
  graph <- tidygraph::tbl_graph(
    nodes = nodes,
    edges = edges,
    directed = TRUE
  )
  
  #------------------#
  # Plot
  #------------------#
  p <- ggraph::ggraph(graph, layout = "manual", x = x, y = y) +
    
    ggraph::geom_edge_fan(
      aes(
        filter = edge_type == "TF_target",
        color = edge_class,
        width = importance_TF2G
      ),
      alpha = 0.55,
      arrow = arrow(length = unit(1.3, "mm"), type = "closed"),
      end_cap = ggraph::circle(2.2, "mm"),
      show.legend = FALSE
    ) +
    
    ggraph::geom_edge_loop(
      aes(
        filter = edge_type == "self_loop",
        color = edge_class,
        width = importance_TF2G
      ),
      alpha = 0.85,
      strength = 0.8,
      arrow = arrow(length = unit(1.5, "mm"), type = "closed"),
      show.legend = FALSE
    ) +
    
    ggraph::geom_node_point(
      aes(fill = target_class, size = type),
      shape = 21,
      color = "white",
      stroke = 0.3
    ) +
    
    ggraph::geom_node_text(
      aes(
        label = name,
        fontface = ifelse(type == "TF", "bold", "plain")
      ),
      repel = TRUE,
      size = 3.5
    ) +
    
    scale_fill_manual(values = node_cols) +
    scale_edge_color_manual(values = edge_cols) +
    scale_edge_width(range = c(0.3, 2.2)) +
    scale_size_manual(values = c("TF" = 11, "Gene" = 4)) +
    coord_equal(clip = "off") +
    theme_void() +
    theme(
      legend.position = "right",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      plot.margin = margin(20, 40, 20, 40)
    ) +
    ggtitle(paste0(paste(tf, collapse = " + "), " target genes in ", period))
  
  return(list(
    plot = p,
    grn = gr,
    target_anno = target_anno,
    nodes = nodes,
    edges = edges,
    graph = graph
  ))
}


hub.gene <- unique(c(hub.ls$T5, hub.ls$T4))

res <- plot_tf_target_radial(
  period = "P10",
  tf = c("RARB", "THRB"),
  target_genes = hub.gene,
  top_n_targets = 50,
  tf_gap = 4.4,
  gene_radius = 1.5,
  shared_height = 1.8
)

pdf('result/fig4/N8_retrive_GRN_givenTFs_givengeneofi_network/L23IT_RARBTHRB_target_in_T4T5_network_radial.pdf', width = 8, height = 6)
res$plot
dev.off()



plot_tf_target_tri_radial <- function(
    period,
    tf = c("RARB", "THRB", "THRA"),
    target_genes,
    top_n_targets = 50,
    seed = 100,
    tf_radius = 2.6,
    gene_radius = 1.5,
    shared_radius = 0.9
) {
  
  set.seed(seed)
  tf <- unique(tf)
  
  if (length(tf) < 2) {
    stop("Please provide at least two TFs.")
  }
  
  #------------------#
  # Retrieve GRN
  #------------------#
  gr_all <- get_grn(period) %>%
    dplyr::filter(
      TF %in% tf,
      Gene %in% target_genes
    ) %>%
    dplyr::arrange(TF, dplyr::desc(importance_TF2G))
  
  if (!is.null(top_n_targets)) {
    gr <- gr_all %>%
      dplyr::group_by(TF) %>%
      dplyr::slice_max(
        order_by = importance_TF2G,
        n = top_n_targets,
        with_ties = FALSE
      ) %>%
      dplyr::ungroup()
  } else {
    gr <- gr_all
  }
  
  if (nrow(gr) == 0) {
    stop("No TF-target edges found after filtering.")
  }
  
  # Remove TFs without any retained target edges
  tf_present <- tf[tf %in% gr$TF]
  
  if (length(tf_present) < length(tf)) {
    warning(
      "No retained edges were found for: ",
      paste(setdiff(tf, tf_present), collapse = ", ")
    )
  }
  
  tf <- tf_present
  
  #------------------#
  # Target annotation
  #------------------#
  target_anno <- gr %>%
    dplyr::distinct(TF, Gene) %>%
    dplyr::group_by(Gene) %>%
    dplyr::summarise(
      n_tf = dplyr::n_distinct(TF),
      tf_hit = paste(tf[tf %in% unique(TF)], collapse = "/"),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      target_class = dplyr::case_when(
        n_tf > 1 ~ "Shared",
        TRUE ~ tf_hit
      )
    )
  
  #------------------#
  # Edges
  #------------------#
  edges <- gr %>%
    dplyr::select(
      from = TF,
      to = Gene,
      importance_TF2G
    ) %>%
    dplyr::left_join(
      target_anno,
      by = c("to" = "Gene")
    ) %>%
    dplyr::mutate(
      edge_class = from,
      edge_type = dplyr::if_else(
        from == to,
        "self_loop",
        "TF_target"
      )
    )
  
  #------------------#
  # Nodes
  #------------------#
  nodes <- tibble::tibble(
    name = unique(c(edges$from, edges$to))
  ) %>%
    dplyr::left_join(
      target_anno,
      by = c("name" = "Gene")
    ) %>%
    dplyr::mutate(
      type = dplyr::if_else(
        name %in% tf,
        "TF",
        "Gene"
      ),
      target_class = dplyr::case_when(
        type == "TF" ~ "TF",
        is.na(target_class) ~ "Other",
        TRUE ~ target_class
      )
    )
  
  #------------------#
  # TF positions
  #------------------#
  # Put the first TF at the upper-left for a three-TF layout.
  tf_angles <- seq(
    pi / 2,
    pi / 2 + 2 * pi,
    length.out = length(tf) + 1
  )[-(length(tf) + 1)]
  
  tf_pos <- tibble::tibble(
    name = tf,
    tf_angle = tf_angles,
    x = tf_radius * cos(tf_angles),
    y = tf_radius * sin(tf_angles)
  )
  
  #------------------#
  # TF-specific genes
  #------------------#
  specific_pos_list <- lapply(
    seq_along(tf),
    function(i) {
      
      current_tf <- tf[i]
      current_angle <- tf_angles[i]
      
      current_genes <- target_anno %>%
        dplyr::filter(
          target_class == current_tf,
          !Gene %in% tf
        ) %>%
        dplyr::arrange(Gene) %>%
        dplyr::pull(Gene)
      
      if (length(current_genes) == 0) {
        return(NULL)
      }
      
      # Genes form an outward-facing arc around each TF.
      angle_spread <- min(
        pi * 0.8,
        max(pi * 0.25, length(current_genes) * 0.035)
      )
      
      gene_angles <- seq(
        current_angle - angle_spread / 2,
        current_angle + angle_spread / 2,
        length.out = length(current_genes)
      )
      
      current_center <- tf_pos %>%
        dplyr::filter(name == current_tf)
      
      tibble::tibble(
        name = current_genes,
        x = current_center$x +
          gene_radius * cos(gene_angles),
        y = current_center$y +
          gene_radius * sin(gene_angles)
      )
    }
  )
  
  specific_pos <- dplyr::bind_rows(specific_pos_list)
  
  #------------------#
  # Shared genes
  #------------------#
  shared_genes <- target_anno %>%
    dplyr::filter(
      target_class == "Shared",
      !Gene %in% tf
    ) %>%
    dplyr::arrange(
      dplyr::desc(n_tf),
      Gene
    ) %>%
    dplyr::pull(Gene)
  
  shared_pos <- NULL
  
  if (length(shared_genes) > 0) {
    
    if (length(shared_genes) == 1) {
      
      shared_pos <- tibble::tibble(
        name = shared_genes,
        x = 0,
        y = 0
      )
      
    } else {
      
      # Arrange shared genes in concentric circles.
      n_per_ring <- 12
      shared_index <- seq_along(shared_genes)
      
      ring_id <- ceiling(shared_index / n_per_ring)
      
      shared_pos <- tibble::tibble(
        name = shared_genes,
        ring_id = ring_id,
        index_in_ring = ave(
          shared_index,
          ring_id,
          FUN = seq_along
        ),
        n_in_ring = ave(
          shared_index,
          ring_id,
          FUN = length
        )
      ) %>%
        dplyr::mutate(
          angle = 2 * pi *
            (index_in_ring - 1) /
            n_in_ring,
          radius = shared_radius +
            (ring_id - 1) * 0.55,
          x = radius * cos(angle),
          y = radius * sin(angle)
        ) %>%
        dplyr::select(name, x, y)
    }
  }
  
  #------------------#
  # Complete layout
  #------------------#
  layout_df <- dplyr::bind_rows(
    tf_pos %>% dplyr::select(name, x, y),
    specific_pos,
    shared_pos
  ) %>%
    dplyr::distinct(name, .keep_all = TRUE)
  
  nodes <- nodes %>%
    dplyr::left_join(
      layout_df,
      by = "name"
    )
  
  missing_idx <- which(
    is.na(nodes$x) |
      is.na(nodes$y)
  )
  
  if (length(missing_idx) > 0) {
    nodes$x[missing_idx] <- rnorm(
      length(missing_idx),
      0,
      0.2
    )
    
    nodes$y[missing_idx] <- rnorm(
      length(missing_idx),
      0,
      0.2
    )
  }
  
  #------------------#
  # Colors
  #------------------#
  default_tf_cols <- c(
    "#E68613",
    "#3B6FB6",
    "#009E73",
    "#CC79A7",
    "#56B4E9",
    "#D55E00",
    "#0072B2"
  )
  
  tf_cols <- stats::setNames(
    default_tf_cols[
      seq_len(length(tf))
    ],
    tf
  )
  
  node_cols <- c(
    "TF" = "#E41A1C",
    "Shared" = "#FFD92F",
    tf_cols,
    "Other" = "gray80"
  )
  
  edge_cols <- tf_cols
  
  #------------------#
  # Build graph
  #------------------#
  graph <- tidygraph::tbl_graph(
    nodes = nodes,
    edges = edges,
    directed = TRUE
  )
  
  #------------------#
  # Plot
  #------------------#
  p <- ggraph::ggraph(
    graph,
    layout = "manual",
    x = x,
    y = y
  ) +
    
    ggraph::geom_edge_fan(
      aes(
        filter = edge_type == "TF_target",
        color = edge_class,
        width = importance_TF2G
      ),
      alpha = 0.55,
      arrow = grid::arrow(
        length = grid::unit(1.3, "mm"),
        type = "closed"
      ),
      end_cap = ggraph::circle(
        2.2,
        "mm"
      ),
      show.legend = FALSE
    ) +
    
    ggraph::geom_edge_loop(
      aes(
        filter = edge_type == "self_loop",
        color = edge_class,
        width = importance_TF2G
      ),
      alpha = 0.85,
      strength = 0.8,
      arrow = grid::arrow(
        length = grid::unit(1.5, "mm"),
        type = "closed"
      ),
      show.legend = FALSE
    ) +
    
    ggraph::geom_node_point(
      aes(
        fill = target_class,
        size = type
      ),
      shape = 21,
      color = "white",
      stroke = 0.3
    ) +
    
    ggraph::geom_node_text(
      aes(
        label = name,
        fontface = ifelse(
          type == "TF",
          "bold",
          "plain"
        )
      ),
      repel = TRUE,
      size = 3.5
    ) +
    
    scale_fill_manual(
      values = node_cols,
      breaks = c(
        "TF",
        "Shared",
        tf,
        "Other"
      ),
      drop = FALSE
    ) +
    
    scale_edge_color_manual(
      values = edge_cols
    ) +
    
    scale_edge_width(
      range = c(0.3, 2.2)
    ) +
    
    scale_size_manual(
      values = c(
        "TF" = 11,
        "Gene" = 4
      )
    ) +
    
    coord_equal(
      clip = "off"
    ) +
    
    theme_void() +
    
    theme(
      legend.position = "right",
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 16
      ),
      plot.margin = margin(
        30,
        50,
        30,
        50
      )
    ) +
    
    ggtitle(
      paste0(
        paste(tf, collapse = " + "),
        " target genes in ",
        period
      )
    )
  
  return(
    list(
      plot = p,
      grn = gr,
      target_anno = target_anno,
      nodes = nodes,
      edges = edges,
      graph = graph,
      tf_position = tf_pos
    )
  )
}

res <- plot_tf_target_tri_radial(
  period = "P8",
  tf = c("RARB", "THRB", "THRA"),
  target_genes = hub.gene,
  top_n_targets = 50
)

res$plot
