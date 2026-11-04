##################################################
## Project: BrainVar2 SCENIC+ Analysis
## Script purpose: Load SCENIC+ results in R and visualize TF activity
## Date: 2025-03-04
## Author: Yuting Liu
##################################################

## Section: Set Environment
##################################################
setwd("/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2")

# Load Required Libraries
library(Seurat)
library(SCopeLoomR)
library(AUCell)
library(SCENIC)
library(tidyverse)
library(ComplexHeatmap)

library(reshape2)

library(dplyr)
library(ggplot2)



## Section: load regulon and trend genes
##################################################
get_grn <- function(period){
  # Set Working Directory and File Paths
  work_dir <- paste0("../BrainVar2-ATAC/data/scenicplus/res_peakbyperiod/", period, "/outs/scplus_pipeline/Snakemake/")
  
  df.grn <- fread(file.path(work_dir, "eRegulon_direct.tsv"))
  df.grn <- df.grn[grep('\\+/\\+', df.grn$eRegulon_name),]
  df.grn <- df.grn[, c('Gene', 'TF', 'eRegulon_name', 'importance_TF2G', 'regulation', 'rho_TF2G')]
  df.grn <- df.grn[!duplicated(df.grn),]
  
  return(df.grn)
}

# load genes
hub.ls <- readRDS('../BrainVar2-RNA-V2/data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')
celltype <- 'L23IT'
deg.ls <- hub.ls$L23IT
deg.ls <- split(deg.ls$gene_name, f = deg.ls$module)


## Section: retrieve regulons given one trend
##################################################
# visualize 
# Load required libraries
library(tidyverse)
library(tidygraph)
library(ggraph)
library(data.table)
library(igraph)



visuGRN <- function(period, trend){
 
  gene.sel <- deg.ls[[trend]]
  
  grn <- get_grn(period)
  grn.sub <- grn[which(grn$Gene %in% gene.sel),]
  
  
  
  # Step 1: Create edges data frame (TF -> Gene)
  edges <- grn.sub %>%
    dplyr::select(from = TF, to = Gene) %>%
    as_tibble()
  
  # Step 2: Count target genes per TF
  tf_sizes <- edges %>%
    dplyr::count(from, name = "size")
  
  # Step 3: Keep TFs with more than 10 targets
  tfs_to_keep <- tf_sizes %>%
    filter(size > 15) %>%
    pull(from)
  
  # Step 4: Filter edges and recompute TF sizes
  edges_filtered <- edges %>%
    filter(from %in% tfs_to_keep)
  
  tf_sizes_filtered <- edges_filtered %>%
    dplyr::count(from, name = "size")
  
  # Step 5: Define node tables
  tf_nodes <- tf_sizes_filtered %>%
    rename(name = from) %>%
    mutate(
      type = "TF",
      color = "red",
      label = name,  # Label only TFs
      border = name %in% gene.sel  # Border if TF in gene.sel
    )
  
  gene_nodes <- edges_filtered %>%
    distinct(to) %>%
    rename(name = to) %>%
    mutate(
      type = "Gene",
      size = 1,
      color = "gray",
      label = NA,  # No label for genes
      border = name %in% gene.sel  # Border if gene in gene.sel
    )
  
  # Bind node data
  # Add border color: black if in gene.sel, else same as fill
  nodes_filtered <- bind_rows(tf_nodes, gene_nodes) %>% 
    mutate(
      label = if_else(type == "TF", name, NA_character_),
      border_color = if_else((name %in% gene.sel & type == 'TF'), "black", color)
    )
  
  # >>> Remove nodes without edges <<<
  nodes_in_edges <- union(edges_filtered$from, edges_filtered$to)
  nodes_filtered <- nodes_filtered %>% filter(name %in% nodes_in_edges)
  
  # Build graph
  graph_filtered <- tbl_graph(nodes = nodes_filtered, edges = edges_filtered, directed = TRUE) %>%
    activate(nodes) %>%
    dplyr::filter(!node_is_isolated())
  
  # Plot
  g <- ggraph(graph_filtered, layout = "nicely") +
    geom_edge_link(alpha = 0.3, color = "lightgray") +
    geom_node_point(aes(fill = color, color = border_color, size = size), shape = 21, stroke = 1.2) +
    geom_node_text(aes(label = label), repel = TRUE, size = 3.5) +
    scale_fill_identity() +
    scale_color_identity() +
    theme_void() +
    ggtitle(paste0(celltype, " ", trend, " ", period))
  print(g)
}


pdf('../BrainVar2-RNA-V2/result/fig4/N1_retrieve_GRN_given_trend/L23IT_GRN_igraph_selectedperiod_v2.pdf', width = 8, height = 8)
visuGRN('P3', 'T1')
visuGRN('P5', 'T2')
visuGRN('P7', 'T3')
visuGRN('P8', 'T4')
visuGRN('P10', 'T5')
dev.off()


pdf('../BrainVar2-RNA-V2/result/fig4/N1_retrieve_GRN_given_trend/L23IT_GRN_igraph_T5P10.pdf', width = 8, height = 6)
visuGRN('P10', 'T5')
dev.off()



##################################################
## Section: newtwork of TFs
##################################################
visuGRN_TF_overlap <- function(
    period,
    trend,
    min_targets = 15,
    min_overlap = 5,
    overlap_metric = c("count", "jaccard"),
    label_edges = FALSE
) {
  
  overlap_metric <- match.arg(overlap_metric)
  
  gene.sel <- deg.ls[[trend]]
  
  grn <- get_grn(period)
  
  grn.sub <- grn %>%
    dplyr::filter(Gene %in% gene.sel) %>%
    dplyr::select(TF, Gene) %>%
    dplyr::distinct()
  
  # Target genes for each TF
  tf_targets <- split(grn.sub$Gene, grn.sub$TF)
  tf_targets <- lapply(tf_targets, unique)
  
  # Keep TFs with enough target genes
  tf_targets <- tf_targets[
    lengths(tf_targets) > min_targets
  ]
  
  if (length(tf_targets) < 2) {
    stop("Fewer than two TFs pass the min_targets threshold.")
  }
  
  tf_names <- names(tf_targets)
  
  # All pairwise TF combinations
  tf_pairs <- combn(tf_names, 2, simplify = FALSE)
  
  # Calculate target-gene overlap
  edges <- purrr::map_dfr(
    tf_pairs,
    function(pair) {
      
      targets1 <- tf_targets[[pair[1]]]
      targets2 <- tf_targets[[pair[2]]]
      
      overlap_genes <- intersect(targets1, targets2)
      union_genes <- union(targets1, targets2)
      
      tibble::tibble(
        from = pair[1],
        to = pair[2],
        overlap_n = length(overlap_genes),
        jaccard = length(overlap_genes) / length(union_genes),
        overlap_genes = paste(overlap_genes, collapse = ", ")
      )
    }
  )
  
  # Filter connections based on the selected overlap metric
  if (overlap_metric == "count") {
    edges_filtered <- edges %>%
      dplyr::filter(overlap_n >= min_overlap) %>%
      dplyr::mutate(edge_weight = overlap_n)
  } else {
    edges_filtered <- edges %>%
      dplyr::filter(jaccard >= min_overlap) %>%
      dplyr::mutate(edge_weight = jaccard)
  }
  
  if (nrow(edges_filtered) == 0) {
    stop("No TF pairs pass the overlap threshold.")
  }
  
  # Keep only TFs that have at least one overlap edge
  connected_tfs <- union(edges_filtered$from, edges_filtered$to)
  
  # Node information
  nodes <- tibble::tibble(
    name = connected_tfs,
    n_targets = lengths(tf_targets[connected_tfs]),
    is_trend_gene = connected_tfs %in% gene.sel
  ) %>%
    dplyr::mutate(
      fill_color = ifelse(is_trend_gene, "red", "steelblue"),
      border_color = ifelse(is_trend_gene, "black", "gray30")
    )
  
  graph_tf <- tidygraph::tbl_graph(
    nodes = nodes,
    edges = edges_filtered,
    directed = FALSE
  )
  
  g <- ggraph::ggraph(graph_tf, layout = "fr") +
    ggraph::geom_edge_link(
      ggplot2::aes(
        width = edge_weight,
        alpha = edge_weight
      ),
      color = "gray60",
      show.legend = TRUE
    ) +
    ggraph::geom_node_point(
      ggplot2::aes(
        size = n_targets,
        fill = fill_color
        #color = border_color
      ),
      shape = 21,
      stroke = 0
    ) +
    ggraph::geom_node_text(
      ggplot2::aes(label = name),
      repel = TRUE,
      size = 3.5
    ) +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_color_identity() +
  scale_edge_width_continuous(
      range = c(0.1, 1.5),
      name = ifelse(
        overlap_metric == "count",
        "Shared targets",
        "Jaccard index"
      )
    ) +
    scale_edge_alpha_continuous(
      range = c(0.2, 0.8),
      guide = "none"
    ) +
   scale_size_continuous(
      range = c(4, 12),
      name = "Number of targets"
    ) +
    ggplot2::theme_void() +
    ggplot2::ggtitle(
      paste0(
        celltype, " ", trend, " ", period,
        "\nTF network based on shared target genes"
      )
    )
  
  # Optionally add overlap number to each edge
  if (label_edges) {
    g <- g +
      ggraph::geom_edge_text(
        ggplot2::aes(
          label = ifelse(
            overlap_metric == "count",
            overlap_n,
            round(jaccard, 2)
          )
        ),
        size = 3,
        color = "gray30",
        repel = TRUE
      )
  }
  
  print(g)
  

}

pdf('../BrainVar2-RNA-V2/result/fig4/N1_retrieve_GRN_given_trend/L23IT_GRN_igraph_TFoverlapping_fivetrends_legend.pdf', width = 6, height = 4)
visuGRN_TF_overlap(
  period = "P3",
  trend = "T1",
  min_targets = 15,
  min_overlap = 5,
  overlap_metric = "count"
)
visuGRN_TF_overlap(
  period = "P5",
  trend = "T2",
  min_targets = 15,
  min_overlap = 5,
  overlap_metric = "count"
)
visuGRN_TF_overlap(
  period = "P7",
  trend = "T3",
  min_targets = 15,
  min_overlap = 5,
  overlap_metric = "count"
)
visuGRN_TF_overlap(
  period = "P8",
  trend = "T4",
  min_targets = 15,
  min_overlap = 5,
  overlap_metric = "count"
)
visuGRN_TF_overlap(
  period = "P10",
  trend = "T5",
  min_targets = 15,
  min_overlap = 5,
  overlap_metric = "count"
)
dev.off()



## Section: retrive regulons given multiple trends
##################################################
# Assume: trend.list <- c("T2", "T4")

period = 'P8'  # inside purrr::map() or similar loop
trend.list <- c("T2", "T4")  # e.g., T2 and T4

# Combine all selected genes by trend
all_gene.sel <- map(trend.list, ~ deg.ls[[.x]]) %>%
  set_names(trend.list)

# Get full gene set and map trend label
gene.trend.df <- bind_rows(lapply(names(all_gene.sel), function(tr) {
  tibble(name = all_gene.sel[[tr]], trend = tr)
})) %>% 
  distinct()

# Get GRN and subset by union of all selected genes
grn <- get_grn(period)
grn.sub <- grn %>%
  filter(Gene %in% gene.trend.df$name)

# Step 1: Create edge list
edges <- grn.sub %>%
  dplyr::select(from = TF, to = Gene) %>%
  as_tibble()

# Step 2: Count and filter TFs with sufficient targets
tf_sizes <- edges %>%
  dplyr::count(from, name = "size")

tfs_to_keep <- tf_sizes %>%
  filter(size > 5) %>%
  pull(from)

edges_filtered <- edges %>%
  filter(from %in% tfs_to_keep)

tf_sizes_filtered <- edges_filtered %>%
  dplyr::count(from, name = "size")

# Step 3: TF nodes
tf_nodes <- tf_sizes_filtered %>%
  rename(name = from) %>%
  mutate(type = "TF") %>%
  left_join(gene.trend.df, by = "name") %>%
  mutate(
    trend = replace_na(trend, "Other"),
    color = case_when(
      trend == "T2" ~ "#0C7BDC",
      trend == "T4" ~ "#FFC20A",
      TRUE ~ "gray70"
    ),
    label = name,
    border = TRUE
  )

# Step 4: Gene nodes
gene_nodes <- edges_filtered %>%
  distinct(to) %>%
  rename(name = to) %>%
  mutate(type = "Gene") %>%
  left_join(gene.trend.df, by = "name") %>%
  mutate(
    trend = replace_na(trend, "Other"),
    color = case_when(
      trend == "T2" ~ "#0C7BDC",
      trend == "T4" ~ "#FFC20A",
      TRUE ~ "gray70"
    ),
    size = 1,
    # label = NA_character_,
    label =name,
    border = FALSE
  )

# Step 5: Combine node info
nodes_filtered <- bind_rows(tf_nodes, gene_nodes) %>%
  mutate(
    border_color = if_else(border, "black", NA_character_),
    stroke = if_else(border, 1.2, 0),
    trend = factor(trend, levels = c("T2", "T4", "Other"))
  )


all_nodes <- union(edges_filtered$from, edges_filtered$to) %>% unique()
# Which nodes are TFs (i.e., appear in `from`)
is_tf <- all_nodes %in% edges_filtered$from

nodes_filtered <- tibble(name = all_nodes) %>%
  mutate(
    type = if_else(is_tf, "TF", "Gene"),
    label = if_else(type == "TF", name, NA_character_),
    border = type == "TF",
    size = if_else(type == "TF", tf_sizes_filtered$size[match(name, tf_sizes_filtered$from)], 1.5),
    trend = gene.trend.df$trend[match(name, gene.trend.df$name)],
    trend = replace_na(trend, "Other"),
    color = case_when(
      trend == "T2" ~ "blue",
      trend == "T4" ~ "green",
      TRUE ~ "gray70"
    ),
    border_color = if_else(border, "black", NA_character_),
    stroke = if_else(border, 1.2, 0)
  )



# Step 6: Build graph and plot
graph_filtered <- tbl_graph(nodes = nodes_filtered, edges = edges_filtered, directed = TRUE)



g1 <- ggraph(graph_filtered, layout = "fr") +
  geom_edge_link(alpha = 0.3, color = "lightgray") +
  
  # TF nodes with border (shape 21, filled)
  geom_node_point(
    data = function(df) filter(df, type == "TF"),
    aes(fill = trend, size = size, stroke = stroke),
    shape = 21,
    color = "black"
  ) +
  
  # Gene nodes (filled color by trend, no stroke)
  geom_node_point(
    data = function(df) filter(df, type == "Gene"),
    aes(fill = trend),
    size = 2,
    shape = 21,
    color = "gray20",
    stroke = 0
  ) +
  
  # TF labels
  geom_node_text(
    aes(label = ifelse(type == "TF", label, NA)),
    repel = TRUE, size = 3.5
  ) +
  
  # Legends
  scale_fill_manual(
    name = "Trend Group",
    values = c("T2" = "#0C7BDC", "T4" = "#FFC20A", "Other" = "gray70")
  ) +
  scale_size_continuous(name = "Node Size") +
  theme_void() +
  ggtitle(paste0(celltype, " ", paste(trend.list, collapse = ","), " ", period))


pdf('../BrainVar2-RNA-V2/result/fig4/N1_retrieve_GRN_given_trend/L23IT_T2T4_P8_GRN_igraph.pdf', width = 8, height = 8)
g1
dev.off()



## Section: ordering of TFs
##################################################
trend.list <- c("T2", "T4")

# Combine all selected genes by trend
all_gene.sel <- map(trend.list, ~ deg.ls[[.x]]) %>%
  set_names(trend.list)

# Create mapping of gene to trend
gene.trend.df <- bind_rows(lapply(names(all_gene.sel), function(tr) {
  tibble(Gene = all_gene.sel[[tr]], trend = tr)
})) %>%
  distinct()

# Merge GRN edges with trend info
edges_with_trend <- edges_filtered %>%
  rename(TF = from, Gene = to) %>%
  left_join(gene.trend.df, by = "Gene") %>%
  mutate(trend = replace_na(trend, "Other"))



# Compute percent of each trend per TF
tf_trend_counts <- edges_with_trend %>%
  dplyr::count(TF, trend) %>%
  group_by(TF) %>%
  mutate(perc = n / sum(n) * 100) %>%
  ungroup()



tf_trend_counts_complete <- tf_trend_counts %>%
  complete(TF, trend, fill = list(n = 0, perc = 0))


# Extract percentage of T2 per TF
tf_t2_order <- tf_trend_counts_complete %>%
  filter(trend == "T2") %>%
  arrange(desc(perc)) %>%
  pull(TF)


# Apply factor level order
tf_trend_counts <- tf_trend_counts %>%
  mutate(TF = factor(TF, levels = rev(tf_t2_order)))


g2 <- ggplot(tf_trend_counts, aes(x = TF, y = perc, fill = trend)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c("T2" = "#0C7BDC", "T4" = "#FFC20A", "Other" = "gray70")) +
  coord_flip()+
  labs(x = "TF", y = "Percentage of Target Genes", fill = "Trend", title = "TF Target Gene Trend Composition") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


pdf('../BrainVar2-RNA-V2/result/fig4/N1_retrieve_GRN_given_trend/L23IT_T2T4_P8_regulon_TFcompare_barplot.pdf', width = 4, height = 5)
g2
dev.off()


## Section: retrieve associated regulons per period
##################################################
# Load libraries
library(tidyverse)
library(pheatmap)

# Define valid periods (exclude P12)
periods <- paste0("P", setdiff(3:15, 12))

# Initialize storage for TFs
activator_map <- list()
repressor_map <- list()

# Minimum number of target genes per TF
min_targets <- 10

# Loop through periods and filter TFs by target count
for (p in periods) {
  grn <- get_grn(p)
  
  # Count number of targets per TF separately for activators and repressors
  tf_target_counts <- grn %>%
    group_by(TF, regulation) %>%
    summarise(n_targets = n(), .groups = "drop")
  
  # Filter activators
  act_tfs <- tf_target_counts %>%
    filter(regulation == 1, n_targets >= min_targets) %>%
    pull(TF) %>%
    unique()
  
  # Filter repressors
  rep_tfs <- tf_target_counts %>%
    filter(regulation == -1, n_targets >= min_targets) %>%
    pull(TF) %>%
    unique()
  
  activator_map[[p]] <- act_tfs
  repressor_map[[p]] <- rep_tfs
}

# --- Build activator matrix ---
all_activators <- unique(unlist(activator_map))
activator_mat <- matrix(0, nrow = length(all_activators), ncol = length(periods),
                        dimnames = list(all_activators, periods))

for (p in periods) {
  activator_mat[all_activators %in% activator_map[[p]], p] <- 1
}
activator_mat <- activator_mat[rowSums(activator_mat) > 0, ]

# --- Build repressor matrix ---
all_repressors <- unique(unlist(repressor_map))
repressor_mat <- matrix(0, nrow = length(all_repressors), ncol = length(periods),
                        dimnames = list(all_repressors, periods))

for (p in periods) {
  repressor_mat[all_repressors %in% repressor_map[[p]], p] <- 1
}
repressor_mat <- repressor_mat[rowSums(repressor_mat) > 0, ]

# --- Plot activator heatmap ---
pheatmap(activator_mat,
         color = c("white", "red"),
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         show_rownames = TRUE,
         show_colnames = TRUE,
         main = "Activator TFs (≥5 targets) across periods")

# --- Plot repressor heatmap ---
pheatmap(repressor_mat,
         color = c("white", "blue"),
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         show_rownames = TRUE,
         show_colnames = TRUE,
         main = "Repressor TFs (≥5 targets) across periods")
