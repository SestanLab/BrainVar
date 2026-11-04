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
library(data.table)

##################################################
## Section: load GRN and ASD genes
##################################################
tada <- as.data.frame(readxl::read_excel('data/ASD/media-1.xlsx', sheet = "S9 - Autism TADA results"))
gene.asd = tada$Gene[which(tada$ASD_253 == 'TRUE')]


disorder.raw <- read_excel(
  "../BrainVar2-ATAC/data/disorder_genes/260610-DiseaseGeneList (1).xlsx",
  sheet = 1
)

## convert all gene symbols to uppercase
## important because deg.sig contains mouse-style symbols such as Thrb
disorder.raw <- disorder.raw %>%
  mutate(across(everything(), ~ toupper(trimws(as.character(.)))))

## convert wide table to named list
disorder.list <- lapply(disorder.raw, function(x) {
  unique(x[!is.na(x) & x != ""])
})

## optionally remove empty gene sets
disorder.list <- disorder.list[lengths(disorder.list) > 0]
disorder.list = disorder.list[c(2,4)]

gene.asd = disorder.list$ASD185_Fu_2022

get_grn <- function(period) {
  fread(paste0("../BrainVar2-ATAC/data/scenicplus/res_peakbyperiod/", period, "/outs/scplus_pipeline/Snakemake/eRegulon_direct.tsv")) %>%
    filter(str_detect(eRegulon_name, "\\+/\\+")) %>%
    dplyr::select(Gene, TF, eRegulon_name, importance_TF2G, regulation, rho_TF2G) %>%
    distinct()
}



##################################################
## Section: check TFs driving ASD genes
##################################################
grn.df = get_grn('P10')


intersect(gene.asd, grn.df$TF)
grn.df = grn.df[which(grn.df$Gene %in% gene.asd),]



plot_grn <- function(
    period,
    candidate_genes,
    top_n = 20,
    top_n_targets = 200,
    importance_col = "importance_TF2G"
) {
  
  candidate_genes <- unique(as.character(candidate_genes))
  candidate_genes <- candidate_genes[
    !is.na(candidate_genes) & nzchar(candidate_genes)
  ]
  
  gr <- get_grn(period) %>%
    dplyr::filter(!is.na(TF), !is.na(Gene))
  
  # Select targets within each regulon
  if (is.null(top_n_targets)) {
    
    regulon_targets <- gr %>%
      dplyr::distinct(TF, Gene)
    
  } else {
    
    if (
      length(top_n_targets) != 1L ||
      !is.numeric(top_n_targets) ||
      is.na(top_n_targets) ||
      !is.finite(top_n_targets) ||
      top_n_targets < 1 ||
      top_n_targets != floor(top_n_targets)
    ) {
      stop("top_n_targets must be NULL or a positive integer.")
    }
    
    if (!importance_col %in% colnames(gr)) {
      stop("Importance column not found: ", importance_col)
    }
    
    if (!is.numeric(gr[[importance_col]])) {
      stop("The importance column must be numeric.")
    }
    
    regulon_targets <- gr %>%
      dplyr::filter(!is.na(.data[[importance_col]])) %>%
      dplyr::group_by(TF, Gene) %>%
      dplyr::summarise(
        importance = max(.data[[importance_col]]),
        .groups = "drop"
      ) %>%
      dplyr::arrange(TF, dplyr::desc(importance), Gene) %>%
      dplyr::group_by(TF) %>%
      dplyr::slice_head(n = top_n_targets) %>%
      dplyr::ungroup()
  }
  
  # Retrieve connections to candidate genes
  edges <- regulon_targets %>%
    dplyr::filter(Gene %in% candidate_genes) %>%
    dplyr::distinct(from = TF, to = Gene)
  
  if (nrow(edges) == 0L) {
    stop("No selected regulon targets overlap with the candidate genes.")
  }
  
  # Rank TFs by the number of distinct overlapping targets
  tf_sizes <- edges %>%
    dplyr::count(from, name = "n_targets") %>%
    dplyr::arrange(dplyr::desc(n_targets), from) %>%
    dplyr::slice_head(n = top_n)
  
  edges_filtered <- edges %>%
    dplyr::filter(from %in% tf_sizes$from)
  
  # TF status takes precedence for nodes with both roles
  nodes <- tibble::tibble(
    name = union(edges_filtered$from, edges_filtered$to)
  ) %>%
    dplyr::mutate(
      type = dplyr::if_else(name %in% tf_sizes$from, "TF", "Gene"),
      label = dplyr::if_else(type == "TF", name, NA_character_),
      n_targets = tf_sizes$n_targets[match(name, tf_sizes$from)],
      node_group = dplyr::case_when(
        type == "TF" & name %in% candidate_genes ~ "ASD-TF",
        type == "TF" ~ "Other TFs",
        TRUE ~ "Target gene"
      )
    )
  
  nodes <- nodes %>%
    dplyr::mutate(
      node_color = dplyr::if_else(
        name %in% candidate_genes,
        "red",
        "blue"
      )
    )
  
  graph <- tidygraph::tbl_graph(
    nodes = nodes,
    edges = edges_filtered,
    directed = TRUE
  )
  
  ggraph::ggraph(graph, layout = "fr") +
    ggraph::geom_edge_link(
      alpha = 0.3,
      color = "lightgray",
      width = 0.3
    ) +
    
    # Target genes
    ggraph::geom_node_point(
      data = function(df) dplyr::filter(df, type == "Gene"),
      color = "gray60",
      size = 1,
      shape = 16
    ) +
    
    # TFs: red if in candidate gene set, otherwise blue
    ggraph::geom_node_point(
      data = function(df) dplyr::filter(df, type == "TF"),
      ggplot2::aes(size = n_targets, color = node_color),
      shape = 16
    ) +
    
    ggraph::geom_node_text(
      data = function(df) dplyr::filter(df, type == "TF"),
      ggplot2::aes(label = label),
      color = "black",
      repel = TRUE,
      size = 2,
      na.rm = TRUE
    ) +
    
    ggplot2::scale_color_identity(
      name = "TF membership",
      breaks = c("red", "blue"),
      labels = c("ASD TF", "Other TF"),
      guide = "legend"
    ) +
    ggplot2::guides(
      color = ggplot2::guide_legend(
        override.aes = list(size = 3, shape = 16)
      )
    ) +
    
    ggplot2::scale_size_continuous(
      name = "Overlapping targets",
      range = c(2, 5)
    ) +
    
    ggplot2::theme_void() +
    
    ggplot2::labs(
      title = paste0(period, ": top TFs regulating candidate genes"),
      subtitle = if (is.null(top_n_targets)) {
        "All targets per regulon"
      } else {
        paste0("Top ", top_n_targets, " targets per regulon")
      }
    )
}

# Top 200 targets per regulon
p <- plot_grn(
  period = "P5",
  candidate_genes = gene.asd,
  top_n = 20,
  top_n_targets = 200
)
p

# All targets per regulon
p_all <- plot_grn(
  period = "P5",
  candidate_genes = gene.asd,
  top_n = 20,
  top_n_targets = NULL
)
p_all

pdf('result/ASD/N8_ASD_GRN/ASD253_top20regulons_GRN_period5_igraph.pdf', width = 6, height = 4)
p
p_all
dev.off()


##################################################
## Section: GRN given TFs
##################################################

plot_grn_tfs <- function(
    period,
    TFs,
    candidate_genes = NULL,
    top_n_targets = 200,
    importance_col = "importance_TF2G",
    gene_size = 1.5,
    tf_size_range = c(3, 6),
    label_size = 2.5
) {
  
  clean_genes <- function(x) {
    x <- unique(as.character(x))
    x[!is.na(x) & nzchar(x)]
  }
  
  TFs <- clean_genes(TFs)
  if (!is.null(candidate_genes)) {
    candidate_genes <- clean_genes(candidate_genes)
  }
  
  # Accept a vector or list of periods
  periods <- unique(as.character(unlist(period, use.names = FALSE)))
  periods <- periods[!is.na(periods) & nzchar(periods)]
  
  if (length(periods) == 0L) {
    stop("Supply at least one period.")
  }
  
  # Read and merge GRNs across periods
  gr <- dplyr::bind_rows(
    lapply(periods, function(pr) {
      get_grn(pr) %>%
        dplyr::filter(
          TF %in% TFs,
          !is.na(Gene)
        )
    })
  )
  
  # Select top targets BEFORE restricting to candidate genes
  if (is.null(top_n_targets)) {
    
    regulon_targets <- gr %>%
      dplyr::distinct(TF, Gene)
    
  } else {
    
    if (
      length(top_n_targets) != 1L ||
      !is.numeric(top_n_targets) ||
      is.na(top_n_targets) ||
      !is.finite(top_n_targets) ||
      top_n_targets < 1 ||
      top_n_targets != floor(top_n_targets)
    ) {
      stop("top_n_targets must be NULL or a positive integer.")
    }
    
    if (!importance_col %in% colnames(gr)) {
      stop("Importance column not found: ", importance_col)
    }
    
    if (!is.numeric(gr[[importance_col]])) {
      stop("The importance column must be numeric.")
    }
    
    regulon_targets <- gr %>%
      dplyr::filter(!is.na(.data[[importance_col]])) %>%
      dplyr::group_by(TF, Gene) %>%
      dplyr::summarise(
        importance = max(.data[[importance_col]]),
        .groups = "drop"
      ) %>%
      dplyr::arrange(TF, dplyr::desc(importance), Gene) %>%
      dplyr::group_by(TF) %>%
      dplyr::slice_head(n = top_n_targets) %>%
      dplyr::ungroup()
  }
  
  # Filter targets only when a candidate gene set is supplied
  edges <- regulon_targets
  
  if (!is.null(candidate_genes)) {
    edges <- edges %>%
      dplyr::filter(Gene %in% candidate_genes)
  }
  
  edges <- edges %>%
    dplyr::distinct(from = TF, to = Gene)
  
  if (nrow(edges) == 0L) {
    stop("No connections found for the specified TFs and target selection.")
  }
  
  if (nrow(edges) == 0L) {
    stop("No connections found between the specified TFs and candidate genes.")
  }
  
  tf_counts <- edges %>%
    dplyr::count(from, name = "n_targets")
  
  # Include all requested TFs, even those without overlapping targets
  nodes <- tibble::tibble(
    name = union(TFs, edges$to)
  ) %>%
    dplyr::mutate(
      type = dplyr::if_else(name %in% TFs, "TF", "Gene"),
      n_targets = dplyr::coalesce(
        tf_counts$n_targets[match(name, tf_counts$from)],
        0L
      ),
      node_color = dplyr::case_when(
        type == "TF" & name %in% candidate_genes ~ "red",
        type == "TF" ~ "blue",
        TRUE ~ "gray60"
      )
    )
  
  graph <- tidygraph::tbl_graph(
    nodes = nodes,
    edges = edges,
    directed = TRUE
  )
  
  ggraph::ggraph(graph, layout = "fr") +
    ggraph::geom_edge_link(
      alpha = 0.4,
      color = "lightgray",
      width = 0.3
    ) +
    
    # Gene nodes
    ggraph::geom_node_point(
      data = function(df) dplyr::filter(df, type == "Gene"),
      color = "gray60",
      size = gene_size,
      shape = 16
    ) +
    
    # TF nodes
    ggraph::geom_node_point(
      data = function(df) dplyr::filter(df, type == "TF"),
      ggplot2::aes(size = n_targets, color = node_color),
      shape = 16
    ) +
    
    # Label all TFs and target genes
    ggraph::geom_node_text(
      ggplot2::aes(label = name),
      color = "black",
      repel = TRUE,
      size = label_size,
      max.overlaps = Inf
    ) +
    
    ggplot2::scale_color_identity(
      name = "TF membership",
      breaks = c("red", "blue"),
      labels = c(
        "In candidate gene set",
        "Outside candidate gene set"
      ),
      guide = "legend"
    ) +
    ggplot2::scale_size_continuous(
      name = "Overlapping targets",
      range = tf_size_range
    ) +
    ggplot2::guides(
      color = ggplot2::guide_legend(
        override.aes = list(size = 3, shape = 16)
      )
    ) +
    ggplot2::theme_void() +
    ggplot2::labs(
      title = paste0(
        paste(periods, collapse = ", "),
        ": selected TF network"
      ),
      subtitle = if (is.null(top_n_targets)) {
        "All targets per regulon"
      } else {
        paste0("Top ", top_n_targets, " targets per regulon")
      }
    )
}

# Example
p <- plot_grn_tfs(
  period = paste0('P', 3:15),
  TFs = c("RARB", "THRB"),
  candidate_genes = gene.asd,
  top_n_targets = NULL
)

p

plot_grn_tfs(
  period = "P5",
  TFs = c("MEF2C"),
  candidate_genes = NULL,
  top_n_targets = 50
)

tfs = fread('../BrainVar2-ATAC/data/scenicplus/res_peakbyperiod/P10/outs/scplus_pipeline/Snakemake/tf_names.txt', header = F)
sort(intersect(gene.asd, tfs$V1))






##################################################
## Section: list top regulons
##################################################



plot_top_regulons <- function(
    period,
    candidate_genes,
    top_n = 20,
    top_targets = 200,
    importance_col = "importance_TF2G"
) {
  
  candidate_genes <- unique(as.character(candidate_genes))
  candidate_genes <- candidate_genes[
    !is.na(candidate_genes) & nzchar(candidate_genes)
  ]
  
  gr <- get_grn(period)
  
  # Unique TF–gene connections
  gr <- gr %>%
    dplyr::filter(!is.na(TF), !is.na(Gene))
  
  if (is.null(top_targets)) {
    
    # Keep all targets; importance is not required
    top_regulon_targets <- gr %>%
      dplyr::distinct(TF, Gene)
    
  } else {
    
    if (
      length(top_targets) != 1L ||
      !is.numeric(top_targets) ||
      is.na(top_targets) ||
      !is.finite(top_targets) ||
      top_targets < 1 ||
      top_targets != floor(top_targets)
    ) {
      stop("top_targets must be NULL or a positive integer.")
    }
    
    if (!importance_col %in% colnames(gr)) {
      stop("Importance column not found: ", importance_col)
    }
    
    if (!is.numeric(gr[[importance_col]])) {
      stop("The importance column must be numeric.")
    }
    
    # Highest importance per TF–gene pair, then top targets per TF
    top_regulon_targets <- gr %>%
      dplyr::filter(!is.na(.data[[importance_col]])) %>%
      dplyr::group_by(TF, Gene) %>%
      dplyr::summarise(
        importance = max(.data[[importance_col]]),
        .groups = "drop"
      ) %>%
      dplyr::arrange(TF, dplyr::desc(importance), Gene) %>%
      dplyr::group_by(TF) %>%
      dplyr::slice_head(n = top_targets) %>%
      dplyr::ungroup()
  }
  
  # Calculate overlap AFTER selecting targets
  regulon_overlap <- top_regulon_targets %>%
    dplyr::filter(Gene %in% candidate_genes) %>%
    dplyr::group_by(TF) %>%
    dplyr::summarise(
      n_shared = dplyr::n(),
      shared_genes = paste(sort(Gene), collapse = ", "),
      .groups = "drop"
    ) %>%
    dplyr::arrange(dplyr::desc(n_shared), TF) %>%
    dplyr::slice_head(n = top_n)
  
  if (nrow(regulon_overlap) == 0L) {
    stop("No regulon targets overlap with the candidate gene set.")
  }
  
  # Largest overlap at the top
  p <- ggplot2::ggplot(
    regulon_overlap,
    ggplot2::aes(
      x = factor(TF, levels = rev(regulon_overlap$TF)),
      y = n_shared
    )
  ) +
    ggplot2::geom_col(fill = "#E64B35", width = 0.75) +
    ggplot2::geom_text(
      ggplot2::aes(label = n_shared),
      hjust = -0.2,
      size = 3
    ) +
    ggplot2::coord_flip() +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0, 0.15))
    ) +
    ggplot2::labs(
      x = "Regulon (TF)",
      y = "Number of shared genes",
      title = paste0(period, ": top regulons"),
      subtitle = if (is.null(top_targets)) {
        "All targets per regulon"
      } else {
        paste0("Top ", top_targets, " targets per regulon")
      }
    ) +
    ggplot2::theme_classic(base_size = 11)
  
  list(
    plot = p,
    overlap = regulon_overlap,
    top_targets = top_regulon_targets
  )
}

# Top 200 targets per regulon
result <- plot_top_regulons(
  period = "P10",
  candidate_genes = gene.asd,
  top_n = 20,
  top_targets = 200,
  importance_col = "importance_TF2G"
)

result$plot
result$overlap

# All targets per regulon
result_all <- plot_top_regulons(
  period = "P10",
  candidate_genes = gene.asd,
  top_n = 20,
  top_targets = NULL
)

result_all$plot + result$plot


pdf('result/ASD/N8_ASD_GRN/ASD185Fu_top20regulons_barplot_period3.pdf', width = 6, height = 4)
result_all$plot + result$plot
dev.off()

