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


get_grn <- function(period) {
  fread(paste0("../BrainVar2-ATAC/data/scenicplus/res_peakbyperiod/", period, "/outs/scplus_pipeline/Snakemake/eRegulon_direct.tsv")) %>%
    filter(str_detect(eRegulon_name, "\\+/\\+")) %>%
    dplyr::select(Gene, TF, eRegulon_name, importance_TF2G, regulation, rho_TF2G) %>%
    distinct()
}


grn.df.ls <- paste0('P', 3:15) %>% map(~{
  df.tmp = get_grn(.x)
  return(df.tmp)
})
grn.df = do.call('rbind', grn.df.ls)

library(tidyverse)
library(openxlsx)

## target TFs
tf.sel <- c("RARB", "THRB")

## get target genes of RARB / THRB from grn.df
tf.targets <- grn.df %>%
  filter(TF %in% tf.sel) %>%
  dplyr::select(
    Gene,
    TF,
    eRegulon_name,
    importance_TF2G,
    regulation,
    rho_TF2G
  ) %>%
  distinct()

gene.ofi = intersect(tf.targets$Gene, gene.asd)

## load RNAseq data
load('data/bulkRNAseq_human_cellculture/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_DEG_results_D260701.rds')
dds= readRDS('data/bulkRNAseq_human_cellculture/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_deseq_D260701.rds')


##################################################
## Section: check gex change of ASD-RARB/THRB targets after hormone treatment
##################################################
library(dplyr)
library(ggplot2)

gene.ofi <- unique(as.character(gene.ofi))
gene.ofi <- gene.ofi[!is.na(gene.ofi) & nzchar(gene.ofi)]

# Combine results and retrieve genes of interest
fc_data <- bind_rows(
  list(
    RA = as.data.frame(deg.RA),
    T3 = as.data.frame(deg.T),
    `RA+T3` = as.data.frame(deg.RAT)
  ),
  .id = "condition"
) %>%
  filter(
    gene_symbol %in% gene.ofi,
    is.finite(log2FoldChange)
  ) %>%
  mutate(
    condition = factor(condition, levels = c("RA", "T3", "RA+T3"))
  )

# Summary per condition
fc_summary <- fc_data %>%
  group_by(condition) %>%
  summarise(
    n_genes = n_distinct(gene_symbol),
    median_log2FC = median(log2FoldChange),
    mean_log2FC = mean(log2FoldChange),
    .groups = "drop"
  )

fc_summary

# Each point represents one gene
p <- ggplot(
  fc_data,
  aes(x = condition, y = log2FoldChange, fill = condition)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +
  geom_boxplot(
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.7
  ) +
  geom_point(
    position = position_jitter(width = 0.12, height = 0, seed = 123),
    size = 1.5,
    alpha = 0.6
  ) +
  scale_fill_manual(
    values = c(
      RA = "#E64B35",
      T3 = "#4DBBD5",
      `RA+T3` = "#7E6148"
    )
  ) +
  labs(
    x = NULL,
    y = "Log2 fold change vs control",
    title = "Treatment responses of genes of interest"
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

p



plot_volcano_geneset_deseq2 <- function(
    dds,
    treatment,
    reference = "control",
    gene.sel,
    label.gene = NULL,
    alpha = 0.05,
    lfc.cutoff = 1,
    sig.by = c("padj", "pvalue"),
    shrink.lfc = TRUE,
    point.size = 1.5,
    label.size = 3.5,
    seed = 100
) {
  
  sig.by <- match.arg(sig.by)
  
  #-----------------------------#
  # Check selected genes
  #-----------------------------#
  if (missing(gene.sel) || is.null(gene.sel) || length(gene.sel) == 0) {
    stop("Please provide at least one gene in gene.sel.")
  }
  
  gene.sel <- unique(as.character(gene.sel))
  
  if (is.null(label.gene)) {
    label.gene <- character(0)
  } else {
    label.gene <- unique(as.character(label.gene))
  }
  
  #-----------------------------#
  # Set condition/reference
  #-----------------------------#
  dds$condition <- factor(dds$condition)
  condition.levels <- levels(dds$condition)
  
  if (!reference %in% condition.levels) {
    stop(
      "Reference condition not found: ", reference,
      "\nAvailable conditions: ",
      paste(condition.levels, collapse = ", ")
    )
  }
  
  if (!treatment %in% condition.levels) {
    stop(
      "Treatment condition not found: ", treatment,
      "\nAvailable conditions: ",
      paste(condition.levels, collapse = ", ")
    )
  }
  
  dds$condition <- relevel(
    dds$condition,
    ref = reference
  )
  
  #-----------------------------#
  # Run DESeq if needed
  #-----------------------------#
  if (
    !all(
      c("mu", "H", "cooks") %in%
      SummarizedExperiment::assayNames(dds)
    )
  ) {
    dds <- DESeq2::DESeq(dds)
  }
  
  contrast.use <- c(
    "condition",
    treatment,
    reference
  )
  
  #-----------------------------#
  # DESeq2 results
  #-----------------------------#
  res <- DESeq2::results(
    dds,
    contrast = contrast.use,
    alpha = alpha
  )
  
  #-----------------------------#
  # Optional LFC shrinkage
  #-----------------------------#
  if (shrink.lfc) {
    
    if (!requireNamespace("ashr", quietly = TRUE)) {
      
      warning(
        "Package 'ashr' is not installed; ",
        "using unshrunken log2 fold changes."
      )
      
    } else {
      
      res <- DESeq2::lfcShrink(
        dds,
        contrast = contrast.use,
        res = res,
        type = "ashr"
      )
    }
  }
  
  #-----------------------------#
  # Prepare plotting data
  #-----------------------------#
  df <- as.data.frame(res) %>%
    tibble::rownames_to_column("gene") %>%
    dplyr::mutate(
      pvalue_plot = dplyr::coalesce(pvalue, 1),
      padj_plot = dplyr::coalesce(padj, 1),
      log2FC_plot = dplyr::coalesce(log2FoldChange, 0)
    )
  
  df$sig_value <- if (sig.by == "padj") {
    df$padj_plot
  } else {
    df$pvalue_plot
  }
  
  df <- df %>%
    dplyr::mutate(
      minus_log10_sig = -log10(
        pmax(sig_value, 1e-300)
      ),
      
      is_selected = gene %in% gene.sel,
      is_labeled = gene %in% label.gene,
      
      is_deg = (
        sig_value < alpha &
          abs(log2FC_plot) >= lfc.cutoff
      ),
      
      plot_group = dplyr::case_when(
        is_selected &
          is_deg &
          log2FC_plot > 0 ~ "gene.sel & DEG up",
        
        is_selected &
          is_deg &
          log2FC_plot < 0 ~ "gene.sel & DEG down",
        
        TRUE ~ "Others"
      ),
      
      plot_group = factor(
        plot_group,
        levels = c(
          "Others",
          "gene.sel & DEG down",
          "gene.sel & DEG up"
        )
      )
    )
  
  #-----------------------------#
  # Label only genes in label.gene
  #-----------------------------#
  label.df <- df %>%
    dplyr::filter(
      is_labeled
    )
  
  #-----------------------------#
  # Report genes not found
  #-----------------------------#
  selected.not.found <- setdiff(
    gene.sel,
    df$gene
  )
  
  if (length(selected.not.found) > 0) {
    warning(
      "These gene.sel genes were not found: ",
      paste(selected.not.found, collapse = ", ")
    )
  }
  
  labels.not.found <- setdiff(
    label.gene,
    df$gene
  )
  
  if (length(labels.not.found) > 0) {
    warning(
      "These label.gene genes were not found: ",
      paste(labels.not.found, collapse = ", ")
    )
  }
  
  #-----------------------------#
  # Axis text
  #-----------------------------#
  sig.name <- if (sig.by == "padj") {
    "adjusted P"
  } else {
    "P"
  }
  
  y.axis.label <- if (sig.by == "padj") {
    expression(-log[10]("adjusted P value"))
  } else {
    expression(-log[10]("P value"))
  }
  
  #-----------------------------#
  # Plot
  #-----------------------------#
  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = log2FC_plot,
      y = minus_log10_sig,
      color = plot_group
    )
  ) +
    
    # Background genes first
    ggplot2::geom_point(
      data = df %>%
        dplyr::filter(plot_group == "Others"),
      alpha = 0.45,
      size = point.size,
      shape = 16,
      stroke = 0
    ) +
    
    # Selected significant genes on top
    ggplot2::geom_point(
      data = df %>%
        dplyr::filter(plot_group != "Others"),
      alpha = 0.95,
      size = point.size * 1.5,
      shape = 16,
      stroke = 0
    ) +
    
    ggplot2::geom_vline(
      xintercept = c(-lfc.cutoff, lfc.cutoff),
      linetype = "dashed",
      linewidth = 0.4
    ) +
    
    ggplot2::geom_hline(
      yintercept = -log10(alpha),
      linetype = "dashed",
      linewidth = 0.4
    ) +
    
    ggrepel::geom_text_repel(
      data = label.df,
      ggplot2::aes(label = gene),
      color = "black",
      size = label.size,
      box.padding = 0.5,
      point.padding = 0.4,
      min.segment.length = 0,
      max.overlaps = Inf,
      seed = seed,
      show.legend = FALSE
    ) +
    
    ggplot2::scale_color_manual(
      values = c(
        "Others" = "grey80",
        "gene.sel & DEG down" = "#0072B2",
        "gene.sel & DEG up" = "#D55E00"
      ),
      breaks = c(
        "gene.sel & DEG up",
        "gene.sel & DEG down",
        "Others"
      ),
      drop = FALSE
    ) +
    
    ggplot2::labs(
      title = paste0(treatment, " vs ", reference),
      subtitle = paste0(
        "DEG: ", sig.name, " < ", alpha,
        " and |log2FC| ≥ ", lfc.cutoff
      ),
      x = paste0(
        "log2 fold change: ",
        treatment, " / ", reference
      ),
      y = y.axis.label,
      color = NULL
    ) +
    
    ggplot2::theme_classic(base_size = 13) +
    
    ggplot2::theme(
      legend.position = "top",
      plot.title = ggplot2::element_text(face = "bold"),
      axis.title = ggplot2::element_text(face = "bold"),
      aspect.ratio = 1/1.5
    )
  
  #-----------------------------#
  # Return
  #-----------------------------#
  list(
    plot = p,
    results = df,
    
    selected_genes = df %>%
      dplyr::filter(is_selected),
    
    labeled_genes = label.df,
    
    selected_deg_up = df %>%
      dplyr::filter(
        plot_group == "gene.sel & DEG up"
      ),
    
    selected_deg_down = df %>%
      dplyr::filter(
        plot_group == "gene.sel & DEG down"
      ),
    
    selected_non_deg = df %>%
      dplyr::filter(
        is_selected,
        !is_deg
      ),
    
    sig_by = sig.by,
    dds = dds
  )
}

vol.RAT <- plot_volcano_geneset_deseq2(
  dds = dds,
  treatment = "RAT",
  reference = "control",
  gene.sel = gene.ofi,
  label.gene = gene.ofi,
  sig.by = 'pvalue',
  alpha = 0.01,
  lfc.cutoff = 0.5,
  shrink.lfc = FALSE
)

vol.RAT$plot



##################################################
## Section: add to GRN
##################################################
plot_grn_tfs <- function(
    period,
    TFs,
    candidate_genes = NULL,
    top_n_targets = 200,
    importance_col = "importance_TF2G",
    rat_results = deg.RAT,
    gene_size = 1.5,
    tf_size_range = c(3, 6),
    label_size = 2.5
) {
  
  clean_genes <- function(x) {
    x <- unique(as.character(x))
    x[!is.na(x) & nzchar(x)]
  }
  
  TFs <- clean_genes(TFs)
  if (!length(TFs)) stop("Supply at least one TF.")
  
  if (!is.null(candidate_genes)) {
    candidate_genes <- clean_genes(candidate_genes)
  }
  
  periods <- clean_genes(unlist(period, use.names = FALSE))
  if (!length(periods)) stop("Supply at least one period.")
  
  # Read and merge GRNs
  gr <- dplyr::bind_rows(
    lapply(periods, function(pr) {
      get_grn(pr) %>%
        dplyr::filter(TF %in% TFs, !is.na(Gene))
    })
  )
  
  # Select targets before filtering for candidate genes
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
    
    if (!importance_col %in% names(gr)) {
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
  
  edges <- regulon_targets
  
  if (!is.null(candidate_genes)) {
    edges <- edges %>%
      dplyr::filter(Gene %in% candidate_genes)
  }
  
  edges <- edges %>%
    dplyr::distinct(from = TF, to = Gene)
  
  if (!nrow(edges)) {
    stop("No connections found for the specified TFs and target selection.")
  }
  
  # Retrieve RAT versus control fold changes
  fc <- as.data.frame(rat_results)
  
  if (!all(c("gene_symbol", "log2FoldChange") %in% names(fc))) {
    stop("rat_results must contain gene_symbol and log2FoldChange.")
  }
  
  fc <- fc %>%
    dplyr::transmute(
      name = as.character(gene_symbol),
      log2FC = log2FoldChange
    ) %>%
    dplyr::filter(!is.na(name), nzchar(name)) %>%
    dplyr::distinct()
  
  # Avoid silently choosing among multiple results for one symbol
  if (anyDuplicated(fc$name)) {
    stop("Multiple fold changes found for one gene symbol; resolve duplicates first.")
  }
  
  fc$log2FC[!is.finite(fc$log2FC)] <- NA_real_
  
  tf_counts <- edges %>%
    dplyr::count(from, name = "n_targets")
  
  nodes <- tibble::tibble(
    name = union(TFs, edges$to)
  ) %>%
    dplyr::mutate(
      type = dplyr::if_else(name %in% TFs, "TF", "Gene"),
      n_targets = dplyr::coalesce(
        tf_counts$n_targets[match(name, tf_counts$from)],
        0L
      ),
      node_color = dplyr::if_else(
        name %in% candidate_genes, "red", "blue"
      )
    ) %>%
    dplyr::left_join(fc, by = "name")
  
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
    
    # Gene nodes: fill by RAT log2 fold change, no border
    ggraph::geom_node_point(
      data = function(df) dplyr::filter(df, type == "Gene"),
      ggplot2::aes(fill = log2FC),
      size = gene_size,
      shape = 21,
      color = "gray40",
      stroke = 0.4
    ) +
    
    # TF nodes: retain membership colors
    ggraph::geom_node_point(
      data = function(df) dplyr::filter(df, type == "TF"),
      ggplot2::aes(size = n_targets, color = node_color),
      shape = 16
    ) +
    
    ggraph::geom_node_text(
      ggplot2::aes(label = name),
      color = "black",
      repel = TRUE,
      size = label_size,
      max.overlaps = Inf
    ) +
    
    ggplot2::scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      na.value = "grey70",
      name = "RAT vs control\nlog2 fold change"
    ) +
    
    ggplot2::scale_color_identity(
      name = "TF membership",
      breaks = if (is.null(candidate_genes)) "blue" else c("red", "blue"),
      labels = if (is.null(candidate_genes)) {
        "Selected TF"
      } else {
        c("In candidate gene set", "Outside candidate gene set")
      },
      guide = "legend"
    ) +
    ggplot2::scale_size_continuous(
      name = "Plotted targets",
      range = tf_size_range
    ) +
    ggplot2::guides(
      color = ggplot2::guide_legend(
        override.aes = list(size = 3, shape = 16)
      ),
      fill = ggplot2::guide_colorbar()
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

p <- plot_grn_tfs(
  period = paste0('P', 3:15),
  TFs = c("RARB", "THRB"),
  candidate_genes = gene.ofi,
  rat_results = deg.RAT,
  top_n_targets = NULL, 
  gene_size = 3
)

p



plot_tf_target_radial <- function(
    period,
    tf = c("RARB", "THRB"),
    target_genes,
    top_n_targets = 50,
    rat_results = deg.RAT,
    importance_col = "importance_TF2G",
    fc_limits = NULL,
    tf_gap = 4.4,
    gene_radius = 1.4,
    shared_height = 1.8,
    gene_size = 4,
    tf_size = 11,
    label_size = 3.5
) {
  
  clean_names <- function(x) {
    x <- unique(as.character(unlist(x, use.names = FALSE)))
    x[!is.na(x) & nzchar(x)]
  }
  
  tf <- clean_names(tf)
  target_genes <- clean_names(target_genes)
  periods <- clean_names(period)
  
  if (length(tf) != 2L) {
    stop("This radial layout requires exactly two TFs.")
  }
  if (!length(periods)) stop("Supply at least one period.")
  
  #------------------#
  # Retrieve and merge GRNs
  #------------------#
  gr_all <- dplyr::bind_rows(
    lapply(periods, function(pr) {
      get_grn(pr) %>%
        dplyr::filter(TF %in% tf, !is.na(Gene))
    })
  )
  
  if (!importance_col %in% names(gr_all)) {
    stop("Importance column not found: ", importance_col)
  }
  if (!is.numeric(gr_all[[importance_col]])) {
    stop("The importance column must be numeric.")
  }
  
  # One edge per TF–gene pair; maximum importance across periods
  gr_all <- gr_all %>%
    dplyr::group_by(TF, Gene) %>%
    dplyr::summarise(
      importance = if (all(is.na(.data[[importance_col]]))) {
        NA_real_
      } else {
        max(.data[[importance_col]], na.rm = TRUE)
      },
      .groups = "drop"
    )
  
  # Select top targets BEFORE restricting to the candidate set
  if (!is.null(top_n_targets)) {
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
    
    gr_all <- gr_all %>%
      dplyr::filter(is.finite(importance)) %>%
      dplyr::arrange(TF, dplyr::desc(importance), Gene) %>%
      dplyr::group_by(TF) %>%
      dplyr::slice_head(n = top_n_targets) %>%
      dplyr::ungroup()
  }
  
  gr <- gr_all %>%
    dplyr::filter(Gene %in% target_genes)
  
  if (!nrow(gr)) {
    stop("No TF-target edges found after filtering.")
  }
  
  #------------------#
  # Target annotation
  #------------------#
  target_anno <- gr %>%
    dplyr::group_by(Gene) %>%
    dplyr::summarise(
      n_tf = dplyr::n_distinct(TF),
      tf_hit = paste(sort(unique(TF)), collapse = "/"),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      target_class = dplyr::if_else(n_tf > 1, "Shared", tf_hit)
    )
  
  edges <- gr %>%
    dplyr::transmute(
      from = TF,
      to = Gene,
      importance,
      edge_class = TF,
      edge_type = dplyr::if_else(TF == Gene, "self_loop", "TF_target")
    ) %>%
    dplyr::mutate(
      # Retain edges without importance when keeping all targets
      plot_importance = dplyr::if_else(
        is.finite(importance), importance, 0
      )
    )
  
  #------------------#
  # RAT fold changes
  #------------------#
  fc <- as.data.frame(rat_results)
  
  if (!all(c("gene_symbol", "log2FoldChange") %in% names(fc))) {
    stop("rat_results must contain gene_symbol and log2FoldChange.")
  }
  
  fc <- fc %>%
    dplyr::transmute(
      name = as.character(gene_symbol),
      log2FC = log2FoldChange
    ) %>%
    dplyr::filter(!is.na(name), nzchar(name)) %>%
    dplyr::distinct()
  
  if (anyDuplicated(fc$name)) {
    stop("Multiple fold changes found for one gene symbol; resolve duplicates first.")
  }
  
  fc$log2FC[!is.finite(fc$log2FC)] <- NA_real_
  
  nodes <- tibble::tibble(
    name = union(tf, edges$to)
  ) %>%
    dplyr::left_join(target_anno, by = c("name" = "Gene")) %>%
    dplyr::mutate(
      type = dplyr::if_else(name %in% tf, "TF", "Gene")
    ) %>%
    dplyr::left_join(fc, by = "name")
  
  #------------------#
  # Manual radial layout
  #------------------#
  tf_pos <- tibble::tibble(
    name = tf,
    x = c(-tf_gap / 2, tf_gap / 2),
    y = 0
  )
  
  make_unique_positions <- function(tf_name, center_x, side) {
    genes <- target_anno %>%
      dplyr::filter(target_class == tf_name, !Gene %in% tf) %>%
      dplyr::arrange(Gene) %>%
      dplyr::pull(Gene)
    
    if (!length(genes)) {
      return(tibble::tibble(name = character(), x = numeric(), y = numeric()))
    }
    
    angles <- if (side == "left") {
      if (length(genes) == 1L) pi else
        seq(pi * 0.55, pi * 1.45, length.out = length(genes))
    } else {
      if (length(genes) == 1L) 0 else
        seq(-pi * 0.45, pi * 0.45, length.out = length(genes))
    }
    
    tibble::tibble(
      name = genes,
      x = center_x + gene_radius * cos(angles),
      y = gene_radius * sin(angles)
    )
  }
  
  left_pos <- make_unique_positions(tf[1], -tf_gap / 2, "left")
  right_pos <- make_unique_positions(tf[2], tf_gap / 2, "right")
  
  shared_genes <- target_anno %>%
    dplyr::filter(target_class == "Shared", !Gene %in% tf) %>%
    dplyr::arrange(Gene) %>%
    dplyr::pull(Gene)
  
  shared_pos <- tibble::tibble(
    name = shared_genes,
    x = rep(0, length(shared_genes)),
    y = if (length(shared_genes) == 1L) {
      0
    } else if (length(shared_genes) > 1L) {
      seq(shared_height, -shared_height, length.out = length(shared_genes))
    } else {
      numeric()
    }
  )
  
  layout_df <- dplyr::bind_rows(tf_pos, left_pos, right_pos, shared_pos)
  
  nodes <- nodes %>%
    dplyr::left_join(layout_df, by = "name")
  
  edge_cols <- stats::setNames(c("gray", "gray"), tf)
  
  graph <- tidygraph::tbl_graph(
    nodes = nodes,
    edges = edges,
    directed = TRUE
  )
  
  #------------------#
  # Plot
  #------------------#
  palette_colours <- rev(
    RColorBrewer::brewer.pal(n = 11, name = "RdBu")
  )
  
  colour_limits = fc_limits
  palette_values <- scales::rescale(
    c(
      seq(colour_limits[1], 0, length.out = 6),
      seq(0, colour_limits[2], length.out = 6)[-1]
    ),
    from = colour_limits
  )
  
  p <- ggraph::ggraph(graph, layout = "manual", x = x, y = y) +
    ggraph::geom_edge_fan(
      ggplot2::aes(
        filter = edge_type == "TF_target",
        color = edge_class,
        width = plot_importance
      ),
      alpha = 0.55,
      arrow = grid::arrow(
        length = grid::unit(1.3, "mm"), type = "closed"
      ),
      end_cap = ggraph::circle(2.2, "mm"),
      show.legend = c(edge_colour = FALSE, edge_width = TRUE)
    ) +
    ggraph::geom_edge_loop(
      ggplot2::aes(
        filter = edge_type == "self_loop",
        color = edge_class,
        width = plot_importance
      ),
      alpha = 0.85,
      strength = 0.8,
      arrow = grid::arrow(
        length = grid::unit(1.5, "mm"), type = "closed"
      ),
      show.legend = c(edge_colour = FALSE, edge_width = TRUE)
    ) +
    ggraph::geom_node_point(
      data = function(df) dplyr::filter(df, type == "Gene"),
      ggplot2::aes(fill = log2FC),
      size = gene_size,
      shape = 21,
      color = "white",
      stroke = 0.1
    ) +
    ggraph::geom_node_point(
      data = function(df) dplyr::filter(df, type == "TF"),
      fill = "#E41A1C",
      size = tf_size,
      shape = 21,
      color = "white",
      stroke = 0.3
    ) +
    ggraph::geom_node_text(
      ggplot2::aes(
        label = name,
        fontface = ifelse(type == "TF", "bold", "plain")
      ),
      repel = TRUE,
      max.overlaps = Inf,
      size = label_size
    ) +
    ggplot2::scale_fill_gradientn(
      colours = palette_colours,
      values = palette_values,
      limits = colour_limits,
      breaks = c(-2, 0, 2, 4, 5),
      oob = scales::squish,
      na.value = "grey70",
      name = "RAT vs control\nlog2 fold change"
    ) +
    ggraph::scale_edge_color_manual(
      values = edge_cols,
      guide = "none"
    ) +
    ggraph::scale_edge_width(
      name = "TF–target\nimportance",
      range = c(0.3, 2.2),
      guide = ggplot2::guide_legend(
        override.aes = list(
          edge_colour = "gray50",
          edge_alpha = 1
        )
      )
    ) +
    ggplot2::coord_equal(clip = "off") +
    ggplot2::theme_void() +
    ggplot2::theme(
      legend.position = "right",
      plot.title = ggplot2::element_text(
        hjust = 0.5, face = "bold", size = 16
      ),
      plot.margin = ggplot2::margin(20, 40, 20, 40)
    ) +
    ggplot2::labs(
      title = paste0(
        paste(tf, collapse = " + "),
        " target genes in ",
        paste(periods, collapse = ", ")
      )
    )
  
  list(
    plot = p,
    grn = gr,
    target_anno = target_anno,
    nodes = nodes,
    edges = edges,
    graph = graph
  )
}

# Example
result <- plot_tf_target_radial(
  period = paste0('P', 3:15),
  tf = c("RARB", "THRB"),
  target_genes = gene.ofi,
  top_n_targets = NULL,
  rat_results = deg.RAT,
  fc_limits = c(-1, 0.5), 
  gene_size = 4, 
  label_size = 2,
  tf_gap = 3
)


pdf('result/ASD/N9_ASD_hormonetreatment_gex/RARB_THRB_targets_overlapping_ASD253riskgenes_GRN_overlap_with_hormonegex_v2.pdf', 
    width = 8, height = 9)
result$plot
dev.off()


library(dplyr)
library(ggplot2)

top_fc <- result$nodes %>%
  filter(type == "Gene", is.finite(log2FC)) %>%
 # arrange(desc(log2FC), name) %>%
  arrange(log2FC, name) %>%
  slice_head(n = 15) %>%
  mutate(name = factor(name, levels = rev(name)))

p_fc <- ggplot(top_fc, aes(x = name, y = log2FC, fill = log2FC)) +
  geom_col(width = 0.75) +
  geom_hline(yintercept = 0, colour = "gray50", linewidth = 0.3) +
  coord_flip() +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0
  ) +
  labs(
    x = NULL,
    y = "Log2 fold change (RAT vs control)",
    title = "Top 15 target genes"
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")


pdf('result/ASD/N9_ASD_hormonetreatment_gex/RARB_THRB_targets_overlapping_ASD253riskgenes_ranking_hormonegex_barplot_negative.pdf', 
    width = 3, height = 4)
p_fc
dev.off()
