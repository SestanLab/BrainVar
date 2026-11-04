##################################################
## Project: bvar
## Script purpose: human primary cell culture RA/T3/RT
## Date: 2026-07-01
## Author: Yuting Liu
##################################################


##################################################
## Section: set env
##################################################
setwd("/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2")



############################################################
## Bulk RNA-seq DESeq2 pipeline
## Input:
##   count_matrix.csv
##   sample_metadata.csv
##   gencode.v49.primary_assembly.annotation.gtf
############################################################

library(tidyverse)
library(DESeq2)
library(rtracklayer)
library(pheatmap)
library(ggplot2)
library(openxlsx)
library(data.table)




##################################################
## Section: load target genes
##################################################

get_grn <- function(period) {
  fread(paste0("../BrainVar2-ATAC/data/scenicplus/res_peakbyperiod/", period, "/outs/scplus_pipeline/Snakemake/eRegulon_direct.tsv")) %>%
    filter(str_detect(eRegulon_name, "\\+/\\+")) %>%
    dplyr::select(Gene, TF, eRegulon_name, importance_TF2G, regulation, rho_TF2G) %>%
    distinct()
}


grn.df.ls <- paste0('P', 7:15) %>% map(~{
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


##################################################
## Section: load DEGs
##################################################
load('data/bulkRNAseq_human_cellculture/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_DEG_results_D260701.rds')


deg.up = deg.RAT$gene_symbol[which(deg.RAT$pvalue < 0.05 & deg.RAT$log2FoldChange > 0.5)]

gene.sel = unique(tf.targets$Gene)
gene.ofi = sort(intersect(gene.sel, deg.up))
write.csv(gene.ofi, file = 'data/bulkRNAseq_human_cellculture/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_RATupDEG_RARBTHRBtarget_genes.csv',
          row.names = F, col.names = F, quote = F)


##################################################
## Section: check predicted RA/TH target genes in volcano plot
##################################################
dds= readRDS('data/bulkRNAseq_human_cellculture/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_deseq_D260701.rds')

library(DESeq2)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(tibble)

# Genes to label

plot_volcano_deseq2 <- function(
    dds,
    treatment,
    reference = "control",
    gene.sel = NULL,
    alpha = 0.05,
    lfc.cutoff = 1,
    sig.by = c("padj", "pvalue"),
    shrink.lfc = TRUE,
    label.only.significant = TRUE,
    point.size = 1.5,
    label.size = 3.5
) {
  
  sig.by <- match.arg(sig.by)
  
  #-----------------------------#
  # Set condition/reference
  #-----------------------------#
  dds$condition <- factor(dds$condition)
  
  if (!reference %in% levels(dds$condition)) {
    stop(
      "Reference condition not found: ", reference,
      "\nAvailable conditions: ",
      paste(levels(dds$condition), collapse = ", ")
    )
  }
  
  if (!treatment %in% levels(dds$condition)) {
    stop(
      "Treatment condition not found: ", treatment,
      "\nAvailable conditions: ",
      paste(levels(dds$condition), collapse = ", ")
    )
  }
  
  dds$condition <- relevel(
    dds$condition,
    ref = reference
  )
  
  #-----------------------------#
  # Run DESeq if needed
  #-----------------------------#
  if (!all(c("mu", "H", "cooks") %in% assayNames(dds))) {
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
      
      # Replace missing values only for plotting/classification
      pvalue_plot = dplyr::if_else(
        is.na(pvalue),
        1,
        pvalue
      ),
      
      padj_plot = dplyr::if_else(
        is.na(padj),
        1,
        padj
      ),
      
      log2FC_plot = dplyr::if_else(
        is.na(log2FoldChange),
        0,
        log2FoldChange
      ),
      
      # Choose p-value type used to define DEGs
      sig_value = dplyr::case_when(
        sig.by == "pvalue" ~ pvalue_plot,
        sig.by == "padj"   ~ padj_plot
      ),
      
      minus_log10_sig = -log10(
        pmax(sig_value, 1e-300)
      ),
      
      significance = dplyr::case_when(
        sig_value < alpha &
          log2FC_plot >= lfc.cutoff ~ "Up",
        
        sig_value < alpha &
          log2FC_plot <= -lfc.cutoff ~ "Down",
        
        TRUE ~ "NS"
      )
    )
  
  df$significance <- factor(
    df$significance,
    levels = c("Down", "NS", "Up")
  )
  
  #-----------------------------#
  # Select genes to label
  #-----------------------------#
  if (is.null(gene.sel) || length(gene.sel) == 0) {
    
    label.df <- df[0, , drop = FALSE]
    
  } else {
    
    label.df <- df %>%
      dplyr::filter(
        gene %in% gene.sel
      )
    
    # Label only genes satisfying the selected DEG definition
    if (label.only.significant) {
      
      label.df <- label.df %>%
        dplyr::filter(
          sig_value < alpha,
          abs(log2FC_plot) >= lfc.cutoff
        )
    }
    
    genes.not.found <- setdiff(
      gene.sel,
      df$gene
    )
    
    if (length(genes.not.found) > 0) {
      warning(
        "These genes were not found in rownames(dds): ",
        paste(genes.not.found, collapse = ", ")
      )
    }
  }
  
  #-----------------------------#
  # Labels for selected test
  #-----------------------------#
  sig.name <- ifelse(
    sig.by == "padj",
    "adjusted P",
    "P"
  )
  
  y.axis.label <- if (
    sig.by == "padj"
  ) {
    expression(-log[10]("adjusted P value"))
  } else {
    expression(-log[10]("P value"))
  }
  
  #-----------------------------#
  # Volcano plot
  #-----------------------------#
  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = log2FC_plot,
      y = minus_log10_sig,
      color = significance
    )
  ) +
    
    # shape 16 is a solid circle without a border/stroke
    ggplot2::geom_point(
      alpha = 0.7,
      size = point.size,
      shape = 16,
      stroke = 0
    ) +
    
    ggplot2::geom_vline(
      xintercept = c(
        -lfc.cutoff,
        lfc.cutoff
      ),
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
      ggplot2::aes(
        label = gene
      ),
      color = "black",
      size = label.size,
      box.padding = 0.5,
      point.padding = 0.3,
      min.segment.length = 0,
      max.overlaps = Inf,
      seed = 100,
      show.legend = FALSE
    ) +
    
    ggplot2::scale_color_manual(
      values = c(
        "Down" = "#0072B2",
        "NS"   = "grey75",
        "Up"   = "#D55E00"
      ),
      drop = FALSE
    ) +
    
    ggplot2::labs(
      title = paste0(
        treatment,
        " vs ",
        reference
      ),
      subtitle = paste0(
        "DEG: ",
        sig.name,
        " < ",
        alpha,
        " and |log2FC| ≥ ",
        lfc.cutoff
      ),
      x = paste0(
        "log2 fold change: ",
        treatment,
        " / ",
        reference
      ),
      y = y.axis.label,
      color = NULL
    ) +
    
    ggplot2::theme_classic(
      base_size = 13
    ) +
    
    ggplot2::theme(
      legend.position = "top",
      plot.title = ggplot2::element_text(
        face = "bold"
      ),
      axis.title = ggplot2::element_text(
        face = "bold"
      )
    )
  
  #-----------------------------#
  # Return
  #-----------------------------#
  return(
    list(
      plot = p,
      results = df,
      deg = df %>%
        dplyr::filter(significance != "NS") %>%
        dplyr::arrange(sig_value),
      labeled_genes = label.df,
      sig_by = sig.by,
      dds = dds
    )
  )
}

plot_volcano_geneset_deseq2 <- function(
    dds,
    treatment,
    reference = "control",
    gene.sel,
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
  # Check gene selection
  #-----------------------------#
  if (missing(gene.sel) || is.null(gene.sel) || length(gene.sel) == 0) {
    stop("Please provide at least one gene in gene.sel.")
  }
  
  gene.sel <- unique(as.character(gene.sel))
  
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
  if (!all(c("mu", "H", "cooks") %in% SummarizedExperiment::assayNames(dds))) {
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
      pvalue_plot = dplyr::coalesce(
        pvalue,
        1
      ),
      
      padj_plot = dplyr::coalesce(
        padj,
        1
      ),
      
      log2FC_plot = dplyr::coalesce(
        log2FoldChange,
        0
      )
    )
  
  # Select raw or adjusted p-value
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
          "gene.sel & non-DEG",
          "gene.sel & DEG down",
          "gene.sel & DEG up"
        )
      )
    )
  
  # Label only selected DEGs
  label.df <- df %>%
    dplyr::filter(
      is_selected,
      is_deg
    )
  
  
  #-----------------------------#
  # Report selected genes not found
  #-----------------------------#
  genes.not.found <- setdiff(
    gene.sel,
    df$gene
  )
  
  if (length(genes.not.found) > 0) {
    warning(
      "These genes were not found in rownames(dds): ",
      paste(genes.not.found, collapse = ", ")
    )
  }
  
  #-----------------------------#
  # Axis and subtitle text
  #-----------------------------#
  sig.name <- ifelse(
    sig.by == "padj",
    "adjusted P",
    "P"
  )
  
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
    
    # Plot all non-selected genes first
    ggplot2::geom_point(
      data = df %>%
        dplyr::filter(plot_group == "Others"),
      alpha = 0.45,
      size = point.size,
      shape = 16,
      stroke = 0
    ) +
    
    # Plot gene.sel afterward so selected genes remain visible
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
        "Others"              = "grey80",
        "gene.sel & non-DEG"  = "#E69F00",
        "gene.sel & DEG down" = "#0072B2",
        "gene.sel & DEG up"   = "#D55E00"
      ),
      breaks = c(
        "gene.sel & DEG up",
        "gene.sel & DEG down",
        "gene.sel & non-DEG",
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
      axis.title = ggplot2::element_text(face = "bold")
    )
  
  #-----------------------------#
  # Return
  #-----------------------------#
  return(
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
          plot_group == "gene.sel & non-DEG"
        ),
      sig_by = sig.by,
      dds = dds
    )
  )
}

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

plot_volcano_geneset_deseq2_notext <- function(
    dds,
    treatment,
    reference = "control",
    gene.sel,
    alpha = 0.05,
    lfc.cutoff = 1,
    sig.by = c("padj", "pvalue"),
    shrink.lfc = TRUE,
    point.size = 1.5,
    seed = 100,
    xlim = c(-3, 7.6),
    ylim = c(0,75)
) {
  
  sig.by <- match.arg(sig.by)
  
  #-----------------------------#
  # Check selected genes
  #-----------------------------#
  if (missing(gene.sel) || is.null(gene.sel) || length(gene.sel) == 0) {
    stop("Please provide at least one gene in gene.sel.")
  }
  
  gene.sel <- unique(as.character(gene.sel))
  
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
    
    ggplot2::geom_point(
      data = df %>%
        dplyr::filter(plot_group == "Others"),
      alpha = 0.45,
      size = point.size,
      shape = 16,
      stroke = 0
    ) +
    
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
    
    ggplot2::scale_color_manual(
      values = c(
        "Others" = "grey80",
        "gene.sel & DEG down" = "#0072B2",
        "gene.sel & DEG up" = "#D55E00"
      ),
      drop = FALSE
    ) +
    
    ggplot2::coord_cartesian(
      xlim = xlim,
      ylim = ylim
    ) +
    
    ggplot2::theme_classic(base_size = 13) +
    
    ggplot2::theme(
      # Remove all text
      plot.title = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      legend.position = "none",
      
      # Keep x- and y-axis lines and ticks
      axis.line = ggplot2::element_line(
        color = "black",
        linewidth = 0.5
      ),
      axis.ticks = ggplot2::element_line(
        color = "black",
        linewidth = 0.5
      ),
      
      aspect.ratio = 1 / 1.5,
      plot.margin = ggplot2::margin(2, 2, 2, 2)
    )
  #-----------------------------#
  # Return
  #-----------------------------#
  list(
    plot = p,
    results = df,
    
    selected_genes = df %>%
      dplyr::filter(is_selected),
    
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
gene.sel = unique(tf.targets$Gene)

label.gene = unique(c('STON1', 'THBS1', 'CDH13', 'CLSTN2', 'EPHA4', 'RARB', 'CACNA1D', 'FSTL4', 
                      'EPHB2', 'ANXA6', 'KLF9', 'SLC36A1', 'FLYWCH2', 'SULF1', 'CYP26B1', 'NTRK2',
                      'DLG1', 'SYNPO', 'GABRG1', 'CACNA1A', 'CAMK2N1', 'NRGN', 'RBFOX3', 'MYT1L', 'RGS6',
                      'P2RY6', 'TSHZ2', 'NPPC', 'SLC22A6', 'CACNA1I', 'RPH3A', 'GPR158', 'SFRP4', 'IL34', 'PTHLH',
                      'KCNG1',  'SLIT3', 'THSD4', 'GABRA4', 'CACNA1G', 'HCN1'))

vol.RAT <- plot_volcano_geneset_deseq2(
  dds = dds,
  treatment = "RAT",
  reference = "control",
  gene.sel = gene.sel,
  label.gene = label.gene,
  sig.by = 'pvalue',
  alpha = 0.01,
  lfc.cutoff = 0.5,
  shrink.lfc = FALSE
)

pdf('result/bulkRNAseq_human_cellculture/N4_check_DEG_overlapping_RATHtargetgenes/RAT_upDEG_overlapping_RARBTHRBtargetgenes_vocalnoplot_v4.pdf', 
    width = 8, height = 6)
vol.RAT$plot
dev.off()


vol.RAT2 <- plot_volcano_geneset_deseq2_notext(
  dds = dds,
  treatment = "RAT",
  reference = "control",
  gene.sel = gene.sel,
  sig.by = 'pvalue',
  alpha = 0.01,
  lfc.cutoff = 0.5,
  shrink.lfc = FALSE,
  xlim = c(0, 2),
  ylim = c(0,75)
)
png('result/bulkRNAseq_human_cellculture/N4_check_DEG_overlapping_RATHtargetgenes/RAT_upDEG_overlapping_RARBTHRBtargetgenes_vocalnoplot_v5.png', 
    width = 5/1.2, height = 3*1.25/1.2, units = 'in', res = 300)
vol.RAT2$plot
dev.off()


##################################################
## Section: GO for DEG&target genes
##################################################
library(clusterProfiler)
library(org.Hs.eg.db)
library(dplyr)
library(openxlsx)
library(enrichplot)
library(ggpubr)
library(ReactomePA)


gene.entrez <- bitr(
  gene.ofi,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)$ENTREZID

ego <- enrichGO(
  gene          = gene.entrez,
  OrgDb         = org.Hs.eg.db,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.1,
  qvalueCutoff  = 0.1,
  readable      = TRUE
)


ekegg <- enrichKEGG(
  gene          = gene.entrez,
  organism      = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2
)

ekegg <- setReadable(
  ekegg,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID"
)


ereact <- enrichPathway(
  gene          = gene.entrez,
  organism      = "human",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE
)


## visualize
library(ggtree)

edox2 <- pairwise_termsim(ego)

p2 <- treeplot(edox2, cluster_method = "average", 
               cladelab_offset=14, tiplab_offset=.3, fontsize_cladelab =5, showCategory = 20) + 
  hexpand(.3)
p2


pdf('result/bulkRNAseq_human_cellculture/N4_check_DEG_overlapping_RATHtargetgenes/RAT_upDEG_overlapping_RARBTHRBtargetgenes_GO_ssplot.pdf', width = 6, height = 6)
ssplot(edox2, nCluster=5, showCategory = 15, node_label = 'category') + ggtitle("ssplot (nCluster=5)")
dev.off()




ereact.sim <- pairwise_termsim(
  ego
)

library(clusterProfiler)
library(enrichplot)
library(dplyr)
library(tibble)
library(ggplot2)
library(ggrepel)

custom_ssplot <- function(
    ego,
    showCategory = 30,
    nCluster = 5,
    cluster.method = c("kmeans", "hclust"),
    color.by = c("cluster", "p.adjust"),
    size.by = c(
      "-log10(p.adjust)",
      "Count",
      "GeneRatio",
      "RichFactor"
    ),
    cluster.colors = NULL,
    low.color = "#D55E00",
    high.color = "#0072B2",
    point.size.range = c(3, 12),
    point.alpha = 0.9,
    add.ellipse = TRUE,
    ellipse.level = 0.8,
    ellipse.alpha = 0.12,
    label.mode = c(
      "top",
      "representative",
      "all",
      "none"
    ),
    label.max = 15,
    representative.n = 1,
    label.size = 3.5,
    seed = 100
) {
  
  cluster.method <- match.arg(cluster.method)
  color.by <- match.arg(color.by)
  size.by <- match.arg(size.by)
  label.mode <- match.arg(label.mode)
  
  set.seed(seed)
  
  #-----------------------------#
  # Check enrichment object
  #-----------------------------#
  result.df <- as.data.frame(ego)
  
  if (nrow(result.df) == 0) {
    stop("The enrichment result contains no terms.")
  }
  
  #-----------------------------#
  # Calculate pairwise similarity
  #-----------------------------#
  if (
    is.null(ego@termsim) ||
    length(ego@termsim) == 0
  ) {
    
    ego <- enrichplot::pairwise_termsim(
      ego,
      showCategory = showCategory
    )
  }
  
  #-----------------------------#
  # Extract dimensional-reduction result
  #-----------------------------#
  dr.result <- enrichplot:::get_drResult(
    x = ego,
    showCategory = showCategory,
    split = NULL,
    pie = NULL,
    drfun = stats::cmdscale,
    dr.params = list(eig = TRUE)
  )
  
  dr.df <- as.data.frame(
    dr.result$drdata
  )
  
  print(colnames(dr.df))
  # Identify the coordinate columns from the raw DR result
  coord.cols <- colnames(dr.df)[1:2]
  
  colnames(dr.df)[1:2] <- c(
    "Dimension1",
    "Dimension2"
  )
  
  plot.df <- dr.df
  
  #-----------------------------#
  # Ensure term label exists
  #-----------------------------#
  if (!"term_label" %in% colnames(plot.df)) {
    
    plot.df <- plot.df %>%
      tibble::rownames_to_column(
        var = "term_label"
      )
  }
  
  #-----------------------------#
  # Ensure coordinate names
  #-----------------------------#
  if (
    !"Dimension1" %in% colnames(plot.df) ||
    !"Dimension2" %in% colnames(plot.df)
  ) {
    
    coordinate.cols <- grep(
      "^Dimension|^MDS|^V[12]$",
      colnames(plot.df),
      value = TRUE
    )
    
    if (length(coordinate.cols) >= 2) {
      
      colnames(plot.df)[
        match(
          coordinate.cols[1:2],
          colnames(plot.df)
        )
      ] <- c(
        "Dimension1",
        "Dimension2"
      )
      
    } else {
      
      stop(
        "Could not identify Dimension1 and Dimension2."
      )
    }
  }
  
  #-----------------------------#
  # Join enrichment metadata if needed
  #-----------------------------#
  if (!"ID" %in% colnames(plot.df)) {
    
    plot.df <- plot.df %>%
      dplyr::left_join(
        result.df,
        by = c(
          "term_label" = "Description"
        )
      )
  }
  
  #-----------------------------#
  # Convert variables
  #-----------------------------#
  plot.df <- plot.df %>%
    dplyr::mutate(
      
      GeneRatio_numeric = vapply(
        as.character(GeneRatio),
        function(x) {
          
          if (
            is.na(x) ||
            x == ""
          ) {
            return(NA_real_)
          }
          
          if (grepl("/", x, fixed = TRUE)) {
            
            parts <- strsplit(
              x,
              "/",
              fixed = TRUE
            )[[1]]
            
            as.numeric(parts[1]) /
              as.numeric(parts[2])
            
          } else {
            
            as.numeric(x)
          }
        },
        numeric(1)
      ),
      
      minus_log10_padj = -log10(
        pmax(
          p.adjust,
          1e-300
        )
      )
    )
  
  #-----------------------------#
  # Cluster terms
  #-----------------------------#
  xy <- plot.df %>%
    dplyr::select(
      Dimension1,
      Dimension2
    ) %>%
    as.matrix()
  
  nCluster <- min(
    nCluster,
    nrow(plot.df)
  )
  
  if (nCluster < 1) {
    stop("nCluster must be at least 1.")
  }
  
  if (nCluster == 1) {
    
    plot.df$cluster <- 1L
    
  } else if (cluster.method == "kmeans") {
    
    plot.df$cluster <- stats::kmeans(
      xy,
      centers = nCluster,
      nstart = 50
    )$cluster
    
  } else {
    
    plot.df$cluster <- stats::cutree(
      stats::hclust(
        stats::dist(xy),
        method = "ward.D2"
      ),
      k = nCluster
    )
  }
  
  plot.df$cluster <- factor(
    plot.df$cluster,
    levels = sort(
      unique(plot.df$cluster)
    )
  )
  
  #-----------------------------#
  # Choose point-size variable
  #-----------------------------#
  size.column <- switch(
    size.by,
    "-log10(p.adjust)" = "minus_log10_padj",
    "Count" = "Count",
    "GeneRatio" = "GeneRatio_numeric",
    "RichFactor" = "RichFactor"
  )
  
  size.label <- switch(
    size.by,
    "-log10(p.adjust)" = expression(
      -log[10](adjusted~P)
    ),
    "Count" = "Gene count",
    "GeneRatio" = "Gene ratio",
    "RichFactor" = "Rich factor"
  )
  
  if (!size.column %in% colnames(plot.df)) {
    stop(
      "The requested size variable is unavailable: ",
      size.by
    )
  }
  
  #-----------------------------#
  # Select labels
  #-----------------------------#
  label.df <- plot.df[0, , drop = FALSE]
  
  if (label.mode == "all") {
    
    label.df <- plot.df %>%
      dplyr::filter(
        !is.na(term_label)
      )
    
  } else if (label.mode == "top") {
    
    label.df <- plot.df %>%
      dplyr::filter(
        !is.na(term_label)
      ) %>%
      dplyr::arrange(
        p.adjust
      )
    
    if (!is.infinite(label.max)) {
      
      n.label <- min(
        as.integer(label.max),
        nrow(label.df)
      )
      
      label.df <- label.df %>%
        dplyr::slice_head(
          n = n.label
        )
    }
    
  } else if (label.mode == "representative") {
    
    label.df <- plot.df %>%
      dplyr::filter(
        !is.na(term_label)
      ) %>%
      dplyr::group_by(
        cluster
      ) %>%
      dplyr::slice_min(
        order_by = p.adjust,
        n = representative.n,
        with_ties = FALSE
      ) %>%
      dplyr::ungroup()
  }
  
  #-----------------------------#
  # Start plot
  #-----------------------------#
  p <- ggplot2::ggplot(
    plot.df,
    ggplot2::aes(
      x = Dimension1,
      y = Dimension2
    )
  )
  
  #-----------------------------#
  # Cluster ellipses
  #-----------------------------#
  if (
    add.ellipse &&
    nCluster > 1
  ) {
    
    ellipse.df <- plot.df %>%
      dplyr::group_by(
        cluster
      ) %>%
      dplyr::filter(
        dplyr::n() >= 3
      ) %>%
      dplyr::ungroup()
    
    if (nrow(ellipse.df) > 0) {
      
      p <- p +
        ggplot2::stat_ellipse(
          data = ellipse.df,
          ggplot2::aes(
            group = cluster,
            fill = cluster
          ),
          geom = "polygon",
          type = "norm",
          level = ellipse.level,
          alpha = ellipse.alpha,
          color = NA,
          show.legend = FALSE
        )
    }
  }
  
  #-----------------------------#
  # Points
  #-----------------------------#
  if (color.by == "cluster") {
    
    p <- p +
      ggplot2::geom_point(
        ggplot2::aes(
          color = cluster,
          size = .data[[size.column]]
        ),
        alpha = point.alpha,
        shape = 16
      )
    
    if (!is.null(cluster.colors)) {
      
      p <- p +
        ggplot2::scale_color_manual(
          values = cluster.colors
        ) +
        ggplot2::scale_fill_manual(
          values = cluster.colors
        )
    }
    
  } else {
    
    p <- p +
      ggplot2::geom_point(
        ggplot2::aes(
          color = p.adjust,
          size = .data[[size.column]]
        ),
        alpha = point.alpha,
        shape = 16
      ) +
      ggplot2::scale_color_gradient(
        low = low.color,
        high = high.color,
        trans = "reverse"
      )
  }
  
  #-----------------------------#
  # Size scale
  #-----------------------------#
  p <- p +
    ggplot2::scale_size_continuous(
      range = point.size.range,
      name = size.label
    )
  
  #-----------------------------#
  # Labels
  #-----------------------------#
  if (
    label.mode != "none" &&
    nrow(label.df) > 0
  ) {
    
    p <- p +
      ggrepel::geom_text_repel(
        data = label.df,
        ggplot2::aes(
          label = term_label
        ),
        color = "black",
        size = label.size,
        box.padding = 0.5,
        point.padding = 0.3,
        min.segment.length = 0,
        max.overlaps = Inf,
        seed = seed,
        show.legend = FALSE
      )
  }
  
  #-----------------------------#
  # Theme
  #-----------------------------#
  p <- p +
    ggplot2::labs(
      x = "Dimension 1",
      y = "Dimension 2",
      color = ifelse(
        color.by == "cluster",
        "Cluster",
        "Adjusted P"
      )
    ) +
    ggplot2::coord_equal() +
    ggplot2::theme_classic(
      base_size = 13
    ) +
    ggplot2::theme(
      axis.title = ggplot2::element_text(
        face = "bold"
      ),
      plot.title = ggplot2::element_text(
        face = "bold"
      ),
      legend.title = ggplot2::element_text(
        face = "bold"
      ),
      legend.position = "right"
    )
  
  #-----------------------------#
  # Return
  #-----------------------------#
  return(
    list(
      plot = p,
      data = plot.df,
      label_data = label.df,
      dr_result = dr.result,
      enrichment = ego
    )
  )
}

ss.react <- custom_ssplot(
  ego = ereact.sim,
  showCategory = 20,
  nCluster = 5,
  color.by = "cluster",
  size.by =  "-log10(p.adjust)",
  cluster.colors = c(
    "1" = "#0072B2",
    "2" = "#D55E00",
    "3" = "#009E73",
    "4" = "#CC79A7",
    "5" = "#E69F00"
  ),
  label.max = 20
)


pdf('result/bulkRNAseq_human_cellculture/N4_check_DEG_overlapping_RATHtargetgenes/RAT_upDEG_overlapping_RARBTHRBtargetgenes_GO_ssplot_v2.pdf', 
    width = 6, height = 6)

ss.react$plot +
  ggtitle("Reactome semantic space")
dev.off()


##################################################
## Section: check fold change given genes
##################################################

library(DESeq2)
library(dplyr)
library(tibble)
library(ggplot2)

plot_gene_set_log2FC <- function(
    dds,
    gene.sel,
    comparisons = list(
      "RA vs control"  = c("RA",  "control"),
      "T vs control"   = c("T",   "control"),
      "RAT vs control" = c("RAT", "control")
    ),
    shrink.lfc = FALSE,
    add.points = FALSE
) {
  
  dds$condition <- factor(dds$condition)
  
  # Run DESeq only if the model has not already been fitted
  if (!all(c("mu", "H", "cooks") %in% assayNames(dds))) {
    dds <- DESeq2::DESeq(dds)
  }
  
  res.list <- lapply(seq_along(comparisons), function(i) {
    
    treatment <- comparisons[[i]][1]
    reference <- comparisons[[i]][2]
    
    if (!all(c(treatment, reference) %in% levels(dds$condition))) {
      stop(
        "Condition not found for comparison: ",
        names(comparisons)[i]
      )
    }
    
    contrast.use <- c(
      "condition",
      treatment,
      reference
    )
    
    res <- DESeq2::results(
      dds,
      contrast = contrast.use
    )
    
    if (shrink.lfc) {
      
      if (requireNamespace("ashr", quietly = TRUE)) {
        
        res <- DESeq2::lfcShrink(
          dds,
          contrast = contrast.use,
          res = res,
          type = "ashr"
        )
        
      } else {
        
        warning(
          "'ashr' is not installed; using unshrunken log2FC."
        )
      }
    }
    
    as.data.frame(res) %>%
      tibble::rownames_to_column("gene") %>%
      dplyr::filter(
        gene %in% gene.sel,
        !is.na(log2FoldChange)
      ) %>%
      dplyr::mutate(
        comparison = names(comparisons)[i]
      )
  })
  
  df.plot <- dplyr::bind_rows(res.list) %>%
    dplyr::mutate(
      comparison = factor(
        comparison,
        levels = names(comparisons)
      )
    )
  
  # Report selected genes absent from the DESeq2 object
  genes.not.found <- setdiff(
    gene.sel,
    rownames(dds)
  )
  
  if (length(genes.not.found) > 0) {
    warning(
      "Genes not found in rownames(dds): ",
      paste(genes.not.found, collapse = ", ")
    )
  }
  
  p <- ggplot2::ggplot(
    df.plot,
    ggplot2::aes(
      x = comparison,
      y = log2FoldChange,
      fill = comparison
    )
  ) +
    ggplot2::geom_boxplot(
      width = 0.6,
      outlier.shape = NA,
      linewidth = 0.6
    ) +
    ggplot2::geom_hline(
      yintercept = 0,
      linetype = "dashed",
      linewidth = 0.4
    ) +
    ggplot2::labs(
      x = NULL,
      y = if (shrink.lfc) {
        "Shrunken log2 fold change"
      } else {
        "Log2 fold change"
      },
      title = "Log2FC distribution of selected genes"
    ) +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(
      legend.position = "none",
      plot.title = ggplot2::element_text(face = "bold"),
      axis.title.y = ggplot2::element_text(face = "bold"),
      axis.text.x = ggplot2::element_text(
        angle = 30,
        hjust = 1
      )
    )
  
  if (add.points) {
    p <- p +
      ggplot2::geom_jitter(
        width = 0.12,
        height = 0,
        shape = 16,
        stroke = 0,
        size = 1.8,
        alpha = 0.7
      )
  }
  
  return(
    list(
      plot = p,
      data = df.plot
    )
  )
}


hub.ls <- readRDS('../BrainVar2-RNA-V2/data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')
deg.ls <- hub.ls$L4IT
deg.ls <- split(deg.ls$gene_name, f = deg.ls$module)


res.box <- plot_gene_set_log2FC(
  dds = dds,
  gene.sel = deg.ls$T1,
  shrink.lfc = FALSE,
  add.points = FALSE
)

res.box$plot







library(DESeq2)
library(edgeR)
library(dplyr)
library(tidyr)
library(ggplot2)

## retrive functional genes
library(org.Hs.eg.db)
library(AnnotationDbi)

go.ids <- c(
  synapse_organization = "GO:0050808",
  dendrite_development = "GO:0060996",
  cell_adhesion = "GO:0098609",
  synaptic_signaling   = "GO:0099536", 
  glutamate_signaling = "GO:0007215",
  gaba_signaling = "GO:0007214",
  membrane_potential = "GO:0042391"
)

go.genes <- lapply(go.ids, function(go_id) {
  
  res <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = go_id,
    keytype = "GOALL",
    columns = c("SYMBOL", "GOALL", "ONTOLOGYALL")
  )
  
  unique(na.omit(res$SYMBOL))
})

## log2 CPM
log2cpm <- edgeR::cpm(counts(dds), log = TRUE, prior.count = 1)

deg.up = deg.RA$gene_symbol[which(deg.RA$pvalue < 0.05 & deg.RA$log2FoldChange > 0.25)]


gene.sets <- list(
  
  ## Cell-cycle progression and neural progenitor proliferation
  Proliferation = c(
    "MKI67",  "TOP2A", 
    "NES", "RRM1", "HES1"
  ),
  
  ## Neural progenitor commitment and neuronal differentiation
  Neurogenesis = c(
    "SOX2", "NES", "PAX6", "HES1", "HES5",
    "ASCL1", "NEUROG1", "NEUROG2", "NEUROD1",
    "NEUROD2", "DCX", "TUBB3", "MAP2"
  ),
  
  ## Axon specification, extension and guidance
  Axogenesis = c(
    "STMN2", "TUBB3", "NEFL", "NEFM",
    "CNTN2",  "NTN1", "SEMA3C", "SEMA5B",
   "EPHA4", "EPHA7", "SEMA7A",  "UNC5B"
  ),
  
  ## Dendrite growth, branching and maturation
  Dendrite_development = c(
    "MAP2", "MAP1A", "MAPT", "CAMK2A", "CAMK2B",
    "DCLK1", "DCLK2", "SEMA3A", "BDNF", "CDC42",
    "RAC1", "DLG4"
  ),
  
  ## Synapse formation, assembly and maturation
  Synaptogenesis = c(
    "SYN1", "SYP", "SYPL1", "CBLN2", "CLSTN2", "NRP2"
  ),
  
  ## Oligodendrocyte differentiation and myelin formation
  Myelination = c(
    "OLIG1", "OLIG2", "SOX10", "NKX2-2",
    "PDGFRA", "CSPG4", "GPR17",
    "CNP", "MAG", "MBP", "MOG", "MOBP",
    "PLP1", "CLDN11", "ERMN"
  ),
  
  ## Neurotransmitter release and postsynaptic signaling
  Synaptic_transmission = c(
    "SLC17A7", "SLC17A6", "SLC32A1", "SLC1A2", "SLC1A6", 
    "GRIA1",  "GRIN2A", "GRIN2C",
    "GABRA1", "GABRB2",  "GABRG1", "CACNA2D2", "GABRE"
  )
)



library(DESeq2)
library(edgeR)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(ggplot2)

plot_multiple_gene_sets <- function(
    dds,
    gene_sets,
    condition_order = c("control", "RA", "T", "RAT"),
    point_jitter = 0.08,
    show_points = TRUE,
    show_errorbar = TRUE
) {
  
  if (!is.list(gene_sets) || is.null(names(gene_sets))) {
    stop("gene_sets must be a named list of gene vectors.")
  }
  
  ##-----------------------------##
  ## 1. Calculate log2 CPM
  ##-----------------------------##
  log2cpm <- edgeR::cpm(
    DESeq2::counts(dds),
    log = TRUE,
    prior.count = 1
  )
  
  ##-----------------------------##
  ## 2. Min-max scaling per gene
  ##    across all samples
  ##-----------------------------##
  scale_01 <- function(x) {
    
    x_min <- min(x, na.rm = TRUE)
    x_max <- max(x, na.rm = TRUE)
    
    if (!is.finite(x_min) || !is.finite(x_max)) {
      return(rep(NA_real_, length(x)))
    }
    
    ## Constant expression across samples
    if (x_max == x_min) {
      return(rep(0, length(x)))
    }
    
    (x - x_min) / (x_max - x_min)
  }
  
  scaled_expr <- t(apply(log2cpm, 1, scale_01))
  
  rownames(scaled_expr) <- rownames(log2cpm)
  colnames(scaled_expr) <- colnames(log2cpm)
  
  ##-----------------------------##
  ## 3. Sample metadata
  ##-----------------------------##
  metadata_df <- as.data.frame(
    SummarizedExperiment::colData(dds)
  ) %>%
    rownames_to_column("sample") %>%
    mutate(
      condition = factor(
        condition,
        levels = condition_order
      )
    )
  
  ##-----------------------------##
  ## 4. Gene-set score per sample
  ##-----------------------------##
  sample_df <- imap_dfr(
    gene_sets,
    function(gene_set, gene_set_name) {
      
      genes_use <- intersect(
        unique(gene_set),
        rownames(scaled_expr)
      )
      
      genes_missing <- setdiff(
        unique(gene_set),
        rownames(scaled_expr)
      )
      
      if (length(genes_use) == 0) {
        warning(
          "No genes found for gene set: ",
          gene_set_name
        )
        return(NULL)
      }
      
      message(
        gene_set_name, ": ",
        length(genes_use), "/",
        length(unique(gene_set)),
        " genes detected"
      )
      
      if (length(genes_missing) > 0) {
        message(
          "Missing genes: ",
          paste(genes_missing, collapse = ", ")
        )
      }
      
      tibble(
        sample = colnames(scaled_expr),
        
        ## Mean of gene-wise scaled expression
        gene_set_score = colMeans(
          scaled_expr[genes_use, , drop = FALSE],
          na.rm = TRUE
        ),
        
        gene_set = gene_set_name,
        n_genes = length(genes_use)
      )
    }
  ) %>%
    left_join(
      metadata_df,
      by = "sample"
    ) %>%
    filter(!is.na(condition)) %>%
    mutate(
      gene_set = factor(
        gene_set,
        levels = names(gene_sets)
      )
    )
  
  if (nrow(sample_df) == 0) {
    stop("No valid gene sets could be calculated.")
  }
  
  ##-----------------------------##
  ## 5. Mean and SEM
  ##-----------------------------##
  summary_df <- sample_df %>%
    group_by(gene_set, condition) %>%
    summarise(
      mean_score = mean(
        gene_set_score,
        na.rm = TRUE
      ),
      sd_score = sd(
        gene_set_score,
        na.rm = TRUE
      ),
      n_sample = sum(
        !is.na(gene_set_score)
      ),
      sem_score = sd_score / sqrt(n_sample),
      .groups = "drop"
    )
  
  ##-----------------------------##
  ## 6. Curve plot
  ##-----------------------------##
  p <- ggplot(
    summary_df,
    aes(
      x = condition,
      y = mean_score,
      color = gene_set,
      group = gene_set
    )
  ) +
    geom_line(
      linewidth = 1
    ) 
    #geom_point(
    #  size = 3
    #)
  
  if (show_errorbar) {
    p <- p +
      geom_errorbar(
        aes(
          ymin = pmax(mean_score - sem_score, 0),
          ymax = pmin(mean_score + sem_score, 1)
        ),
        width = 0.1,
        linewidth = 0.6
      )
  }
  
  if (show_points) {
    p <- p +
      geom_point(
        data = sample_df,
        mapping = aes(
          x = condition,
          y = gene_set_score,
          color = gene_set
        ),
        inherit.aes = FALSE,
        position = position_jitter(
          width = point_jitter,
          height = 0
        ),
        size = 1.8,
        alpha = 0.65
      )
  }
  
  p <- p +
    scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, 0.2),
      expand = expansion(
        mult = c(0.02, 0.05)
      )
    ) +
    theme_classic(base_size = 14) +
    labs(
      x = NULL,
      y = "Mean scaled expression",
      color = "Gene set"
    ) +
    theme(
      axis.text.x = element_text(
        angle = 30,
        hjust = 1
      ),
      legend.position = "right", 
      aspect.ratio = 1/1.3
    )
  
  list(
    plot = p,
    sample_data = sample_df,
    summary_data = summary_df,
    scaled_expression = scaled_expr
  )
}

gene_set_result <- plot_multiple_gene_sets(
  dds = dds,
  gene_sets = gene.sets[c(1,3,5)],
  #gene_sets = gene.sets[c(1,5,7)],
  condition_order = c(
    "control",
    "RA",
    "T",
    "RAT"
  )
)


pdf('result/bulkRNAseq_human_cellculture/N4_check_DEG_overlapping_RATHtargetgenes/Genesignature_scaledexpression_curveplot_v2.pdf', width = 4.5, height = 3)
gene_set_result$plot
dev.off()
