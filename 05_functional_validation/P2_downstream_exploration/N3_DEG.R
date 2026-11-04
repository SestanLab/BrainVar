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


##################################################
## Section: load data
##################################################
dds = readRDS('data/bulkRNAseq_human_cellculture/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_deseq_D260701.rds')



## -----------------------------
## 8. DEG analysis
## -----------------------------
run_deg <- function(dds, contrast_name, treat, ctrl = "control") {
  
  res <- results(
    dds,
    contrast = c("condition", treat, ctrl),
    alpha = 0.05
  )
  
  res <- lfcShrink(
    dds,
    contrast = c("condition", treat, ctrl),
    res = res,
    type = "ashr"
  )
  
  res.df <- as.data.frame(res) %>%
    rownames_to_column("gene_symbol") %>%
    arrange(padj) %>%
    mutate(
      comparison = contrast_name,
      DEG = case_when(
        pvalue < 0.05 & log2FoldChange > 0.5  ~ "up",
        pvalue < 0.05 & log2FoldChange < -0.5  ~ "down",
        TRUE ~ "ns"
      )
    )
  
  
  
  return(res.df)
}

deg.RA  <- run_deg(dds, "RA_vs_control",  "RA")
deg.T   <- run_deg(dds, "T_vs_control",   "T")
deg.RAT <- run_deg(dds, "RAT_vs_control", "RAT")

save(deg.RA, deg.T, deg.RAT, file = 'data/bulkRNAseq_human_cellculture/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_DEG_results_D260701.rds')

library(openxlsx)

wb <- createWorkbook()

addWorksheet(wb, "RA_vs_control")
writeData(wb, "RA_vs_control", deg.RA)

addWorksheet(wb, "T_vs_control")
writeData(wb, "T_vs_control", deg.T)

addWorksheet(wb, "RAT_vs_control")
writeData(wb, "RAT_vs_control", deg.RAT)

saveWorkbook(
  wb,
  'data/bulkRNAseq_human_cellculture/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_DEG_results_D2607001.xlsx',
  overwrite = TRUE
)

##################################################
## Section: vocalno plot
##################################################
library(tidyverse)
library(ggrepel)

plot_volcano <- function(
    deg.df,
    comparison.name,
    logfc.cutoff = 0,
    pvalue.threshold = 0.05,
    top.up = 20,
    top.down = 20
) {
  
  plot.df <- deg.df %>%
    dplyr::filter(!is.na(pvalue), !is.na(log2FoldChange)) %>%
    dplyr::mutate(
      neglog10p = -log10(pvalue),
      group = dplyr::case_when(
        pvalue < pvalue.threshold & log2FoldChange >  logfc.cutoff ~ "up",
        pvalue < pvalue.threshold & log2FoldChange < -logfc.cutoff ~ "down",
        TRUE ~ "ns"
      )
    )
  
  label.df <- dplyr::bind_rows(
    plot.df %>%
      dplyr::filter(group == "up") %>%
      dplyr::arrange(pvalue) %>%
      dplyr::slice_head(n = top.up),
    
    plot.df %>%
      dplyr::filter(group == "down") %>%
      dplyr::arrange(pvalue) %>%
      dplyr::slice_head(n = top.down)
  )
  
  p <- ggplot(plot.df, aes(x = log2FoldChange, y = neglog10p)) +
    #geom_point(
    #  aes(color = group),
    #  shape = 19,      # solid circle
    #  size = 1.3,
    #  alpha = 0.7
    #) +
    ## Rasterize the large nonsignificant background layer
    ggrastr::geom_point_rast(
      data = plot.df %>% dplyr::filter(group == "ns"),
      aes(color = group),
      shape = 16,
      size = 1.3,
      alpha = 0.7,
      raster.dpi = 600
    ) +
    
    ## Keep significant points as editable vectors
    geom_point(
      data = plot.df %>% dplyr::filter(group != "ns"),
      aes(color = group),
      shape = 16,
      size = 1.3,
      alpha = 0.8
    ) +
    
    geom_vline(
      xintercept = c(-logfc.cutoff, logfc.cutoff),
      linetype = "dashed",
      linewidth = 0.4
    ) +
    geom_hline(
      yintercept = -log10(pvalue.threshold),
      linetype = "dashed",
      linewidth = 0.4
    ) +
    ggrepel::geom_text_repel(
      data = label.df,
      aes(label = gene_symbol, color = group),
      size = 3,
      max.overlaps = Inf,
      box.padding = 0.4,
      point.padding = 0.2,
      min.segment.length = 0,
      show.legend = FALSE
    ) +
    scale_color_manual(
      values = c(
        up = "#D95F5F",
        down = "#4F91C9",
        ns = "grey80"
      )
    ) +
    theme_classic(base_size = 14) +
    labs(
      title = comparison.name,
      x = "log2 Fold Change",
      y = expression(-log[10](italic(P)))
    ) +
    theme(
      legend.title = element_blank(),
      plot.title = element_text(hjust = 0.5)
    )
  
  return(p)
}

## Plot
p.vol.RA <- plot_volcano(
  deg.RA,
  comparison.name = "RA vs control",
  logfc.cutoff = 0.5,
  pvalue.threshold = 0.05,
  top.up = 30, 
  top.down = 15
)

p.vol.T <- plot_volcano(
  deg.T,
  comparison.name = "T vs control",
  logfc.cutoff = 0.5,
  pvalue.threshold = 0.05,
  top.up = 30, 
  top.down = 15
)

p.vol.RAT <- plot_volcano(
  deg.RAT,
  comparison.name = "RAT vs control",
  logfc.cutoff = 0.5,
  pvalue.threshold = 0.05,
  top.up = 30, 
  top.down = 15
)



pdf('result/bulkRNAseq_human_cellculture/N3_DEG/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_DEG_volcano_v2.pdf', 
    width = 8, height = 6)
p.vol.RA
p.vol.T
p.vol.RAT
dev.off()


##################################################
## Section: go
##################################################
library(clusterProfiler)
library(org.Hs.eg.db)
library(dplyr)
library(openxlsx)
library(enrichplot)
library(ggpubr)

## Background genes (all genes tested by DESeq2)
bg.genes <- rownames(dds)

bg.entrez <- bitr(
  bg.genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)$ENTREZID

run_go <- function(gene.df, direction, comparison){
  
  genes <- gene.df %>%
    filter(DEG == direction) %>%
    pull(gene_symbol) %>%
    unique()
  
  gene.entrez <- bitr(
    genes,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  )$ENTREZID
  
  ego <- enrichGO(
    gene          = gene.entrez,
    universe      = bg.entrez,
    OrgDb         = org.Hs.eg.db,
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.1,
    qvalueCutoff  = 0.1,
    readable      = TRUE
  )
  
  
  
  return(ego)
}

go.RA.up   <- run_go(deg.RA,  "up",   "RA_vs_control")
go.RA.down <- run_go(deg.RA,  "down", "RA_vs_control")

go.T.up    <- run_go(deg.T,   "up",   "T_vs_control")
go.T.down  <- run_go(deg.T,   "down", "T_vs_control")

go.RAT.up  <- run_go(deg.RAT, "up",   "RAT_vs_control")
go.RAT.down<- run_go(deg.RAT, "down", "RAT_vs_control")


pdf('result/bulkRNAseq_human_cellculture/N3_DEG/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_DEG_GOterm.pdf', width = 8, height = 10)
barplot(go.RA.up, showCategory = 30) +
  ggtitle("RA vs Control (Up)") +
  theme(plot.title = element_text(hjust = 0.5))

barplot(go.RA.down, showCategory = 30) +
  ggtitle("RA vs Control (Down)") +
  theme(plot.title = element_text(hjust = 0.5))


barplot(go.T.up, showCategory = 30) +
  ggtitle("T vs Control (Up)") +
  theme(plot.title = element_text(hjust = 0.5))

barplot(go.T.down, showCategory = 30) +
  ggtitle("T vs Control (Down)") +
  theme(plot.title = element_text(hjust = 0.5))


barplot(go.RAT.up, showCategory = 30) +
  ggtitle("RAT vs Control (Up)") +
  theme(plot.title = element_text(hjust = 0.5))

barplot(go.RAT.down, showCategory = 30) +
  ggtitle("RAT vs Control (Down)") +
  theme(plot.title = element_text(hjust = 0.5))
dev.off()



## ssplot
go.RA.up.sim = pairwise_termsim(go.RA.up)
go.T.up.sim = pairwise_termsim(go.T.up)
go.RAT.up.sim = pairwise_termsim(go.RAT.up)

go.RA.down.sim = pairwise_termsim(go.RA.down)
go.T.down.sim = pairwise_termsim(go.T.down)
go.RAT.down.sim = pairwise_termsim(go.RAT.down)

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
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.line = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.8
      ),
      plot.title = ggplot2::element_text(
        face = "bold"
      ),
      legend.title = ggplot2::element_text(
        face = "bold"
      ),
      legend.position = "right",
      aspect.ratio = 1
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

## Enrichment objects
go.list <- list(
  "RA Up-regulated"  = go.RA.up.sim,
 # "T Up-regulated"   = go.T.up.sim,
  "RAT Up-regulated" = go.RAT.up.sim,
  "RA Down-regulated"  = go.RA.down.sim,
  "T Down-regulated"   = go.T.down.sim,
  "RAT Down-regulated" = go.RAT.down.sim
)

## Generate ssplots
ss.list <- lapply(go.list, function(x) {
  custom_ssplot(
    ego = x,
    showCategory = 20,
    nCluster = 5,
    color.by = "cluster",
    size.by = "-log10(p.adjust)",
    cluster.colors = c(
      "1" = "#0072B2",
      "2" = "#D55E00",
      "3" = "#009E73",
      "4" = "#CC79A7",
      "5" = "#E69F00"
    ),
    label.max = 20,
    point.size.range = c(2, 8)
  )
})

## Display plots
plots <- Map(
  function(ss, title) ss$plot + ggtitle(title),
  ss.list,
  names(ss.list)
)

# Show individually

pdf('result/bulkRNAseq_human_cellculture/N3_DEG/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_DEG_GOterm_ssplot.pdf', width = 6, height = 6)
plots[[1]]
plots[[2]]
plots[[3]]
plots[[4]]
plots[[5]]
dev.off()

##################################################
## Section: overlapping
##################################################
library(ggVennDiagram)
library(ggplot2)
library(ggvenn)

## -----------------------------
## Up genes
## -----------------------------
up.list <- list(
  RA_vs_control  = deg.RA  %>% filter(DEG == "up")   %>% pull(gene_symbol),
  T_vs_control   = deg.T   %>% filter(DEG == "up")   %>% pull(gene_symbol),
  RAT_vs_control = deg.RAT %>% filter(DEG == "up")   %>% pull(gene_symbol)
)

p.venn.up <- ggvenn(
  up.list,
  stroke_size = 0.8,
  set_name_size = 5,
  text_size = 5
)
p.venn.up




## -----------------------------
## Down genes
## -----------------------------
down.list <- list(
  RA_vs_control  = deg.RA  %>% filter(DEG == "down") %>% pull(gene_symbol),
  T_vs_control   = deg.T   %>% filter(DEG == "down") %>% pull(gene_symbol),
  RAT_vs_control = deg.RAT %>% filter(DEG == "down") %>% pull(gene_symbol)
)

p.venn.down <- ggvenn(
  down.list,
  stroke_size = 0.8,
  set_name_size = 5,
  text_size = 5
) 
p.venn.down


pdf('result/bulkRNAseq_human_cellculture/N3_DEG/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_DEG_overlapping_venn.pdf', width = 7, height = 7)
p.venn.up + ggtitle('Up DEG')
p.venn.down + ggtitle('Down DEG')
dev.off()


sort(Reduce('intersect', up.list))



##################################################
## Section: case gene visu
##################################################
library(tidyverse)
library(DESeq2)
library(ggpubr)

library(tidyverse)
library(DESeq2)
library(edgeR)
library(ggpubr)

plot_gene_expr <- function(
    gene.ofi,
    dds,
    vsd = NULL,
    expr.type = c("vst", "log2cpm", "cpm"),
    condition.col = "condition",
    condition.levels = c("control", "RA", "T", "RAT"),
    control.name = "control"
) {
  
  expr.type <- match.arg(expr.type)
  
  if (expr.type == "vst") {
    if (is.null(vsd)) vsd <- vst(dds, blind = FALSE)
    expr.mat <- assay(vsd)
    ylab.txt <- "VST expression"
  }
  
  if (expr.type == "log2cpm") {
    raw.counts <- counts(dds, normalized = FALSE)
    dge <- DGEList(counts = raw.counts)
    dge <- calcNormFactors(dge)
    cpm.mat <- edgeR::cpm(dge, log = FALSE)
    expr.mat <- log2(cpm.mat + 1)
    ylab.txt <- "log2(CPM + 1)"
  }
  
  if (expr.type == "cpm") {
    raw.counts <- counts(dds, normalized = FALSE)
    dge <- DGEList(counts = raw.counts)
    dge <- calcNormFactors(dge)
    expr.mat <- cpm(dge, log = FALSE)
    ylab.txt <- "CPM"
  }
  
  gene.use <- rownames(expr.mat)[toupper(rownames(expr.mat)) == toupper(gene.ofi)]
  if (length(gene.use) == 0) stop(paste0("Gene not found: ", gene.ofi))
  gene.use <- gene.use[1]
  
  meta.plot <- as.data.frame(colData(dds))
  meta.plot$sample_id_tmp <- rownames(meta.plot)
  
  plot.df <- data.frame(
    sample_id_tmp = colnames(expr.mat),
    expression = as.numeric(expr.mat[gene.use, ])
  ) %>%
    left_join(meta.plot, by = "sample_id_tmp") %>%
    mutate(
      condition = factor(.data[[condition.col]], levels = condition.levels)
    )
  
  comparisons <- lapply(
    condition.levels[condition.levels != control.name],
    function(x) c(control.name, x)
  )
  
  p <- ggplot(plot.df, aes(x = condition, y = expression)) +
    stat_summary(
      aes(color = condition),
      fun = mean,
      geom = "bar",
      fill = "white",
      width = 0.65,
      linewidth = 0.9
    ) +
    stat_summary(
      aes(color = condition),
      fun.data = mean_se,
      geom = "errorbar",
      width = 0.18,
      linewidth = 0.7
    ) +
    geom_jitter(
      aes(color = condition),
      width = 0.08,
      size = 2.8,
      alpha = 0.9,
      show.legend = FALSE
    ) +
    stat_compare_means(
      comparisons = comparisons,
      method = "t.test",
      aes(label = after_stat(sprintf("P = %.3g", p))),
      tip.length = 0.01,
      size = 4
    ) +
    theme_classic(base_size = 14) +
    labs(
      title = gene.use,
      x = NULL,
      y = ylab.txt
    ) +
    theme(
      legend.position = "none",
      plot.title = element_text(
        hjust = 0.5,
        size = 16
      ),
      axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
      axis.text.y = element_text(color = "black"),
      axis.line = element_line(linewidth = 0.8),
      aspect.ratio = 1
    )
  
  return(p)
}


g1 = plot_gene_expr("RARB", dds, expr.type = "log2cpm")
g2 = plot_gene_expr("KLF9", dds, expr.type = "log2cpm")
pdf('result/bulkRNAseq_human_cellculture/N3_DEG/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_casegene_barplot_v2.pdf', width = 4.5, height = 3)
g1
g2
dev.off()

gene.list <- c(
  "ALDH1A1",
  "ALDH1A2",
  "ALDH1A3",
  "BDNF",
  "CBLN2",
  "CYP26B1",
  "DIO3",
  "EFNA5",
  "EPHA4",
  "HR",
  "HR",
  "KLF9",
  "MEIS2",
  "PCDH17",
  "PLXNC1",
  "RARB",
  "SHH",
  "SLC16A2",
  "THRA",
  "THRB"
)


gp.ls <- gene.list %>% map(~{
  g = plot_gene_expr(.x, dds, vsd, expr.type = "log2cpm")
  return(g)
})

ggsave(
  "result/fig5/N3_DEG/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_casegene_barplot.pdf",
  grid.arrange(grobs = gp.ls, ncol = 5),
  width = 12,
  height = 10
)

gene.list = c('EPHA4', 'CDH13', 'NRGN', 'RGS6', 'SYNPO', 'CAMK1G', 'MYT1L', 'GABRG1')



pdf('result/bulkRNAseq_human_cellculture/N3_DEG/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_casegene_barplot_ASDriskgenes.pdf', width = 4.5, height = 3)
gene.list %>% map(~{
  plot_gene_expr(.x, dds, vsd, expr.type = "log2cpm")

})
dev.off()


##################################################
## Section: synGO
##################################################
library(tidyverse)
library(readxl)
library(ggplot2)

## folder containing all SynGO result folders
syngo.dir <- "data/bulkRNAseq_human_cellculture/"

## find all SynGO result xlsx files
syngo.df <- purrr::map_dfr(syngo.files, function(f){
  
  set.name <- basename(dirname(f))
  
  read_excel(f) %>%
    mutate(
      set = set.name,
      `GSEA p-value` = as.numeric(`GSEA p-value`),
      `GSEA FDR corrected p-value` = as.numeric(`GSEA FDR corrected p-value`),
      `GSEA count foreground/input` = as.numeric(`GSEA count foreground/input`)
    )
  
})

syngo.sig <- syngo.df %>%
  filter(`GSEA p-value` < 0.05)

gp.ls <- unique(syngo.sig$set) %>% map(~{
  
  set.use = .x
  plot.df <- syngo.sig %>%
    filter(set == set.use) %>%
    arrange(`GSEA p-value`) %>%
    mutate(
      `GO term name` = factor(
        `GO term name`,
        levels = rev(unique(`GO term name`))
      ),
      neglog10p = -log10(`GSEA p-value`)
    )
  
  p <- ggplot(plot.df,
              aes(`GO term name`, neglog10p)) +
    geom_col(fill = "grey70", color = "black") +
    coord_flip() +
    theme_classic(base_size = 12) +
    labs(
      title = set.use,
      x = NULL,
      y = expression(-log[10](italic(P)))
    ) +
    theme(
      plot.title = element_text(hjust = 0.5)
    )
  
 return(p)
})


pdf('result/fig5/N3_DEG/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_DEG_synGOterm.pdf', width = 6, height = 5)
unique(syngo.sig$set) %>% map(~{
  
  set.use = .x
  plot.df <- syngo.sig %>%
    filter(set == set.use) %>%
    arrange(`GSEA p-value`) %>%
    mutate(
      `GO term name` = factor(
        `GO term name`,
        levels = rev(unique(`GO term name`))
      ),
      neglog10p = -log10(`GSEA p-value`)
    )
  
ggplot(plot.df,
              aes(`GO term name`, neglog10p)) +
    geom_col(fill = "grey70", color = "black") +
    coord_flip() +
    theme_classic(base_size = 12) +
    labs(
      title = set.use,
      x = NULL,
      y = expression(-log[10](italic(P)))
    ) +
    theme(
      plot.title = element_text(hjust = 0.5)
    )
  
 
})
dev.off()
