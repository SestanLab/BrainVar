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

## -----------------------------
## 0. Paths
## -----------------------------
count_file <- "../BrainVar2-RNA/data/bulkRNAseq_human_cellculture/results/05_count_matrix/count_matrix.csv"
meta_file  <- "../BrainVar2-RNA/data/bulkRNAseq_human_cellculture/results/05_count_matrix/sample_metadata.csv"
gtf_file   <- "../reference/Human/GRCh38.p14/gencode.v49.primary_assembly.annotation.gtf"

outdir <- "result/bulkRNAseq_human_cellculture/N1_explore/"
dir.create(outdir, showWarnings = FALSE)

## -----------------------------
## 1. Load count matrix and metadata
## -----------------------------
count.df <- read.csv(count_file, check.names = FALSE)
meta.df  <- read.csv(meta_file, check.names = FALSE)

## sample columns must match sample_id in metadata
sample.cols <- meta.df$sample_id

stopifnot(all(sample.cols %in% colnames(count.df)))

## -----------------------------
## 2. Load GTF and keep selected gene types
## -----------------------------
gtf <- import(gtf_file)

gene.anno <- as.data.frame(gtf) %>%
  filter(type == "gene") %>%
  select(gene_id, gene_name, gene_type) %>%
  distinct()

keep.types <- c("protein_coding", "lncRNA", "antisense")

gene.anno.sel <- gene.anno %>%
  filter(gene_type %in% keep.types) %>%
  mutate(
    gene_id_nover = sub("\\..*$", "", gene_id)
  )

## also remove version from count gene_id
count.df <- count.df %>%
  mutate(
    gene_id_nover = sub("\\..*$", "", gene_id)
  )

count.sub <- count.df %>%
  inner_join(
    gene.anno.sel %>% select(gene_id_nover, gene_type),
    by = "gene_id_nover"
  )

## -----------------------------
## 3. Prepare count matrix
## -----------------------------
count.mat <- count.sub %>%
  select(all_of(sample.cols)) %>%
  as.matrix()

rownames(count.mat) <- make.unique(count.sub$gene_symbol)

mode(count.mat) <- "integer"

meta.df <- meta.df %>%
  mutate(
    condition = factor(condition, levels = c("control", "RA", "T", "RAT")),
    replicate = factor(replicate),
    species = factor(species)
  )

rownames(meta.df) <- meta.df$sample_id

## make sure sample order matches
count.mat <- count.mat[, rownames(meta.df)]

## optional: remove very low-count genes
keep <- rowSums(count.mat >= 5) >= 2
table(keep)
count.mat <- count.mat[keep, ]

## -----------------------------
## 4. Create DESeq2 object
## -----------------------------
dds <- DESeqDataSetFromMatrix(
  countData = count.mat,
  colData = meta.df,
  design = ~ condition
)

dds <- DESeq(dds)


## -----------------------------
## 5. VST transformation
## -----------------------------
vsd <- vst(dds, blind = FALSE)
vsd.mat <- assay(vsd)

## -----------------------------
## 6. PCA plot
## -----------------------------
pca.df <- plotPCA(vsd, intgroup = c("condition", "replicate"), returnData = TRUE, ntop = 2000)
percentVar <- round(100 * attr(pca.df, "percentVar"))

library(ggplot2)

library(ggforce)

p.pca <- ggplot(
  pca.df,
  aes(PC1, PC2, color = condition)
) +
  geom_point(size = 4) +
  
  ggforce::geom_mark_ellipse(
    aes(group = condition, color = condition),
    fill = NA,
    linetype = "dotted",
    linewidth = 1,
    expand = unit(3, "mm"),
    show.legend = FALSE
  ) +
  
  theme_classic(base_size = 14) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.line = element_blank()
  ) +
  
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance"))

p.pca



## -----------------------------
## 7. Sample correlation heatmap
## -----------------------------
sample.cor <- cor(vsd.mat, method = "pearson")

anno.col <- meta.df %>%
  select(condition)

pheatmap(
  sample.cor,
  annotation_col = anno.col,
  annotation_row = anno.col,
  clustering_distance_rows = "correlation",
  clustering_distance_cols = "correlation",
  main = "Sample correlation"
)


library(tidyverse)
library(paletteer)

## mat: numeric matrix/data.frame
## rows = samples/observations, columns = variables
## Example:
## mat <- read.csv("your_data.csv", row.names = 1, check.names = FALSE)


  
## select top 2000 most variable genes
gene.var <- rowVars(vsd.mat)

top2k.genes <- names(sort(gene.var, decreasing = TRUE))[1:1000]

vsd.top2k <- vsd.mat[top2k.genes, ]

## Pearson correlation using top 2k variable genes
cor.mat <- cor(vsd.top2k, method = "pearson")

## Convert to long format
sample.order <- colnames(vsd.top2k)

cor.df <- as.data.frame(cor.mat) %>%
  rownames_to_column("Sample1") %>%
  pivot_longer(
    -Sample1,
    names_to = "Sample2",
    values_to = "Correlation"
  ) %>%
  mutate(
    Sample1 = factor(Sample1, levels = sample.order),
    Sample2 = factor(Sample2, levels = sample.order),
    i = as.numeric(Sample1),
    j = as.numeric(Sample2)
  ) %>%
  filter(i >= j)
 
p.cor <- ggplot(cor.df,
                aes(Sample2, Sample1, fill = Correlation)) +
  geom_tile(color = "white", linewidth = 0.5) +
  coord_fixed() +
  
  scale_fill_paletteer_c(
    "grDevices::YlGnBu",
    direction = -1,
    name = "Pearson\nCorrelation"
  ) +
  
  scale_y_discrete(limits = rev(sample.order)) +
  theme_classic(base_size = 12) +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(hjust = 1),
    axis.line = element_blank(),
    panel.border = element_blank(),
    legend.position = "right"
  )

p.cor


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


library(ggVennDiagram)
library(ggplot2)

## -----------------------------
## Up genes
## -----------------------------
up.list <- list(
  RA_vs_control  = deg.RA  %>% filter(DEG == "up")   %>% pull(gene_symbol),
  T_vs_control   = deg.T   %>% filter(DEG == "up")   %>% pull(gene_symbol),
  RAT_vs_control = deg.RAT %>% filter(DEG == "up")   %>% pull(gene_symbol)
)

p.venn.up <- ggVennDiagram(
  up.list,
  label_alpha = 0,
  edge_lty = "solid",
  edge_size = 0.8
) +
  scale_fill_gradient(low = "white", high = "red") +
  ggtitle("Upregulated genes") +
  theme(plot.title = element_text(hjust = 0.5))

p.venn.up




## -----------------------------
## Down genes
## -----------------------------
down.list <- list(
  RA_vs_control  = deg.RA  %>% filter(DEG == "down") %>% pull(gene_symbol),
  T_vs_control   = deg.T   %>% filter(DEG == "down") %>% pull(gene_symbol),
  RAT_vs_control = deg.RAT %>% filter(DEG == "down") %>% pull(gene_symbol)
)

p.venn.down <- ggVennDiagram(
  down.list,
  label_alpha = 0,
  edge_lty = "solid",
  edge_size = 0.8
) +
  scale_fill_gradient(low = "white", high = "blue") +
  ggtitle("Downregulated genes") +
  theme(plot.title = element_text(hjust = 0.5))

p.venn.down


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

barplot(go.RAT.down, showCategory = 30)



plot_gene_bar <- function(
    gene.ofi,
    dds,
    vsd = NULL,
    expr.type = c("vst", "log2cpm"),
    condition.col = "condition",
    condition.levels = c("control", "RA", "T", "RAT")
) {
  
  expr.type <- match.arg(expr.type)
  
  if (expr.type == "vst") {
    if (is.null(vsd)) {
      vsd <- vst(dds, blind = FALSE)
    }
    expr.mat <- assay(vsd)
    ylab.txt <- "VST expression"
  }
  
  if (expr.type == "log2cpm") {
    expr.mat <- log2(counts(dds, normalized = TRUE) + 1)
    ylab.txt <- "log2(normalized counts + 1)"
  }
  
  gene.use <- rownames(expr.mat)[toupper(rownames(expr.mat)) == toupper(gene.ofi)]
  
  if (length(gene.use) == 0) {
    stop(paste0("Gene not found: ", gene.ofi))
  }
  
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
  
  p <- ggplot(plot.df, aes(x = condition, y = expression)) +
    stat_summary(
      aes(color = condition),
      fun = mean,
      geom = "bar",
      fill = NA,
      linewidth = 1,
      width = 0.7
    ) +
    stat_summary(
      aes(color = condition),
      fun.data = mean_se,
      geom = "errorbar",
      width = 0.18,
      linewidth = 0.8
    ) +
    geom_jitter(
      aes(color = condition),
      width = 0.12,
      size = 3,
      alpha = 0.9,
      show.legend = FALSE
    ) +
    theme_classic(base_size = 14) +
    labs(
      title = gene.use,
      x = NULL,
      y = ylab.txt
    ) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  p <- p +
    stat_compare_means(
      comparisons = list(
        c("control", "RA"),
        c("control", "T"),
        c("control", "RAT")
      ),
      method = "t.test",
      label = "p.format",
      tip.length = 0.01,
      size = 4
    )
  return(p)
}

mk = c('ALDH1A1', 'ALDH1A2', 'ALDH1A3', 'DIO3', 'KLF9', 'Hr', 'RARB', 'RXRG', 'THRA', 'THRB')
mk = c('CBLN2', 'MEIS2', 'EPHA4', 'THBS1', 'THBS2', 'PLXNC1', 'PCDH17')
gp.ls <- mk %>% map(~{
  g = plot_gene_bar(.x, dds, vsd, expr.type = "log2cpm")

  return(g)
})

grid.arrange(grobs = gp.ls, ncol = 5)

library(gridExtra)


saveRDS(dds, file = 'data/bulkRNAseq_human_cellculture/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_deseq_D260701.rds')
