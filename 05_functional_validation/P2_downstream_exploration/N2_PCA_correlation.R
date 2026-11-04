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

pal.condition <- c(
  control = 'lightgray',   # muted salmon
  RA      = "#6BAF00",   # olive green
  T       = "#17B3B6",   # teal
  RAT     = "#E76F6A"    # lavender purple
)


## -----------------------------
## 5. VST transformation
## -----------------------------
vsd <- vst(dds, blind = FALSE)
vsd.mat <- assay(vsd)

## -----------------------------
## 6. PCA plot
## -----------------------------
pca.df <- plotPCA(vsd, intgroup = c("condition", "replicate"), returnData = TRUE, ntop = 3000)
percentVar <- round(100 * attr(pca.df, "percentVar"))

library(ggplot2)

library(ggforce)

p.pca <- ggplot(
  pca.df,
  aes(PC1, PC2, color = condition)
) +
  geom_point(size = 3) +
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
    axis.line = element_blank(), aspect.ratio = 1
  ) +
  ggtitle('top3k genes') +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance"))

p.pca



## select top 2000 most variable genes
gene.var <- rowVars(vsd.mat)

top2k.genes <- names(sort(gene.var, decreasing = TRUE))[1:3000]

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
    legend.position = "right", 
    aspect.ratio = 1
  )

p.cor


pdf('result/bulkRNAseq_human_cellculture/N2_PCA_corr/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_top3kvar_PCA.pdf', 
    width = 5, height = 5)
p.pca
dev.off()


pdf('result/bulkRNAseq_human_cellculture/N2_PCA_corr/Human_primary_tissue_PCD101_hormonetreatment_bulkRNA_top3kvar_pearson_corr_heatmap.pdf', 
    width = 5, height = 5)
p.cor
dev.off()