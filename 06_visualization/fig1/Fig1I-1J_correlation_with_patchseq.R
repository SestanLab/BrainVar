##################################################
## Project: bvar
## Script purpose: test corr btw trends and electrophsiologicla maturation
## Date: 2026-06-09
## Author: Yuting Liu
##################################################


##################################################
## Section: set env
##################################################
setwd("/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2")


library(tidyverse)
library(openxlsx)



##################################################
## Section: load data
##################################################
# hubs module assignment
celltype.sel = 'L23IT'
hub.df <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')
hub.df <- hub.df[[celltype.sel]]
hub.ls <- split(hub.df$gene_name, hub.df$module)


# patch seq data
df.phy = read.xlsx('../Publicdata/GSE235493_macaque_PFC_patchseq/mmc8.xlsx', sheet = 1, startRow = 2)
df.gex = read.xlsx('../Publicdata/GSE235493_macaque_PFC_patchseq/mmc8.xlsx', sheet = 2, startRow = 2)


##################################################
## Section: calculate cor
##################################################
library(dplyr)
library(tidyr)
library(purrr)

## -----------------------------
## 1. Clean gene expression table
## -----------------------------
# df.gex format:
# row 1 contains cell IDs
# col 1 contains gene names
# remaining values are LogNormalize expression

cell.ids <- as.character(unlist(df.gex[1, -1]))
gene.ids <- as.character(df.gex[-1, 1])

expr.mat <- df.gex[-1, -1]
expr.mat <- as.data.frame(expr.mat)

colnames(expr.mat) <- cell.ids
rownames(expr.mat) <- gene.ids

expr.mat[] <- lapply(expr.mat, function(x) as.numeric(as.character(x)))

## -----------------------------
## 2. Prepare patch metadata
## -----------------------------
phy.use <- df.phy %>%
  filter(
    Acute.or.Cultured == "Acute",
    Major.class.prediction == "ExN",
    grepl("IT", Subclass.prediction)
  ) %>%
  select(
    Cell.ID = ID,
    Cm, Rin, RMP, INa
  )

# keep cells shared by expression and patch data
common.cells <- intersect(colnames(expr.mat), phy.use$Cell.ID)

expr.use <- expr.mat[, common.cells, drop = FALSE]

phy.use <- phy.use %>%
  filter(Cell.ID %in% common.cells) %>%
  arrange(match(Cell.ID, common.cells))

expr.use <- expr.use[, phy.use$Cell.ID, drop = FALSE]

## check
stopifnot(all(colnames(expr.use) == phy.use$Cell.ID))

## -----------------------------
## 3. Kendall correlation
## -----------------------------
features <- c("Cm", "Rin", "RMP", "INa")

cor_one_feature <- function(feature) {
  
  y <- as.numeric(phy.use[[feature]])
  
  res <- map_dfr(rownames(expr.use), function(gene) {
    
    x <- as.numeric(expr.use[gene, ])
    
    keep <- is.finite(x) & is.finite(y)
    
    if (sum(keep) < 5 || length(unique(x[keep])) < 2 || length(unique(y[keep])) < 2) {
      return(data.frame(
        Gene = gene,
        Feature = feature,
        n = sum(keep),
        tau = NA_real_,
        p.value = NA_real_
      ))
    }
    
    ct <- suppressWarnings(
      cor.test(
        x[keep],
        y[keep],
        method = "kendall",
        exact = FALSE
      )
    )
    
    data.frame(
      Gene = gene,
      Feature = feature,
      n = sum(keep),
      tau = unname(ct$estimate),
      p.value = ct$p.value
    )
  })
  
  res %>%
    mutate(
      p.adj = p.adjust(p.value, method = "bonferroni"),
      abs.tau = abs(tau),
      significant = p.adj < 0.05
    ) %>%
    arrange(p.adj, desc(abs.tau))
}

cor.res <- map_dfr(features, cor_one_feature)


# significant genes only
cor.sig <- cor.res %>%
  filter(significant) %>%
  arrange(Feature, p.adj, desc(abs.tau))


##################################################
## Section: check trends
##################################################
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

## hub.ls has T1-T10, keep T1-T5
trend.genes <- hub.ls[paste0("T", 1:5)]

## make long table: Gene | Trend
trend.df <- stack(trend.genes) %>%
  as.data.frame() %>%
  rename(Gene = values, Trend = ind) %>%
  mutate(Trend = factor(Trend, levels = paste0("T", 1:5)))

## cor.res from previous script:
## Gene, Feature, tau, p.value, p.adj, abs.tau

plot.df <- cor.res %>%
  filter(Feature %in% c("Cm", "Rin", "RMP", "INa")) %>%
  inner_join(trend.df, by = "Gene") %>%
  mutate(
    Feature = factor(Feature, levels = c("Cm", "Rin", "RMP", "INa"))
  )

trend.cols <- c(
  T1 = "#4C78A8",  # blue
  T2 = "#8FD3E8",  # light blue
  T3 = "#C8CBD4",  # gray
  T4 = "#7BC96F",  # light green
  T5 = "#3D8B45"   # dark green
)

## boxplot for one electrophysiology feature
plot_one_feature <- function(feat) {
  
  ggplot(
    plot.df %>% filter(Feature == feat),
    aes(x = Trend, y = tau)
  ) +
    
    geom_boxplot(
      aes(color = Trend),
      fill = NA,              # transparent box
      linewidth = 1.2,
      outlier.shape = NA,
      width = 0.65
    ) +
    
    geom_jitter(
      aes(color = Trend),
      width = 0.15,
      size = 2,
      alpha = 0.6
    ) +
    
    geom_hline(
      yintercept = 0,
      linetype = "dashed"
    ) +
    
    scale_color_manual(values = trend.cols) +
    
    theme_classic(base_size = 16) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold", hjust = 0),
      axis.title.x = element_text(face = "bold"),
      axis.title.y = element_text(face = "bold")
    ) +
    
    labs(
      title = feat,
      x = "Trend gene set",
      y = "Kendall \u03c4"
    )
}

p.cm  <- plot_one_feature("Cm")
p.rin <- plot_one_feature("Rin")
p.rmp <- plot_one_feature("RMP")
p.ina <- plot_one_feature("INa")

pdf("result/fig1/N12_correlation_with_patchseq/trend_gene_sets_patch_correlation_boxplot.pdf", width = 10, height = 8)
(p.cm | p.rin) / (p.rmp | p.ina)
dev.off()




##################################################
## Section: case genes
##################################################
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

## genes to show
genes.sel = c('CAMK2A', 'SYT17', 'MICAL2', 'LRRTM4', 'THRB', 'CBLN2')

## expression matrix from df.gex
cell.ids <- as.character(unlist(df.gex[1, -1]))
gene.ids <- as.character(df.gex[-1, 1])

expr.mat <- df.gex[-1, -1]
expr.mat <- as.data.frame(expr.mat)
colnames(expr.mat) <- cell.ids
rownames(expr.mat) <- gene.ids
expr.mat[] <- lapply(expr.mat, function(x) as.numeric(as.character(x)))

## metadata: L2-3 IT only
phy.use <- df.phy %>%
  filter(Subclass.prediction == "ExN L2-3 IT") %>%
  mutate(
    Cm = as.numeric(Cm),
    INa = as.numeric(INa),
    Age.PCD = as.numeric(`Age(PCD)`)
  ) %>%
  select(Cell.ID = ID, Subclass.prediction, Age.PCD, Cm, INa)

## long expression table
expr.long <- expr.mat[intersect(genes.sel, rownames(expr.mat)), , drop = FALSE] %>%
  as.data.frame() %>%
  tibble::rownames_to_column("Gene") %>%
  pivot_longer(
    cols = -Gene,
    names_to = "Cell.ID",
    values_to = "Expression"
  )

plot.df <- phy.use %>%
  inner_join(expr.long, by = "Cell.ID")

## plot function
plot_gene_patch <- function(gene, feature = c("Cm", "INa")) {
  
  feature <- match.arg(feature)
  
  ylab <- ifelse(feature == "Cm", expression(C[m]~"(pF)"), expression(I[Na]))
  
  ggplot(
    plot.df %>% filter(Gene == gene),
    aes(
      x = Subclass.prediction,
      y = .data[[feature]]
    )
  ) +
    geom_boxplot(
      fill = "white",
      color = "grey60",
      outlier.shape = NA,
      width = 0.45
    ) +
    geom_jitter(
      aes(
        color = Expression,
        #size = Age.PCD
      ),
      width = 0.18,
      alpha = 0.9
    ) +
   # scale_color_gradient(
  #    low = "#3046C7",
  #    high = "#FFD66B",
  #    name = gene
  #  ) +
    scale_color_gradientn(
      colours = rev(paletteer::paletteer_c(
        "grDevices::YlGnBu",
        30
      )),
      name = gene
    )+
    scale_size_continuous(name = "Age (PCD)") +
    theme_classic(base_size = 14) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "right",
      aspect.ratio = 1/0.45
    ) +
    labs(
      title = paste0(gene, " in L2-3 IT"),
      x = "Cell subclass",
      y = ylab
    )
}


## for multiple genes

pdf("result/fig1/N12_correlation_with_patchseq/L23IT_gene_expression_Cm_correlation_T4T5_v2.pdf", width = 3, height = 3.8)
for (g in genes.sel) {
  print(plot_gene_patch(g, "Cm") )
}
dev.off()



##################################################
## Section: check top ranking genes
##################################################
df.rank = cor.res %>%
  filter(Feature %in% c("Cm", "Rin", "RMP", "INa")) %>%
  inner_join(trend.df, by = "Gene") %>%
  mutate(
    Feature = factor(Feature, levels = c("Cm", "Rin", "RMP", "INa"))
  )

library(dplyr)
library(ggplot2)
library(patchwork)

trend.cols <- c(
  T1 = "#4C78A8",
  T2 = "#8FD3E8",
  T3 = "#C8CBD4",
  T4 = "#7BC96F",
  T5 = "#3D8B45"
)

plot_top_tau <- function(df.rank, feature = "Cm", top.n = 10) {
  
  if (feature == "Cm") {
    
    ## top positive correlations
    plot.df <- df.rank %>%
      filter(Feature == "Cm",
             tau > 0,
             Trend %in% paste0("T",1:5)) %>%
      arrange(desc(tau)) %>%
      slice_head(n = top.n)
    
  } else if (feature == "INa") {
    
    ## top negative correlations
    plot.df <- df.rank %>%
      filter(Feature == "INa",
             tau < 0,
             Trend %in% paste0("T",1:5)) %>%
      arrange(tau) %>%   # most negative first
      slice_head(n = top.n)
    
  }
  
  plot.df <- plot.df %>%
    mutate(
      Gene = factor(Gene, levels = rev(Gene)),
      Trend = factor(Trend, levels = paste0("T",1:5))
    )
  
  xmax <- max(abs(plot.df$tau)) * 1.3
  
  ggplot(plot.df,
         aes(x = tau, y = Gene, fill = Trend)) +
    
    geom_col(width = 0.75) +
    
    geom_text(
      aes(
        x = ifelse(feature == "Cm",
                   tau + 0.02*xmax,
                   tau - 0.02*xmax),
        label = Gene
      ),
      hjust = ifelse(feature == "Cm", 0, 1),
      size = 4
    ) +
    
    scale_fill_manual(values = trend.cols) +
    
    theme_classic(base_size = 14) +
    
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      plot.margin = margin(5.5, 80, 5.5, 80)
    ) +
    
    labs(
      title = feature,
      x = "Kendall tau",
      y = NULL
    )
}

plot_top_ina <- function(df.rank, top.n = 10){
  
  plot.df <- df.rank %>%
    filter(
      Feature == "INa",
      tau < 0,
      Trend %in% paste0("T",1:5)
    ) %>%
    arrange(tau) %>%
    slice_head(n = top.n) %>%
    mutate(
      tau.plot = -tau,
      Gene = factor(Gene, levels = rev(Gene))
    )
  
  ggplot(plot.df,
         aes(x = tau.plot,
             y = Gene,
             fill = Trend)) +
    geom_col(width = 0.75) +
    geom_text(
      aes(label = Gene),
      hjust = -0.1
    ) +
    scale_fill_manual(values = trend.cols) +
    
    theme_classic(base_size = 14) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      plot.margin = margin(5.5, 80, 5.5, 5.5)
    ) +
    labs(
      title = expression(-tau ~ "with" ~ I[Na]),
      x = expression(-Kendall~tau),
      y = NULL
    )
}
p.cm  <- plot_top_tau(df.rank, "Cm", top.n = 15)
p.ina <- plot_top_ina(df.rank,  top.n = 15)


pdf("result/fig1/N12_correlation_with_patchseq/L23IT_top10_gene_tau_Cm_INa_barplot.pdf", width = 6, height = 6)
p.cm 
p.ina
dev.off()
