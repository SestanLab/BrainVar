#!/usr/bin/env Rscript

##################################################
## Project: BrainVar2
## Script: temporal_deg_mfuzz_clustering_simple.R
## Purpose: Cluster temporal DEGs across lineages with Mfuzz
## Date: 2025-03-14
## Author: Yuting Liu
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")


set.seed(1)

suppressPackageStartupMessages({
  library(Seurat)
  library(Biobase)   # ExpressionSet
  library(Mfuzz)
  library(tidyverse)
})

`%ni%` <- Negate(`%in%`)

## ----------------------------- Paths & params ----------------------------- ##
ROOT_DIR <- "/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2"

CELLTYPES <- c(
  "L23IT","L4IT","L5IT","L6IT","L56NP","L6CT","L6b",
  "Pvalb","Sst","Lamp5","Vip","OPC","Astrocyte","Micro"
)

EXCLUDE_LIBS <- c(
  "00374N","00389N","H515DFCm1","H515DFCm2","H463DFCm","H511DFCm",
  "H817DFCm1","H470DFCm","H619DFCm","H332DFCm","H594DFCm"
)

PBULK_RDS_TPL <- file.path(ROOT_DIR, "data/genemodule/lineage-seurat/%s_allperiods_pseudobulk_library_seurat_D250308.rds")
DEG_RDS_TPL   <- file.path(ROOT_DIR, "data/genemodule/tradseq_modeling/%s_allperiods_tradseq_fitgam_byperiod_associatedtest.rds")

OUT_DIR <- file.path(ROOT_DIR, "data/genemodule/mfuzz_clustering")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

PERIODS_WITH_ASTRO    <- paste0("g", 4:15)   # Astro lacks g3
PERIODS_WITHOUT_ASTRO <- paste0("g", 3:15)


## ----------------------------- Load pseudobulk & DEGs ----------------------------- ##
message("Loading pseudobulk per lineage...")
pbulk_list <- list()
for (ct in CELLTYPES) {
  p <- sprintf(PBULK_RDS_TPL, ct)
  if (!file.exists(p)) stop("Missing pseudobulk: ", p)
  obj <- readRDS(p)
  obj <- subset(obj, subset = library %ni% EXCLUDE_LIBS)
  agg <- AggregateExpression(obj, group.by = "period", return.seurat = TRUE)
  agg <- NormalizeData(agg, verbose = FALSE)
  mat <- as.matrix(GetAssayData(agg, assay = "RNA", slot = "data"))
  pbulk_list[[ct]] <- mat
}

message("Loading DEG lists...")
deg_list <- list()
for (ct in CELLTYPES) {
  p <- sprintf(DEG_RDS_TPL, ct)
  if (!file.exists(p)) stop("Missing DEG table: ", p)
  res <- readRDS(p)
  deg <- rownames(res)[which(res$p.adjust < 0.05 & res$meanLogFC > 0.25)]
  deg_list[[ct]] <- deg
}

## ----------------------------- Build union matrix helper (inline) ----------------------------- ##
# Build a single union count matrix across selected celltypes and periods.
# Rows are "Celltype_Gene", cols are periods (gK). Missing values become NA (Mfuzz can filter).
build_union_matrix <- function(keep_celltypes, periods_keep) {
  pieces <- list()
  for (ct in keep_celltypes) {
    mat <- pbulk_list[[ct]]
    if (is.null(mat)) next
    periods <- intersect(colnames(mat), periods_keep)
    if (length(periods) == 0) next
    genes <- intersect(rownames(mat), deg_list[[ct]])
    if (length(genes) == 0) next
    sub <- mat[genes, periods, drop = FALSE]
    rownames(sub) <- paste0(ct, "_", rownames(sub))
    pieces[[ct]] <- sub
  }
  if (length(pieces) == 0) stop("No data pieces after filtering.")
  
  # Merge by rows (genes) with full join across columns (periods)
  df.ls <- lapply(pieces, as.data.frame) 
  count_matrix <- as.matrix(bind_rows(df.ls))
  count_matrix <- count_matrix[, periods_keep]
  return(count_matrix)
}

## ----------------------------- Prepare matrices ----------------------------- ##
message("Preparing matrix (without Astrocyte; g3..g15)...")
ct_wo_astro <- setdiff(CELLTYPES, "Astrocyte")
mat_wo <- build_union_matrix(ct_wo_astro, PERIODS_WITHOUT_ASTRO)

message("Preparing matrix (with Astrocyte; g4..g15)...")
mat_w  <- build_union_matrix(CELLTYPES, PERIODS_WITH_ASTRO)

## ----------------------------- ExpressionSets & standardization ----------------------------- ##
prep_eset <- function(m) {
  eset <- ExpressionSet(assayData = m)
  eset <- filter.NA(eset)
  standardise(eset)
}

message("Standardizing...")
eset_wo <- prep_eset(mat_wo)
eset_w  <- prep_eset(mat_w)

message("Estimating fuzzifier m (on woAstro set)...")
m_opt <- mestimate(eset_wo)
message(sprintf("m = %.3f", m_opt))

## ----------------------------- Clustering & saving ----------------------------- ##
do_mfuzz <- function(eset, with_astro = FALSE, split_celltypes) {
  for (cnum in C_RANGE) {
    message(sprintf("Running Mfuzz: c=%d, with_astro=%s", cnum, with_astro))
    
    set.seed(1)
    clus <- mfuzz(eset, c = cnum, m = m_opt)
    clusters <- apply(clus$membership, 1, which.max)  # hard assignment 1..cnum
    
    # Split per celltype into lists M1..Mk of gene IDs (without prefix)
    out <- list()
    for (ct in split_celltypes) {
      idx  <- grepl(paste0("^", ct, "_"), names(clusters))
      if (!any(idx)) { out[[ct]] <- list(); next }
      clct <- clusters[idx]
      names(clct) <- sub(paste0("^", ct, "_"), "", names(clct))
      split_list <- split(names(clct), f = clct)
      names(split_list) <- paste0("M", names(split_list))
      out[[ct]] <- split_list
    }
    
    tag <- if (with_astro) "wAstrocyte" else "woAstrocyte"
    fout <- file.path(OUT_DIR, sprintf("TemporalDEG_mfuzzclustering_geneassignment_%s_cluster%d.rds", tag, cnum))
    saveRDS(out, fout)
    message("Saved: ", fout)
  }
}



C_RANGE <- 11:15
message("Clustering without Astrocyte...")
do_mfuzz(eset_wo, with_astro = FALSE, split_celltypes = ct_wo_astro)


C_RANGE <- 15
message("Clustering with Astrocyte...")
do_mfuzz(eset_w, with_astro = TRUE, split_celltypes = CELLTYPES)

message("Done.")




## Section: alignment current clusters and previsou clusters without astrocyte
##################################################
cluster.ls <- readRDS('data/genemodule/mfuzz_clustering/TemporalDEG_mfuzzclustering_geneassignment_woAstrocyte_cluster6.rds')
cluster.ls2 <- readRDS('data/genemodule/mfuzz_clustering/TemporalDEG_mfuzzclustering_geneassignment_woAstrocyte_cluster10.rds')

deg.w <- cluster.ls$L23IT
deg.wo <- cluster.ls2$L23IT


# Load necessary libraries
library(ggplot2)
library(reshape2)



# Function to compute Jaccard similarity
jaccard_index <- function(set1, set2) {
  #length(intersect(set1, set2)) / length(union(set1, set2))
  length(intersect(set1, set2)) / length(set2)
}

# Compute confusion matrix of overlap
overlap_matrix <- matrix(0, nrow = length(deg.w), ncol = length(deg.wo),
                         dimnames = list(names(deg.w), names(deg.wo)))

for (i in names(deg.w)) {
  for (j in names(deg.wo)) {
    overlap_matrix[i, j] <- jaccard_index(deg.w[[i]], deg.wo[[j]])
  }
}

# Convert matrix to long format for ggplot
overlap_df <- melt(overlap_matrix)

# Plot heatmap using ggplot2
ggplot(overlap_df, aes(Var1, Var2, fill = value)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "white", high = "red") +
  labs(title = "Confusion Matrix Heatmap: Gene Set Overlap",
       x = "deg.w", y = "deg.wo", fill = "Jaccard Index") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


# quick check
source('../BrainVar2-RNA/script/genemodule/Function_visu_temporalGEX.R')


gp.ls1 <- cluster.ls2$L23IT %>% imap(~{
  g1 <- temporalGEX_donorcelltype(.x,  , gn.name = paste0('wo ', .y), sel.lineage = 'L2/3 IT')
  return(g1)
})

gp.ls2 <- cluster.ls$L23IT %>% imap(~{
  g1 <- temporalGEX_donorcelltype(.x,  , gn.name = paste0('w ', .y), sel.lineage = 'L2/3 IT')
  return(g1)
})


grid.arrange(grobs = append(gp.ls1, gp.ls2), ncol = 10) 


# alignment astrocyte cl with previous cl 
vec.ls <- cluster.ls$Astrocyte
vec.ls2 <- list('M1' = vec.ls[['M13']], 'M2' = unique(unlist(vec.ls[c('M1')])), 'M3' = unique(unlist(vec.ls[c('M4', 'M9')])),
                'M4' = unique(unlist(vec.ls[c('M15', 'M14')])), 'M5' = unique(unlist(vec.ls[c('M2', 'M6')])), 
                'M6' = unique(unlist(vec.ls[c('M11', 'M7')])),
                'M7' = unique(unlist(vec.ls[c('M5', 'M8')])), 'M8' = vec.ls[['M3']], 
                'M9' = unique(unlist(vec.ls[c('M10')])), 'M10' = vec.ls[['M12']])



cluster.ls2$Astrocyte = vec.ls2

gp.ls3 <- cluster.ls2$Astrocyte %>% imap(~{
  g1 <- temporalGEX_donorcelltype(.x,  , gn.name = paste0('w ', .y), sel.lineage = 'Astrocyte')
  return(g1)
})

grid.arrange(grobs = append(gp.ls1, gp.ls3), ncol = 6) 


saveRDS(cluster.ls2, file = 'data/genemodule/mfuzz_clustering/TemporalDEG_mfuzzclustering_geneassignment_combined_cluster10.rds')























