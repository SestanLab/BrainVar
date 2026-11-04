##################################################
## Project: bvar
## Script purpose: check asd gex data
## Date: 2026-09-25
## Author: Yuting Liu
##################################################



##################################################
## Section: set env
##################################################

setwd("/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2")

library(Seurat)
library(tidyverse)
library(data.table)
library(Matrix)
library(edgeR)
library(ggplot2)
library(ggrepel)


library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(grid)


library(ggpubr)
library(patchwork)


source('../BrainVar2-RNA/script/genemodule/Function_visu_temporalGEX.R')




# load reannotated combined
combined = readRDS('data/ASD/Geschwind_science2022_postnatal_ASD_snRNA_reprocessed_integrated_seurat_D261007.rds')
meta = readRDS('data/ASD/Geschwind_science2022_postnatal_ASD_snRNA_reprocessed_integrated_meta_D261007.rds')
combined = AddMetaData(combined, meta)
combined = subset(combined, subset = celltype_renno != 'Unknown')

combined$celltype_renno = factor(combined$celltype_renno, levels = names(pal.celltype))
combined$Diagnosis = factor(combined$Diagnosis, levels = c('CTL', 'ASD'))

combined.sub = subset(combined, subset = period %in% c( 'P11', 'P10'))


pal.col = rev(as.character(paletteer::paletteer_d("RColorBrewer::RdBu")))
pal.diag = setNames(nm = c('CTL', 'ASD'), object = c( "#0072B2", "#D55E00"))




##################################################
## Section: define genes ofi
##################################################
genes.ofi <- readRDS('data/ASD/ASDgene_RARBTHRBtargetgenes_list_D261015.rds')
genes.ofi = c(genes.ofi, c('RARB', 'THRB'))


##################################################
## Section: visualize fold change cross cell types
##################################################

singlecell_deg <- function(
    object,
    celltype,
    celltype_col = "celltype_renno",
    diagnosis_col = "Diagnosis",
    asd_label = "ASD",
    ctrl_label = "CTL",
    assay = "RNA",
    min_pct = 0.1,
    logfc_threshold = 0
) {
  meta <- object[[]]
  
  required <- c(celltype_col, diagnosis_col)
  if (!all(required %in% colnames(meta))) {
    stop("Missing celltype or diagnosis metadata column.")
  }
  
  # Select the cell type and two diagnoses
  keep <- !is.na(meta[[celltype_col]]) &
    meta[[celltype_col]] == celltype &
    meta[[diagnosis_col]] %in% c(asd_label, ctrl_label)
  
  cells <- rownames(meta)[keep]
  if (!length(cells)) stop("No matching cells.")
  
  sub <- subset(object, cells = cells)
  DefaultAssay(sub) <- assay
  sub <- JoinLayers(sub, assay = assay)
  
  Idents(sub) <- diagnosis_col
  
  group_counts <- table(Idents(sub))
  if (!all(c(asd_label, ctrl_label) %in% names(group_counts))) {
    stop("Both ASD and CTL must be present.")
  }
  
  # Requires normalized RNA data
  markers <- FindMarkers(
    object = sub,
    ident.1 = asd_label,
    ident.2 = ctrl_label,
    assay = assay,
    slot = "data",
    test.use = "wilcox",
    min.pct = min_pct,
    logfc.threshold = logfc_threshold,
    only.pos = FALSE,
    return.thresh = Inf
  )
  
  if (!nrow(markers)) stop("No genes returned.")
  
  # Format for the existing volcano function
  results <- data.frame(
    gene = rownames(markers),
    logFC = markers$avg_log2FC,
    PValue = markers$p_val,
    FDR = p.adjust(markers$p_val, method = "BH"),
    Seurat_p_adj = markers$p_val_adj,
    pct_ASD = markers$pct.1,
    pct_CTL = markers$pct.2,
    row.names = rownames(markers)
  )
  
  results <- results[
    order(results$FDR, results$PValue),
    ,
    drop = FALSE
  ]
  
  list(
    results = results,
    celltype = celltype,
    cell_counts = group_counts
  )
}



celltype.sel = names(pal.celltype)[c(5:8,13, 14, 16:18,22:25, 27:30,32)]




plot_deg_heatmap <- function(
    object,
    genes.ofi,
    celltype.sel,
    fdr_cutoff = 0.05,
    lfc_cutoff = 0.25,
    color_limit = NULL,
    celltype_col = "celltype_renno",
    diagnosis_col = "Diagnosis",
    assay = "RNA",
    min_pct = 0.1
) {
  genes <- unique(as.character(unlist(genes.ofi, use.names = FALSE)))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  
  celltypes <- unique(as.character(celltype.sel))
  
  if (!length(genes) || !length(celltypes)) {
    stop("Supply genes and selected cell types.")
  }
  
  logfc_mat <- matrix(
    NA_real_,
    nrow = length(genes),
    ncol = length(celltypes),
    dimnames = list(genes, celltypes)
  )
  
  fdr_mat <- logfc_mat
  deg_results <- setNames(vector("list", length(celltypes)), celltypes)
  
  for (ct in celltypes) {
    message("Analyzing: ", ct)
    
    res <- singlecell_deg(
      object = object,
      celltype = ct,
      celltype_col = celltype_col,
      diagnosis_col = diagnosis_col,
      assay = assay,
      min_pct = min_pct,
      logfc_threshold = 0
    )
    
    deg_results[[ct]] <- res
    
    idx <- match(genes, res$results$gene)
    
    logfc_mat[, ct] <- res$results$logFC[idx]
    fdr_mat[, ct] <- res$results$FDR[idx]
  }
  
  significant <- !is.na(fdr_mat) &
    !is.na(logfc_mat) &
    fdr_mat <= fdr_cutoff &
    abs(logfc_mat) >= lfc_cutoff
  
  if (is.null(color_limit)) {
    values <- logfc_mat[is.finite(logfc_mat)]
    color_limit <- if (length(values)) max(abs(values)) else 1
    if (color_limit == 0) color_limit <- 1
  }
  
  if (length(color_limit) != 1L ||
      !is.finite(color_limit) || color_limit <= 0) {
    stop("color_limit must be a positive number.")
  }
  
  # RdBu: negative = red; positive = blue
  col_fun <- circlize::colorRamp2(
    seq(-color_limit, color_limit, length.out = 11),
    RColorBrewer::brewer.pal(n = 11, name = "RdBu")
  )
  
  ht <- ComplexHeatmap::Heatmap(
    logfc_mat,
    name = "log2FC",
    col = col_fun,
    na_col = "grey90",
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_names_side = "left",
    row_names_gp = grid::gpar(fontsize = 9),
    column_names_gp = grid::gpar(fontsize = 10),
    column_names_rot = 45,
    column_title = "ASD vs CTL",
    rect_gp = grid::gpar(col = "white", lwd = 0.5),
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (significant[i, j]) {
        grid::grid.text(
          "*", x, y,
          gp = grid::gpar(fontsize = 12, col = "black")
        )
      }
    },
    heatmap_legend_param = list(
      title = "log2FC\nASD / CTL"
    )
  )
  
  list(
    heatmap = ht,
    logFC = logfc_mat,
    FDR = fdr_mat,
    significant = significant,
    deg_results = deg_results
  )
}

res <- plot_deg_heatmap(
  object = combined.sub,
  genes.ofi = genes.ofi,
  celltype.sel = celltype.sel,
  fdr_cutoff = 0.05,
  lfc_cutoff = 0.25,
  color_limit = 1
)

ComplexHeatmap::draw(res$heatmap)



## re adjust the heatmap
# Extract matrices; preserve selected cell-type order
logfc_mat <- res$logFC[, celltype.sel, drop = FALSE]
fdr_mat <- res$FDR[
  rownames(logfc_mat),
  colnames(logfc_mat),
  drop = FALSE
]

# Order genes by mean log2FC: upregulated → downregulated
mean_logFC <- rowMeans(logfc_mat, na.rm = TRUE)

gene_order <- order(
  mean_logFC,
  decreasing = F,
  na.last = TRUE
)

logfc_mat <- logfc_mat[gene_order, , drop = FALSE]
fdr_mat <- fdr_mat[gene_order, , drop = FALSE]

# DEG criteria
fdr_cutoff <- 0.05
lfc_cutoff <- 0.25

significant <- !is.na(fdr_mat) &
  !is.na(logfc_mat) &
  fdr_mat <= fdr_cutoff &
  abs(logfc_mat) >= lfc_cutoff

# Symmetric color scale centered at zero
color_limit <- 1

col_fun <- circlize::colorRamp2(
  seq(-color_limit, color_limit, length.out = 11),
  rev(RColorBrewer::brewer.pal(11, "RdBu"))
)

column_anno <- ComplexHeatmap::HeatmapAnnotation(
  Celltype = colnames(logfc_mat),
  col = list(Celltype = pal.celltype),
  show_annotation_name = FALSE,
  show_legend = FALSE,
  simple_anno_size = grid::unit(3, "mm")
)


ht <- ComplexHeatmap::Heatmap(
  logfc_mat,
  name = "log2FC",
  col = col_fun,
  na_col = "grey90",
  top_annotation = column_anno,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_side = "left",
  row_names_gp = grid::gpar(fontsize = 9),
  column_names_gp = grid::gpar(fontsize = 10),
  column_names_rot = 45,
  column_title = "ASD vs CTL",
  rect_gp = grid::gpar(col = "white", lwd = 0.5),
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (isTRUE(significant[i, j])) {
      grid::grid.text(
        expression(phantom(0) * "*" * phantom(0)),
        x = x,
        y = y - height * 0.18,
        just = "centre",
        gp = grid::gpar(fontsize = 12, col = "black")
      )
    }
  },
  heatmap_legend_param = list(
    title = "log2FC\nASD / CTL"
  )
)

pdf('result/ASD/N11_evaluate_ASD_gex_with_Bvar_dynamics/ASDriskgenes_RATHtarget_in_P10P11ASD_foldchange_heatmap.pdf', width = 5, height = 8)
ComplexHeatmap::draw(ht)
dev.off()




