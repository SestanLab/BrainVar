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
pal.col = rev(as.character(paletteer::paletteer_d("RColorBrewer::RdBu")))
pal.diag = setNames(nm = c('CTL', 'ASD'), object = c( "#0072B2", "#D55E00"))


combined.sub = subset(combined, subset = period %in% c( 'P11', 'P10'))


##################################################
## Section: define genes ofi
##################################################
get_grn <- function(period) {
  fread(paste0("../BrainVar2-ATAC/data/scenicplus/res_peakbyperiod/", period, "/outs/scplus_pipeline/Snakemake/eRegulon_direct.tsv")) %>%
    filter(str_detect(eRegulon_name, "\\+/\\+")) %>%
    dplyr::select(Gene, TF, eRegulon_name, importance_TF2G, regulation, rho_TF2G) %>%
    distinct()
}


grn.df.ls <- paste0('P', 10) %>% map(~{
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
  dplyr::filter(
    TF %in% tf.sel,
    !is.na(Gene),
    is.finite(importance_TF2G)
  ) %>%
  dplyr::select(
    Gene,
    TF,
    eRegulon_name,
    importance_TF2G,
    regulation,
    rho_TF2G
  ) %>%
  dplyr::arrange(
    TF,
    dplyr::desc(importance_TF2G),
    Gene,
    eRegulon_name
  ) %>%
  dplyr::distinct(TF, Gene, .keep_all = TRUE) %>%
  dplyr::group_by(TF) %>%
  dplyr::slice_head(n = 100) %>%
  dplyr::ungroup()


genes.ofi <- unique(c(
  "RARB", "THRB",
  "EEF1A2", "CTCF", "BRSK2", "ASXL3", "FBXW7",
  "FOXP1", "FOXP2", "GABBR2", "GABRB3", "GRIN1",
  "GSF1", "KCNB1", "NBEA", "MAP1B", "PCLO", "NR3C2",
  "PLXNA1", "PTPRT", "PPP2R5D", "SCN2A", "RORB",
  "SHANK3", "TLE3", "SYNGAP1", "ZMYND8",
  "AHDC1", "BCL11A", "CACNA1A", "CAMK2A", "CELF4",
  "DEAF1", "DNM1", "DSCAM", "GABRA4", "EXT1", "GRIN2A",
  "KCNMA1", "GRIN2B", "LMTK3", "KCNQ2", "MYT1L",
  "MEF2C", "NRXN1", "NR2F1", "NRXN3", "NSD2",
  "PTPRS", "SCN8A", "SETBP1", "SHANK2", "SMARCA2",
  "STXBP1", "YWHAG", "ZBTB7A",
  "TRIO", "QRICH1", "KCNA2", "GSK3B", "FOXG1",
  "SLIT2"
))

#combined = AddModuleScore(combined, features = list(unique(tf.targets$Gene)), name = 'RATHregulons')
#combined = AddModuleScore(combined, features = list(genes.ofi), name = 'RATHriskgenes')



##################################################
## Section: volcano plot, per cell type, highlight genes ofi
##################################################
pseudobulk_deg <- function(
    object,
    celltype,
    celltype_col = "celltype_renno",
    donor_col = "individualID",
    diagnosis_col = "Diagnosis",
    ctrl_label = "CTL",
    asd_label = "ASD",
    assay = "RNA",
    min_cells = 20,
    covariates = character()
) {
  meta <- object[[]]
  required <- c(celltype_col, donor_col, diagnosis_col, covariates)
  
  if (!all(required %in% colnames(meta))) {
    stop("Missing metadata: ",
         paste(setdiff(required, colnames(meta)), collapse = ", "))
  }
  
  # Select cells from the requested cell type
  keep <- !is.na(meta[[celltype_col]]) &
    meta[[celltype_col]] == celltype &
    !is.na(meta[[donor_col]]) &
    meta[[diagnosis_col]] %in% c(ctrl_label, asd_label)
  
  cells <- rownames(meta)[keep]
  
  if (!length(cells)) stop("No matching cells.")
  
  sub <- subset(object, cells = cells)
  sub <- JoinLayers(sub, assay = assay)
  counts <- LayerData(sub, assay = assay, layer = "counts")
  meta <- sub[[]][colnames(counts), , drop = FALSE]
  
  # Require sufficient cells per donor in this cell type
  donor_n <- table(as.character(meta[[donor_col]]))
  donors <- names(donor_n)[donor_n >= min_cells]
  
  if (!length(donors)) stop("No donors meet min_cells.")
  
  cells <- rownames(meta)[as.character(meta[[donor_col]]) %in% donors]
  meta <- meta[cells, , drop = FALSE]
  counts <- counts[, cells, drop = FALSE]
  
  # Verify diagnosis and covariates are consistent within each donor
  sample_columns <- c(diagnosis_col, covariates)
  
  for (v in sample_columns) {
    consistent <- vapply(donors, function(d) {
      x <- meta[as.character(meta[[donor_col]]) == d, v]
      !anyNA(x) && length(unique(x)) == 1L
    }, logical(1))
    
    if (!all(consistent)) {
      stop("Missing or inconsistent donor metadata in: ", v)
    }
  }
  
  first_cell <- match(donors, as.character(meta[[donor_col]]))
  samples <- meta[first_cell, sample_columns, drop = FALSE]
  rownames(samples) <- donors
  
  samples$donor <- donors
  samples$n_cells <- as.integer(donor_n[donors])
  samples$group <- factor(
    ifelse(samples[[diagnosis_col]] == asd_label, "ASD", "CTL"),
    levels = c("CTL", "ASD")
  )
  
  if (any(table(samples$group) < 2)) {
    stop("At least two retained donors per diagnosis are required.")
  }
  
  # Sum raw counts by donor using a sparse membership matrix
  membership <- Matrix::sparseMatrix(
    i = seq_len(nrow(meta)),
    j = match(as.character(meta[[donor_col]]), donors),
    x = 1,
    dims = c(nrow(meta), length(donors)),
    dimnames = list(rownames(meta), donors)
  )
  
  pb_counts <- as.matrix(counts %*% membership)
  
  if (any(colSums(pb_counts) == 0)) {
    stop("A donor has zero total counts.")
  }
  
  # Convert character covariates to factors
  for (v in covariates) {
    if (is.character(samples[[v]])) {
      samples[[v]] <- factor(samples[[v]])
    }
  }
  
  # Model: covariates + diagnosis
  design <- model.matrix(
    reformulate(c(covariates, "group")),
    data = samples
  )
  
  if (qr(design)$rank < ncol(design)) {
    stop("Design is confounded or contains redundant covariates.")
  }
  
  if (nrow(design) <= ncol(design)) {
    stop("Insufficient residual degrees of freedom.")
  }
  
  y <- edgeR::DGEList(counts = pb_counts, samples = samples)
  
  expressed <- edgeR::filterByExpr(y, design = design)
  if (!any(expressed)) stop("No genes pass expression filtering.")
  
  y <- y[expressed, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y, method = "TMM")
  y <- edgeR::estimateDisp(y, design, robust = TRUE)
  
  fit <- edgeR::glmQLFit(y, design, robust = TRUE)
  test <- edgeR::glmQLFTest(fit, coef = "groupASD")
  
  results <- edgeR::topTags(test, n = Inf)$table
  results$gene <- rownames(results)
  results <- results[, c("gene", setdiff(colnames(results), "gene"))]
  
  message(
    celltype, ": ",
    sum(samples$group == "ASD"), " ASD donors; ",
    sum(samples$group == "CTL"), " CTL donors"
  )
  
  list(
    results = results,
    samples = samples,
    pseudobulk_counts = pb_counts,
    dge = y,
    design = design,
    celltype = celltype
  )
}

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


## raster the background points
plot_pseudobulk_volcano <- function(
    deg,
    gene_set,
    gene_set_name = "Gene set",
    fdr_cutoff = 0.05,
    lfc_cutoff = 0.25,
    label_n = 20,
    label_only_deg = TRUE,
    colors = c(
      Up = "#E64B35",
      Down = "#4DBBD5",
      Other = "#E7B800"
    ),
    background_size = 0.8,
    highlight_size = 1.8,
    raster_dpi = 300,
    x_limits = NULL,
    y_limits = NULL
) {
  df <- deg$results
  gene_set <- unique(as.character(unlist(gene_set, use.names = FALSE)))
  
  df$neglogFDR <- -log10(
    pmax(df$FDR, .Machine$double.xmin)
  )
  
  df$in_set <- df$gene %in% gene_set
  
  df$status <- "Other"
  
  valid <- is.finite(df$FDR) & is.finite(df$logFC)
  
  df$status[
    valid &
      df$FDR <= fdr_cutoff &
      df$logFC > 0 &
      df$logFC >= lfc_cutoff
  ] <- "Up"
  
  df$status[
    valid &
      df$FDR <= fdr_cutoff &
      df$logFC < 0 &
      df$logFC <= -lfc_cutoff
  ] <- "Down"
  
  background <- df[!df$in_set, , drop = FALSE]
  highlighted <- df[df$in_set, , drop = FALSE]
  
  if (!nrow(highlighted)) {
    stop("No genes in gene_set were found among tested genes.")
  }
  
  highlighted$status <- factor(
    highlighted$status,
    levels = c("Up", "Down", "Other")
  )
  
  labels <- highlighted
  
  if (label_only_deg) {
    labels <- labels[labels$status != "Other", , drop = FALSE]
  }
  
  labels <- labels[
    order(labels$FDR, -abs(labels$logFC)),
    ,
    drop = FALSE
  ]
  labels <- head(labels, label_n)
  
  ggplot(df, aes(logFC, neglogFDR)) +
    # Rasterized background: solid gray points
    ggrastr::rasterise(
      geom_point(
        data = background,
        color = "grey80",
        shape = 16,
        size = background_size,
        alpha = 1
      ),
      dpi = raster_dpi
    ) +
    geom_vline(
      xintercept = c(-lfc_cutoff, lfc_cutoff),
      linetype = "dashed",
      color = "grey60"
    ) +
    geom_hline(
      yintercept = -log10(fdr_cutoff),
      linetype = "dashed",
      color = "grey60"
    ) +
    # Solid vector points for genes in the set
    geom_point(
      data = highlighted,
      aes(color = status),
      shape = 16,
      size = highlight_size,
      alpha = 1
    ) +
    ggrepel::geom_text_repel(
      data = labels,
      aes(label = gene, color = status),
      size = 3,
      max.overlaps = Inf,
      seed = 123,
      show.legend = FALSE
    ) +
    scale_color_manual(
      values = colors,
      drop = FALSE,
      name = gene_set_name
    ) +
    theme_classic() +
    coord_cartesian(xlim = x_limits, ylim = y_limits) +
    theme(aspect.ratio = 1 / 1.25) +
    labs(
      title = paste0(deg$celltype, ": ASD vs CTL"),
      x = "log2 fold change (ASD / CTL)",
      y = expression(-log[10](FDR))
    )
}

## DEG by pseudobulk
deg_L4 <- pseudobulk_deg(
  object = combined.sub,
  celltype = "L4 IT",
  celltype_col = "celltype_renno",
  donor_col = "individualID",
  diagnosis_col = "Diagnosis",
  min_cells = 20,
  #covariates = character()
  # Optional, if these donor-level columns exist:
   covariates = c("Age")
)

p <- plot_pseudobulk_volcano(
  deg = deg_L4,
  gene_set = genes.ofi,
  gene_set_name = "ASD risk genes & RATH",
  fdr_cutoff = 0.05,
  lfc_cutoff = 0.25,
  label_n = 25, 
  label_only_deg = F
)

p





celltype.sel = names(pal.celltype)[c(5:8,13, 14, 16:18,22:25, 27:30,32:35)]

pdf('result/ASD/N11_evaluate_ASD_gex_with_Bvar_dynamics/ASDriskgenes_RATHtarget_in_P10P11ASD_vocalno_wilcox_v2.pdf', width = 5, height = 4)
lapply(celltype.sel, function(celltype){
  
  ## DEG by single cell level
  deg_L4_sc <- singlecell_deg(
    object = combined.sub,
    celltype = celltype,
    celltype_col = "celltype_renno",
    diagnosis_col = "Diagnosis"
  )
  
  
  p <- plot_pseudobulk_volcano(
    deg = deg_L4_sc,
    gene_set = genes.ofi,
    gene_set_name = "ASD risk genes & RATH",
    fdr_cutoff = 0.05,
    lfc_cutoff = 0.25,
    label_n = 62,
    label_only_deg = T,
    x_limits = c(-2.6, 2.6),
    y_limits = c(0,150),
    background_size = 0.8,
    highlight_size = 1,
  )
  
  p
}) 
dev.off()



##################################################
## Section: check gex, vln plot with wilcox test
##################################################
## vln with test
library(ggplot2)
library(patchwork)

add_wilcox_stars <- function(plot, hide.ns = TRUE) {
  
  # Handle each panel of a patchwork separately
  if (inherits(plot, "patchwork")) {
    for (i in seq_len(length(plot))) {
      plot[[i]] <- add_wilcox_stars(plot[[i]], hide.ns = hide.ns)
    }
    return(plot)
  }
  
  dat <- plot$data
  
  if (!all(c("ident", "split") %in% colnames(dat))) {
    stop("Plot data must contain 'ident' and 'split'.")
  }
  
  # Read the feature mapped to the y-axis
  dat$value <- rlang::eval_tidy(plot$mapping$y, data = dat)
  
  dat <- dat[
    is.finite(dat$value) &
      !is.na(dat$ident) &
      !is.na(dat$split),
    ,
    drop = FALSE
  ]
  
  if (length(unique(dat$split)) != 2) {
    stop("Expected exactly two diagnosis groups in 'split'.")
  }
  
  yrange <- range(dat$value)
  padding <- max(diff(yrange) * 0.08, 0.05)
  
  stats <- do.call(rbind, lapply(
    unique(as.character(dat$ident)),
    function(ct) {
      d <- dat[as.character(dat$ident) == ct, , drop = FALSE]
      groups <- split(d$value, droplevels(factor(d$split)))
      
      pv <- if (length(groups) == 2 && all(lengths(groups) > 0)) {
        tryCatch(
          wilcox.test(
            groups[[1]], groups[[2]],
            exact = FALSE
          )$p.value,
          error = function(e) NA_real_
        )
      } else {
        NA_real_
      }
      
      data.frame(
        ident = ct,
        p = pv,
        y = max(d$value) + padding
      )
    }
  ))
  
  stats$label <- with(stats, ifelse(
    is.na(p), "",
    ifelse(p <= 0.0001, "****",
           ifelse(p <= 0.001, "***",
                  ifelse(p <= 0.01, "**",
                         ifelse(p <= 0.05, "*", "ns"))))
  ))
  
  if (hide.ns) {
    stats$label[stats$label == "ns"] <- ""
  }
  
  print(stats)  # Inspect the calculated p-values
  
  plot +
    geom_text(
      data = stats,
      aes(x = ident, y = y, label = label),
      inherit.aes = FALSE,
      color = "black",
      size = 4,
      vjust = 0
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0.02, 0.15))
    )
}

Idents(combined.sub) = 'celltype_renno'
celltypes.sel = c("L2/3 IT", "L4 IT", "L5 IT", "L6 IT",
                  "L5 ET", "L5/6 NP", "L6 CT", "L6b",
                  "Sst", "Pvalb", "Lamp5", "Vip",
                  "Astrocyte", "OPC", "Oligo", "Micro")

genes.ofi = c( 'NRXN1', 'NRXN3', 'KCNA2', 'RORB', 'THRB', 'LMTK3', 'SYNGAP1', 'NR2F1', 'NR3C2', 'TLE3', 
               'GRIN2A', 'SYNGAP1', 'PCLO', 'FOXG1', 'CAMK2A', 'SCN2A')
genes.ofi = c('CACNA1A', 'MYT1L', 'NR2F1', 'TLE3', 'KCNB1', 
              'KCNA2', 'GSE1', 'NR3C2', 'KCNMA1', 'SETBP1', 
              'EEF1A2', 'GSK3B', 'KCNQ2', 'SHANK3', 'STXBP1')

pdf(
  "result/ASD/N11_evaluate_ASD_gex_with_Bvar_dynamics/ASDriskgenes_RATHtargets_period10period11ASD_gex_vlnplot_v3.pdf",
  width = 6,
  height = 3
)

lapply(genes.ofi, function(gene){
  p <- VlnPlot(
    combined.sub,
    features = gene,
    group.by = "celltype_renno",
    split.by = "Diagnosis",
    pt.size = 0,
    idents = celltypes.sel,
    cols = c(CTL = "#0072B2", ASD = "#D55E00")
  )
  
  # Modify the violin layer
  p$layers[[1]]$mapping$colour <- ggplot2::aes(colour = split)$colour
  p$layers[[1]]$aes_params$fill <- NA
  p$layers[[1]]$aes_params$colour <- NULL
  p$layers[[1]]$aes_params$linewidth <- 0.6
  
  p = p +
    scale_color_manual(
      values = c(CTL = "#0072B2", ASD = "#D55E00"),
      name = "Diagnosis"
    ) +
    guides(fill = "none")
  
  
  
  
  # Show ns initially to verify that annotations appear
  p_star  <- add_wilcox_stars(p,  hide.ns = FALSE)
  
  print(p_star)
})


dev.off()



##################################################
## Section: umap meta cell ASD-CTL
##################################################

library(Seurat)
library(ggplot2)

make_metacell_difference <- function(
    object,
    features,
    celltype_col = "celltype_renno",
    diagnosis_col = "Diagnosis",
    asd_label = "ASD",
    ctrl_label = "CTL",
    cells_per_metacell = 100,
    metacells_per_type = NULL,
    neighbor_reduction = "harmony",
    dims = 1:30,
    umap_reduction = "umap.harmony",
    assay = "RNA",
    layer = "data",
    seed = 123
) {
  if (!requireNamespace("RANN", quietly = TRUE)) {
    stop("Install RANN: install.packages('RANN')")
  }
  
  if (cells_per_metacell < 2 ||
      cells_per_metacell %% 2 != 0) {
    stop("cells_per_metacell must be a positive even integer >= 2.")
  }
  
  if (!length(features) || anyDuplicated(features)) {
    stop("Provide one or more unique feature names.")
  }
  
  meta <- object[[]]
  
  if (!all(c(celltype_col, diagnosis_col) %in% colnames(meta))) {
    stop("Missing celltype or diagnosis metadata column.")
  }
  
  # Coordinates used to define neighborhoods
  embedding <- Embeddings(object, reduction = neighbor_reduction)
  
  if (any(dims < 1) || any(dims > ncol(embedding))) {
    stop("Requested dims are unavailable in neighbor_reduction.")
  }
  
  embedding <- embedding[, dims, drop = FALSE]
  
  # Existing UMAP coordinates used for visualization
  umap <- Embeddings(object, reduction = umap_reduction)[, 1:2,
                                                         drop = FALSE]
  
  cells <- intersect(
    rownames(meta),
    intersect(rownames(embedding), rownames(umap))
  )
  
  keep <- !is.na(meta[cells, celltype_col]) &
    meta[cells, diagnosis_col] %in% c(asd_label, ctrl_label)
  
  cells <- cells[keep]
  
  if (!length(cells)) {
    stop("No cells match the requested diagnosis labels.")
  }
  
  # Numeric metadata takes priority when names overlap with genes
  feature_values <- matrix(
    NA_real_,
    nrow = length(cells),
    ncol = length(features),
    dimnames = list(cells, features)
  )
  
  gene_features <- setdiff(features, colnames(meta))
  
  if (length(gene_features)) {
    DefaultAssay(object) <- assay
    
    gene_data <- FetchData(
      object,
      vars = gene_features,
      cells = cells,
      layer = layer,
      clean = FALSE
    )
    
    if (!all(gene_features %in% colnames(gene_data))) {
      stop("Some requested genes were not found.")
    }
    
    feature_values[, gene_features] <-
      as.matrix(gene_data[cells, gene_features, drop = FALSE])
  }
  
  for (f in intersect(features, colnames(meta))) {
    if (!is.numeric(meta[[f]])) {
      stop(sprintf("Metadata feature '%s' must be numeric.", f))
    }
    feature_values[, f] <- meta[cells, f]
  }
  
  k <- cells_per_metacell / 2
  set.seed(seed)
  
  summary_list <- list()
  membership <- list()
  counter <- 0L
  
  finite_mean <- function(x) {
    x <- x[is.finite(x)]
    if (length(x)) mean(x) else NA_real_
  }
  
  for (ct in unique(as.character(meta[cells, celltype_col]))) {
    
    ct_cells <- cells[as.character(meta[cells, celltype_col]) == ct]
    
    asd_cells <- ct_cells[
      meta[ct_cells, diagnosis_col] == asd_label
    ]
    ctrl_cells <- ct_cells[
      meta[ct_cells, diagnosis_col] == ctrl_label
    ]
    
    if (min(length(asd_cells), length(ctrl_cells)) < k) {
      warning(sprintf(
        "Skipping %s: requires at least %d cells in each diagnosis.",
        ct, k
      ))
      next
    }
    
    # Default: approximately one center per 100 cells.
    # Centers are sampled equally from ASD and CTL.
    n_centers <- if (is.null(metacells_per_type)) {
      max(1L, ceiling(length(ct_cells) / cells_per_metacell))
    } else {
      as.integer(metacells_per_type)
    }
    
    if (length(n_centers) != 1L ||
        is.na(n_centers) || n_centers < 1L) {
      stop("metacells_per_type must be a positive integer.")
    }
    
    n_centers <- min(
      n_centers,
      2L * min(length(asd_cells), length(ctrl_cells))
    )
    
    pick_cells <- function(x, n) {
      x[sample.int(length(x), size = n)]
    }
    
    centers <- c(
      pick_cells(asd_cells, ceiling(n_centers / 2)),
      pick_cells(ctrl_cells, floor(n_centers / 2))
    )
    
    query <- embedding[centers, , drop = FALSE]
    
    # Select the closest k cells from each diagnosis
    asd_nn <- RANN::nn2(
      data = embedding[asd_cells, , drop = FALSE],
      query = query,
      k = k
    )$nn.idx
    
    ctrl_nn <- RANN::nn2(
      data = embedding[ctrl_cells, , drop = FALSE],
      query = query,
      k = k
    )$nn.idx
    
    for (i in seq_along(centers)) {
      
      a <- asd_cells[asd_nn[i, ]]
      c <- ctrl_cells[ctrl_nn[i, ]]
      members <- c(a, c)
      
      counter <- counter + 1L
      id <- sprintf("MC_%05d", counter)
      
      membership[[id]] <- list(
        celltype = ct,
        center = centers[i],
        ASD = a,
        CTRL = c
      )
      
      xy <- colMeans(umap[members, , drop = FALSE])
      
      for (f in features) {
        a_values <- feature_values[a, f]
        c_values <- feature_values[c, f]
        
        a_mean <- finite_mean(a_values)
        c_mean <- finite_mean(c_values)
        
        summary_list[[length(summary_list) + 1L]] <- data.frame(
          metacell = id,
          celltype = ct,
          feature = f,
          UMAP_1 = unname(xy[1]),
          UMAP_2 = unname(xy[2]),
          n_ASD = length(a),
          n_CTRL = length(c),
          n_valid_ASD = sum(is.finite(a_values)),
          n_valid_CTRL = sum(is.finite(c_values)),
          mean_ASD = a_mean,
          mean_CTRL = c_mean,
          difference = a_mean - c_mean
        )
      }
    }
  }
  
  if (!length(summary_list)) {
    stop("No metacells generated; reduce cells_per_metacell.")
  }
  
  list(
    summary = do.call(rbind, summary_list),
    membership = membership
  )
}


plot_metacell_difference <- function(
    result,
    object,
    feature,
    umap_reduction = "umap.harmony",
    point_size = 2,
    background_size = 0.2,
    background_alpha = 0.4,
    color_limit = NULL
) {
  df <- result$summary
  df <- df[df$feature == feature, , drop = FALSE]
  
  if (!nrow(df)) {
    stop("Feature not found in result.")
  }
  
  # Original single-cell UMAP
  xy <- Seurat::Embeddings(
    object,
    reduction = umap_reduction
  )[, 1:2, drop = FALSE]
  
  background <- data.frame(
    UMAP_1 = xy[, 1],
    UMAP_2 = xy[, 2]
  )
  
  if (is.null(color_limit)) {
    finite_diff <- df$difference[is.finite(df$difference)]
    
    color_limit <- if (length(finite_diff)) {
      max(abs(finite_diff))
    } else {
      1
    }
    
    if (color_limit == 0) color_limit <- 1
  }
  
  ggplot() +
    # Gray original cells
    geom_point(
      data = background,
      aes(UMAP_1, UMAP_2),
      color = "grey85",
      size = background_size,
      alpha = background_alpha
    ) +
    # Metacell ASD − CTL overlay
    geom_point(
      data = df,
      aes(UMAP_1, UMAP_2, color = difference),
      size = point_size
    ) +
    scale_color_gradientn(
      colours = rev(brewer.pal(n = 11, name = "RdBu")),
      limits = c(-color_limit, color_limit),
      oob = scales::squish,
      na.value = "grey80",
      name = "ASD − CTL"
    ) +
    coord_equal() +
    theme_classic() +
    labs(
      title = feature,
      x = "UMAP 1",
      y = "UMAP 2"
    ) + theme(
      axis.title = element_blank(),
      axis.line = element_blank(),
      axis.text = element_blank(), 
      axis.ticks = element_blank()
    )
}

make_metacell_difference <- function(
    object,
    features,
    celltype_col = "celltype_renno",
    diagnosis_col = "Diagnosis",
    asd_label = "ASD",
    ctrl_label = "CTL",
    cells_per_metacell = 100,
    metacells_per_type = NULL,
    local_pool_size = 300,
    min_local_per_group = NULL,
    neighbor_reduction = "harmony",
    dims = 1:30,
    umap_reduction = "umap.harmony",
    assay = "RNA",
    layer = "data",
    seed = 123
) {
  if (!requireNamespace("RANN", quietly = TRUE)) {
    stop("Install RANN: install.packages('RANN')")
  }
  
  is_positive_integer <- function(x) {
    is.numeric(x) && length(x) == 1L &&
      is.finite(x) && x >= 1 && x == floor(x)
  }
  
  if (!is_positive_integer(cells_per_metacell) ||
      cells_per_metacell %% 2 != 0) {
    stop("cells_per_metacell must be an even integer >= 2.")
  }
  
  k <- as.integer(cells_per_metacell / 2)
  
  if (is.null(min_local_per_group)) {
    min_local_per_group <- k
  }
  
  if (!is_positive_integer(local_pool_size) ||
      !is_positive_integer(min_local_per_group)) {
    stop("Local neighborhood parameters must be positive integers.")
  }
  
  required_n <- max(k, min_local_per_group)
  
  if (local_pool_size < 2 * required_n) {
    stop("local_pool_size must be >= 2 * max(k, min_local_per_group).")
  }
  
  if (!is.null(metacells_per_type) &&
      !is_positive_integer(metacells_per_type)) {
    stop("metacells_per_type must be NULL or a positive integer.")
  }
  
  features <- as.character(features)
  if (!length(features) || anyNA(features) ||
      any(!nzchar(features)) || anyDuplicated(features)) {
    stop("Provide unique, nonempty feature names.")
  }
  
  meta <- object[[]]
  
  if (!all(c(celltype_col, diagnosis_col) %in% colnames(meta))) {
    stop("Missing celltype or diagnosis metadata column.")
  }
  
  embedding <- Seurat::Embeddings(
    object, reduction = neighbor_reduction
  )
  
  if (!length(dims) || anyNA(dims) ||
      any(dims != floor(dims)) ||
      any(dims < 1 | dims > ncol(embedding))) {
    stop("Requested dims are unavailable.")
  }
  
  embedding <- embedding[, dims, drop = FALSE]
  
  umap <- Seurat::Embeddings(
    object, reduction = umap_reduction
  )[, 1:2, drop = FALSE]
  
  cells <- intersect(
    rownames(meta),
    intersect(rownames(embedding), rownames(umap))
  )
  
  keep <- !is.na(meta[cells, celltype_col]) &
    meta[cells, diagnosis_col] %in% c(asd_label, ctrl_label) &
    rowSums(!is.finite(embedding[cells, , drop = FALSE])) == 0 &
    rowSums(!is.finite(umap[cells, , drop = FALSE])) == 0
  
  cells <- cells[keep]
  
  if (!length(cells)) stop("No eligible cells.")
  
  # Fetch gene expression and numeric metadata
  feature_values <- matrix(
    NA_real_,
    nrow = length(cells),
    ncol = length(features),
    dimnames = list(cells, features)
  )
  
  gene_features <- setdiff(features, colnames(meta))
  
  if (length(gene_features)) {
    Seurat::DefaultAssay(object) <- assay
    object <- JoinLayers(object, assay = assay)
    
    gene_data <- Seurat::FetchData(
      object,
      vars = gene_features,
      cells = cells,
      layer = layer,
      clean = FALSE
    )
    
    if (!all(gene_features %in% colnames(gene_data))) {
      stop("Some requested genes were not found.")
    }
    
    feature_values[, gene_features] <- as.matrix(
      gene_data[cells, gene_features, drop = FALSE]
    )
  }
  
  for (f in intersect(features, colnames(meta))) {
    if (!is.numeric(meta[[f]])) {
      stop(sprintf("Metadata feature '%s' must be numeric.", f))
    }
    feature_values[, f] <- meta[cells, f]
  }
  
  finite_mean <- function(x) {
    x <- x[is.finite(x)]
    if (length(x)) mean(x) else NA_real_
  }
  
  pick_cells <- function(x, n) {
    if (n == 0L) return(character())
    x[sample.int(length(x), size = n)]
  }
  
  set.seed(seed)
  
  summary_list <- list()
  membership <- list()
  coverage_list <- list()
  counter <- 0L
  
  for (ct in unique(as.character(meta[cells, celltype_col]))) {
    
    # ALL neighbor searches are restricted to this cell type
    ct_cells <- cells[
      as.character(meta[cells, celltype_col]) == ct
    ]
    
    asd_cells <- ct_cells[
      meta[ct_cells, diagnosis_col] == asd_label
    ]
    ctrl_cells <- ct_cells[
      meta[ct_cells, diagnosis_col] == ctrl_label
    ]
    
    if (min(length(asd_cells), length(ctrl_cells)) < required_n) {
      warning(sprintf(
        "Skipping %s: fewer than %d cells in one diagnosis.",
        ct, required_n
      ))
      
      coverage_list[[ct]] <- data.frame(
        celltype = ct,
        n_ASD = length(asd_cells),
        n_CTRL = length(ctrl_cells),
        attempted = 0L,
        retained = 0L
      )
      next
    }
    
    n_centers <- if (is.null(metacells_per_type)) {
      max(1L, ceiling(length(ct_cells) / cells_per_metacell))
    } else {
      as.integer(metacells_per_type)
    }
    
    n_centers <- min(
      n_centers,
      2L * min(length(asd_cells), length(ctrl_cells))
    )
    
    centers <- c(
      pick_cells(asd_cells, ceiling(n_centers / 2)),
      pick_cells(ctrl_cells, floor(n_centers / 2))
    )
    
    pool_k <- min(local_pool_size, length(ct_cells))
    
    # Shared local pool: same cell type, both diagnoses
    local_nn <- RANN::nn2(
      data = embedding[ct_cells, , drop = FALSE],
      query = embedding[centers, , drop = FALSE],
      k = pool_k
    )
    
    retained <- 0L
    
    for (i in seq_along(centers)) {
      
      local_cells <- ct_cells[local_nn$nn.idx[i, ]]
      local_diagnosis <- meta[local_cells, diagnosis_col]
      
      local_asd <- local_cells[local_diagnosis == asd_label]
      local_ctrl <- local_cells[local_diagnosis == ctrl_label]
      
      if (length(local_asd) < required_n ||
          length(local_ctrl) < required_n) {
        next
      }
      
      # Neighbors are ordered by distance to the center
      a <- head(local_asd, k)
      b <- head(local_ctrl, k)
      members <- c(a, b)
      
      # Explicit check: no mixing of cell types
      stopifnot(all(
        as.character(meta[members, celltype_col]) == ct
      ))
      
      counter <- counter + 1L
      retained <- retained + 1L
      id <- sprintf("MC_%05d", counter)
      
      membership[[id]] <- list(
        celltype = ct,
        center = centers[i],
        ASD = a,
        CTRL = b
      )
      
      # Display at the real center cell's UMAP location
      xy <- umap[centers[i], ]
      
      for (f in features) {
        a_values <- feature_values[a, f]
        b_values <- feature_values[b, f]
        
        a_mean <- finite_mean(a_values)
        b_mean <- finite_mean(b_values)
        
        summary_list[[length(summary_list) + 1L]] <- data.frame(
          metacell = id,
          celltype = ct,
          center = centers[i],
          feature = f,
          UMAP_1 = unname(xy[1]),
          UMAP_2 = unname(xy[2]),
          n_ASD = length(a),
          n_CTRL = length(b),
          local_n_ASD = length(local_asd),
          local_n_CTRL = length(local_ctrl),
          n_valid_ASD = sum(is.finite(a_values)),
          n_valid_CTRL = sum(is.finite(b_values)),
          mean_ASD = a_mean,
          mean_CTRL = b_mean,
          difference = a_mean - b_mean
        )
      }
    }
    
    coverage_list[[ct]] <- data.frame(
      celltype = ct,
      n_ASD = length(asd_cells),
      n_CTRL = length(ctrl_cells),
      attempted = length(centers),
      retained = retained
    )
  }
  
  if (!length(summary_list)) {
    stop(
      "No neighborhoods passed. Reduce cells_per_metacell ",
      "or increase local_pool_size."
    )
  }
  
  list(
    summary = do.call(rbind, summary_list),
    membership = membership,
    coverage = do.call(rbind, coverage_list)
  )
}

mc_result <- make_metacell_difference(
  object = combined.sub,
  features = c("RARB", "THRB", "SLIT2", "NRXN3", "CACNA1A"),
  celltype_col = "celltype_renno",
  diagnosis_col = "Diagnosis",
  ctrl_label = "CTL",        # Change to "CTRL" if needed
  cells_per_metacell = 100,
  local_pool_size = 300,
  neighbor_reduction = "harmony",
  dims = 1:30
)

plot_metacell_difference(
  result = mc_result,
  object = combined.sub,
  feature = "NRXN3",
  point_size = 1.2
)

VlnPlot(combined.sub, 'SLIT2', group.by = 'celltype_renno', split.by = 'Diagnosis', pt.size = 0)





