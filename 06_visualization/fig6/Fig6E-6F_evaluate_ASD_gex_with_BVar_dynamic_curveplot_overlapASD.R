##################################################
## Project: bvar
## Script purpose: check asd gex data
## Date: 2026-09-25
## Author: Yuting Liu
##################################################



##################################################
## Section: set env
##################################################

setwd("~/wkproject/BrainVar2-RNA-V2")
library(Seurat)
library(tidyverse)
library(data.table)

library(ggpubr)
library(patchwork)



source('../Functions/Seuart/BV_colorpalette.R')


# load bv data
combined1 <- readRDS("~/wkproject//BrainVar2-RNA/data/dynamic-get-pattern/BrainVar2_level_2_celltype_2_lineagepsedobulk_seurat_D241217.rds")

# load reannotated combined
combined = readRDS('data/ASD/Geschwind_science2022_postnatal_ASD_snRNA_reprocessed_integrated_seurat_D261007.rds')
meta = readRDS('data/ASD/Geschwind_science2022_postnatal_ASD_snRNA_reprocessed_integrated_meta_D261007.rds')
combined = AddMetaData(combined, meta)
combined = subset(combined, subset = celltype_renno != 'Unknown')

combined$celltype_renno = factor(combined$celltype_renno, levels = names(pal.celltype))
combined$Diagnosis = factor(combined$Diagnosis, levels = c('CTL', 'ASD'))
pal.col = rev(as.character(paletteer::paletteer_d("RColorBrewer::RdBu")))



##################################################
## 1. Aggregate combined once
##################################################

create_lineage_donor_aggregate <- function(
    combined,
    celltype_col = "celltype_renno",
    library_col = "individualID",
    diagnosis_col = "Diagnosis",
    age_col = "Age",
    assay = "RNA",
    scale_factor = 10000,
    min_cells = 10
) {
  
  meta <- combined[[]]
  
  required <- c(
    celltype_col, library_col, diagnosis_col, age_col
  )
  
  missing_cols <- setdiff(required, names(meta))
  if (length(missing_cols)) {
    stop("Missing metadata: ", paste(missing_cols, collapse = ", "))
  }
  
  cell_meta <- tibble::tibble(
    cell = rownames(meta),
    library = as.character(meta[[library_col]]),
    lineage = as.character(meta[[celltype_col]]),
    diagnosis = as.character(meta[[diagnosis_col]]),
    age_years = suppressWarnings(
      as.numeric(as.character(meta[[age_col]]))
    )
  ) |>
    dplyr::filter(
      !is.na(library), nzchar(library),
      !is.na(lineage), nzchar(lineage),
      !is.na(diagnosis), nzchar(diagnosis),
      is.finite(age_years),
      age_years >= 0
    )
  
  if (!nrow(cell_meta)) {
    stop("No cells have valid donor, lineage, diagnosis, and age.")
  }
  
  checks <- cell_meta |>
    dplyr::group_by(library) |>
    dplyr::summarise(
      n_diagnosis = dplyr::n_distinct(diagnosis),
      n_age = dplyr::n_distinct(age_years),
      .groups = "drop"
    )
  
  if (any(checks$n_diagnosis != 1L | checks$n_age != 1L)) {
    stop("Each donor must have one diagnosis and age.")
  }
  
  sample_meta <- cell_meta |>
    dplyr::group_by(library, lineage) |>
    dplyr::summarise(
      diagnosis = dplyr::first(diagnosis),
      age_years = dplyr::first(age_years),
      n_cells = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::filter(n_cells >= min_cells) |>
    dplyr::mutate(
      aggregate_id = paste0("pb", dplyr::row_number()),
      pcd = 266 + age_years * 365,
      age = log2(pcd)
    )
  
  if (!nrow(sample_meta)) {
    stop("No donor-lineage groups meet min_cells.")
  }
  
  cell_meta <- cell_meta |>
    dplyr::inner_join(
      dplyr::select(sample_meta, library, lineage, aggregate_id),
      by = c("library", "lineage")
    )
  
  sub <- subset(combined, cells = cell_meta$cell)
  
  sub$aggregate_id <- cell_meta$aggregate_id[
    match(colnames(sub), cell_meta$cell)
  ]
  
  # Sum raw counts across ALL genes, then normalize
  combined.agg <- Seurat::AggregateExpression(
    object = sub,
    assays = assay,
    group.by = "aggregate_id",
    return.seurat = TRUE,
    normalization.method = "LogNormalize",
    scale.factor = scale_factor,
    verbose = FALSE
  )
  
  SeuratObject::DefaultAssay(combined.agg) <- assay
  
  # Attach metadata in aggregate-column order
  idx <- match(colnames(combined.agg), sample_meta$aggregate_id)
  
  if (anyNA(idx)) {
    stop("Could not match aggregate columns to donor metadata.")
  }
  
  agg_meta <- as.data.frame(sample_meta[idx, ])
  rownames(agg_meta) <- colnames(combined.agg)
  
  combined.agg <- SeuratObject::AddMetaData(
    object = combined.agg,
    metadata = agg_meta
  )
  
  return(combined.agg)
}


combined.agg <- create_lineage_donor_aggregate(
  combined = combined,
  celltype_col = "celltype_renno",
  min_cells = 10
)


combined.agg$period = as.character(combined$period[match(combined.agg$library, combined$individualID)])
# Inspect donor × lineage profiles
head(combined.agg[[]])



##################################################
## 2. Plot BrainVar with aggregated ASD/CTL overlays
##################################################

temporalGEX_with_overlay_alllineages <- function(
    gn.ofi,
    combined1,
    combined.agg,
    gn.name = NULL,
    gtitle = NULL,
    lineages = c(
      "L2/3 IT", "L4 IT", "L5 IT", "L6 IT",
      "L5 ET", "L5/6 NP", "L6 CT", "L6b",
      "Sst", "Pvalb", "Lamp5", "Vip",
      "Astrocyte", "OPC", "Oligo", "Micro"
    ),
    assay = "RNA",
    overlay_size = 2,
    diagnosis_colors = c(CTL = "#0072B2", ASD = "#D55E00"),
    addperiod = TRUE,
    dash.brief = TRUE,
    shade = TRUE,
    point = TRUE,
    overlay_curves = TRUE,
    ncol = 4
) {
  
  #------------------#
  # Validate inputs
  #------------------#
  clean_names <- function(x) {
    x <- unique(as.character(x))
    x[!is.na(x) & nzchar(x)]
  }
  
  genes <- clean_names(gn.ofi)
  lineages <- clean_names(lineages)
  
  if (!length(genes)) stop("Supply at least one gene.")
  if (!length(lineages)) stop("Supply at least one lineage.")
  
  if (is.null(names(diagnosis_colors)) ||
      anyNA(names(diagnosis_colors)) ||
      any(!nzchar(names(diagnosis_colors))) ||
      anyDuplicated(names(diagnosis_colors))) {
    stop("diagnosis_colors must be a named color vector.")
  }
  
  if (any(names(diagnosis_colors) %in% lineages)) {
    stop("Diagnosis names must differ from lineage names.")
  }
  
  meta <- combined.agg[[]]
  
  required <- c("library", "lineage", "diagnosis", "age")
  missing_cols <- setdiff(required, names(meta))
  
  if (length(missing_cols)) {
    stop(
      "Missing aggregate metadata: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  shared_genes <- intersect(
    rownames(combined1[[assay]]),
    rownames(combined.agg[[assay]])
  )
  
  missing_genes <- setdiff(genes, shared_genes)
  
  if (length(missing_genes)) {
    stop(
      "Genes absent from one or both objects: ",
      paste(missing_genes, collapse = ", ")
    )
  }
  
  if (is.null(gn.name)) {
    gn.name <- paste(genes, collapse = "|")
  }
  
  plot_title <- if (is.null(gtitle)) gn.name else gtitle
  
  #------------------#
  # Read normalized aggregate expression
  #------------------#
  SeuratObject::DefaultAssay(combined.agg) <- assay
  
  expression_df <- Seurat::FetchData(
    object = combined.agg,
    vars = genes,
    layer = "data",
    clean = FALSE
  )
  
  idx <- match(rownames(meta), rownames(expression_df))
  
  if (anyNA(idx)) {
    stop("Could not match aggregate expression to metadata.")
  }
  
  overlay_data <- tibble::as_tibble(meta)
  
  overlay_data$expression <- rowMeans(
    as.matrix(expression_df[idx, genes, drop = FALSE])
  )
  
  overlay_data <- overlay_data |>
    dplyr::mutate(
      lineage = as.character(lineage),
      diagnosis = as.character(diagnosis),
      age = suppressWarnings(
        as.numeric(as.character(age))
      )
    ) |>
    dplyr::filter(
      lineage %in% lineages,
      diagnosis %in% names(diagnosis_colors),
      is.finite(age),
      is.finite(expression)
    ) |>
    dplyr::mutate(
      lineage = factor(lineage, levels = lineages),
      diagnosis = factor(
        diagnosis,
        levels = names(diagnosis_colors)
      ),
      gene = gn.name
    )
  
  if (!nrow(overlay_data)) {
    stop(
      "No valid aggregate profiles match the selected ",
      "lineages and diagnoses. Check combined.agg$diagnosis."
    )
  }
  
  missing_lineages <- setdiff(
    lineages,
    unique(as.character(overlay_data$lineage))
  )
  
  if (length(missing_lineages)) {
    warning(
      "No overlay profiles for: ",
      paste(missing_lineages, collapse = ", ")
    )
  }
  
  #------------------#
  # BrainVar reference curves
  #------------------#
  SeuratObject::DefaultAssay(combined1) <- assay
  
  p <- temporalGEX_donorcelltype(
    gn.ofi = genes,
    gn.name = gn.name,
    combined = combined1,
    method = "avg",
    sel.lineage = lineages,
    facet = TRUE,
    facetby = "lineage",
    addperiod = addperiod,
    dash.brief = dash.brief,
    shade = shade,
    point = point
  )
  
  keep_lineages <- function(df) {
    if (is.data.frame(df) && "lineage" %in% names(df)) {
      
      df <- df[
        as.character(df$lineage) %in% lineages,
        ,
        drop = FALSE
      ]
      
      df$lineage <- factor(
        as.character(df$lineage),
        levels = lineages
      )
    }
    
    df
  }
  
  p$data <- keep_lineages(p$data)
  
  for (i in seq_along(p$layers)) {
    p$layers[[i]]$data <- keep_lineages(p$layers[[i]]$data)
    
    # Reference layers should not contribute to the diagnosis legend
    p$layers[[i]]$show.legend <- FALSE
  }
  
  p <- p +
    ggplot2::facet_wrap(
      ggplot2::vars(lineage),
      ncol = ncol,
      drop = FALSE
    )
  
  #------------------#
  # ASD/CTL curves within each lineage
  #------------------#
  if (overlay_curves) {
    
    for (lin in lineages) {
      for (diag in names(diagnosis_colors)) {
        
        curve_data <- overlay_data[
          as.character(overlay_data$lineage) == lin &
            as.character(overlay_data$diagnosis) == diag,
          ,
          drop = FALSE
        ]
        
        n_ages <- length(unique(curve_data$age))
        
        if (n_ages < 2L) next
        
        if (n_ages >= 3L && nrow(curve_data) > n_ages) {
          
          k <- min(4L, n_ages)
          curve_method <- "gam"
          curve_formula <- stats::as.formula(
            sprintf("y ~ s(x, bs = 'cs', k = %d)", k)
          )
          method_args <- list(method = "REML")
          
        } else {
          
          curve_method <- "lm"
          curve_formula <- y ~ x
          method_args <- list()
        }
        
        p <- p +
          ggplot2::geom_smooth(
            data = curve_data,
            ggplot2::aes(x = age, y = expression),
            inherit.aes = FALSE,
            method = curve_method,
            formula = curve_formula,
            method.args = method_args,
            colour = unname(diagnosis_colors[diag]),
            fill = unname(diagnosis_colors[diag]),
            se = shade && nrow(curve_data) > 2L,
            alpha = 0.15,
            linewidth = 0.8,
            show.legend = FALSE
          )
      }
    }
  }
  
  #------------------#
  # Solid overlay points, drawn last
  #------------------#
  p = p + scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.05))
  )
  p <- p +
    ggplot2::geom_point(
      data = overlay_data,
      ggplot2::aes(
        x = age,
        y = expression,
        colour = diagnosis
      ),
      inherit.aes = FALSE,
      shape = 16,
      size = overlay_size,
      alpha = 1,
      show.legend = TRUE
    ) +
    ggplot2::scale_colour_manual(
      name = "Diagnosis",
      values = c(
        stats::setNames(
          rep("gray50", length(lineages)),
          lineages
        ),
        diagnosis_colors
      ),
      breaks = names(diagnosis_colors),
      drop = FALSE
    ) +
    ggplot2::scale_fill_manual(
      values = stats::setNames(
        rep("gray75", length(lineages)),
        lineages
      ),
      guide = "none"
    ) +
    ggplot2::guides(
      colour = ggplot2::guide_legend(
        override.aes = list(
          shape = 16,
          size = 3,
          alpha = 1
        )
      ),
      fill = "none",
      shape = "none"
    ) +
    ggplot2::theme(legend.position = "right") +
    ggplot2::labs(
      title = plot_title,
      y = "Mean log-normalized expression"
    )
  
  list(
    plot = p,
    overlay_data = overlay_data,
    lineages = lineages
  )
}


combined.agg.asd = subset(combined.agg, subset = diagnosis == "ASD")

result2 <- temporalGEX_with_overlay_alllineages(
  gn.ofi = 'THRB',
  combined1 = combined1,
  combined.agg = combined.agg.asd,
  addperiod = F,
  point = F
)

result2$plot





# Visible gene labels in the network, plus SLIT2 from your example
genes.ofi = c('THRB', 'RARB')
genes.ofi = intersect(genes.ofi, rownames(combined))


pdf('result/ASD/N11_evaluate_ASD_gex_with_Bvar_dynamics/ASDriskgenes_RATHtarget_casegenes_bvar_dynamic_curveplot_V3.pdf', 
    width = 5, height = 10)
genes.ofi %>% map(~{
  result <- temporalGEX_with_overlay_alllineages(
    gn.ofi = .x,
    combined1 = combined1,
    combined.agg = combined.agg.asd,
    lineages = c('L2/3 IT', 'L4 IT'),
    addperiod = F,
    point = F, 
    ncol = 1
  )
  
  result$plot
})
dev.off()



##################################################
## Section: check donor level expression distribution
##################################################

plot_expression_density_overlay <- function(
    gn.ofi,
    combined1,
    combined.agg,
    lineage,
    gn.name = NULL,
    gtitle = NULL,
    periods = 10:15,
    ref_lineage_col = "lineage",
    ref_period_col = "period",
    overlay_lineage_col = "lineage",
    diagnosis_col = "diagnosis",
    library_col = "library",
    overlay_period_col = NULL,
    overlay_periods = periods,
    assay = "RNA",
    layer = "data",
    diagnosis_colors = c(
      CTL = "#0072B2",
      ASD = "#D55E00"
    ),
    line_width = 0.6,
    line_alpha = 0.7,
    density_adjust = 1,
    x_limits = NULL
) {
  genes <- unique(as.character(gn.ofi))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  
  if (!length(genes)) stop("Supply at least one gene.")
  if (length(lineage) != 1L) stop("Supply one lineage.")
  
  if (is.null(gn.name)) {
    gn.name <- paste(genes, collapse = " | ")
  }
  
  # Accept period values such as 10, "10", or "P10"
  period_number <- function(x) {
    suppressWarnings(
      as.numeric(sub("^P", "", as.character(x), ignore.case = TRUE))
    )
  }
  
  read_expression <- function(object, required_cols) {
    meta <- object[[]]
    
    missing_cols <- setdiff(required_cols, colnames(meta))
    if (length(missing_cols)) {
      stop("Missing metadata: ", paste(missing_cols, collapse = ", "))
    }
    
    missing_genes <- setdiff(genes, rownames(object[[assay]]))
    if (length(missing_genes)) {
      stop("Missing genes: ", paste(missing_genes, collapse = ", "))
    }
    
    SeuratObject::DefaultAssay(object) <- assay
    if (inherits(object[[assay]], "Assay5")) {
      object <- JoinLayers(object, assay = assay)
    }
    
    expr <- Seurat::FetchData(
      object,
      vars = genes,
      layer = layer,
      clean = FALSE
    )
    
    idx <- match(rownames(meta), rownames(expr))
    if (anyNA(idx)) stop("Expression and metadata do not align.")
    
    meta$expression <- rowMeans(
      as.matrix(expr[idx, genes, drop = FALSE])
    )
    
    meta
  }
  
  # Reference: selected lineage, P10–P15
  ref <- read_expression(
    combined1,
    c(ref_lineage_col, ref_period_col)
  )
  
  ref_data <- data.frame(
    profile = rownames(ref),
    lineage = as.character(ref[[ref_lineage_col]]),
    period = period_number(ref[[ref_period_col]]),
    expression = ref$expression
  )
  
  ref_data <- ref_data[
    !is.na(ref_data$lineage) &
      ref_data$lineage == lineage &
      ref_data$period %in% period_number(periods) &
      is.finite(ref_data$expression),
    ,
    drop = FALSE
  ]
  
  if (nrow(ref_data) < 2L ||
      length(unique(ref_data$expression)) < 2L) {
    stop("Reference density requires at least two distinct expression values.")
  }
  
  # ASD/CTL pseudobulk profiles
  required_overlay <- c(
    overlay_lineage_col, diagnosis_col, library_col,
    overlay_period_col
  )
  
  overlay <- read_expression(combined.agg, required_overlay)
  
  overlay_data <- data.frame(
    profile = rownames(overlay),
    library = as.character(overlay[[library_col]]),
    lineage = as.character(overlay[[overlay_lineage_col]]),
    diagnosis = as.character(overlay[[diagnosis_col]]),
    expression = overlay$expression
  )
  
  # Optional period filtering for ASD/CTL
  if (!is.null(overlay_period_col)) {
    overlay_data$period <- period_number(
      overlay[[overlay_period_col]]
    )
  }
  
  keep <- !is.na(overlay_data$lineage) &
    overlay_data$lineage == lineage &
    overlay_data$diagnosis %in% names(diagnosis_colors) &
    is.finite(overlay_data$expression)
  
  if (!is.null(overlay_period_col) &&
      !is.null(overlay_periods)) {
    keep <- keep &
      overlay_data$period %in% period_number(overlay_periods)
  }
  
  overlay_data <- overlay_data[keep, , drop = FALSE]
  
  if (!nrow(overlay_data)) {
    stop("No ASD/CTL profiles match the selected lineage and periods.")
  }
  
  overlay_data$diagnosis <- factor(
    overlay_data$diagnosis,
    levels = names(diagnosis_colors)
  )
  
  p <- ggplot2::ggplot(
    ref_data,
    ggplot2::aes(x = expression)
  ) +
    ggplot2::geom_density(
      fill = "grey85",
      colour = "grey40",
      alpha = 0.6,
      linewidth = 0.8,
      adjust = density_adjust
    ) +
    # CTL expression density
    ggplot2::geom_density(
      data = overlay_data[
        overlay_data$diagnosis == "CTL", , drop = FALSE
      ],
      ggplot2::aes(
        x = expression,
        colour = diagnosis,
        fill = diagnosis
      ),
      inherit.aes = FALSE,
      alpha = 0.15,
      linewidth = 0.8,
      adjust = density_adjust
    ) +
    # Vertical lines for ASD only
    ggplot2::geom_vline(
      data = overlay_data[
        overlay_data$diagnosis == "ASD", , drop = FALSE
      ],
      ggplot2::aes(
        xintercept = expression,
        colour = diagnosis
      ),
      linewidth = line_width,
      alpha = line_alpha,
      show.legend = TRUE
    ) +
    ggplot2::scale_colour_manual(
      values = diagnosis_colors,
      name = "Diagnosis",
      drop = FALSE
    ) +
    ggplot2::scale_fill_manual(
      values = diagnosis_colors,
      guide = "none"
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, NA),
      expand = ggplot2::expansion(mult = c(0, 0.05))
    ) +
    ggplot2::coord_cartesian(xlim = x_limits) +
    ggplot2::theme_classic() +
    ggplot2::labs(
      title = if (is.null(gtitle)) {
        paste0(lineage, ": ", gn.name)
      } else {
        gtitle
      },
      subtitle = paste0(
        "BrainVar reference: ",
        paste0("P", period_number(periods), collapse = ", ")
      ),
      x = "Mean log-normalized expression",
      y = "Density"
    )
  
  list(
    plot = p,
    reference_data = ref_data,
    overlay_data = overlay_data
  )
}

res <- plot_expression_density_overlay(
  gn.ofi = "THRB",
  combined1 = combined1,
  combined.agg = combined.agg,
  lineage = "L2/3 IT",
  ref_lineage_col = "lineage",
  ref_period_col = "period"
)

res$plot


## CTRL and bvar as baseline
plot_expression_density_overlay_vertical <- function(
    gn.ofi,
    combined1,
    combined.agg,
    lineage,
    gn.name = NULL,
    gtitle = NULL,
    periods = 10:15,
    ref_lineage_col = "lineage",
    ref_period_col = "period",
    overlay_lineage_col = "lineage",
    diagnosis_col = "diagnosis",
    library_col = "library",
    ctrl_label = "CTL",
    asd_label = "ASD",
    overlay_period_col = NULL,
    overlay_periods = periods,
    assay = "RNA",
    layer = "data",
    diagnosis_colors = c(
      CTL = "#0072B2",
      ASD = "#D55E00"
    ),
    density_fill = "grey85",
    density_color = "grey40",
    density_adjust = 1,
    line_width = 0.6,
    line_alpha = 0.7,
    x_limits = NULL
) {
  genes <- unique(as.character(unlist(gn.ofi, use.names = FALSE)))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  
  if (!length(genes)) stop("Supply at least one gene.")
  if (length(lineage) != 1L || is.na(lineage)) {
    stop("Supply one lineage.")
  }
  if (!asd_label %in% names(diagnosis_colors)) {
    stop("diagnosis_colors must include asd_label.")
  }
  
  if (is.null(gn.name)) {
    gn.name <- paste(genes, collapse = " | ")
  }
  
  period_number <- function(x) {
    suppressWarnings(
      as.numeric(sub("^P", "", as.character(x), ignore.case = TRUE))
    )
  }
  
  read_expression <- function(object, required_cols) {
    meta <- object[[]]
    
    missing_cols <- setdiff(required_cols, colnames(meta))
    if (length(missing_cols)) {
      stop(
        "Missing metadata: ",
        paste(missing_cols, collapse = ", ")
      )
    }
    
    missing_genes <- setdiff(genes, rownames(object[[assay]]))
    if (length(missing_genes)) {
      stop(
        "Missing genes: ",
        paste(missing_genes, collapse = ", ")
      )
    }
    
    SeuratObject::DefaultAssay(object) <- assay
    
    # Join layers only for Seurat v5 Assay5
    if (inherits(object[[assay]], "Assay5")) {
      object <- JoinLayers(object, assay = assay)
    }
    
    expr <- Seurat::FetchData(
      object,
      vars = genes,
      layer = layer,
      clean = FALSE
    )
    
    idx <- match(rownames(meta), rownames(expr))
    if (anyNA(idx)) {
      stop("Expression and metadata do not align.")
    }
    
    # Mean log-normalized expression across supplied genes
    meta$expression <- rowMeans(
      as.matrix(expr[idx, genes, drop = FALSE])
    )
    
    meta
  }
  
  #--------------------------------------------------#
  # BrainVar: selected lineage and reference periods
  #--------------------------------------------------#
  ref <- read_expression(
    combined1,
    c(ref_lineage_col, ref_period_col)
  )
  
  ref_data <- data.frame(
    profile = rownames(ref),
    lineage = as.character(ref[[ref_lineage_col]]),
    period = period_number(ref[[ref_period_col]]),
    expression = ref$expression,
    stringsAsFactors = FALSE
  )
  
  ref_data <- ref_data[
    !is.na(ref_data$lineage) &
      ref_data$lineage == lineage &
      ref_data$period %in% period_number(periods) &
      is.finite(ref_data$expression),
    ,
    drop = FALSE
  ]
  
  if (!nrow(ref_data)) {
    stop("No BrainVar profiles match the selected lineage and periods.")
  }
  
  #--------------------------------------------------#
  # ASD/CTL: selected lineage, optional period filter
  #--------------------------------------------------#
  overlay <- read_expression(
    combined.agg,
    c(
      overlay_lineage_col,
      diagnosis_col,
      library_col,
      overlay_period_col
    )
  )
  
  overlay_data <- data.frame(
    profile = rownames(overlay),
    library = as.character(overlay[[library_col]]),
    lineage = as.character(overlay[[overlay_lineage_col]]),
    diagnosis = as.character(overlay[[diagnosis_col]]),
    expression = overlay$expression,
    stringsAsFactors = FALSE
  )
  
  if (!is.null(overlay_period_col)) {
    overlay_data$period <- period_number(
      overlay[[overlay_period_col]]
    )
  }
  
  keep <- !is.na(overlay_data$lineage) &
    overlay_data$lineage == lineage &
    overlay_data$diagnosis %in% c(ctrl_label, asd_label) &
    is.finite(overlay_data$expression)
  
  if (!is.null(overlay_period_col) &&
      !is.null(overlay_periods)) {
    keep <- keep &
      overlay_data$period %in% period_number(overlay_periods)
  }
  
  overlay_data <- overlay_data[keep, , drop = FALSE]
  
  ctrl_data <- overlay_data[
    overlay_data$diagnosis == ctrl_label,
    ,
    drop = FALSE
  ]
  
  asd_data <- overlay_data[
    overlay_data$diagnosis == asd_label,
    ,
    drop = FALSE
  ]
  
  if (!nrow(ctrl_data)) {
    stop("No CTL profiles match the selected lineage and periods.")
  }
  if (!nrow(asd_data)) {
    warning("No ASD profiles available; no vertical lines will be drawn.")
  }
  
  #--------------------------------------------------#
  # Pool BrainVar + CTL into one expression density
  #--------------------------------------------------#
  density_data <- rbind(
    data.frame(
      profile = ref_data$profile,
      source = "BrainVar",
      expression = ref_data$expression
    ),
    data.frame(
      profile = ctrl_data$profile,
      source = ctrl_label,
      expression = ctrl_data$expression
    )
  )
  
  if (nrow(density_data) < 2L ||
      length(unique(density_data$expression)) < 2L) {
    stop("Density requires at least two distinct expression values.")
  }
  
  #--------------------------------------------------#
  # Plot pooled density + ASD vertical lines
  #--------------------------------------------------#
  p <- ggplot2::ggplot(
    density_data,
    ggplot2::aes(x = expression)
  ) +
    ggplot2::geom_density(
      fill = density_fill,
      colour = density_color,
      alpha = 0.6,
      linewidth = 0.8,
      adjust = density_adjust
    ) +
    ggplot2::geom_vline(
      data = asd_data,
      ggplot2::aes(
        xintercept = expression,
        colour = diagnosis
      ),
      linewidth = line_width,
      alpha = line_alpha,
      show.legend = TRUE
    ) +
    ggplot2::scale_colour_manual(
      values = diagnosis_colors,
      breaks = asd_label,
      name = "Diagnosis"
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, NA),
      expand = ggplot2::expansion(mult = c(0, 0.05))
    ) +
    ggplot2::coord_cartesian(xlim = x_limits) +
    ggplot2::theme_classic() +
    theme(aspect.ratio = 1/1.5) +
    ggplot2::labs(
      title = if (is.null(gtitle)) {
        paste0(lineage, ": ", gn.name)
      } else {
        gtitle
      },
      subtitle = paste0(
        "Density: BrainVar P",
        paste(period_number(periods), collapse = ", P"),
        " + ", ctrl_label
      ),
      x = "Mean log-normalized expression",
      y = "Density"
    )
  
  list(
    plot = p,
    density_data = density_data,
    reference_data = ref_data,
    overlay_data = overlay_data,
    ctrl_data = ctrl_data,
    asd_data = asd_data
  )
}


plot_expression_density_overlay_point <- function(
    gn.ofi,
    combined1,
    combined.agg,
    lineage,
    gn.name = NULL,
    gtitle = NULL,
    periods = 10:15,
    ref_lineage_col = "lineage",
    ref_period_col = "period",
    overlay_lineage_col = "lineage",
    diagnosis_col = "diagnosis",
    library_col = "library",
    ctrl_label = "CTL",
    asd_label = "ASD",
    overlay_period_col = NULL,
    overlay_periods = periods,
    assay = "RNA",
    layer = "data",
    diagnosis_colors = c(
      CTL = "#0072B2",
      ASD = "#D55E00"
    ),
    density_fill = "grey85",
    density_color = "grey40",
    density_adjust = 1,
    line_width = 0.8,
    point_size = 2,
    x_limits = NULL,
    y_limits = NULL
) {
  genes <- unique(as.character(unlist(gn.ofi, use.names = FALSE)))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  
  if (!length(genes)) stop("Supply at least one gene.")
  if (length(lineage) != 1L || is.na(lineage)) {
    stop("Supply one lineage.")
  }
  if (!asd_label %in% names(diagnosis_colors)) {
    stop("diagnosis_colors must include asd_label.")
  }
  
  if (is.null(gn.name)) {
    gn.name <- paste(genes, collapse = " | ")
  }
  
  period_number <- function(x) {
    suppressWarnings(
      as.numeric(sub("^P", "", as.character(x), ignore.case = TRUE))
    )
  }
  
  read_expression <- function(object, required_cols) {
    meta <- object[[]]
    
    missing_cols <- setdiff(required_cols, colnames(meta))
    if (length(missing_cols)) {
      stop("Missing metadata: ", paste(missing_cols, collapse = ", "))
    }
    
    missing_genes <- setdiff(genes, rownames(object[[assay]]))
    if (length(missing_genes)) {
      stop("Missing genes: ", paste(missing_genes, collapse = ", "))
    }
    
    SeuratObject::DefaultAssay(object) <- assay
    
    if (inherits(object[[assay]], "Assay5")) {
      object <- JoinLayers(object, assay = assay)
    }
    
    expr <- Seurat::FetchData(
      object,
      vars = genes,
      layer = layer,
      clean = FALSE
    )
    
    idx <- match(rownames(meta), rownames(expr))
    if (anyNA(idx)) stop("Expression and metadata do not align.")
    
    meta$expression <- rowMeans(
      as.matrix(expr[idx, genes, drop = FALSE])
    )
    
    meta
  }
  
  #--------------------------------------------------#
  # BrainVar reference: selected lineage and periods
  #--------------------------------------------------#
  ref <- read_expression(
    combined1,
    c(ref_lineage_col, ref_period_col)
  )
  
  ref_data <- data.frame(
    profile = rownames(ref),
    lineage = as.character(ref[[ref_lineage_col]]),
    period = period_number(ref[[ref_period_col]]),
    expression = ref$expression,
    stringsAsFactors = FALSE
  )
  
  ref_data <- ref_data[
    !is.na(ref_data$lineage) &
      ref_data$lineage == lineage &
      ref_data$period %in% period_number(periods) &
      is.finite(ref_data$expression),
    ,
    drop = FALSE
  ]
  
  if (!nrow(ref_data)) {
    stop("No BrainVar profiles match the selected lineage and periods.")
  }
  
  #--------------------------------------------------#
  # ASD/CTL profiles
  #--------------------------------------------------#
  overlay <- read_expression(
    combined.agg,
    c(
      overlay_lineage_col,
      diagnosis_col,
      library_col,
      overlay_period_col
    )
  )
  
  overlay_data <- data.frame(
    profile = rownames(overlay),
    library = as.character(overlay[[library_col]]),
    lineage = as.character(overlay[[overlay_lineage_col]]),
    diagnosis = as.character(overlay[[diagnosis_col]]),
    expression = overlay$expression,
    stringsAsFactors = FALSE
  )
  
  if (!is.null(overlay_period_col)) {
    overlay_data$period <- period_number(
      overlay[[overlay_period_col]]
    )
  }
  
  keep <- !is.na(overlay_data$lineage) &
    overlay_data$lineage == lineage &
    overlay_data$diagnosis %in% c(ctrl_label, asd_label) &
    is.finite(overlay_data$expression)
  
  if (!is.null(overlay_period_col) &&
      !is.null(overlay_periods)) {
    keep <- keep &
      overlay_data$period %in% period_number(overlay_periods)
  }
  
  overlay_data <- overlay_data[keep, , drop = FALSE]
  
  ctrl_data <- overlay_data[
    overlay_data$diagnosis == ctrl_label,
    ,
    drop = FALSE
  ]
  
  asd_data <- overlay_data[
    overlay_data$diagnosis == asd_label,
    ,
    drop = FALSE
  ]
  
  if (!nrow(ctrl_data)) {
    stop("No CTL profiles match the selected lineage and periods.")
  }
  
  #--------------------------------------------------#
  # Pool BrainVar + CTL
  #--------------------------------------------------#
  density_data <- rbind(
    data.frame(
      profile = ref_data$profile,
      source = "BrainVar",
      expression = ref_data$expression
    ),
    data.frame(
      profile = ctrl_data$profile,
      source = ctrl_label,
      expression = ctrl_data$expression
    )
  )
  
  ## only keep brainvar
  density_data <- 
    data.frame(
      profile = ref_data$profile,
      source = "BrainVar",
      expression = ref_data$expression
    )
  
  check_density <- function(x, name) {
    if (length(x) < 2L || length(unique(x)) < 2L) {
      stop(name, " density requires at least two distinct expression values.")
    }
  }
  
  check_density(density_data$expression, "BrainVar + CTL")
  check_density(asd_data$expression, "ASD")
  
  # Use one bandwidth for comparable smoothing of both groups
  pooled_values <- c(density_data$expression, asd_data$expression)
  bandwidth <- stats::bw.nrd0(pooled_values) * density_adjust
  
  if (!is.finite(bandwidth) || bandwidth <= 0) {
    stop("Invalid density bandwidth; check density_adjust and expression.")
  }
  
  grid_from <- min(pooled_values) - 3 * bandwidth
  grid_to <- max(pooled_values) + 3 * bandwidth
  
  ref_density <- stats::density(
    density_data$expression,
    bw = bandwidth,
    from = grid_from,
    to = grid_to,
    n = 1024
  )
  
  asd_density <- stats::density(
    asd_data$expression,
    bw = bandwidth,
    from = grid_from,
    to = grid_to,
    n = 1024
  )
  
  reference_curve <- data.frame(
    expression = ref_density$x,
    density = ref_density$y
  )
  
  asd_curve <- data.frame(
    expression = asd_density$x,
    density = asd_density$y,
    diagnosis = asd_label
  )
  
  # Place each ASD profile on its density curve
  asd_data$density_y <- stats::approx(
    x = asd_density$x,
    y = asd_density$y,
    xout = asd_data$expression,
    rule = 2
  )$y
  
  
  # Two-sided KS test: BrainVar + CTL versus ASD
  ks_result <- stats::ks.test(
    x = density_data$expression,
    y = asd_data$expression,
    alternative = "two.sided",
    exact = FALSE
  )
  
  ks_label <- sprintf(
    "KS test: D = %.3f, p = %s",
    unname(ks_result$statistic),
    format.pval(ks_result$p.value, digits = 3, eps = 1e-16)
  )
  
  #--------------------------------------------------#
  # Plot
  #--------------------------------------------------#
  p <- ggplot2::ggplot() +
    ggplot2::geom_area(
      data = reference_curve,
      ggplot2::aes(x = expression, y = density),
      fill = density_fill,
      alpha = 0.6
    ) +
    ggplot2::geom_line(
      data = reference_curve,
      ggplot2::aes(x = expression, y = density),
      colour = density_color,
      linewidth = line_width
    ) +
    ggplot2::geom_area(
      data = asd_curve,
      ggplot2::aes(x = expression, y = density),
      fill = unname(diagnosis_colors[asd_label]),
      alpha = 0.15
    ) +
    ggplot2::geom_line(
      data = asd_curve,
      ggplot2::aes(
        x = expression,
        y = density,
        colour = diagnosis
      ),
      linewidth = line_width
    ) +
    ggplot2::geom_point(
      data = asd_data,
      ggplot2::aes(
        x = expression,
        y = density_y,
        colour = diagnosis
      ),
      shape = 16,
      size = point_size,
      alpha = 1
    ) +
    
    ggplot2::scale_colour_manual(
      values = diagnosis_colors,
      breaks = asd_label,
      name = "Diagnosis"
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, NA),
      expand = ggplot2::expansion(mult = c(0, 0.05))
    ) +
    ggplot2::coord_cartesian(
      xlim = x_limits,
      ylim = y_limits
    ) +
    ggplot2::theme_classic() +
    ggplot2::labs(
      title = if (is.null(gtitle)) {
        paste0(lineage, ": ", gn.name)
      } else {
        gtitle
      },
      subtitle = "Gray: BrainVar; red: ASD",
      x = "Mean log-normalized expression",
      y = "Density"
    ) +
    ggplot2::annotate(
      "text",
      x = Inf,
      y = Inf,
      label = ks_label,
      hjust = 1.05,
      vjust = 1.5,
      size = 3.5
    ) 
  
  list(
    plot = p,
    density_data = density_data,
    reference_data = ref_data,
    overlay_data = overlay_data,
    ctrl_data = ctrl_data,
    asd_data = asd_data,
    reference_curve = reference_curve,
    asd_curve = asd_curve,
    bandwidth = bandwidth,
    # Add alongside bandwidth = bandwidth
    ks_test = ks_result
  )
}


res <- plot_expression_density_overlay_point(
  gn.ofi = "RARB",
  combined1 = combined1,
  combined.agg = combined.agg,
  lineage = "L4 IT",
  ref_lineage_col = "lineage",
  ref_period_col = "period"
)

res$plot


pdf('result/ASD/N11_evaluate_ASD_gex_with_Bvar_dynamics/Expression_density_bvar_asbaseline_ASD_THRBNRXN3.pdf',
    width = 5, height = 3)
lapply(c('THRB', 'NRXN3', 'RARB'), function(gene){
  res <- plot_expression_density_overlay_point(
    gn.ofi = gene,
    combined1 = combined1,
    combined.agg = combined.agg,
    lineage = "L2/3 IT",
    ref_lineage_col = "lineage",
    ref_period_col = "period"
  )
  
  res$plot
})
dev.off()
