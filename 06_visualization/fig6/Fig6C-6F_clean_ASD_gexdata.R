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



##################################################
## Section: load data
##################################################
combined.all = readRDS('~/wkproject/Publicdata/psychENCODE/asd-psychencode/SeuratObj_from_pegasus_clean2.rds')
combined.all = UpdateSeuratObject(combined.all)

# add subtype
meta.df = data.table::fread('~/wkproject/Publicdata/psychENCODE/asd-psychencode/meta.tsv')
meta.df = meta.df[match(Cells(combined.all), meta.df$Cell_ID),]
combined.all$subtype = meta.df$Subtype

# correct subtype
# Current label -> paper label
subtype_map <- c(
  "BBB_Endo_1"          = "BBB_Endo",
  "BBB_EndoMuralMicro"  = "BBB_MG3",
  "BBB_Pericytes"       = "BBB_Pericyte",
  "BBB_EndoMuralMicro"      = "BBB_SM",
  "OPCS_4"              = "BBB",
  "MG1"              = "MG_1",
  "MG2"              = "MG_2",
  "MG3"              = "MG_3",
  "INT_2_PV_SULF1"      = "INT_2_PV",
  "EXT_5_L56"           = "EXT_5_L6p",
  "EXT_7_L23"           = "EXT_7_L2356",
  "EXT_14_L5B"          = "EXT_14_L5"
)

old <- as.character(combined.all$subtype)
new <- old
matched <- old %in% names(subtype_map)
new[matched] <- unname(subtype_map[old[matched]])

combined.all$subtype_paper <- new

# check subtype labelings
DimPlot(combined.all, group.by = c('subtype_paper'), label = T) 

# add period
library(dplyr)

age <- as.numeric(as.character(combined.all$Age))

combined.all$period <- dplyr::case_when(
  age >= 0   & age < 0.5 ~ "P8",
  age >= 0.5 & age < 1   ~ "P9",
  age >= 1   & age < 6   ~ "P10",
  age >= 6   & age < 12  ~ "P11",
  age >= 12  & age < 20  ~ "P12",
  age >= 20  & age < 40  ~ "P13",
  age >= 40  & age < 60  ~ "P14",
  age >= 60              ~ "P15",
  TRUE ~ NA_character_
)

table(combined.all$Age, combined.all$period, useNA = "ifany")


donor_info <- combined.all@meta.data %>%
  select(
    individualID, Age, period, SexChromosome, Race,
    Diagnosis, COD1, COD2, Clinical,  RIN, PMI, BrainBrank
  ) %>%
  distinct()

donor_info


saveRDS(combined.all@meta.data, file = 'data/ASD/Geschwind_science2022_postnatal_ASD_snRNA_seurat_meta_D260925.rds')
saveRDS(combined.all, file = 'data/ASD/Geschwind_science2022_postnatal_ASD_snRNA_seurat_D260925.rds')


# subset PFC
combined = subset(combined.all, subset = BrainRegion == 'BA9')

donor_info_BA9 <- combined@meta.data %>%
  select(
    individualID, Age, period, SexChromosome, Race,
    Diagnosis, COD1, COD2, Clinical,  RIN, PMI, BrainBrank
  ) %>%
  distinct()

table(donor_info_BA9$period, donor_info_BA9$Diagnosis)



##################################################
## Section: check trend gene sig
##################################################
combined = readRDS('data/ASD/Geschwind_science2022_postnatal_ASD_snRNA_seurat_D260925.rds')
combined = subset(combined, subset = BrainRegion == 'BA9')

donor_info <- combined@meta.data %>%
  select(
    individualID, Age, period, SexChromosome, Race,
    Diagnosis, COD1, COD2, Clinical,  RIN, PMI, BrainBrank
  ) %>%
  distinct()

donor_info
table(donor_info$period, donor_info$Diagnosis)




## set cell type order
Idents(combined) = 'period'
subtype_order = c('EXT_3_L23', 'EXT_6_L23', 'EXT_7_L2356', "EXT_10_L34", "EXT_11_L34",
                  "EXT_1_L4", "EXT_13_L45", "EXT_14_L5", "EXT_2_L56", "EXT_4_L56", "EXT_12_L56", 
                  "EXT_8_L6", "EXT_9_L6", "EXT_5_L6p",
                  "INT_1_KIT", 'INT_2_PV', "INT_3_RELN_NDNF", 'INT_4_VIP_CR', 'INT_5_SST', 'INT_6_PV',
                  'ASTRO_1',        'ASTRO_2' ,       'ASTRO_3', 'OPCS_1', 'OPCS_2', 'OPCS_3', 
                  'ODC_1', 'ODC_2', 'ODC_3', 'MG_1', 'MG_2', 'BBB',        'BBB_Endo',   'BBB_EndoMural',         'BBB_MG3',    'BBB_Pericyte')

# Check for labels in the object that differ from the figure
setdiff(unique(as.character(combined$subtype_paper)), subtype_order)


## check trend gene expression
combined$subtype_paper <- factor(
  as.character(combined$subtype_paper),
  levels = subtype_order
)

DimPlot(combined, group.by = c('subtype_paper', 'Diagnosis', 'period'), label = T) 

combined$period.diag = paste0(combined$period, '_', combined$Diagnosis)
FeaturePlot(combined, 'Trend1', split.by = 'period.diag', order = T)

VlnPlot(combined, 'Trend4', group.by = 'subtype_paper', split.by = 'Diagnosis', idents = 'P10', pt.size = 0)

combined$diag.donor = paste0(combined$Diagnosis, '_', combined$individualID)
VlnPlot(combined, 'Trend4', group.by = 'diag.donor', idents = 'P10', pt.size = 0)

combined.sub = subset(combined, subset = period == 'P10')
FeaturePlot(combined.sub, 'Trend4', split.by = 'diag.donor', order = T)



##################################################
## Section: evaluate expression change under the development context
##################################################
source('../BrainVar2-RNA/script/genemodule/Function_visu_temporalGEX.R')



temporalGEX_with_overlay <- function(
    gn.ofi,
    combined1,
    combined.sub,
    subtypes,
    overlay_lineage = "L2/3 IT",
    gn.name = NULL,
    gtitle = NULL,
    subtype_col = "subtype_paper",
    library_col = "individualID",
    diagnosis_col = "Diagnosis",
    age_col = "Age",
    assay = "RNA",
    scale_factor = 10000,
    min_cells = 10,
    overlay_size = 3,
    diagnosis_colors = c(CTL = "#0072B2", ASD = "#D55E00"),
    lineage_colors = pal.celltype,
    ...
) {
  
  #------------------#
  # Check inputs
  #------------------#
  required <- c(
    subtype_col, library_col, diagnosis_col, age_col
  )
  
  meta <- combined.sub[[]]
  
  missing_cols <- setdiff(required, colnames(meta))
  if (length(missing_cols)) {
    stop(
      "Missing metadata columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  genes <- unique(as.character(gn.ofi))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  
  # Use the same genes in both datasets
  missing_genes <- setdiff(
    genes,
    intersect(
      rownames(combined1[[assay]]),
      rownames(combined.sub[[assay]])
    )
  )
  
  if (length(missing_genes)) {
    stop(
      "Genes must exist in both objects: ",
      paste(missing_genes, collapse = ", ")
    )
  }
  
  if (!length(genes)) {
    stop("Supply at least one gene.")
  }
  
  if (is.null(gn.name)) {
    gn.name <- paste(genes, collapse = "|")
  }
  
  #------------------#
  # Select ASD/control cells
  #------------------#
  cell_meta <- tibble::tibble(
    cell = rownames(meta),
    subtype = as.character(meta[[subtype_col]]),
    library = as.character(meta[[library_col]]),
    diagnosis = as.character(meta[[diagnosis_col]]),
    age_years = suppressWarnings(
      as.numeric(as.character(meta[[age_col]]))
    )
  ) |>
    dplyr::filter(
      subtype %in% subtypes,
      !is.na(library),
      nzchar(library),
      diagnosis %in% names(diagnosis_colors),
      is.finite(age_years),
      age_years >= 0
    )
  
  if (!nrow(cell_meta)) {
    stop("No cells remain after subtype and metadata filtering.")
  }
  
  # Each library must have one diagnosis and age
  checks <- cell_meta |>
    dplyr::group_by(library) |>
    dplyr::summarise(
      n_diagnosis = dplyr::n_distinct(diagnosis),
      n_age = dplyr::n_distinct(age_years),
      .groups = "drop"
    )
  
  if (any(checks$n_diagnosis != 1L | checks$n_age != 1L)) {
    stop("Each LibraryID must have one diagnosis and one age.")
  }
  
  library_meta <- cell_meta |>
    dplyr::group_by(library) |>
    dplyr::summarise(
      diagnosis = dplyr::first(diagnosis),
      age_years = dplyr::first(age_years),
      n_cells = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::filter(n_cells >= min_cells) |>
    dplyr::mutate(
      # Simple IDs preserve the mapping through aggregation
      overlay_id = paste0("pb", dplyr::row_number()),
      pcd = 266 + age_years * 365,
      age = log2(pcd),
      lineage = overlay_lineage
    )
  
  if (!nrow(library_meta)) {
    stop("No libraries meet min_cells.")
  }
  
  cell_meta <- cell_meta |>
    dplyr::inner_join(
      dplyr::select(library_meta, library, overlay_id),
      by = "library"
    )
  
  sub <- subset(combined.sub, cells = cell_meta$cell)
  
  sub$overlay_id <- cell_meta$overlay_id[
    match(colnames(sub), cell_meta$cell)
  ]
  
  #------------------#
  # Aggregate raw counts per library
  #------------------#
  # Aggregate all genes so normalization uses total library counts.
  pb <- Seurat::AggregateExpression(
    object = sub,
    assays = assay,
    group.by = "overlay_id",
    return.seurat = TRUE,
    normalization.method = "LogNormalize",
    scale.factor = scale_factor,
    verbose = FALSE
  )
  
  SeuratObject::DefaultAssay(pb) <- assay
  
  expression <- Seurat::FetchData(
    object = pb,
    vars = genes,
    layer = "data",
    clean = FALSE
  )
  
  # Match the original function's mean across genes
  overlay_data <- library_meta |>
    dplyr::mutate(
      expression = rowMeans(
        as.matrix(
          expression[
            match(overlay_id, rownames(expression)),
            genes,
            drop = FALSE
          ]
        )
      ),
      gene = gn.name
    )
  
  #------------------#
  # Existing BrainVar curve
  #------------------#
  p <- temporalGEX_donorcelltype(
    gn.ofi = genes,
    gn.name = gn.name,
    combined = combined1,
    method = "avg",
    ...
  )
  
  # Support either lineage or majorclass facets
  overlay_data$majorclass <- dplyr::case_when(
    overlay_lineage %in%
      c("L2/3 IT", "L4 IT", "L5 IT", "L6 IT") ~ "IT",
    overlay_lineage %in%
      c("L5 ET", "L5/6 NP", "L6 CT", "L6b") ~ "NonIT",
    overlay_lineage %in%
      c("Sst", "Pvalb", "Lamp5", "Vip") ~ "InN",
    overlay_lineage %in%
      c("Astrocyte", "OPC", "Oligo", "Micro") ~ "Glial",
    TRUE ~ NA_character_
  )
  
  #------------------#
  # Add ASD/control pseudobulk points
  #------------------#
  # Shape 21 allows diagnosis-colored fill and a black border.
  # Fixed fills preserve the existing lineage color scales.
  for (diagnosis_name in names(diagnosis_colors)) {
    
    point_data <- overlay_data[
      overlay_data$diagnosis == diagnosis_name,
      ,
      drop = FALSE
    ]
    
    p <- p +
      ggplot2::geom_point(
        data = point_data,
        ggplot2::aes(
          x = age,
          y = expression,
          shape = diagnosis
        ),
        inherit.aes = FALSE,
        fill = unname(diagnosis_colors[diagnosis_name]),
        colour = "black",
        stroke = 0.6,
        size = overlay_size
      )
  }
  
  # Separate ASD and CTL curves
  # Use a small spline basis because there are few pseudobulk points.
  for (diagnosis_name in names(diagnosis_colors)) {
    
    curve_data <- overlay_data[
      overlay_data$diagnosis == diagnosis_name,
      ,
      drop = FALSE
    ]
    
    curve_data <- curve_data[
      is.finite(curve_data$age) &
        is.finite(curve_data$expression),
      ,
      drop = FALSE
    ]
    
    n_ages <- length(unique(curve_data$age))
    
    if (n_ages >= 3L) {
      
      k <- min(4L, n_ages)
      
      p <- p +
        ggplot2::geom_smooth(
          data = curve_data,
          ggplot2::aes(x = age, y = expression),
          inherit.aes = FALSE,
          method = "gam",
          formula = y ~ s(x, bs = "cs", k = k),
          method.args = list(method = "REML"),
          colour = unname(diagnosis_colors[diagnosis_name]),
          fill = unname(diagnosis_colors[diagnosis_name]),
          se = TRUE,
          alpha = 0.15,
          linewidth = 1
        )
      
    } else if (n_ages == 2L) {
      
      # With only two distinct ages, use a linear fit.
      p <- p +
        ggplot2::geom_smooth(
          data = curve_data,
          ggplot2::aes(x = age, y = expression),
          inherit.aes = FALSE,
          method = "lm",
          formula = y ~ x,
          colour = unname(diagnosis_colors[diagnosis_name]),
          se = FALSE,
          linewidth = 1
        )
    }
  }
  
  p <- p +
    ggplot2::scale_shape_manual(
      name = "Diagnosis",
      values = stats::setNames(
        rep(21, length(diagnosis_colors)),
        names(diagnosis_colors)
      ),
      breaks = names(diagnosis_colors)
    ) +
    ggplot2::guides(
      shape = ggplot2::guide_legend(
        override.aes = list(
          fill = unname(diagnosis_colors),
          colour = "black",
          size = overlay_size
        )
      )
    ) +
    # Restore the diagnosis legend if the original uses NoLegend()
    ggplot2::theme(legend.position = "right") +
    labs(title = ifelse(length(gn.ofi) == 1, paste0(gtitle, ' ', gn.ofi), gtitle))
  
  return(list(
    plot = p,
    overlay_data = overlay_data,
    pseudobulk = pb
  ))
}





# load reannotated combined
combined = readRDS('data/ASD/Geschwind_science2022_postnatal_ASD_snRNA_reprocessed_seurat_D261007.rds')


## check any gene, gene sets, modules
celltype.sel = 'L4 IT'

result <- temporalGEX_with_overlay(
  gn.ofi = intersect(hub.ls$L4IT$T5, rownames(combined.sub)),
  #gn.ofi = "SLIT2",
  #gn.ofi = intersect(genes.ofi, rownames(combined)),
  gtitle = celltype.sel,
  combined1 = combined1,
  combined.sub = combined,
  subtype_col = "predicted.celltype.P10",
  subtypes = c( "L4 IT"),
  overlay_lineage = celltype.sel,
  sel.lineage = celltype.sel,
  facet = TRUE,
  facetby = "lineage",
  point = TRUE,
  shade = TRUE
)

result$plot
result$overlay_data




hub.df <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')
hub.ls <- lapply(hub.df, function(df) {
  
  df <- df[
    !is.na(df$gene_name) & nzchar(as.character(df$gene_name)) &
      !is.na(df$module) & nzchar(as.character(df$module)),
    ,
    drop = FALSE
  ]
  
  lapply(
    split(
      as.character(df$gene_name),
      as.character(df$module)
    ),
    unique
  )
})


## check all modules
celltype.sel <- "Sst"
modules <- paste0("T", 1:5)

result.ls <- setNames(lapply(paste0("T", 1:5), function(module) {
  
  genes <- Reduce(
    intersect,
    list(
      hub.ls$Sst[[module]],
      rownames(combined1[["RNA"]]),
      rownames(combined[["RNA"]])
    )
  )
  
  if (!length(genes)) {
    warning("No shared genes for ", module)
    return(NULL)
  }
  
  message("Plotting ", module)
  
  temporalGEX_with_overlay(
    gn.ofi = genes,
    gtitle = paste(celltype.sel, module),
    combined1 = combined1,
    combined.sub = combined,
    subtypes = c("INT_5_SST"),
    overlay_lineage = celltype.sel,
    sel.lineage = celltype.sel,
    facet = TRUE,
    facetby = "lineage",
    point = TRUE,
    shade = TRUE
  )
  
}), paste0("T", 1:5))

plot.ls <- lapply(result.ls, function(x) {
  if (is.null(x)) NULL else x$plot
})


pdf('result/ASD/N3_ASD_gex/AvgExp_trends_in_ASD_curveplot_SST.pdf', width = 4*4, height = 4*2)
# Display all available plots together
patchwork::wrap_plots(
  Filter(Negate(is.null), plot.ls),
  ncol = 3
)
dev.off()






##################################################
## Section: check given gene for all lineages
##################################################
temporalGEX_with_overlay <- function(
    gn.ofi,
    combined1,
    combined.sub,
    gn.name = NULL,
    gtitle = NULL,
    lineage_map = list(
      "L2/3 IT" = c("EXT_3_L23", "EXT_6_L23"),
      "L4 IT" = "EXT_1_L4",
      "L5 IT" = "EXT_14_L5",
      "L6 IT" = c("EXT_8_L6", "EXT_9_L6"),
      "Pvalb" = c("INT_2_PV", "INT_6_PV"),
      "Vip" = "INT_4_VIP_CR",
      "Sst" = "INT_5_SST",
      "Astrocyte" = c("ASTRO_1", "ASTRO_2", "ASTRO_3"),
      "OPC" = c("OPCS_1", "OPCS_2", "OPCS_3"),
      "Oligo" = c("ODC_1", "ODC_2", "ODC_3"),
      "Micro" = c("MG_1", "MG_2")
    ),
    subtype_col = "subtype_paper",
    library_col = "individualID",
    diagnosis_col = "Diagnosis",
    age_col = "Age",
    assay = "RNA",
    scale_factor = 10000,
    min_cells = 10,
    overlay_size = 2,
    diagnosis_colors = c(CTL = "#0072B2", ASD = "#D55E00"),
    addperiod = TRUE,
    dash.brief = TRUE,
    shade = TRUE,
    point = TRUE,
    overlay_curves = TRUE,
    ncol = 3
) {
  
  #------------------#
  # Validate inputs
  #------------------#
  meta <- combined.sub[[]]
  required <- c(subtype_col, library_col, diagnosis_col, age_col)
  
  missing_cols <- setdiff(required, colnames(meta))
  if (length(missing_cols)) {
    stop("Missing metadata: ", paste(missing_cols, collapse = ", "))
  }
  
  genes <- unique(as.character(gn.ofi))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  if (!length(genes)) stop("Supply at least one gene.")
  
  shared_genes <- intersect(
    rownames(combined1[[assay]]),
    rownames(combined.sub[[assay]])
  )
  
  missing_genes <- setdiff(genes, shared_genes)
  if (length(missing_genes)) {
    stop(
      "Genes absent from one or both objects: ",
      paste(missing_genes, collapse = ", ")
    )
  }
  
  if (is.null(gn.name)) gn.name <- paste(genes, collapse = "|")
  
  # Avoid ifelse() with a NULL title
  plot_title <- if (is.null(gtitle)) gn.name else gtitle
  
  lineages <- names(lineage_map)
  
  mapping <- dplyr::bind_rows(lapply(lineages, function(lin) {
    tibble::tibble(
      subtype = lineage_map[[lin]],
      lineage = lin
    )
  }))
  
  if (anyDuplicated(mapping$subtype)) {
    stop("Each subtype must map to only one lineage.")
  }
  
  #------------------#
  # Annotate selected cells
  #------------------#
  cell_meta <- tibble::tibble(
    cell = rownames(meta),
    library = as.character(meta[[library_col]]),
    subtype = as.character(meta[[subtype_col]]),
    diagnosis = as.character(meta[[diagnosis_col]]),
    age_years = suppressWarnings(
      as.numeric(as.character(meta[[age_col]]))
    )
  ) |>
    dplyr::inner_join(mapping, by = "subtype") |>
    dplyr::filter(
      !is.na(library),
      nzchar(library),
      diagnosis %in% names(diagnosis_colors),
      is.finite(age_years),
      age_years >= 0
    )
  
  if (!nrow(cell_meta)) stop("No cells match the selected lineages.")
  
  checks <- cell_meta |>
    dplyr::group_by(library) |>
    dplyr::summarise(
      n_diagnosis = dplyr::n_distinct(diagnosis),
      n_age = dplyr::n_distinct(age_years),
      .groups = "drop"
    )
  
  if (any(checks$n_diagnosis != 1L | checks$n_age != 1L)) {
    stop("Each ", library_col, " must have one diagnosis and age.")
  }
  
  # One pseudobulk profile per donor and lineage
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
      overlay_id = paste0("pb", dplyr::row_number()),
      pcd = 266 + age_years * 365,
      age = log2(pcd)
    )
  
  if (!nrow(sample_meta)) stop("No donor-lineage groups meet min_cells.")
  
  cell_meta <- cell_meta |>
    dplyr::inner_join(
      dplyr::select(sample_meta, library, lineage, overlay_id),
      by = c("library", "lineage")
    )
  
  sub <- subset(combined.sub, cells = cell_meta$cell)
  sub$overlay_id <- cell_meta$overlay_id[
    match(colnames(sub), cell_meta$cell)
  ]
  
  #------------------#
  # Aggregate all genes, then normalize
  #------------------#
  pb <- Seurat::AggregateExpression(
    object = sub,
    assays = assay,
    group.by = "overlay_id",
    return.seurat = TRUE,
    normalization.method = "LogNormalize",
    scale.factor = scale_factor,
    verbose = FALSE
  )
  
  SeuratObject::DefaultAssay(pb) <- assay
  
  expression_df <- Seurat::FetchData(
    pb,
    vars = genes,
    layer = "data",
    clean = FALSE
  )
  
  idx <- match(sample_meta$overlay_id, rownames(expression_df))
  if (anyNA(idx)) stop("Could not match pseudobulk profiles to metadata.")
  
  overlay_data <- sample_meta
  overlay_data$expression <- rowMeans(
    as.matrix(expression_df[idx, genes, drop = FALSE])
  )
  overlay_data$lineage <- factor(
    overlay_data$lineage,
    levels = lineages
  )
  overlay_data$gene <- gn.name
  
  #------------------#
  # BrainVar curves: selected lineages, colored gray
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
  
  # Filter the main plotting data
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
  
  # Filter layer-specific data, including period annotations
  for (i in seq_along(p$layers)) {
    p$layers[[i]]$data <- keep_lineages(p$layers[[i]]$data)
  }
  
  p <- p +
    ggplot2::facet_wrap(
      ggplot2::vars(lineage),
      ncol = ncol,
      drop = FALSE
    ) +
    ggplot2::scale_colour_manual(
      values = stats::setNames(rep("gray50", length(lineages)), lineages),
      guide = "none"
    ) +
    ggplot2::scale_fill_manual(
      values = stats::setNames(rep("gray75", length(lineages)), lineages),
      guide = "none"
    )
  
  #------------------#
  # ASD/control curves within each lineage
  #------------------#
  if (overlay_curves) {
    for (lin in lineages) {
      for (diag in names(diagnosis_colors)) {
        
        curve_data <- overlay_data[
          overlay_data$lineage == lin &
            overlay_data$diagnosis == diag &
            is.finite(overlay_data$expression),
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
            linewidth = 0.8
          )
      }
    }
  }
  
  # Points drawn after curves to keep them visible
  for (diag in names(diagnosis_colors)) {
    p <- p +
      ggplot2::geom_point(
        data = overlay_data[
          overlay_data$diagnosis == diag, , drop = FALSE
        ],
        ggplot2::aes(
          x = age,
          y = expression,
          shape = diagnosis
        ),
        inherit.aes = FALSE,
        fill = unname(diagnosis_colors[diag]),
        colour = "black",
        stroke = 0.4,
        size = overlay_size
      )
  }
  
  p <- p +
    ggplot2::scale_shape_manual(
      name = "Diagnosis",
      values = stats::setNames(
        rep(21, length(diagnosis_colors)),
        names(diagnosis_colors)
      ),
      limits = names(diagnosis_colors),
      drop = FALSE
    ) +
    ggplot2::guides(
      colour = "none",
      fill = "none",
      shape = ggplot2::guide_legend(
        override.aes = list(
          fill = unname(diagnosis_colors),
          colour = "black",
          size = 3
        )
      )
    ) +
    ggplot2::theme(legend.position = "right") +
    ggplot2::labs(
      title = plot_title,
      y = "Mean log-normalized expression"
    )
  
  list(
    plot = p,
    overlay_data = overlay_data,
    pseudobulk = pb,
    lineage_map = lineage_map
  )
}



result <- temporalGEX_with_overlay(
  gn.ofi = "THRB",
  combined1 = combined1,
  combined.sub = combined
)

result$plot

genes <- Reduce(
  intersect,
  list(
    setdiff(gene.asd, genes.ofi),
    rownames(combined1[["RNA"]]),
    rownames(combined[["RNA"]])
  )
)

pdf('result/ASD/N3_ASD_gex/BVar_dynamic_curveplot_ASDriskgenes_notwithRATHtarget.pdf', width = 8, height = 8)
genes %>% map(~{
  result <- temporalGEX_with_overlay(
    gn.ofi = .x,
    combined1 = combined1,
    combined.sub = combined
  )
  
  result$plot
})
dev.off()



result <- temporalGEX_with_overlay(
  gn.ofi = genes,
  gtitle = "ASD risk genes+RATHregulons",
  combined1 = combined1,
  combined.sub = combined
)

result$plot



##################################################
## Section: chek RA/TH target genes and ASD, vln plot
##################################################
library(Seurat)
library(ggplot2)
library(patchwork)

# Visible gene labels in the network, plus SLIT2 from your example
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

save_gene_vln_pdf <- function(
    combined,
    genes,
    file = "result/ASD/N3_ASD_gex/GRN_genes_P10_P14_violin.pdf",
    periods = paste0("P", 10:14),
    subtype_col = "subtype_paper",
    period_col = "period",
    diagnosis_col = "Diagnosis",
    assay = "RNA",
    subtype_levels = NULL,
    diagnosis_colors = c(CTL = "#0072B2", ASD = "#D55E00"),
    width = 18,
    height = 15
) {
  
  meta <- combined[[]]
  
  required <- c(subtype_col, period_col, diagnosis_col)
  if (!all(required %in% colnames(meta))) {
    stop("Missing metadata: ",
         paste(setdiff(required, colnames(meta)), collapse = ", "))
  }
  
  cells <- rownames(meta)[
    !is.na(meta[[period_col]]) &
      meta[[period_col]] %in% periods &
      !is.na(meta[[subtype_col]]) &
      meta[[diagnosis_col]] %in% names(diagnosis_colors)
  ]
  
  if (!length(cells)) {
    stop("No cells found for the selected periods and diagnoses.")
  }
  
  obj <- subset(combined, cells = cells)
  DefaultAssay(obj) <- assay
  
  genes <- unique(as.character(genes))
  missing_genes <- setdiff(genes, rownames(obj[[assay]]))
  
  if (length(missing_genes)) {
    message("Skipping genes absent from ", assay, ": ",
            paste(missing_genes, collapse = ", "))
  }
  
  genes <- intersect(genes, rownames(obj[[assay]]))
  if (!length(genes)) stop("No requested genes found.")
  
  # Preserve a consistent subtype order across periods
  if (is.null(subtype_levels)) {
    original <- meta[[subtype_col]]
    observed <- unique(as.character(obj[[]][[subtype_col]]))
    
    subtype_levels <- if (is.factor(original)) {
      levels(original)[levels(original) %in% observed]
    } else {
      sort(observed)
    }
  }
  
  obj[[subtype_col]] <- factor(
    obj[[]][[subtype_col]],
    levels = subtype_levels
  )
  
  obj[[diagnosis_col]] <- factor(
    obj[[]][[diagnosis_col]],
    levels = names(diagnosis_colors)
  )
  
  # Subset each period once
  period_objects <- setNames(lapply(periods, function(pr) {
    cells_pr <- colnames(obj)[obj[[]][[period_col]] %in% pr]
    if (!length(cells_pr)) return(NULL)
    subset(obj, cells = cells_pr)
  }), periods)
  
  grDevices::pdf(
    file = file,
    width = width,
    height = height,
    onefile = TRUE
  )
  on.exit(grDevices::dev.off(), add = TRUE)
  
  for (gene in genes) {
    
    message("Plotting: ", gene)
    
    # Same y-axis range for all five periods within this gene
    values <- FetchData(
      obj,
      vars = gene,
      layer = "data",
      clean = FALSE
    )[[gene]]
    
    ymax <- max(values, na.rm = TRUE)
    if (!is.finite(ymax) || ymax <= 0) ymax <- 1
    ymax <- ymax * 1.05
    
    plots <- lapply(periods, function(pr) {
      
      obj_pr <- period_objects[[pr]]
      
      if (is.null(obj_pr)) {
        return(
          ggplot() +
            theme_void() +
            labs(title = paste(pr, "— no cells"))
        )
      }
      
      VlnPlot(
        object = obj_pr,
        features = gene,
        assay = assay,
        layer = "data",
        group.by = subtype_col,
        split.by = diagnosis_col,
        split.plot = FALSE,
        cols = unname(diagnosis_colors),
        pt.size = 0,
        adjust = 1,
        y.max = ymax,
        add.noise = FALSE
      ) +
        scale_x_discrete(limits = subtype_levels, drop = FALSE) +
        labs(
          title = pr,
          x = NULL,
          y = "Log-normalized expression"
        ) +
        theme(
          axis.text.x = element_text(
            angle = 45, hjust = 1, size = 9
          ),
          plot.title = element_text(face = "bold", size = 12),
          legend.title = element_blank()
        )
    })
    
    page <- wrap_plots(plots, ncol = 1, guides = "collect") +
      plot_annotation(
        title = gene,
        theme = theme(
          plot.title = element_text(
            size = 18, face = "bold", hjust = 0.5
          )
        )
      )
    
    page <- page & theme(legend.position = "right")
    print(page)
  }
  
  invisible(list(
    file = file,
    plotted_genes = genes,
    missing_genes = missing_genes
  ))
}

# Save one multipage PDF
output <- save_gene_vln_pdf(
  combined = combined,
  genes = genes.ofi,
  file = "GRN_genes_P10_P14_violin.pdf"
)


combined = AddModuleScore(combined, features = list(genes.ofi), name = 'RATHregulon')


## gene module by sc
gene_sets <- lapply(hub.ls[paste0("T", 1:5)], function(genes) {
  intersect(unique(genes), rownames(combined[["RNA"]]))
})

# Check how many genes from each set are present
sapply(gene_sets, length)

if (any(lengths(gene_sets) == 0)) {
  stop("At least one gene set has no genes in the RNA assay.")
}

combined <- AddModuleScore(
  object = combined,
  features = gene_sets,
  assay = "RNA",
  name = "Trend"
)

combined.sub = subset(combined, subset = period == 'P10' & subtype_paper %in% c("EXT_3_L23", "EXT_6_L23"))
VlnPlot(combined.sub, 'SLIT2', group.by = 'diag.donor',  pt.size = 0)


VlnPlot(combined, 'RATHregulon1', group.by = 'subtype_paper', split.by = 'Diagnosis',  pt.size = 0, idents = 'P12')
