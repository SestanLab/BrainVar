get_top_hormone_union <- function(
    strength_mat,
    n = 4,
    celltypes = NULL,
    decreasing = TRUE
) {
  
  ## Validate input
  strength_mat <- as.matrix(strength_mat)
  
  if (is.null(rownames(strength_mat)) ||
      is.null(colnames(strength_mat))) {
    stop(
      "strength_mat must have cell-type row names and hormone column names."
    )
  }
  
  if (!is.numeric(n) || length(n) != 1 || n < 1) {
    stop("n must be one positive integer.")
  }
  
  n <- as.integer(n)
  
  ## Select cell types
  if (is.null(celltypes)) {
    celltypes_use <- rownames(strength_mat)
  } else {
    missing_celltypes <- setdiff(
      celltypes,
      rownames(strength_mat)
    )
    
    if (length(missing_celltypes) > 0) {
      warning(
        paste0(
          "These cell types were not found and will be skipped: ",
          paste(missing_celltypes, collapse = ", ")
        )
      )
    }
    
    celltypes_use <- celltypes[
      celltypes %in% rownames(strength_mat)
    ]
  }
  
  if (length(celltypes_use) == 0) {
    stop("No selected cell types were found in strength_mat.")
  }
  
  ## N cannot exceed the number of available hormones
  n_use <- min(
    n,
    ncol(strength_mat)
  )
  
  ## Retrieve top-N hormones independently for every cell type
  top_hormone_list <- lapply(
    celltypes_use,
    function(celltype) {
      
      values <- strength_mat[
        celltype,
        ,
        drop = TRUE
      ]
      
      ## Remove missing/non-finite values
      values <- values[
        is.finite(values)
      ]
      
      if (length(values) == 0) {
        return(character(0))
      }
      
      ## Sort by hormone strength
      values <- sort(
        values,
        decreasing = decreasing
      )
      
      ## Return the top-N hormone names
      names(values)[
        seq_len(
          min(n_use, length(values))
        )
      ]
    }
  )
  
  names(top_hormone_list) <- celltypes_use
  
  ## Union of top hormones across all selected cell types
  top_hormone_union <- unique(
    unlist(
      top_hormone_list,
      use.names = FALSE
    )
  )
  
  return(top_hormone_union)
}

calculate_hormone_strength <- function(
    object,
    hormone_receptors,
    celltype_col,
    celltypes = NULL,
    assay = "RNA",
    layer = "data",
    score_method = c("sum", "mean")
) {
  
  score_method <- match.arg(score_method)
  
  ##########################################################
  ## 1. Validate inputs
  ##########################################################
  
  if (!inherits(object, "Seurat")) {
    stop("object must be a Seurat object.")
  }
  
  if (!celltype_col %in% colnames(object@meta.data)) {
    stop(
      paste0(
        "Metadata column '",
        celltype_col,
        "' was not found."
      )
    )
  }
  
  assays_available <- names(object@assays)
  
  if (!assay %in% assays_available) {
    stop(
      paste0(
        "Assay '",
        assay,
        "' was not found. Available assays: ",
        paste(assays_available, collapse = ", ")
      )
    )
  }
  
  if (!is.list(hormone_receptors) ||
      is.null(names(hormone_receptors))) {
    stop("hormone_receptors must be a named list.")
  }
  
  ##########################################################
  ## 2. Clean receptor list
  ##########################################################
  
  hormone_receptors <- lapply(
    hormone_receptors,
    function(x) {
      x <- trimws(as.character(x))
      x <- x[!is.na(x) & x != ""]
      unique(x)
    }
  )
  
  hormone_receptors <- hormone_receptors[
    lengths(hormone_receptors) > 0
  ]
  
  if (length(hormone_receptors) == 0) {
    stop("No receptor genes remain after cleaning.")
  }
  
  
  ##########################################################
  ## 3. Select cell types
  ##########################################################
  
  celltypes_available <- unique(
    as.character(object@meta.data[[celltype_col]])
  )
  
  if (is.null(celltypes)) {
    celltypes_use <- celltypes_available
  } else {
    missing_celltypes <- setdiff(
      celltypes,
      celltypes_available
    )
    
    if (length(missing_celltypes) > 0) {
      warning(
        paste0(
          "These cell types were not found and will be skipped: ",
          paste(missing_celltypes, collapse = ", ")
        )
      )
    }
    
    celltypes_use <- celltypes[
      celltypes %in% celltypes_available
    ]
  }
  
  if (length(celltypes_use) == 0) {
    stop("No requested cell types were found.")
  }
  
  
  ##########################################################
  ## 4. Subset object
  ##########################################################
  
  cells_use <- rownames(object@meta.data)[
    as.character(object@meta.data[[celltype_col]]) %in%
      celltypes_use
  ]
  
  object_use <- subset(
    object,
    cells = cells_use
  )
  
  DefaultAssay(object_use) <- assay
  
  object_use@meta.data[[celltype_col]] <- factor(
    as.character(object_use@meta.data[[celltype_col]]),
    levels = celltypes_use
  )
  
  
  ##########################################################
  ## 5. Keep receptor genes present in the assay
  ##########################################################
  
  genes_available <- rownames(
    object_use[[assay]]
  )
  
  hormone_receptors_use <- lapply(
    hormone_receptors,
    intersect,
    y = genes_available
  )
  
  hormone_receptors_use <- hormone_receptors_use[
    lengths(hormone_receptors_use) > 0
  ]
  
  if (length(hormone_receptors_use) == 0) {
    stop(
      "None of the receptor genes were found in the assay."
    )
  }
  
  receptor_genes <- unique(
    unlist(
      hormone_receptors_use,
      use.names = FALSE
    )
  )
  
  
  ##########################################################
  ## 6. Average receptor expression by cell type
  ##########################################################
  
  avg_exp <- AverageExpression(
    object = object_use,
    assays = assay,
    features = receptor_genes,
    group.by = celltype_col,
    layer = layer,
    exponentiate = FALSE,
    verbose = FALSE
  )[[assay]]
  
  avg_exp <- as.matrix(avg_exp)
  
  
  ##########################################################
  ## 7. Restore cell-type names and order
  ##########################################################
  
  matched_index <- match(
    make.names(celltypes_use),
    make.names(colnames(avg_exp))
  )
  
  keep_celltypes <- !is.na(matched_index)
  
  if (!any(keep_celltypes)) {
    stop(
      "Could not match AverageExpression columns to cell types."
    )
  }
  
  celltypes_use <- celltypes_use[keep_celltypes]
  
  avg_exp <- avg_exp[
    ,
    matched_index[keep_celltypes],
    drop = FALSE
  ]
  
  colnames(avg_exp) <- celltypes_use
  
  
  ##########################################################
  ## 8. Calculate hormone strength
  ##########################################################
  
  score_function <- switch(
    score_method,
    sum = colSums,
    mean = colMeans
  )
  
  strength_mat <- sapply(
    names(hormone_receptors_use),
    function(hormone) {
      
      genes <- hormone_receptors_use[[hormone]]
      
      receptor_exp <- avg_exp[
        genes,
        ,
        drop = FALSE
      ]
      
      score_function(
        receptor_exp,
        na.rm = TRUE
      )
    }
  )
  
  if (is.null(dim(strength_mat))) {
    strength_mat <- matrix(
      strength_mat,
      ncol = 1,
      dimnames = list(
        colnames(avg_exp),
        names(hormone_receptors_use)
      )
    )
  }
  
  strength_mat <- as.matrix(strength_mat)
  
  rownames(strength_mat) <- colnames(avg_exp)
  colnames(strength_mat) <- names(hormone_receptors_use)
  
  strength_mat[!is.finite(strength_mat)] <- NA_real_
  
  return(strength_mat)
}

plot_hormone_strength_heatmap <- function(
    strength_mat,
    hormones = NULL,
    celltypes = NULL,
    celltype_class = NULL,
    cluster_hormones = TRUE,
    cluster_celltypes = FALSE,
    scale_by = c("none", "row", "column"),
    low_color = "grey90",
    high_color = "#0072B2",
    z_low_color = "#2166AC",
    z_mid_color = "white",
    z_high_color = "#B2182B",
    z_limit = 2,
    row_gap_mm = 3,
    legend_title = "Hormone\nstrength"
) {
  
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  
  scale_by <- match.arg(scale_by)
  
  ##########################################################
  ## 1. Validate input matrix
  ##########################################################
  
  strength_mat <- as.matrix(strength_mat)
  
  if (is.null(rownames(strength_mat)) ||
      is.null(colnames(strength_mat))) {
    stop(
      "strength_mat must have cell types as row names ",
      "and hormones as column names."
    )
  }
  
  if (!is.numeric(strength_mat)) {
    stop("strength_mat must be a numeric matrix.")
  }
  
  
  ##########################################################
  ## 2. Select cell types
  ##########################################################
  
  if (is.null(celltypes)) {
    
    celltypes_use <- rownames(strength_mat)
    
  } else {
    
    missing_celltypes <- setdiff(
      celltypes,
      rownames(strength_mat)
    )
    
    if (length(missing_celltypes) > 0) {
      warning(
        paste0(
          "These cell types were not found and will be skipped: ",
          paste(missing_celltypes, collapse = ", ")
        )
      )
    }
    
    celltypes_use <- celltypes[
      celltypes %in% rownames(strength_mat)
    ]
  }
  
  if (length(celltypes_use) == 0) {
    stop("No selected cell types were found.")
  }
  
  
  ##########################################################
  ## 3. Select hormone pathways
  ##########################################################
  
  if (is.null(hormones)) {
    
    hormones_use <- colnames(strength_mat)
    
  } else {
    
    missing_hormones <- setdiff(
      hormones,
      colnames(strength_mat)
    )
    
    if (length(missing_hormones) > 0) {
      warning(
        paste0(
          "These hormones were not found and will be skipped: ",
          paste(missing_hormones, collapse = ", ")
        )
      )
    }
    
    hormones_use <- hormones[
      hormones %in% colnames(strength_mat)
    ]
  }
  
  if (length(hormones_use) == 0) {
    stop("No selected hormone pathways were found.")
  }
  
  
  ##########################################################
  ## 4. Subset matrix
  ##########################################################
  
  heatmap_mat <- strength_mat[
    celltypes_use,
    hormones_use,
    drop = FALSE
  ]
  
  
  ##########################################################
  ## 5. Scale matrix
  ##########################################################
  
  if (scale_by == "row") {
    
    ## Scale each cell type across hormone pathways
    heatmap_mat <- t(
      scale(
        t(heatmap_mat)
      )
    )
    
    heatmap_mat[!is.finite(heatmap_mat)] <- 0
    
    heatmap_name <- "Cell-type\nZ-score"
    
  } else if (scale_by == "column") {
    
    ## Scale each hormone across cell types
    heatmap_mat <- scale(
      heatmap_mat,
      center = TRUE,
      scale = TRUE
    )
    
    heatmap_mat <- as.matrix(heatmap_mat)
    heatmap_mat[!is.finite(heatmap_mat)] <- 0
    
    heatmap_name <- "Hormone\nZ-score"
    
  } else {
    
    heatmap_name <- legend_title
  }
  
  
  ##########################################################
  ## 6. Define color function
  ##########################################################
  
  if (scale_by %in% c("row", "column")) {
    
    ## Symmetric color range for Z-scores
    observed_limit <- max(
      abs(heatmap_mat),
      na.rm = TRUE
    )
    
    if (!is.finite(observed_limit) || observed_limit == 0) {
      observed_limit <- 1
    }
    
    display_limit <- min(
      z_limit,
      observed_limit
    )
    
    col_fun <- colorRamp2(
      c(
        -display_limit,
        0,
        display_limit
      ),
      c(
        z_low_color,
        z_mid_color,
        z_high_color
      )
    )
    
  } else {
    
    raw_values <- heatmap_mat[
      is.finite(heatmap_mat)
    ]
    
    if (length(raw_values) == 0) {
      stop(
        "The selected heatmap matrix contains no finite values."
      )
    }
    
    value_min <- min(
      raw_values,
      na.rm = TRUE
    )
    
    value_max <- max(
      raw_values,
      na.rm = TRUE
    )
    
    if (value_min == value_max) {
      value_max <- value_min + 1e-6
    }
    
    col_fun <- colorRamp2(
      c(value_min, value_max),
      c(low_color, high_color)
    )
  }
  
  
  ##########################################################
  ## 7. Optional cell-type split
  ##########################################################
  
  row_split <- NULL
  
  if (!is.null(celltype_class)) {
    
    if (is.null(names(celltype_class))) {
      stop(
        "celltype_class must be a named vector, with cell ",
        "types as names and major classes as values."
      )
    }
    
    row_split <- celltype_class[
      rownames(heatmap_mat)
    ]
    
    missing_class <- is.na(row_split)
    
    if (any(missing_class)) {
      warning(
        paste0(
          "These cell types have no major-class assignment ",
          "and will be removed: ",
          paste(
            rownames(heatmap_mat)[missing_class],
            collapse = ", "
          )
        )
      )
      
      heatmap_mat <- heatmap_mat[
        !missing_class,
        ,
        drop = FALSE
      ]
      
      row_split <- row_split[
        !missing_class
      ]
    }
    
    if (nrow(heatmap_mat) == 0) {
      stop(
        "No cell types remain after applying celltype_class."
      )
    }
    
    ## Preserve the class order supplied in celltype_class
    class_order <- unique(
      as.character(
        celltype_class[
          celltypes_use
        ]
      )
    )
    
    class_order <- class_order[
      !is.na(class_order) &
        class_order %in% row_split
    ]
    
    row_split <- factor(
      row_split,
      levels = class_order
    )
  }
  
  
  ##########################################################
  ## 8. Draw heatmap
  ##########################################################
  
  ht <- Heatmap(
    heatmap_mat,
    
    name = heatmap_name,
    
    row_split = row_split,
    
    cluster_rows = cluster_celltypes,
    cluster_columns = cluster_hormones,
    
    row_gap = unit(
      row_gap_mm,
      "mm"
    ),
    
    show_row_names = TRUE,
    show_column_names = TRUE,
    
    row_names_side = "left",
    row_names_gp = gpar(
      fontsize = 10
    ),
    
    column_names_rot = 45,
    column_names_gp = gpar(
      fontsize = 10
    ),
    
    row_title = NULL,
    column_title = "Hormone pathway",
    
    ## No grid lines
    rect_gp = gpar(
      col = NA,
      lwd = 0
    ),
    
    col = col_fun,
    na_col = "grey95",
    
    heatmap_legend_param = list(
      title = heatmap_name
    )
  )
  
  draw(
    ht,
    heatmap_legend_side = "right"
  )
  
  invisible(
    list(
      heatmap = ht,
      matrix = heatmap_mat
    )
  )
}

splitdotplot <- function(
    object,
    hormone_list,
    hormone_receptors,
    celltype_col = NULL,
    assay = NULL,
    exn = c(
      "L2/3 IT", "L4 IT", "L5 IT","L6 IT",
      "L5 ET", "L5/6 NP", "L6 CT", "L6b"
    ),
    inn = c(

      "MGE-Immature", "Pvalb", "Sst",  "Chandelier" , 
      "CGE-Immature",  "Lamp5", "Vip", "Sncg", "Pax6" 
    ),
    others = c(
      "gIP", "Astrocyte", "OPC", "Oligo",
      "Micro", "Immune" ,  "Endo",  "PC",  "SMC",  "VLMC"
    ),
    dot_scale = 4,
    low_color = "grey90",
    high_color = "#0072B2",
    color_min = NULL,
    color_max = NULL,
    facet_hormone = TRUE
) {
  
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(tibble)
  
  ############################################################
  ## 1. Validate inputs
  ############################################################
  
  if (!inherits(object, "Seurat")) {
    stop("object must be a Seurat object.")
  }
  
  if (!is.list(hormone_receptors) ||
      is.null(names(hormone_receptors))) {
    stop("hormone_receptors must be a named list.")
  }
  
  hormone_list <- unique(
    trimws(
      as.character(hormone_list)
    )
  )
  
  hormone_list <- hormone_list[
    !is.na(hormone_list) &
      hormone_list != ""
  ]
  
  if (length(hormone_list) == 0) {
    stop("hormone_list is empty.")
  }
  
  if (!is.null(celltype_col) &&
      !celltype_col %in% colnames(object@meta.data)) {
    stop(
      paste0(
        "Metadata column '",
        celltype_col,
        "' was not found."
      )
    )
  }
  
  if (!is.null(assay)) {
    
    assays_available <- names(object@assays)
    
    if (!assay %in% assays_available) {
      stop(
        paste0(
          "Assay '",
          assay,
          "' was not found. Available assays: ",
          paste(assays_available, collapse = ", ")
        )
      )
    }
    
    DefaultAssay(object) <- assay
  }
  
  
  ############################################################
  ## 2. Match selected hormones
  ############################################################
  
  missing_hormones <- setdiff(
    hormone_list,
    names(hormone_receptors)
  )
  
  if (length(missing_hormones) > 0) {
    warning(
      paste0(
        "These hormones were not found and will be skipped: ",
        paste(missing_hormones, collapse = ", ")
      )
    )
  }
  
  hormone_use <- hormone_list[
    hormone_list %in% names(hormone_receptors)
  ]
  
  if (length(hormone_use) == 0) {
    stop(
      "None of the requested hormones were found in hormone_receptors."
    )
  }
  
  
  ############################################################
  ## 3. Clean selected hormone-receptor lists
  ############################################################
  
  receptor_list <- hormone_receptors[
    hormone_use
  ]
  
  receptor_list <- lapply(
    receptor_list,
    function(x) {
      
      x <- trimws(
        as.character(x)
      )
      
      x <- x[
        !is.na(x) &
          x != ""
      ]
      
      unique(x)
    }
  )
  
  receptor_list <- receptor_list[
    lengths(receptor_list) > 0
  ]
  
  if (length(receptor_list) == 0) {
    stop(
      "No receptor genes remain for the selected hormones."
    )
  }
  
  
  ############################################################
  ## 4. Build hormone-receptor mapping table
  ##
  ## A receptor is allowed to occur in multiple hormone rows.
  ############################################################
  
  receptor_map <- tibble(
    hormone = rep(
      names(receptor_list),
      lengths(receptor_list)
    ),
    
    receptor = unlist(
      receptor_list,
      use.names = FALSE
    )
  ) %>%
    distinct(
      hormone,
      receptor
    )
  
  if (nrow(receptor_map) == 0) {
    stop("The hormone-receptor mapping table is empty.")
  }
  
  
  ############################################################
  ## 5. Keep receptor genes present in the Seurat object
  ############################################################
  
  genes_available <- rownames(object)
  
  missing_receptors <- setdiff(
    unique(receptor_map$receptor),
    genes_available
  )
  
  if (length(missing_receptors) > 0) {
    warning(
      paste0(
        "These receptor genes were not found and will be skipped: ",
        paste(missing_receptors, collapse = ", ")
      )
    )
  }
  
  receptor_map <- receptor_map %>%
    filter(
      receptor %in% genes_available
    )
  
  if (nrow(receptor_map) == 0) {
    stop(
      "None of the selected receptor genes were found in the object."
    )
  }
  
  ## Preserve requested hormone order
  receptor_map$hormone <- factor(
    receptor_map$hormone,
    levels = hormone_use
  )
  
  receptor_map <- receptor_map %>%
    arrange(
      hormone
    )
  
  ## Receptor order within each hormone follows the input list
  receptor_map$receptor_order <- seq_len(
    nrow(receptor_map)
  )
  
  
  ############################################################
  ## 6. Run Seurat DotPlot using unique receptor genes only
  ############################################################
  
  unique_receptors <- unique(
    receptor_map$receptor
  )
  
  dotplot_args <- list(
    object = object,
    features = unique_receptors,
    dot.scale = dot_scale
  )
  
  if (!is.null(celltype_col)) {
    dotplot_args$group.by <- celltype_col
  }
  
  p0 <- do.call(
    Seurat::DotPlot,
    dotplot_args
  )
  
  dot_df_base <- p0$data %>%
    mutate(
      receptor = as.character(features.plot),
      id = as.character(id)
    )
  
  
  ############################################################
  ## 7. Join DotPlot data to hormone-receptor mapping
  ##
  ## If one receptor belongs to multiple hormones, the join
  ## creates one plotting row per hormone-receptor assignment.
  ############################################################
  
  dot_df <- dot_df_base %>%
    select(
      -features.plot
    ) %>%
    inner_join(
      receptor_map,
      by = "receptor"
    )
  
  if (nrow(dot_df) == 0) {
    stop(
      "No DotPlot rows remained after joining receptor mappings."
    )
  }
  
  
  ############################################################
  ## 8. Add major cell-class annotation
  ############################################################
  
  celltype_order <- c(
    exn,
    inn,
    others
  )
  
  dot_df <- dot_df %>%
    mutate(
      cell_class = case_when(
        id %in% exn    ~ "ExN",
        id %in% inn    ~ "InN",
        id %in% others ~ "Others",
        TRUE           ~ NA_character_
      )
    ) %>%
    filter(
      !is.na(cell_class)
    )
  
  if (nrow(dot_df) == 0) {
    stop(
      "No plotted cell types matched exn, inn, or others."
    )
  }
  
  dot_df$cell_class <- factor(
    dot_df$cell_class,
    levels = c(
      "ExN",
      "InN",
      "Others"
    )
  )
  
  celltype_present <- celltype_order[
    celltype_order %in% unique(dot_df$id)
  ]
  
  dot_df$id <- factor(
    dot_df$id,
    levels = rev(celltype_present)
  )
  
  
  ############################################################
  ## 9. Create a unique x-axis ID
  ##
  ## This permits the same receptor to appear under multiple
  ## hormone facets without duplicated factor-level errors.
  ############################################################
  
  dot_df <- dot_df %>%
    mutate(
      receptor_facet_id = paste(
        as.character(hormone),
        receptor,
        sep = "___"
      )
    )
  
  receptor_axis_order <- receptor_map %>%
    mutate(
      receptor_facet_id = paste(
        as.character(hormone),
        receptor,
        sep = "___"
      )
    ) %>%
    pull(
      receptor_facet_id
    ) %>%
    unique()
  
  dot_df$receptor_facet_id <- factor(
    dot_df$receptor_facet_id,
    levels = receptor_axis_order
  )
  
  dot_df$hormone <- factor(
    dot_df$hormone,
    levels = hormone_use
  )
  
  
  ############################################################
  ## 10. Optional color limits
  ############################################################
  
  color_scale_args <- list(
    low = low_color,
    high = high_color,
    name = "Average\nexpression"
  )
  
  if (!is.null(color_min) ||
      !is.null(color_max)) {
    
    if (is.null(color_min)) {
      color_min <- min(
        dot_df$avg.exp.scaled,
        na.rm = TRUE
      )
    }
    
    if (is.null(color_max)) {
      color_max <- max(
        dot_df$avg.exp.scaled,
        na.rm = TRUE
      )
    }
    
    color_scale_args$limits <- c(
      color_min,
      color_max
    )
    
    color_scale_args$oob <- scales::squish
  }
  
  
  ############################################################
  ## 11. Build plot
  ############################################################
  
  p_split <- ggplot(
    dot_df,
    aes(
      x = receptor_facet_id,
      y = id,
      size = pct.exp,
      color = avg.exp.scaled
    )
  ) +
    geom_point() +
    
    scale_size(
      range = c(0, dot_scale),
      limits = c(0, 100),
      name = "Percent expressed"
    ) +
    
    do.call(
      scale_color_gradient,
      color_scale_args
    ) +
    
    scale_x_discrete(
      labels = function(x) {
        sub(
          "^.*___",
          "",
          x
        )
      }
    ) +
    
    labs(
      x = NULL,
      y = NULL
    ) +
    
    theme_bw() +
    
    theme(
      strip.placement = "outside",
      
      strip.background.x = element_rect(
        fill = "grey80",
        colour = NA
      ),
      
      strip.background.y = element_rect(
        fill = "grey90",
        colour = "black"
      ),
      
      strip.text.x = element_text(
        face = "bold",
        size = 12
      ),
      
      strip.text.y.left = element_text(
        angle = 0,
        face = "bold",
        size = 12
      ),
      
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      
      axis.text.y = element_text(
        size = 11
      ),
      
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.6
      )
    )
  
  
  ############################################################
  ## 12. Add facets
  ############################################################
  
  if (isTRUE(facet_hormone)) {
    
    p_split <- p_split +
      facet_grid(
        rows = vars(cell_class),
        cols = vars(hormone),
        scales = "free",
        space = "free",
        switch = "y"
      )
    
  } else {
    
    p_split <- p_split +
      facet_grid(
        rows = vars(cell_class),
        scales = "free_y",
        space = "free_y",
        switch = "y"
      )
  }
  
  
  
  
  
  ############################################################
  ## 14. Return results
  ############################################################
  
  return(
    list(
      plot = p_split,
      data = dot_df,
      receptor_map = receptor_map,
      unique_receptors = unique_receptors
    )
  )
}


############################################################
## Dot heatmap of hormone-receiving strength
##
## Dot size  = raw hormone-receiving strength
## Dot color = hormone-wise Z-score across cell types
##
## Input:
## strength.mat
##   rows    = cell types
##   columns = hormone pathways
############################################################

plot_hormone_strength_dotplot <- function(
    strength_mat,
    hormones = NULL,
    celltypes = NULL,
    celltype_class = NULL,
    cluster_hormones = TRUE,
    cluster_celltypes = FALSE,
    size_range = c(1, 10),
    size_limits = NULL,
    z_limit = 2,
    low_color = "#2166AC",
    mid_color = "white",
    high_color = "#B2182B",
    point_shape = 21,
    point_border = "black",
    point_stroke = 0.25,
    row_gap = 0.8,
    show_class_labels = TRUE
) {
  
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  
  ##########################################################
  ## 1. Validate input
  ##########################################################
  
  strength_mat <- as.matrix(strength_mat)
  
  if (!is.numeric(strength_mat)) {
    stop("strength_mat must be a numeric matrix.")
  }
  
  if (is.null(rownames(strength_mat)) ||
      is.null(colnames(strength_mat))) {
    stop(
      "strength_mat must have cell types as row names ",
      "and hormone pathways as column names."
    )
  }
  
  if (length(size_range) != 2) {
    stop("size_range must contain two values.")
  }
  
  
  ##########################################################
  ## 2. Select cell types
  ##########################################################
  
  if (is.null(celltypes)) {
    
    celltypes_use <- rownames(strength_mat)
    
  } else {
    
    missing_celltypes <- setdiff(
      celltypes,
      rownames(strength_mat)
    )
    
    if (length(missing_celltypes) > 0) {
      warning(
        paste0(
          "These cell types were not found and will be skipped: ",
          paste(missing_celltypes, collapse = ", ")
        )
      )
    }
    
    celltypes_use <- celltypes[
      celltypes %in% rownames(strength_mat)
    ]
  }
  
  if (length(celltypes_use) == 0) {
    stop("No selected cell types were found.")
  }
  
  
  ##########################################################
  ## 3. Select hormone pathways
  ##########################################################
  
  if (is.null(hormones)) {
    
    hormones_use <- colnames(strength_mat)
    
  } else {
    
    missing_hormones <- setdiff(
      hormones,
      colnames(strength_mat)
    )
    
    if (length(missing_hormones) > 0) {
      warning(
        paste0(
          "These hormones were not found and will be skipped: ",
          paste(missing_hormones, collapse = ", ")
        )
      )
    }
    
    hormones_use <- hormones[
      hormones %in% colnames(strength_mat)
    ]
  }
  
  if (length(hormones_use) == 0) {
    stop("No selected hormone pathways were found.")
  }
  
  
  ##########################################################
  ## 4. Subset raw strength matrix
  ##########################################################
  
  raw_mat <- strength_mat[
    celltypes_use,
    hormones_use,
    drop = FALSE
  ]
  
  raw_mat[!is.finite(raw_mat)] <- NA_real_
  
  
  ##########################################################
  ## 5. Scale each hormone across cell types
  ##########################################################
  
  ## scale() operates on columns, so each hormone is
  ## independently centered and standardized across cells.
  z_mat <- scale(
    raw_mat,
    center = TRUE,
    scale = TRUE
  )
  
  z_mat <- as.matrix(z_mat)
  
  ## Hormones with no variation produce NaN
  z_mat[!is.finite(z_mat)] <- 0
  
  ## Cap extreme values for display
  z_mat <- pmax(
    pmin(z_mat, z_limit),
    -z_limit
  )
  
  
  ##########################################################
  ## 6. Optional hormone clustering
  ##########################################################
  
  hormone_order <- colnames(raw_mat)
  
  if (isTRUE(cluster_hormones) &&
      ncol(raw_mat) > 1) {
    
    hormone_cor <- cor(
      raw_mat,
      method = "pearson",
      use = "pairwise.complete.obs"
    )
    
    hormone_cor[!is.finite(hormone_cor)] <- 0
    diag(hormone_cor) <- 1
    
    hormone_hc <- hclust(
      as.dist(1 - hormone_cor),
      method = "average"
    )
    
    hormone_order <- hormone_hc$labels[
      hormone_hc$order
    ]
  }
  
  
  ##########################################################
  ## 7. Optional cell-type clustering
  ##########################################################
  
  celltype_order <- rownames(raw_mat)
  
  if (isTRUE(cluster_celltypes) &&
      nrow(raw_mat) > 1) {
    
    cell_cor <- cor(
      t(raw_mat),
      method = "pearson",
      use = "pairwise.complete.obs"
    )
    
    cell_cor[!is.finite(cell_cor)] <- 0
    diag(cell_cor) <- 1
    
    cell_hc <- hclust(
      as.dist(1 - cell_cor),
      method = "average"
    )
    
    celltype_order <- cell_hc$labels[
      cell_hc$order
    ]
  }
  
  
  ##########################################################
  ## 8. Convert matrices to long-format data
  ##########################################################
  
  raw_df <- as.data.frame(
    raw_mat,
    check.names = FALSE
  ) %>%
    rownames_to_column("celltype") %>%
    pivot_longer(
      cols = -celltype,
      names_to = "hormone",
      values_to = "raw_strength"
    )
  
  z_df <- as.data.frame(
    z_mat,
    check.names = FALSE
  ) %>%
    rownames_to_column("celltype") %>%
    pivot_longer(
      cols = -celltype,
      names_to = "hormone",
      values_to = "z_score"
    )
  
  plot_df <- left_join(
    raw_df,
    z_df,
    by = c(
      "celltype",
      "hormone"
    )
  )
  
  
  ##########################################################
  ## 9. Add major cell-class annotation
  ##########################################################
  
  if (is.null(celltype_class)) {
    
    plot_df$cell_class <- "All"
    
  } else {
    
    if (is.null(names(celltype_class))) {
      stop(
        "celltype_class must be a named vector, with cell ",
        "types as names and major classes as values."
      )
    }
    
    plot_df$cell_class <- celltype_class[
      plot_df$celltype
    ]
    
    missing_class <- unique(
      plot_df$celltype[
        is.na(plot_df$cell_class)
      ]
    )
    
    if (length(missing_class) > 0) {
      warning(
        paste0(
          "These cell types have no class assignment and ",
          "will be removed: ",
          paste(missing_class, collapse = ", ")
        )
      )
      
      plot_df <- plot_df %>%
        filter(
          !is.na(cell_class)
        )
      
      celltype_order <- celltype_order[
        celltype_order %in% unique(plot_df$celltype)
      ]
    }
    
    class_order <- unique(
      as.character(
        celltype_class[
          celltype_order
        ]
      )
    )
    
    class_order <- class_order[
      !is.na(class_order)
    ]
    
    plot_df$cell_class <- factor(
      plot_df$cell_class,
      levels = class_order
    )
  }
  
  
  ##########################################################
  ## 10. Set plotting order
  ##########################################################
  
  plot_df$hormone <- factor(
    plot_df$hormone,
    levels = hormone_order
  )
  
  ## Reverse so the first requested cell type appears at top
  plot_df$celltype <- factor(
    plot_df$celltype,
    levels = rev(celltype_order)
  )
  
  
  ##########################################################
  ## 11. Set raw-expression size limits
  ##########################################################
  
  if (is.null(size_limits)) {
    
    size_values <- plot_df$raw_strength[
      is.finite(plot_df$raw_strength)
    ]
    
    if (length(size_values) == 0) {
      stop("No finite raw strength values were found.")
    }
    
    size_limits <- range(
      size_values,
      na.rm = TRUE
    )
  }
  
  if (size_limits[1] == size_limits[2]) {
    size_limits[2] <- size_limits[1] + 1e-6
  }
  
  
  ##########################################################
  ## 12. Generate dot plot
  ##########################################################
  
  p <- ggplot(
    plot_df,
    aes(
      x = hormone,
      y = celltype
    )
  ) +
    geom_point(
      aes(
        size = raw_strength,
        fill = z_score
      ),
      shape = point_shape,
      colour = point_border,
      stroke = point_stroke
    ) +
    
    ## Raw strength controls dot size
    scale_size_continuous(
      name = "Raw hormone\nstrength",
      range = size_range,
      limits = size_limits
    ) +
    
    ## Hormone-wise Z-score controls dot fill
    scale_fill_gradient2(
      name = "Hormone\nZ-score",
      low = low_color,
      mid = mid_color,
      high = high_color,
      midpoint = 0,
      limits = c(
        -z_limit,
        z_limit
      ),
      oob = scales::squish
    ) +
    
    labs(
      x = "Hormone pathway",
      y = NULL
    ) +
    
    theme_bw() +
    
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.6
      ),
      
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      
      axis.text.y = element_text(
        size = 11
      ),
      
      axis.title.x = element_text(
        size = 12
      ),
      
      strip.placement = "outside",
      
      strip.background.y = element_rect(
        fill = "grey90",
        colour = "black"
      ),
      
      strip.text.y.left = element_text(
        angle = 0,
        face = "bold",
        size = 11
      ),
      
      legend.position = "right"
    )
  
  
  ##########################################################
  ## 13. Split cell types by major class
  ##########################################################
  
  if (!is.null(celltype_class)) {
    
    p <- p +
      facet_grid(
        rows = vars(cell_class),
        scales = "free_y",
        space = "free_y",
        switch = "y"
      )
    
    if (!isTRUE(show_class_labels)) {
      p <- p +
        theme(
          strip.text.y.left = element_blank(),
          strip.background.y = element_blank()
        )
    }
  }
  
  
  ##########################################################
  ## 14. Return plot and underlying data
  ##########################################################
  
  return(
    list(
      plot = p,
      data = plot_df,
      raw_matrix = raw_mat,
      z_matrix = z_mat,
      hormone_order = hormone_order,
      celltype_order = celltype_order
    )
  )
}

plot_hormone_strength_dotplot_v2 <- function(
    strength_mat,
    hormones = NULL,
    celltypes = NULL,
    celltype_class = NULL,
    gtitle = 'Hormone pathway',
    cluster_hormones = TRUE,
    reverse_hormone = FALSE,
    cluster_on = c("raw", "scaled"),
    clustering_method = "average",
    correlation_method = "pearson",
    size_range = c(1, 10),
    size_limits = NULL,
    z_limit = 2,
    low_color = "#2166AC",
    mid_color = "white",
    high_color = "#B2182B",
    point_border = "black",
    point_stroke = 0.25,
    dendrogram_height = 1.2,
    dendrogram_linewidth = 0.6,
    show_class_labels = TRUE
) {
  
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(ggdendro)
  library(patchwork)
  
  cluster_on <- match.arg(cluster_on)
  
  ############################################################
  ## 1. Validate input
  ############################################################
  
  strength_mat <- as.matrix(strength_mat)
  
  if (!is.numeric(strength_mat)) {
    stop("strength_mat must be numeric.")
  }
  
  if (
    is.null(rownames(strength_mat)) ||
    is.null(colnames(strength_mat))
  ) {
    stop(
      "strength_mat must have cell types as row names ",
      "and hormone pathways as column names."
    )
  }
  
  if (length(size_range) != 2) {
    stop("size_range must contain two values.")
  }
  
  if (
    !is.numeric(z_limit) ||
    length(z_limit) != 1 ||
    z_limit <= 0
  ) {
    stop("z_limit must be one positive number.")
  }
  
  
  ############################################################
  ## 2. Select cell types
  ############################################################
  
  if (is.null(celltypes)) {
    
    celltypes_use <- rownames(strength_mat)
    
  } else {
    
    missing_celltypes <- setdiff(
      celltypes,
      rownames(strength_mat)
    )
    
    if (length(missing_celltypes) > 0) {
      warning(
        paste0(
          "These cell types were not found and will be skipped: ",
          paste(missing_celltypes, collapse = ", ")
        )
      )
    }
    
    celltypes_use <- celltypes[
      celltypes %in% rownames(strength_mat)
    ]
  }
  
  if (length(celltypes_use) == 0) {
    stop("No selected cell types were found.")
  }
  
  
  ############################################################
  ## 3. Select hormone pathways
  ############################################################
  
  if (is.null(hormones)) {
    
    hormones_use <- colnames(strength_mat)
    
  } else {
    
    missing_hormones <- setdiff(
      hormones,
      colnames(strength_mat)
    )
    
    if (length(missing_hormones) > 0) {
      warning(
        paste0(
          "These hormones were not found and will be skipped: ",
          paste(missing_hormones, collapse = ", ")
        )
      )
    }
    
    hormones_use <- hormones[
      hormones %in% colnames(strength_mat)
    ]
  }
  
  if (length(hormones_use) == 0) {
    stop("No selected hormone pathways were found.")
  }
  
  
  ############################################################
  ## 4. Subset raw hormone-strength matrix
  ############################################################
  
  raw_mat <- strength_mat[
    celltypes_use,
    hormones_use,
    drop = FALSE
  ]
  
  raw_mat[!is.finite(raw_mat)] <- NA_real_
  
  
  ############################################################
  ## 5. Scale each hormone across cell types
  ##
  ## Columns are hormones, so scale() computes a Z-score
  ## independently for each hormone across cell types.
  ############################################################
  
  z_mat <- scale(
    raw_mat,
    center = TRUE,
    scale = TRUE
  )
  
  z_mat <- as.matrix(z_mat)
  
  ## Constant hormone columns produce NaN
  z_mat[!is.finite(z_mat)] <- 0
  
  ## Cap only for visualization
  z_mat_plot <- pmax(
    pmin(z_mat, z_limit),
    -z_limit
  )
  
  
  ############################################################
  ## 6. Cluster hormone pathways
  ############################################################
  
  hormone_hc <- NULL
  hormone_order <- colnames(raw_mat)
  
  if (
    isTRUE(cluster_hormones) &&
    ncol(raw_mat) > 1
  ) {
    
    cluster_mat <- switch(
      cluster_on,
      raw = raw_mat,
      scaled = z_mat
    )
    
    hormone_cor <- cor(
      cluster_mat,
      method = correlation_method,
      use = "pairwise.complete.obs"
    )
    
    hormone_cor[!is.finite(hormone_cor)] <- 0
    diag(hormone_cor) <- 1
    
    hormone_dist <- as.dist(
      1 - hormone_cor
    )
    
    hormone_hc <- hclust(
      hormone_dist,
      method = clustering_method
    )
    
    hormone_order <- hormone_hc$labels[
      hormone_hc$order
    ]
  }
  
  ## Optional left-right flip
  if (isTRUE(reverse_hormone)) {
    hormone_order <- rev(hormone_order)
  }
  
  
  ############################################################
  ## 7. Convert raw and scaled matrices to long format
  ############################################################
  
  raw_df <- as.data.frame(
    raw_mat,
    check.names = FALSE
  ) %>%
    rownames_to_column("celltype") %>%
    pivot_longer(
      cols = -celltype,
      names_to = "hormone",
      values_to = "raw_strength"
    )
  
  z_df <- as.data.frame(
    z_mat_plot,
    check.names = FALSE
  ) %>%
    rownames_to_column("celltype") %>%
    pivot_longer(
      cols = -celltype,
      names_to = "hormone",
      values_to = "z_score"
    )
  
  plot_df <- left_join(
    raw_df,
    z_df,
    by = c(
      "celltype",
      "hormone"
    )
  )
  
  
  ############################################################
  ## 8. Add major cell-class annotation
  ############################################################
  
  if (is.null(celltype_class)) {
    
    plot_df$cell_class <- "All"
    class_order <- "All"
    
  } else {
    
    if (is.null(names(celltype_class))) {
      stop(
        "celltype_class must be a named vector with cell ",
        "types as names and major classes as values."
      )
    }
    
    plot_df$cell_class <- unname(
      celltype_class[
        plot_df$celltype
      ]
    )
    
    missing_class <- unique(
      plot_df$celltype[
        is.na(plot_df$cell_class)
      ]
    )
    
    if (length(missing_class) > 0) {
      warning(
        paste0(
          "These cell types lack a class assignment and ",
          "will be removed: ",
          paste(missing_class, collapse = ", ")
        )
      )
      
      plot_df <- plot_df %>%
        filter(
          !is.na(cell_class)
        )
      
      celltypes_use <- celltypes_use[
        celltypes_use %in% unique(plot_df$celltype)
      ]
    }
    
    class_order <- unique(
      unname(
        celltype_class[
          celltypes_use
        ]
      )
    )
    
    class_order <- class_order[
      !is.na(class_order)
    ]
    
    plot_df$cell_class <- factor(
      plot_df$cell_class,
      levels = class_order
    )
  }
  
  
  ############################################################
  ## 9. Set hormone and cell-type plotting order
  ############################################################
  
  plot_df$hormone <- factor(
    plot_df$hormone,
    levels = hormone_order
  )
  
  ## Numeric positions ensure dendrogram alignment
  plot_df$hormone_position <- as.numeric(
    plot_df$hormone
  )
  
  ## First requested cell type appears at the top
  plot_df$celltype <- factor(
    plot_df$celltype,
    levels = rev(celltypes_use)
  )
  
  
  ############################################################
  ## 10. Set raw-strength size limits
  ############################################################
  
  if (is.null(size_limits)) {
    
    size_values <- plot_df$raw_strength[
      is.finite(plot_df$raw_strength)
    ]
    
    if (length(size_values) == 0) {
      stop("No finite raw hormone-strength values were found.")
    }
    
    size_limits <- range(
      size_values,
      na.rm = TRUE
    )
  }
  
  if (length(size_limits) != 2) {
    stop("size_limits must contain two values.")
  }
  
  if (size_limits[1] == size_limits[2]) {
    size_limits[2] <- size_limits[1] + 1e-6
  }
  
  
  ############################################################
  ## 11. Create dot plot
  ##
  ## Dot size = raw hormone strength
  ## Dot fill = hormone-wise Z-score
  ############################################################
  
  p_dot <- ggplot(
    plot_df,
    aes(
      x = hormone_position,
      y = celltype
    )
  ) +
    geom_point(
      aes(
        size = raw_strength,
        fill = z_score
      ),
      shape = 21,
      colour = point_border,
      stroke = point_stroke
    ) +
    
    scale_size_continuous(
      name = "Raw hormone\nstrength",
      range = size_range,
      limits = size_limits
    ) +
    
    scale_fill_gradient2(
      name = "Hormone\nZ-score",
      low = low_color,
      mid = mid_color,
      high = high_color,
      midpoint = 0,
      limits = c(
        -z_limit,
        z_limit
      ),
      oob = scales::squish
    ) +
    
    scale_x_continuous(
      breaks = seq_along(hormone_order),
      labels = hormone_order,
      limits = c(
        0.5,
        length(hormone_order) + 0.5
      ),
      expand = c(0, 0)
    ) +
    
    labs(
      x = NULL,
      y = NULL
    ) +
    
    theme_bw() +
    
    theme(
      panel.grid = element_blank(),
      
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.6
      ),
      
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      
      axis.text.y = element_text(
        size = 11
      ),
      
      strip.placement = "outside",
      
      strip.background.y = element_rect(
        fill = "grey90",
        colour = "black"
      ),
      
      strip.text.y.left = element_text(
        angle = 0,
        face = "bold",
        size = 11
      ),
      
      legend.position = "right"
    )
  
  
  ############################################################
  ## 12. Split rows by major cell class
  ############################################################
  
  if (!is.null(celltype_class)) {
    
    p_dot <- p_dot +
      facet_grid(
        rows = vars(cell_class),
        scales = "free_y",
        space = "free_y",
        switch = "y"
      )
    
    if (!isTRUE(show_class_labels)) {
      p_dot <- p_dot +
        theme(
          strip.text.y.left = element_blank(),
          strip.background.y = element_blank()
        )
    }
  }
  
  
  ############################################################
  ## 13. Create top hormone dendrogram
  ############################################################
  
  if (
    isTRUE(cluster_hormones) &&
    !is.null(hormone_hc)
  ) {
    
    dendro_data <- ggdendro::dendro_data(
      hormone_hc,
      type = "rectangle"
    )
    
    segment_df <- ggdendro::segment(
      dendro_data
    )
    
    ## Flip dendrogram horizontally when hormone order is reversed
    if (isTRUE(reverse_hormone)) {
      
      n_hormone <- length(hormone_order)
      
      segment_df <- segment_df %>%
        mutate(
          x = n_hormone + 1 - x,
          xend = n_hormone + 1 - xend
        )
    }
    
    p_dendro <- ggplot(
      segment_df
    ) +
      geom_segment(
        aes(
          x = x,
          y = y,
          xend = xend,
          yend = yend
        ),
        linewidth = dendrogram_linewidth,
        lineend = "square"
      ) +
      
      scale_x_continuous(
        limits = c(
          0.5,
          length(hormone_order) + 0.5
        ),
        expand = c(0, 0)
      ) +
      
      labs(
        title = gtitle
      ) +
      
      theme_void() +
      
      theme(
        plot.title = element_text(
          hjust = 0.5,
          size = 14
        ),
        
        plot.margin = margin(
          t = 4,
          r = 5.5,
          b = 0,
          l = 5.5
        )
      )
    
  } else {
    
    p_dendro <- ggplot() +
      labs(
        title = gtitle
      ) +
      theme_void() +
      theme(
        plot.title = element_text(
          hjust = 0.5,
          size = 14
        )
      )
  }
  
  
  ############################################################
  ## 14. Combine dendrogram and dot plot
  ############################################################
  
  combined_plot <- p_dendro / p_dot +
    patchwork::plot_layout(
      heights = c(
        dendrogram_height,
        6
      ),
      guides = "collect"
    ) &
    theme(
      legend.position = "right"
    )
  
  
  ############################################################
  ## 15. Return results
  ############################################################
  
  return(
    list(
      plot = combined_plot,
      dotplot = p_dot,
      dendrogram = p_dendro,
      data = plot_df,
      raw_matrix = raw_mat,
      z_matrix = z_mat,
      hormone_clustering = hormone_hc,
      hormone_order = hormone_order,
      celltype_order = celltypes_use
    )
  )
}

############################################################
## Calculate hormone–hormone correlation matrices
## across cell types for multiple developmental periods
##
## For each period:
##   1. Read the period-specific Seurat object
##   2. Calculate hormone strength by cell type
##   3. Keep selected hormones
##   4. Calculate hormone correlation across cell types
##
## Returns:
##   $correlation   named list of correlation matrices
##   $strength      named list of strength matrices
##   $long          long-format correlation data frame
##   $array         hormone × hormone × period array
############################################################

get_hormone_correlations_by_period <- function(
    periods,
    hormones,
    hormone_receptors,
    celltypes,
    data_dir = "../BrainVar2-RNA/data/whole_dataset_files/seurat_obj",
    file_pattern = "BV_%s_seurat_D250801.rds",
    celltype_col = "celltype_v1",
    assay = "RNA",
    layer = "data",
    score_method = "sum",
    cor_method = c("spearman", "pearson"),
    cor_use = "pairwise.complete.obs",
    merge_celltypes = c(
      "L6 IT Car3" = "L6 IT"
    ),
    min_cells_per_celltype = 200,
    min_celltypes_for_correlation = 3,
    skip_missing_files = FALSE,
    verbose = TRUE
) {
  
  cor_method <- match.arg(cor_method)
  
  ############################################################
  ## 1. Validate inputs
  ############################################################
  
  periods <- unique(as.character(periods))
  hormones <- unique(as.character(hormones))
  celltypes <- unique(as.character(celltypes))
  
  if (length(periods) == 0) {
    stop("periods cannot be empty.")
  }
  
  if (length(hormones) < 2) {
    stop("Provide at least two hormones.")
  }
  
  if (!is.list(hormone_receptors) ||
      is.null(names(hormone_receptors))) {
    stop("hormone_receptors must be a named list.")
  }
  
  if (!is.numeric(min_cells_per_celltype) ||
      length(min_cells_per_celltype) != 1 ||
      min_cells_per_celltype < 1) {
    stop("min_cells_per_celltype must be one positive number.")
  }
  
  missing_receptor_sets <- setdiff(
    hormones,
    names(hormone_receptors)
  )
  
  if (length(missing_receptor_sets) > 0) {
    stop(
      paste0(
        "These hormones are absent from hormone_receptors: ",
        paste(missing_receptor_sets, collapse = ", ")
      )
    )
  }
  
  
  ############################################################
  ## 2. Initialize outputs
  ############################################################
  
  cor_list <- list()
  strength_list <- list()
  cell_count_list <- list()
  included_celltypes_list <- list()
  
  
  ############################################################
  ## 3. Process each period
  ############################################################
  
  for (period in periods) {
    
    if (verbose) {
      message("Processing ", period, "...")
    }
    
    file_path <- file.path(
      data_dir,
      sprintf(file_pattern, period)
    )
    
    if (!file.exists(file_path)) {
      
      msg <- paste0(
        "File not found for ",
        period,
        ": ",
        file_path
      )
      
      if (skip_missing_files) {
        warning(msg)
        next
      } else {
        stop(msg)
      }
    }
    
    object <- readRDS(file_path)
    
    
    ##########################################################
    ## 3a. Check metadata
    ##########################################################
    
    if (!celltype_col %in% colnames(object@meta.data)) {
      
      msg <- paste0(
        period,
        ": metadata column '",
        celltype_col,
        "' was not found."
      )
      
      if (skip_missing_files) {
        warning(msg)
        rm(object)
        next
      } else {
        stop(msg)
      }
    }
    
    
    ##########################################################
    ## 3b. Rename or merge cell-type labels
    ##########################################################
    
    celltype_values <- as.character(
      object@meta.data[[celltype_col]]
    )
    
    if (!is.null(merge_celltypes) &&
        length(merge_celltypes) > 0) {
      
      if (is.null(names(merge_celltypes))) {
        stop(
          "merge_celltypes must be a named vector: ",
          "old labels as names and new labels as values."
        )
      }
      
      for (old_name in names(merge_celltypes)) {
        
        new_name <- unname(
          merge_celltypes[[old_name]]
        )
        
        celltype_values[
          celltype_values == old_name
        ] <- new_name
      }
    }
    
    object@meta.data[[celltype_col]] <- celltype_values
    
    
    ##########################################################
    ## 3c. Count cells per cell type
    ##########################################################
    
    cell_counts <- table(
      object@meta.data[[celltype_col]],
      useNA = "no"
    )
    
    cell_count_df <- data.frame(
      period = period,
      celltype = names(cell_counts),
      n_cells = as.integer(cell_counts),
      stringsAsFactors = FALSE
    )
    
    cell_count_df$requested <- (
      cell_count_df$celltype %in% celltypes
    )
    
    cell_count_df$passes_min_cells <- (
      cell_count_df$n_cells >= min_cells_per_celltype
    )
    
    cell_count_df$included <- (
      cell_count_df$requested &
        cell_count_df$passes_min_cells
    )
    
    cell_count_list[[period]] <- cell_count_df
    
    
    ##########################################################
    ## 3d. Keep requested cell types with at least 200 cells
    ##########################################################
    
    celltypes_present <- names(cell_counts)
    
    celltypes_requested_present <- celltypes[
      celltypes %in% celltypes_present
    ]
    
    celltypes_use <- celltypes_requested_present[
      cell_counts[celltypes_requested_present] >=
        min_cells_per_celltype
    ]
    
    celltypes_use <- as.character(celltypes_use)
    
    included_celltypes_list[[period]] <- celltypes_use
    
    missing_celltypes <- setdiff(
      celltypes,
      celltypes_present
    )
    
    low_count_celltypes <- celltypes_requested_present[
      cell_counts[celltypes_requested_present] <
        min_cells_per_celltype
    ]
    
    if (verbose && length(missing_celltypes) > 0) {
      warning(
        paste0(
          period,
          ": these requested cell types were absent: ",
          paste(missing_celltypes, collapse = ", ")
        )
      )
    }
    
    if (verbose && length(low_count_celltypes) > 0) {
      
      low_count_text <- paste0(
        low_count_celltypes,
        " (n=",
        as.integer(cell_counts[low_count_celltypes]),
        ")"
      )
      
      warning(
        paste0(
          period,
          ": excluded cell types with fewer than ",
          min_cells_per_celltype,
          " cells: ",
          paste(low_count_text, collapse = ", ")
        )
      )
    }
    
    if (verbose) {
      message(
        period,
        ": using ",
        length(celltypes_use),
        " cell types after the ≥",
        min_cells_per_celltype,
        "-cell filter."
      )
    }
    
    
    ##########################################################
    ## 3e. Require enough cell types for correlation
    ##########################################################
    
    if (length(celltypes_use) <
        min_celltypes_for_correlation) {
      
      warning(
        paste0(
          period,
          ": only ",
          length(celltypes_use),
          " cell types remain after filtering. ",
          "At least ",
          min_celltypes_for_correlation,
          " are required; this period will be skipped."
        )
      )
      
      rm(object)
      gc(verbose = FALSE)
      next
    }
    
    
    ##########################################################
    ## 3f. Calculate hormone strength using retained types
    ##########################################################
    
    strength_mat <- calculate_hormone_strength(
      object = object,
      hormone_receptors = hormone_receptors,
      celltype_col = celltype_col,
      celltypes = celltypes_use,
      assay = assay,
      layer = layer,
      score_method = score_method
    )
    
    missing_hormones <- setdiff(
      hormones,
      colnames(strength_mat)
    )
    
    if (length(missing_hormones) > 0) {
      stop(
        paste0(
          period,
          ": these hormones were not returned by ",
          "calculate_hormone_strength(): ",
          paste(missing_hormones, collapse = ", ")
        )
      )
    }
    
    strength_use <- strength_mat[
      ,
      hormones,
      drop = FALSE
    ]
    
    
    ##########################################################
    ## 3g. Remove invalid or invariant cell-type rows
    ##########################################################
    
    keep_rows <- apply(
      strength_use,
      1,
      function(x) {
        all(is.finite(x))
      }
    )
    
    strength_use <- strength_use[
      keep_rows,
      ,
      drop = FALSE
    ]
    
    if (nrow(strength_use) <
        min_celltypes_for_correlation) {
      
      warning(
        paste0(
          period,
          ": fewer than ",
          min_celltypes_for_correlation,
          " valid cell types remain after removing ",
          "non-finite values. Period skipped."
        )
      )
      
      rm(object)
      gc(verbose = FALSE)
      next
    }
    
    
    ##########################################################
    ## 3h. Calculate hormone correlation across cell types
    ##########################################################
    
    cor_mat <- stats::cor(
      strength_use,
      method = cor_method,
      use = cor_use
    )
    
    cor_mat <- as.matrix(cor_mat)
    
    cor_mat <- cor_mat[
      hormones,
      hormones,
      drop = FALSE
    ]
    
    strength_list[[period]] <- strength_use
    cor_list[[period]] <- cor_mat
    
    rm(object)
    gc(verbose = FALSE)
  }
  
  
  ############################################################
  ## 4. Confirm at least one period was processed
  ############################################################
  
  periods_processed <- names(cor_list)
  
  if (length(periods_processed) == 0) {
    stop(
      "No period had enough qualifying cell types ",
      "to calculate a correlation matrix."
    )
  }
  
  
  ############################################################
  ## 5. Convert correlation matrices to a 3D array
  ############################################################
  
  cor_array <- array(
    NA_real_,
    dim = c(
      length(hormones),
      length(hormones),
      length(periods_processed)
    ),
    dimnames = list(
      hormone_1 = hormones,
      hormone_2 = hormones,
      period = periods_processed
    )
  )
  
  for (period in periods_processed) {
    cor_array[, , period] <- cor_list[[period]]
  }
  
  
  ############################################################
  ## 6. Create long-format correlation table
  ############################################################
  
  cor_long <- do.call(
    rbind,
    lapply(
      periods_processed,
      function(period) {
        
        out <- as.data.frame(
          as.table(cor_list[[period]]),
          stringsAsFactors = FALSE
        )
        
        colnames(out) <- c(
          "hormone_1",
          "hormone_2",
          "correlation"
        )
        
        out$period <- period
        out$n_celltypes <- nrow(
          strength_list[[period]]
        )
        
        out[
          ,
          c(
            "period",
            "n_celltypes",
            "hormone_1",
            "hormone_2",
            "correlation"
          )
        ]
      }
    )
  )
  
  rownames(cor_long) <- NULL
  
  cor_long$period <- factor(
    cor_long$period,
    levels = periods_processed
  )
  
  cor_long$hormone_1 <- factor(
    cor_long$hormone_1,
    levels = hormones
  )
  
  cor_long$hormone_2 <- factor(
    cor_long$hormone_2,
    levels = hormones
  )
  
  
  ############################################################
  ## 7. Combine cell-count QC tables
  ############################################################
  
  cell_count_df <- do.call(
    rbind,
    cell_count_list
  )
  
  rownames(cell_count_df) <- NULL
  
  
  ############################################################
  ## 8. Return
  ############################################################
  
  return(
    list(
      correlation = cor_list,
      strength = strength_list,
      long = cor_long,
      array = cor_array,
      cell_counts = cell_count_df,
      included_celltypes = included_celltypes_list,
      periods = periods_processed,
      hormones = hormones,
      method = cor_method,
      min_cells_per_celltype = min_cells_per_celltype
    )
  )
}
