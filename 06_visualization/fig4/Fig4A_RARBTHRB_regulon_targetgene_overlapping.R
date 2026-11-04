############################################################
# TF target-gene and target-region overlap analysis
#
# 1. Select top 20 TFs based on the number of T5 target genes
# 2. Return to the complete GRN for the selected TFs
# 3. Calculate overlap using:
#    a. All target genes and all target regions
#    b. Top 200 target genes and top 500 target regions
# 4. Plot overlap-count and Jaccard-index heatmaps
############################################################
setwd("/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2")


library(data.table)
library(dplyr)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(grid)

############################################################
# 1. Parameters
############################################################

celltype <- "L23IT"
trend <- "T5"
period <- "P10"

n.top.tf <- 20
n.top.genes <- 200
n.top.regions <- 500

############################################################
# 2. Load GRN
############################################################

get_grn <- function(period) {
  
  work_dir <- file.path(
    "../BrainVar2-ATAC/data/scenicplus/res_peakbyperiod",
    period,
    "outs/scplus_pipeline/Snakemake"
  )
  
  grn.file <- file.path(
    work_dir,
    "eRegulon_direct.tsv"
  )
  
  df.grn <- fread(grn.file)
  
  # Keep direct activating eRegulons
  df.grn <- df.grn[
    grepl("\\+/\\+", eRegulon_name)
  ]
  
  columns.keep <- c(
    "Region",
    "Gene",
    "TF",
    "eRegulon_name",
    "importance_TF2G",
    "regulation",
    "rho_TF2G",
    "importance_R2G",
    "rho_R2G",
    "importance_x_rho",
    "importance_x_abs_rho",
    "triplet_rank"
  )
  
  columns.keep <- intersect(
    columns.keep,
    colnames(df.grn)
  )
  
  df.grn <- df.grn[, ..columns.keep]
  
  # Remove completely duplicated rows
  df.grn <- unique(df.grn)
  
  df.grn <- df.grn %>%
    as_tibble() %>%
    mutate(
      TF = as.character(TF),
      Gene = as.character(Gene),
      Region = as.character(Region),
      importance_TF2G = as.numeric(importance_TF2G),
      importance_R2G = as.numeric(importance_R2G)
    ) %>%
    filter(
      !is.na(TF),
      !is.na(Gene),
      !is.na(Region)
    )
  
  return(df.grn)
}

############################################################
# 3. Load T5 genes
############################################################

hub.ls <- readRDS(
  paste0(
    "../BrainVar2-RNA-V2/data/genemodule/WGCNA_hubs/",
    "BV_mfuzzcluster_m10_hub200_D250910.rds"
  )
)

deg.df <- hub.ls[[celltype]]

deg.ls <- split(
  deg.df$gene_name,
  f = deg.df$module
)

gene.sel <- unique(
  deg.ls[[trend]]
)

############################################################
# 4. Load complete GRN
############################################################

grn <- get_grn(period)

############################################################
# 5. Select top 20 TFs based on distinct T5 target genes
#
# The T5-restricted GRN is used only for TF selection.
############################################################

grn.trend <- grn %>%
  filter(Gene %in% gene.sel)

tf.sizes.trend <- grn.trend %>%
  distinct(TF, Gene) %>%
  dplyr::count(
    TF,
    name = "n_trend_target_genes"
  ) %>%
  arrange(
    desc(n_trend_target_genes),
    TF
  )

top20.tf <- tf.sizes.trend %>%
  slice_head(n = n.top.tf) %>%
  pull(TF)

print(
  tf.sizes.trend %>%
    filter(TF %in% top20.tf)
)

selTF_opt <- function(){
  ## for all top tfs
  tf.sizes.all <- grn %>%
    filter(
      !is.na(TF),
      !is.na(Gene)
    ) %>%
    
    # Prevent multiple linked regions from inflating gene count
    distinct(TF, Gene) %>%
    
    dplyr::count(
      TF,
      name = "n_all_target_genes"
    ) %>%
    
    arrange(
      desc(n_all_target_genes),
      TF
    )
  
  top20.tf <- tf.sizes.all %>%
    slice_head(n = n.top.tf) %>%
    pull(TF)
}

############################################################
# 6. Return to complete GRN for selected TFs
############################################################

grn.top20.all <- grn %>%
  filter(TF %in% top20.tf)

############################################################
# 7. Helper function for maximum score
#
# Returns NA if all values are missing.
############################################################

safe_max <- function(x) {
  
  x <- x[
    is.finite(x)
  ]
  
  if (length(x) == 0) {
    return(NA_real_)
  }
  
  max(x)
}

############################################################
# 8. Prepare all or top-ranked target sets
############################################################

prepare_target_sets <- function(
    grn.df,
    tf.names,
    mode = c("all", "top"),
    n.genes = 200,
    n.regions = 500
) {
  
  mode <- match.arg(mode)
  
  ##########################################################
  # Gene table
  #
  # A TF-gene pair may appear multiple times because the
  # gene can be linked to multiple regions.
  #
  # Collapse each TF-gene pair using the maximum TF2G score.
  ##########################################################
  
  gene.ranking <- grn.df %>%
    filter(
      TF %in% tf.names,
      !is.na(TF),
      !is.na(Gene)
    ) %>%
    group_by(TF, Gene) %>%
    summarise(
      importance = safe_max(
        importance_TF2G
      ),
      .groups = "drop"
    )
  
  ##########################################################
  # Region table
  #
  # One region may be linked to multiple genes.
  #
  # Collapse each TF-region pair using the maximum R2G score,
  # so each region is counted only once for each TF.
  ##########################################################
  
  region.ranking <- grn.df %>%
    filter(
      TF %in% tf.names,
      !is.na(TF),
      !is.na(Region)
    ) %>%
    group_by(TF, Region) %>%
    summarise(
      importance = safe_max(
        importance_R2G
      ),
      .groups = "drop"
    )
  
  ##########################################################
  # Optionally retain only top-ranked features
  ##########################################################
  
  if (mode == "top") {
    
    gene.ranking <- gene.ranking %>%
      filter(!is.na(importance)) %>%
      group_by(TF) %>%
      slice_max(
        order_by = importance,
        n = n.genes,
        with_ties = FALSE
      ) %>%
      ungroup()
    
    region.ranking <- region.ranking %>%
      filter(!is.na(importance)) %>%
      group_by(TF) %>%
      slice_max(
        order_by = importance,
        n = n.regions,
        with_ties = FALSE
      ) %>%
      ungroup()
  }
  
  ##########################################################
  # Convert tables into named gene and region lists
  ##########################################################
  
  gene.list <- setNames(
    lapply(tf.names, function(tf.name) {
      
      gene.ranking %>%
        filter(TF == tf.name) %>%
        pull(Gene) %>%
        unique()
    }),
    tf.names
  )
  
  region.list <- setNames(
    lapply(tf.names, function(tf.name) {
      
      region.ranking %>%
        filter(TF == tf.name) %>%
        pull(Region) %>%
        unique()
    }),
    tf.names
  )
  
  summary.df <- tibble(
    TF = tf.names,
    n_target_genes = lengths(gene.list),
    n_target_regions = lengths(region.list)
  )
  
  return(
    list(
      gene.list = gene.list,
      region.list = region.list,
      gene.ranking = gene.ranking,
      region.ranking = region.ranking,
      summary = summary.df
    )
  )
}

############################################################
# 9. Prepare Option 1: all targets
############################################################

all.targets <- prepare_target_sets(
  grn.df = grn.top20.all,
  tf.names = top20.tf,
  mode = "all"
)

############################################################
# 10. Prepare Option 2: top targets
############################################################

top.targets <- prepare_target_sets(
  grn.df = grn.top20.all,
  tf.names = top20.tf,
  mode = "top",
  n.genes = n.top.genes,
  n.regions = n.top.regions
)

############################################################
# 11. Summarize feature numbers
############################################################

target.summary <- tf.sizes.trend %>%
  filter(TF %in% top20.tf) %>%
  left_join(
    all.targets$summary %>%
      rename(
        n_all_target_genes = n_target_genes,
        n_all_target_regions = n_target_regions
      ),
    by = "TF"
  ) %>%
  left_join(
    top.targets$summary %>%
      rename(
        n_top_target_genes = n_target_genes,
        n_top_target_regions = n_target_regions
      ),
    by = "TF"
  ) %>%
  arrange(desc(n_trend_target_genes))

print(target.summary)

############################################################
# 12. Calculate overlap and Jaccard matrices
############################################################

calculate_overlap_matrices <- function(
    feature.list
) {
  
  feature.names <- names(feature.list)
  n.features <- length(feature.names)
  
  overlap.mat <- matrix(
    0,
    nrow = n.features,
    ncol = n.features,
    dimnames = list(
      feature.names,
      feature.names
    )
  )
  
  jaccard.mat <- matrix(
    NA_real_,
    nrow = n.features,
    ncol = n.features,
    dimnames = list(
      feature.names,
      feature.names
    )
  )
  
  for (i in seq_len(n.features)) {
    
    for (j in seq_len(n.features)) {
      
      set1 <- unique(
        feature.list[[i]]
      )
      
      set2 <- unique(
        feature.list[[j]]
      )
      
      shared.features <- intersect(
        set1,
        set2
      )
      
      combined.features <- union(
        set1,
        set2
      )
      
      overlap.mat[i, j] <- length(
        shared.features
      )
      
      if (length(combined.features) > 0) {
        
        jaccard.mat[i, j] <-
          length(shared.features) /
          length(combined.features)
      }
    }
  }
  
  return(
    list(
      overlap = overlap.mat,
      jaccard = jaccard.mat
    )
  )
}

############################################################
# 13. Calculate matrices for all four comparisons
############################################################

# Option 1: all target genes
all.gene.matrices <- calculate_overlap_matrices(
  all.targets$gene.list
)

# Option 1: all target regions
all.region.matrices <- calculate_overlap_matrices(
  all.targets$region.list
)

# Option 2: top 200 target genes
top.gene.matrices <- calculate_overlap_matrices(
  top.targets$gene.list
)

# Option 2: top 500 target regions
top.region.matrices <- calculate_overlap_matrices(
  top.targets$region.list
)

############################################################
# 14. Heatmap function
#
# Clustering is based on 1 - Jaccard index.
# The same clustering is used for the overlap and Jaccard
# heatmaps within each comparison.
############################################################

make_overlap_heatmaps <- function(
    overlap.mat,
    jaccard.mat,
    feature.label
) {
  
  ##########################################################
  # Color functions
  ##########################################################
  
  max.overlap <- max(
    overlap.mat,
    na.rm = TRUE
  )
  
  if (!is.finite(max.overlap) || max.overlap == 0) {
    max.overlap <- 1
  }
  
  overlap.col.fun <- colorRamp2(
    c(
      0,
      max.overlap / 2,
      max.overlap
    ),
    c(
      "white",
      "#F4A582",
      "#B2182B"
    )
  )
  
  jaccard.col.fun <- colorRamp2(
    c(0, 0.5, 1),
    c(
      "white",
      "#92C5DE",
      "#2166AC"
    )
  )
  
  ##########################################################
  # Overlap-count heatmap
  #
  # Uses default ComplexHeatmap clustering:
  # Euclidean distance + complete linkage
  ##########################################################
  
  ht.overlap <- Heatmap(
    overlap.mat,
    
    name = "Overlap\nnumber",
    col = overlap.col.fun,
    
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    
    show_row_dend = TRUE,
    show_column_dend = TRUE,
    
    row_dend_width = unit(
      18,
      "mm"
    ),
    
    column_dend_height = unit(
      18,
      "mm"
    ),
    
    row_names_side = "left",
    
    row_names_gp = gpar(
      fontsize = 9
    ),
    
    column_names_rot = 45,
    
    column_names_gp = gpar(
      fontsize = 9
    ),
    
    rect_gp = gpar(
      col = "grey90",
      lwd = 0.5
    ),
    
    cell_fun = function(
    j,
    i,
    x,
    y,
    width,
    height,
    fill
    ) {
      
      value <- overlap.mat[i, j]
      
      grid.text(
        label = value,
        x = x,
        y = y,
        gp = gpar(
          fontsize = 7,
          col = ifelse(
            value > max.overlap * 0.6,
            "white",
            "black"
          )
        )
      )
    },
    
    column_title = paste0(
      feature.label,
      ": shared features"
    ),
    
    row_title = "Top 20 TFs"
  )
  
  ##########################################################
  # Jaccard-index heatmap
  #
  # NA values are replaced with zero because default
  # clustering cannot handle NA distances.
  ##########################################################
  
  jaccard.plot <- jaccard.mat
  jaccard.plot[is.na(jaccard.plot)] <- 0
  
  ht.jaccard <- Heatmap(
    jaccard.plot,
    
    name = "Jaccard\nindex",
    col = jaccard.col.fun,
    
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    
    show_row_dend = TRUE,
    show_column_dend = TRUE,
    
    row_dend_width = unit(
      18,
      "mm"
    ),
    
    column_dend_height = unit(
      18,
      "mm"
    ),
    
    row_names_side = "left",
    
    row_names_gp = gpar(
      fontsize = 9
    ),
    
    column_names_rot = 45,
    
    column_names_gp = gpar(
      fontsize = 9
    ),
    
    rect_gp = gpar(
      col = "grey90",
      lwd = 0.5
    ),
    
    cell_fun = function(
    j,
    i,
    x,
    y,
    width,
    height,
    fill
    ) {
      
      value <- jaccard.mat[i, j]
      
      if (!is.na(value)) {
        grid.text(
          label = sprintf(
            "%.2f",
            value
          ),
          x = x,
          y = y,
          gp = gpar(
            fontsize = 7,
            col = ifelse(
              value > 0.6,
              "white",
              "black"
            )
          )
        )
      }
    },
    
    column_title = paste0(
      feature.label,
      ": Jaccard index"
    ),
    
    row_title = "Top 20 TFs"
  )
  
  return(
    list(
      overlap = ht.overlap,
      jaccard = ht.jaccard
    )
  )
}

############################################################
# 15. Create heatmaps
############################################################

# All target genes
hm.all.genes <- make_overlap_heatmaps(
  overlap.mat = all.gene.matrices$overlap,
  jaccard.mat = all.gene.matrices$jaccard,
  feature.label = "All target genes"
)

# All target regions
hm.all.regions <- make_overlap_heatmaps(
  overlap.mat = all.region.matrices$overlap,
  jaccard.mat = all.region.matrices$jaccard,
  feature.label = "All target regions"
)

# Top 200 target genes
hm.top.genes <- make_overlap_heatmaps(
  overlap.mat = top.gene.matrices$overlap,
  jaccard.mat = top.gene.matrices$jaccard,
  feature.label = "Top 200 target genes"
)

# Top 500 target regions
hm.top.regions <- make_overlap_heatmaps(
  overlap.mat = top.region.matrices$overlap,
  jaccard.mat = top.region.matrices$jaccard,
  feature.label = "Top 500 target regions"
)

############################################################
# 16. Draw heatmaps separately
############################################################

# All target genes
draw(
  hm.all.genes$overlap,
  heatmap_legend_side = "right"
)

draw(
  hm.all.genes$jaccard,
  heatmap_legend_side = "right"
)

# All target regions
draw(
  hm.all.regions$overlap,
  heatmap_legend_side = "right"
)

draw(
  hm.all.regions$jaccard,
  heatmap_legend_side = "right"
)

# Top 200 target genes
draw(
  hm.top.genes$overlap,
  heatmap_legend_side = "right"
)

draw(
  hm.top.genes$jaccard,
  heatmap_legend_side = "right"
)

# Top 500 target regions
draw(
  hm.top.regions$overlap,
  heatmap_legend_side = "right"
)

draw(
  hm.top.regions$jaccard,
  heatmap_legend_side = "right"
)

pdf('result/fig4/N11_RARBTHRB_targetgene_overlapping/P10_RARBTHRB_top200genes_top20TFsfortrend5_ooverlapping_heatmap_v2.pdf', 
    width = 6, height = 4)
draw(
  hm.top.genes$overlap,
  heatmap_legend_side = "right"
)
dev.off()

pdf('result/fig4/N11_RARBTHRB_targetgene_overlapping/P10_RARBTHRB_top500regions_top20TFsfortrend5_overlapping_heatmap_v2.pdf', 
    width = 6, height = 4)
draw(
  hm.top.regions$overlap,
  heatmap_legend_side = "right"
)

dev.off()


## adjust colors

cols <- colorRampPalette(
  c(
    "white",
    as.character(
      rev(
        paletteer_c(
          "grDevices::YlGnBu",
          5
        )
      )[4]
    )
  )
)(30)

cols2 <- colorRampPalette(
  c(
    "white",
    as.character(
      rev(
        paletteer_c(
          "grDevices::Greens",
          5
        )
      )[4]
    )
  )
)(30)

jaccard.breaks <- seq(
  0,
  0.35,
  length.out = 30
)

jaccard.col.fun <- colorRamp2(
  jaccard.breaks,
  cols
)

jaccard.breaks2 <- seq(
  0,
  0.15,
  length.out = 30
)
jaccard.col.fun2 <- colorRamp2(
  jaccard.breaks2,
  cols2
)


# Generate 30 colors
jaccard.cols <- colorRampPalette(
  c(
    "white",
    as.character(
      rev(
        paletteer_c(
          "grDevices::YlGnBu",
          5
        )
      )[4]
    )
  )
)(35)

jaccard.cols2 <- colorRampPalette(
  c(
    "white",
    as.character(
      rev(
        paletteer_c(
          "grDevices::Greens",
          5
        )
      )[4]
    )
  )
)(35)

# Allocate 25 colors to 0–0.35 and only 5 colors to 0.35–1
jaccard.breaks <- c(
  seq(
    0,
    0.3,
    length.out = 33
  ),
  seq(
    0.3,
    1,
    length.out = 3
  )[-1]
)

length(jaccard.breaks)
# 30

jaccard.col.fun <- colorRamp2(
  jaccard.breaks,
  jaccard.cols
)

jaccard.col.fun2 <- colorRamp2(
  jaccard.breaks,
  jaccard.cols2
)



ht1 = Heatmap(
  top.gene.matrices$jaccard,
  
  name = "Jaccard\nindex",
  col = jaccard.col.fun,
  
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  
  show_row_dend = TRUE,
  show_column_dend = TRUE,
  
  row_dend_width = unit(
    18,
    "mm"
  ),
  
  column_dend_height = unit(
    18,
    "mm"
  ),
  
  row_names_side = "left",
  
  row_names_gp = gpar(
    fontsize = 9
  ),
  
  column_names_rot = 45,
  
  column_names_gp = gpar(
    fontsize = 9
  ),
  

  
  column_title = paste0(
    'Top 200 targets',
    ": Jaccard index"
  ),
  
  row_title = "Top 20 TFs"
)


ht2 = Heatmap(
  top.region.matrices$jaccard,
  
  name = "Jaccard\nindex",
  col = jaccard.col.fun2,
  
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  
  show_row_dend = TRUE,
  show_column_dend = TRUE,
  
  row_dend_width = unit(
    18,
    "mm"
  ),
  
  column_dend_height = unit(
    18,
    "mm"
  ),
  
  row_names_side = "left",
  
  row_names_gp = gpar(
    fontsize = 9
  ),
  
  column_names_rot = 45,
  
  column_names_gp = gpar(
    fontsize = 9
  ),
  
  
  
  column_title = paste0(
    'Top 500 CREs',
    ": Jaccard index"
  ),
  
  row_title = "Top 20 TFs"
)

pdf('result/fig4/N11_RARBTHRB_targetgene_overlapping/P10_RARBTHRB_top200genes_top20TFsfortrend5_jaccard_heatmap_v2.pdf', width = 3, height = 4)
draw(ht1)
dev.off()

pdf('result/fig4/N11_RARBTHRB_targetgene_overlapping/P10_RARBTHRB_top500regions_top20TFsfortrend5_jaccard_heatmap_v2.pdf', width = 3, height = 4)
draw(ht2)
dev.off()


##################################################
## Section: overlap as venn plot
##################################################
library(VennDiagram)
library(grid)
library(scales)

plot_fixed_rarb_thrb_venn <- function(
    output.file = NULL,
    colors = c(
      RARB = "#E64B35",
      THRB = "#4DBBD5"
    ),
    width = 5.5,
    height = 5
) {
  
  n.rarb   <- 500
  n.thrb   <- 500
  n.shared <- 118
  
  n.rarb.only <- n.rarb - n.shared
  n.thrb.only <- n.thrb - n.shared
  n.union     <- n.rarb + n.thrb - n.shared
  
  proportion.rarb.shared <- n.shared / n.rarb
  proportion.thrb.shared <- n.shared / n.thrb
  jaccard <- n.shared / n.union
  
  category.labels <- c(
    paste0(
      "RARB CRE\n",
      scales::percent(proportion.rarb.shared, accuracy = 0.1),
      " shared"
    ),
    paste0(
      "THRB CRE\n",
      scales::percent(proportion.thrb.shared, accuracy = 0.1),
      " shared"
    )
  )
  
  venn.grobs <- VennDiagram::draw.pairwise.venn(
    area1 = n.rarb,
    area2 = n.thrb,
    cross.area = n.shared,
    category = category.labels,
    
    # Transparent interiors
    fill = c("#FFFFFF00", "#FFFFFF00"),
    
    # Colored outlines
    col = unname(colors[c("RARB", "THRB")]),
    lwd = 2.5,
    lty = "solid",
    
    scaled = TRUE,
    euler.d = TRUE,
    
    # Count labels
    cex = 1.25,
    fontface = "bold",
    
    # Category labels
    cat.cex = 1.1,
    cat.fontface = "bold",
    cat.col = unname(colors[c("RARB", "THRB")]),
    
    ind = FALSE
  )
  
  venn.plot <- do.call(
    grid::grobTree,
    venn.grobs
  )
  
  draw_venn <- function() {
    grid::grid.newpage()
    grid::grid.draw(venn.plot)
    
    grid::grid.text(
      "RARB and THRB target genes",
      x = 0.5,
      y = 0.96,
      gp = grid::gpar(
        fontsize = 15,
        fontface = "bold"
      )
    )
    
    grid::grid.text(
      paste0(
        "Shared targets: ", n.shared,
        "   |   Jaccard: ",
        scales::percent(jaccard, accuracy = 0.1)
      ),
      x = 0.5,
      y = 0.05,
      gp = grid::gpar(
        fontsize = 10,
        col = "grey30"
      )
    )
  }
  
  draw_venn()
  
  if (!is.null(output.file)) {
    
    dir.create(
      dirname(output.file),
      recursive = TRUE,
      showWarnings = FALSE
    )
    
    extension <- tolower(tools::file_ext(output.file))
    
    if (extension == "pdf") {
      grDevices::cairo_pdf(
        output.file,
        width = width,
        height = height
      )
    } else if (extension == "png") {
      grDevices::png(
        output.file,
        width = width,
        height = height,
        units = "in",
        res = 300,
        bg = "white"
      )
    } else {
      stop("output.file must end with .pdf or .png")
    }
    
    draw_venn()
    grDevices::dev.off()
  }
  
  summary.df <- data.frame(
    n_RARB_targets = n.rarb,
    n_THRB_targets = n.thrb,
    n_shared_targets = n.shared,
    n_RARB_only = n.rarb.only,
    n_THRB_only = n.thrb.only,
    proportion_RARB_shared = proportion.rarb.shared,
    proportion_THRB_shared = proportion.thrb.shared,
    jaccard_RARB_THRB = jaccard
  )
  
  invisible(
    list(
      plot = venn.plot,
      summary = summary.df
    )
  )
}

venn.result <- plot_fixed_rarb_thrb_venn(
  output.file = "result/fig4/N11_RARBTHRB_targetgene_overlapping/RARB_THRB_top500_CRE_venn.pdf"
)

venn.result$summary

