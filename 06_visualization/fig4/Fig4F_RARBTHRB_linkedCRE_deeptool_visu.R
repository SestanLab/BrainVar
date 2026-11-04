#!/usr/bin/env Rscript

############################################################
## Plot average accessibility profiles from deepTools matrix
##
## Usage:
## Rscript plot_deepTools_CRE_profiles.R \
##   matrix.gz \
##   output_prefix \
##   'Astrocyte,L2.3.IT,L4.IT,L5.IT,L6.CT,L6.IT,L6b'
############################################################
setwd("/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2")
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
  library(ggplot2)
})

source('../Functions/Seuart/BV_colorpalette.R')

matrix.file <- "/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2/data/RA-TH-interaction/RARB_THRB_linkedCRE/P10_RARB_CRE_accessibility/P10_RARB_CRE_accessibility_matrix.gz"
celltypes.use <- c( "L2.3.IT", "L4.IT",  "L5.IT", "L5ET",   "L5.6.NP", "L6.IT", "L6.CT",  "L6b", "Lamp5", "Pvalb", "OPC", "Astrocyte")

output.prefix = 'result/fig4/N14_RARBTHRB_linkedCRE_deeptool_visu'
if (!file.exists(matrix.file)) stop("Matrix file not found: ", matrix.file)
dir.create(dirname(output.prefix), recursive = TRUE, showWarnings = FALSE)

############################################################
## 1. Read deepTools header and matrix
############################################################

con <- gzfile(matrix.file, open = "rt")
header.line <- readLines(con, n = 1)
close(con)

if (length(header.line) != 1 || !startsWith(header.line, "@")) {
  stop("The input is not a valid deepTools computeMatrix .gz file.")
}

header <- jsonlite::fromJSON(sub("^@", "", header.line))

required.header <- c("sample_labels", "sample_boundaries")
missing.header <- setdiff(required.header, names(header))
if (length(missing.header) > 0) {
  stop("Missing deepTools header fields: ", paste(missing.header, collapse = ", "))
}

sample.labels <- as.character(header$sample_labels)
sample.boundaries <- as.integer(header$sample_boundaries)

if (length(sample.boundaries) != length(sample.labels) + 1L) {
  stop("sample_boundaries is inconsistent with sample_labels.")
}

matrix.dt <- data.table::fread(
  cmd = paste("gzip -dc", shQuote(matrix.file)),
  skip = 1,
  header = FALSE,
  data.table = FALSE,
  showProgress = FALSE
)

if (ncol(matrix.dt) < 7) stop("The deepTools matrix has no signal columns.")

## The first six fields are BED-like region metadata.
signal.mat <- as.matrix(matrix.dt[, -(1:6), drop = FALSE])
storage.mode(signal.mat) <- "numeric"

if (ncol(signal.mat) != tail(sample.boundaries, 1)) {
  stop(
    "Signal-column count (", ncol(signal.mat),
    ") does not match the final sample boundary (",
    tail(sample.boundaries, 1), ")."
  )
}

############################################################
## 2. Match requested cell types
############################################################

missing.samples <- setdiff(celltypes.use, sample.labels)
if (length(missing.samples) > 0) {
  warning("Skipping samples absent from matrix: ", paste(missing.samples, collapse = ", "))
}

celltypes.use <- intersect(celltypes.use, sample.labels)
if (length(celltypes.use) == 0) stop("None of the requested cell types are in the matrix.")

############################################################
## 3. Reconstruct x coordinates
############################################################

get_header_scalar <- function(x, default = NA_real_) {
  if (is.null(x) || length(x) == 0 || is.na(x[[1]])) default else as.numeric(x[[1]])
}

upstream <- get_header_scalar(header$upstream, 2000)
downstream <- get_header_scalar(header$downstream, 2000)
bin.size <- get_header_scalar(header[["bin size"]], 25)

############################################################
## 4. Calculate mean and SEM across CREs
############################################################

profile.list <- lapply(celltypes.use, function(celltype) {
  sample.index <- match(celltype, sample.labels)
  first.bin <- sample.boundaries[sample.index] + 1L
  last.bin <- sample.boundaries[sample.index + 1L]
  sample.mat <- signal.mat[, first.bin:last.bin, drop = FALSE]
  
  n.bins <- ncol(sample.mat)
  distance <- -upstream + (seq_len(n.bins) - 0.5) * bin.size
  
  n.valid <- colSums(!is.na(sample.mat))
  profile.mean <- colMeans(sample.mat, na.rm = TRUE)
  profile.sd <- apply(sample.mat, 2, stats::sd, na.rm = TRUE)
  profile.sem <- profile.sd / sqrt(n.valid)
  profile.sem[n.valid < 2] <- NA_real_
  
  data.frame(
    celltype = celltype,
    distance = distance,
    mean = profile.mean,
    sem = profile.sem,
    lower = profile.mean - profile.sem,
    upper = profile.mean + profile.sem,
    n_regions = n.valid,
    stringsAsFactors = FALSE
  )
})

profile.df <- data.table::rbindlist(profile.list, use.names = TRUE)
profile.df$celltype <- factor(profile.df$celltype, levels = celltypes.use)



############################################################
## 5. Plot profiles
############################################################

default.colors <- pal.celltype
## Replace "-" and spaces with "." in pal.celltype names
names(default.colors) <- names(pal.celltype) %>%
  stringr::str_replace_all(
    "[- /]",
    "."
  )



missing.colors <- setdiff(celltypes.use, names(default.colors))
if (length(missing.colors) > 0) {
  extra.colors <- setNames(
    grDevices::hcl.colors(length(missing.colors), palette = "Dark 3"),
    missing.colors
  )
  plot.colors <- c(default.colors, extra.colors)
} else {
  plot.colors <- default.colors
}
plot.colors <- plot.colors[celltypes.use]

p <- ggplot(
  profile.df,
  aes(
    x = distance,
    y = mean,
    color = celltype
  )
) +
  geom_line(
    linewidth = 0.9,
    na.rm = TRUE
  ) +
  scale_color_manual(
    values = plot.colors,
    drop = FALSE
  ) +
  scale_x_continuous(
    breaks = c(-upstream, 0, downstream),
    labels = c(
      paste0("-", upstream / 1000, " kb"),
      "CRE center",
      paste0("+", downstream / 1000, " kb")
    ),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = "Normalized accessibility",
    color = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    legend.position = "right",
    legend.key.width = grid::unit(1.1, "cm"),
    panel.grid = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.6
    ),
    aspect.ratio = 0.5/0.85
  )

p

ggsave(
  paste0(output.prefix, "/P10_RARB_linkedCRE_accessibility_profiles.pdf"),
  p,
  width = 6.5,
  height = 4.5,
  units = "in",
  device = grDevices::cairo_pdf
)





############################################################
## Plot deepTools accessibility heatmap for one cell type
############################################################
#!/usr/bin/env Rscript

############################################################
## Visualize deepTools accessibility heatmaps in R
##
## Features:
## - Select one or multiple cell types
## - Use a common CRE order across cell types
## - Set zmin, zmax and heatmap colors
## - Save a PNG
############################################################

#!/usr/bin/env Rscript

############################################################
## Visualize accessibility around CREs from deepTools matrix
##
## Outputs from one call:
##   1. *_clean.png       : heatmap only; no text/lines/legend
##   2. *_labeled.pdf     : labels, axes, borders and color bar
##   3. *_region_order.tsv: common CRE order used in both
############################################################

setwd("/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2")

suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
  library(ggplot2)
  library(scales)
})

plot_deeptools_heatmaps <- function(
    matrix.file,
    celltypes.use,
    output.prefix,
    zmin = 0,
    zmax,
    colors = c("grey98", "#FFF7BC", "#7FCDBB", "#2C7FB8", "#253494"),
    sort.by = c("mean_all", "first_celltype", "none"),
    facet.nrow = 1,
    width.per.celltype = 2.5,
    height = 8,
    png.dpi = 300
) {
  sort.by <- match.arg(sort.by)
  
  if (!file.exists(matrix.file)) stop("Matrix file not found: ", matrix.file)
  if (length(celltypes.use) == 0) stop("Provide at least one cell type.")
  if (length(colors) < 2) stop("Provide at least two heatmap colors.")
  
  zmin <- as.numeric(zmin)[1]
  zmax <- as.numeric(zmax)[1]
  if (!is.finite(zmin) || !is.finite(zmax) || zmax <= zmin) {
    stop("zmin and zmax must be finite, with zmax > zmin.")
  }
  
  dir.create(dirname(output.prefix), recursive = TRUE, showWarnings = FALSE)
  
  ##########################################################
  ## 1. Read deepTools header
  ##########################################################
  
  con <- gzfile(matrix.file, open = "rt")
  header.line <- readLines(con, n = 1)
  close(con)
  
  if (length(header.line) != 1 || !startsWith(header.line, "@")) {
    stop("Input is not a valid deepTools computeMatrix .gz file.")
  }
  
  header <- jsonlite::fromJSON(sub("^@", "", header.line))
  required.fields <- c("sample_labels", "sample_boundaries")
  missing.fields <- setdiff(required.fields, names(header))
  if (length(missing.fields) > 0) {
    stop("Missing deepTools header fields: ", paste(missing.fields, collapse = ", "))
  }
  
  sample.labels <- as.character(header$sample_labels)
  sample.boundaries <- as.integer(header$sample_boundaries)
  if (length(sample.boundaries) != length(sample.labels) + 1L) {
    stop("sample_boundaries is inconsistent with sample_labels.")
  }
  
  missing.celltypes <- setdiff(celltypes.use, sample.labels)
  if (length(missing.celltypes) > 0) {
    warning("Skipping cell types absent from matrix: ", paste(missing.celltypes, collapse = ", "))
  }
  celltypes.use <- celltypes.use[celltypes.use %in% sample.labels]
  if (length(celltypes.use) == 0) {
    stop("None of the requested cell types are present. Available labels: ",
         paste(sample.labels, collapse = ", "))
  }
  
  ##########################################################
  ## 2. Read deepTools matrix
  ##########################################################
  
  matrix.df <- data.table::fread(
    cmd = paste("gzip -dc", shQuote(matrix.file)),
    skip = 1,
    header = FALSE,
    data.table = FALSE,
    showProgress = FALSE
  )
  if (ncol(matrix.df) < 7) stop("The deepTools matrix has no signal columns.")
  
  region.df <- matrix.df[, 1:6, drop = FALSE]
  colnames(region.df) <- c("chr", "start", "end", "region", "score", "strand")
  
  signal.mat <- as.matrix(matrix.df[, -(1:6), drop = FALSE])
  storage.mode(signal.mat) <- "numeric"
  if (ncol(signal.mat) != tail(sample.boundaries, 1)) {
    stop("Signal-column count does not match the deepTools sample boundaries.")
  }
  
  ##########################################################
  ## 3. Extract selected cell-type matrices
  ##########################################################
  
  celltype.matrix.list <- lapply(celltypes.use, function(celltype) {
    sample.index <- match(celltype, sample.labels)
    first.bin <- sample.boundaries[sample.index] + 1L
    last.bin <- sample.boundaries[sample.index + 1L]
    x <- signal.mat[, first.bin:last.bin, drop = FALSE]
    x[!is.finite(x)] <- 0
    x
  })
  names(celltype.matrix.list) <- celltypes.use
  
  n.bins.by.celltype <- vapply(celltype.matrix.list, ncol, integer(1))
  if (length(unique(n.bins.by.celltype)) != 1) {
    stop("Selected cell types have different numbers of bins.")
  }
  n.bins <- n.bins.by.celltype[1]
  
  ##########################################################
  ## 4. Define one common CRE order for all panels
  ##########################################################
  
  if (sort.by == "mean_all") {
    sort.value <- Reduce(
      `+`,
      lapply(celltype.matrix.list, rowMeans, na.rm = TRUE)
    ) / length(celltype.matrix.list)
    region.order <- order(sort.value, decreasing = TRUE, na.last = TRUE)
  } else if (sort.by == "first_celltype") {
    sort.value <- rowMeans(celltype.matrix.list[[1]], na.rm = TRUE)
    region.order <- order(sort.value, decreasing = TRUE, na.last = TRUE)
  } else {
    region.order <- seq_len(nrow(signal.mat))
  }
  
  region.df <- region.df[region.order, , drop = FALSE]
  region.df$heatmap_row <- seq_len(nrow(region.df))
  celltype.matrix.list <- lapply(celltype.matrix.list, function(x) {
    x[region.order, , drop = FALSE]
  })
  
  ##########################################################
  ## 5. Reconstruct distance from CRE center
  ##########################################################
  
  get_header_value <- function(value, default) {
    if (is.null(value) || length(value) == 0) return(default)
    value <- suppressWarnings(as.numeric(value[1]))
    if (!is.finite(value)) default else value
  }
  
  upstream <- get_header_value(header$upstream, 2000)
  downstream <- get_header_value(header$downstream, 2000)
  bin.size <- get_header_value(header[["bin size"]], 25)
  distance <- -upstream + (seq_len(n.bins) - 0.5) * bin.size
  
  ##########################################################
  ## 6. Cap display values and construct long table
  ##########################################################
  
  heatmap.list <- lapply(celltypes.use, function(celltype) {
    plot.mat <- celltype.matrix.list[[celltype]]
    plot.mat[!is.finite(plot.mat)] <- zmin
    plot.mat[plot.mat < zmin] <- zmin
    plot.mat[plot.mat > zmax] <- zmax
    
    data.frame(
      celltype = celltype,
      region_index = rep(seq_len(nrow(plot.mat)), times = ncol(plot.mat)),
      distance = rep(distance, each = nrow(plot.mat)),
      accessibility = as.vector(plot.mat),
      stringsAsFactors = FALSE
    )
  })
  
  heatmap.df <- data.table::rbindlist(heatmap.list, use.names = TRUE)
  heatmap.df$celltype <- factor(heatmap.df$celltype, levels = celltypes.use)
  
  ## Final safety clamp after conversion to long format. This guarantees that
  ## scale_fill_gradientn() receives no NA/Inf or out-of-range values.
  heatmap.df$accessibility[!is.finite(heatmap.df$accessibility)] <- zmin
  heatmap.df$accessibility[heatmap.df$accessibility < zmin] <- zmin
  heatmap.df$accessibility[heatmap.df$accessibility > zmax] <- zmax
  
  stopifnot(
    !anyNA(heatmap.df$accessibility),
    all(heatmap.df$accessibility >= zmin),
    all(heatmap.df$accessibility <= zmax)
  )
  
  base.heatmap <- ggplot(
    heatmap.df,
    aes(x = distance, y = region_index, fill = accessibility)
  ) +
    ## geom_tile preserves every boundary bin and also remains vector-based in
    ## the labeled PDF. Values above/below the display range were already capped.
    geom_tile(
      width = bin.size,
      height = 1,
      color = NA,
      linewidth = 0
    ) +
    facet_wrap(~celltype, nrow = facet.nrow, scales = "fixed") +
    scale_fill_gradientn(
      colors = colors,
      limits = c(zmin, zmax),
      oob = scales::squish,
      name = "Accessibility"
    ) +
    scale_y_reverse(expand = c(0, 0)) +
    ## Coordinate limits zoom without converting boundary tiles to NA.
    coord_cartesian(
      xlim = c(-upstream, downstream),
      expand = FALSE,
      clip = "on"
    )
  
  ##########################################################
  ## 7. Clean PNG: heatmap pixels only
  ##########################################################
  
  p.clean <- base.heatmap +
    scale_x_continuous(
      breaks = NULL,
      expand = c(0, 0)
    ) +
    guides(fill = "none") +
    theme_void() +
    theme(
      ## Remove facet labels
      strip.text = element_blank(),
      strip.background = element_blank(),
      
      ## Remove axes and borders
      axis.text = element_blank(),
      axis.title = element_blank(),
      axis.ticks = element_blank(),
      axis.line = element_blank(),
      panel.border = element_blank(),
      
      ## Keep visible space between adjacent heatmaps
      panel.spacing.x = grid::unit(0.15, "cm"),
      panel.spacing.y = grid::unit(0.15, "cm"),
      
      ## Remove legend
      legend.position = "none",
      
      ## Small outer margin
      plot.margin = margin(2, 2, 2, 2)
    )
  
  ##########################################################
  ## 8. Labeled PDF
  ##########################################################
  
  p.labeled <- base.heatmap +
    geom_vline(
      xintercept = 0,
      color = "black",
      linewidth = 0.25,
      linetype = "dashed"
    ) +
    scale_x_continuous(
      breaks = c(-upstream, 0, downstream),
      labels = c(
        paste0("-", upstream / 1000, " kb"),
        "CRE center",
        paste0("+", downstream / 1000, " kb")
      ),
      expand = c(0, 0)
    ) +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = 10) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", color = "black", size = 10),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      axis.line = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.x = element_text(color = "black"),
      axis.ticks.x = element_line(color = "black"),
      panel.spacing = grid::unit(0.15, "cm"),
      panel.grid = element_blank(),
      legend.position = "right"
    )
  
  ##########################################################
  ## 9. Save both versions and the common region order
  ##########################################################
  
  n.columns <- ceiling(length(celltypes.use) / facet.nrow)
  plot.width <- max(3, n.columns * width.per.celltype)
  
  clean.png <- paste0(output.prefix, "_clean.png")
  labeled.pdf <- paste0(output.prefix, "_labeled.pdf")
  region.order.file <- paste0(output.prefix, "_region_order.tsv")
  
  ggsave(
    filename = clean.png,
    plot = p.clean,
    width = plot.width,
    height = height,
    units = "in",
    dpi = png.dpi,
    bg = "white"
  )
  
  ggsave(
    filename = labeled.pdf,
    plot = p.labeled,
    width = plot.width,
    height = height,
    units = "in",
    device = grDevices::cairo_pdf,
    bg = "white"
  )
  
  data.table::fwrite(
    region.df,
    file = region.order.file,
    sep = "\t",
    quote = FALSE
  )
  
  message("Cell types: ", paste(celltypes.use, collapse = ", "))
  message("Color range: ", zmin, " to ", zmax)
  message("Clean PNG: ", clean.png)
  message("Labeled PDF: ", labeled.pdf)
  message("Region order: ", region.order.file)
  
  invisible(list(
    clean_plot = p.clean,
    labeled_plot = p.labeled,
    heatmap_data = heatmap.df,
    matrices = celltype.matrix.list,
    regions = region.df
  ))
}

############################################################
## Example
############################################################

matrix.file <- paste0(
  "/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2/",
  "data/RA-TH-interaction/RARB_THRB_linkedCRE/",
  "P10_THRB_CRE_accessibility/",
  "P10_THRB_CRE_accessibility_matrix.gz"
)

heatmap.result <- plot_deeptools_heatmaps(
  matrix.file = matrix.file,
  celltypes.use = c("L4.IT", "L6.CT", "Pvalb"),
  output.prefix = "result/fig4/N14_RARBTHRB_linkedCRE_deeptool_visu/P10_THRB_CRE_selected_celltypes_heatmap_v2",
  zmin = 0,
  zmax = 0.1,
  #colors = c("grey98", "#FFF7BC", "#7FCDBB", "#2C7FB8", "#253494"),
  colors = rev(paletteer_c("grDevices::Greens", 30)),
  sort.by = "mean_all",
  facet.nrow = 1,
  width.per.celltype = .5,
  height = 4,
  png.dpi = 300
)

