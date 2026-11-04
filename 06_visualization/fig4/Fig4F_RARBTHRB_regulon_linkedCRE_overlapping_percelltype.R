##################################################
## Project: BrainVar2 SCENIC+ Analysis
## Script purpose: Load SCENIC+ results in R and visualize TF activity
## Date: 2025-03-04
## Author: Yuting Liu
##################################################

## Section: Set Environment
##################################################
setwd("~/wkproject/BrainVar2-ATAC")


library(reshape2)

library(dplyr)
library(ggplot2)
library(ComplexHeatmap)


# Required packages
library(tidyverse)
library(ggraph)
library(tidygraph)
library(data.table)
library(dplyr)

set.seed(100)

library(data.table)
library(dplyr)
library(stringr)
library(GenomicRanges)
library(IRanges)

############################################################
## 1. Load GRN for one period
############################################################

get_grn <- function(period) {
  fread(paste0("data/scenicplus/res_peakbyperiod/", period, "/outs/scplus_pipeline/Snakemake/eRegulon_direct.tsv")) %>%
    filter(str_detect(eRegulon_name, "\\+/\\+")) 
}

period <- "P10"
grn.df <- get_grn(period)

############################################################
## 2. Retrieve CREs regulated by a specified TF
############################################################

get_tf_cre <- function(
    grn.df,
    tf.name
) {
  
  tf.cre.df <- grn.df %>%
    dplyr::filter(
      toupper(TF) == toupper(tf.name)
    ) %>%
    dplyr::mutate(
      chr = stringr::str_extract(
        Region,
        "^chr[^:]+"
      ),
      start = as.integer(
        stringr::str_extract(
          Region,
          "(?<=:)[0-9]+"
        )
      ),
      end = as.integer(
        stringr::str_extract(
          Region,
          "(?<=-)[0-9]+"
        )
      )
    ) %>%
    dplyr::filter(
      !is.na(chr),
      !is.na(start),
      !is.na(end),
      end >= start
    )
  
  if (nrow(tf.cre.df) == 0) {
    stop(
      "No CREs regulated by TF ",
      tf.name,
      " were found."
    )
  }
  
  ## Preserve the complete region–gene relationships
  tf.grn.df <- tf.cre.df
  
  ## Retain one row per unique genomic region
  tf.cre.df <- tf.cre.df %>%
    dplyr::arrange(
      triplet_rank
    ) %>%
    dplyr::distinct(
      Region,
      .keep_all = TRUE
    )
  
  tf.cre.gr <- GenomicRanges::GRanges(
    seqnames = tf.cre.df$chr,
    ranges = IRanges::IRanges(
      start = tf.cre.df$start,
      end = tf.cre.df$end
    ),
    Region = tf.cre.df$Region,
    Gene = tf.cre.df$Gene,
    TF = tf.cre.df$TF,
    importance_R2G = tf.cre.df$importance_R2G,
    rho_R2G = tf.cre.df$rho_R2G,
    importance_x_rho = tf.cre.df$importance_x_rho,
    importance_x_abs_rho =
      tf.cre.df$importance_x_abs_rho,
    eRegulon_name = tf.cre.df$eRegulon_name,
    importance_TF2G = tf.cre.df$importance_TF2G,
    rho_TF2G = tf.cre.df$rho_TF2G,
    triplet_rank = tf.cre.df$triplet_rank
  )
  
  names(tf.cre.gr) <- tf.cre.df$Region
  
  list(
    grn = tf.grn.df,
    cre_df = tf.cre.df,
    cre_gr = tf.cre.gr
  )
}

rarb.result <- get_tf_cre(
  grn.df = grn.df,
  tf.name = "RARB"
)

thrb.result <- get_tf_cre(
  grn.df = grn.df,
  tf.name = "THRB"
)

rarb.cre.df <- rarb.result$cre_df
rarb.cre.gr <- rarb.result$cre_gr

thrb.cre.df <- thrb.result$cre_df
thrb.cre.gr <- thrb.result$cre_gr

cat(
  "Unique RARB-regulated CREs:",
  length(rarb.cre.gr),
  "\n"
)

cat(
  "Unique THRB-regulated CREs:",
  length(thrb.cre.gr),
  "\n"
)

############################################################
## 3. Find cell-type reproducible peak files
############################################################

peak.dir <- file.path(
  "ArchRProj",
  "mergebyPeriod",
  period,
  "PeakCalls"
)

peak.files <- list.files(
  path = peak.dir,
  pattern = "-reproduciblePeaks\\.gr\\.rds$",
  full.names = TRUE,
  recursive = FALSE
)

if (length(peak.files) == 0) {
  stop(
    "No reproducible peak files found under: ",
    peak.dir
  )
}

peak.file.df <- data.frame(
  peak_file = peak.files,
  file_celltype = sub(
    "-reproduciblePeaks\\.gr\\.rds$",
    "",
    basename(peak.files)
  ),
  stringsAsFactors = FALSE
)

celltype.name.map <- c(
  "Astrocyte" = "Astrocyte",
  "Chandelier" = "Chandelier",
  "Endo" = "Endo",
  "Immune" = "Immune",
  "L2.3.IT" = "L2/3 IT",
  "L4.IT" = "L4 IT",
  "L5.IT" = "L5 IT",
  "L5.6.NP" = "L5/6 NP",
  "L6.CT" = "L6 CT",
  "L6.IT" = "L6 IT",
  "L6.IT.Car3" = "L6 IT Car3",
  "L6b" = "L6b",
  "Lamp5" = "LAMP5",
  "Lamp5.Lhx6" = "LAMP5 LHX6",
  "Micro" = "Microglia",
  "Oligo" = "Oligo",
  "OPC" = "OPC",
  "PC" = "PC",
  "Pvalb" = "PVALB",
  "Sncg" = "SNCG",
  "Sst" = "SST",
  "Vip" = "VIP"
)

peak.file.df$celltype <- unname(
  celltype.name.map[
    peak.file.df$file_celltype
  ]
)

missing.names <- is.na(
  peak.file.df$celltype
)

peak.file.df$celltype[missing.names] <-
  peak.file.df$file_celltype[missing.names]

############################################################
## 4. Safe fraction helper
############################################################

safe_fraction <- function(
    numerator,
    denominator
) {
  
  if (denominator == 0) {
    return(NA_real_)
  }
  
  numerator / denominator
}

############################################################
## 5. Compare RARB and THRB regions within one cell type
############################################################

compare_rarb_thrb_one_celltype <- function(
    peak.file,
    celltype,
    rarb.cre.gr,
    thrb.cre.gr
) {
  
  peak.ct <- readRDS(
    peak.file
  )
  
  if (!inherits(peak.ct, "GRanges")) {
    stop(
      "Peak file for ",
      celltype,
      " is not a GRanges object: ",
      peak.file
    )
  }
  
  peak.ct <- unique(
    peak.ct
  )
  
  ##########################################################
  ## RARB CREs overlapping cell-type peaks
  ##########################################################
  
  ov.rarb.peak <- GenomicRanges::findOverlaps(
    rarb.cre.gr,
    peak.ct,
    ignore.strand = TRUE
  )
  
  rarb.cre.index <- unique(
    queryHits(ov.rarb.peak)
  )
  
  rarb.peak.index <- unique(
    subjectHits(ov.rarb.peak)
  )
  
  rarb.accessible.cre.gr <-
    rarb.cre.gr[rarb.cre.index]
  
  rarb.associated.peak.gr <-
    peak.ct[rarb.peak.index]
  
  ##########################################################
  ## THRB CREs overlapping cell-type peaks
  ##########################################################
  
  ov.thrb.peak <- GenomicRanges::findOverlaps(
    thrb.cre.gr,
    peak.ct,
    ignore.strand = TRUE
  )
  
  thrb.cre.index <- unique(
    queryHits(ov.thrb.peak)
  )
  
  thrb.peak.index <- unique(
    subjectHits(ov.thrb.peak)
  )
  
  thrb.accessible.cre.gr <-
    thrb.cre.gr[thrb.cre.index]
  
  thrb.associated.peak.gr <-
    peak.ct[thrb.peak.index]
  
  ##########################################################
  ## Overlap between accessible RARB and THRB CREs
  ##########################################################
  
  ov.rarb.thrb <- GenomicRanges::findOverlaps(
    rarb.accessible.cre.gr,
    thrb.accessible.cre.gr,
    ignore.strand = TRUE
  )
  
  overlapping.rarb.cre.index <- unique(
    queryHits(ov.rarb.thrb)
  )
  
  overlapping.thrb.cre.index <- unique(
    subjectHits(ov.rarb.thrb)
  )
  
  overlapping.rarb.cre.gr <-
    rarb.accessible.cre.gr[
      overlapping.rarb.cre.index
    ]
  
  overlapping.thrb.cre.gr <-
    thrb.accessible.cre.gr[
      overlapping.thrb.cre.index
    ]
  
  ##########################################################
  ## Shared peaks from the same cell-type peak set
  ##########################################################
  
  shared.peak.index <- intersect(
    rarb.peak.index,
    thrb.peak.index
  )
  
  union.peak.index <- union(
    rarb.peak.index,
    thrb.peak.index
  )
  
  shared.peak.gr <- peak.ct[
    shared.peak.index
  ]
  
  ##########################################################
  ## Summary
  ##########################################################
  
  summary.df <- data.frame(
    celltype = celltype,
    peak_file = basename(peak.file),
    
    ## Complete cell-type peak set
    n_celltype_peaks = length(peak.ct),
    
    ## Total TF-regulated CRE sets
    n_RARB_CREs_total = length(rarb.cre.gr),
    n_THRB_CREs_total = length(thrb.cre.gr),
    
    ## Accessible TF-regulated CREs
    n_RARB_CREs_accessible =
      length(rarb.accessible.cre.gr),
    n_THRB_CREs_accessible =
      length(thrb.accessible.cre.gr),
    
    fraction_RARB_CREs_accessible =
      safe_fraction(
        length(rarb.accessible.cre.gr),
        length(rarb.cre.gr)
      ),
    
    fraction_THRB_CREs_accessible =
      safe_fraction(
        length(thrb.accessible.cre.gr),
        length(thrb.cre.gr)
      ),
    
    ## Cell-type peaks associated with each TF program
    n_RARB_associated_peaks =
      length(rarb.peak.index),
    n_THRB_associated_peaks =
      length(thrb.peak.index),
    
    ## Region-level RARB–THRB overlap
    n_RARB_THRB_overlap_pairs =
      length(ov.rarb.thrb),
    
    n_RARB_CREs_overlapping_THRB =
      length(overlapping.rarb.cre.index),
    
    n_THRB_CREs_overlapping_RARB =
      length(overlapping.thrb.cre.index),
    
    fraction_RARB_CREs_overlapping_THRB =
      safe_fraction(
        length(overlapping.rarb.cre.index),
        length(rarb.accessible.cre.gr)
      ),
    
    fraction_THRB_CREs_overlapping_RARB =
      safe_fraction(
        length(overlapping.thrb.cre.index),
        length(thrb.accessible.cre.gr)
      ),
    
    ## Peak-level overlap
    n_shared_RARB_THRB_peaks =
      length(shared.peak.index),
    
    fraction_RARB_peaks_shared_with_THRB =
      safe_fraction(
        length(shared.peak.index),
        length(rarb.peak.index)
      ),
    
    fraction_THRB_peaks_shared_with_RARB =
      safe_fraction(
        length(shared.peak.index),
        length(thrb.peak.index)
      ),
    
    peak_jaccard_RARB_THRB =
      safe_fraction(
        length(shared.peak.index),
        length(union.peak.index)
      ),
    
    stringsAsFactors = FALSE
  )
  
  list(
    summary = summary.df,
    
    RARB_accessible_CREs =
      rarb.accessible.cre.gr,
    
    THRB_accessible_CREs =
      thrb.accessible.cre.gr,
    
    RARB_associated_peaks =
      rarb.associated.peak.gr,
    
    THRB_associated_peaks =
      thrb.associated.peak.gr,
    
    overlapping_RARB_CREs =
      overlapping.rarb.cre.gr,
    
    overlapping_THRB_CREs =
      overlapping.thrb.cre.gr,
    
    shared_RARB_THRB_peaks =
      shared.peak.gr,
    
    RARB_peak_overlaps =
      ov.rarb.peak,
    
    THRB_peak_overlaps =
      ov.thrb.peak,
    
    RARB_THRB_CRE_overlaps =
      ov.rarb.thrb
  )
}

############################################################
## 6. Run across all cell types
############################################################

rarb.thrb.results <- lapply(
  seq_len(nrow(peak.file.df)),
  function(i) {
    
    compare_rarb_thrb_one_celltype(
      peak.file =
        peak.file.df$peak_file[i],
      celltype =
        peak.file.df$celltype[i],
      rarb.cre.gr =
        rarb.cre.gr,
      thrb.cre.gr =
        thrb.cre.gr
    )
  }
)

names(rarb.thrb.results) <-
  peak.file.df$celltype

############################################################
## 7. Combined summary data frame
############################################################

rarb.thrb.summary <- dplyr::bind_rows(
  lapply(
    rarb.thrb.results,
    `[[`,
    "summary"
  )
) %>%
  dplyr::arrange(
    dplyr::desc(
      peak_jaccard_RARB_THRB
    )
  )

print(rarb.thrb.summary)


library(VennDiagram)
library(GenomicRanges)
library(grid)

plot_rarb_thrb_venn <- function(
    overlap.results,
    celltype,
    output.file = NULL,
    colors = c(
      RARB = "#E64B35",
      THRB = "#4DBBD5"
    ),
    width = 5.5,
    height = 5
) {
  
  if (!celltype %in% names(overlap.results)) {
    stop(
      "Cell type not found: ", celltype,
      ". Available cell types: ",
      paste(names(overlap.results), collapse = ", ")
    )
  }
  
  result <- overlap.results[[celltype]]
  
  rarb.gr <- result$RARB_accessible_CREs
  thrb.gr <- result$THRB_accessible_CREs
  
  ##########################################################
  ## Retrieve unique CRE identifiers
  ##########################################################
  
  get_region_id <- function(gr) {
    
    if (
      "Region" %in% colnames(
        GenomicRanges::mcols(gr)
      ) &&
      !all(
        is.na(
          GenomicRanges::mcols(gr)$Region
        )
      )
    ) {
      
      region.id <- as.character(
        GenomicRanges::mcols(gr)$Region
      )
      
    } else {
      
      region.id <- paste0(
        as.character(
          GenomicRanges::seqnames(gr)
        ),
        ":",
        BiocGenerics::start(gr),
        "-",
        BiocGenerics::end(gr)
      )
    }
    
    unique(region.id)
  }
  
  rarb.regions <- get_region_id(
    rarb.gr
  )
  
  thrb.regions <- get_region_id(
    thrb.gr
  )
  
  ##########################################################
  ## Calculate overlap
  ##########################################################
  
  shared.regions <- intersect(
    rarb.regions,
    thrb.regions
  )
  
  rarb.only <- setdiff(
    rarb.regions,
    thrb.regions
  )
  
  thrb.only <- setdiff(
    thrb.regions,
    rarb.regions
  )
  
  union.regions <- union(
    rarb.regions,
    thrb.regions
  )
  
  n.rarb <- length(rarb.regions)
  n.thrb <- length(thrb.regions)
  n.shared <- length(shared.regions)
  
  if (n.rarb == 0 || n.thrb == 0) {
    stop(
      "At least one accessible CRE set is empty for ",
      celltype,
      ": RARB = ", n.rarb,
      ", THRB = ", n.thrb
    )
  }
  
  proportion.rarb.shared <-
    n.shared / n.rarb
  
  proportion.thrb.shared <-
    n.shared / n.thrb
  
  jaccard <-
    n.shared / length(union.regions)
  
  ##########################################################
  ## Category labels containing directional proportions
  ##########################################################
  
  category.labels <- c(
    paste0(
      "RARB\n",
      scales::percent(
        proportion.rarb.shared,
        accuracy = 0.1
      ),
      " shared"
    ),
    paste0(
      "THRB\n",
      scales::percent(
        proportion.thrb.shared,
        accuracy = 0.1
      ),
      " shared"
    )
  )
  
  ##########################################################
  ## Summary table
  ##########################################################
  
  summary.df <- data.frame(
    celltype = celltype,
    n_RARB_CREs = n.rarb,
    n_THRB_CREs = n.thrb,
    n_shared_CREs = n.shared,
    n_RARB_only = length(rarb.only),
    n_THRB_only = length(thrb.only),
    proportion_RARB_overlapping_THRB =
      proportion.rarb.shared,
    proportion_THRB_overlapping_RARB =
      proportion.thrb.shared,
    jaccard_RARB_THRB = jaccard,
    stringsAsFactors = FALSE
  )
  
  ##########################################################
  ## Create scaled transparent Venn diagram
  ##########################################################
  
  venn.grobs <-
    VennDiagram::draw.pairwise.venn(
      area1 = n.rarb,
      area2 = n.thrb,
      cross.area = n.shared,
      category = category.labels,
      
      ## Transparent circle interiors
      fill = c(
        "#FFFFFF00",
        "#FFFFFF00"
      ),
      
      ## Colored outlines
      col = unname(
        colors[c("RARB", "THRB")]
      ),
      lwd = 2.5,
      lty = "solid",
      
      ## Scale circle areas to CRE counts
      scaled = TRUE,
      euler.d = TRUE,
      
      ## Count labels
      cex = 1.25,
      fontface = "bold",
      
      ## Category labels
      cat.cex = 1.1,
      cat.fontface = "bold",
      cat.col = unname(
        colors[c("RARB", "THRB")]
      ),
      
      ind = FALSE
    )
  
  venn.plot <- do.call(
    grid::grobTree,
    venn.grobs
  )
  
  ##########################################################
  ## Drawing function
  ##########################################################
  
  draw_venn <- function() {
    
    grid::grid.newpage()
    grid::grid.draw(
      venn.plot
    )
    
    ## Cell-type title
    grid::grid.text(
      celltype,
      x = 0.5,
      y = 0.96,
      gp = grid::gpar(
        fontsize = 15,
        fontface = "bold"
      )
    )
    
    ## Jaccard annotation
    grid::grid.text(
      paste0(
        "Shared CREs: ",
        n.shared,
        "   |   Jaccard: ",
        scales::percent(
          jaccard,
          accuracy = 0.1
        )
      ),
      x = 0.5,
      y = 0.05,
      gp = grid::gpar(
        fontsize = 10,
        col = "grey30"
      )
    )
  }
  
  ##########################################################
  ## Draw interactively
  ##########################################################
  
  draw_venn()
  
  ##########################################################
  ## Optional output
  ##########################################################
  
  if (!is.null(output.file)) {
    
    dir.create(
      dirname(output.file),
      recursive = TRUE,
      showWarnings = FALSE
    )
    
    extension <- tolower(
      tools::file_ext(output.file)
    )
    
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
      
      stop(
        "output.file must end with .pdf or .png"
      )
    }
    
    draw_venn()
    grDevices::dev.off()
  }
  
  invisible(
    list(
      plot = venn.plot,
      summary = summary.df,
      RARB_only = rarb.only,
      THRB_only = thrb.only,
      shared = shared.regions
    )
  )
}

l23.venn <- plot_rarb_thrb_venn(
  overlap.results = rarb.thrb.results,
  celltype = "L6 CT",
  output.file = file.path(
    '../BrainVar2-RNA-V2/result/fig4/N12_RARBTHRB_regulon_linkedCRE_overlapping/',
    "P10_L6CT_RARB_THRB_CRE_venn.pdf"
  )
)

l23.venn$summary