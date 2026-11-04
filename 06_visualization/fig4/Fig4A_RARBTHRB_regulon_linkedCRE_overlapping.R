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

#------------------#
# Load GRN per period
#------------------#
get_grn <- function(period) {
  fread(paste0("data/scenicplus/res_peakbyperiod/", period, "/outs/scplus_pipeline/Snakemake/eRegulon_direct.tsv")) %>%
    filter(str_detect(eRegulon_name, "\\+/\\+")) 
}

period = 'P10'
grn.df = get_grn(period)

##################################################
## Section: get THRB-linked CREs
##################################################
############################################################
## Retrieve CREs regulated by TF THRB
############################################################

thrb.cre.df <- grn.df %>%
  dplyr::filter(
    toupper(TF) == "RARB"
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
  ) %>%
  dplyr::arrange(
    triplet_rank
  ) %>%
  dplyr::distinct(
    Region,
    .keep_all = TRUE
  )

if (nrow(thrb.cre.df) == 0) {
  stop("No CREs regulated by TF THRB were found in grn.df.")
}

thrb.cre.gr <- GenomicRanges::GRanges(
  seqnames = thrb.cre.df$chr,
  ranges = IRanges(
    start = thrb.cre.df$start,
    end = thrb.cre.df$end
  ),
  Region = thrb.cre.df$Region,
  Gene = thrb.cre.df$Gene,
  TF = thrb.cre.df$TF,
  importance_R2G = thrb.cre.df$importance_R2G,
  rho_R2G = thrb.cre.df$rho_R2G,
  importance_x_rho = thrb.cre.df$importance_x_rho,
  importance_x_abs_rho = thrb.cre.df$importance_x_abs_rho,
  eRegulon_name = thrb.cre.df$eRegulon_name,
  importance_TF2G = thrb.cre.df$importance_TF2G,
  rho_TF2G = thrb.cre.df$rho_TF2G,
  triplet_rank = thrb.cre.df$triplet_rank
)

thrb.cre.gr <- unique(thrb.cre.gr)

cat("THRB-regulated GRN rows:", nrow(thrb.cre.df), "\n")
cat("Unique THRB-regulated CREs:", length(thrb.cre.gr), "\n")
cat(
  "Genes linked to THRB-regulated CREs:",
  dplyr::n_distinct(thrb.cre.df$Gene),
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
    "No reproducible peak files were found under: ",
    peak.dir
  )
}

## Extract cell-type names from filenames
peak.file.df <- data.frame(
  peak_file = peak.files,
  file_celltype = sub(
    "-reproduciblePeaks\\.gr\\.rds$",
    "",
    basename(peak.files)
  ),
  stringsAsFactors = FALSE
)

## Convert filename labels into display labels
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
  celltype.name.map[peak.file.df$file_celltype]
)

## Keep the original filename-derived name for unmapped cell types
missing.names <- is.na(peak.file.df$celltype)

peak.file.df$celltype[missing.names] <-
  peak.file.df$file_celltype[missing.names]

print(peak.file.df)

############################################################
## 4. Calculate overlap for each cell type
############################################################

calculate_celltype_overlap <- function(
    peak.file,
    celltype,
    thrb.cre.gr
) {
  
  peak.ct <- readRDS(peak.file)
  
  if (!inherits(peak.ct, "GRanges")) {
    stop(
      "The peak file for ",
      celltype,
      " does not contain a GRanges object: ",
      peak.file
    )
  }
  
  peak.ct <- unique(peak.ct)
  
  ov <- GenomicRanges::findOverlaps(
    thrb.cre.gr,
    peak.ct,
    ignore.strand = TRUE
  )
  
  thrb.index <- unique(queryHits(ov))
  peak.index <- unique(subjectHits(ov))
  
  overlapping.thrb.gr <- thrb.cre.gr[thrb.index]
  overlapping.peak.gr <- peak.ct[peak.index]
  
  summary.df <- data.frame(
    celltype = celltype,
    peak_file = basename(peak.file),
    n_THRB_CREs_total = length(thrb.cre.gr),
    n_celltype_peaks = length(peak.ct),
    n_THRB_CREs_overlapping = length(thrb.index),
    fraction_THRB_CREs_overlapping =
      length(thrb.index) / length(thrb.cre.gr),
    n_celltype_peaks_overlapping_THRB_CREs =
      length(peak.index),
    fraction_celltype_peaks_overlapping_THRB_CREs =
      length(peak.index) / length(peak.ct),
    n_overlap_pairs = length(ov),
    stringsAsFactors = FALSE
  )
  
  list(
    summary = summary.df,
    overlapping_THRB_CREs = overlapping.thrb.gr,
    overlapping_celltype_peaks = overlapping.peak.gr,
    overlaps = ov
  )
}

overlap.results <- lapply(
  seq_len(nrow(peak.file.df)),
  function(i) {
    
    calculate_celltype_overlap(
      peak.file = peak.file.df$peak_file[i],
      celltype = peak.file.df$celltype[i],
      thrb.cre.gr = thrb.cre.gr
    )
  }
)

names(overlap.results) <- peak.file.df$celltype

############################################################
## 5. Combine overlap summaries
############################################################

overlap.summary <- dplyr::bind_rows(
  lapply(
    overlap.results,
    `[[`,
    "summary"
  )
) %>%
  dplyr::arrange(
    dplyr::desc(fraction_THRB_CREs_overlapping),
    dplyr::desc(n_THRB_CREs_overlapping)
  )

print(overlap.summary)

############################################################
## Bar plot: fraction of THRB-regulated CREs overlapping
## reproducible peaks in each cell type
############################################################

library(dplyr)
library(ggplot2)
library(scales)

plot.df <- overlap.summary %>%
  dplyr::arrange(
    fraction_THRB_CREs_overlapping
  ) %>%
  dplyr::mutate(
    celltype = factor(
      celltype,
      levels = celltype
    )
  )

p.overlap <- ggplot(
  plot.df,
  aes(
    x = celltype,
    y = fraction_THRB_CREs_overlapping,
    fill = celltype
  )
) +
  geom_col(
    width = 0.75,
    color = NA
  ) +
  geom_text(
    aes(
      label = paste0(
        n_THRB_CREs_overlapping,
        "/",
        n_THRB_CREs_total
      )
    ),
    hjust = -0.15,
    size = 3
  ) +
  scale_y_continuous(
    labels = scales::percent_format(
      accuracy = 1
    ),
    expand = expansion(
      mult = c(0, 0.15)
    )
  ) +
  coord_flip(
    clip = "off"
  ) +
  labs(
    x = NULL,
    y = "Fraction of THRB-regulated CREs overlapping peaks"
  ) +
  guides(
    fill = "none"
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    axis.text = element_text(
      color = "black"
    ),
    axis.title = element_text(
      color = "black"
    ),
    plot.margin = margin(
      t = 5,
      r = 30,
      b = 5,
      l = 5
    )
  )

p.overlap


thrb.cre.bed3 <- thrb.cre.df %>%
  dplyr::transmute(
    chr = chr,
    start = start - 1L,
    end = end
  ) %>%
  dplyr::distinct() %>%
  dplyr::arrange(
    GenomeInfoDb::rankSeqlevels(chr),
    start,
    end
  )

data.table::fwrite(
  thrb.cre.bed3,
  file = file.path(
    '../BrainVar2-RNA-V2/data/RA-TH-interaction/',
    paste0(period, "_RARB_regulated_CREs_hg38.bed")
  ),
  sep = "\t",
  col.names = FALSE,
  quote = FALSE
)
