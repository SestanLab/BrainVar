##################################################
## Project: BrainVar2 SCENIC+ Analysis
## Script purpose: Load SCENIC+ results in R and visualize TF activity
## Date: 2025-03-04
## Author: Yuting Liu
##################################################

## Section: Set Environment
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-ATAC")

# Load Required Libraries
library(Seurat)
library(SCopeLoomR)
library(AUCell)
library(SCENIC)
library(tidyverse)
library(ComplexHeatmap)
library(zellkonverter)
library(SummarizedExperiment)
library(reshape2)

library(dplyr)
library(ggplot2)


## Section: load eregulons
##################################################
calculate_Jaccard <- function(a = 5, b = 6){
  
  # Load eRegulon files
  p5_file <- "/home/yl2699/ycga_work/BrainVar2-ATAC/data/scenicplus/res_peakbyperiod/P5/outs/scplus_pipeline/Snakemake/eRegulon_direct.tsv"
  p6_file <- "/home/yl2699/ycga_work/BrainVar2-ATAC/data/scenicplus/res_peakbyperiod/P6/outs/scplus_pipeline/Snakemake/eRegulon_direct.tsv"
  
  eregulon_p5 <- read_tsv(p5_file, col_types = cols())
  eregulon_p6 <- read_tsv(p6_file, col_types = cols())
  
  # subset shared activator
  eregulon.name.p5 <- grep("_direct_\\+/\\+", unique(eregulon_p5$eRegulon_name), value = T)
  eregulon.name.p6 <- grep("_direct_\\+/\\+", unique(eregulon_p6$eRegulon_name), value = T)
  
  selected_eRegulon_names <- intersect(eregulon.name.p5, eregulon.name.p6)
  
  # jaccard index of eregulons
  jaccard_regulons <- length(selected_eRegulon_names) / (length(eregulon.name.p5)+length(eregulon_p6)-length(selected_eRegulon_names))
  
  # subset selected regulons
  eregulon_p5 <- eregulon_p5[which(eregulon_p5$eRegulon_name %in% selected_eRegulon_names),]
  eregulon_p6 <- eregulon_p6[which(eregulon_p6$eRegulon_name %in% selected_eRegulon_names),]
  
  
  
  # Select only the relevant columns
  eregulon_p5 <- eregulon_p5 %>% select(TF, Gene, Region, eRegulon_name)
  eregulon_p6 <- eregulon_p6 %>% select(TF, Gene, Region, eRegulon_name)
  
  
  # Function to convert region string (chr:start-end) into GRanges object
  convert_to_granges <- function(df) {
    df <- df %>%
      separate(Region, into = c("chr", "pos"), sep = ":", remove = FALSE) %>%
      separate(pos, into = c("start", "end"), sep = "-", convert = TRUE) %>%
      mutate(chr = as.factor(chr))  # Ensure chromosome is a factor
    
    # Convert to GenomicRanges
    gr <- GRanges(seqnames = df$chr,
                  ranges = IRanges(start = df$start, end = df$end),
                  TF = df$TF,
                  Gene = df$Gene)
    return(gr)
  }
  
  # Convert regions to GenomicRanges
  gr_p5 <- convert_to_granges(eregulon_p5)
  gr_p6 <- convert_to_granges(eregulon_p6)
  
  
  
  ## Section: overlapping of target genes and regions
  ##################################################
  # Function to compute overlap statistics per TF
  compute_tf_overlap <- function(gr_p5, gr_p6) {
    # Extract unique TFs
    all_tfs <- unique(c(gr_p5$TF, gr_p6$TF))
    
    overlap_list <- list()
    
    for (tf in all_tfs) {
      # Extract gene and region sets for this TF in P5 and P6
      genes_p5 <- unique(gr_p5$Gene[gr_p5$TF == tf])
      genes_p6 <- unique(gr_p6$Gene[gr_p6$TF == tf])
      regions_p5 <- gr_p5[gr_p5$TF == tf]
      regions_p6 <- gr_p6[gr_p6$TF == tf]
      
      # Compute unique counts
      num_genes_p5 <- length(genes_p5)
      num_genes_p6 <- length(genes_p6)
      num_regions_p5 <- length(regions_p5)
      num_regions_p6 <- length(regions_p6)
      
      # Compute overlaps
      overlap_genes <- length(intersect(genes_p5, genes_p6))
      overlap_regions <- length(unique(subjectHits(findOverlaps(regions_p5, regions_p6))))
      
      # Compute Jaccard index
      jaccard_genes <- ifelse((num_genes_p5 + num_genes_p6 - overlap_genes) > 0, 
                              overlap_genes / (num_genes_p5 + num_genes_p6 - overlap_genes), 0)
      jaccard_regions <- ifelse((num_regions_p5 + num_regions_p6 - overlap_regions) > 0, 
                                overlap_regions / (num_regions_p5 + num_regions_p6 - overlap_regions), 0)
      
      # Store results
      overlap_list[[tf]] <- data.frame(
        TF = tf,
        TargetGenes_P5 = num_genes_p5,
        TargetGenes_P6 = num_genes_p6,
        OverlapGenes = overlap_genes,
        Jaccard_Genes = jaccard_genes,
        TargetRegions_P5 = num_regions_p5,
        TargetRegions_P6 = num_regions_p6,
        OverlapRegions = overlap_regions,
        Jaccard_Regions = jaccard_regions
      )
    }
    
    return(bind_rows(overlap_list))
  }
  
  # Compute overlaps
  overlap_data <- compute_tf_overlap(gr_p5, gr_p6)
  
  jaccard_genes <- mean(overlap_data$Jaccard_Genes)
  jaccard_regions <- mean(overlap_data$Jaccard_Regions)
  
  return(list('regulon' = jaccard_regulons, 'gene' = jaccard_genes, 'region' = jaccard_regions))
}


# Define periods (P3-P11)
periods <- paste0("P", 3:11)

# Define file paths for each period
base_path <- "/home/yl2699/ycga_work/BrainVar2-ATAC/data/scenicplus/res_peakbyperiod/"
file_paths <- setNames(paste0(base_path, periods, "/outs/scplus_pipeline/Snakemake/eRegulon_direct.tsv"), periods)

# Function to extract direct activator regulon names
get_eregulon_names <- function(file) {
  eregulon_data <- read_tsv(file, col_types = cols())
  grep("_direct_\\+/\\+", unique(eregulon_data$eRegulon_name), value = TRUE)
}

# Load regulons for each period
eregulon_list <- lapply(file_paths, get_eregulon_names)

# Function to compute Jaccard index
compute_jaccard <- function(set1, set2) {
  length(intersect(set1, set2)) / length(union(set1, set2))
}

# Create matrices to store Jaccard indices
jaccard_regulon_matrix <- matrix(NA, nrow = length(periods), ncol = length(periods), dimnames = list(periods, periods))
jaccard_gene_matrix <- matrix(NA, nrow = length(periods), ncol = length(periods), dimnames = list(periods, periods))
jaccard_region_matrix <- matrix(NA, nrow = length(periods), ncol = length(periods), dimnames = list(periods, periods))

# Function to extract and process eRegulon data
get_eregulon_data <- function(file, selected_names) {
  eregulon_data <- read_tsv(file, col_types = cols()) %>%
    filter(eRegulon_name %in% selected_names) %>%
    select(TF, Gene, Region, eRegulon_name)
  return(eregulon_data)
}

# Function to convert region string (chr:start-end) into GRanges
convert_to_granges <- function(df) {
  df <- df %>%
    separate(Region, into = c("chr", "pos"), sep = ":", remove = FALSE) %>%
    separate(pos, into = c("start", "end"), sep = "-", convert = TRUE) %>%
    mutate(chr = as.factor(chr))
  
  gr <- GRanges(seqnames = df$chr,
                ranges = IRanges(start = df$start, end = df$end),
                TF = df$TF,
                Gene = df$Gene)
  return(gr)
}

# Function to compute overlap statistics per TF
compute_tf_overlap <- function(gr_p1, gr_p2) {
  all_tfs <- unique(c(gr_p1$TF, gr_p2$TF))
  
  overlap_list <- list()
  
  for (tf in all_tfs) {
    genes_p1 <- unique(gr_p1$Gene[gr_p1$TF == tf])
    genes_p2 <- unique(gr_p2$Gene[gr_p2$TF == tf])
    regions_p1 <- gr_p1[gr_p1$TF == tf]
    regions_p2 <- gr_p2[gr_p2$TF == tf]
    
    num_genes_p1 <- length(genes_p1)
    num_genes_p2 <- length(genes_p2)
    num_regions_p1 <- length(regions_p1)
    num_regions_p2 <- length(regions_p2)
    
    overlap_genes <- length(intersect(genes_p1, genes_p2))
    overlap_regions <- length(unique(subjectHits(findOverlaps(regions_p1, regions_p2))))
    
    jaccard_genes <- ifelse((num_genes_p1 + num_genes_p2 - overlap_genes) > 0, 
                            overlap_genes / (num_genes_p1 + num_genes_p2 - overlap_genes), 0)
    jaccard_regions <- ifelse((num_regions_p1 + num_regions_p2 - overlap_regions) > 0, 
                              overlap_regions / (num_regions_p1 + num_regions_p2 - overlap_regions), 0)
    
    overlap_list[[tf]] <- data.frame(
      TF = tf,
      Jaccard_Genes = jaccard_genes,
      Jaccard_Regions = jaccard_regions
    )
  }
  
  return(bind_rows(overlap_list))
}

# Compute Jaccard indices for all period pairs
# Compute Jaccard indices for all period pairs
for (i in seq_along(periods)) {
  for (j in seq_along(periods)) {
    if (i == j) {
      jaccard_regulon_matrix[i, j] <- 1
      jaccard_gene_matrix[i, j] <- 1
      jaccard_region_matrix[i, j] <- 1
    } else if (i < j) {
      selected_names <- intersect(eregulon_list[[periods[i]]], eregulon_list[[periods[j]]])
      jaccard_regulon_matrix[i, j] <- compute_jaccard(eregulon_list[[periods[i]]], eregulon_list[[periods[j]]])
      
      eregulon_p1 <- get_eregulon_data(file_paths[[periods[i]]], selected_names)
      eregulon_p2 <- get_eregulon_data(file_paths[[periods[j]]], selected_names)
      
      gr_p1 <- convert_to_granges(eregulon_p1)
      gr_p2 <- convert_to_granges(eregulon_p2)
      
      overlap_data <- compute_tf_overlap(gr_p1, gr_p2)
      
      jaccard_gene_matrix[i, j] <- mean(overlap_data$Jaccard_Genes, na.rm = TRUE)
      jaccard_region_matrix[i, j] <- mean(overlap_data$Jaccard_Regions, na.rm = TRUE)
    } else {
      # Mask lower triangle (set to NA)
      jaccard_regulon_matrix[i, j] <- NA
      jaccard_gene_matrix[i, j] <- NA
      jaccard_region_matrix[i, j] <- NA
    }
  }
}




# Convert matrices to data frames for visualization
jaccard_regulon_df <- melt(jaccard_regulon_matrix, na.rm = TRUE)
jaccard_gene_df <- melt(jaccard_gene_matrix, na.rm = TRUE)
jaccard_region_df <- melt(jaccard_region_matrix, na.rm = TRUE)

# Function to plot heatmaps

plot_heatmap <- function(data, title) {
  ggplot(data, aes(Var1, Var2, fill = value)) +
    geom_tile() +
    scale_fill_gradient(#colors = brewer.pal(9, 'Reds'),
                        low = "white", high = "black",
                        limits = c(0, 1), 
                        name = "Jaccard Index") +  # Ensure scale is 0-1
    theme_minimal() +
    theme(axis.text.x = element_text(vjust = 0.5, hjust = 0.5, size = 10),
          axis.text.y = element_text(size = 10),
          axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          axis.ticks = element_blank(),
          panel.grid = element_blank(),
          legend.position = "right") +
    scale_x_discrete(position = "top") +  # Move column labels to the top
    coord_fixed() +
    ggtitle(title)
}


# Plot heatmaps
p1 <- plot_heatmap(jaccard_regulon_df, "eRegulons")
p2 <- plot_heatmap(jaccard_gene_df, "Target Genes")
p3 <- plot_heatmap(jaccard_region_df, "Regulatory Regions")

pdf('results_scenic/N7_compare_GRN_multiple_periods/Jaccardindex_regulon_gene_regions_acrossperiod_heatmap.pdf',
    width = 4*3, height = 4)
p1+p2+p3
dev.off()
