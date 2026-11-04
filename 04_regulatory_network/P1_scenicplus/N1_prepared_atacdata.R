##################################################
## Project: bv atac
## Script purpose: retrieve peak matrix for scenicplus
## Date: 2025-01-12
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-ATAC")


# data
library(Seurat)
library(ArchR)
library(SingleCellExperiment)
library(GenomicFeatures)
library(BSgenome.Hsapiens.UCSC.hg38)

# format
library(data.table)
library(tidyverse)


set.seed(100)



## Section: prepare RNA/ATAC meta data
##################################################
# prepare rna meta

getRNAMeta <- function(){
  library(zellkonverter)
  library(SummarizedExperiment)
  library(dplyr)
  library(readr)
  
  # Define the directory containing the .h5ad files
  data_dir <- "/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA/data/whole_dataset_files"
  
  # List all .h5ad files in the directory
  h5ad_files <- list.files(data_dir, pattern = "*.h5ad", full.names = TRUE)
  
  # Process each file
  for (file in h5ad_files) {
    # Load H5AD file
    sce <- zellkonverter::readH5AD(file)
    
    # Extract colData and convert to dataframe
    coldata <- as.data.frame(colData(sce))
    
    # Extract period number from filename (assuming consistent naming structure)
    file_name <- basename(file)
    period_num <- sub("BrainVar2_period_([0-9]+)_.*", "\\1", file_name)
    
    # Define output file name
    output_file <- file.path(data_dir, paste0("BrainVar2_period_", period_num, "_meta.tsv"))
    
    # Save to TSV
    write_tsv(coldata, output_file)
    
    # Print status
    message("Saved: ", output_file)
  }
  
}


# prepare atac meta
getATACMeta <- function(){
  library(ArchR)
  library(data.table)
  
  # Define base directories
  archr_base_dir <- "/gpfs/ycga/work/sestan/yl2699/BrainVar2-ATAC/ArchRProj/mergebyPeriod"
  barcode_base_dir <- "data/peakmatrix_peakbyperiod"
  output_dir <- "data/peakmatrix_peakbyperiod"
  
  # Get the list of period directories (P3, P4, P5, ... P15)
  periods <- list.dirs(archr_base_dir, recursive = FALSE, full.names = FALSE)
  
  # Loop through each period folder
  for (period in periods) {
    
    # Construct file paths
    barcode_file <- file.path(barcode_base_dir, paste0(period, "_atac_peakmatrix_peakbyperiod_barcodes.tsv"))
    proj_path <- file.path(archr_base_dir, period)
    
    # Check if barcode file exists
    if (!file.exists(barcode_file)) {
      message("Skipping ", period, " (barcode file missing)")
      next
    }
    
    # Load barcode file
    df <- fread(barcode_file, header = FALSE)
    
    # Load ArchR project
    proj <- loadArchRProject(proj_path)
    
    # Extract metadata (cellColData)
    meta <- data.frame(proj@cellColData)
    
    # Sort metadata according to barcode order
    meta <- meta[match(df$V1, meta$rna_cellid), ]
    
    # Define output file path
    output_file <- file.path(output_dir, paste0(period, "_atac_peakmatrix_peakbyperiod_meta.tsv"))
    
    # Save the sorted metadata
    write.table(meta, file = output_file, sep = "\t", row.names = TRUE, col.names = TRUE, quote = FALSE)
    
    # Print progress
    message("Processed: ", period)
  }
  
}


## Section: get shared cells per period
##################################################
library(zellkonverter)
library(SummarizedExperiment)
library(data.table)
library(Matrix)

# Define directories
atac_dir <- "/gpfs/ycga/work/sestan/yl2699/BrainVar2-ATAC/data/peakmatrix_peakbyperiod"
rna_dir <- "/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA/data/whole_dataset_files"
output_dir <- "/gpfs/ycga/work/sestan/yl2699/BrainVar2-ATAC/data/scenicplus/shared_cells_multiome"

# Ensure output directory exists
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Get available periods (P10, P11, P12, etc.)
periods <- paste0('P',3:15)  # Adjust based on available periods

# Process each period
for (period in periods) {
  
  message("Processing: ", period)
  
  # Load ATAC barcodes
  atac_barcodes_file <- file.path(atac_dir, paste0(period, "_atac_peakmatrix_peakbyperiod_barcodes.tsv"))
  if (!file.exists(atac_barcodes_file)) {
    message("Skipping ", period, " (ATAC barcodes file missing)")
    next
  }
  atac_barcodes <- fread(atac_barcodes_file, header = FALSE)$V1
  
  # Load RNA barcodes from H5AD
  rna_h5ad_file <- file.path(rna_dir, paste0("BrainVar2_", period, "_D250115.h5ad"))
  if (!file.exists(rna_h5ad_file)) {
    message("Skipping ", period, " (RNA H5AD file missing)")
    next
  }
  rna_data <- readH5AD(rna_h5ad_file)
  rna_barcodes <- colnames(rna_data)
  
  # Identify shared barcodes
  shared_barcodes <- intersect(atac_barcodes, rna_barcodes)
  if (length(shared_barcodes) == 0) {
    message("No shared barcodes for ", period)
    next
  }
  
  # downsample for p12
  if(period == 'P12'){
    shared_barcodes <- sample( shared_barcodes, size = 80000)
  }
  
  # Ensure order consistency
  shared_barcodes <- sort(shared_barcodes)
  
  # Subset ATAC files while keeping the same order
  atac_meta_file <- file.path(atac_dir, paste0(period, "_atac_peakmatrix_peakbyperiod_meta.tsv"))
  atac_ct_file <- file.path(atac_dir, paste0(period, "_atac_peakmatrix_peakbyperiod_ct.mtx"))
  atac_peakcoords_file <- file.path(atac_dir, paste0(period, "_atac_peakmatrix_peakbyperiod_peakcoords.tsv"))
  
  if (file.exists(atac_meta_file)) {
    atac_meta <- fread(atac_meta_file)
    atac_meta <- atac_meta[match(shared_barcodes, atac_meta$rna_cellid), ]
    fwrite(atac_meta, file.path(output_dir, paste0(period, "_atac_peakmatrix_peakbyperiod_sharedcells_meta.tsv")), sep = "\t")
  }
  
  if (file.exists(atac_ct_file)) {
    atac_ct <- readMM(atac_ct_file)
    atac_ct <- atac_ct[, match(shared_barcodes, atac_barcodes)]
    writeMM(atac_ct, file.path(output_dir, paste0(period, "_atac_peakmatrix_peakbyperiod_sharedcells_ct.mtx")))
  }
  
  if (file.exists(atac_peakcoords_file)) {
    file.copy(atac_peakcoords_file, file.path(output_dir, paste0(period, "_atac_peakmatrix_peakbyperiod_sharedcells_peakcoords.tsv")), overwrite = TRUE)
  }
  
  fwrite(data.table(shared_barcodes), file.path(output_dir, paste0(period, "_atac_peakmatrix_peakbyperiod_sharedcells_barcodes.tsv")), col.names = FALSE)
  
  # Subset RNA data while keeping the same order
  rna_subset <- rna_data[, shared_barcodes]
  writeH5AD(rna_subset, file.path(output_dir, paste0("BrainVar2_", period, "_sharedcells_RNA_D250222.h5ad")))
  
  message("Completed: ", period)
}



## Section: add celltype_v2 
##################################################
library(data.table)

process_period_data <- function(period) {
  # Define directories
 
  atac_file <- file.path("data/multiome_sharedcells", paste0(period, "_atac_peakmatrix_peakbyperiod_sharedcells_meta.tsv"))
  rna_file <- file.path("../BrainVar2-RNA/data/whole_dataset_files", paste0("BrainVar2_", period, "_meta_D250115.tsv"))
  
  # Read ATAC and RNA metadata
  df.atac <- fread(atac_file)
  df.rna <- fread(rna_file)
  
  # Match RNA metadata based on cell ID
  df.rna <- df.rna[match(df.atac$rna_cellid, df.rna$cell_id), ]
  df.atac$rna_celltype_v2 <- df.rna$celltype_v2
  
  # Write updated file
  #output_file <- file.path(output_dir, paste0(period, "_atac_peakmatrix_peakbyperiod_sharedcells_meta.tsv"))
  fwrite(df.atac, atac_file, sep = "\t")
  
 # cat("✅ Processed and saved:", ofile, "\n")
}

# Example usage:
# process_period_data("P3")

lapply(paste0('P', 3:15), process_period_data)
