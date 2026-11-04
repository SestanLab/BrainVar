##################################################
## Project: bvar
## Script purpose: integrate prenatal data as 5kb tile, all metadata QC cells
## Date: March 03, 2026
## Author: Yuting Liu
##################################################

setwd("/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-ATAC")

library(ArchR)
library(GenomicFeatures)
library(BSgenome.Hsapiens.UCSC.hg38)
library(data.table)
library(tidyverse)
library(stringr)
library(harmony)
library(harmony)

if (!exists("HarmonyMatrix")) {
  HarmonyMatrix <- harmony::RunHarmony
}

# -------------------------
# User inputs
# -------------------------
arrow_root <- "/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-ATAC/Arrow"
meta_csv   <- "/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-ATAC/data/ATAC_P3-P15_meta_D240727.csv"

out_dir <- "/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-ATAC/ArchRProj/mergeall/ArchRProj_metaAllCells_5kbTile/"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

threads <- 20
seed <- 42
group_col <- "Sample"
tile_size <- 5000

# -------------------------
# ArchR setup
# -------------------------
genomeAnnotation.hg <- readRDS("data/ArchrGenomeAnotation_custom_GRCh38v41-ARC.rds")
geneAnnotaion.hg   <- readRDS("data/ArchrGeneAnnotation_custom_GRCh38v41-ARC.rds")

addArchRThreads(threads = threads)
set.seed(seed)

# ============================================================
# Create ArchR project from all metadata QC-passed cells
# ============================================================

createproj <- function() {
  
  arrow_files <- list.files(
    path = arrow_root,
    pattern = "\\.arrow$",
    recursive = TRUE,
    full.names = TRUE
  )
  
  if (length(arrow_files) == 0) {
    stop("No .arrow files found under: ", arrow_root)
  }
  
  
  message("Found Arrow files: ", length(arrow_files))
  
  proj <- ArchRProject(
    ArrowFiles = arrow_files,
    outputDirectory = file.path(out_dir, "tmp_full_project"),
    copyArrows = FALSE,
    geneAnnotation = geneAnnotaion.hg,
    genomeAnnotation = genomeAnnotation.hg
  )
  
  message("Project cells before metadata filter: ", nCells(proj))
  
  # -------------------------
  # Read metadata
  # -------------------------
  meta <- fread(meta_csv)
  cell_col <- colnames(meta)[1]
  
  if (!group_col %in% colnames(meta)) {
    stop(
      "Metadata missing required column: ", group_col,
      "\nColumns are: ", paste(colnames(meta), collapse = ", ")
    )
  }
  
  meta_cells <- meta[[cell_col]]
  in_proj <- meta_cells %in% proj$cellNames
  
  message("Metadata rows: ", nrow(meta))
  message("Metadata rows matching project cells: ", sum(in_proj))
  
  meta2 <- meta[in_proj]
  
  if (nrow(meta2) == 0) {
    stop(
      "No metadata cell IDs matched proj$cellNames.\n",
      "Example proj cell: ", proj$cellNames[1], "\n",
      "Example meta cell: ", meta_cells[1]
    )
  }
  
  qc_cells <- unique(meta2[[cell_col]])
  message("Keeping all QC-passed metadata cells: ", length(qc_cells))
  
  # -------------------------
  # Subset project to all metadata QC cells
  # -------------------------
  proj_meta <- subsetArchRProject(
    ArchRProj = proj,
    cells = qc_cells,
    outputDirectory = out_dir,
    dropCells = TRUE,
    force = TRUE
  )
  
  message("Project cells after metadata filter: ", nCells(proj_meta))
  
  # -------------------------
  # Add metadata
  # -------------------------
  meta_df <- as.data.frame(meta2)
  rownames(meta_df) <- meta_df[[cell_col]]
  meta_df_to_add <- meta_df[, setdiff(colnames(meta_df), cell_col), drop = FALSE]
  
  common <- intersect(proj_meta$cellNames, rownames(meta_df_to_add))
  message("Re-attaching metadata for cells: ", length(common))
  
  for (col in colnames(meta_df_to_add)) {
    message("Adding metadata column: ", col)
    
    proj_meta <- addCellColData(
      ArchRProj = proj_meta,
      data = meta_df_to_add[common, col],
      cells = common,
      name = col,
      force = TRUE
    )
  }
  
  # -------------------------
  # Add 5kb TileMatrix
  # -------------------------
  message("Computing 5kb TileMatrix...")
  
  proj_meta <- addTileMatrix(
    input = proj_meta,
    tileSize = tile_size,
    binarize = TRUE,
    excludeChr = c("chrM", "chrY"),
    force = TRUE
  )
  
  message(
    "Available matrices: ",
    paste(getAvailableMatrices(proj_meta), collapse = ", ")
  )
  
  saveArchRProject(
    ArchRProj = proj_meta,
    outputDirectory = out_dir,
    load = FALSE
  )
  
  message("DONE. Project saved to: ", out_dir)
}


addHarmony2 <- function(
    ArchRProj = NULL,
    reducedDims = "IterativeLSI",
    dimsToUse = NULL,
    scaleDims = NULL,
    corCutOff = 0.75,
    name = "Harmony",
    groupBy = "Sample",
    verbose = TRUE,
    force = FALSE,
    ...
) {
  
  if (!is.null(ArchRProj@reducedDims[[name]]) && !force) {
    stop("Error name in reducedDims already exists. Set force = TRUE or use a different name.")
  }
  
  mat <- getReducedDims(
    ArchRProj = ArchRProj,
    reducedDims = reducedDims,
    dimsToUse = dimsToUse,
    scaleDims = scaleDims,
    corCutOff = corCutOff
  )
  
  meta <- data.frame(
    getCellColData(
      ArchRProj = ArchRProj,
      select = groupBy
    )[rownames(mat), , drop = FALSE]
  )
  
  meta[[groupBy]] <- as.factor(meta[[groupBy]])
  
  harmonyMat <- harmony::RunHarmony(
    data_mat = mat,
    meta_data = meta,
    vars_use = groupBy,
    verbose = verbose,
    plot_convergence = FALSE,
    ...
  )
  
  if (nrow(harmonyMat) != nrow(mat) && ncol(harmonyMat) == nrow(mat)) {
    harmonyMat <- t(harmonyMat)
  }
  
  ArchRProj@reducedDims[[name]] <- S4Vectors::SimpleList(
    matDR = harmonyMat,
    params = list(
      reducedDims = reducedDims,
      dimsToUse = dimsToUse,
      scaleDims = scaleDims,
      corCutOff = corCutOff,
      groupBy = groupBy,
      harmony_version = as.character(packageVersion("harmony"))
    ),
    date = Sys.time(),
    scaleDims = NA,
    corToDepth = NA
  )
  
  ArchRProj
}


#createproj()
runRed <- function(){
  # ============================================================
  # LSI
  # ============================================================
  
  proj <- loadArchRProject(out_dir)
  
  proj <- addIterativeLSI(
    ArchRProj = proj,
    force = TRUE,
    saveIterations = FALSE,
    sampleCellsFinal = 100000
  )
  

  # ==========================================
  
  proj <- addHarmony2(
    ArchRProj = proj,
    reducedDims = "IterativeLSI",
    name = "Harmony",
    groupBy = "Sample",
    force = TRUE
  )
  
  proj <- addUMAP(
    ArchRProj = proj, 
    reducedDims = "Harmony", 
    name = "UMAPHarmony", 
    force = T
  )
  proj = saveArchRProject(proj)
}





redumap <- function(){
  
  # Harmony batch correction by Sample
  # ============================================================
  proj <- loadArchRProject(out_dir)
  
  proj <- addUMAP(
    ArchRProj = proj, 
    reducedDims = "Harmony", 
    name = "UMAPHarmony", 
    force = T
  )
  proj = saveArchRProject(proj)
  
  # ============================================================
  # Save plots, coords, metadata
  # ============================================================
  
  plotEmbedding(
    ArchRProj = proj,
    colorBy = "cellColData",
    name = c("atac_celltype_v2", "Period"),
    embedding = "UMAPHarmony"
  )
  
  write.table(
    proj@embeddings$UMAPHarmony$df,
    file = file.path(out_dir, "BVar_ATAC_all_meta_cells_harmony_umap_coords.txt"),
    row.names = TRUE,
    col.names = TRUE,
    sep = "\t",
    quote = FALSE
  )
  
  write.table(
    proj@cellColData,
    file = file.path(out_dir, "BVar_ATAC_all_meta_cells_cells_meta.txt"),
    row.names = TRUE,
    col.names = TRUE,
    sep = "\t",
    quote = FALSE
  )
}
redumap()