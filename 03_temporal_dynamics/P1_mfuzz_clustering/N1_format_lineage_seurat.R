##################################################
## Project: bv
## Script purpose: generate hdWGCNA pipeline
## Date: 2025-03-08
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")


library(Seurat)
library(SingleCellExperiment)
library(WGCNA)
library(hdWGCNA)

##################################################
# Load Data and Process Seurat Object
##################################################

# Get cell type from terminal argument
args <- commandArgs(trailingOnly = TRUE)

# Ensure cell type is provided
if (length(args) == 0) {
  stop("Error: No cell type provided. Please specify a cell type as a command-line argument.")
}

celltype <- args[1]

# Function to load Seurat object for a given period
getSeurat <- function(period) {
  ann_f <- sprintf('../BrainVar2-RNA/data/whole_dataset_files/BrainVar2_%s_D250115.h5ad', period)
  
  # Read H5AD file
  sce <- zellkonverter::readH5AD(ann_f)
  rownames(sce) <- make.unique(as.character(rowData(sce)$Symbol))
  
  # merge small cluster into one
  sce$celltype_v2[which(sce$celltype_v2 == 'Lamp5 Lhx6')] <- 'Lamp5'
  sce$celltype_v2[which(sce$celltype_v2 == 'Sst Chodl ')] <- 'Sst'
  
  # Filter cells based on cell type
  # NonIT and L6 IT
  if (celltype %in% c('L6 IT', 'L6b', 'L6 CT', 'L5/6 NP', 'L5 ET', 'OPC', 'Micro')) {
    sce <- sce[, sce$celltype_v2 == celltype]
  }
  
  # L2-5 IT
  if (celltype %in% c('L2/3 IT', 'L4 IT', 'L5 IT')) {
    if (period %in% paste0('P', 3:5)) {
      sce <- sce[, sce$celltype_v2 == 'IT-Immature']
    }else{
      sce <- sce[, sce$celltype_v2 == celltype]
    }
  }  
  
  # InN-CGE
  if(celltype %in% c('Lamp5', 'Vip')){
    if (period %in% paste0('P', 3:6)) {
      sce <- sce[, sce$celltype_v2 == 'CGE-Immature']
    }else{
      sce <- sce[, sce$celltype_v2 == celltype]
    }
  }
  
  # InN-MGE
  if(celltype %in% c('Pvalb', 'Sst')){
    if (period %in% paste0('P', 3:6)) {
      sce <- sce[, sce$celltype_v2 == 'MGE-Immature']
    }else{
      sce <- sce[, sce$celltype_v2 == celltype]
    }
  }
  
  # Astrocyte
  if(celltype %in% c('Astrocyte')){
    if (period %in% paste0('P', 3:6)) {
      sce <- sce[, sce$celltype_v2 == 'gIP']
    }else{
      sce <- sce[, sce$celltype_v2 == celltype]
    }
  }
  
  
  # Convert to Seurat object
  combined <- as.Seurat(sce, counts = 'X', data = NULL)
  combined <- RenameAssays(combined, 'originalexp', new.assay.name = 'RNA')
  
  
  return(combined)
}

# Load Seurat objects for periods P3 to P15
periods <- paste0('P', 3:15)
obj.ls <- lapply(periods, getSeurat)

# Merge Seurat objects
combined <- merge(obj.ls[[1]], obj.ls[2:length(obj.ls)])

# remove sample outlier
combined <- subset(combined, subset = library %in% setdiff(combined$library, c('00374N', '00389N')))

# Filter libraries with fewer than 20 cells
library_counts <- data.frame(table(combined$library))
print(library_counts)
lib.sel <- as.character(library_counts$Var1[library_counts$Freq > 20])
combined <- subset(combined, subset = library %in% lib.sel)

# Convert metadata to character type
combined$celltype_v2 <- as.character(combined$celltype_v2)

# Preprocess data
combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined)
combined <- ScaleData(combined)
combined <- RunPCA(combined)
combined <- RunUMAP(combined, dims = 1:20)

# Check for batch effects using UMAP visualization
celltypename <- mgsub::mgsub(celltype, c(' ', '/'), c('', ''))

g1 <- DimPlot(combined, group.by = 'period', label = TRUE) + theme(aspect.ratio = 1)
g2 <- DimPlot(combined, group.by = 'library', label = TRUE, label.size = 2) + theme(aspect.ratio = 1) + NoLegend()
ggsave(paste0('result/genemodule/N2_format_lineage_seurat/', celltypename, '_allperiods_seurat_metavisu.png'), 
       plot = g1+g2, width = 10, height = 5, units = 'in', dpi = 300)

g3 <- FeaturePlot(combined, c('nCount_RNA', 'nFeature_RNA', 'percent_ribo', 'percent_mt'), ncol = 2) & theme(aspect.ratio = 1)
ggsave(paste0('result/genemodule/N2_format_lineage_seurat/', celltypename, '_allperiods_seurat_QCvisu.png'), 
       plot = g3, width = 10, height = 5, units = 'in', dpi = 300)

# Completion message
print(sprintf('%s merging from all periods is done', celltype))

saveRDS(combined, file = paste0('data/genemodule/', celltypename, '_allperiods_seurat_D250308.rds'))
