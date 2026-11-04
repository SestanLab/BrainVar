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


source('../Functions/Seuart/Seurat_Processing.R')

##################################################
## Section: load data
##################################################
pre_process <- function(){
  combined = readRDS('data/ASD/Geschwind_science2022_postnatal_ASD_snRNA_seurat_D260925.rds')
  combined = subset(combined, subset = BrainRegion == 'BA9')
  
  
  
  
  combined = Seurat_PreProcess(
    combined,
    normal = T,
    vars.to.regress = NULL,
    ndims = 20,
    res = c(0.2, 0.5, 1)
  )
  
  
  
  period <- "P10"
  donor <- "ASD_BA9"
  anchor_out_dir <- "data/ASD"
  
  ref_file <- "../BrainVar2-RNA/data/whole_dataset_files/seurat_obj/BV_P10_seurat_D250801.rds"
  
  if (!file.exists(ref_file)) {
    stop(sprintf("Missing reference for period %s: %s", period, ref_file))
  }
  
  dir.create(anchor_out_dir, recursive = TRUE, showWarnings = FALSE)
  
  ref <- readRDS(ref_file)
  
  DefaultAssay(ref) <- "RNA"
  DefaultAssay(combined) <- "RNA"
  
  ref <- JoinLayers(ref, assay = "RNA")
  
  if (!"celltype_v1" %in% colnames(ref[[]])) {
    stop("Reference metadata does not contain 'celltype_v1'.")
  }
  
  anchors <- FindTransferAnchors(
    reference = ref,
    query = combined,
    reference.assay = "RNA",
    query.assay = "RNA",
    normalization.method = "LogNormalize",
    dims = 1:30,
    reduction = "pcaproject",
    k.anchor = 5
  )
  
  anchor_file <- file.path(
    anchor_out_dir,
    sprintf(
      "LabelTransfer_from_BV_%s_to_%s_pcaproject_anchors_D261007.rds",
      period,
      donor
    )
  )
  
  saveRDS(anchors, file = anchor_file)
  
  predictions <- TransferData(
    anchorset = anchors,
    refdata = ref$celltype_v1,
    dims = 1:30
  )
  
  # Align predictions explicitly with query cell names
  predictions <- predictions[colnames(combined), , drop = FALSE]
  
  combined[[sprintf("predicted.celltype.%s", period)]] <-
    predictions$predicted.id
  
  combined[[sprintf("predicted.celltype.%s.score", period)]] <-
    predictions$prediction.score.max
  
  saveRDS(combined, file = 'data/ASD/Geschwind_science2022_postnatal_ASD_snRNA_reprocessed_seurat_D261007.rds')
  
  
}

##################################################
## Section: add new annotate
##################################################
pre <- function(){
  combined = readRDS('data/ASD/Geschwind_science2022_postnatal_ASD_snRNA_reprocessed_seurat_D261007.rds')
  
  
  
  library(Seurat)
  library(harmony)
  
  DefaultAssay(combined) <- "RNA"
  
  
  combined[["RNA"]] <- split(
    combined[["RNA"]],
    f = combined$Diagnosis
  )
  
  
  # Harmony integration across diagnosis layers
  combined <- IntegrateLayers(
    object = combined,
    method = HarmonyIntegration,
    orig.reduction = "pca",
    new.reduction = "harmony",
    verbose = FALSE
  )
  
  # UMAP and clustering using Harmony embeddings
  combined <- RunUMAP(
    combined,
    reduction = "harmony",
    dims = 1:30,
    reduction.name = "umap.harmony"
  )
  
}


library(harmony)


combined = readRDS('data/ASD/Geschwind_science2022_postnatal_ASD_snRNA_reprocessed_integrated_seurat_D261007.rds')
combined <- FindNeighbors(
  combined,
  reduction = "harmony",
  dims = 1:30
)

combined <- FindClusters(combined, resolution = 0.5, cluster.name = "harmony_clusters_res.0.5")
combined <- FindClusters(combined, resolution = 1, cluster.name = "harmony_clusters_res.1")
combined <- FindClusters(combined, resolution = 2, cluster.name = "harmony_clusters_res.2")

saveRDS(combined, file = 'data/ASD/Geschwind_science2022_postnatal_ASD_snRNA_reprocessed_integrated_seurat_D261007.rds')




##################################################
## Section: check anno
##################################################
combined = readRDS('data/ASD/Geschwind_science2022_postnatal_ASD_snRNA_reprocessed_integrated_seurat_D261007.rds')


DimPlot(combined, group.by = c('subtype_paper', 'predicted.celltype.P10', 'harmony_clusters_res.1'), label = T, reduction = 'umap.harmony')

DimPlot(combined, group.by = 'predicted.celltype.P10', label = T, reduction = 'umap.harmony') + scale_color_manual(values = pal.celltype)

DimPlot(combined, group.by = c( 'predicted.celltype.P10', 'harmony_clusters_res.0.5'), label = T, reduction = 'umap.harmony')


vec = as.character(combined$harmony_clusters_res.0.5)
vec[which(vec %in% c(3,36,30))] = 'OPC'
vec[which(vec %in% c(25,31,18,26, 2, 33, 21))] = 'Astrocyte'
vec[which(vec %in% c(19,22,5,1))] = 'Oligo'
vec[which(vec %in% c(35,6))] = 'Micro'
vec[which(vec %in% c(23))] = 'PC'
vec[which(vec %in% c(24))] = 'VLMC'
vec[which(vec %in% c(20))] = 'SMC'
vec[which(vec %in% c(13))] = 'Endo'


vec[which(vec %in% c(12))] = 'Sst'
vec[which(vec %in% c(10))] = 'Pvalb'
vec[which(vec %in% c(7))] = 'Vip'
vec[which(vec %in% c(16))] = 'Lamp5'
vec[which(combined$predicted.celltype.P10 == 'Chandelier' & combined$harmony_clusters_res.0.5 == 10)] = 'Chandelier'
vec[which(combined$predicted.celltype.P10 == 'Pax6' & combined$harmony_clusters_res.0.5 == 7)] = 'Pax6'
vec[which(combined$predicted.celltype.P10 == 'Sncg' & combined$harmony_clusters_res.0.5 == 7)] = 'Sncg'
vec[which(combined$predicted.celltype.P10 == 'Lamp5 Lhx6' & combined$harmony_clusters_res.0.5 == 16)] = 'Lamp5 Lamp5'

vec[which(vec %in% c(38,32))] = 'L5/6 NP'
vec[which(vec %in% c(17))] = 'L6b'

vec[which(vec %in% c(4,9,0,34))] = 'L2/3 IT'
vec[which(vec %in% c(11))] = 'L4 IT'
vec[which(vec %in% c(8))] = 'L5 IT'
vec[which(vec %in% c(15))] = 'L6 IT'

vec[which(combined$predicted.celltype.P10 == 'L6 CT' & combined$harmony_clusters_res.0.5 %in% c(4,9,0,34))] = 'L6 CT'

vec[which(vec %in% c(29,28,37,14, 27))] = 'Unknown'


combined$celltype_renno = vec
DimPlot(combined, group.by = c('subtype_paper', 'predicted.celltype.P10', 'celltype_renno'), label = T, reduction = 'umap.harmony')

saveRDS(combined@meta.data, file = 'data/ASD/Geschwind_science2022_postnatal_ASD_snRNA_reprocessed_integrated_meta_D261007.rds')
