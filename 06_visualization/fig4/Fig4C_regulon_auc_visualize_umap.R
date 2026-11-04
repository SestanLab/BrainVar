##################################################
## Project: bvar
## Script purpose: check regulon auc umap
## Date: 2026-08-10
## Author: Yuting Liu
##################################################


##################################################
## Section: set env
##################################################
setwd("~/wkproject/BrainVar2-ATAC")

library(Seurat)
library(AUCell)
library(SCopeLoomR)
library(ggplot2)


source('../Functions/Seuart/BV_colorpalette.R')
source('../Functions/Seuart/Custom_theme.R')

##################################################
## Section: load data
##################################################
period = 'P10'
work_dir <- paste0("data/scenicplus/res_peakbyperiod/", period, "/outs/scplus_pipeline/Snakemake")

# load gene auc
loom <- open_loom(paste0(work_dir, '/SCENIC+_gene_based.loom'))
cells_AUC_gene <- AUCell::getAUC(get_regulons_AUC(loom, column.attr.name='RegulonsAUC'))
rownames(cells_AUC_gene) <- gsub('_extended', '', rownames(cells_AUC_gene) )


# load region auc
loom <- open_loom(paste0(work_dir, '/SCENIC+_region_based.loom'))
cells_AUC_region <- AUCell::getAUC(get_regulons_AUC(loom, column.attr.name='RegulonsAUC'))
rownames(cells_AUC_region) <- gsub('_extended', '', rownames(cells_AUC_region))


# load seurat obj
combined <- readRDS(paste0('../BrainVar2-RNA/data/whole_dataset_files/seurat_obj/BV_', period, '_seurat_D250801.rds'))



##################################################
## Section: add auc to seurat
##################################################
############################################################
## 1. Clean SCENIC+ cell names
############################################################

# remove ___cisTopic suffix
colnames(cells_AUC_gene) <- gsub("___cisTopic$", "", colnames(cells_AUC_gene))
colnames(cells_AUC_region) <- gsub("___cisTopic$", "", colnames(cells_AUC_region))


############################################################
## 2. Find cells shared by all three objects
############################################################

shared.cells <- Reduce(
  intersect,
  list(
    Cells(combined),
    colnames(cells_AUC_gene),
    colnames(cells_AUC_region)
  )
)

length(shared.cells)

# optional: check proportion retained
length(shared.cells) / ncol(combined)


############################################################
## 3. Subset Seurat object
############################################################

combined <- subset(
  combined,
  cells = shared.cells
)


############################################################
## 4. Reorder AUC matrices to exactly match Seurat
############################################################

cells_AUC_gene <- cells_AUC_gene[
  ,
  Cells(combined),
  drop = FALSE
]

cells_AUC_region <- cells_AUC_region[
  ,
  Cells(combined),
  drop = FALSE
]


# confirm
identical(
  colnames(cells_AUC_gene),
  Cells(combined)
)

identical(
  colnames(cells_AUC_region),
  Cells(combined)
)

############################################################
## 5. Convert AUC matrices to metadata
############################################################

gene_auc_meta <- as.data.frame(t(cells_AUC_gene))
region_auc_meta <- as.data.frame(t(cells_AUC_region))


# add prefixes
colnames(gene_auc_meta) <- paste0(
  "GeneAUC_",
  colnames(gene_auc_meta)
)

colnames(region_auc_meta) <- paste0(
  "RegionAUC_",
  colnames(region_auc_meta)
)


############################################################
## 6. Add to Seurat metadata
############################################################

combined <- AddMetaData(
  combined,
  metadata = gene_auc_meta
)

combined <- AddMetaData(
  combined,
  metadata = region_auc_meta
)


##################################################
## Section: visu
##################################################
grep(
  "THRA",
  colnames(combined@meta.data),
  value = TRUE
)

pal_purple <- c(
  "grey85",  
  "#F6E1E1", "#F4A3B4", "#D81B60", "#7A0177"
)
pal_green <- c(
  c('grey85', rev(paletteer_c("grDevices::YlGnBu", 5))[4])
)
pal_purple = col_fun_l6ct = c(
  "grey85",  
  paletteer_c("grDevices::Greens", 5)[2]
)

g1 = FeaturePlot(
  combined,
  features = "GeneAUC_THRA_direct_+/+"  ,
  reduction = "umap.mnn",
  order = TRUE
) + scale_color_gradientn(colors = pal_green) + theme_blank()

g2 = FeaturePlot(
  combined,
  features = "RegionAUC_RARB_direct_+/+" ,
  reduction = "umap.mnn",
  order = TRUE
) + scale_color_gradientn(colors = pal_purple) + theme_blank()




png('results_scenic/N18_region_auc_visualization_umap/Period10_THRA_regulon_geneauc_umap.png', width = 6, height = 6, units = 'in', res = 300)
g1
dev.off()

png('results_scenic/N18_region_auc_visualization_umap/Period10_RARB_regulon_regionauc_umap.png', width = 6, height = 6, units = 'in', res = 300)
g2
dev.off()



combined$celltype_v1[which(combined$celltype_v1 == 'L6IT Car3')] = 'L6 IT'
g0 = DimPlot(combined, group.by = 'celltype_v1', reduction = 'umap.mnn', pt.size = 0.001) + scale_color_manual(values = pal.celltype) + theme_blank()


png('results_scenic/N18_region_auc_visualization_umap/Period10_celltype_umap.png', width = 6, height = 6, units = 'in', res = 300)
g0
dev.off()


##################################################
## Section: visu, vln
##################################################
DotPlot(combined, c("GeneAUC_RARB_direct_+/+", "GeneAUC_THRB_direct_+/+", "GeneAUC_THRA_direct_+/+",
                    "RegionAUC_RARB_direct_+/+", "RegionAUC_THRB_direct_+/+", "RegionAUC_THRA_direct_+/+"), 
        group.by = 'celltype_v2') + RotatedAxis()
