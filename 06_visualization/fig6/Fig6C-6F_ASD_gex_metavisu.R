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

library(ggpubr)
library(patchwork)


source('../BrainVar2-RNA/script/genemodule/Function_visu_temporalGEX.R')




# load reannotated combined
combined = readRDS('data/ASD/Geschwind_science2022_postnatal_ASD_snRNA_reprocessed_integrated_seurat_D261007.rds')
meta = readRDS('data/ASD/Geschwind_science2022_postnatal_ASD_snRNA_reprocessed_integrated_meta_D261007.rds')
combined = AddMetaData(combined, meta)
combined = subset(combined, subset = celltype_renno != 'Unknown')

combined$celltype_renno = factor(combined$celltype_renno, levels = names(pal.celltype))
combined$Diagnosis = factor(combined$Diagnosis, levels = c('CTL', 'ASD'))
pal.col = rev(as.character(paletteer::paletteer_d("RColorBrewer::RdBu")))







##################################################
## Section: meta visu
##################################################
g = DimPlot(
  combined,
  group.by =  'celltype_renno',
  label = T,
  raster = F,
  reduction = 'umap.harmony', pt.size = 0.01
) + scale_color_manual(values = pal.celltype)

g2 = DimPlot(combined,
             group.by =  'celltype_renno',
             label = F,
             raster = F,
             reduction = 'umap.harmony', pt.size = 0.01) + 
  scale_color_manual(values = pal.celltype) + theme_blank()

png('result/ASD/N11_evaluate_ASD_gex_with_Bvar_dynamics/ASD_allperiods_celltype_metavisu_umap.png', width = 8, height = 8, units = 'in', res = 300)
g
dev.off()

png('result/ASD/N11_evaluate_ASD_gex_with_Bvar_dynamics/ASD_allperiods_celltype_metavisu_umap_nolegend.png', width = 5, height = 5, units = 'in', res = 300)
g2
dev.off()


g = DimPlot(combined, group.by =  'Diagnosis', label = T, raster = F, pt.size = 0.01, reduction = 'umap.harmony') + scale_color_manual(values = pal.diag)
g2 = DimPlot(combined, group.by =  'Diagnosis', label = F, raster = F, pt.size = 0.01, reduction = 'umap.harmony') + scale_color_manual(values = pal.diag) + theme_blank()

png('result/ASD/N11_evaluate_ASD_gex_with_Bvar_dynamics/ASD_allperiods_diagnosis_metavisu_umap.png', width = 6, height = 3.5, units = 'in', res = 300)
g
dev.off()

png('result/ASD/N11_evaluate_ASD_gex_with_Bvar_dynamics/ASD_allperiods_diagnosis_metavisu_umap_nolegend.png', width = 5, height = 5, units = 'in', res = 300)
g2
dev.off()



## childhood
combined.sub = subset(combined, subset = period %in% c( 'P11', 'P10'))

g = DimPlot(combined.sub, group.by =  'celltype_renno', label = T, raster = F, pt.size = 0.01, reduction = 'umap.harmony') + scale_color_manual(values = pal.celltype)
g2 = DimPlot(combined.sub, group.by =  'celltype_renno', label = F, raster = F, pt.size = 0.01, reduction = 'umap.harmony') + scale_color_manual(values = pal.celltype) + theme_blank()

png('result/ASD/N11_evaluate_ASD_gex_with_Bvar_dynamics/ASD_P10P11_celltype_metavisu_umap.png', width = 6, height = 3.5, units = 'in', res = 300)
g
dev.off()

png('result/ASD/N11_evaluate_ASD_gex_with_Bvar_dynamics/ASD_P10P11_celltype_metavisu_umap_nolegend.png', width = 7, height = 7, units = 'in', res = 300)
g2
dev.off()

pal.diag = setNames(nm = c('CTL', 'ASD'), object = c( "#0072B2", "#D55E00"))
g = DimPlot(combined.sub, group.by =  'Diagnosis', label = T, raster = F, pt.size = 0.01, reduction = 'umap.harmony') + scale_color_manual(values = pal.diag)
g2 = DimPlot(combined.sub, group.by =  'Diagnosis', label = F, raster = F, pt.size = 0.01, reduction = 'umap.harmony') + scale_color_manual(values = pal.diag) + theme_blank()

png('result/ASD/N11_evaluate_ASD_gex_with_Bvar_dynamics/ASD_P10P11_diagnosis_metavisu_umap.png', width = 6, height = 3.5, units = 'in', res = 300)
g
dev.off()

png('result/ASD/N11_evaluate_ASD_gex_with_Bvar_dynamics/ASD_P10P11_diagnosis_metavisu_umap_nolegend.png', width = 7, height = 7, units = 'in', res = 300)
g2
dev.off()


