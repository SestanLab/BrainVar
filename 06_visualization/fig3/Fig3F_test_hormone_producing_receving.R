r##################################################
## Project: bv fig1
## Script purpose: check gex of example genes for specific biological process
## Date: October 01, 2025
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
setwd("/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2")

library(Seurat)



library(ggplot2)
library(dplyr)
library(paletteer)
library(gridExtra)
library(tidyverse)
library(patchwork)
library(openxlsx)


source('../Functions/Seuart/Custom_theme.R')
source('../Functions/Seuart/BV_colorpalette.R')

source('../BrainVar2-RNA/script/genemodule/Function_visu_temporalGEX_threedatasets.R')
source('../BrainVar2-RNA/script/genemodule/Function_visu_temporalGEX.R')
source('script/RA-TH-interaction/N9_test_hormone_producing_receving_function.R')


##################################################
## Section: load data
##################################################
# producing
df.all <- read.xlsx('data/RA-TH-interaction/science.aeb2672_tables_s1_to_s11/science.aeb2672_tables_s1_to_s11.xlsx', sheet = 6, startRow = 2)
# columns containing hormone genes
gene.cols <- grep("^hpc_include", names(df.all), value = TRUE)

hormone.genes <- df.all %>%
  rowwise() %>%
  mutate(
    genes = list(unique(na.omit(c_across(all_of(gene.cols)))))
  ) %>%
  ungroup() %>%
  dplyr::select(hormone_short, genes) %>%
  deframe()

# View
str(hormone.genes)



df.receptor <- read.xlsx('data/RA-TH-interaction/science.aeb2672_tables_s1_to_s11/science.aeb2672_tables_s1_to_s11.xlsx', sheet = 7, startRow = 3)
receptor.cols <- c("receptorgene1", "receptorgene2")

hormone.receptors <- df.receptor %>%
  group_by(hormone_short) %>%
  dplyr::summarise(
    receptors = list(
      unique(
        na.omit(
          unlist(across(all_of(receptor.cols)))
        )
      )
    ),
    .groups = "drop"
  ) %>%
  deframe()

hormone.receptors <- lapply(
  hormone.receptors,
  function(x) unique(x[!is.na(x) & x != ""])
)

hormone.receptors <- hormone.receptors[
  lengths(hormone.receptors) > 0
]
# View
str(hormone.receptors)
hormone.receptors$retinoicacid = c('RARA', 'RARB', 'RARG', 'RXRA', 'RXRB', 'RXRG')
hormone.receptors$igf = unique(c(hormone.receptors$igf1, hormone.receptors$igf2))
hormone.receptors$fgf = unique(c(hormone.receptors$fgf19, hormone.receptors$fgf21, hormone.receptors$fgf23))

## hormone.receptors is a named list

## hormone.receptors is a named list

hormone.names <- names(hormone.receptors)

## hormones ending with "_all"
all.names <- hormone.names[grepl("_all$", hormone.names)]

## function to obtain the root name
get_root <- function(x){
  x <- sub("_all$", "", x)      # remove "_all"
  x <- sub("s$", "", x)         # remove plural "s" if present
  x
}

roots <- sapply(all.names, get_root)

## names to remove
remove.names <- unlist(
  lapply(seq_along(all.names), function(i){
    
    root <- roots[i]
    keep <- all.names[i]
    
    hormone.names[
      grepl(paste0("^", root, "_"), hormone.names) &
        hormone.names != keep
    ]
    
  }),
  use.names = FALSE
)

remove.names <- c(unique(remove.names), 'adm', 'adm2', 'igf1', 'igf2', 'fgf19', 'fgf21', 'fgf23', 'csh1', 'csh2',
                  "estradiol_17beta", "galanin_like_peptide", "gh2_pgh",  "gnrh_2",
                  "relaxin-like__insl3",      "relaxin-like__insl5" ,     "relaxin__relaxin_2", "inhibin_all")

## remove them
hormone.receptors <- hormone.receptors[
  !names(hormone.receptors) %in% remove.names
]


## only keep TFs
## Keep only hormones for which at least one receptor gene
## is also present in the transcription-factor list tf.ls

## Clean TF vector
tf.ls = read.csv('../BrainVar2-ATAC/data/scenicplus/explore_cistargetdatabase/ctd_db_genebased_hg38/allTFs_hg38.txt', header = F)
tf.ls = unlist(tf.ls$V1)
tf.use <- unique(na.omit(as.character(tf.ls)))
tf.use <- tf.use[tf.use != ""]


## Keep hormones with at least one receptor in tf.ls
hormone.receptors.tf <- hormone.receptors[
  vapply(
    hormone.receptors,
    function(x) any(x %in% tf.use),
    logical(1)
  )
]

hormone.receptors.tf <- hormone.receptors.tf[
  !names(hormone.receptors.tf) %in% c("testosterone", "vaspin")
]
## Inspect retained hormones
names(hormone.receptors.tf)

## Show which receptor TFs support each retained hormone
hormone.receptor.tfs <- lapply(
  hormone.receptors.tf,
  intersect,
  y = tf.use
)

hormone.receptor.tfs



##################################################
## Section: hormone strength: average expression of receptors
##################################################

pdf('result/RA_TH_interaction/N9_test_hormone_producing_receving/Hormone_receving_genes_nuclearreceptor_bvar_temporal_dynamic_curveplot_v4.pdf', 
    #width = 4, height = 4)
    width = 8, height = 4)
hormone.receptors.tf %>% imap(~{
  temporalGEX_donorcelltype(
    gn.ofi = .x,
    facet = T,
    facetby = 'majorclass',
    shade = T,
    gn.name = paste0(.y, " receptor"),
    addperiod = F, 
    point = F,
    sel.lineage = c('L2/3 IT', 'L4 IT', 'L5 IT',  'L6 IT', 'L5/6 NP', 'L6 CT', 'L6b', 
                    'Sst', 'Pvalb', 'Lamp5', 'Vip', 'Astrocyte', 'OPC', 'Oligo', 'Micro')
    
  )
})
dev.off()

pdf('result/RA_TH_interaction/N9_test_hormone_producing_receving/RATH_genes_bvar_temporal_dynamic_curveplot.pdf', 
    #width = 4, height = 4)
    width = 8, height = 8)

c('ALDH1A1', 'ALDH1A2', 'ALDH1A3', 'DIO2', 'SLC16A2', 'SLC16A10', 'SLCO1C1') %>% imap(~{
  temporalGEX_donorcelltype(
    gn.ofi = .x,
    facet = T,
    facetby = 'majorclass',
    shade = T,
    gn.name = .x,
    addperiod = F, 
    point = F
   # sel.lineage = c('L2/3 IT', 'L4 IT', 'L5 IT',  'L6 IT', 'L5/6 NP', 'L6 CT', 'L6b')
    
  )
})
dev.off()



##################################################
## Section: check gex in given periods
##################################################
combined = readRDS('../BrainVar2-RNA/data/whole_dataset_files/seurat_obj/BV_P8_seurat_D250801.rds')
combined$celltype_v1[which(combined$celltype_v1 == 'L6 IT Car3')] = 'L6 IT'

combined$celltype_v1 = factor(combined$celltype_v1, levels = rev(names(pal.celltype)))
Idents(combined) = 'celltype_v1'


g = DotPlot(combined, unique(unlist(hormone.receptor.tfs)), dot.scale = 4, cols = c(
  c('grey85', rev(paletteer_c("grDevices::YlGnBu", 5))[4])
)) + RotatedAxis()+ 
  theme(axis.ticks.y = element_blank(),
  panel.border = element_rect(
    colour = "black",
    fill = NA,
    linewidth = 0.5
  )
)

pdf('result/RA_TH_interaction/N9_test_hormone_producing_receving/Hormone_NRH_receptor_gex_period8_dotplot_v2.pdf', width = 6.5, height = 4.8)
g
dev.off()


g = DotPlot(combined, c('NOTCH2', 'JAG1', 'JAG2', 'DLL1', 'DLL3', 'DLL4'), dot.scale = 4, cols = c(
  c('grey85', rev(paletteer_c("grDevices::YlGnBu", 5))[4])
)) + RotatedAxis()+ 
  theme(axis.ticks.y = element_blank(),
        panel.border = element_rect(
          colour = "black",
          fill = NA,
          linewidth = 0.5
        )
  )

pdf('result/RA_TH_interaction/N9_test_hormone_producing_receving/NOTCHfamilies_gex_period8_dotplot_v2.pdf', width = 5, height = 5)
g
dev.off()


############################################################
## Calculate hormone-receiving strength
##
## Definition:
## strength = summed average normalized expression of all
## receptor genes assigned to a hormone.
##
## Output:
## rows    = cell types
## columns = hormone pathways
############################################################

celltype.sel <- c(
  "L2/3 IT", "L4 IT", "L5 IT","L6 IT",
  "L5 ET", "L5/6 NP", "L6 CT", "L6b",
  "Pvalb", "Sst","Lamp5", "Vip",
  "Astrocyte", "OPC", "Oligo", "Micro"
)

celltype.sel = setdiff(intersect(names(pal.celltype), unique(obj$celltype_v1)), "Sst Chodl")

strength.mat <- calculate_hormone_strength(
  object = combined,
  hormone_receptors = hormone.receptors,
  celltype_col = "celltype_v1",
  celltypes = celltype.sel,
  assay = "RNA",
  layer = "data",
  score_method = "sum"
)

strength.mat


############################################################
## Visualize selected hormone pathways and cell types
##
## Input:
## strength_mat:
##   rows    = cell types
##   columns = hormones
############################################################

library(ComplexHeatmap)
library(circlize)
library(grid)


celltype.class <- c(
  "L2/3 IT" = "ExN",
  "L4 IT"   = "ExN",
  "L5 IT"   = "ExN",
  "L6 IT"   = "ExN",
  "L5 ET"   = "ExN",
  "L5/6 NP" = "ExN",
  "L6 CT"   = "ExN",
  "L6b"     = "ExN",
  
  "MGE-Immature" = "InN",
  "Pvalb" = "InN",
  "Sst"   = "InN",
  "Chandelier" = "InN",
  "CGE-Immature" = "InN",
  "Lamp5" = "InN",
  "Vip"   = "InN",
  "Sncg" = "InN",
  "Pax6" = "InN",
  
  "gIP" = "Glia",
  "Astrocyte" = "Glia",
  "OPC"       = "Glia",
  "Oligo"     = "Glia",
  "Micro"     = "Glia",
  "Immune" = "Glia",
  "Endo" = "Glia",
  "PC" = "Glia",
  "SMC" = "Glia",
  "VLMC" = "Glia"
)


## top n per cell type
############################################################
## Retrieve the union of top-N hormones across cell types
##
## Input:
## strength_mat
##   rows    = cell types
##   columns = hormones
##
## Output:
## Character vector containing every hormone that ranks
## within the top N for at least one selected cell type.
############################################################



top.hormones <- get_top_hormone_union(
  strength_mat = strength.mat,
  n = 5,
  celltypes = celltype.sel
)

top.hormones



##################################################
## Section: check gex in given periods, split dotplot by major class
##################################################
hormone.sel = top.hormones
## NR signaling
hormone.sel = names(hormone.receptors.tf)[c(6,8,1,3,4,2,5,7)]

hormone.sel = c( "adiponectin", "serotonin", "bdnf")

obj = subset(combined, subset = celltype_v1 %in% c('IT-Immature', "NonIT-Immature"), invert = T)
obj = subset(combined, subset = celltype_v1 %in% celltype.sel)

dot.result <- splitdotplot(
  object = obj,
  hormone_list = hormone.sel,
  hormone_receptors = hormone.receptors,
  celltype_col = "celltype_v1",
  dot_scale = 4, 
  facet_hormone = T, 
)
dot.result$plot

pdf('result/RA_TH_interaction/N9_test_hormone_producing_receving/Hormone_receptor_gex_casehormones_period8_dotplot_v3.pdf',
    width = 9, height = 5)
dot.result$plot
dev.off()


## check gex by hormone strength heatmap



pdf('result/RA_TH_interaction/N9_test_hormone_producing_receving/Hormone_NRH_receptor_receivingstrenght_period8_heatmap_V2.pdf',
    width = 4, height = 6)
plot_hormone_strength_heatmap(
  strength_mat = strength.mat,
  hormones = hormone.sel,
  celltypes = celltype.sel,
  celltype_class = celltype.class,
  cluster_hormones = FALSE,
  cluster_celltypes = FALSE,
  scale_by = "none",
  low_color = "grey90",
  high_color = "#0072B2",
  legend_title = "Hormone\nreceiving strength"
)
dev.off()



dot.hm <- plot_hormone_strength_dotplot_v2(
  strength_mat = strength.mat,
  hormones = hormone.sel,
  celltypes = celltype.sel,
  celltype_class = celltype.class,
  gtitle = 'P8 top5 hormone pathways',
  
  cluster_hormones = TRUE,
  
  ## Cluster based on cell-type expression patterns
  cluster_on = "scaled",
  
  size_range = c(1, 6),
  z_limit = 2,
  
  dendrogram_height = 1.2, 
  reverse_hormone = TRUE
)

pdf('result/RA_TH_interaction/N9_test_hormone_producing_receving/Hormone_receiving_strength_top5_period8_dotplot.pdf', width = 7, height = 5)

dot.hm$plot
dev.off()



##################################################
## Section: convergent of hormone
##################################################
library(ComplexHeatmap)
library(circlize)
library(grid)

############################################################
## 1. Correlation between hormones across cell types
############################################################

hormone.cor <- cor(
  strength.mat[, hormone.sel[1:6]],
  method = "spearman",
  use = "pairwise.complete.obs"
)

## Replace non-finite values, which can occur when a hormone
## has zero variance across cell types
hormone.cor[!is.finite(hormone.cor)] <- 0

## Correlation of each hormone with itself
diag(hormone.cor) <- 1

############################################################
## 2. Define correlation color scale
############################################################

cor.col.fun <- colorRamp2(
  c(-1,0, 1),
  
 # c( "grey90", "#0072B2")
  c("#2166AC", "white", "#B2182B")
  #rev(paletteer_c("grDevices::YlGnBu", 5))[c(1,3,5)]
)

############################################################
## 3. Draw heatmap
############################################################

ht.cor <- Heatmap(
  hormone.cor,
  
  name = "Pearson\ncorrelation",
  
  ## Cluster hormones identically on rows and columns
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  
  ## Use the same clustering distance on both axes
  clustering_distance_rows = function(x) {
    as.dist(1 - x)
  },
  clustering_distance_columns = function(x) {
    as.dist(1 - x)
  },
  
  clustering_method_rows = "average",
  clustering_method_columns = "average",
  
  col = cor.col.fun,
  
  show_row_names = TRUE,
  show_column_names = TRUE,
  
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 10),
  
  column_names_rot = 45,
  column_names_gp = gpar(fontsize = 10),
  
  row_title = "Hormone",
  column_title = "Hormone",
  
  ## Remove cell borders
  rect_gp = gpar(col = NA),
  
  heatmap_legend_param = list(
    title = "Pearson\ncorrelation",
    at = c(-1, -0.5, 0, 0.5, 1)
  )
)
draw(ht.cor)



pdf('result/RA_TH_interaction/N9_test_hormone_producing_receving/Hormone_NRH_receptor_gex_period8_correlation_heatmap_v2.pdf',
    width = 4, height = 4)
draw(ht.cor)
dev.off()
