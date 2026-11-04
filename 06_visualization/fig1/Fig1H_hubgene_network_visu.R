##################################################
## Project: bv
## Script purpose: check kME per trend
## Date: September 11, 2025
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
setwd("/gpfs/boyd/pi/pi_ns44/yl2699/BrainVar2-RNA-V2")


library(Seurat)
library(SingleCellExperiment)
library(WGCNA)
library(hdWGCNA)
library(ggplot2)
library(dplyr)
library(enrichR)
library(paletteer)
library(gridExtra)
library(tidyverse)
library(ggrastr)

source('../Functions/Seuart/Custom_theme.R')
source('../Functions/Seuart/BV_colorpalette.R')

library(future)

plan(sequential)
options(future.globals.maxSize = 50 * 1024^3)  # optional, 50 GB




## Section: selected modules
##################################################
celltype <- 'L23IT'
seurat_obj <- readRDS(paste0('data/genemodule/WGCNA_modules/', celltype, '_mfuzzm10_seurat_wgcna_D250910.rds'))

# update tom file path as transferred to bouchet
seurat_obj@misc$L23IT_mfuzzm10$wgcna_net$TOMFiles = "/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2/data/genemodule/TOM//L23IT_mfuzzm10_TOM.rda"


# hubgene network
g = HubGeneNetworkPlot(
  seurat_obj,
  n_hubs = 15, 
  n_other=0,
  edge_prop = 0.75,
  mods = 'T5', 
  return_graph = T, 
)

pdf('result/fig1/N11_hubgene_network_visu/L23IT_T5_hub15_network.pdf', width = 7, height = 7)
plot(
  g,
  vertex.label.cex = 0.8,
  vertex.frame.color = NA, 
  vertex.label.dist = 1.5,   # distance from node (key!)
  vertex.label.degree = 0 ,   # position (0 = right side)
  vertex.size = 6,
  edge.width = 1,
  layout = igraph::layout_nicely(g)  # nice layout
)
dev.off()



##################################################
## Section: custom visu
##################################################



## retrive functional genes
library(org.Hs.eg.db)
library(AnnotationDbi)

go.ids <- c(
  synapse_organization = "GO:0050808",
  dendrite_development = "GO:0060996",
  cell_adhesion = "GO:0098609",
  synaptic_signaling   = "GO:0099536", 
  glutamate_signaling = "GO:0007215",
  gaba_signaling = "GO:0007214",
  membrane_potential = "GO:0042391"
)

go.genes <- lapply(go.ids, function(go_id) {
  
  res <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = go_id,
    keytype = "GOALL",
    columns = c("SYMBOL", "GOALL", "ONTOLOGYALL")
  )
  
  unique(na.omit(res$SYMBOL))
})

# check
lengths(go.genes)

head(go.genes$synapse_organization)
head(go.genes$synaptic_signaling)

## retrive hub genes
hub.df <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')
hub.df <- hub.df[[celltype]]
hub.ls <- split(hub.df$gene_name, hub.df$module)


## retrive TFs
tf.ls <- read.csv('../BrainVar2-ATAC/data/scenicplus/res_peakbyperiod/P10/outs/scplus_pipeline/Snakemake/tf_names.txt', header = F)
tf.ls = tf.ls$V1


library(igraph)
library(ggraph)
library(ggplot2)
library(dplyr)

g = HubGeneNetworkPlot(
  seurat_obj,
  n_hubs = 200, 
  n_other=0,
  edge_prop = 0.2,
  mods = 'T4', 
  return_graph = T, 
)
## ============================================================
## Input
## ============================================================

# g        : igraph object from HubGeneNetworkPlot(..., return_graph = TRUE)
# go.genes : list with:
#            go.genes$synapse_organization
#            go.genes$synaptic_signaling
# tf.ls    : character vector of TF gene symbols


## ============================================================
## 1. Annotate nodes
## ============================================================

syn.org <- unique(c(go.genes$synapse_organization, go.genes$dendrite_development, go.genes$cell_adhesion))
syn.sig <- unique(c(go.genes$synaptic_signaling, go.genes$glutamate_signaling, go.genes$gaba_signaling, go.genes$membrane_potential))

genes <- V(g)$name

V(g)$function_group <- dplyr::case_when(
  genes %in% syn.org & genes %in% syn.sig ~ "Both",
  genes %in% syn.org                      ~ "Synapse organization",
  genes %in% syn.sig                      ~ "Synaptic signaling",
  TRUE                                    ~ "Neither"
)

V(g)$is_TF <- genes %in% tf.ls

V(g)$highlight <- (
  V(g)$function_group != "Neither" |
    V(g)$is_TF
)

V(g)$plot_label <- ifelse(
  V(g)$highlight,
  V(g)$name,
  NA_character_
)

# T5
label.genes <- c(
  "CBLN2", "NRXN3", "CDH13", "PCDH9", "NTRK2","KCNK1", "ARHGAP26", "SNAP25", "FSTL4", "CAMK2A", 
  "GRIA4", "GABRA1", "GRIN2A","IL1RAPL1", "ACTN1", "CDH9", "DLGAP2", "PDE7B", "GRM5", "NRCAM"
)

# T4
label.genes = c(
  "CACNA1C", "NLGN1", "EPHA4", "CDH13", "SHANK2", "CELF4", "CAMK2B", "CDH8", "GABRA2", "GRIN2B",  
  "KIRREL3", "NLGN1", "TENM3", "UNC13C", "GRID2", "GRIN3A", "CLSTN2", "NRG3"
)

V(g)$plot_label <- ifelse(
  V(g)$name %in% label.genes | V(g)$is_TF,
  V(g)$name,
  NA_character_
)

table(V(g)$function_group)
table(V(g)$is_TF)


## ============================================================
## 2. Colors / shapes
## ============================================================

pal.function <- c(
  "Synapse organization" = "#E69F00",
  "Synaptic signaling"   = "#0072B2",
  "Both"                 = "#CC79A7",
  "Neither"              = "grey80"
)

shape.tf <- c(
  "FALSE" = 16,   # filled circle
  "TRUE"  = 17    # filled triangle
)


## ============================================================
## 3. More spread-out layout
## ============================================================

set.seed(123)

lay <- create_layout(
  g,
  layout = "kk"
)

lay$highlight <- (
  lay$function_group != "Neither" |
    lay$is_TF
)

lay$label_node <- (
  lay$name %in% label.genes |
    lay$is_TF
)

lay$node_size <- case_when(
  lay$is_TF & lay$function_group != "Neither" ~ 3.5,
  lay$is_TF                                   ~ 3.5,
  lay$function_group != "Neither"             ~ 3,
  TRUE                                        ~ 0.2
)

## make network more horizontally spread
lay$x <- lay$x * 2
lay$y <- lay$y * 1

## ============================================================
## 4. Plot
## ============================================================

p <- ggraph(lay) +
  coord_equal() +
  
  ## edges
  geom_edge_link(
    color = "grey85",
    alpha = 0.18,
    linewidth = 0.25,
    show.legend = FALSE
  ) +
  
  ## neither/background nodes FIRST
  geom_node_point(
    data = function(x) x[!x$highlight, ],
    aes(
      color = function_group,
      shape = as.character(is_TF)
    )
  ) +
  
  ## highlighted nodes SECOND
  geom_node_point(
    data = function(x) x[x$highlight, ],
    aes(
      color = function_group,
      shape = as.character(is_TF),
      size = node_size
    )
  ) +
  
  ## only label functional genes + TFs
  geom_node_text(
  #  data = function(x) x[x$highlight, ],
  #  aes(label = plot_label),
    data = function(x) x[x$label_node, ],
    aes(label = name),
    repel = TRUE,
    size = 3,
    max.overlaps = Inf,
    box.padding = 0.5,
    point.padding = 0.3,
    segment.color = "grey75",
    segment.alpha = 0.5,
    min.segment.length = 0
  ) +
  
  scale_color_manual(
    values = pal.function,
    breaks = c(
      "Synapse organization",
      "Synaptic signaling",
      "Both"
    ),
    name = "Gene function"
  ) +
  
  scale_shape_manual(
    values = shape.tf,
    breaks = c("FALSE", "TRUE"),
    labels = c(
      "FALSE" = "Non-TF",
      "TRUE"  = "TF"
    ),
    name = "Gene type"
  ) +
  
  scale_size_identity() +
  
  coord_equal() +
  
  theme_graph(base_family = "sans") +
  
  theme(
    legend.position = "right",
    legend.title = element_text(
      size = 11,
      face = "bold"
    ),
    legend.text = element_text(
      size = 10
    ),
    plot.margin = margin(15, 15, 15, 15)
  )

p

pdf('result/fig1/N11_hubgene_network_visu/L23IT_T4_hub200_network_selectedgenes_v2.pdf', width = 10, height = 5)
p
dev.off()
