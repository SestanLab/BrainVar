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


# Set Working Directory and File Paths
work_dir <- "data/scenicplus/res_peakbyperiod/P10/outs/scplus_pipeline/Snakemake/"
gene_loom <- file.path(work_dir, "SCENIC+_gene_based.loom")
region_loom <- file.path(work_dir, "SCENIC+_region_based.loom")


## Section: load AUC and RSS
##################################################
# load gene auc
loom <- open_loom(paste0(work_dir, '/SCENIC+_gene_based.loom'))
cells_AUC_gene <- AUCell::getAUC(get_regulons_AUC(loom, column.attr.name='RegulonsAUC'))
rownames(cells_AUC_gene) <- gsub('_extended', '', rownames(cells_AUC_gene) )


# load region auc
loom <- open_loom(paste0(work_dir, '/SCENIC+_region_based.loom'))
cells_AUC_region <- AUCell::getAUC(get_regulons_AUC(loom, column.attr.name='RegulonsAUC'))
rownames(cells_AUC_region) <- gsub('_extended', '', rownames(cells_AUC_region))

# get shared cells and regulons
cells_AUC_gene <- cells_AUC_gene[rownames(cells_AUC_region), which(colnames(cells_AUC_gene) %in% colnames(cells_AUC_region))]
cells_AUC_region <- cells_AUC_region[rownames(cells_AUC_gene), colnames(cells_AUC_gene)]

# load meta data
cell_data <- get_cell_annotation(loom)

# calculate RSS
library(SCENIC)
cell_data$ACC_celltype <- cell_data$celltype_v2
rss_values <- calcRSS(cells_AUC_gene, cell_data$ACC_celltype)


# subset only activator
regulon_name <- rownames(cells_AUC_gene)
rss_values <- rss_values[grep('\\+/\\+', regulon_name, value = T), ]
rss_values <- sweep(rss_values, 2, colSums(rss_values), '/') * 100 # normalize rss




## Section: load gene expression
##################################################
library(zellkonverter)
library(SummarizedExperiment)

sce <- zellkonverter::readH5AD('data/multiome_sharedcells/BrainVar2_P10_sharedcells_RNA_D250222.h5ad')
rownames(sce) <- make.unique(as.character(rowData(sce)$Symbol))

combined <- as.Seurat(sce, counts = 'X', data = NULL)
combined = RenameAssays(combined, 'originalexp', new.assay.name = 'RNA')

# by donor
combined.bulk <- AggregateExpression(combined, group.by = 'celltype_v2', return.seurat = T)



## Section: subset regulons and cell types
##################################################
# Define selected cell types
selected_celltype <- c("RG", "nIP", "Ex-Newborn",    
                       "IT-Immature" , "L2/3 IT", "L4 IT", "L5 IT", "L6 IT",
                       "NonIT-Immature", "L5 ET", "L5/6 NP",  "L6 CT", "L6b",
                       "MGE-Immature", "CGE-Immature",
                       'gIP', "OPC", "Micro")  # Modify this list as needed

# Identify top 5 regulons per cell type
top_regulons <- do.call(rbind, lapply(selected_celltype, function(ct) {
  top5 <- rss_values[order(rss_values[, ct], decreasing = TRUE), ][1:6, ]
  data.frame(Regulon = rownames(top5), Cell_type = ct)
}))

selected_regulons <- unique(top_regulons$Regulon)


# Subset RSS values for selected cell types
rss_subset <- rss_values[selected_regulons, selected_celltype]
rss_subset <- t(apply(rss_subset, 1, function(x) (x - min(x)) / (max(x) - min(x))))

# Extract TF names from regulon names (TF is the prefix before "_direct_")
tf_names <- sub("_.*", "", rownames(rss_subset))

# Retrieve TF expression from Seurat object
tf_expression <- FetchData(combined.bulk, vars = tf_names)
tf_expression <- t(tf_expression)
tf_expression <- tf_expression[tf_names, selected_celltype]
tf_expression <-  t(apply(tf_expression, 1, function(x) scale(x, center = TRUE, scale = TRUE)))
colnames(tf_expression) <- selected_celltype

dim(rss_subset)
dim(tf_expression)



## Section: select celltype and regulons
##################################################
# Load required libraries
library(dplyr)
library(ggplot2)
library(reshape2)

# Convert matrices to long format
rss_long <- melt(rss_subset)
colnames(rss_long) <- c("Regulon", "Cell_type", "RSS")

tf_long <- melt(tf_expression)
colnames(tf_long) <- c("TF", "Cell_type",  "Expression")

# Extract TF name from regulon (prefix before "_direct_")
rss_long$TF <- sub("_.*", "", rss_long$Regulon)

# Merge RSS and TF expression data
plot_data <- merge(rss_long, tf_long, by = c("Cell_type", "TF"))



# Order factors for better visualization
plot_data$Regulon <- paste0(plot_data$TF, "(+)")
tf_cluster <- hclust(dist(tf_expression))
plot_data$Regulon <- factor(plot_data$Regulon, levels = unique(paste0(rownames(tf_expression)[tf_cluster$order], "(+)")))

#regulon_levels <- unique(rev(paste0(sub("_.*", "", top_regulons$Regulon), "(+)")))
#plot_data$Regulon <- factor(plot_data$Regulon, levels = regulon_levels)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = selected_celltype)


# Generate heatmap with dots for RSS
g <- ggplot(plot_data, aes(x = Cell_type, y = Regulon)) +
  geom_tile(aes(fill = Expression), color = "white") +  # Heatmap for TF expression
  geom_point(aes(size = RSS), color = "black") +        # Dot size for RSS values
  scale_fill_distiller(palette = "RdYlBu") +            # Color scale for TF expression
  scale_radius(range = c(0.1, 3)) +                     # Control dot size
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),
        axis.title.x = element_blank(), axis.title.y = element_blank(),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank())
g
