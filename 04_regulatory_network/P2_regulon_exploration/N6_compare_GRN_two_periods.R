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



## Section: load AUC and RSS
##################################################
get_hqregulon <- function(period){
  # select highqulity regulons
  
  work_dir <- paste0("data/scenicplus/res_peakbyperiod/", period, "/outs/scplus_pipeline/Snakemake")
  
  # load gene auc
  loom <- open_loom(paste0(work_dir, '/SCENIC+_gene_based.loom'))
  cells_AUC_gene <- AUCell::getAUC(get_regulons_AUC(loom, column.attr.name='RegulonsAUC'))
  rownames(cells_AUC_gene) <- gsub('_extended', '', rownames(cells_AUC_gene) )
  
  
  # load region auc
  loom <- open_loom(paste0(work_dir, '/SCENIC+_region_based.loom'))
  cells_AUC_region <- AUCell::getAUC(get_regulons_AUC(loom, column.attr.name='RegulonsAUC'))
  rownames(cells_AUC_region) <- gsub('_extended', '', rownames(cells_AUC_region))
  
  
  
  # Assuming `cells_AUC_gene` and `cells_AUC_region` are matrices with the same row (regulons) and column structure
  calculate_regulon_correlation <- function(gene_auc_matrix, region_auc_matrix) {
    
    # Get the shared regulons
    common_regulons <- intersect(rownames(gene_auc_matrix), rownames(region_auc_matrix))
    
    # Subset both matrices to common regulons
    gene_auc_matrix <- gene_auc_matrix[common_regulons, , drop = FALSE]
    region_auc_matrix <- region_auc_matrix[common_regulons, , drop = FALSE]
    
    # Initialize a vector to store correlations
    correlation_results <- data.frame(Regulon = common_regulons, Correlation = NA)
    
    # Compute Pearson correlation for each regulon
    for (regulon in common_regulons) {
      correlation_results$Correlation[correlation_results$Regulon == regulon] <- 
        cor(gene_auc_matrix[regulon, ], region_auc_matrix[regulon, ], method = "pearson", use = "pairwise.complete.obs")
    }
    
    return(correlation_results)
  }
  
  # Run function
  correlation_results <- calculate_regulon_correlation(cells_AUC_gene, cells_AUC_region)
  correlation_results <- correlation_results[grep("\\+/\\+", correlation_results$Regulon),]
  return(correlation_results)
}

get_rss <- function(period){
  work_dir <- paste0("data/scenicplus/res_peakbyperiod/", period, "/outs/scplus_pipeline/Snakemake")
 
  # load gene auc
  loom <- open_loom(paste0(work_dir, '/SCENIC+_gene_based.loom'))
  cells_AUC_gene <- AUCell::getAUC(get_regulons_AUC(loom, column.attr.name='RegulonsAUC'))
  rownames(cells_AUC_gene) <- gsub('_extended', '', rownames(cells_AUC_gene) )
  
  
  # load meta data
  cell_data <- get_cell_annotation(loom)
  
  # calculate RSS
  cell_data$ACC_celltype <- cell_data$celltype_v2
  rss_values <- calcRSS(cells_AUC_gene, cell_data$ACC_celltype)
  
  
  # subset only activator
  regulon_name <- rownames(cells_AUC_gene)
  rss_values <- rss_values[grep('\\+/\\+', regulon_name, value = T), ]
  rss_values <- sweep(rss_values, 2, colSums(rss_values), '/') * 100 # normalize rss
  
 return(rss_values)
  
}
get_gex <- function(period){
 
  # load gene expression
  sce <- zellkonverter::readH5AD(paste0('data/multiome_sharedcells/BrainVar2_', period, '_sharedcells_RNA_D250222.h5ad'))
  rownames(sce) <- make.unique(as.character(rowData(sce)$Symbol))
  
  combined <- as.Seurat(sce, counts = 'X', data = NULL)
  combined = RenameAssays(combined, 'originalexp', new.assay.name = 'RNA')
  
  # by donor
  combined.bulk <- AggregateExpression(combined, group.by = 'celltype_v2', return.seurat = T)
  
  return( combined.bulk)
  
}



# get rss for gene auc
rss.p5 <- get_rss('P7')
rss.p6 <- get_rss('P8')
rownames(rss.p5) <- sub("_.*", "", rownames(rss.p5))
rownames(rss.p6) <- sub("_.*", "", rownames(rss.p6))


# get gene expression
gex.p5 <- get_gex('P7')
gex.p6 <- get_gex('P8')


## Section: overlap of regulons
##################################################
# get high-quality regulons
regulon.p5 <- get_hqregulon('P7')
regulon.p6 <- get_hqregulon('P8')
regulon.p5 <- regulon.p5$Regulon[which(regulon.p5$Correlation > 0.4)]
regulon.p6 <- regulon.p6$Regulon[which(regulon.p6$Correlation > 0.4)]
length(intersect(regulon.p5, regulon.p6))
# select shared regulons
selected_regulons <- c(sub("_.*", "", intersect(regulon.p5, regulon.p6)), 'MEIS2')


# Load library
library(ggvenn)

library(VennDiagram)

# Define sets
set_list <- list(
  P5 = regulon.p5,
  P6 = regulon.p6
)

# Plot Venn Diagram
venn.plot <- draw.pairwise.venn(
  area1 = length(set_list$P5),
  area2 = length(set_list$P6),
  cross.area = length(intersect(set_list$P5, set_list$P6)),
  category = c("P7", "P8"),
  fill = c("yellow", "blue3"),
  scaled = TRUE  # Ensures proportional circle sizes
)



pdf('results_scenic/N6_compare_GRN_two_periods/P7_P8_regulon_overlap_vennplot.pdf', width = 4, height = 4)
grid.draw(venn.plot)
dev.off()






## Section: subset regulons and cell types
##################################################
# Define selected cell types
selected_celltype <- c("RG", "nIP", "Ex-Newborn",    
                       "IT-Immature" , "L2/3 IT", "L4 IT", "L5 IT", "L6 IT",
                       "NonIT-Immature", "L5 ET", "L5/6 NP",  "L6 CT", "L6b",
                       "MGE-Immature", "CGE-Immature",
                       'gIP', "OPC", "Micro")  # Modify this list as needed

selected_celltype <- c( "L2/3 IT", "L4 IT", "L5 IT", "L6 IT",
                        "L5 ET", "L5/6 NP",  "L6 CT", "L6b",
                       "Sst", "Pvalb", "Chandelier",
                       "Lamp5", "Vip","Sncg",
                      "gIP",  "Astrocyte", "OPC", "Oligo", "Micro")


# Subset RSS values for selected cell types
subset_rss <- function(rss_values){
  rss_subset <- rss_values[selected_regulons, selected_celltype]
  rss_subset <- t(apply(rss_subset, 1, function(x) (x - min(x)) / (max(x) - min(x))))
  return(rss_subset)
}


# Retrieve TF expression from Seurat object
subset_gex <- function(combined.bulk){
  tf_expression <- FetchData(combined.bulk, vars = selected_regulons)
  tf_expression <- t(tf_expression)
  tf_expression <- tf_expression[selected_regulons, selected_celltype]
  tf_expression <-  t(apply(tf_expression, 1, function(x) scale(x, center = TRUE, scale = TRUE)))
  colnames(tf_expression) <- selected_celltype
  return(tf_expression)
}



rss_subset_p5 <- subset_rss(rss.p5)
rss_subset_p6 <- subset_rss(rss.p6)

tf_subset_p5 <- subset_gex(gex.p5)
tf_subset_p6 <- subset_gex(gex.p6)



## Section: select celltype and regulons
##################################################

# Function to prepare data for dot plot
prepare_dotplot_data <- function(rss_subset, tf_expression, period_label) {
  # Convert matrices to long format
  rss_long <- melt(rss_subset)
  colnames(rss_long) <- c("Regulon", "Cell_type", "RSS")
  
  tf_long <- melt(tf_expression)
  colnames(tf_long) <- c("Regulon", "Cell_type", "Expression")
  
  # Merge RSS and TF expression data
  plot_data <- merge(rss_long, tf_long, by = c("Cell_type", "Regulon"))
  
  # Add period information
  plot_data$Period <- period_label
  
  return(plot_data)
}

# Prepare data for both periods
plot_data_p5 <- prepare_dotplot_data(rss_subset_p5, tf_subset_p5, "Period 7")
plot_data_p6 <- prepare_dotplot_data(rss_subset_p6, tf_subset_p6, "Period 8")







# Compute specificity
# Identify top 5 regulons per cell type
top_regulons <- do.call(rbind, lapply(selected_celltype, function(ct) {
  top5 <- rss_subset_p5[order(rss_subset_p5[, ct], decreasing = TRUE), ][1:11, ]
  data.frame(Regulon = rownames(top5), Cell_type = ct)
}))
regulons_level <- unique(top_regulons$Regulon)


# Merge datasets
plot_data <- rbind(plot_data_p5, plot_data_p6)

# Apply ordered factors based on specificity
plot_data$Regulon <- factor(plot_data$Regulon, levels = regulons_level)

# Order Cell_type based on selected order
plot_data$Cell_type <- factor(plot_data$Cell_type, levels = rev(selected_celltype))

# Generate the faceted dot plot
g <- ggplot(plot_data, aes(x = Cell_type, y = Regulon)) +
  geom_tile(aes(fill = Expression)) +  # Heatmap for TF expression
  geom_point(aes(size = RSS), color = "black") +        # Dot size for RSS values
  scale_fill_distiller(palette = "RdYlBu") +            # Consistent color scale
  scale_size_continuous(range = c(0.1, 2)) +            # Consistent dot size scale
  coord_flip()+
  RotatedAxis()+
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.title.x = element_blank(), axis.title.y = element_blank(),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.border = element_rect(color = 'black', fill = NA, size = 1)) +
  facet_wrap(~Period, ncol = 1)  # Faceting by period
g



## Section: load direct regulons
##################################################

library(dplyr)
library(ggplot2)
library(tidyr)
library(readr)
library(GenomicRanges)

# Load eRegulon files
p5_file <- "/home/yl2699/ycga_work/BrainVar2-ATAC/data/scenicplus/res_peakbyperiod/P5/outs/scplus_pipeline/Snakemake/eRegulon_direct.tsv"
p6_file <- "/home/yl2699/ycga_work/BrainVar2-ATAC/data/scenicplus/res_peakbyperiod/P6/outs/scplus_pipeline/Snakemake/eRegulon_direct.tsv"

eregulon_p5 <- read_tsv(p5_file, col_types = cols())
eregulon_p6 <- read_tsv(p6_file, col_types = cols())

# subset selected regulons
selected_eRegulon_names <- paste0(selected_regulons, "_direct_+/+")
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
library(GenomicRanges)
library(dplyr)
library(tidyr)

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



# Convert to long format for plotting
jaccard_long <- overlap_data %>%
  select(TF, Jaccard_Genes, Jaccard_Regions) %>%
  pivot_longer(cols = c(Jaccard_Genes, Jaccard_Regions),
               names_to = "Metric", values_to = "JaccardIndex")
jaccard_long$TF <- factor(jaccard_long$TF, levels = regulons_level)

# Plot Jaccard index for genes
g1 <- ggplot(jaccard_long %>% filter(Metric == "Jaccard_Genes"),
             aes(x = TF, y = JaccardIndex, fill = Metric)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_manual(values = c("Jaccard_Genes" = "darkred")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
  theme(#axis.text.x = element_blank(), 
        axis.title.x = element_blank(),
        panel.border = element_rect(color = 'black', fill = NA, size = 1))+
  labs(title = "Jaccard Index of Overlapping Target Genes", x = "TF", y = "Jaccard Index") +
  guides(fill = "none")  # Remove legend

# Plot Jaccard index for regulatory regions
g2 <- ggplot(jaccard_long %>% filter(Metric == "Jaccard_Regions"),
             aes(x = TF, y = JaccardIndex, fill = Metric)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_manual(values = c("Jaccard_Regions" = "darkorange")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
  theme(#axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        panel.border = element_rect(color = 'black', fill = NA, size = 1))+
  labs(title = "Jaccard Index of Overlapping Regulatory Regions", x = "TF", y = "Jaccard Index") +
  guides(fill = "none")  # Remove legend



library(patchwork)

# Arrange plots vertically to maintain alignment
final_plot <- g1 / g2 / g + plot_layout(ncol = 1, heights = c(1, 1, 7))

ggsave(filename = 'results_scenic/N6_compare_GRN_two_periods/test_P7_P8_sharedRegulons_comparison_rssjaccard.pdf', 
       width = 7, height = 8, plot = final_plot, units = 'in')




## Section: overlap of regulon case
##################################################
tf <- 'MEIS2'
gr_p5_subset <- gr_p5[which(gr_p5$TF == tf)]
gr_p6_subset <- gr_p6[which(gr_p6$TF == tf)]

length(unique(gr_p5_subset$Gene))
length(unique(gr_p6_subset$Gene))
length(intersect(gr_p5_subset$Gene, gr_p6_subset$Gene))

library(igraph)
library(ggplot2)
library(dplyr)
library(tidyr)

# Extract TF-gene mappings
tf_genes_p5 <- unique(data.frame(gr_p5_subset[, c("TF", "Gene")])[,6:7])
tf_genes_p6 <- unique(data.frame(gr_p6_subset[, c("TF", "Gene")])[,6:7])
tf_genes_p5$TF <- paste0(tf_genes_p5$TF, ":P5")
tf_genes_p6$TF <- paste0(tf_genes_p6$TF, ":P6")

# Find overlapping target genes
overlap_genes <- intersect(tf_genes_p5$Gene, tf_genes_p6$Gene)

# Create a dataframe for visualization
tf_targets <- bind_rows(
  tf_genes_p5 %>% mutate(Period = "P5"),
  tf_genes_p6 %>% mutate(Period = "P6")
)

# Set node colors: Red for overlapping genes, Gray for unique genes, Blue for TFs
tf_targets <- tf_targets %>%
  mutate(Color = case_when(
    Gene %in% overlap_genes ~ "red",
    TRUE ~ "gray"
  ))



# Create the network graph from the tf_targets dataframe
graph_data <- graph_from_data_frame(tf_targets, directed = TRUE)

# Define node colors: TFs (blue), overlapping genes (red), unique genes (gray)
node_colors <- ifelse(V(graph_data)$name %in% tf_targets$Gene, "gray", "blue")
node_colors[V(graph_data)$name %in% intersect(tf_targets$Gene[tf_targets$Period == "P5"], 
                                              tf_targets$Gene[tf_targets$Period == "P6"])] <- "red"

# Identify shared genes to label only once
shared_genes <- intersect(tf_targets$Gene[tf_targets$Period == "P5"], tf_targets$Gene[tf_targets$Period == "P6"])

# Set labels: Keep TF labels, label shared genes once (only in P5), and keep unique genes labeled
vertex_labels <- V(graph_data)$name
vertex_labels[V(graph_data)$name %in% shared_genes & tf_targets$Period == "P6"] <- ""  # Remove duplicate labels

# Set layout
layout_auto <- layout_with_fr(graph_data)  # Fruchterman-Reingold layout for better spacing

# Plot the network


pdf('results_scenic/N6_compare_GRN_two_periods/P5_P6_caseregulon_MEIS2_network.pdf', width = 7, height = 7)
plot(graph_data, 
           layout = layout_auto,
           vertex.size = 2,
           vertex.color = node_colors,
           vertex.label = vertex_labels,  # Ensure proper labels
           vertex.label.cex = 0.5,
           vertex.label.color = "black",
           vertex.frame.color = NA,
           edge.arrow.size = 0.5,
           edge.color = "gray",
           edge.width = 0.8,
           main = paste0('GRN for ', tf))
dev.off()



## Section: validate the GRN difference
##################################################
p5.specific.target <- setdiff(tf_genes_p5$Gene, tf_genes_p6$Gene)
shared.specific.target <- intersect(tf_genes_p5$Gene, tf_genes_p6$Gene)
p6.specific.target <- setdiff(tf_genes_p6$Gene, tf_genes_p5$Gene)
names(p5.specific.target) <- 'P5'
names(shared.specific.target) <- 'Shared'
names(p6.specific.target) <- 'P6'

# Load required libraries
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)

# Function to compute correlation between MEIS2 and target genes
compute_correlation <- function(seurat_obj, meis2_gene, target_genes) {
  
  # Extract gene expression matrix
  expr_data <- as.data.frame(FetchData(seurat_obj, vars = c(meis2_gene, target_genes)))
  
  # Compute correlation of MEIS2 with each target gene
  cor_values <- sapply(target_genes, function(gene) {
    cor(expr_data[[meis2_gene]], expr_data[[gene]], method = "pearson", use = "complete.obs")
  })
  
  return(data.frame(GeneSet = names(target_genes), Correlation = cor_values))
}

# Define MEIS2 gene name
meis2_gene <- "MEIS2"

# Compute correlation for each gene set in gex.p5 and gex.p6
cor_p5_p5 <- compute_correlation(gex.p5, meis2_gene, p5.specific.target)
cor_p5_p5$Group <- "P5"
cor_p5_p5$GeneSet <- "P5 Specific"

cor_p5_p6 <- compute_correlation(gex.p6, meis2_gene, p5.specific.target)
cor_p5_p6$Group <- "P6"
cor_p5_p6$GeneSet <- "P5 Specific"

cor_p6_p5 <- compute_correlation(gex.p5, meis2_gene, p6.specific.target)
cor_p6_p5$Group <- "P5"
cor_p6_p5$GeneSet <- "P6 Specific"

cor_p6_p6 <- compute_correlation(gex.p6, meis2_gene, p6.specific.target)
cor_p6_p6$Group <- "P6"
cor_p6_p6$GeneSet <- "P6 Specific"

cor_shared_p5 <- compute_correlation(gex.p5, meis2_gene, shared.specific.target)
cor_shared_p5$Group <- "P5"
cor_shared_p5$GeneSet <- "Shared"

cor_shared_p6 <- compute_correlation(gex.p6, meis2_gene, shared.specific.target)
cor_shared_p6$Group <- "P6"
cor_shared_p6$GeneSet <- "Shared"

# Combine all correlation results
cor_results <- rbind(cor_p5_p5, cor_p5_p6, cor_p6_p5, cor_p6_p6, cor_shared_p5, cor_shared_p6)

# Aggregate mean correlation per group
cor_summary <- cor_results %>%
  group_by(GeneSet, Group) %>%
  summarise(MeanCorrelation = mean(Correlation, na.rm = TRUE), .groups = "drop")

# Visualization: Bar plot of correlation
ggplot(cor_summary, aes(x = GeneSet, y = MeanCorrelation, fill = Group)) +
  geom_bar(stat = "identity", position = position_dodge(), color = "black") +
  scale_fill_manual(values = c("P5" = "blue", "P6" = "red")) +
  labs(title = "MEIS2 Correlation with Target Genes",
       x = "Gene Set",
       y = "Mean Correlation",
       fill = "Period") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))



combined <- readRDS('~/wkproject/public/Chimp/Ma-2022_Adult_PFC_snRNA/data/seurat_obj/Merged_donors_nF500mito5_overlapJayRes_downsample50k_seurat_D250128.rds')
