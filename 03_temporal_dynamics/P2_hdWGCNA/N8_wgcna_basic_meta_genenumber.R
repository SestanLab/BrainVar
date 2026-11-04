## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA")


library(Seurat)
library(ArchR)
library(SingleCellExperiment)
library(WGCNA)
library(hdWGCNA)
library(UCell)
library(patchwork)
library(paletteer)

source('../Functions/Seuart/BV_colorpalette.R')

## Section: des
##################################################
# Aim: check the basic info of modules
# number of genes per module per cell type




## Section: load data
##################################################
celltype.sel <- c('L23IT', 'L4IT', 'L5IT',   'L6IT',  'L56NP',  'L6CT', 'L6b',
                  'Pvalb','Sst',  'Lamp5', 'Vip', 
                  'Astrocyte', 'OPC',  'Micro')


# DEG module assignment
deg.ls <- readRDS('data/genemodule/mfuzz_clustering/TemporalDEG_mfuzzclustering_geneassignment_combined_cluster10.rds')
deg.ls %<>% map(~{
  
  names(.x) <-  mgsub::mgsub(names(.x), 
                             pattern = paste0('M',1:10), 
                             replacement = paste0('T', c(8,2,4,1,7,5,6,3,9,10)))
  .x <- .x[paste0('T',1:10)]
  return(.x)
})


## Section: check number of genes per module
##################################################
# Load necessary libraries
library(ggplot2)
library(dplyr)
library(tidyr)
library(paletteer)

# Convert the nested list `deg.ls` into a dataframe
gene_count_df <- bind_rows(lapply(names(deg.ls), function(celltype) {
  data.frame(
    CellType = celltype,
    GeneSet = names(deg.ls[[celltype]]),
    GeneCount = sapply(deg.ls[[celltype]], length)
  )
}), .id = NULL)


# order
gene_count_df$CellType <- factor(gene_count_df$CellType, levels = celltype.sel)
gene_count_df$GeneSet <- factor(gene_count_df$GeneSet, levels = paste0('T',1:10))


# Define colors for cell types
celltype_colors <- pal.celltype
names(celltype_colors) <- mgsub::mgsub(names(celltype_colors), '\\/| ', '')

# Bar plot grouped by gene sets, colored by cell type
g <- ggplot(gene_count_df, aes(x = GeneSet, y = GeneCount, fill = CellType)) +
  geom_bar(stat = "identity", position = "dodge") +  # Dodged bars
  scale_fill_manual(values = celltype_colors) +  # Apply color palette
  theme_minimal() +
  labs(title = "Module Distribution Across Cell Types",
       x = "Modules",
       y = "Number of Genes",
       fill = "Cell Type") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), aspect.ratio = 1/4)


pdf('result/genemodule/N8_wgcna_basic_meta_genenumber//Numberofgenes_permodule_percelltype_barplot.pdf',
    width = 7, height = 6)
g
dev.off()



## Section: number of temporal DEG per celltype
##################################################
num.vec <- deg.ls %>% map(~{
  num <- length(unique(unlist(.x)))
  return(num)
})

num.vec <- unlist(num.vec)

# Convert to data frame
df_num <- data.frame(
  Celltype = names(num.vec),
  Count = as.numeric(num.vec)
)
df_num$Celltype <- factor(df_num$Celltype, levels = celltype.sel)

# Barplot with ggplot2
g2 <- ggplot(df_num, aes(x = Celltype, y = Count)) +
  geom_bar(stat = "identity", fill = "steelblue", width = 0.8) +
  labs(title = "Number of devDEG", x = "Cell Type", y = "Count") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


pdf('result/genemodule/N8_wgcna_basic_meta_genenumber/Number_of_devDEG_percelltype_barplot.pdf',
    width = 5, height = 3.5)
g2
dev.off()
