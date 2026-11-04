##################################################
## Project: bv
## Script purpose: customized hdWGCNA modules by mfuzz clustering res
## Date: 2025-03-08
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")


library(Seurat)
library(ArchR)
library(SingleCellExperiment)
library(WGCNA)
library(hdWGCNA)
library(UCell)
library(patchwork)
library(paletteer)


## Section: load seurat obj
##################################################
# Define cell type (modify as needed)
# Get cell type from terminal argument
args <- commandArgs(trailingOnly = TRUE)

# Ensure cell type is provided
if (length(args) == 0) {
  stop("Error: No cell type provided. Please specify a cell type as a command-line argument.")
}

celltype <- args[1]
output_prefix <- paste0(celltype, "_mfuzzm10")


combined <- readRDS(paste0("data/genemodule/lineage-seurat/", celltype, "_allperiods_seurat_D250308.rds"))


## Section: load modules by mfuzz clustering
##################################################
# load modules by mfuzz clustering
deg.ls <- readRDS('data/genemodule/mfuzz_clustering/TemporalDEG_mfuzzclustering_geneassignment_combined_cluster10.rds')
deg <- deg.ls[[celltype]]

# Create an empty list to store data
df_list <- lapply(names(deg), function(module) {
  data.frame(gene_name = deg[[module]], module = module, stringsAsFactors = FALSE)
})

# Combine all module-specific dataframes into one
modules <- do.call(rbind, df_list)


# rename modules
modules$module <- mgsub::mgsub(as.character(modules$module), 
                              pattern = paste0('M',1:10), 
                              replacement = paste0('T', c(8,2,4,1,7,5,6,3,9,10)))


# assign color
mod_colors <- paletteer_d("ggsci::category10_d3")[1:length(unique(modules$module))]
mod_colors <- setNames(mod_colors, unique(modules$module))

# Convert numeric module labels to colors
#moduleColors <- labels2colors(modules$module)
modules$color <- mod_colors[modules$module]
rownames(modules) <- modules$gene_name

modules$module <- factor(modules$module, levels = c(paste0('T', 1:10)))
head(modules)



## Section: create wgcna object and assign modules
##################################################
seurat_obj <- SetupForWGCNA(
  combined,
  features = unique(modules$gene),
  wgcna_name = output_prefix  # Name of the WGCNA experiment
)



## Section: Pseudobulk Processing
##################################################
wgcna_name <- seurat_obj@misc$active_wgcna
genes_use <- GetWGCNAGenes(seurat_obj, wgcna_name)

combined2 <- AggregateExpression(combined, group.by = 'library', return.seurat = T, features = genes_use)
combined2 <- NormalizeData(combined2)
# remove sample outliers
combined2 <- subset(combined2, subset = library %ni% c('00374N', '00389N', 'H515DFCm1','H515DFCm2',
                                                     'H463DFCm', 'H511DFCm', 'H817DFCm1', 'H470DFCm', 'H619DFCm',
                                                     'H332DFCm', 'H594DFCm'))
cpm <- t(as.matrix(combined2@assays$RNA@layers$data))
rownames(cpm) <- combined2$library
colnames(cpm) <- rownames(combined2[['RNA']])



seurat_obj <- SetDatExpr(
  seurat_obj,
  mat = cpm
)



## Section: Determine Soft Power
##################################################
# Test different soft power values
seurat_obj <- TestSoftPowers(seurat_obj, networkType = "signed")

# Plot results and save
plot_list <- PlotSoftPowers(seurat_obj)
pdf(paste0("result/genemodule/N7_wgcna_customized_modules_batch/", output_prefix, "_softpower.pdf"), width = 8, height = 8)
wrap_plots(plot_list, ncol = 2)
dev.off()


# determine softpower
power_tables <- GetPowerTable(seurat_obj) 
min_power <- 3
soft_power <- power_tables %>% subset(SFT.R.sq >= 0.8 & Power > min_power) %>% .$Power %>% min

if(is.infinite(soft_power)){
  soft_power <- 30
}

## Section: Construct WGCNA Network
##################################################
tom_name <- output_prefix


seurat_obj <- ConstructNetwork(
  seurat_obj,
  tom_outdir = "data/genemodule/TOM/",
  soft_power = soft_power, 
  overwrite_tom = TRUE,
  tom_name = tom_name
)


## Section: assign modules by mfuzz clustering res
##################################################
#seurat_obj@misc$L6b_mfuzzclusering$wgcna_modules <- modules
wgcna_name <- GetActiveWGCNAName(seurat_obj)
seurat_obj <- SetModules(
  seurat_obj, 
  modules = modules, 
  wgcna_name
)


## Section: calculate gene- and cell- level score
##################################################
# add ME
seurat_obj <- ModuleEigengenes(seurat_obj)

# get hub gene
seurat_obj <- ModuleConnectivity(seurat_obj)

# add hub gene signature score
seurat_obj <- ModuleExprScore(seurat_obj, n_genes = 200, method = 'Seurat')


# Save final Seurat object
saveRDS(seurat_obj, file = paste0("data/genemodule/WGCNA_modules/", output_prefix, "_seurat_wgcna_D250910.rds"))

message("WGCNA pipeline completed for ", celltype)



