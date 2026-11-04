##################################################
## Project: bv
## Script purpose: explore biologcal process during perinatal per cell type
## Date: September 25, 2025
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")


library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(DOSE)

library(ggplot2)
library(dplyr)
library(enrichR)
library(paletteer)
library(gridExtra)
library(tidyverse)



## Section: load hub genes
##################################################
celltype.sel <- c('L23IT', 'L4IT', 'L5IT', 'L6IT', 'L56NP', 'L6CT', 'L6b',
                  'Pvalb','Sst',  'Lamp5', 'Vip', 
                  'OPC', 'Astrocyte',  'Micro')

hub.ls <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')



## Section: GO for T3 per cell type
##################################################
checkGO <- function(celltype, module = 'T4'){
  hub_df <- hub.ls[[celltype]]
  
  genes <- hub_df$gene_name[which(hub_df$module == module)]
  
  # go
  gene_entrez <-  bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID
  
  go.res <- enrichGO(
    gene = gene_entrez,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",  # Choose ontology: BP = Biological Process, CC = Cellular Component, MF = Molecular Function
    #pvalueCutoff = 0.05,
    qvalueCutoff = 0.05, 
    readable = T
  )
  
  #bp <- pairwise_termsim(go.res)
  #bp <- simplify(bp, cutoff=0.7, by="p.adjust", select_fun=min)
 # gp <- dotplot(go.res, showCategory = 15)
  return(go.res)
}

go.res.ls <- lapply(celltype.sel, checkGO)
names(go.res.ls) <- celltype.sel

# visu
gp.ls <- go.res.ls %>% imap(~{
  bp <- pairwise_termsim(.x)
  bp <- simplify(bp, cutoff=0.7, by="p.adjust", select_fun=min)
   gp <- dotplot(bp, showCategory = 15)+ ggtitle(.y)
  #g <- dotplot(.x, showCategory = 15) + ggtitle(.y)
  return(gp)
})


pdf('result/genemodule/N17_perinatal_GO_compare_across_lineage/GO_T4_allcelltype_explore.pdf', width = 8*5, height = 5*3)
grid.arrange(grobs = gp.ls, ncol = 5)
dev.off()



## Section: same module across lineages
##################################################
deg.ls <- hub.ls[rev(c(1,4,6,8,10))]

# Function to perform `compareCluster()` for a given gene set across all cell types
perform_compare_cluster <- function(gene_set) {
  # Create a list of gene sets per cell type for the given gene set (M1, M2, ..., M10)
  gene_list_per_cell_type <- lapply(names(deg.ls), function(cell_type) {
    hub_df <- deg.ls[[cell_type]]
    genes <- hub_df$gene_name[which(hub_df$module == gene_set)]
    return(genes)
  })
  
  # Name the list with cell type names
  names(gene_list_per_cell_type) <- names(deg.ls)
  
  # Remove NULL or empty entries
  gene_list_per_cell_type <- gene_list_per_cell_type[!sapply(gene_list_per_cell_type, is.null)]
  
  # Convert gene symbols to Entrez IDs for each cell type
  gene_list_per_cell_type <- lapply(gene_list_per_cell_type, function(genes) {
    entrez_ids <- bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
    return(entrez_ids$ENTREZID)
  })
  
  # Remove cell types with no valid Entrez IDs
  gene_list_per_cell_type <- gene_list_per_cell_type[!sapply(gene_list_per_cell_type, is.null)]
  
  # Run `compareCluster()` for GO Biological Process enrichment
  compare_result1 <- compareCluster(geneClusters = gene_list_per_cell_type, 
                                    fun = "enrichGO", 
                                    OrgDb = org.Hs.eg.db, 
                                    ont = "BP", 
                                    pAdjustMethod = "BH", 
                                    pvalueCutoff = 0.05)
  
  
  
 
  
  return(compare_result1)
}

go.res <- perform_compare_cluster('T4')



pdf('result/fig3/N3_GO_compare_across_lineage/GOcompare_T4_subsetneurons_top5_dotplot_v2.pdf', 
    width = 5, height = 5)
dotplot(go.res, showCategory = 5) + scale_fill_gradientn(colours =  colorRampPalette(c("#C7C7C7", "black"))(10))
dev.off()



## Section: check genes in each term
##################################################
go.res.ls <- lapply(celltype.sel[c(1,4,6,8, 10)], checkGO)
names(go.res.ls) <- celltype.sel[c(1,4,6,8, 10)]

saveRDS(go.res.ls, file = 'data/genemodule/module_GO/T4_subsetneurons_hub200_go_res_D251013.rds')




go.df <- data.frame(go.res.ls$L23IT)
gn.sel1 <- unlist(str_split(go.df$geneID[1], '\\/'))
                          
go.df <- data.frame(go.res.ls$L6IT)
gn.sel2 <- unlist(str_split(go.df$geneID[1], '\\/'))

go.df <- data.frame(go.res.ls$L6CT)
gn.sel3 <- unlist(str_split(go.df$geneID[5], '\\/'))


go.df <- data.frame(go.res.ls$Pvalb)
gn.sel4 <- unlist(str_split(go.df$geneID[1], '\\/'))

go.df <- data.frame(go.res.ls$Lamp5)
gn.sel5 <- unlist(str_split(go.df$geneID[1], '\\/'))

# ---- packages ----
suppressPackageStartupMessages({
  library(tidyverse)
  library(igraph)
  library(ggraph)
  library(ggrepel)
  library(scales)
})


gene_sets <- list(
  L23IT = gn.sel1,
  L6IT = gn.sel2,
  L6CT  = gn.sel3,
  Pvalb = gn.sel4,
  Lamp5 = gn.sel5
)

# ---- build edge list ----
edges <- map2_dfr(names(gene_sets), gene_sets, ~
                    tibble(from = .x, to = .y)
)

# ---- build node data ----
cell_nodes <- tibble(name = names(gene_sets), type = "cell")
gene_nodes <- tibble(name = unique(edges$to), type = "gene")
nodes <- bind_rows(cell_nodes, gene_nodes)

# ---- make igraph ----
g <- graph_from_data_frame(edges, directed = FALSE, vertices = nodes)

# ---- plot similar to your second igraph ----
set.seed(123)
p <- ggraph(g, layout = "fr") +
  geom_edge_link(color = "grey70", width = 0.5) +
  geom_node_point(aes(color = type),
                  size = ifelse(nodes$type == "cell", 6, 3)) +
  geom_node_text(aes(label = name),
                 repel = TRUE, size = 3) +
  scale_color_manual(values = c(cell = "#E69F00", gene = "#56B4E9")) +
  theme_void() +
  labs(title = "L23IT,L6IT, L6CT, and Pvalb modulation of synpatic transmission → Gene sets")


pdf('result/genemodule/N17_perinatal_GO_compare_across_lineage/T4_modulationofsynaptictransmission_gene_compare_igraph_v2.pdf', width = 7, height = 7)
print(p)
dev.off()



## Section: check gex for celltype-specific trend
##################################################


source('../Functions/Seuart/Custom_theme.R')
source('../Functions/Seuart/BV_colorpalette.R')

#source('../BrainVar2-RNA/script/genemodule/Function_visu_temporalGEX_threedatasets.R')
source('../BrainVar2-RNA/script/genemodule/Function_visu_temporalGEX.R')


gn.sel <- setdiff(gn.sel4, unique(c(gn.sel1, gn.sel2, gn.sel3)))

pdf('result/fig3/N3_GO_compare_across_lineage/T4_synapseorganization_gene_compare_Pvalb_specificgenes_GEX.pdf',
    width = 4, height = 3.5)
lapply(gn.sel, function(gn.ofi){
  temporalGEX_donorcelltype(gn.ofi, sel.lineage = c('L2/3 IT', 'L6 IT', 'L6 CT','Pvalb', 'Lamp5'), facet = F, point = F)
  
})
dev.off()