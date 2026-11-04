##################################################
## Project: bv
## Script purpose: go of trend
## Date: September 16, 2025
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")

library(Seurat)
library(SingleCellExperiment)
library(ArchR)
library(WGCNA)
library(hdWGCNA)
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

source('../Functions/Seuart/Custom_theme.R')
source('../Functions/Seuart/BV_colorpalette.R')

## Section: des
##################################################
# Aim: check the GO for all module genes and hub genes



## Section: load data
##################################################
celltype.sel <- c('L23IT', 'L4IT', 'L5IT', 'L6IT', 'L56NP', 'L6CT', 'L6b',
                  'Pvalb','Sst',  'Lamp5', 'Vip', 
                  'OPC', 'Astrocyte',  'Micro')

hub.ls <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')



## Section: check GO per cell type
##################################################

## clusterprofile enrich func per module
checkGO <- function(celltype, type = 'DOSE'){
  
  hub_df <- hub.ls[[celltype]]
  gene_sets <- split(hub_df$gene_name, f = hub_df$module)
  
  
  
  # Convert gene symbols to Entrez IDs for each set
  gene_entrez_sets <- lapply(gene_sets, function(genes) {
    bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID
  })
  names(gene_entrez_sets)
  
  
  # Perform GO enrichment analysis for each gene set
  gores.ls <- 1:length(gene_entrez_sets) %>% map(~{
    
    if(type == 'GO'){
      go.res <- enrichGO(
        gene = gene_entrez_sets[[.x]],
        OrgDb = org.Hs.eg.db,
        keyType = "ENTREZID",
        ont = "BP",  # Choose ontology: BP = Biological Process, CC = Cellular Component, MF = Molecular Function
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.05
      )
    }
    if(type == 'KEGG'){
      go.res <- enrichKEGG(gene         = gene_entrez_sets[[.x]],
                           organism     = 'hsa',
                           qvalueCutoff = 0.05)
    }
    if(type == 'DOSE'){
      go.res <- enrichDO(gene          = gene_entrez_sets[[.x]],
                    ont           = "HDO",
                    pvalueCutoff  = 0.05,
                    pAdjustMethod = "BH",
                    minGSSize     = 5,
                    maxGSSize     = 500,
                    qvalueCutoff  = 0.05,
                    readable      = TRUE)
     
    }
    
    
    
    return(go.res)
  })
  
  names(gores.ls) <- paste0('M', names(gene_sets))
  
  
  pdf(paste0('result/genemodule/N12_hubgene_GO_general/', celltype, '_top200genes_', type, '_bymodules.pdf'), width = 10, height = 10)
  1:length(gores.ls) %>% map(~{
    
    if(nrow(gores.ls[[.x]]) >0){
      g <- dotplot(gores.ls[[.x]], showCategory = 15) + 
        ggtitle(paste("GO Enrichment M", names(gores.ls)[.x] ))
      print(g)
      
      if(nrow(gores.ls[[.x]]) > 5){
        edox2 <- pairwise_termsim(gores.ls[[.x]])
        g2 <- treeplot(edox2)
        print(g2)
      }
      
    }
    
  })
  dev.off()
  
  
}





lapply(celltype.sel[-1], checkGO)


