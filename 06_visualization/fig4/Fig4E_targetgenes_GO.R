##################################################
## Project: bv
## Script purpose: get the target genes of given TFs per period, go enrichment
## Date: July 31, 2025
## Author: Yuting Liu
##################################################


## Section: Set Environment
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-ATAC")

library(data.table)
library(dplyr)
library(stringr)
library(clusterProfiler)
library(DOSE)
library(org.Hs.eg.db)
library(ggplot2)


## Section: GO of target genes given TF
##################################################

# Function to extract GRN target genes for a TF in a given period
get_targets_for_TF <- function(period, tf) {
  fread(paste0("../BrainVar2-ATAC/data/scenicplus/res_peakbyperiod/", period, "/outs/scplus_pipeline/Snakemake/eRegulon_direct.tsv")) %>%
    filter(str_detect(eRegulon_name, "\\+/\\+")) %>%
    dplyr::select(Gene, TF, eRegulon_name, importance_TF2G, regulation, rho_TF2G) %>%
    distinct() %>%
    filter(TF == tf) %>%
    pull(Gene) %>%
    unique()
}

get_targets_for_TF_topn <- function(period, tf, n = 20) {
  
  fread(
    paste0(
      "../BrainVar2-ATAC/data/scenicplus/res_peakbyperiod/",
      period,
      "/outs/scplus_pipeline/Snakemake/eRegulon_direct.tsv"
    )
  ) %>%
    filter(
      str_detect(eRegulon_name, "\\+/\\+"),
      TF == tf
    ) %>%
    group_by(Gene) %>%
    summarise(
      importance_TF2G = max(importance_TF2G, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    slice_max(
      order_by = importance_TF2G,
      n = n,
      with_ties = FALSE
    ) %>%
    pull(Gene)
}

hub.ls <- readRDS("../BrainVar2-RNA-V2/data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds")
celltype <- c("L23IT", "L4IT")
deg.ls <- do.call('rbind', hub.ls[celltype])
deg.ls <- split(deg.ls$gene_name, f = deg.ls$module)
gene.hub <- unique(c(deg.ls$T3, deg.ls$T4, deg.ls$T5))


gn.rarb = get_targets_for_TF('P10', 'RARB' )
gn.thrb = get_targets_for_TF('P10', 'THRB')

gn.shared <- intersect(c(gn.rarb, gn.thrb), gene.hub)


gn.rarb.top = get_targets_for_TF_topn('P10', 'RARB', 200 )
gn.thrb.top = get_targets_for_TF_topn('P10', 'THRB', 200)

## Section: GO enrichment
############################################################
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(dplyr)
library(ggplot2)
library(ggrepel)


  ## convert SYMBOL to ENTREZID
  gene.df <- bitr(
    geneID = gn.shared,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  )
  
  entrez <- unique(gene.df$ENTREZID)
  
  ## GO biological process
  ego <- enrichGO(
    gene          = entrez,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2,
    readable      = TRUE
  )
  
  ego.simple <- simplify(
    ego,
    cutoff      = 0.7,   ## semantic similarity
    by          = "p.adjust",
    select_fun  = min,
    measure     = "Wang"
  )
  
  ## Disease enrichment: DisGeNET
  ## install if needed:
  ## BiocManager::install("DOSE")
  library(DOSE)
  
  edis <- enrichDO(
    gene          = entrez,
    ont           = "HDO",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2,
    readable      = TRUE
  )
  
  plot_rank_enrich <- function(enrich_obj, title) {
    
    df <- as.data.frame(enrich_obj)
    
    if (nrow(df) == 0) {
      return(
        ggplot() +
          theme_void() +
          ggtitle(paste0(title, ": no significant terms"))
      )
    }
    
    df.plot <- df %>%
      arrange(p.adjust) %>%
      slice_head(n = top_n) %>%
      mutate(
        rank = row_number(),
        logFDR = -log10(p.adjust),
        Description = factor(Description, levels = rev(Description))
      )
    
    ggplot(df.plot, aes(x = rank, y = logFDR)) +
      geom_point() +
     # geom_point(aes(size = Count, color = logFDR), alpha = 0.85) +
      geom_text_repel(
        aes(label = Description),
        size = 3,
        max.overlaps = Inf,
        box.padding = 0.35,
        point.padding = 0.25,
        segment.color = "grey70"
      ) +
      scale_x_continuous(
        breaks = df.plot$rank,
        expand = expansion(mult = c(0.05, 0.25))
      ) +
      labs(
        title = title,
        x = "Rank of enriched term",
        y = expression(-log[10]("FDR")),
        size = "Gene count",
        color = expression(-log[10]("FDR"))
      ) +
      theme_classic(base_size = 12) +
      theme(
        plot.title = element_text(face = "bold"),
        axis.text.x = element_text(size = 9),
        aspect.ratio = 1/1.8
      )
  }
  
  top_n = 15
  p.go  <- plot_rank_enrich(ego,  "GO Biological Process")
  p.go.simple  <- plot_rank_enrich(ego.simple,  "GO Biological Process")
  p.dis <- plot_rank_enrich(edis, "Disease Ontology Enrichment")
  
#pdf('../BrainVar2-RNA-V2/result/fig4/N5_targetgenes_GO/RARBTHRB_T4T5_targetgenes_enrichment_pointplot_top_v3.pdf', width = 6, height = 6)
pdf('../BrainVar2-RNA-V2/result/fig4/N5_targetgenes_GO/THRB_top200targetgenes_P10_enrichment_pointplot.pdf', width = 6, height = 6)
p.go
p.go.simple
p.dis
dev.off()

#save(ego, edis, ego.simple, file = '../BrainVar2-RNA-V2/data/RA-TH-interaction/RARBTHRB_T4T5_targetgene_goenrichment.RData')
save(ego, edis, ego.simple, file = '../BrainVar2-RNA-V2/data/RA-TH-interaction/THRB_top200targetgenes_P10_goenrichment.RData')




load('data/RA-TH-interaction/RARBTHRB_T4T5_targetgene_goenrichment.RData')


df <- data.frame(ego.simple@result)
## keep selected columns
df.sub <- df[, c("ID", "Description", "geneID")]

## split gene list into long format
library(tidyverse)

df.long <- df.sub %>%
  separate_rows(geneID, sep = "/") %>%
  rename(gene = geneID)

## view
head(df.long)


library(openxlsx)

## create workbook
wb <- createWorkbook()

## add original df
addWorksheet(wb, "GO_results")
writeData(wb, "GO_results", df)

## add long-format df
addWorksheet(wb, "GO_genes_long")
writeData(wb, "GO_genes_long", df.long)

## save
saveWorkbook(
  wb,
  file = "data/RA-TH-interaction/RARBTHRB_T4T5_targetgene_GO_enrichment_results.xlsx",
  overwrite = TRUE
)



##################################################
## Section: try other visu
##################################################
load('data/RA-TH-interaction/RARBTHRB_T4T5_targetgene_goenrichment.RData')

library(GOSemSim)
library(org.Mm.eg.db)
library(enrichplot)

semData <- GOSemSim::godata(
  annoDb = "org.Mm.eg.db",
  ont = "BP",
  computeIC = FALSE
)

ego_sim <- enrichplot::pairwise_termsim(
  ego,
  method = "Wang",
  semData = semData,
  showCategory = 50
)

# Enrichment-map plot with clustered functional groups
library(enrichplot)
library(ggplot2)

p <- enrichplot::emapplot(
  ego_sim,
  showCategory = 20,
  layout = "kk",
  color = "p.adjust",
  size_category = 1,
  size_edge = 0.6,
  min_edge = 0.2,
  node_label = "category"
) +
  scale_color_gradient(
    low = "#D94848",
    high = "#2878B5",
    name = "p.adjust"
  ) +
  theme(
    legend.position = "right"
  )

p


ssplot(ego_sim, nCluster=5, showCategory = 20, node_label = 'category') + ggtitle("ssplot (nCluster=5)")

library(ggtree)
edox2 = ego_sim
p1 <- treeplot(edox2, cladelab_offset=8, tiplab_offset=.3, fontsize_cladelab =5) + 
  hexpand(.2)
p2 <- treeplot(edox2, cluster_method = "average", 
               cladelab_offset=14, tiplab_offset=.3, fontsize_cladelab =5, showCategory = 20) + 
  hexpand(.3)
aplot::plot_list(p1, p2, tag_levels='A', ncol=2)
