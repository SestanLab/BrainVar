## Section: set env
##################################################
setwd("/gpfs/ycga/work/sestan/yl2699/BrainVar2-RNA-V2/")

library(Seurat)
library(SingleCellExperiment)
library(ArchR)
library(WGCNA)
library(hdWGCNA)
library(NetRep)


library(ggplot2)
library(dplyr)
library(paletteer)
library(gridExtra)
library(tidyverse)
library(patchwork)


source('../Functions/Seuart/Custom_theme.R')
source('../Functions/Seuart/BV_colorpalette.R')
pal.celltype['L23IT'] <- pal.celltype['L2/3 IT']
pal.celltype['L4IT'] <- pal.celltype['L4 IT']
pal.celltype['L5IT'] <- pal.celltype['L5 IT']
pal.celltype['L6IT'] <- pal.celltype['L6 IT']
pal.celltype['L56NP'] <- pal.celltype['L5/6 NP']
pal.celltype['L6CT'] <- pal.celltype['L6 CT']


source('../BrainVar2-RNA/script/genemodule/Function_visu_temporalGEX_threedatasets.R')
source('../BrainVar2-RNA/script/genemodule/Function_visu_temporalGEX.R')
combined.sc <- readRDS('../BrainVar2-RNA/data/gex-matrix/WangHerringMa_combined_humanPFC_celltypev2_lineagepseudobulk_seurat_D250325.rds')


## Section: des
##################################################
# Aim: check the celltype-specific trend genes



## Section: load data
##################################################
celltype1 <- 'L23IT'
celltype2 <- 'L6CT'

modules1 <- readRDS(paste0('data/genemodule/WGCNA_modules/', celltype1, '_mfuzzm10_seurat_wgcna_D250910.rds'))
modules2 <- readRDS(paste0('data/genemodule/WGCNA_modules/', celltype2, '_mfuzzm10_seurat_wgcna_D250910.rds'))

# load hub genes
hub.ls <- readRDS('data/genemodule/WGCNA_hubs/BV_mfuzzcluster_m10_hub200_D250910.rds')
hub.ls1 <- hub.ls$L23IT
hub.ls2 <- hub.ls$L6CT

hub.ls1 <- split(hub.ls1$gene_name, hub.ls1$module)
hub.ls2 <- split(hub.ls2$gene_name, hub.ls2$module)



# load differential patterning genes
patternRes <- readRDS(paste0('data/genemodule/tradseq_modeling/CompLineage/CompLineage_', celltype1, 'vs', celltype2, '_tradseq_fitgam_byperiod_patterntest.rds'))
patternRes <- patternRes[order(patternRes$waldStat, decreasing = T),]
patternRes <- patternRes[which(patternRes$p.adjust < 0.05),]
deg <- rownames(patternRes)
deg2 <- rownames(patternRes)[1:2000]



## Section: identify shared/specific genes
##################################################
library(VennDiagram)
library(ggVennDiagram)




pdf(paste0('result/genemodule/N16_celltype_specific_trends//Crosslineage_', celltype1, 'vs', celltype2, '_hub200_compare_venn_strict.pdf'),
    width = 3.5*4, height = 3.5)

paste0('T', 1:10) %>% map(~{
  mods <- .x
  hubs1 <- hub.ls1[[mods]]
  hubs2 <- hub.ls2[[mods]]
  
  
  comm.gn <- intersect(hubs1, hubs2)
  l23.sp <- setdiff(hubs1, comm.gn)
  l6.sp <- setdiff(hubs2, comm.gn)
  
  
  
  # Create the Venn diagram
  g0 <- ggVennDiagram(list('L23IT' = hubs1, 'L6CT' = hubs2, 'DEG' = deg), 
                      label_alpha = 0, category.names = c('L23IT', 'L6CT', 'DEG')) +
    scale_fill_gradient(low = "white", high = "skyblue") +
    theme_void() + ggtitle(mods)
  
  
  # filtering by deg
  comm.gn <- setdiff(comm.gn, deg)
  l23.sp <- intersect(l23.sp, deg2)
  l6.sp <- intersect(l6.sp, deg2)
  
  
  
  
  g1 <- temporalGEX_donorcelltype(comm.gn, facet = F, sel.lineage = c('L2/3 IT', 'L6 CT'), method = 'ms', gn.name = paste0(mods, ' shared'))
  g2 <- temporalGEX_donorcelltype(l23.sp, facet = F, sel.lineage = c('L2/3 IT', 'L6 CT'), method = 'ms', gn.name = paste0(mods, ' ', celltype1))
  g3 <- temporalGEX_donorcelltype(l6.sp, facet = F, sel.lineage = c('L2/3 IT', 'L6 CT'), method = 'ms', gn.name = paste0(mods, ' ', celltype2))
  
  
  grid.arrange(g0,g1,g2,g3, ncol = 4)
  
})

dev.off()


pdf(paste0('result/genemodule/N16_celltype_specific_trends//Crosslineage_', 
           celltype1, 'vs', celltype2, '_hub200_compare_gex_selectedTrends_V2.pdf'),
    width = 5*6, height = 3.5*25)
paste0('T', 1:5) %>% map(~{
  mods <- .x
  hubs1 <- hub.ls1[[mods]]
  hubs2 <- hub.ls2[[mods]]
  
  
  comm.gn <- intersect(hubs1, hubs2)
  l23.sp <- setdiff(hubs1, comm.gn)
  l6.sp <- setdiff(hubs2, comm.gn)
  
  # filtering by deg
  #comm.gn <- setdiff(comm.gn, deg)
  #l23.sp <- intersect(l23.sp, deg2)
  #l6.sp <- intersect(l6.sp, deg2)
  
  # for public dataset, subset genes 
  #comm.gn <- intersect(comm.gn, rownames(combined.sc))
  #l23.sp <- intersect(l23.sp, rownames(combined.sc))
  #l6.sp <- intersect(l6.sp, rownames(combined.sc))
  
  gp.ls1 <- comm.gn %>% map(~{
    g <- temporalGEX_donorcelltype(.x, facet = F, sel.lineage = c('L2/3 IT', 'L6 CT'))
    return(g)
  })
  
  gp.ls2 <- l23.sp %>% map(~{
    g <- temporalGEX_donorcelltype(.x, facet = F, sel.lineage = c('L2/3 IT', 'L6 CT'))
    return(g)
  })
  gp.ls3 <- l6.sp %>% map(~{
    g <- temporalGEX_donorcelltype(.x, facet = F, sel.lineage = c('L2/3 IT', 'L6 CT'))
    return(g)
  })
  
  
  grid.arrange(grobs = gp.ls1, ncol = min(length(gp.ls1), 6), nrow = 25, top = textGrob(paste0(mods, ' shared')))
  grid.arrange(grobs = gp.ls2, ncol = min(length(gp.ls2), 6), nrow = 25, top = textGrob(paste0(mods, ' ', celltype1)))
  grid.arrange(grobs = gp.ls3, ncol = min(length(gp.ls3), 6), nrow = 25, top = textGrob(paste0(mods, ' ', celltype2)))
  
  print(mods)
  
})

dev.off()



## Section: GEX for shared and cell type biased gene with BV and public dataset
##################################################
pdf(paste0('result/genemodule/N16_celltype_specific_trends//Crosslineage_', 
           celltype1, 'vs', celltype2, '_hub200_compare_gex_selectedTrends_V3.pdf'),
    width = 5*8, height = 3.5*50)
paste0('T', 1:5) %>% map(~{
  mods <- .x
  hubs1 <- hub.ls1[[mods]]
  hubs2 <- hub.ls2[[mods]]
  
  
  comm.gn <- intersect(hubs1, hubs2)
  l23.sp <- setdiff(hubs1, comm.gn)
  l6.sp <- setdiff(hubs2, comm.gn)
  
  # filtering by deg
  #comm.gn <- setdiff(comm.gn, deg)
  #l23.sp <- intersect(l23.sp, deg2)
  #l6.sp <- intersect(l6.sp, deg2)
  
  
  
  
  
  # Generate plots
  gp.ls1 <- comm.gn %>% map(~{
    g1 <- temporalGEX_donorcelltype(.x, facet = FALSE, sel.lineage = c('L2/3 IT', 'L6 CT'), gn.name = paste0(.x, ' BV'))
    
    g2 <- if (.x %in% rownames(combined.sc)) {
      temporalGEX_donorcelltype(.x, facet = FALSE, sel.lineage = c('L2/3 IT', 'L6 CT'), combined = combined.sc, gn.name = paste0(.x, ' Public'))
    } else {
      ggplot()
    }
    
    return(list(g1 = g1, g2 = g2))
  })
  
  # Flatten into a single list of plots
  gp.ls1 <- flatten(gp.ls1)
  
  
  gp.ls2 <- l23.sp %>% map(~{
    g1 <- temporalGEX_donorcelltype(.x, facet = FALSE, sel.lineage = c('L2/3 IT', 'L6 CT'), gn.name = paste0(.x, ' BV'))
    
    g2 <- if (.x %in% rownames(combined.sc)) {
      temporalGEX_donorcelltype(.x, facet = FALSE, sel.lineage = c('L2/3 IT', 'L6 CT'), combined = combined.sc, gn.name = paste0(.x, ' Public'))
    } else {
      ggplot()
    }
    
    return(list(g1 = g1, g2 = g2))
  })
  
  # Flatten into a single list of plots
  gp.ls2 <- flatten(gp.ls2)
  
  
  
  
  gp.ls3 <- l6.sp %>% map(~{
    g1 <- temporalGEX_donorcelltype(.x, facet = FALSE, sel.lineage = c('L2/3 IT', 'L6 CT'), gn.name = paste0(.x, ' BV'))
    
    g2 <- if (.x %in% rownames(combined.sc)) {
      temporalGEX_donorcelltype(.x, facet = FALSE, sel.lineage = c('L2/3 IT', 'L6 CT'), combined = combined.sc, gn.name = paste0(.x, ' Public'))
    } else {
      ggplot()
    }
    
    return(list(g1 = g1, g2 = g2))
  })
  
  # Flatten into a single list of plots
  gp.ls3 <- flatten(gp.ls3)
  
  
  
  grid.arrange(grobs = gp.ls1, ncol = min(length(gp.ls1), 8), nrow = 50, top = textGrob(paste0(mods, ' shared')))
  grid.arrange(grobs = gp.ls2, ncol = min(length(gp.ls2), 8), nrow = 50, top = textGrob(paste0(mods, ' ', celltype1)))
  grid.arrange(grobs = gp.ls3, ncol = min(length(gp.ls3), 8), nrow = 50, top = textGrob(paste0(mods, ' ', celltype2)))
  
  print(mods)
  
})
dev.off()



gp.ls <- rownames(patternRes)[1:200] %>% map(~{
  g <- temporalGEX_donorcelltype(.x, facet = F, sel.lineage = c('L2/3 IT', 'L6 CT'))
  return(g)
})

pdf(paste0('result/genemodule/N16_celltype_specific_trends//Crosslineage_', 
           celltype1, 'vs', celltype2, '_diffTrendGenes_top200.pdf'),
    width = 5*5, height = 3.5*40)
grid.arrange(grobs = gp.ls, ncol = 5)
dev.off()









## Section: go for difftrend gene
##################################################
mods <- 'M4'
hubs1 <- hub.ls1[[mods]]
hubs2 <- hub.ls2[[mods]]


comm.gn <- intersect(hubs1, hubs2)
l23.sp <- setdiff(hubs1, comm.gn)
l6.sp <- setdiff(hubs2, comm.gn)

# filtering by deg
comm.gn <- setdiff(comm.gn, deg)
l23.sp <- intersect(l23.sp, deg2)
l6.sp <- intersect(l6.sp, deg2)

gene.ls <- list('shared' = comm.gn, 'L23' = l23.sp, 'L6CT' = l6.sp)

# Convert gene symbols to Entrez IDs for each cell type
gene_list_per_cell_type <- lapply(gene.ls, function(genes) {
  entrez_ids <- bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  return(entrez_ids$ENTREZID)
})

# Remove cell types with no valid Entrez IDs
gene_list_per_cell_type <- gene_list_per_cell_type[!sapply(gene_list_per_cell_type, is.null)]

go.res.ls <- gene_list_per_cell_type %>% map(~{
  go.res <- enrichGO(
    gene = .x,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    # Choose ontology: BP = Biological Process, CC = Cellular Component, MF = Molecular Function
    pvalueCutoff = 0.05
  )
  
  return(go.res)
})


go.res <- go.res.ls$L6CT
barplot(go.res)
ego <- go.res
ego <- clusterProfiler::simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)
ego = setReadable(ego, "org.Hs.eg.db", "ENTREZID")
cnetplot(ego, showCategory = 10) 




## Section: axon guidance 
##################################################
gn.sel <- c('NTN1', 'NTN2', 'NTN4', 
            'DCC', 'UNC5A', 'UNC5B', 'UNC5D', 'NEO1',
            'SLIT1', 'SLIT2', 'SLIT3', 'ROBO1', 'ROBO2', 'ROBO3', 'ROBO4',
            grep('SEMA', rownames(combined1), value = T), 
            'NRP1', 'NRP2', 'PLXNA1', 'PLXNA2', 'PLXNA3', 'PLXNA4','PLXNB1', 'PLXNB2', 'PLXNB3',
            'PLXNC1', 'PLXND1', 
            'EFNA1', 'EFNA2', 'EFNA3', 'EFNA4', 'EFNA5', paste0('EPHA',c(1:8,10)),
            'EFNB1', 'EFNB2', 'EFNB3', paste0('EPHB', 1:6),
            'L1CAM', 'CHL1', 'NRCAM', 'NFASC', 'NCAM1', paste0('CNTN',1:6), 'CASPR', 'CNTNAP2')


intersect(gn.sel, deg2)


library(clusterProfiler)
library(org.Hs.eg.db)

# Define the GO term for axon guidance
go_term <- "GO:0007411"

# Ion channel activity GO term
go_term <- "GO:0005216"

# neurotransmitter receptor
go_term <- "GO:0030594"

# neurotransmitter seceretion
go_term <- 'GO:0007269'

# neurotransmitter uptake
go_term <- 'GO:0001504'

go_term <- c('GO:0042420', 'GO:0006581', 'GO:0001963', 'GO:0001695', 'GO:0035249')

# Get ENTREZ gene IDs annotated to this GO term

go.df <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = go_term,
  columns = c("SYMBOL", "GENENAME"),
  keytype = "GOALL"
)

# View result
head(go.df)

# functional genes
go.df <- go.df[, c(1,3,4,5)]
go.df <- go.df[!duplicated(go.df$SYMBOL),]
go.df$ML23 <- modules1$module[match(go.df$SYMBOL, modules1$gene_name)]
go.df$ML6 <- modules2$module[match(go.df$SYMBOL, modules2$gene_name)]
go.df <- go.df[order(go.df$ML23),]
go.df <- go.df[which(go.df$SYMBOL %in% deg2),]
#go.df <- go.df[which(go.df$ML23 %in% paste0('M', c(4,2,3,8,6)) | go.df$ML6 %in% paste0('M', c(4,2,3,8,6))),]



gp.ls <- 1:nrow(go.df) %>% map(~{
  g <- temporalGEX_donorcelltype(go.df$SYMBOL[.x], facet = F, sel.lineage = c('L2/3 IT', 'L6 CT'), method = 'avg', addperiod = F) + 
    ggtitle(paste0(go.df$SYMBOL[.x], " ", go.df$ML23[.x], " ", go.df$ML6[.x]))
  return(g)
})

pdf(paste0('result/genemodule/N18_celltype_specific_trends/Crosslineage_', celltype1, 'vs', celltype2, 
           '_diffTrendGenes_hub200_strict_neurotransmittemetabolism.pdf'),
    width = 5*5, height = 3.5*ceiling(length(gp.ls)/5))
grid.arrange(grobs = gp.ls, ncol = 5)
dev.off()



## Section: get heatmap for diffTrend genes
##################################################
gn.sel <- c('EPHA3', 'EPHB1', 'NEO1', 'PTK7', 'LHX2', 'EPHA4', 'NOTCH2', 'UNC5C', 'SEMA5A', 'SLIT2',
             'BCL11B', 'NECTIN1', 'CNTN6', 'LGR6', 'NRP1', 'EMB', 'SEMA5B',  'UNC5D', 'SEMA3E')
gn.sel <- c('GABRA2', 'GRM1', 'GRIA4', 'GRIK4', 'GLRA3', 'HTR2A',  'TRPC3', 'KCNG1', 'TMC3','MEF2C',
            'GRM4', 'SLC24A3', 'KCNMB4', 'KCNH4', 'KCNJ2', 'HTR3B','SLC17A6', 'UNC13B', 'KCNH4' )

gn.sel <- intersect(gn.sel, rownames(combined.sc))
gp.ls <- gn.sel %>% map(~{
  g <- temporalGEX_donorcelltype(.x, facet = F, sel.lineage = c('L2/3 IT', 'L6 CT'), 
                                 method = 'avg', addperiod = F, combined = combined1)
  return(g)
})
grid.arrange(grobs = gp.ls, ncol = 4)

# bulk by period
combined.tmp1 <- subset(combined1, subset = lineage == 'L2/3 IT')
combined.l23 <- AggregateExpression(combined.tmp1, group.by = 'period', return.seurat = T)
combined.l23 <- NormalizeData(combined.l23)


combined.tmp2 <- subset(combined1, subset = lineage == 'L6 CT')
combined.l6 <- AggregateExpression(combined.tmp2, group.by = 'period', return.seurat = T)
combined.l6 <- NormalizeData(combined.l6)

# heatmap

# Extract normalized data (usually log-normalized)
combined.l23 <- ScaleData(combined.l23, features = gn.sel)
exp.mat.l23 <- GetAssayData(combined.l23, assay = "RNA", slot = "scale.data")[gn.sel, ]
exp.mat.l23 <- exp.mat.l23[,match(paste0('g',3:15), colnames(exp.mat.l23))]
colnames(exp.mat.l23) <- paste0('P',3:15)

combined.l6 <- ScaleData(combined.l6, features = gn.sel)
exp.mat.l6 <- GetAssayData(combined.l6, assay = "RNA", slot = "scale.data")[gn.sel, ]
exp.mat.l6 <- exp.mat.l6[,match(paste0('g',3:15), colnames(exp.mat.l6))]
colnames(exp.mat.l6) <- paste0('P',3:15)


library(ComplexHeatmap)


# Draw heatmap
g1 <- Heatmap(
  #as.matrix(exp.mat.l23)[c( 19, 11,  2,  4,  1,  3, 15,  5, 18, 8,  7,  9,  6, 10, 12, 14, 17, 13,16),], # order of axon guidance genes
  as.matrix(exp.mat.l23)[c(7,10,9,17,12,rev(c(18, 13, 16,  6,  2,  4, 15,  5, 14, 19,  3,  8,  1, 11))),],
  name = "L2/3 IT",
  show_column_names = TRUE,
  cluster_columns = FALSE, 
  column_names_rot = 45,
  cluster_rows = FALSE,
  show_row_names = TRUE,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 10),
  col = rev(paletteer_c("grDevices::Reds 2", 30))
)

g2 <- Heatmap(
  #as.matrix(exp.mat.l6)[c(19, 11,  2,  4,  1,  3, 15,  5, 18, 8,  7,  9,  6, 10, 12, 14, 17, 13,16),],
  as.matrix(exp.mat.l6)[c(7,10,9,17,12,rev(c(18, 13, 16,  6,  2,  4, 15,  5, 14, 19,  3,  8,  1, 11))),],
  name = "L6 CT",
  show_column_names = TRUE,
  cluster_columns = FALSE,
  column_names_rot = 45,
  cluster_rows = FALSE,
  show_row_names = FALSE,
  row_names_gp = gpar(fontsize = 10),
  col = rev(paletteer_c("grDevices::Blues 3", 30))
)
g1+g2


pdf('result/genemodule/N18_celltype_specific_trends/Crosslineage_L23ITvsL6CT_diffTrendGenes_neurotransmitter_casegene_heatmap.pdf', width = 5, height = 4)
g1+g2
dev.off()



## Section: load axon guidance cues/receptor, trans-synapse interactions
##################################################
gene.df <- read.csv('data/genemodule/axon_guidance_genes.csv')
gene.df <- gene.df$Gene



pdf(paste0('result/genemodule/N16_celltype_specific_trends//Crosslineage_', 
           celltype1, 'vs', celltype2, '_hub200_compare_gex_selectedTrends_axonguidance_cuereceptor.pdf'),
    width = 5*4, height = 3.5*4)
paste0('T', 1:5) %>% map(~{
  mods <- .x
  hubs1 <- hub.ls1[[mods]]
  hubs2 <- hub.ls2[[mods]]
  
  
  comm.gn <- intersect(hubs1, hubs2)
  l23.sp <- setdiff(hubs1, comm.gn)
  l6.sp <- setdiff(hubs2, comm.gn)
  
 
  comm.gn <- intersect(comm.gn, gene.df)
  l23.sp <- intersect(l23.sp, gene.df)
  l6.sp <- intersect(l6.sp, gene.df)
  
  
  # Generate plots
  if(length(comm.gn) > 0){
    gp.ls1 <- comm.gn %>% map(~{
      g1 <- temporalGEX_donorcelltype(.x, facet = FALSE, sel.lineage = c('L2/3 IT', 'L6 CT'), gn.name = paste0(.x, ' BV'))
      
      g2 <- if (.x %in% rownames(combined.sc)) {
        temporalGEX_donorcelltype(.x, facet = FALSE, sel.lineage = c('L2/3 IT', 'L6 CT'), combined = combined.sc, gn.name = paste0(.x, ' Public'))
      } else {
        ggplot()
      }
      
      return(list(g1 = g1, g2 = g2))
    })
    # Flatten into a single list of plots
    gp.ls1 <- flatten(gp.ls1)
  }else{gp.ls1 = list(ggplot())}

  
  
  if(length(l23.sp) > 0){
    gp.ls2 <- l23.sp %>% map(~{
      g1 <- temporalGEX_donorcelltype(.x, facet = FALSE, sel.lineage = c('L2/3 IT', 'L6 CT'), gn.name = paste0(.x, ' BV'))
      
      g2 <- if (.x %in% rownames(combined.sc)) {
        temporalGEX_donorcelltype(.x, facet = FALSE, sel.lineage = c('L2/3 IT', 'L6 CT'), combined = combined.sc, gn.name = paste0(.x, ' Public'))
      } else {
        ggplot()
      }
      
      return(list(g1 = g1, g2 = g2))
    })
    
    # Flatten into a single list of plots
    gp.ls2 <- flatten(gp.ls2)
  }else{
    gp.ls2 = list(ggplot())
  }
  

  
  
  
  
  if(length(l6.sp) > 0){
    gp.ls3 <- l6.sp %>% map(~{
      g1 <- temporalGEX_donorcelltype(.x, facet = FALSE, sel.lineage = c('L2/3 IT', 'L6 CT'), gn.name = paste0(.x, ' BV'))
      
      g2 <- if (.x %in% rownames(combined.sc)) {
        temporalGEX_donorcelltype(.x, facet = FALSE, sel.lineage = c('L2/3 IT', 'L6 CT'), combined = combined.sc, gn.name = paste0(.x, ' Public'))
      } else {
        ggplot()
      }
      
      return(list(g1 = g1, g2 = g2))
    })
    # Flatten into a single list of plots
    gp.ls3 <- flatten(gp.ls3)
  }else{
    gp.ls3 <- list(ggplot())
  }
  
 
  
  
  
  grid.arrange(grobs = gp.ls1, ncol = min(length(gp.ls1), 4), nrow = 4, top = textGrob(paste0(mods, ' shared')))
  grid.arrange(grobs = gp.ls2, ncol = min(length(gp.ls2), 4), nrow = 4, top = textGrob(paste0(mods, ' ', celltype1)))
  grid.arrange(grobs = gp.ls3, ncol = min(length(gp.ls3), 4), nrow = 4, top = textGrob(paste0(mods, ' ', celltype2)))
  
  print(mods)
  
})
dev.off()
