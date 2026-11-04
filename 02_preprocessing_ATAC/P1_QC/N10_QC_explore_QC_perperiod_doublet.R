##################################################
## Project: BrainVar2 scATAC --QC
## Script purpose: meta visu for merged by period
## Date: 2023-Nov-28
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
setwd("/gpfs/gibbs/pi/sestan/yl2699/BrainVar2-ATAC")

# data
library(ArchR)
library(Seurat)


# format
library(data.table)
library(tidyverse)

load('../Functions/Seuart/prettyrainbow-colpalette.RData')
source('../Functions/ArchR/ArchR-Code/R/ArrowUtils.R')
source('../Functions/ArchR/ArchR-Code/R/HiddenUtils.R')


## Section: load data
##################################################
projname <- 'P15_R0'
proj <- loadArchRProject(path = paste0('ArchRProj/mergebyPeriod/P15/', projname))




## Section: add meta info from scRNA-seq
##################################################
# retrieve rna meta info
if(length(grep('P4|P5|P6|P2|P3', projname)) == 0){
  meta.rna <- fread('/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/agg_files_10_2023/meta/sestan_level_0_cell_meta.csv')
  meta.rna <- meta.rna[, c(
    'cell_id',
    'sdf_score',
    'sdf_class',
    'class_clusterpred',
    'subclass_clusterpred',
    'library'
  )]
} else{
  meta.rna <- fread('/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/agg_files_10_2023/meta/sestan_period_4_5_6_level_0_cell_meta.csv')
  meta.rna <- meta.rna[, c(
    'cell_id',
    'sdf_score',
    'sdf_class'
  )]
}



# curated cell id name format
meta.rna$cell_id_curated <- str_replace_all(meta.rna$cell_id, '_', '#')
meta.rna$cell_id_curated <- paste0(meta.rna$cell_id_curated, '-1')

length(intersect(meta.rna$cell_id_curated, getCellNames(proj)))

meta.rna.order <- meta.rna[match(rownames(proj@cellColData), meta.rna$cell_id_curated),]
rownames(meta.rna.order) <- rownames(proj@cellColData)

proj@cellColData <- DataFrame(cbind(proj@cellColData, meta.rna.order))
proj$sdf_class <- mgsub::mgsub(proj$sdf_class, pattern = c(0,1), replacement = c('Singlet', 'Doublet'))



## Section: check cluster with doublets
##################################################
sel.meta <- c("sdf_class", paste0('Cluster_TileLSI_res.', seq(0.2, 1,0.2)), 'Sample')
df <- data.table(data.frame(proj@cellColData))
df <- df[, sel.meta, with = FALSE]
colnames(df)[1] <- 'DoubletPrediction'
df$DoubletPrediction[which(is.na(df$DoubletPrediction))] <- 'NA'
df$DoubletPrediction <- factor(df$DoubletPrediction, levels = rev(c('Doublet', 'Singlet', 'NA')))

pdf(paste0('results/N10_QC_explore_QC_perperiod_doublet/', projname, '_doublet_cluster_distribution_barplot.pdf'),
    width = 5, height = 3.5)
df[, 2:ncol(df)] %>% imap( ~ {
  freq1 <- df[, .N, keyby = .(.x, DoubletPrediction)]
  freq1[, total := sum(N), by = .(.x)]
  freq1[, ratio := N / total]
  
  linesize = .35
  fontsize = 8
  
  ggplot(freq1, aes(fill=DoubletPrediction, y=ratio, x= .x)) + 
    geom_bar(position="stack", stat="identity")+
    scale_fill_manual(values = c("Doublet" = 'red', "Singlet" = "darkgrey", 'NA' = 'lightgrey')) +
    ggtitle(.y) + xlab('Cluster') +
    scale_y_continuous(breaks = seq(0,1,0.1), expand = c(0,0), name = 'Percentage')+
    theme_bw()+
    RotatedAxis() +
    theme( panel.grid.major.x = element_blank(), 
           panel.grid.major.y = element_blank(),
           panel.grid.minor = element_blank(),
           strip.background = element_blank(),
           panel.border = element_rect(size = linesize),
           axis.ticks.x = element_blank(), 
           axis.text.x = element_text(size = 5),
           aspect.ratio = 2/3)
  
})
dev.off()



pdf(paste0('results/N10_QC_explore_QC_perperiod_doublet/', projname, '_sample_cluster_distribution_barplot.pdf'),
    width = 5, height = 3.5)
df[, 2:6] %>% imap( ~ {
  freq1 <- df[, .N, keyby = .(.x, Sample)]
  freq1[, total := sum(N), by = .(.x)]
  freq1[, ratio := N / total]
  
  linesize = .35
  fontsize = 8
  
  ggplot(freq1, aes(fill=Sample, y=ratio, x= .x)) + 
    geom_bar(position="stack", stat="identity")+
   # scale_fill_manual(values = c("Doublet" = 'red', "Singlet" = "darkgrey", 'NA' = 'lightgrey')) +
    ggtitle(.y) + xlab('Cluster') +
    scale_y_continuous(breaks = seq(0,1,0.1), expand = c(0,0), name = 'Percentage')+
    theme_bw()+
    RotatedAxis() +
    theme( panel.grid.major.x = element_blank(), 
           panel.grid.major.y = element_blank(),
           panel.grid.minor = element_blank(),
           strip.background = element_blank(),
           panel.border = element_rect(size = linesize),
           axis.ticks.x = element_blank(), 
           axis.text.x = element_text(size = 5),
           aspect.ratio = 2/3)
  
})
df[, 2:6] %>% imap( ~ {
  freq1 <- df[, .N, keyby = .( Sample, .x)]
  freq1[, total := sum(N), by = .(Sample)]
  freq1[, ratio := N / total]
  
  linesize = .35
  fontsize = 8
  
  ggplot(freq1, aes(fill=.x, y=ratio, x= Sample)) + 
    geom_bar(position="stack", stat="identity")+
    # scale_fill_manual(values = c("Doublet" = 'red', "Singlet" = "darkgrey", 'NA' = 'lightgrey')) +
    ggtitle(.y) + xlab('Cluster') +
    scale_y_continuous(breaks = seq(0,1,0.1), expand = c(0,0), name = 'Percentage')+
    theme_bw()+
    RotatedAxis() +
    theme( panel.grid.major.x = element_blank(), 
           panel.grid.major.y = element_blank(),
           panel.grid.minor = element_blank(),
           strip.background = element_blank(),
           panel.border = element_rect(size = linesize),
           axis.ticks.x = element_blank(), 
           axis.text.x = element_text(size = 5),
           aspect.ratio = 2/3)
  
})
dev.off()


## Section: validation of doublets
##################################################
doublet.cl <- c(9:11,17:20)
singlet.cl <-  setdiff(1:24, doublet.cl)
g1 <- plotGroups(
  ArchRProj = proj, 
  groupBy = "sdf_class", 
  colorBy = "cellColData", 
  name = 'log10(nFrags)',
  plotAs = "violin",
  alpha = 0.4,
  addBoxPlot = TRUE
) 

pal.cluster <- c(rep('Red', length(doublet.cl)), rep('grey', length(singlet.cl)))
names(pal.cluster) <-  paste0('C', c(doublet.cl, singlet.cl))

g2 <- plotGroups(
  ArchRProj = proj, 
  groupBy = "Cluster_TileLSI_res.0.8", 
  colorBy = "cellColData", 
  name = 'log10(nFrags)',
  plotAs = "violin",
  alpha = 0.4,
  addBoxPlot = TRUE
) + scale_fill_manual(values = pal.cluster) +
  scale_color_manual(values = pal.cluster) + 
  theme(legend.position = 'none')

pdf(paste0('results/N10_QC_explore_QC_perperiod_doublet/', projname, '_doublet_validation_nfrags_violin.pdf'), width = 4, height = 3)
g1
g2
dev.off()



## Section: validation of doublet by gene co-expression
##################################################
proj$cluster_tmp <- proj$class_clusterpred
proj$cluster_tmp[which(proj$Cluster_TileLSI_res.0.6 %in% paste0('C', c(5)))] <- 'OPC/Oligo.ExN'
proj$cluster_tmp[which(proj$Cluster_TileLSI_res.0.6 %in% paste0('C', c(4)))] <- 'Astro.ExN'
#proj$cluster_tmp[which(proj$Cluster_TileLSI_res.0.4 %in% paste0('C', c(2)))] <- 'OPC/Oligo.Microglia'
proj$cluster_tmp[which(proj$Cluster_TileLSI_res.0.6 %in% paste0('C', c(8)))] <- 'Microglia.ExN'
proj$cluster_tmp[which(proj$Cluster_TileLSI_res.0.6 %in% paste0('C', c(21)))] <- 'ExN.InN'

proj$cluster_tmp[which(proj$Cluster_TileLSI_res.0.6 %in% paste0('C', c(1,2)))] <- 'Astrocyte'
proj$cluster_tmp[which(proj$Cluster_TileLSI_res.0.6 %in% paste0('C', c(3)))] <- 'OPC/Oligo'
proj$cluster_tmp[which(proj$Cluster_TileLSI_res.0.6 %in% paste0('C', c(6)))] <- 'Microglia'

celltype.ls <- list('ExN vs InN'= c('ExN', 'ExN.InN', 'InN'),
                   'ExN vs Astrocyte' = c('ExN', "Astro.ExN" , 'Astrocyte'),
                  'ExN vs OPC/Oligo' = c('ExN', "OPC/Oligo.ExN" , "OPC/Oligo"),
                'EXN vs Microglia'  =  c('ExN', "Microglia.ExN" , "Microglia"))
               # 'OPC/Oligo vs Microglia'  =  c('OPC/Oligo', "OPC/Oligo.Microglia" , "Microglia"))
gene.ls <- list(mk[c(1,2)], mk[c(1,3)], mk[c(1,4)], mk[c(1,5)])

plotMKG <- function(i){
  celltype.sel <- celltype.ls[[i]]
  gene.sel <- gene.ls[[i]]
  title.sel <- names(celltype.ls)[i]
  
  gp.ls <- plotGroups(
    ArchRProj = proj[which(proj$cluster_tmp %in% celltype.sel)], 
    groupBy = "cluster_tmp", 
    colorBy = "GeneScoreMatrix", 
    name = gene.sel,
    plotAs = "violin",
    alpha = 0.4,
    addBoxPlot = TRUE, 
    baseSize = 8,
    groupOrder = celltype.sel, 
    title = title.sel
  ) 
  
  gp.ls <- lapply(gp.ls, function(gp){
    gp <- gp + RotatedAxis() + xlab('') + theme(plot.margin = unit(c(0.1, 0.1, 0, 0.1), "cm"))
    return(gp)
  })
  
  grid.arrange(grobs = gp.ls, ncol = 2)
}






pdf(paste0('results/N10_QC_explore_QC_perperiod_doublet/', projname, '_doublet_validation_GEX_violin.pdf'), width = 6, height = 3)
map(1:length(celltype.ls), plotMKG)
dev.off()

pdf(paste0('results/N10_QC_explore_QC_perperiod_doublet/', projname, '_doublet_meta.pdf'), width = 3.5, height = 3.5)

plotEmbedding(ArchRProj = proj,
              colorBy = "cellColData",
              name = 'cluster_tmp', 
              size = 0.01, 
              rastr = TRUE) + 
  theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"))
dev.off()
