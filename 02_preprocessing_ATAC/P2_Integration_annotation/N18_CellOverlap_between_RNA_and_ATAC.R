##################################################
## Project: BrainVar2 ATAC --QC
## Script purpose: cell overlap btw RNA and ATAC
## Date: 2023-Nov-29 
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

# plot
library(ggvenn)

load('../Functions/Seuart/prettyrainbow-colpalette.RData')

## Section: load data
##################################################
# retrieve rna meta info
meta.rna <- fread('/gpfs/gibbs/pi/sestan.ycga/an738/single_cell_scripts/by_project/BrainVar/agg_files_10_2023/meta/sestan_level_2_meta.csv')
meta.rna <- meta.rna[, c('cell_id',
                         'class_clusterpred',
                         'subclass_clusterpred',
                         'library')]

meta.rna <- readRDS('~/ycga_work/BrainVar2-RNA/data/integrate-by-period-D240507/Int_P3-P15_mnn_meta_D240515.rds')
meta.rna$sdf_score <- meta.rna$prenatal_sdf_score
meta.rna$sdf_class <- meta.rna$prenatal_sdf_class
meta.rna <- meta.rna[, c(
  'cell_id',
  'sdf_score',
  'sdf_class',
  'celltype_v1',
  'majorclass_v1',
  'library'
)]
# curated cell id name format
meta.rna$cell_id_curated <- str_replace_all(meta.rna$cell_id, '_', '#')
meta.rna$cell_id_curated <- paste0(meta.rna$cell_id_curated, '-1')


# retrieve atac meta info
projname <-  "P7_R2_filterdoublet-lowquality"
proj <- loadArchRProject(path = paste0('ArchRProj/mergebyPeriod/P7/', projname))





## Section: statistics for cell overlap
##################################################
sample.ls <- unique(proj$Sample)

cellVenn <- function(sample){
  ggvenn(data = list('ATAC cells' = rownames(proj@cellColData)[which(proj$Sample == sample)], 
                     'RNA cells' = meta.rna$cell_id_curated[which(meta.rna$library == sample)]),
         # fill_color = c("#0073C2FF", "#EFC000FF", "#868686FF", "#CD534CFF"),
         stroke_size = 0.5, set_name_size = 4
  ) + ggtitle(sample)
}


pdf(paste0('results/N18_CellOverlap_between_RNA_and_ATAC/', projname, '_celloverlap_btw_RNA-ATAC_venn.pdf'), width = 4, height = 3)
map(sample.ls, cellVenn)
dev.off()




## Section: calculate
##################################################
df.ls <- sample.ls %>% map(~{
  vec.atac <-  rownames(proj@cellColData)[which(proj$Sample == .x)]
  vec.rna <-  meta.rna$cell_id_curated[which(meta.rna$library == .x)]
  vec.total <- unique(c(vec.atac, vec.rna))
  n.total <- length(vec.total)
  n.atac <- length(setdiff(vec.atac, vec.rna))/n.total
  n.rna <- length(setdiff(vec.rna, vec.atac))/n.total
  n.comm <- length(intersect(vec.rna, vec.atac))/n.total
  return(c(n.atac, n.comm, n.rna))

    
})

df <-  data.frame(do.call('rbind', df.ls))
colnames(df) <- c('ATAC', 'Common', 'RNA')
rownames(df) <- sample.ls
df$Sample <- sample.ls

df <- melt(df)
df$variable <- factor(df$variable, level = rev(c('Common', 'RNA', 'ATAC')))


linesize = 1

g = ggplot(df, aes(fill=variable, y=value, x= Sample)) + 
  geom_bar(position="stack", stat="identity")+
  scale_fill_manual(values = prettyrainbow[c(1,4,2)]) +
  ggtitle('Cell overlap') + xlab('Sample') +
  scale_y_continuous(breaks = seq(0,1,0.1), expand = c(0,0), name = 'Percentage')+
  theme_bw()+
  RotatedAxis() +
  theme( panel.grid.major.x = element_blank(), 
         panel.grid.major.y = element_blank(),
         panel.grid.minor = element_blank(),
         strip.background = element_blank(),
         panel.border = element_rect(size = linesize),
         axis.ticks.x = element_blank(), 
         axis.text.x = element_text(size = 8),
         aspect.ratio = 0.5)

pdf(paste0('results/N18_CellOverlap_between_RNA_and_ATAC/', projname, '_celloverlap_btw_RNA-ATAC_barplot.pdf'), width = 4.5, height = 3)
g
dev.off()
