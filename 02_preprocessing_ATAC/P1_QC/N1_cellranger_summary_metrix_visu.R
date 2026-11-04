##################################################
## Project: brainvar2 atac -- QC
## Script purpose: summary of sequencing and mapping metrix for all samples
## Date: 2023-11-20
## Author: Yuting Liu
##################################################


## Section: set env
##################################################
setwd("/gpfs/gibbs/pi/sestan/yl2699/BrainVar2-ATAC")


library(data.table)
library(tidyverse)

library(ggpubr)
library(ggrepel)
library(plyr)

load('../Functions/Seuart/prettyrainbow-colpalette.RData')

## Section: load input data
##################################################
# meta info
meta.df <- fread('data/BVar2_meta_lyt_Nov17.txt')

# summary folds
file.ls <- list.dirs(path = '/gpfs/gibbs/pi/sestan/SestanCommonData/BrainVar2/cellranger_output', recursive = F, full.names = F)
file.ls <- grep('HSB*|liml', file.ls, invert = T, value = T)
#file.ls <- grep('H466DFCm', file.ls, invert = T, value = T) # temporary, as the atac alignment for this sample is missing

# summary files
summary.df.ls <- file.ls %>% map(~{
  tmp <- fread(paste0('/gpfs/gibbs/pi/sestan/SestanCommonData/BrainVar2/cellranger_output/', .x, '/', .x, '_ATAC/outs/summary.csv'), sep = ',')
  return(tmp)
})

# merge into a summary metrix
summary.df <- do.call('rbind.fill', summary.df.ls)


## Section: add sample meta info
##################################################
colnames(summary.df) <- str_replace_all(colnames(summary.df), " |-", ".")
summary.df$Sample.ID <- str_replace_all(summary.df$Sample.ID, "_ATAC", "")
meta.df <- meta.df[match(summary.df$Sample.ID, meta.df$Sample.ID),]

df <- cbind(summary.df, meta.df[, c(3,4,10)])
df <- df[which(df$Period != 'NA'),]
df$Period <- factor(df$Period, levels = 2:15)
df$Estimated.number.of.cells <- as.numeric(df$Estimated.number.of.cells)


# subset potential bad libraries
#df.lq = df[which(df$Estimated.number.of.cells <= 1000  | df$Median.high.quality.fragments.per.cell <= 5000),]
#df.lq = df.lq[, c(1,4,5,14,15,25,8,9,10)]


#write.table(df, file = 'data/BVar2_ATAC_cellranger_summary_lyt_20231120.csv', sep = ',', row.names = F)
#write.table(df.lq, file = 'data/BVar2_ATAC_lowqualitylib_cellranger_summary_lyt_20231120.csv', sep = ',', row.names = F)


# period color
pal.period <- colorRampPalette(prettyrainbow)(14)
names(pal.period) <- 2:15

# theme for plotting
theme_custom <- theme(
  line = element_line(linewidth = 1),
  text = element_text(size = 8),
  legend.position = 'none',
  plot.title = element_text(hjust = 0.5),
  aspect.ratio = 1/1.3,
  axis.ticks = element_line(size = 0.8, linewidth = 0.8)
) 

## Section: visulization of sequencing and alignment QC metrix
##################################################

plotMeta <- function(df, col.sel){
  data_summary_collapsed <- function(x) {
    m <- mean(x)
    ymin <- m
    ymax <- m
    return(c(y=m,ymin=ymin,ymax=ymax))
  }
  data_summary <- function(x) {
    m <- mean(x)
    ymin <- m-sd(x)
    ymax <- m+sd(x)
    return(c(y=m,ymin=ymin,ymax=ymax))
  }
  
  g1 <- ggplot(df, aes_string(color = "Period", y = col.sel,  x = "Period")) +
    ggtitle(col.sel) + ylab('Number of Samples') +
    #geom_boxplot()
    #geom_bar(position="dodge", stat="identity", fill = NA, width = 0.8) +
    geom_point(position = position_dodge(width = .8),
               alpha = .8,
               size = 2) +
    stat_summary(
      geom = 'crossbar',
      fun.data = data_summary_collapsed,
      width = 0.4,
      aes(color = Period)
    ) +
   # stat_summary(
  #    geom = 'errorbar',
  #    fun.data = data_summary,
  #    width = 0.4,
  #    size = 1.2,
  #    aes(color = Period)
  #  ) +
    theme_bw() +
    theme_custom +
    #theme(panel.grid  = element_blank()) +
    scale_color_manual(values = pal.period) 
  
  g2 <- gghistogram(
    df,
    x = col.sel,
    fill = "#0073C2FF",
    color = "#0073C2FF",
    add = "median",
    rug = F
  ) +
    ggtitle(col.sel) + ylab('Number of Samples') +
    geom_text(aes(x = median(df[, col.sel]), y = +Inf),
              label = paste0('Median = ', median(df[, col.sel])),
              vjust = 2, size = 3) +
    #annotate(x=median(df[, col.sel]),y=+Inf,label=paste0('Median = ', median(df[, col.sel])),vjust=2,geom="label")
    theme_custom
  
  
  g3 <- ggdensity(
    df,
    x = col.sel,
    fill = "#0073C2FF",
    color = "#0073C2FF",
    add = "median",
    rug = T
  ) +
    ggtitle(col.sel) + ylab('Density of Samples') +
    geom_text(aes(x = median(df[, col.sel]), y = +Inf),
              label = paste0('Median = ', median(df[, col.sel])),
              vjust = 2, size = 3) +
    theme_custom
  
  print(g1)
  print(g2)
  print(g3)
}


pdf('results/N1_cellranger_summary_metrix_visu/ATAC_sequencing-mapping_QC-metrix_summary.pdf', width = 3.5, height = 3)
meta.sel = colnames(df)[c(4,5,14,15,25,8,9,10)]
meta.sel %>% map(~plotMeta(df = df, col.sel = .x))
dev.off()


pdf('results/N1_cellranger_summary_metrix_visu/ATAC_sequencing-mapping_QC-metrix_mean.raw.reads_summary_v2.pdf', width = 3.5, height = 3)
df.sub <- df[which(df$Mean.raw.read.pairs.per.cell < 0.5e06),]
plotMeta(df = df.sub, col.sel = "Mean.raw.read.pairs.per.cell")
dev.off()




## Section: 2D visu, perct of frag in cell VS TSS enrichment
##################################################
# colx, coly, column name for x and y 
# col, column name for point coloring
plotMeta2D <- function(df, colx, coly, col){
  
  ggplot(
    df,
    aes_string(x = colx, y = coly) )  +
    geom_point(aes_string(color = col, size = 2)) +
    scale_color_continuous(type = 'viridis') +
    theme_bw() +
    theme(
      line = element_line(linewidth = 1),
      text = element_text(size = 8),
      # legend.position = 'none',
      plot.title = element_text(hjust = 0.5),
      aspect.ratio = 1,
      axis.ticks = element_line(size = 0.8, linewidth = 0.8)
    ) 
}


df.lq = df[which(df$Fraction.of.high.quality.fragments.in.cells < 0.25 & df$TSS.enrichment.score < 2.5),]
df.hq = df[which(df$Fraction.of.high.quality.fragments.in.cells > 0.7 & df$TSS.enrichment.score > 7),]

colx = "Fraction.of.high.quality.fragments.in.cells"    
coly = "TSS.enrichment.score"  
col = "Estimated.number.of.cells"  

g1 <- plotMeta2D(df, colx, coly, col)
g2 <- plotMeta2D(df.lq, colx, coly, col)
g3 <- plotMeta2D(df.hq, colx, coly, col)

pdf('results/N1_cellranger_summary_metrix_visu/ATAC_sequencing-mapping_2D-QC-metrix_summary_v3.pdf', width = 4.5, height = 3.5)
g3
dev.off()



## Section: 2D visu, highlight specific samples 
##################################################
pdf('results/N1_cellranger_summary_metrix_visu/ATAC_sequencing-mapping_2D-QC-metrix_summary_allsamples_v2.pdf', width = 4.5, height = 3.5)

2:15 %>% map(~{
  index <- .x
  period <- paste0('Period', index)
  
  
  df$Period.sel <- 'Other'
  df$Period.sel[which(df$Period == index)] <- 'Selected'
  
  df$Number.cell <- df$Estimated.number.of.cells
  df$Number.cell[which(df$Period != index)] <- NA
  
  df$Sample.ID.sel <- ''
  df$Sample.ID.sel[which(df$Period == index)] <- df$Sample.ID[which(df$Period == index)]
  
  df$Sample.ID.sel2 <- ''
  df$Sample.ID.sel2[which(df$Period == index)] <- paste0(df$Sample.ID[which(df$Period == index)], '(', 
                                                        df$Estimated.number.of.cells[which(df$Period == index)], ')')
  
  colx = "Fraction.of.high.quality.fragments.in.cells"    
  coly = "TSS.enrichment.score"  
  col = "Number.cell"  
  
  
  g0 = ggplot(
    df,
    aes_string(x = colx, y = coly) )  +
    geom_point(aes(color = Period.sel), size= 1.5) +
    scale_color_manual(values = c('Other' = 'gray', 'Selected' = 'Red')) +
    ggtitle(period)+
    #scale_color_continuous(type = 'viridis') +
    geom_text_repel(aes_string(x = colx, y = coly),
                    label = df$Sample.ID.sel,
                    vjust = 2, size = 2, max.overlaps = 15) +
    theme_bw() +
    theme(
      line = element_line(linewidth = 1),
      text = element_text(size = 8),
      # legend.position = 'none',
      plot.title = element_text(hjust = 0.5),
      aspect.ratio = 1,
      axis.ticks = element_line(size = 0.8, linewidth = 0.8)
    ) 
  g1 = ggplot(
    df,
    aes_string(x = colx, y = coly) )  +
    geom_point(aes(color = Period.sel), size= 1.5) +
    scale_color_manual(values = c('Other' = 'gray', 'Selected' = 'Red')) +
    ggtitle(period)+
    #scale_color_continuous(type = 'viridis') +
    geom_text_repel(aes_string(x = colx, y = coly),
                    label = df$Sample.ID.sel2,
                    vjust = 2, size = 2, max.overlaps = 15) +
    theme_bw() +
    theme(
      line = element_line(linewidth = 1),
      text = element_text(size = 8),
      # legend.position = 'none',
      plot.title = element_text(hjust = 0.5),
      aspect.ratio = 1,
      axis.ticks = element_line(size = 0.8, linewidth = 0.8)
    ) 
  g2 = ggplot(
    df,
    aes_string(x = colx, y = coly) )  +
    geom_point(aes_string(color = col), size = 1.5) +
    scale_color_continuous(type = 'viridis', na.value='gray') +
    ggtitle(period)+
    geom_text_repel(aes_string(x = colx, y = coly),
                    label = df$Sample.ID.sel,
                    vjust = 2, size = 2, max.overlaps = 15) +
    theme_bw() +
    theme(
      line = element_line(linewidth = 1),
      text = element_text(size = 8),
      # legend.position = 'none',
      plot.title = element_text(hjust = 0.5),
      aspect.ratio = 1,
      axis.ticks = element_line(size = 0.8, linewidth = 0.8)
    ) 
  #grid.arrange(g0,g1, ncol = 2)
  print(g0)
  print(g1)
  print(g2)

})
dev.off()

