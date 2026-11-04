##################################################
## Project: Brainvar2 ATAC--QC
## Script purpose: explore the nFrags and TSS enrichment score distribution
## Date: 2023-Nov-22 
## Author: Yuting Liu
##################################################




## Section: set env
##################################################
setwd("/gpfs/gibbs/pi/sestan/yl2699/BrainVar2-ATAC")

# process
library(ArchR)

# format
library(tidyverse)
library(data.table)

# plot
library(ggpubr)
load('../Functions/Seuart/prettyrainbow-colpalette.RData')




## Section: load meta data and QC metrix
##################################################
period = 'P2'
# sample id
dir.ls <- list.dirs(path = paste0('QualityControl/', period), full.names = F)[-1]
sampleid.ls <- str_remove_all(dir.ls, '\\..*')


# QC metrix
qc.df.ls <- sampleid.ls %>% map(~{
  inputfile <- paste0('QualityControl/', period, '/',.x, '/',.x,'-Pre-Filter-Metadata.rds')
  tmp <- data.frame(readRDS(inputfile))
  tmp$SampleID <- .x
  tmp$log10nFrags <- log10(tmp$nFrags +1)
  #tmp$Period <- meta.df$Period[match(.x, meta.df$Sample.ID)]
  return(tmp)
})

names(qc.df.ls) <- sampleid.ls




## Section: 2D QC visu
##################################################
plot2DQC <- function(Metadata, SampleID, filterFrags = 1000, filterTSS = 4){
  Metadata$Keep <-
    1 * (Metadata$nFrags >= filterFrags &
           Metadata$TSSEnrichment >= filterTSS)
  
  ggtitle <- sprintf(
    "%s\n%s\n%s",
    paste0(SampleID, "\nnCells Pass Filter = ", sum(Metadata$Keep)),
    paste0("Median Frags = ", median(Metadata$nFrags[Metadata$Keep ==
                                                       1])),
    paste0("Median TSS Enrichment = ", median(Metadata$TSSEnrichment[Metadata$Keep ==
                                                                       1]))
  )
  

  Metadata <- Metadata[which(Metadata$nFrags > filterFrags), ]
  g2 <-  ggPoint(
    x = pmin(log10(Metadata$nFrags), 5) + rnorm(length(Metadata$nFrags), sd = 0.00001),
    y = Metadata$TSSEnrichment + rnorm(length(Metadata$nFrags), sd = 0.00001),
    colorDensity = TRUE,
    xlim = c(2.5, 5),
    ylim = c(0, max(Metadata$TSSEnrichment) * 1.05),
    baseSize = 8,
    continuousSet = "sambaNight",
    xlabel = "Log 10 (Unique Fragments)",
    ylabel = "TSS Enrichment",
    title = ggtitle,
    rastr = TRUE
  ) +
    theme(plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    geom_hline(yintercept = filterTSS,
               lty = "dashed",
               size = 0.25) +
    geom_vline(xintercept = log10(filterFrags),
               lty = "dashed",
               size = 0.25)
  return(g2)
  
}


gp.ls <- 1:length(qc.df.ls) %>% map(~plot2DQC(Metadata = qc.df.ls[[.x]], names(qc.df.ls)[[.x]]))



pdf(paste0("results/N4_QC-test_nFrags-TSS_distribution/QC_TSS-nFrags-densityplot_", period, ".pdf"),width=4*3, height=4*2)
grid.arrange(grobs = gp.ls, ncol = 3)
#grid.arrange(grobs = gp.ls[10:18], ncol = 3)
#grid.arrange(grobs = gp.ls[19:27], ncol = 3)
dev.off()

