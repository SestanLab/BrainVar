##################################################
## Project: BrainVar2 scATAC --QC
## Script purpose: check cell type annotation consistence based on ATAC and RNA
## Date: 2023-Nov-28
## Author: Yuting Liu
##################################################



## Section: set env
##################################################
setwd("/gpfs/gibbs/pi/sestan/yl2699/BrainVar2-ATAC")

# data
library(ArchR)


# format
library(data.table)
library(tidyverse)

library(cowplot)
library(networkD3)
library(htmlwidgets)

load('../Functions/Seuart/prettyrainbow-colpalette.RData')
source('../Functions/Seuart/Custom_theme.R')

## Section: load data
##################################################
proj <- loadArchRProject(path = 'ArchRProj/mergebyPeriod/P12-filterdoublet-lowquality/')




## Section: sankey plot
##################################################
meta <- proj@cellColData
#meta <- meta[-which(is.na(meta$majorclass.rna)),]
vec1 <- paste0('ATAC_', meta$majorclass.atac)
vec2 <- paste0('RNA_', meta$majorclass.rna)






my_confusion_matrix <- function(ori, prd){
  require(dplyr)
  cross.validation.filt <- tibble(ori = ori, prd = prd) %>% dplyr::count(ori, prd) %>% tidyr::spread(key = prd, value = n)
  cross.validation.filt[is.na(cross.validation.filt)] <- 0
  cross.validation.filt <- cross.validation.filt %>% tidyr::gather(key = "prd", value = "value", -ori) %>% filter(value > 0)
  return(cross.validation.filt)
}



confusion_matrix <- my_confusion_matrix(ori = vec1, prd = vec2)

# ndoes
nodes <- data.frame(name = unique(c(vec1, vec2)), stringsAsFactors = FALSE)
nodes <- tibble(name = unique(c(vec1, vec2)),
                target = grepl('ATAC_', name))

# node id 
confusion_matrix$IDori=match(confusion_matrix$ori, nodes$name)-1 
confusion_matrix$IDprd=match(confusion_matrix$prd, nodes$name)-1

#nodes$name <- sub('^.*_', '', nodes$name)

# color



my_color <- 'd3.scaleOrdinal() .domain(["O_RG-1", "O_RG-2",  "O_Cycling", "O_IP", 
"O_Ex-1", "O_Ex-2", "O_Ex-3", "O_Ex-4",
"O_InCGE", "O_InMGE", "O_OPC", "O_Mic", "O_End", "O_Per",
"O_Cyc-RG", "O_Cyc-IP", "O_In", "O_VLMC",

"P_RG-1", "P_RG-2",  "P_Cycling", "P_IP", 
"P_Ex-1", "P_Ex-2", "P_Ex-3", "P_Ex-4",
"P_InCGE", "P_InMGE", "P_OPC", "P_Mic", "P_End", "P_Per",
"P_Cyc-RG", "P_Cyc-IP", "P_In", "P_VLMC"]) .range(["#DC3838", "#EC6325", "#F6A22B", "#F8CB31",
"#B2C224", "#7BA854", "#448E85", "#0D74B6", 
"#916848", "#f5b390", "#8966A9", "#BABABA", "#e0598b", "#9c8847",
"#F2AD32", "#F8CB31", "#f5b390", "#342739",
"#DC3838", "#EC6325", "#F6A22B", "#F8CB31",
"#B2C224", "#7BA854", "#448E85", "#0D74B6", 
"#916848", "#f5b390", "#8966A9", "#BABABA", "#e0598b", "#9c8847",
"#F2AD32", "#F8CB31", "#f5b390", "#342739"
])'

my_color <- 'd3.scaleOrdinal() .domain(["ATAC_ExN" ,"ATAC_InN", "ATAC_OPC", "ATAC_Astro",
"ATAC_Micro/Immune", "ATAC_Endo/PC/VLMC" ,
"RNA_ExN" ,"RNA_InN", "RNA_OPC", "RNA_Astro",
"RNA_Micro/Immune", "RNA_Endo/PC/VLMC" ]).range([
"#3FA4D9",    "#B2C224",    "#F8CB31" ,   "#F6A22B" ,   "#EC6325" ,   "#8966A9" ,   "#DC3838" ,
"#3FA4D9" ,   "#B2C224" ,   "#F8CB31" ,   "#F6A22B"  ,  "#EC6325"  ,  "#8966A9",    "#DC3838" 
])'


# plot
sn <- sankeyNetwork(Links = confusion_matrix, Nodes = nodes, 
                    colourScale = my_color,
                    Source = "IDori", Target = "IDprd",
                    Value = "value", NodeID = "name", 
                    sinksRight=FALSE, nodeWidth=40, fontSize=20, nodePadding=20)


sn$x$nodes$target <- nodes$target

sn <- onRender(sn,
               '
  function(el) {
    d3.select(el)
      .selectAll(".node text")
      .filter(d => d.target)
      .attr("x", -6)
      .attr("text-anchor", "end");
  }
  '
)

# save results 
outprefix = 'results/N16_Annotation_consistence_RNA_and_ATAC/P12-filterdoublet-lowquality_majorclass_consistence_RNA-vs-ATAC_'
saveNetwork(sn, paste0(outprefix, 'sankeyplot.html'))



# plot without node name
sn1 <- sankeyNetwork(Links = confusion_matrix, Nodes = nodes,
                     Source = "IDori", Target = "IDprd",
                     Value = "value", NodeID = "name", 
                     sinksRight=FALSE, 
                     colourScale=my_color, 
                     nodeWidth=40, fontSize=0, nodePadding=20)


# save results 
out.name = "results/T3_Prediction_Validation_by_Consistence/Lable-Consistence-with-OriginalAnnotation-mouse-sankeyplot-nolabel."
saveNetwork(sn, paste0(outprefix, 'sankeyplot-nolabel.html'))

widget2png(sn, paste0(outprefix, 'sankeyplot.png'))




