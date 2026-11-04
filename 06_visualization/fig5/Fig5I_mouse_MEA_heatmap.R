##################################################
## Project: bvar
## Script purpose: human primary cell culture RA/T3/RT
## Date: 2026-07-01
## Author: Yuting Liu
##################################################


##################################################
## Section: set env
##################################################
setwd("/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2")




library(dplyr)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(paletteer)

## Read exported Prism table
#mea.df <-  fread("data/MEA_humanmouse_cellculture/hormone_MEA_spikes-1.txt")
#mea.df <- fread('data/MEA_humanmouse_cellculture/hormone_MEA_bursts-1.txt')

samplename = "ThrbKO"
mea.df <- fread('data/MEA_humanmouse_cellculture/thrbKO_MEA_bursts-1.txt')

## Set DIV as row names
mea.mat.raw <- mea.df %>%
  column_to_rownames("V1") %>%
  as.matrix()

# filter days
#mea.mat.raw = mea.mat.raw[seq(1,26,2),]

## Define which columns belong to each condition
if(samplename == "hormonetreatment"){
  condition.cols <- list(
    DMSO = grep(
      "^DMSO$",
      colnames(mea.mat.raw)
    ),
    
    `RA (1uM)` = grep(
      "^RA \\(1uM\\)$",
      colnames(mea.mat.raw)
    ),
    
    `T3 (10nM)` = grep(
      "^T3 \\(10nM\\)$",
      colnames(mea.mat.raw)
    ),
    
    `RA+T3` = grep(
      "^RA\\+T3$",
      colnames(mea.mat.raw)
    )
  )
}else{
  condition.cols <- list(
    WT = grep(
      "^WT$",
      colnames(mea.mat.raw)
    ),
    
    KO = grep(
      "^THRB cKO$",
      colnames(mea.mat.raw)
    )
    

  )
}

# Check how many replicate wells were found
sapply(condition.cols, length)


##################################################
## Section: mean value as heatmap
##################################################

## Average wells for each condition at each DIV
##################################################
## Average replicate wells for each condition
##################################################

mea.mean <- sapply(
  condition.cols,
  function(idx) {
    rowMeans(
      mea.mat.raw[, idx, drop = FALSE],
      na.rm = TRUE
    )
  }
)

mea.mean <- as.matrix(mea.mean)

colnames(mea.mean) <- names(condition.cols)

mea.mean

## Keep DIV order
div.order <- paste0("DIV", 1:31)
mea.mean <- mea.mean[intersect(div.order, rownames(mea.mean)), , drop = FALSE]

## Color scale
pal <- rev(
  as.character(
    paletteer::paletteer_c("grDevices::YlGnBu", 30)
  )
)

col_fun_l23 <- rev(paletteer_c("grDevices::Blues", 30))
col_fun_l6ct <- rev(paletteer_c("grDevices::Greens", 30))


col.fun <- circlize::colorRamp2(
  seq(
    min(mea.mean, na.rm = TRUE),
    max(mea.mean, na.rm = TRUE),
    length.out = length(pal)
  ),
  pal
)

## Heatmap
ht <- Heatmap(
  mea.mean,
  name = "Spikes/s",
  col = col.fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_side = "left",
  column_names_rot = 90,
  #rect_gp = grid::gpar(col = "white", lwd = 0.5),
  row_names_gp = grid::gpar(fontsize = 5),
  column_names_gp = grid::gpar(fontsize = 5),
  column_title = "Total number of spikes/s",
 # width = grid::unit(4.2, "cm"),
#  height = grid::unit(8, "cm"),
  heatmap_legend_param = list(
    title = "Spikes/s"
  )
)
draw(ht)


pdf('result/bulkRNAseq_human_cellculture/N6_MEA_summary_heatmap/Mouseprimaryneuron_hormonetreatment_bursts_heatmap_v2.pdf', 
    width = 3, height = 3)
draw(ht)
dev.off()


##################################################
## Section: dynamic curveplot
##################################################
library(tidyverse)

##--------------------------------------------------
## 1. Read Prism-exported CSV
##--------------------------------------------------

## Rename the first column as DIV
names(mea.df)[1] <- "DIV"

##--------------------------------------------------
## 2. Convert wide well-level data to long format
##--------------------------------------------------
if(samplename == "hormonetreatment"){
  mea.long <- mea.df %>%
    pivot_longer(
      cols = -DIV,
      names_to = "Well",
      values_to = "Spikes"
    ) %>%
    mutate(
      ## Extract numeric DIV for correct chronological ordering
      DIV_num = as.numeric(gsub("[^0-9]", "", DIV)),
      
      ## Assign each well to a treatment condition
      ## Check RA+T3 before RA
      Condition = case_when(
        grepl("RA\\+T3|RA_T3|RAT3", Well, ignore.case = TRUE) ~ "RA+T3",
        grepl("^DMSO", Well, ignore.case = TRUE)              ~ "DMSO",
        grepl("^RA", Well, ignore.case = TRUE)                ~ "RA",
        grepl("^T3|^TH", Well, ignore.case = TRUE)            ~ "T3",
        TRUE                                                  ~ NA_character_
      ),
      
      Condition = factor(
        Condition,
        levels = c("DMSO", "RA", "T3", "RA+T3")
      )
    ) %>%
    filter(
      !is.na(DIV_num),
      !is.na(Condition),
      !is.na(Spikes)
    )
}else{
  mea.long <- mea.df %>%
    pivot_longer(
      cols = -DIV,
      names_to = "Well",
      values_to = "Spikes"
    ) %>%
    mutate(
      ## Extract numeric DIV for correct chronological ordering
      DIV_num = as.numeric(gsub("[^0-9]", "", DIV)),
      
      ## Assign each well to a treatment condition
      ## Check RA+T3 before RA
      Condition = case_when(
        grepl("^WT", Well, ignore.case = TRUE)                ~ "WT",
        grepl("^THRB", Well, ignore.case = TRUE)            ~ "KO",
        TRUE                                                  ~ NA_character_
      ),
      
      Condition = factor(
        Condition,
        levels = c("WT", "KO")
      )
    ) %>%
    filter(
      !is.na(DIV_num),
      !is.na(Condition),
      !is.na(Spikes)
    )
}

## Check that columns were classified correctly
table(mea.long$Condition)


##################################################
## Section: add test pvalue
##################################################
library(dplyr)
library(ggplot2)
library(lmerTest)

fit <- lmer(
  Spikes ~ Condition * DIV_num + (1 | Well),
  data = mea.long
)

anova.res <- anova(fit, type = 3)
anova.res


##--------------------------------------------------
## 3. Calculate mean and SEM across wells
##--------------------------------------------------
mea.summary <- mea.long %>%
  group_by(DIV_num, Condition) %>%
  summarise(
    mean = mean(Spikes, na.rm = TRUE),
    sd   = sd(Spikes, na.rm = TRUE),
    n    = sum(!is.na(Spikes)),
    sem  = sd / sqrt(n),
    .groups = "drop"
  )

##--------------------------------------------------
## 4. Condition colors
##--------------------------------------------------
pal.condition <- c(
  DMSO    = "grey40",
  RA      = "#D55E00",
  T3      = "#0072B2",
  `RA+T3` = "#009E73",
  WT = "#0072B2",
  KO = "#D55E00"
)

##--------------------------------------------------
## 5. Time-course curve plot
##--------------------------------------------------
p <- ggplot(
  mea.summary,
  aes(
    x = DIV_num,
    y = mean,
    color = Condition,
    group = Condition
  )
) +
  geom_line(
    linewidth = 1
  ) +
  geom_point(
    size = 3
  ) +
  geom_errorbar(
    aes(
      ymin = pmax(mean - sem, 0),
      ymax = mean + sem
    ),
    width = 0.15,
    linewidth = 0.7
  ) +
  scale_color_manual(
    values = pal.condition,
    drop = FALSE
  ) +
  scale_x_continuous(
    breaks = sort(unique(mea.summary$DIV_num)),
    labels = paste0("DIV", sort(unique(mea.summary$DIV_num))),
    expand = expansion(mult = c(0.03, 0.03))
  ) +
  labs(
    x = "DIV",
    y = "Total number of bursts/s",
    color = "Condition",
    title = "burst number pvalue:3.571e-14"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    legend.position = "right",
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 12),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.8
    )
  )

p

##--------------------------------------------------
## 6. Save figure
##--------------------------------------------------
pdf('result/bulkRNAseq_human_cellculture/N6_MEA_summary_heatmap/Mouseprimaryneuron_thrbko_burst_curveplot.pdf', width = 6.5, height = 4)
p
dev.off()

