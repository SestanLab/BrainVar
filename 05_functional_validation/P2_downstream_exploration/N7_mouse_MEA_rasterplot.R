##################################################
## Project: bvar
## Script purpose: human primary cell culture RA/T3/RA+T3
## MEA representative-well raster plot
## Date: 2026-08-04
## Author: Yuting Liu
##################################################


##################################################
## Section: set environment
##################################################

setwd("/nfs/roberts/pi/pi_ns44/yl2699/BrainVar2-RNA-V2")



##################################################
## Section: load packages
##################################################
library(data.table)
library(ggplot2)

source('script/bulkRNAseq_human_cellculture/N7_mouse_MEA_rasterplot_function.R')



p.div5 <- plot_mea_raster(
  input_dir = paste0(
    "data/MEA_humanmouse_cellculture/",
    "Axion_export/RATH_DIV5"
  ),
  div = "DIV5",
  selected_wells = c(
    "B2",  # Control
    "F4",  # RA
    "B5",  # T3
    "F6"   # RA + T3
  ),
  x_start = 120,
  x_end = 420,
  scale_trace = "panel",
  population_ylim = 1000, 
  label = F
)

p.div5


p.div15 <- plot_mea_raster(
  input_dir = paste0(
    "data/MEA_humanmouse_cellculture/",
    "Axion_export/RATH_DIV15"
  ),
  div = "DIV15",
  selected_wells = c(
    "C1",  # Control
    "D1",  # RA
    "A8",  # T3
    "D8"   # RA + T3
  ),
  x_start = 120,
  x_end = 420,
  scale_trace = "panel",
  population_ylim = 1000, 
  label = F
)

p.div15

p.div25 <- plot_mea_raster(
  input_dir = paste0(
    "data/MEA_humanmouse_cellculture/",
    "Axion_export/RATH_DIV25"
  ),
  div = "DIV25",
  selected_wells = c(
    "B3",  # Control
    "F3",  # RA
    "A7",  # T3
    "E7"   # RA + T3
  ),
  x_start = 120,
  x_end = 420,
  scale_trace = "panel",
  population_ylim = 1000,
  label = F
)

p.div25

pdf('result/bulkRNAseq_human_cellculture/N7_MEA_rasterplot/Humanprimaryneuron_RATH_MEA_rasterplot.pdf', width = 4, height = 2)
gridExtra::grid.arrange(p.div5,  p.div25)
dev.off()






##################################################
## Section: split plots for Hormone
##################################################
output_dir <- paste0(
  "result/bulkRNAseq_human_cellculture/",
  "N7_MEA_rasterplot"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

plot_info <- data.table(
  DIV = c(
    rep("DIV5", 4),
    rep("DIV15", 4),
    rep("DIV25", 4)
  ),
  
  input_folder = c(
    rep("RATH_DIV5", 4),
    rep("RATH_DIV15", 4),
    rep("RATH_DIV25", 4)
  ),
  
  treatment = rep(
    c(
      "DMSO",
      "RA",
      "T3",
      "RAT"
    ),
    3
  ),
  
  well = c(
    # DIV5
    "B2",  # DMSO
    "F4",  # RA
    "B5",  # T3
    "F6",  # RA + T3
    
    # DIV15
    "C1",  # DMSO
    "D1",  # RA
    "A8",  # T3
    "D8",  # RA + T3
    
    # DIV25
    "B3",  # DMSO
    "F3",  # RA
    "A7",  # T3
    "E7"   # RA + T3
  )
)

mea_plots <- setNames(
  vector(
    mode = "list",
    length = nrow(plot_info)
  ),
  paste(
    plot_info$treatment,
    plot_info$DIV,
    sep = "_"
  )
)

for (i in seq_len(nrow(plot_info))) {
  
  current_input_dir <- file.path(
    "data/MEA_humanmouse_cellculture/Axion_export",
    plot_info$input_folder[i]
  )
  
  current_title <- paste0(
    plot_info$treatment[i],
    ", ",
    plot_info$DIV[i],
    ", ",
    plot_info$well[i]
  )
  
  current_plot <- plot_mea_raster_one_well(
    input_dir = current_input_dir,
    selected_well = plot_info$well[i],
    title = current_title,
    x_start = 120,
    x_end = 420,
    population_ylim = 400,
    label = FALSE,
    show_time_axis = FALSE,
    raster_dpi = 600
  )
  
  mea_plots[[i]] <- current_plot
  
  output_file <- file.path(
    output_dir,
    paste0(
      "Mouseprimaryneuron_hormonetreatment_",
      plot_info$treatment[i],
      "_",
      plot_info$DIV[i],
      "_MEA_rasterplot.pdf"
    )
  )
  
  ggsave(
    filename = output_file,
    plot = current_plot,
    width = 1,
    height = 1,
    units = "in",
    device = cairo_pdf,
    bg = "white"
  )
}



##################################################
## Section: split plots for THRB KO
##################################################
output_dir <- paste0(
  "result/bulkRNAseq_human_cellculture/",
  "N7_MEA_rasterplot"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

plot_info <- data.table(
  DIV = c(
    rep("DIV15", 2),
    rep("DIV30", 2)
  ),
  
  input_folder = c(
    rep("THKO_DIV15", 2),
    rep("THKO_DIV30", 2)
  ),
  
  treatment = rep(
    c(
      "WT",
      "KO"
    ),
    2
  ),
  
  well = c(
   

    
    # DIV15
    "C1",  # DMSO
    "E3",  # RA

    
    # DIV25
    "A2",  # DMSO
    "E3"  # RA

  )
)

mea_plots <- setNames(
  vector(
    mode = "list",
    length = nrow(plot_info)
  ),
  paste(
    plot_info$treatment,
    plot_info$DIV,
    sep = "_"
  )
)

for (i in seq_len(nrow(plot_info))) {
  
  current_input_dir <- file.path(
    "data/MEA_humanmouse_cellculture/Axion_export",
    plot_info$input_folder[i]
  )
  
  current_title <- paste0(
    plot_info$treatment[i],
    ", ",
    plot_info$DIV[i],
    ", ",
    plot_info$well[i]
  )
  
  current_plot <- plot_mea_raster_one_well(
    input_dir = current_input_dir,
    selected_well = plot_info$well[i],
    title = current_title,
    x_start = 120,
    x_end = 420,
    population_ylim = 400,
    label = FALSE,
    show_time_axis = FALSE,
    raster_dpi = 600
  )
  
  mea_plots[[i]] <- current_plot
  
  output_file <- file.path(
    output_dir,
    paste0(
      "Mouseprimaryneuron_ThrbKO_",
      plot_info$treatment[i],
      "_",
      plot_info$DIV[i],
      "_MEA_rasterplot.pdf"
    )
  )
  
  ggsave(
    filename = output_file,
    plot = current_plot,
    width = 1,
    height = 1,
    units = "in",
    device = cairo_pdf,
    bg = "white"
  )
}
