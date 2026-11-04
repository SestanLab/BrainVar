library(data.table)
library(ggplot2)
library(ggrastr)

plot_mea_raster <- function(
    input_dir,
    div,
    selected_wells,
    x_start = 120,
    x_end = 420,
    population_ylim = NULL,
    only_active_electrodes = FALSE,
    scale_trace = c("panel", "global"),
    label = TRUE,
    combine = TRUE,
    nonburst_color = "#3B73B9",
    burst_color = "#3B73B9",
    network_color = "#4DAF4A",
    raster_max_y = 16,
    separator_y = 17,
    trace_bottom_y = 17.2,
    trace_height = 3.8,
    show_time_axis = FALSE
) {
  
  scale_trace <- match.arg(scale_trace)
  
  treatment_levels <- c(
    "Control",
    "RA",
    "T3",
    "RA + T3"
  )
  
  # ==========================================================
  # Validate inputs
  # ==========================================================
  
  if (!dir.exists(input_dir)) {
    stop("Input directory does not exist: ", input_dir)
  }
  
  div <- as.character(div)
  
  if (
    length(div) != 1L ||
    is.na(div) ||
    div == ""
  ) {
    stop("div must be one non-empty value, such as 'DIV5'.")
  }
  
  if (
    length(selected_wells) != 4L ||
    anyDuplicated(selected_wells)
  ) {
    stop(
      "selected_wells must contain four unique wells in this order: ",
      "Control, RA, T3, RA + T3."
    )
  }
  
  if (
    !is.numeric(x_start) ||
    !is.numeric(x_end) ||
    length(x_start) != 1L ||
    length(x_end) != 1L ||
    !is.finite(x_start) ||
    !is.finite(x_end) ||
    x_start >= x_end
  ) {
    stop(
      "x_start and x_end must be finite numeric values, ",
      "with x_start < x_end."
    )
  }
  
  if (
    length(label) != 1L ||
    !is.logical(label) ||
    is.na(label)
  ) {
    stop("label must be TRUE or FALSE.")
  }
  
  if (
    length(combine) != 1L ||
    !is.logical(combine) ||
    is.na(combine)
  ) {
    stop("combine must be TRUE or FALSE.")
  }
  
  if (
    length(show_time_axis) != 1L ||
    !is.logical(show_time_axis) ||
    is.na(show_time_axis)
  ) {
    stop("show_time_axis must be TRUE or FALSE.")
  }
  
  if (
    length(only_active_electrodes) != 1L ||
    !is.logical(only_active_electrodes) ||
    is.na(only_active_electrodes)
  ) {
    stop("only_active_electrodes must be TRUE or FALSE.")
  }
  
  # ==========================================================
  # Input files
  # ==========================================================
  
  spike_file <- file.path(
    input_dir,
    "spike_events.csv"
  )
  
  burst_file <- file.path(
    input_dir,
    "electrode_bursts.csv"
  )
  
  network_file <- file.path(
    input_dir,
    "network_bursts.csv"
  )
  
  rate_file <- file.path(
    input_dir,
    "population_firing_rate.csv"
  )
  
  active_file <- file.path(
    input_dir,
    "active_electrodes.csv"
  )
  
  required_files <- c(
    spike_file,
    burst_file,
    network_file,
    rate_file,
    active_file
  )
  
  missing_files <- required_files[
    !file.exists(required_files)
  ]
  
  if (length(missing_files) > 0L) {
    stop(
      "The following required files are missing:\n",
      paste(
        missing_files,
        collapse = "\n"
      )
    )
  }
  
  # ==========================================================
  # Full 48-well treatment layout
  # ==========================================================
  
  sample_key <- data.table(
    well = c(
      # Control
      paste0("A", 1:4),
      paste0("B", 1:4),
      paste0("C", 1:4),
      
      # RA
      paste0("D", 1:4),
      paste0("E", 1:4),
      paste0("F", 1:4),
      
      # T3
      paste0("A", 5:8),
      paste0("B", 5:8),
      paste0("C", 5:8),
      
      # RA + T3
      paste0("D", 5:8),
      paste0("E", 5:8),
      paste0("F", 5:8)
    ),
    
    treatment = c(
      rep("Control", 12),
      rep("RA", 12),
      rep("T3", 12),
      rep("RA + T3", 12)
    )
  )
  
  sample_key[
    ,
    treatment := factor(
      treatment,
      levels = treatment_levels
    )
  ]
  
  # The selected-well order determines treatment assignment.
  selected_key <- data.table(
    well = selected_wells,
    
    treatment = factor(
      treatment_levels,
      levels = treatment_levels
    ),
    
    DIV = factor(
      rep(div, length(treatment_levels)),
      levels = div
    )
  )
  
  # ==========================================================
  # Validate selected wells against plate layout
  # ==========================================================
  
  layout_check <- merge(
    selected_key[
      ,
      .(
        well,
        expected_treatment = treatment
      )
    ],
    
    sample_key[
      ,
      .(
        well,
        plate_treatment = treatment
      )
    ],
    
    by = "well",
    all.x = TRUE
  )
  
  if (anyNA(layout_check$plate_treatment)) {
    
    unknown_wells <- layout_check[
      is.na(plate_treatment),
      well
    ]
    
    stop(
      "These selected wells do not exist in the plate layout: ",
      paste(
        unknown_wells,
        collapse = ", "
      )
    )
  }
  
  mismatch <- layout_check[
    as.character(expected_treatment) !=
      as.character(plate_treatment)
  ]
  
  if (nrow(mismatch) > 0L) {
    stop(
      "Selected well-treatment mismatch:\n",
      paste(
        mismatch$well,
        "was assigned as",
        mismatch$expected_treatment,
        "but belongs to",
        mismatch$plate_treatment,
        collapse = "\n"
      )
    )
  }
  
  # ==========================================================
  # Read input data
  # ==========================================================
  
  spikes <- fread(spike_file)
  bursts <- fread(burst_file)
  network <- fread(network_file)
  population <- fread(rate_file)
  active <- fread(active_file)
  
  message(
    "Spike rows: ",
    format(
      nrow(spikes),
      big.mark = ","
    )
  )
  
  message(
    "Electrode bursts: ",
    format(
      nrow(bursts),
      big.mark = ","
    )
  )
  
  message(
    "Network bursts: ",
    format(
      nrow(network),
      big.mark = ","
    )
  )
  
  # ==========================================================
  # Validate required columns
  # ==========================================================
  
  check_columns <- function(
    data,
    required,
    file_name
  ) {
    
    missing <- setdiff(
      required,
      names(data)
    )
    
    if (length(missing) > 0L) {
      stop(
        "Missing columns in ",
        file_name,
        ": ",
        paste(
          missing,
          collapse = ", "
        )
      )
    }
  }
  
  check_columns(
    spikes,
    c(
      "well",
      "electrode",
      "electrode_index",
      "spike_time_sec",
      "in_electrode_burst"
    ),
    "spike_events.csv"
  )
  
  check_columns(
    network,
    c(
      "well",
      "network_burst_start_sec",
      "network_burst_end_sec"
    ),
    "network_bursts.csv"
  )
  
  check_columns(
    population,
    c(
      "well",
      "time_sec",
      "population_firing_rate_hz"
    ),
    "population_firing_rate.csv"
  )
  
  check_columns(
    active,
    c(
      "well",
      "electrode_index",
      "is_active"
    ),
    "active_electrodes.csv"
  )
  
  # ==========================================================
  # Confirm selected wells occur in the spike file
  # ==========================================================
  
  missing_wells <- setdiff(
    selected_key$well,
    unique(spikes$well)
  )
  
  if (length(missing_wells) > 0L) {
    stop(
      "Selected wells missing from spike_events.csv: ",
      paste(
        missing_wells,
        collapse = ", "
      )
    )
  }
  
  # ==========================================================
  # Annotate and retain selected wells
  # ==========================================================
  
  setkey(
    selected_key,
    well
  )
  
  setkey(
    spikes,
    well
  )
  
  setkey(
    population,
    well
  )
  
  setkey(
    network,
    well
  )
  
  setkey(
    active,
    well
  )
  
  spikes <- selected_key[
    spikes,
    nomatch = 0L
  ]
  
  population <- selected_key[
    population,
    nomatch = 0L
  ]
  
  network <- selected_key[
    network,
    nomatch = 0L
  ]
  
  active <- selected_key[
    active,
    nomatch = 0L
  ]
  
  # Restore factor order after the data.table joins.
  spikes[
    ,
    `:=`(
      treatment = factor(
        treatment,
        levels = treatment_levels
      ),
      DIV = factor(
        DIV,
        levels = div
      )
    )
  ]
  
  population[
    ,
    `:=`(
      treatment = factor(
        treatment,
        levels = treatment_levels
      ),
      DIV = factor(
        DIV,
        levels = div
      )
    )
  ]
  
  network[
    ,
    `:=`(
      treatment = factor(
        treatment,
        levels = treatment_levels
      ),
      DIV = factor(
        DIV,
        levels = div
      )
    )
  ]
  
  active[
    ,
    `:=`(
      treatment = factor(
        treatment,
        levels = treatment_levels
      ),
      DIV = factor(
        DIV,
        levels = div
      )
    )
  ]
  
  # ==========================================================
  # Restrict displayed time interval
  # ==========================================================
  
  spikes <- spikes[
    spike_time_sec >= x_start &
      spike_time_sec <= x_end
  ]
  
  population <- population[
    time_sec >= x_start &
      time_sec <= x_end
  ]
  
  network <- network[
    network_burst_end_sec >= x_start &
      network_burst_start_sec <= x_end
  ]
  
  # Clip network-burst intervals to plotting limits.
  network[
    network_burst_start_sec < x_start,
    network_burst_start_sec := x_start
  ]
  
  network[
    network_burst_end_sec > x_end,
    network_burst_end_sec := x_end
  ]
  
  # ==========================================================
  # Logical-value helper
  # ==========================================================
  
  to_logical <- function(x) {
    
    if (is.logical(x)) {
      return(x)
    }
    
    if (is.numeric(x) || is.integer(x)) {
      return(x != 0)
    }
    
    toupper(
      as.character(x)
    ) %in% c(
      "TRUE",
      "T",
      "1",
      "YES"
    )
  }
  
  active[
    ,
    is_active := to_logical(
      is_active
    )
  ]
  
  # ==========================================================
  # Optionally keep active electrodes only
  # ==========================================================
  
  if (only_active_electrodes) {
    
    active_keep <- active[
      is_active,
      .(
        well,
        electrode_index
      )
    ]
    
    setkey(
      active_keep,
      well,
      electrode_index
    )
    
    setkey(
      spikes,
      well,
      electrode_index
    )
    
    spikes <- active_keep[
      spikes,
      nomatch = 0L
    ]
  }
  
  # ==========================================================
  # Spike classification and electrode position
  # ==========================================================
  
  spikes[
    ,
    in_electrode_burst :=
      to_logical(
        in_electrode_burst
      )
  ]
  
  spikes[
    ,
    spike_type := fifelse(
      in_electrode_burst,
      "Burst spike",
      "Non-burst spike"
    )
  ]
  
  spikes[
    ,
    spike_type := factor(
      spike_type,
      levels = c(
        "Non-burst spike",
        "Burst spike"
      )
    )
  ]
  
  spikes[
    ,
    raster_y := as.numeric(
      electrode_index
    )
  ]
  
  # ==========================================================
  # Population firing-rate trace scaling
  # ==========================================================
  
  if (!is.null(population_ylim)) {
    
    if (
      length(population_ylim) != 1L ||
      !is.numeric(population_ylim) ||
      !is.finite(population_ylim) ||
      population_ylim <= 0
    ) {
      stop(
        "population_ylim must be NULL or one positive numeric value."
      )
    }
    
    # Fixed common range for all panels.
    population[
      ,
      panel_max_rate := population_ylim
    ]
    
  } else if (scale_trace == "panel") {
    
    # Normalize each selected well independently.
    population[
      ,
      panel_max_rate := max(
        population_firing_rate_hz,
        na.rm = TRUE
      ),
      by = .(
        well,
        treatment
      )
    ]
    
  } else {
    
    # Use one maximum across all four selected wells.
    global_max_rate <- max(
      population$population_firing_rate_hz,
      na.rm = TRUE
    )
    
    population[
      ,
      panel_max_rate := global_max_rate
    ]
  }
  
  population[
    !is.finite(panel_max_rate) |
      panel_max_rate <= 0,
    panel_max_rate := 1
  ]
  
  # Clip peaks exceeding population_ylim or panel maximum.
  population[
    ,
    population_rate_plot := pmin(
      population_firing_rate_hz,
      panel_max_rate
    )
  ]
  
  # Convert firing rate to the internal raster-plot y coordinates.
  population[
    ,
    trace_y :=
      trace_bottom_y +
      population_rate_plot /
      panel_max_rate *
      trace_height
  ]
  
  # ==========================================================
  # Network-burst positions
  # ==========================================================
  
  network[
    ,
    network_time_sec :=
      (
        network_burst_start_sec +
          network_burst_end_sec
      ) / 2
  ]
  
  network[
    ,
    `:=`(
      network_ymin = 0.5,
      network_ymax = raster_max_y + 0.5
    )
  ]
  
  # ==========================================================
  # Label and axis theme settings
  # ==========================================================
  
  if (label) {
    
    strip_x <- element_text(
      size = 15,
      face = "plain",
      margin = margin(
        b = 8
      )
    )
    
    strip_y <- element_text(
      size = 14,
      angle = 90,
      face = "plain",
      margin = margin(
        r = 8
      )
    )
    
    plot_title_theme <- element_text(
      size = 15,
      face = "plain",
      hjust = 0.5,
      margin = margin(
        b = 8
      )
    )
    
    if (show_time_axis) {
      
      axis_text_x <- element_text(
        size = 9
      )
      
      axis_ticks_x <- element_line()
      x_label <- "Time (s)"
      
    } else {
      
      axis_text_x <- element_blank()
      axis_ticks_x <- element_blank()
      x_label <- NULL
    }
    
  } else {
    
    strip_x <- element_blank()
    strip_y <- element_blank()
    plot_title_theme <- element_blank()
    axis_text_x <- element_blank()
    axis_ticks_x <- element_blank()
    x_label <- NULL
  }
  
  axis_theme <- theme(
    axis.text.x = axis_text_x,
    axis.ticks.x = axis_ticks_x,
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.y = element_blank(),
    axis.line = element_blank()
  )
  
  # ==========================================================
  # Helper to create one plot
  # ==========================================================
  
  make_plot <- function(
    spike_data,
    population_data,
    network_data,
    blank_data,
    title_text = NULL,
    use_facets = FALSE
  ) {
    
    p <- ggplot() +
      
      # Ensures that an empty plot or facet is still generated.
      geom_blank(
        data = blank_data,
        aes(
          x = x_start,
          y = 0.5
        )
      ) +
      
      # Network bursts.
      # Rasterized network-burst lines
      ggrastr::rasterise(
        geom_segment(
          data = network_data,
          aes(
            x = network_time_sec,
            xend = network_time_sec,
            y = network_ymin,
            yend = network_ymax
          ),
          color = network_color,
          linewidth = 0.35,
          alpha = 0.9
        ),
        dpi = 600
      ) +
      
      # Rasterized individual spike ticks
      ggrastr::rasterise(
        geom_point(
          data = spike_data,
          aes(
            x = spike_time_sec,
            y = raster_y,
            color = spike_type
          ),
          shape = "|",
          size = 0.85,
          stroke = 0.35
        ),
        dpi = 600
      ) +
      
      # Separator between raster and population curve.
      geom_hline(
        yintercept = separator_y,
        linewidth = 0.3,
        color = "grey55"
      ) +
      
      # Population firing-rate trace.
      geom_line(
        data = population_data,
        aes(
          x = time_sec,
          y = trace_y,
          group = well
        ),
        linewidth = 0.22,
        color = "black",
        lineend = "butt"
      ) +
      
      scale_color_manual(
        values = c(
          "Non-burst spike" = nonburst_color,
          "Burst spike" = burst_color
        ),
        guide = "none"
      ) +
      
      scale_x_continuous(
        limits = c(
          x_start,
          x_end
        ),
        expand = c(
          0,
          0
        ),
        breaks = seq(
          x_start,
          x_end,
          by = 100
        )
      ) +
      
      scale_y_continuous(
        limits = c(
          0.5,
          trace_bottom_y +
            trace_height +
            0.5
        ),
        expand = c(
          0,
          0
        ),
        breaks = NULL
      ) +
      
      labs(
        title = title_text,
        x = x_label,
        y = NULL
      ) +
      
      theme_classic(
        base_size = 13
      ) +
      
      axis_theme +
      
      theme(
        strip.background = element_blank(),
        
        strip.text.x = strip_x,
        strip.text.y = strip_y,
        
        plot.title = plot_title_theme,
        
        panel.border = element_rect(
          color = "grey45",
          fill = NA,
          linewidth = 0.45
        ),
        
        panel.spacing.x = grid::unit(
          0.15,
          "cm"
        ),
        
        panel.spacing.y = grid::unit(
          0.28,
          "cm"
        ),
        
        plot.margin = margin(
          t = 10,
          r = 10,
          b = 10,
          l = 10
        )
      )
    
    if (use_facets) {
      
      p <- p +
        facet_grid(
          rows = vars(DIV),
          cols = vars(treatment),
          drop = FALSE
        )
    }
    
    return(p)
  }
  
  # ==========================================================
  # Combined four-treatment plot
  # ==========================================================
  
  if (combine) {
    
    panel_background <- copy(
      selected_key
    )
    
    panel_background[
      ,
      `:=`(
        treatment = factor(
          treatment,
          levels = treatment_levels
        ),
        DIV = factor(
          DIV,
          levels = div
        )
      )
    ]
    
    p <- make_plot(
      spike_data = spikes,
      population_data = population,
      network_data = network,
      blank_data = panel_background,
      title_text = NULL,
      use_facets = TRUE
    )
    
    attr(
      p,
      "selected_wells"
    ) <- selected_key
    
    attr(
      p,
      "input_dir"
    ) <- input_dir
    
    attr(
      p,
      "DIV"
    ) <- div
    
    attr(
      p,
      "x_range"
    ) <- c(
      x_start,
      x_end
    )
    
    attr(
      p,
      "population_ylim"
    ) <- population_ylim
    
    attr(
      p,
      "combine"
    ) <- TRUE
    
    return(p)
  }
  
  # ==========================================================
  # Four independent treatment plots
  # ==========================================================
  
  plot_list <- setNames(
    vector(
      mode = "list",
      length = length(treatment_levels)
    ),
    treatment_levels
  )
  
  for (current_treatment in treatment_levels) {
    
    current_key <- selected_key[
      as.character(treatment) ==
        current_treatment
    ]
    
    spike_sub <- spikes[
      as.character(treatment) ==
        current_treatment
    ]
    
    population_sub <- population[
      as.character(treatment) ==
        current_treatment
    ]
    
    network_sub <- network[
      as.character(treatment) ==
        current_treatment
    ]
    
    blank_sub <- data.table(
      well = current_key$well,
      x_start = x_start,
      y = 0.5
    )
    
    title_text <- if (label) {
      current_treatment
    } else {
      NULL
    }
    
    p_current <- make_plot(
      spike_data = spike_sub,
      population_data = population_sub,
      network_data = network_sub,
      blank_data = blank_sub,
      title_text = title_text,
      use_facets = FALSE
    )
    
    attr(
      p_current,
      "well"
    ) <- current_key$well
    
    attr(
      p_current,
      "treatment"
    ) <- current_treatment
    
    attr(
      p_current,
      "DIV"
    ) <- div
    
    attr(
      p_current,
      "x_range"
    ) <- c(
      x_start,
      x_end
    )
    
    attr(
      p_current,
      "population_ylim"
    ) <- population_ylim
    
    plot_list[[current_treatment]] <- p_current
  }
  
  attr(
    plot_list,
    "selected_wells"
  ) <- selected_key
  
  attr(
    plot_list,
    "input_dir"
  ) <- input_dir
  
  attr(
    plot_list,
    "DIV"
  ) <- div
  
  attr(
    plot_list,
    "x_range"
  ) <- c(
    x_start,
    x_end
  )
  
  attr(
    plot_list,
    "population_ylim"
  ) <- population_ylim
  
  attr(
    plot_list,
    "combine"
  ) <- FALSE
  
  return(plot_list)
}




plot_mea_raster_one_well <- function(
    input_dir,
    selected_well,
    title = selected_well,
    x_start = 120,
    x_end = 420,
    population_ylim = NULL,
    only_active_electrodes = FALSE,
    label = TRUE,
    nonburst_color = "#3B73B9",
    burst_color = "#3B73B9",
    network_color = "#4DAF4A",
    raster_max_y = 16,
    separator_y = 17,
    trace_bottom_y = 17.2,
    trace_height = 3.8,
    show_time_axis = FALSE,
    raster_dpi = 600
) {
  
  # ==========================================================
  # Validate inputs
  # ==========================================================
  
  if (!dir.exists(input_dir)) {
    stop("Input directory does not exist: ", input_dir)
  }
  
  selected_well <- as.character(selected_well)
  
  if (
    length(selected_well) != 1L ||
    is.na(selected_well) ||
    selected_well == ""
  ) {
    stop(
      "selected_well must be one non-empty well ID, such as 'B2'."
    )
  }
  
  title <- as.character(title)
  
  if (
    length(title) != 1L ||
    is.na(title)
  ) {
    stop("title must be one character value.")
  }
  
  if (
    !is.numeric(x_start) ||
    !is.numeric(x_end) ||
    length(x_start) != 1L ||
    length(x_end) != 1L ||
    !is.finite(x_start) ||
    !is.finite(x_end) ||
    x_start >= x_end
  ) {
    stop(
      "x_start and x_end must be finite numeric values, ",
      "with x_start < x_end."
    )
  }
  
  if (
    length(label) != 1L ||
    !is.logical(label) ||
    is.na(label)
  ) {
    stop("label must be TRUE or FALSE.")
  }
  
  if (
    length(show_time_axis) != 1L ||
    !is.logical(show_time_axis) ||
    is.na(show_time_axis)
  ) {
    stop("show_time_axis must be TRUE or FALSE.")
  }
  
  if (
    length(only_active_electrodes) != 1L ||
    !is.logical(only_active_electrodes) ||
    is.na(only_active_electrodes)
  ) {
    stop("only_active_electrodes must be TRUE or FALSE.")
  }
  
  if (
    length(raster_dpi) != 1L ||
    !is.numeric(raster_dpi) ||
    !is.finite(raster_dpi) ||
    raster_dpi <= 0
  ) {
    stop("raster_dpi must be one positive numeric value.")
  }
  
  if (!is.null(population_ylim)) {
    
    if (
      length(population_ylim) != 1L ||
      !is.numeric(population_ylim) ||
      !is.finite(population_ylim) ||
      population_ylim <= 0
    ) {
      stop(
        "population_ylim must be NULL or one positive numeric value."
      )
    }
  }
  
  # ==========================================================
  # Input files
  # ==========================================================
  
  spike_file <- file.path(
    input_dir,
    "spike_events.csv"
  )
  
  network_file <- file.path(
    input_dir,
    "network_bursts.csv"
  )
  
  rate_file <- file.path(
    input_dir,
    "population_firing_rate.csv"
  )
  
  active_file <- file.path(
    input_dir,
    "active_electrodes.csv"
  )
  
  required_files <- c(
    spike_file,
    network_file,
    rate_file,
    active_file
  )
  
  missing_files <- required_files[
    !file.exists(required_files)
  ]
  
  if (length(missing_files) > 0L) {
    stop(
      "The following required files are missing:\n",
      paste(
        missing_files,
        collapse = "\n"
      )
    )
  }
  
  # ==========================================================
  # Read input files
  # ==========================================================
  
  spikes <- fread(spike_file)
  network <- fread(network_file)
  population <- fread(rate_file)
  active <- fread(active_file)
  
  # ==========================================================
  # Validate required columns
  # ==========================================================
  
  check_columns <- function(
    data,
    required,
    file_name
  ) {
    
    missing <- setdiff(
      required,
      names(data)
    )
    
    if (length(missing) > 0L) {
      stop(
        "Missing columns in ",
        file_name,
        ": ",
        paste(
          missing,
          collapse = ", "
        )
      )
    }
  }
  
  check_columns(
    spikes,
    c(
      "well",
      "electrode",
      "electrode_index",
      "spike_time_sec",
      "in_electrode_burst"
    ),
    "spike_events.csv"
  )
  
  check_columns(
    network,
    c(
      "well",
      "network_burst_start_sec",
      "network_burst_end_sec"
    ),
    "network_bursts.csv"
  )
  
  check_columns(
    population,
    c(
      "well",
      "time_sec",
      "population_firing_rate_hz"
    ),
    "population_firing_rate.csv"
  )
  
  check_columns(
    active,
    c(
      "well",
      "electrode_index",
      "is_active"
    ),
    "active_electrodes.csv"
  )
  
  # ==========================================================
  # Confirm selected well exists
  # ==========================================================
  
  available_wells <- unique(
    spikes[["well"]]
  )
  
  if (!selected_well %in% available_wells) {
    stop(
      "Well ",
      selected_well,
      " is not present in spike_events.csv."
    )
  }
  
  # ==========================================================
  # Keep selected well
  # ==========================================================
  
  spikes <- spikes[
    get("well") == selected_well
  ]
  
  network <- network[
    get("well") == selected_well
  ]
  
  population <- population[
    get("well") == selected_well
  ]
  
  active <- active[
    get("well") == selected_well
  ]
  
  message(
    "Selected well: ",
    selected_well
  )
  
  message(
    "Spike rows before time filtering: ",
    format(
      nrow(spikes),
      big.mark = ","
    )
  )
  
  message(
    "Network bursts before time filtering: ",
    format(
      nrow(network),
      big.mark = ","
    )
  )
  
  # ==========================================================
  # Restrict displayed time interval
  # ==========================================================
  
  spikes <- spikes[
    spike_time_sec >= x_start &
      spike_time_sec <= x_end
  ]
  
  population <- population[
    time_sec >= x_start &
      time_sec <= x_end
  ]
  
  network <- network[
    network_burst_end_sec >= x_start &
      network_burst_start_sec <= x_end
  ]
  
  network[
    network_burst_start_sec < x_start,
    network_burst_start_sec := x_start
  ]
  
  network[
    network_burst_end_sec > x_end,
    network_burst_end_sec := x_end
  ]
  
  # ==========================================================
  # Logical conversion helper
  # ==========================================================
  
  to_logical <- function(x) {
    
    if (is.logical(x)) {
      return(x)
    }
    
    if (is.numeric(x) || is.integer(x)) {
      return(x != 0)
    }
    
    toupper(
      as.character(x)
    ) %in% c(
      "TRUE",
      "T",
      "1",
      "YES"
    )
  }
  
  # ==========================================================
  # Optionally retain active electrodes only
  # ==========================================================
  
  active[
    ,
    is_active := to_logical(
      is_active
    )
  ]
  
  if (only_active_electrodes) {
    
    active_indices <- active[
      is_active,
      unique(electrode_index)
    ]
    
    spikes <- spikes[
      electrode_index %in% active_indices
    ]
  }
  
  # ==========================================================
  # Spike classification
  # ==========================================================
  
  spikes[
    ,
    in_electrode_burst :=
      to_logical(
        in_electrode_burst
      )
  ]
  
  spikes[
    ,
    spike_type := fifelse(
      in_electrode_burst,
      "Burst spike",
      "Non-burst spike"
    )
  ]
  
  spikes[
    ,
    spike_type := factor(
      spike_type,
      levels = c(
        "Non-burst spike",
        "Burst spike"
      )
    )
  ]
  
  spikes[
    ,
    raster_y := as.numeric(
      electrode_index
    )
  ]
  
  # ==========================================================
  # Population firing-rate scaling
  # ==========================================================
  
  if (nrow(population) == 0L) {
    stop(
      "No population firing-rate data found for well ",
      selected_well,
      " between ",
      x_start,
      " and ",
      x_end,
      " seconds."
    )
  }
  
  if (is.null(population_ylim)) {
    
    population_max <- max(
      population$population_firing_rate_hz,
      na.rm = TRUE
    )
    
  } else {
    
    population_max <- population_ylim
  }
  
  if (
    !is.finite(population_max) ||
    population_max <= 0
  ) {
    population_max <- 1
  }
  
  population[
    ,
    population_rate_plot := pmin(
      population_firing_rate_hz,
      population_max
    )
  ]
  
  population[
    ,
    trace_y :=
      trace_bottom_y +
      population_rate_plot /
      population_max *
      trace_height
  ]
  
  # ==========================================================
  # Network-burst positions
  # ==========================================================
  
  network[
    ,
    network_time_sec :=
      (
        network_burst_start_sec +
          network_burst_end_sec
      ) / 2
  ]
  
  network[
    ,
    `:=`(
      network_ymin = 0.5,
      network_ymax = raster_max_y + 0.5
    )
  ]
  
  # ==========================================================
  # Label and axis settings
  # ==========================================================
  
  if (label) {
    
    plot_title <- title
    
    plot_title_theme <- element_text(
      size = 15,
      face = "plain",
      hjust = 0.5,
      margin = margin(
        b = 8
      )
    )
    
    if (show_time_axis) {
      
      axis_text_x <- element_text(
        size = 9
      )
      
      axis_ticks_x <- element_line()
      x_label <- "Time (s)"
      
    } else {
      
      axis_text_x <- element_blank()
      axis_ticks_x <- element_blank()
      x_label <- NULL
    }
    
  } else {
    
    plot_title <- NULL
    plot_title_theme <- element_blank()
    axis_text_x <- element_blank()
    axis_ticks_x <- element_blank()
    x_label <- NULL
  }
  
  # ==========================================================
  # Construct plot
  # ==========================================================
  
  blank_data <- data.table(
    plot_x = x_start,
    plot_y = 0.5
  )
  
  p <- ggplot() +
    
    geom_blank(
      data = blank_data,
      aes(
        x = plot_x,
        y = plot_y
      )
    ) +
    
    # Rasterized network-burst lines
    ggrastr::rasterise(
      geom_segment(
        data = network,
        aes(
          x = network_time_sec,
          xend = network_time_sec,
          y = network_ymin,
          yend = network_ymax
        ),
        color = network_color,
        linewidth = 0.1,
        alpha = 0.9
      ),
      dpi = raster_dpi
    ) +
    
    # Rasterized spike ticks
    ggrastr::rasterise(
      geom_point(
        data = spikes,
        aes(
          x = spike_time_sec,
          y = raster_y,
          color = spike_type
        ),
        shape = "|",
        size = 0.85,
        stroke = 0.15
      ),
      dpi = raster_dpi
    ) +
    
    # Vector separator line
    geom_hline(
      yintercept = separator_y,
      linewidth = 0.3,
      color = "grey55"
    ) +
    
    # Vector population trace
    geom_line(
      data = population,
      aes(
        x = time_sec,
        y = trace_y
      ),
      linewidth = 0.1,
      color = "grey",
      lineend = "butt"
    ) +
    
    scale_color_manual(
      values = c(
        "Non-burst spike" = nonburst_color,
        "Burst spike" = burst_color
      ),
      guide = "none"
    ) +
    
    scale_x_continuous(
      limits = c(
        x_start,
        x_end
      ),
      expand = c(
        0,
        0
      ),
      breaks = seq(
        x_start,
        x_end,
        by = 100
      )
    ) +
    
    scale_y_continuous(
      limits = c(
        0.5,
        trace_bottom_y +
          trace_height +
          0.5
      ),
      expand = c(
        0,
        0
      ),
      breaks = NULL
    ) +
    
    labs(
      title = plot_title,
      x = x_label,
      y = NULL
    ) +
    
    theme_classic(
      base_size = 13
    ) +
    
    theme(
      axis.text.x = axis_text_x,
      axis.ticks.x = axis_ticks_x,
      
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      
      axis.title.y = element_blank(),
      axis.line = element_blank(),
      
      plot.title = plot_title_theme,
      
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.2
      ),
      
      plot.margin = margin(
        t = 10,
        r = 10,
        b = 10,
        l = 10
      )
    )
  
  # ==========================================================
  # Attach metadata
  # ==========================================================
  
  attr(
    p,
    "well"
  ) <- selected_well
  
  attr(
    p,
    "title"
  ) <- title
  
  attr(
    p,
    "input_dir"
  ) <- input_dir
  
  attr(
    p,
    "x_range"
  ) <- c(
    x_start,
    x_end
  )
  
  attr(
    p,
    "population_ylim"
  ) <- population_max
  
  return(p)
}
