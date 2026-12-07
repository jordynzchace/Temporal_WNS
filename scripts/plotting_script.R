## ==============================================================================
## Script: plotting_script.R
## Project: Comparative temporal genomics reveals divergent evolutionary responses to anthropogenic stressors in bats
##
## Description:
##   Takes the outputs of genomic_diversity_analysis.R and generates several plots
##
## Author: Jordyn Chace
## Created: December 2026
## 
## Usage:
##   Run after genomic_diversity_analysis.R to generate several individual plots and patchwork combinations
##  for each sampling strategy
##
## Inputs:
##  tables/ plotting_inputs.rds
##   This named list contains the Phase 1 data, temporal metadata, and Phase 2
##   summary objects required by the plotting functions. See the end of genomic_diversity_analysis.R for how to create this
## 
## Outputs:
##   11 year-change PDFs + 3 histogram PNGs
##   Year-change: four heterozygosity strategy composites, one AR-only
##   all_available composite, one combined all_available heterozygosity + AR
##   composite, and five species-specific composites.
##   Histograms: best_n, n_5, and all_available composites.
## 
## Important
##   - Fis_pi_ratiomeans is the corrected ratio-of-means Fis metric used here.
##   - AR is taken from the original, non-augmented Phase 2 objects and is
##     included only for all_available plots.
##   - max_equal is plotted only where the required Phase 1 data exist. In
##     particular, inspect the MYSE/max_equal diagnostic printed below.
##   - The four strategy-specific year-change plots are built with an explicit
##     strategy argument, avoiding accidental reuse of a global strategy name.
## ==============================================================================



## ============================================================================
## 0. USER CONFIGURATION
## ============================================================================


library("dplyr")
library("ggplot2")
library("patchwork")


# Set this to the analysis output directory containing the "tables" folder.
OUT_ROOT <- "PATH/TO/YOUR/ANALYSIS/OUTPUT"

# The megascript writes all required objects into this single named-list RDS.
PLOT_INPUTS_RDS <- file.path(OUT_ROOT, "tables", "plotting_inputs.rds")

# Where plots will be written.
PLOT_DIR_YEAR <- file.path(OUT_ROOT, "plots", "violin_patch")
PLOT_DIR_HIST <- file.path(OUT_ROOT, "plots", "histograms")

# Plot dimensions.
YEAR_FIG_WIDTH <- 14
YEAR_METRIC_HEIGHT <- 2
YEAR_BUBBLE_HEIGHT <- 0.45 * YEAR_METRIC_HEIGHT
YEAR_HEADER_TITLE_HEIGHT <- 0.7  # extra room for species header and plot title
YEAR_COMBINED_HEIGHT <- 12
SPECIES_FIG_WIDTH <- 4
SPECIES_FIG_HEIGHT <- 11

HIST_FIG_WIDTH <- 18
HIST_ROW_HEIGHT <- 2.5
HIST_EXTRA_HEIGHT <- 2
HIST_DPI <- 300

# Common plotting settings from the updated year-change script.
WNS_YEAR <- 2013L
CENTER_METRIC <- "mean"  # "mean" or "median"
YEAR_BREAKS <- c(2008L, 2010L, 2012L, 2014L, 2016L, 2018L, 2020L)
YEAR_X_LIMITS <- c(min(YEAR_BREAKS) - 2.0, max(YEAR_BREAKS) + 0.4)

# Species/population colors from the updated plotting scripts.
POPULATION_COLORS <- c(
  EPFU_PRE  = "#FF6F61", EPFU_POST  = "#B0413E",
  LABO_PRE  = "#FFA500", LABO_POST  = "#CC8400",
  LACI_PRE  = "#8FBC8F", LACI_POST  = "#5C7A5B",
  MYLU_PRE  = "#4682B4", MYLU_POST  = "#2F4F6F",
  MYSE_PRE  = "#9370DB", MYSE_POST  = "#644F8D"
)

# These are the final corrected metrics used in the paper's heterozygosity
# plots. Do not replace Fis_pi_ratiomeans with the legacy per-locus Fis_pi.
HET_PLOT_METRICS <- c("Ho", "He", "pi", "Fis_pi_ratiomeans")
AR_PLOT_METRICS <- "AR"

# Strategy-specific Phase 1 year-change composites to generate.
HET_STRATEGIES <- c("best_n", "n_5", "max_equal", "all_available")

# Phase 2 histogram metrics.
RESAMPLED_HIST_METRICS <- c("Ho", "He", "pi", "Fis_pi_ratiomeans")
ALL_AVAILABLE_HIST_METRICS <- c("Ho", "He", "pi", "Fis_pi_ratiomeans", "AR")


## ============================================================================
## 1.LOAD INPUTS
## ============================================================================

# Load the bundle of data that was created at the end of Megascript
plot_inputs <- readRDS(PLOT_INPUTS_RDS)

# Confirm that the bundle contains every required object.
required_bundle_objects <- c(
  "species_info",
  "PHASE1_ar_long",
  "ind_years",
  "het_time_df",
  "ar_time_df",
  "PHASE1_obs_long",
  "PHASE2_delta_long",
  "PHASE2_he_inference",
  "PHASE2_ar_inference"
)

missing_bundle_objects <- setdiff(
  required_bundle_objects,
  names(plot_inputs)
)

if (length(missing_bundle_objects) > 0L) {
  stop(
    "The plotting-input bundle is missing object(s): ",
    paste(missing_bundle_objects, collapse = ", ")
  )
}

# Load the named objects into the plotting script's workspace.
list2env(plot_inputs, envir = .GlobalEnv)

# Create output directories after successful input loading.
dir.create(PLOT_DIR_YEAR, recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR_HIST, recursive = TRUE, showWarnings = FALSE)

species_list <- as.character(species_info$species)



## ============================================================================
## 2. YEAR-CHANGE DATA PREPARATION
## ============================================================================

# Mean collection year by species and temporal population. The joins match
# individuals by ID and species before calculating the mean sampling year for
# each PRE/POST group. These means determine the x-position of each violin.
mean_years_het <- ind_years |>
  dplyr::inner_join(het_time_df, by = c("id", "species")) |>
  dplyr::group_by(species, time) |>
  dplyr::summarise(mean_year = mean(year, na.rm = TRUE), .groups = "drop")

mean_years_ar <- ind_years |>
  dplyr::inner_join(ar_time_df, by = c("id", "species")) |>
  dplyr::group_by(species, time) |>
  dplyr::summarise(mean_year = mean(year, na.rm = TRUE), .groups = "drop")

# Count sampled individuals by species, calendar year, and temporal group.
# These counts are displayed as the bubble rows beneath the year-change panels;
# bubble size represents n and the printed number gives the exact count.
bubble_df_het <- ind_years |>
  dplyr::inner_join(het_time_df, by = c("id", "species")) |>
  dplyr::mutate(pop_label = paste0(species, "_", time)) |>
  dplyr::group_by(species, year, time, pop_label) |>
  dplyr::summarise(n = dplyr::n(), .groups = "drop")

bubble_df_ar <- ind_years |>
  dplyr::inner_join(ar_time_df, by = c("id", "species")) |>
  dplyr::mutate(pop_label = paste0(species, "_", time)) |>
  dplyr::group_by(species, year, time, pop_label) |>
  dplyr::summarise(n = dplyr::n(), .groups = "drop")

size_limits_het <- range(bubble_df_het$n, na.rm = TRUE)
size_limits_ar <- range(bubble_df_ar$n, na.rm = TRUE)

# For each metric and strategy, calculate each observation's difference from
# that species' PRE reference center (mean or median, set above). The resulting
# delta_metric values are plotted against the mean collection year of the
# corresponding temporal population.
compute_year_change_data <- function(obs_long_data, metric_name, mean_year_df,
                                     strategy_name, center_metric = CENTER_METRIC) {
  center_fn <- switch(
    center_metric,
    mean = mean,
    median = median,
    stop("CENTER_METRIC must be either 'mean' or 'median'.")
  )
  
  obs_long_data |>
    dplyr::filter(metric == metric_name, strategy == strategy_name) |>
    dplyr::group_by(species) |>
    dplyr::mutate(
      pre_ref = center_fn(mean[grepl("_PRE$", population)], na.rm = TRUE),
      delta_metric = mean - pre_ref,
      time = ifelse(grepl("_PRE$", population), "PRE", "POST")
    ) |>
    dplyr::ungroup() |>
    dplyr::left_join(mean_year_df, by = c("species", "time"))
}

# Summarize the replicate-level changes for each species/population. The
# center and SD are used for the connecting segment and summary marker; n_reps
# also determines whether a violin distribution can be drawn.
summarise_year_change <- function(data) {
  data |>
    dplyr::group_by(species, time, mean_year, population) |>
    dplyr::summarise(
      mean_delta = mean(delta_metric, na.rm = TRUE),
      median_delta = median(delta_metric, na.rm = TRUE),
      sd_delta = stats::sd(delta_metric, na.rm = TRUE),
      n_reps = dplyr::n(),
      pre_ref = mean(pre_ref, na.rm = TRUE),
      .groups = "drop"
    )
}

# Derive a common y-axis range for a given metric across all species. Including
# both raw values and mean +/- SD keeps the distributions and summary markers
# within the same panel limits, with a small visual margin added.
make_y_limits <- function(data, summary_data) {
  raw <- range(
    c(data$delta_metric,
      summary_data$mean_delta - summary_data$sd_delta,
      summary_data$mean_delta + summary_data$sd_delta),
    na.rm = TRUE
  )
  if (length(raw) != 2 || any(!is.finite(raw))) {
    stop("Could not calculate finite y-axis limits for a year-change metric.")
  }
  if (diff(raw) < 1e-10) raw <- raw + c(-0.001, 0.001)
  pad <- max(diff(raw) * 0.20, 0.002)
  raw + c(-pad, pad)
}

# Prepare one heterozygosity strategy independently. Returning the raw data,
# summaries, and metric-specific y-limits together ensures that a plot cannot
# accidentally inherit another strategy's data or scale.
prepare_het_strategy <- function(strategy_name) {
  data_list <- setNames(
    lapply(HET_PLOT_METRICS, function(metric) {
      compute_year_change_data(
        PHASE1_obs_long, metric, mean_years_het, strategy_name
      )
    }),
    HET_PLOT_METRICS
  )
  summary_list <- lapply(data_list, summarise_year_change)
  names(summary_list) <- HET_PLOT_METRICS
  limits_list <- setNames(
    lapply(HET_PLOT_METRICS, function(metric) {
      make_y_limits(data_list[[metric]], summary_list[[metric]])
    }),
    HET_PLOT_METRICS
  )
  list(data = data_list, summary = summary_list, limits = limits_list)
}

# AR is intentionally handled separately and only for all_available. This
# reflects the available AR Phase 1/Phase 2 workflow; it is not substituted
# into the resampled heterozygosity strategy plots.
yc_data_list_ar <- setNames(
  lapply(AR_PLOT_METRICS, function(metric) {
    compute_year_change_data(
      PHASE1_ar_long, metric, mean_years_ar, "all_available"
    )
  }),
  AR_PLOT_METRICS
)
yc_sum_list_ar <- lapply(yc_data_list_ar, summarise_year_change)
names(yc_sum_list_ar) <- AR_PLOT_METRICS
y_lim_list_ar <- setNames(
  lapply(AR_PLOT_METRICS, function(metric) {
    make_y_limits(yc_data_list_ar[[metric]], yc_sum_list_ar[[metric]])
  }),
  AR_PLOT_METRICS
)

# Build the per-species sample-count panels. The vertical reference line marks
# the WNS year, while the x-axis shows the actual sampling years and the
# population color distinguishes PRE from POST samples.
make_bubble_panel <- function(bubble_data, species_name, size_limits) {
  df_spp <- bubble_data |>
    dplyr::filter(species == species_name)
  
  ggplot2::ggplot(
    df_spp,
    ggplot2::aes(x = year, y = 0.015, size = n, color = pop_label)
  ) +
    ggplot2::geom_vline(
      xintercept = WNS_YEAR, linetype = "dashed", linewidth = 0.7
    ) +
    ggplot2::geom_point(alpha = 0.9) +
    ggplot2::geom_text(
      ggplot2::aes(y = 0.05, label = n),
      size = 4, color = "black"
    ) +
    ggplot2::scale_color_manual(values = POPULATION_COLORS) +
    ggplot2::scale_size_continuous(limits = size_limits, range = c(0.75, 9)) +
    ggplot2::scale_x_continuous(
      breaks = YEAR_BREAKS, limits = YEAR_X_LIMITS, expand = c(0, 0)
    ) +
    ggplot2::scale_y_continuous(
      limits = c(-0.02, 0.06), expand = c(0, 0), breaks = NULL
    ) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      legend.position = "none",
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(
        size = 13, angle = 65, vjust = 1, hjust = 1
      ),
      plot.margin = ggplot2::margin(t = 5, r = 5, b = 5, l = 5)
    )
}

bubble_panels_het <- setNames(
  lapply(species_list, function(spp) {
    make_bubble_panel(bubble_df_het, spp, size_limits_het)
  }),
  species_list
)
bubble_panels_ar <- setNames(
  lapply(species_list, function(spp) {
    make_bubble_panel(bubble_df_ar, spp, size_limits_ar)
  }),
  species_list
)

make_bubble_row <- function(panel_list) {
  patchwork::wrap_plots(
    c(list(ggplot2::ggplot() + ggplot2::theme_void()), unname(panel_list)),
    nrow = 1,
    widths = c(0.04, rep(1, length(species_list)))
  )
}

bubble_row_het <- make_bubble_row(bubble_panels_het)
bubble_row_ar <- make_bubble_row(bubble_panels_ar)


## ============================================================================
## 3. YEAR-CHANGE PANEL AND COMPOSITE BUILDERS
## ============================================================================

# The functions in this section turn prepared metric data into individual
# species panels, then arrange those panels into multi-species composites.
## ============================================================================

# Draw one metric × species panel. A violin is shown when a temporal group has
# multiple replicate values; a single-replicate group is shown as a distinct
# point instead. The connecting segment links PRE and POST summary centers.
# Violin widths can be scaled by replicate count to make differences in the
# amount of information visually apparent.
make_year_change_panel_violin <- function(
    df_spp, summary_spp, species_name, y_limits,
    global_max_n = NULL, max_vwidth = 1.5, min_vwidth = 0.4,
    scale_by_n = TRUE, violin_alpha = 0.75, box_width_frac = 0.5,
    center_col = CENTER_METRIC, degenerate_shape = 23,
    degenerate_size = 2.6) {
  
  pre_lab <- paste0(species_name, "_PRE")
  post_lab <- paste0(species_name, "_POST")
  fill_colors <- POPULATION_COLORS[c(pre_lab, post_lab)]
  
  pre_sum <- summary_spp[grepl("_PRE$", summary_spp$population), , drop = FALSE]
  post_sum <- summary_spp[grepl("_POST$", summary_spp$population), , drop = FALSE]
  
  # Missing temporal populations are represented by an empty panel upstream.
  if (nrow(pre_sum) != 1 || nrow(post_sum) != 1) {
    stop("Expected one PRE and one POST summary row for ", species_name)
  }
  
  n_reps_pre <- pre_sum$n_reps[[1]]
  n_reps_post <- post_sum$n_reps[[1]]
  has_dist_pre <- n_reps_pre > 1L
  has_dist_post <- n_reps_post > 1L
  max_n <- if (!is.null(global_max_n)) global_max_n else
    max(n_reps_pre, n_reps_post, 1L)
  
  if (scale_by_n) {
    vwidth_pre <- if (has_dist_pre) {
      max(min_vwidth, max_vwidth * sqrt(n_reps_pre) / sqrt(max_n))
    } else min_vwidth
    vwidth_post <- if (has_dist_post) {
      max(min_vwidth, max_vwidth * sqrt(n_reps_post) / sqrt(max_n))
    } else min_vwidth
  } else {
    vwidth_pre <- max_vwidth
    vwidth_post <- max_vwidth
  }
  
  delta_col <- if (center_col == "median") "median_delta" else "mean_delta"
  connection_data <- data.frame(
    x = as.numeric(pre_sum$mean_year),
    y = as.numeric(pre_sum[[delta_col]]),
    xend = as.numeric(post_sum$mean_year),
    yend = as.numeric(post_sum[[delta_col]])
  )
  dot_data <- data.frame(
    x = c(as.numeric(pre_sum$mean_year), as.numeric(post_sum$mean_year)),
    y = c(as.numeric(pre_sum[[delta_col]]), as.numeric(post_sum[[delta_col]])),
    population = c(pre_lab, post_lab),
    degenerate = c(!has_dist_pre, !has_dist_post)
  )
  
  p <- ggplot2::ggplot(
    df_spp,
    ggplot2::aes(x = mean_year, y = delta_metric,
                 fill = population, color = population)
  ) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.5) +
    ggplot2::geom_vline(
      xintercept = WNS_YEAR, linetype = "dashed", linewidth = 0.7
    ) +
    ggplot2::geom_segment(
      data = connection_data,
      ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
      color = "gray50", linewidth = 0.6, inherit.aes = FALSE
    )
  
  if (has_dist_pre) {
    p <- p +
      ggplot2::geom_violin(
        data = dplyr::filter(df_spp, grepl("_PRE$", population)),
        ggplot2::aes(x = mean_year, y = delta_metric,
                     fill = population, group = population),
        width = 2 * vwidth_pre, alpha = violin_alpha, color = "black",
        linewidth = 0.5, trim = FALSE, inherit.aes = FALSE
      ) +
      ggplot2::geom_boxplot(
        data = dplyr::filter(df_spp, grepl("_PRE$", population)),
        ggplot2::aes(x = mean_year, y = delta_metric, group = population),
        width = 2 * vwidth_pre * box_width_frac, fill = "white",
        color = "black", linewidth = 0.5, outlier.shape = NA,
        coef = 1.5, inherit.aes = FALSE
      )
  }
  
  if (has_dist_post) {
    p <- p +
      ggplot2::geom_violin(
        data = dplyr::filter(df_spp, grepl("_POST$", population)),
        ggplot2::aes(x = mean_year, y = delta_metric,
                     fill = population, group = population),
        width = 2 * vwidth_post, alpha = violin_alpha, color = "black",
        linewidth = 0.5, trim = FALSE, inherit.aes = FALSE
      ) +
      ggplot2::geom_boxplot(
        data = dplyr::filter(df_spp, grepl("_POST$", population)),
        ggplot2::aes(x = mean_year, y = delta_metric, group = population),
        width = 2 * vwidth_post * box_width_frac, fill = "white",
        color = "black", linewidth = 0.5, outlier.shape = NA,
        coef = 1.5, inherit.aes = FALSE
      )
  }
  
  p +
    ggplot2::geom_point(
      data = dplyr::filter(dot_data, !degenerate),
      ggplot2::aes(x = x, y = y),
      shape = 21, size = 2, stroke = 0.7, fill = "white",
      color = "black", inherit.aes = FALSE
    ) +
    ggplot2::geom_point(
      data = dplyr::filter(dot_data, degenerate),
      ggplot2::aes(x = x, y = y, fill = population),
      shape = degenerate_shape, size = degenerate_size, stroke = 0.9,
      color = "black", inherit.aes = FALSE
    ) +
    ggplot2::scale_fill_manual(values = fill_colors) +
    ggplot2::scale_color_manual(values = fill_colors) +
    ggplot2::scale_x_continuous(
      breaks = YEAR_BREAKS, limits = YEAR_X_LIMITS, expand = c(0, 0)
    ) +
    ggplot2::coord_cartesian(ylim = y_limits) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      legend.position = "none",
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_line(linewidth = 0.5),
      axis.ticks.length.x = grid::unit(-0.12, "cm"),
      axis.text.y = ggplot2::element_text(size = 9, color = "black"),
      axis.ticks.y = ggplot2::element_line(linewidth = 0.5),
      axis.line.y = ggplot2::element_line(),
      plot.margin = ggplot2::margin(t = 5, r = 5, b = 5, l = 5)
    )
}

empty_panel <- function() ggplot2::ggplot() + ggplot2::theme_void()

# Publication-friendly labels for the sampling strategies used in plot titles.
format_strategy_name <- function(strategy_name) {
  strategy_labels <- c(
    best_n = "Best N",
    n_5 = "N = 5",
    max_equal = "Max Equal",
    all_available = "All Available"
  )
  unname(strategy_labels[strategy_name])
}

# A shared header row places species names directly above the plot columns.
make_species_header_row <- function() {
  header_panels <- lapply(species_list, function(spp) {
    ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0, y = 0, label = spp,
                        size = 4, fontface = "bold") +
      ggplot2::xlim(-1, 1) + ggplot2::ylim(-1, 1) +
      ggplot2::theme_void() +
      ggplot2::theme(plot.margin = ggplot2::margin(0, 5, 0, 5))
  })
  patchwork::wrap_plots(
    c(list(ggplot2::ggplot() + ggplot2::theme_void()), header_panels),
    nrow = 1,
    widths = c(0.04, rep(1, length(species_list)))
  )
}

# Assemble a complete multi-species year-change figure for one strategy.
# The left strip carries metric labels, the top row carries species labels,
# and the bottom row carries sample-count bubbles. The same y-limit is used
# across species within each metric to support visual comparison.
build_year_change_figure <- function(strategy_name, data_type = "het",
                                     metric_subset = HET_PLOT_METRICS,
                                     print_diagnostics = TRUE) {
  if (data_type == "het") {
    prepared <- prepare_het_strategy(strategy_name)
    data_list <- prepared$data
    summary_list <- prepared$summary
    limits_list <- prepared$limits
    bubble_row <- bubble_row_het
    metrics_available <- HET_PLOT_METRICS
  } else if (data_type == "ar") {
    if (strategy_name != "all_available") {
      stop("AR year-change plots are only configured for all_available.")
    }
    data_list <- yc_data_list_ar
    summary_list <- yc_sum_list_ar
    limits_list <- y_lim_list_ar
    bubble_row <- bubble_row_ar
    metrics_available <- AR_PLOT_METRICS
  } else {
    stop("data_type must be 'het' or 'ar'.")
  }
  
  unavailable <- setdiff(metric_subset, metrics_available)
  if (length(unavailable)) {
    stop("Unavailable metric(s): ", paste(unavailable, collapse = ", "))
  }
  
  if (print_diagnostics) {
    message("\nYear-change strategy: ", strategy_name, " | ", data_type)
    for (metric in metric_subset) {
      degenerate <- summary_list[[metric]] |>
        dplyr::filter(n_reps <= 1) |>
        dplyr::select(species, population, n_reps)
      if (nrow(degenerate)) {
        message("Degenerate/single-replicate sides for ", metric, ":")
        print(degenerate)
      }
    }
  }
  
  metric_rows <- lapply(metric_subset, function(metric) {
    metric_summary <- summary_list[[metric]]
    global_max_n <- if (nrow(metric_summary)) {
      max(metric_summary$n_reps, na.rm = TRUE)
    } else 1
    
    panels <- lapply(species_list, function(spp) {
      df_spp <- data_list[[metric]] |>
        dplyr::filter(species == spp)
      sum_spp <- metric_summary |>
        dplyr::filter(species == spp)
      
      # Missing strategy/species combinations are made explicit as blank
      # panels; no data are fabricated or substituted from another strategy.
      if (!nrow(df_spp) ||
          !any(grepl("_PRE$", sum_spp$population)) ||
          !any(grepl("_POST$", sum_spp$population))) {
        warning("No complete PRE/POST data for ", spp, " / ", metric,
                " / ", strategy_name, call. = FALSE)
        return(empty_panel())
      }
      
      make_year_change_panel_violin(
        df_spp = df_spp,
        summary_spp = sum_spp,
        species_name = spp,
        y_limits = limits_list[[metric]],
        global_max_n = global_max_n,
        scale_by_n = TRUE,
        center_col = CENTER_METRIC
      )
    })
    
    label_strip <- ggplot2::ggplot() +
      ggplot2::annotate(
        "text", x = 0, y = 0, label = metric,
        angle = 90, size = 4, fontface = "bold"
      ) +
      ggplot2::theme_void()
    
    patchwork::wrap_plots(
      c(list(label_strip), panels),
      nrow = 1,
      widths = c(0.04, rep(1, length(species_list)))
    )
  })
  
  plot_title <- if (data_type == "ar") {
    "Changes in Genetic Diversity over Time | All Available"
  } else {
    paste("Changes in Genetic Diversity over Time |",
          format_strategy_name(strategy_name))
  }
  
  patchwork::wrap_plots(
    c(list(make_species_header_row()), metric_rows, list(bubble_row)),
    ncol = 1
  ) +
    patchwork::plot_layout(
      heights = c(0.22, rep(1, length(metric_rows)), 0.45)
    ) +
    patchwork::plot_annotation(
      title = plot_title,
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(
          size = 15, face = "bold", hjust = 0.5,
          margin = ggplot2::margin(b = 8)
        )
      )
    )
}

# Generate the four strategy-specific heterozygosity composites. Each is
# prepared from PHASE1_obs_long using its own strategy label.
year_change_strategy_figures <- setNames(
  lapply(HET_STRATEGIES, function(strategy) {
    build_year_change_figure(strategy, data_type = "het")
  }),
  HET_STRATEGIES
)

# AR-only all_available composite.
fig_all_available_ar <- build_year_change_figure(
  "all_available", data_type = "ar", metric_subset = "AR"
)

# Combined all_available heterozygosity + AR composite, preserving the
# two bubble rows used by the updated script.
all_available_het_rows <- {
  het_prepared <- prepare_het_strategy("all_available")
  # The full heterozygosity figure contains its bubble row. To combine the
  # rows with the AR figure, extract the prepared metric rows directly.
  het_metric_rows <- lapply(HET_PLOT_METRICS, function(metric) {
    metric_summary <- het_prepared$summary[[metric]]
    global_max_n <- max(metric_summary$n_reps, na.rm = TRUE)
    panels <- lapply(species_list, function(spp) {
      df_spp <- het_prepared$data[[metric]] |>
        dplyr::filter(species == spp)
      sum_spp <- metric_summary |>
        dplyr::filter(species == spp)
      if (!nrow(df_spp) ||
          !any(grepl("_PRE$", sum_spp$population)) ||
          !any(grepl("_POST$", sum_spp$population))) return(empty_panel())
      make_year_change_panel_violin(
        df_spp, sum_spp, spp, het_prepared$limits[[metric]],
        global_max_n = global_max_n
      )
    })
    label_strip <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0, y = 0, label = metric,
                        angle = 90, size = 4, fontface = "bold") +
      ggplot2::theme_void()
    patchwork::wrap_plots(
      c(list(label_strip), panels), nrow = 1,
      widths = c(0.04, rep(1, length(species_list)))
    )
  })
  het_metric_rows
}

ar_metric_rows <- {
  metric <- "AR"
  metric_summary <- yc_sum_list_ar[[metric]]
  global_max_n <- max(metric_summary$n_reps, na.rm = TRUE)
  panels <- lapply(species_list, function(spp) {
    df_spp <- yc_data_list_ar[[metric]] |>
      dplyr::filter(species == spp)
    sum_spp <- metric_summary |>
      dplyr::filter(species == spp)
    if (!nrow(df_spp) ||
        !any(grepl("_PRE$", sum_spp$population)) ||
        !any(grepl("_POST$", sum_spp$population))) return(empty_panel())
    make_year_change_panel_violin(
      df_spp, sum_spp, spp, y_lim_list_ar[[metric]],
      global_max_n = global_max_n
    )
  })
  label_strip <- ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0, label = metric,
                      angle = 90, size = 4, fontface = "bold") +
    ggplot2::theme_void()
  list(patchwork::wrap_plots(
    c(list(label_strip), panels), nrow = 1,
    widths = c(0.04, rep(1, length(species_list)))
  ))
}

combined_fig_all_available <- patchwork::wrap_plots(
  c(
    list(make_species_header_row()),
    all_available_het_rows,
    list(bubble_row_het),
    ar_metric_rows,
    list(bubble_row_ar)
  ),
  ncol = 1
) +
  patchwork::plot_layout(
    heights = c(0.22, 1, 1, 1, 1, 0.45, 1, 0.45)
  ) +
  patchwork::plot_annotation(
    title = "Changes in Genetic Diversity over Time | All Available",
    theme = ggplot2::theme(
      plot.title = ggplot2::element_text(
        size = 15, face = "bold", hjust = 0.5,
        margin = ggplot2::margin(b = 8)
      )
    )
  )

# Build one figure per species, combining best_n heterozygosity metrics with
# all_available AR and the corresponding heterozygosity sample-count row.
# Species-specific figures: best_n heterozygosity + all_available AR + the
# corresponding heterozygosity sample-count bubble row.
bestn_prepared <- prepare_het_strategy("best_n")

build_species_yc_figure <- function(species_name) {
  het_rows <- lapply(HET_PLOT_METRICS, function(metric) {
    df_spp <- bestn_prepared$data[[metric]] |>
      dplyr::filter(species == species_name)
    sum_spp <- bestn_prepared$summary[[metric]] |>
      dplyr::filter(species == species_name)
    if (!nrow(df_spp) ||
        !any(grepl("_PRE$", sum_spp$population)) ||
        !any(grepl("_POST$", sum_spp$population))) {
      warning("No best_n data for ", species_name, " / ", metric,
              call. = FALSE)
      panel <- empty_panel()
    } else {
      panel <- make_year_change_panel_violin(
        df_spp = df_spp,
        summary_spp = sum_spp,
        species_name = species_name,
        y_limits = bestn_prepared$limits[[metric]],
        global_max_n = max(bestn_prepared$summary[[metric]]$n_reps,
                           na.rm = TRUE)
      )
    }
    label <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0, y = 0, label = metric,
                        angle = 90, size = 4, fontface = "bold") +
      ggplot2::theme_void()
    patchwork::wrap_plots(list(label, panel), nrow = 1,
                          widths = c(0.06, 1))
  })
  
  ar_metric <- "AR"
  ar_df <- yc_data_list_ar[[ar_metric]] |>
    dplyr::filter(species == species_name)
  ar_sum <- yc_sum_list_ar[[ar_metric]] |>
    dplyr::filter(species == species_name)
  if (!nrow(ar_df) ||
      !any(grepl("_PRE$", ar_sum$population)) ||
      !any(grepl("_POST$", ar_sum$population))) {
    warning("No all_available AR data for ", species_name, call. = FALSE)
    ar_panel <- empty_panel()
  } else {
    ar_panel <- make_year_change_panel_violin(
      df_spp = ar_df, summary_spp = ar_sum,
      species_name = species_name,
      y_limits = y_lim_list_ar[[ar_metric]],
      global_max_n = max(yc_sum_list_ar[[ar_metric]]$n_reps, na.rm = TRUE)
    )
  }
  ar_label <- ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0, label = ar_metric,
                      angle = 90, size = 4, fontface = "bold") +
    ggplot2::theme_void()
  ar_row <- patchwork::wrap_plots(list(ar_label, ar_panel),
                                  nrow = 1, widths = c(0.06, 1))
  
  spp_bubble <- bubble_panels_het[[species_name]]
  bubble_row <- patchwork::wrap_plots(
    list(ggplot2::ggplot() + ggplot2::theme_void(), spp_bubble),
    nrow = 1, widths = c(0.06, 1)
  )
  
  patchwork::wrap_plots(
    c(het_rows, list(ar_row), list(bubble_row)),
    ncol = 1
  ) +
    patchwork::plot_layout(heights = c(rep(1, length(het_rows)), 1, 0.45)) +
    patchwork::plot_annotation(
      title = paste(
        "Changes in Genetic Diversity over Time |",
        "Best N (heterozygosity) + All Available (AR)"
      ),
      subtitle = species_name,
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(
          size = 13, face = "bold", hjust = 0.5,
          margin = ggplot2::margin(b = 4)
        ),
        plot.subtitle = ggplot2::element_text(
          size = 12, face = "bold", hjust = 0.5,
          margin = ggplot2::margin(b = 6)
        )
      )
    )
}

species_year_change_figures <- setNames(
  lapply(species_list, build_species_yc_figure),
  species_list
)


## ============================================================================
## 4. SAVE YEAR-CHANGE FIGURES
## ============================================================================

# Export the completed year-change composites as vector PDFs. The dimensions
# are set above and include room for the shared species header and plot title.
## ============================================================================

for (strategy in HET_STRATEGIES) {
  ggplot2::ggsave(
    filename = file.path(
      PLOT_DIR_YEAR, paste0("year_change_", strategy, "_Fis.pdf")
    ),
    plot = year_change_strategy_figures[[strategy]],
    width = YEAR_FIG_WIDTH,
    height = length(HET_PLOT_METRICS) * YEAR_METRIC_HEIGHT +
      YEAR_BUBBLE_HEIGHT + YEAR_HEADER_TITLE_HEIGHT,
    units = "in"
  )
}

ggplot2::ggsave(
  filename = file.path(PLOT_DIR_YEAR, "year_change_AR_all_available.pdf"),
  plot = fig_all_available_ar,
  width = YEAR_FIG_WIDTH,
  height = YEAR_METRIC_HEIGHT + YEAR_BUBBLE_HEIGHT +
    YEAR_HEADER_TITLE_HEIGHT,
  units = "in"
)

ggplot2::ggsave(
  filename = file.path(
    PLOT_DIR_YEAR, "year_change_all_available_het_plus_AR.pdf"
  ),
  plot = combined_fig_all_available,
  width = YEAR_FIG_WIDTH,
  height = YEAR_COMBINED_HEIGHT,
  units = "in"
)

for (spp in species_list) {
  ggplot2::ggsave(
    filename = file.path(
      PLOT_DIR_YEAR,
      paste0("year_change_", spp, "_bestn_het_AR_allavail.pdf")
    ),
    plot = species_year_change_figures[[spp]],
    width = SPECIES_FIG_WIDTH,
    height = SPECIES_FIG_HEIGHT + YEAR_HEADER_TITLE_HEIGHT,
    units = "in"
  )
}


## ============================================================================
## 5. PHASE 2 HISTOGRAM INPUTS
## ============================================================================

# Prepare the Phase 2 histogram inputs. The updated all_available workflow
# combines the augmented heterozygosity delta/inference objects with the
# original AR delta/inference objects. This is deliberate: AR is not part of
# the augmented heterozygosity object.
# The updated all_available histogram workflow combines the augmented
# heterozygosity delta/inference objects with the original AR delta/inference
# objects. This is deliberate: AR is not part of the augmented He object.
PHASE2_delta_long_combined_all_available <- PHASE2_delta_long |>
  dplyr::filter(strategy == "all_available")

PHASE2_all_available_inference_combined <- dplyr::bind_rows(
  PHASE2_he_inference |>
    dplyr::filter(strategy == "all_available"),
  PHASE2_ar_inference |>
    dplyr::filter(strategy == "all_available")
)

# Interpolate the density height at a specified x value. This replaces reliance
# on a helper function defined elsewhere in the analysis workspace.
get_density_height <- function(x, at) {
  x <- x[is.finite(x)]
  if (length(x) < 2 || !is.finite(at)) return(0)
  d <- stats::density(x)
  approx(d$x, d$y, xout = at, rule = 2)$y
}


## ============================================================================
## 6. RESAMPLED STRATEGY HISTOGRAMS: best_n AND n_5
## ============================================================================

# RESAMPLED HISTOGRAMS
# Draw one species × metric density panel. The observed replicate distribution
# is overlaid on the null distribution; vertical segments mark their means and
# zero provides a reference for the direction of change. Shared x/y limits are
# calculated across species for each metric in the composite-building function.
# Density-based panel from the updated resampled histogram section. Shared
# x- and y-axis limits are calculated across all species for each metric.
plot_delta_resampled <- function(delta_long, spp, metric_name, strategy_name,
                                 obs_color, obs_mean_color,
                                 shared_max_h, shared_x_lim) {
  obs_df <- delta_long |>
    dplyr::filter(
      species == spp, metric == metric_name,
      strategy == strategy_name, type == "Observed"
    )
  null_df <- delta_long |>
    dplyr::filter(
      species == spp, metric == metric_name,
      strategy == strategy_name, type == "Null"
    )
  
  if (nrow(obs_df) < 2 || nrow(null_df) < 2) return(NULL)
  
  obs_mean <- mean(obs_df$delta_mean)
  null_mean <- mean(null_df$delta_mean)
  obs_h <- get_density_height(obs_df$delta_mean, obs_mean)
  null_h <- get_density_height(null_df$delta_mean, null_mean)
  
  ggplot2::ggplot() +
    ggplot2::geom_density(
      data = null_df, ggplot2::aes(x = delta_mean),
      fill = "grey70", color = "grey40", alpha = 0.5, linewidth = 0.6
    ) +
    ggplot2::geom_density(
      data = obs_df, ggplot2::aes(x = delta_mean),
      fill = obs_color, color = obs_mean_color, alpha = 0.35,
      linewidth = 0.8
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(x = null_mean, xend = null_mean, y = 0, yend = null_h),
      color = "grey30", linewidth = 0.7
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(x = obs_mean, xend = obs_mean, y = 0, yend = obs_h),
      color = obs_mean_color, linewidth = 0.9
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(x = 0, xend = 0, y = 0, yend = shared_max_h),
      linetype = "dotted", color = "black", linewidth = 0.4
    ) +
    ggplot2::coord_cartesian(
      xlim = shared_x_lim, ylim = c(0, shared_max_h)
    ) +
    ggplot2::labs(
      title = paste0(spp, " — ", metric_name),
      subtitle = paste0("Strategy: ", strategy_name),
      x = expression(Delta ~ "(POST − PRE)"),
      y = "Density"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold"),
      legend.position = "none"
    )
}

# For each metric, first inspect all species to calculate common x-axis limits
# and a common maximum density. Then draw each species with those shared scales
# and stack the metric rows into one composite image.
make_resampled_histogram_composite <- function(delta_long, metrics,
                                               species_list, strategy,
                                               out_path, title) {
  rows <- list()
  
  for (metric in metrics) {
    x_values <- numeric()
    shared_max_h <- 0
    
    for (spp in species_list) {
      obs_tmp <- delta_long |>
        dplyr::filter(
          species == spp, metric == !!metric,
          strategy == !!strategy, type == "Observed"
        )
      null_tmp <- delta_long |>
        dplyr::filter(
          species == spp, metric == !!metric,
          strategy == !!strategy, type == "Null"
        )
      
      if (nrow(obs_tmp) > 1 && nrow(null_tmp) > 1) {
        x_values <- c(x_values, obs_tmp$delta_mean, null_tmp$delta_mean)
        shared_max_h <- max(
          shared_max_h,
          max(stats::density(obs_tmp$delta_mean, n = 2048)$y),
          max(stats::density(null_tmp$delta_mean, n = 2048)$y)
        )
      }
    }
    
    if (!length(x_values)) {
      warning("No observed/null histogram data for ", strategy, " / ", metric)
      next
    }
    
    shared_x_lim <- range(x_values, na.rm = TRUE)
    shared_max_h <- shared_max_h * 1.10
    
    species_panels <- lapply(species_list, function(spp) {
      p <- plot_delta_resampled(
        delta_long = delta_long,
        spp = spp,
        metric_name = metric,
        strategy_name = strategy,
        obs_color = POPULATION_COLORS[paste0(spp, "_PRE")],
        obs_mean_color = POPULATION_COLORS[paste0(spp, "_POST")],
        shared_max_h = shared_max_h,
        shared_x_lim = shared_x_lim
      )
      
      if (is.null(p)) return(empty_panel())
      
      p <- p + ggplot2::theme(
        axis.title.x = ggplot2::element_blank(),
        axis.title.y = ggplot2::element_blank(),
        plot.title = ggplot2::element_blank(),
        plot.subtitle = ggplot2::element_blank(),
        axis.text = ggplot2::element_text(size = 7)
      )
      if (spp == species_list[1]) {
        p <- p + ggplot2::labs(y = metric) +
          ggplot2::theme(axis.title.y = ggplot2::element_text(
            size = 9, face = "bold"
          ))
      }
      if (metric == metrics[1]) {
        p <- p + ggplot2::labs(title = spp) +
          ggplot2::theme(plot.title = ggplot2::element_text(
            size = 11, face = "bold", hjust = 0.5
          ))
      }
      p
    })
    
    rows[[metric]] <- patchwork::wrap_plots(species_panels, nrow = 1)
  }
  
  if (!length(rows)) stop("No histogram rows were available for ", strategy)
  
  composite <- patchwork::wrap_plots(rows, ncol = 1) +
    patchwork::plot_annotation(title = title)
  
  ggplot2::ggsave(
    filename = out_path,
    plot = composite,
    width = HIST_FIG_WIDTH,
    height = HIST_ROW_HEIGHT * length(rows) + HIST_EXTRA_HEIGHT,
    dpi = HIST_DPI
  )
  invisible(composite)
}

# Create both resampled strategy composites from the same explicit function.
for (strategy in c("best_n", "n_5")) {
  make_resampled_histogram_composite(
    delta_long = PHASE2_delta_long,
    metrics = RESAMPLED_HIST_METRICS,
    species_list = species_list,
    strategy = strategy,
    title = paste(strategy, "| Ho, He, pi, Fis"),
    out_path = file.path(
      PLOT_DIR_HIST,
      paste0(strategy, "_shared_axes_Ho_He_pi_Fis.png")
    )
  )
}


## ============================================================================
## 7. ALL_AVAILABLE HISTOGRAMS: CORRECTED HET METRICS + AR
## ============================================================================

# Unlike the resampled plots, all_available has one observed estimate per
# species/metric. The null distribution is shown as a density, with the
# observed estimate and the 95th/99th percentile bounds marked as vertical lines.
## ============================================================================

plot_delta_all_available <- function(delta_long, inference_table, spp,
                                     metric_name, strategy_name = "all_available",
                                     obs_color, shared_max_h, shared_x_lim) {
  null_df <- delta_long |>
    dplyr::filter(
      species == spp, metric == metric_name,
      strategy == strategy_name, type == "Null"
    )
  inf_df <- inference_table |>
    dplyr::filter(
      species == spp, metric == metric_name, strategy == strategy_name
    )
  
  if (nrow(null_df) < 2 || nrow(inf_df) != 1) return(NULL)
  
  obs_value <- inf_df$obs_mean_delta[[1]]
  q95_lower <- inf_df$q95_lower[[1]]
  q95_upper <- inf_df$q95_upper[[1]]
  q99_lower <- inf_df$q99_lower[[1]]
  q99_upper <- inf_df$q99_upper[[1]]
  null_mean <- mean(null_df$delta_mean)
  
  null_h <- get_density_height(null_df$delta_mean, null_mean)
  
  ggplot2::ggplot() +
    ggplot2::geom_density(
      data = null_df, ggplot2::aes(x = delta_mean),
      fill = "grey70", color = "grey40", alpha = 0.5, linewidth = 0.6
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(x = q99_lower, xend = q99_lower, y = 0, yend = shared_max_h),
      linetype = "longdash", color = "grey35", linewidth = 0.5
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(x = q99_upper, xend = q99_upper, y = 0, yend = shared_max_h),
      linetype = "longdash", color = "grey35", linewidth = 0.5
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(x = q95_lower, xend = q95_lower, y = 0, yend = shared_max_h),
      linetype = "dashed", color = "grey35", linewidth = 0.5
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(x = q95_upper, xend = q95_upper, y = 0, yend = shared_max_h),
      linetype = "dashed", color = "grey35", linewidth = 0.5
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(x = null_mean, xend = null_mean, y = 0, yend = null_h),
      color = "grey25", linewidth = 0.7
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(x = obs_value, xend = obs_value, y = 0, yend = shared_max_h),
      color = obs_color, linewidth = 1.4
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(x = 0, xend = 0, y = 0, yend = shared_max_h),
      linetype = "dotted", color = "black", linewidth = 0.6
    ) +
    ggplot2::coord_cartesian(
      xlim = shared_x_lim, ylim = c(0, shared_max_h)
    ) +
    ggplot2::labs(
      title = paste0(spp, " — ", metric_name),
      subtitle = paste0("Strategy: ", strategy_name),
      x = expression(Delta ~ "(POST − PRE)"),
      y = "Density"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold"),
      legend.position = "none"
    )
}

# As above, determine common metric-specific axes across species before
# constructing the panels. This makes the distributions and observed values
# directly comparable across the five species.
make_all_available_histogram_composite <- function(delta_long,
                                                   inference_table,
                                                   metrics, species_list,
                                                   out_path, title) {
  rows <- list()
  
  for (metric in metrics) {
    x_values <- numeric()
    shared_max_h <- 0
    
    for (spp in species_list) {
      null_tmp <- delta_long |>
        dplyr::filter(
          species == spp, metric == !!metric,
          strategy == "all_available", type == "Null"
        )
      inf_tmp <- inference_table |>
        dplyr::filter(
          species == spp, metric == !!metric, strategy == "all_available"
        )
      
      if (nrow(null_tmp) > 2) {
        d <- stats::density(null_tmp$delta_mean)
        shared_max_h <- max(shared_max_h, max(d$y))
        x_values <- c(x_values, null_tmp$delta_mean)
      }
      if (nrow(inf_tmp) == 1) {
        x_values <- c(
          x_values,
          inf_tmp$obs_mean_delta,
          inf_tmp$q95_lower, inf_tmp$q95_upper,
          inf_tmp$q99_lower, inf_tmp$q99_upper
        )
      }
    }
    
    if (!length(x_values) || shared_max_h <= 0) {
      warning("No all_available histogram data for metric ", metric)
      next
    }
    
    shared_x_lim <- range(x_values, na.rm = TRUE)
    
    species_panels <- lapply(species_list, function(spp) {
      p <- plot_delta_all_available(
        delta_long = delta_long,
        inference_table = inference_table,
        spp = spp,
        metric_name = metric,
        strategy_name = "all_available",
        obs_color = POPULATION_COLORS[paste0(spp, "_PRE")],
        shared_max_h = shared_max_h,
        shared_x_lim = shared_x_lim
      )
      if (is.null(p)) return(empty_panel())
      
      p <- p + ggplot2::theme(
        axis.title.x = ggplot2::element_blank(),
        axis.title.y = ggplot2::element_blank(),
        plot.title = ggplot2::element_blank(),
        plot.subtitle = ggplot2::element_blank(),
        axis.text = ggplot2::element_text(size = 8)
      )
      if (spp == species_list[1]) {
        p <- p + ggplot2::labs(y = metric) +
          ggplot2::theme(axis.title.y = ggplot2::element_text(
            size = 9, face = "bold"
          ))
      }
      if (metric == metrics[1]) {
        p <- p + ggplot2::labs(title = spp) +
          ggplot2::theme(plot.title = ggplot2::element_text(
            size = 13, face = "bold", hjust = 0.5
          ))
      }
      p
    })
    
    rows[[metric]] <- patchwork::wrap_plots(species_panels, nrow = 1)
  }
  
  if (!length(rows)) stop("No all_available histogram rows were available.")
  
  composite <- patchwork::wrap_plots(rows, ncol = 1) +
    patchwork::plot_annotation(
      title = title,
      theme = ggplot2::theme(plot.title = ggplot2::element_text(
        size = 14, face = "bold"
      ))
    )
  
  ggplot2::ggsave(
    filename = out_path,
    plot = composite,
    width = HIST_FIG_WIDTH,
    height = HIST_ROW_HEIGHT * length(rows) + HIST_EXTRA_HEIGHT,
    dpi = HIST_DPI
  )
  invisible(composite)
}

make_all_available_histogram_composite(
  delta_long = PHASE2_delta_long_combined_all_available,
  inference_table = PHASE2_all_available_inference_combined,
  metrics = ALL_AVAILABLE_HIST_METRICS,
  species_list = species_list,
  title = "all_available | Ho, He, pi, Fis, and AR",
  out_path = file.path(
    PLOT_DIR_HIST,
    "all_available_shared_axes_Ho_He_pi_Fis_AR.png"
  )
)
