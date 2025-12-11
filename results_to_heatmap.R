# ---- Helpers & libraries ----
get_filename <- function(full_path) {
  sub("\\..*", "", basename(full_path))
}

# ---- Main analysis function ----
run_association_analysis <- function(input_dir,
                                     type,
                                     output_dir,
                                     alpha = 0.05,
                                     min_Nnz = 5) {
  # Libraries needed (same as notebook)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(arrow)
  library(rstatix)

  # Build base directory for this type
  base_dir <- file.path(input_dir, type)

  if (!dir.exists(base_dir)) {
    stop(sprintf("Input directory for type '%s' does not exist: %s", type, base_dir))
  }

  # Find all parquet files
  all_files <- list.files(base_dir, recursive = TRUE, full.names = TRUE)
  all_files <- sort(all_files)

  if (length(all_files) == 0) {
    message(sprintf("No files found in %s for type '%s'. Nothing to do.", base_dir, type))
    return(invisible(NULL))
  }

  # Read all results
  results_list <- lapply(all_files, function(path) {
    arrow::read_parquet(path)
  })

  # Combined table just to compute global min FDR
  combined <- dplyr::bind_rows(results_list)

  if (!"fdr" %in% names(combined)) {
    stop("Column 'fdr' not found in input data.")
  }

  global_min_fdr <- min(combined$fdr, na.rm = TRUE)

  # Only proceed if we have at least one FDR <= alpha
  if (!is.finite(global_min_fdr) || is.na(global_min_fdr) || global_min_fdr > alpha) {
    message(sprintf(
      "No significant results for type '%s' (min FDR = %g > alpha = %g). No plot will be saved.",
      type, global_min_fdr, alpha
    ))
    return(invisible(NULL))
  }

  # Prepare per-model associations
  model_associations <- lapply(results_list, function(res) {
    res %>%
      mutate(
        bacterium        = .data$feature,
        Nnz              = .data$N,
        full_p_adjusted  = .data$fdr,
        Estimate         = .data$coef
      ) %>%
      add_significance(
        p.col      = "full_p_adjusted",
        output.col = "full_p_adjusted.signif"
      )
  })

  # Bind all models together and tag each with its model name (filename)
  all_mods <- bind_rows(lapply(seq_along(model_associations), function(i) {
    model_associations[[i]] %>%
      mutate(model = get_filename(all_files[[i]]))
  }))

  # Keep only bacteria that are significant in at least one model
  sig_bac <- all_mods %>%
    filter(full_p_adjusted < alpha) %>%
    distinct(bacterium)

  if (nrow(sig_bac) == 0) {
    message(sprintf(
      "After filtering, no significant bacteria remain for type '%s'. No plot will be saved.",
      type
    ))
    return(invisible(NULL))
  }

  # Build full bacteria × model grid, keep Estimate only if significant & Nnz >= min_Nnz
  heat <- expand_grid(
    bacterium = sig_bac$bacterium,
    model     = unique(all_mods$model)
  ) %>%
    left_join(
      all_mods %>%
        select(bacterium, model, Estimate, full_p_adjusted, full_p_adjusted.signif, Nnz),
      by = c("bacterium", "model")
    ) %>%
    mutate(
      Estimate     = ifelse(full_p_adjusted < alpha & Nnz >= min_Nnz, Estimate, NA_real_),
      significance = ifelse(is.na(Estimate), "", full_p_adjusted.signif),
      bacterium    = factor(bacterium)
    )

  if (all(is.na(heat$Estimate))) {
    message(sprintf(
      "All estimates are non-significant after alpha/Nnz filtering for type '%s'. No plot will be saved.",
      type
    ))
    return(invisible(NULL))
  }

  # Symmetric limits for color scale
  lim <- max(abs(heat$Estimate), na.rm = TRUE)
  if (!is.finite(lim) || lim == 0) lim <- 1

  # Plot (same style as notebook, plus a title)
  p <- ggplot(heat, aes(x = model, y = bacterium, fill = Estimate)) +
    geom_tile(color = "black", width = 0.95, height = 0.95, linewidth = 0.3) +
    scale_fill_gradient2(
      name     = "Coefficient",
      low      = "#3B4CC0",
      mid      = "#F06C74",
      high     = "#F5E64B",
      midpoint = 0,
      limits   = c(-lim, lim),
      na.value = "white"
    ) +
    scale_x_discrete(position = "top") +
    coord_fixed(clip = "off") +
    labs(
      x     = NULL,
      y     = NULL,
      title = sprintf("Significant associations (%s)", type)
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.position  = "top",
      legend.direction = "horizontal",
      axis.text.x      = element_text(angle = 45, hjust = 0),
      axis.ticks       = element_blank(),
      plot.margin      = margin(10, 30, 10, 10)
    ) +
    geom_text(aes(label = significance))

  # Ensure output directory exists and save plot
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  out_file <- file.path(output_dir, paste0("association_heatmap_", type, ".png"))

  ggsave(
    filename = out_file,
    plot     = p,
    width    = 10,
    height   = 8,
    dpi      = 300
  )

  message(sprintf("Saved heatmap for type '%s' to: %s", type, out_file))

  invisible(list(
    plot     = p,
    file     = out_file,
    min_fdr  = global_min_fdr,
    type     = type
  ))
}

# ---- "main" function that calls the analysis for aux and trp ----
main <- function() {
  # Constant input/output dirs (adjust to your layout)
  input_dir  <- "../data/functional_germany/associations_output"
  output_dir <- "../data/functional_germany/association_plots"

  # Ensure output directory exists
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  # Run for the two requested types
  run_association_analysis(input_dir, "aux", output_dir)
  run_association_analysis(input_dir, "trp", output_dir)

  invisible(NULL)
}

main()
