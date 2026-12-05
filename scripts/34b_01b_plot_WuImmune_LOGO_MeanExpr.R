
# ============================================================
# Script 34b_01b: Visualize MeanExpr Cytotoxic LOGO results
# Dataset: WuImmune
# ============================================================

library(ggplot2)

start_time <- Sys.time()

# 1. Input and output paths

input_file <- paste0(
  "results/LOGO/pilot/",
  "WuImmune_LOGO_MeanExpr_comparison.csv"
)

# Main LOGO figures directory

main_dir <- "figures/Leave_out_genes"

# Create separate folders for all selected modules

selected_modules <- c(
  "Cytotoxic",
  "Plasma_cell_differentiation",
  "Memory_B_cell",
  "Class_switch",
  "IFN_high_DC",
  "IFN_responsive_B",
  "IFN_stimulated_lymphocyte",
  "IFN_stimulated",
  "B_cell_identity"
)

for (module_name in selected_modules) {

  dir.create(
    file.path(main_dir, module_name),
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# Current module and scoring method

output_dir <- file.path(
  main_dir,
  "Cytotoxic",
  "MeanExpr"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# 2. Load existing LOGO comparison results

stopifnot(file.exists(input_file))

results <- read.csv(
  input_file,
  stringsAsFactors = FALSE
)

expected_genes <- c(
  "NKG7", "GNLY", "PRF1", "GZMB",
  "GZMH", "CTSW", "KLRD1", "FGFBP2"
)

metrics <- c(
  "Spearman",
  "Pearson",
  "Mean_signed_change",
  "Mean_absolute_change",
  "RMSE"
)

stopifnot(
  nrow(results) == 8,
  all(metrics %in% names(results)),
  !anyDuplicated(results$Removed_gene),
  setequal(
    results$Removed_gene,
    expected_genes
  ),
  all(results$Method == "MeanExpr"),
  all(
    results$Original_module ==
      "Cytotoxic_module"
  ),
  all(
    is.finite(
      as.matrix(results[, metrics])
    )
  )
)

cat("Input validation: PASS\n")
cat("LOGO variants:", nrow(results), "\n")

# 3. Calculate ranking disruption

results$Ranking_disruption <-
  1 - results$Spearman

# 4. Common presentation theme

plot_theme <- theme_minimal(
  base_size = 14
) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 17
    ),
    plot.subtitle = element_text(
      size = 11,
      colour = "grey35"
    ),
    axis.title = element_text(
      face = "bold"
    ),
    axis.text = element_text(
      colour = "black"
    ),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.caption = element_text(
      size = 10,
      colour = "grey40"
    ),
    plot.margin = margin(15, 25, 15, 15)
  )

subtitle_text <- paste(
  "MeanExpr | Cytotoxic module |",
  "50,063 cells | 8 LOGO variants"
)

# 5. Function to save PNG and PDF

save_figure <- function(
    plot,
    filename,
    width = 10,
    height = 6
) {

  ggsave(
    filename = file.path(
      output_dir,
      paste0(filename, ".png")
    ),
    plot = plot,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    filename = file.path(
      output_dir,
      paste0(filename, ".pdf")
    ),
    plot = plot,
    width = width,
    height = height,
    bg = "white"
  )

  cat("Saved:", filename, "\n")
}

# ============================================================
# FIGURE 1: Spearman correlation
# ============================================================

p1 <- ggplot(
  results,
  aes(
    x = reorder(Removed_gene, -Spearman),
    y = Spearman
  )
) +
  geom_segment(
    aes(
      xend = reorder(Removed_gene, -Spearman),
      y = 0.94,
      yend = Spearman
    ),
    colour = "#9DBDD9",
    linewidth = 1.2
  ) +
  geom_point(
    colour = "#326B9D",
    size = 4
  ) +
  geom_text(
    aes(label = sprintf("%.4f", Spearman)),
    hjust = -0.3,
    size = 4
  ) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    colour = "grey45"
  ) +
  scale_y_continuous(
    breaks = seq(0.94, 1, 0.01)
  ) +
  coord_flip(
    ylim = c(0.94, 1.009)
  ) +
  labs(
    title = "Cell ranking stability after gene removal",
    subtitle = subtitle_text,
    x = "Removed gene",
    y = "Spearman correlation",
    caption = paste(
      "Correlation between original and modified scores.",
      "Axis starts at 0.94."
    )
  ) +
  plot_theme

save_figure(
  p1,
  "WuImmune_LOGO_MeanExpr_Spearman"
)

# ============================================================
# FIGURE 2: Pearson correlation
# ============================================================

p2 <- ggplot(
  results,
  aes(
    x = reorder(Removed_gene, -Pearson),
    y = Pearson
  )
) +
  geom_segment(
    aes(
      xend = reorder(Removed_gene, -Pearson),
      y = 0.98,
      yend = Pearson
    ),
    colour = "#A6D3BE",
    linewidth = 1.2
  ) +
  geom_point(
    colour = "#26835B",
    size = 4
  ) +
  geom_text(
    aes(label = sprintf("%.4f", Pearson)),
    hjust = -0.3,
    size = 4
  ) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    colour = "grey45"
  ) +
  scale_y_continuous(
    breaks = seq(0.98, 1, 0.005)
  ) +
  coord_flip(
    ylim = c(0.98, 1.004)
  ) +
  labs(
    title = "Linear score stability after gene removal",
    subtitle = subtitle_text,
    x = "Removed gene",
    y = "Pearson correlation",
    caption = paste(
      "Correlation between original and modified scores.",
      "Axis starts at 0.98."
    )
  ) +
  plot_theme

save_figure(
  p2,
  "WuImmune_LOGO_MeanExpr_Pearson"
)

# ============================================================
# FIGURE 3: Ranking disruption
# ============================================================

p3 <- ggplot(
  results,
  aes(
    x = reorder(
      Removed_gene,
      Ranking_disruption
    ),
    y = Ranking_disruption
  )
) +
  geom_col(
    fill = "#326B9D",
    width = 0.7
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.4f",
        Ranking_disruption
      )
    ),
    hjust = -0.15,
    size = 4
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.18)
    )
  ) +
  coord_flip() +
  labs(
    title = "Individual gene influence on cell ranking",
    subtitle = subtitle_text,
    x = "Removed gene",
    y = "Ranking disruption (1 - Spearman)",
    caption = paste(
      "Higher values indicate greater disruption",
      "of cell ranking."
    )
  ) +
  plot_theme

save_figure(
  p3,
  "WuImmune_LOGO_MeanExpr_ranking_disruption"
)

# ============================================================
# FIGURE 4: Mean signed score change
# ============================================================

results$Direction <- ifelse(
  results$Mean_signed_change >= 0,
  "Increase",
  "Decrease"
)

p4 <- ggplot(
  results,
  aes(
    x = reorder(
      Removed_gene,
      Mean_signed_change
    ),
    y = Mean_signed_change,
    fill = Direction
  )
) +
  geom_col(width = 0.7) +
  geom_hline(
    yintercept = 0,
    colour = "grey30"
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.4f",
        Mean_signed_change
      ),
      hjust = ifelse(
        Mean_signed_change >= 0,
        -0.15,
        1.15
      )
    ),
    size = 4
  ) +
  scale_fill_manual(
    values = c(
      "Increase" = "#326B9D",
      "Decrease" = "#C65D57"
    )
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0.2, 0.2)
    )
  ) +
  coord_flip() +
  labs(
    title = "Direction of module score change",
    subtitle = subtitle_text,
    x = "Removed gene",
    y = "Mean signed score change",
    fill = "Direction",
    caption = paste(
      "Modified score minus original score,",
      "averaged across all cells."
    )
  ) +
  plot_theme +
  theme(
    legend.position = "bottom"
  )

save_figure(
  p4,
  "WuImmune_LOGO_MeanExpr_signed_change"
)

# ============================================================
# FIGURE 5: Mean absolute score change
# ============================================================

p5 <- ggplot(
  results,
  aes(
    x = reorder(
      Removed_gene,
      Mean_absolute_change
    ),
    y = Mean_absolute_change
  )
) +
  geom_col(
    fill = "#8172B3",
    width = 0.7
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.4f",
        Mean_absolute_change
      )
    ),
    hjust = -0.15,
    size = 4
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.18)
    )
  ) +
  coord_flip() +
  labs(
    title = "Magnitude of module score change",
    subtitle = subtitle_text,
    x = "Removed gene",
    y = "Mean absolute score change",
    caption = paste(
      "Average absolute difference between",
      "original and modified scores."
    )
  ) +
  plot_theme

save_figure(
  p5,
  "WuImmune_LOGO_MeanExpr_absolute_change"
)

# ============================================================
# FIGURE 6: RMSE
# ============================================================

p6 <- ggplot(
  results,
  aes(
    x = reorder(Removed_gene, RMSE),
    y = RMSE
  )
) +
  geom_col(
    fill = "#D49A45",
    width = 0.7
  ) +
  geom_text(
    aes(label = sprintf("%.4f", RMSE)),
    hjust = -0.15,
    size = 4
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.18)
    )
  ) +
  coord_flip() +
  labs(
    title = "Overall score deviation after gene removal",
    subtitle = subtitle_text,
    x = "Removed gene",
    y = "Root mean squared error (RMSE)",
    caption = paste(
      "RMSE gives greater weight to",
      "larger individual score differences."
    )
  ) +
  plot_theme

save_figure(
  p6,
  "WuImmune_LOGO_MeanExpr_RMSE"
)

# ============================================================
# FIGURE 7: Combined comparison heatmap
# ============================================================

# Each metric is normalized independently for colour.
# Original numerical values remain visible in the tiles.

metric_labels <- c(
  Spearman = "Spearman",
  Pearson = "Pearson",
  Mean_signed_change = "Signed change",
  Mean_absolute_change = "Absolute change",
  RMSE = "RMSE"
)

heatmap_rows <- lapply(
  metrics,
  function(metric) {

    values <- results[[metric]]

    # Lower correlation means greater disruption.
    # Signed change uses absolute magnitude for colour.

    impact <- if (
      metric %in% c("Spearman", "Pearson")
    ) {
      1 - values
    } else if (
      metric == "Mean_signed_change"
    ) {
      abs(values)
    } else {
      values
    }

    value_range <- range(impact)

    scaled <- if (
      diff(value_range) == 0
    ) {
      rep(0, length(impact))
    } else {
      (impact - value_range[1]) /
        diff(value_range)
    }

    data.frame(
      Removed_gene = results$Removed_gene,
      Metric = unname(metric_labels[metric]),
      Value = values,
      Relative_impact = scaled
    )
  }
)

heatmap_data <- do.call(
  rbind,
  heatmap_rows
)

gene_order <- results$Removed_gene[
  order(results$Spearman)
]

heatmap_data$Removed_gene <- factor(
  heatmap_data$Removed_gene,
  levels = rev(gene_order)
)

heatmap_data$Metric <- factor(
  heatmap_data$Metric,
  levels = unname(metric_labels)
)

p7 <- ggplot(
  heatmap_data,
  aes(
    x = Metric,
    y = Removed_gene,
    fill = Relative_impact
  )
) +
  geom_tile(
    colour = "white",
    linewidth = 1
  ) +
  geom_text(
    aes(
      label = sprintf("%.4f", Value),
      colour = Relative_impact > 0.65
    ),
    size = 4.5
  ) +
  scale_colour_manual(
    values = c(
      "TRUE" = "white",
      "FALSE" = "black"
    ),
    guide = "none"
  ) +
  scale_fill_gradient(
    low = "#F0F5FA",
    high = "#24578A",
    limits = c(0, 1),
    name = "Relative\nimpact"
  ) +
  labs(
    title = "Cytotoxic LOGO comparison summary",
    subtitle = subtitle_text,
    x = "Comparison measurement",
    y = "Removed gene",
    caption = paste(
      "Tiles display original values.",
      "Colours are normalized within each metric.",
      "\nDarker colours indicate greater relative impact."
    )
  ) +
  plot_theme +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 25,
      hjust = 1
    )
  )

save_figure(
  p7,
  "WuImmune_LOGO_MeanExpr_summary_heatmap",
  width = 12,
  height = 7
)

# 6. Verify generated figure files

expected_figures <- c(
  "WuImmune_LOGO_MeanExpr_Spearman",
  "WuImmune_LOGO_MeanExpr_Pearson",
  "WuImmune_LOGO_MeanExpr_ranking_disruption",
  "WuImmune_LOGO_MeanExpr_signed_change",
  "WuImmune_LOGO_MeanExpr_absolute_change",
  "WuImmune_LOGO_MeanExpr_RMSE",
  "WuImmune_LOGO_MeanExpr_summary_heatmap"
)

expected_files <- file.path(
  output_dir,
  c(
    paste0(expected_figures, ".png"),
    paste0(expected_figures, ".pdf")
  )
)

stopifnot(
  all(file.exists(expected_files)),
  all(file.info(expected_files)$size > 0)
)

# 7. Final summary

cat("\n===== VISUALIZATION SUMMARY =====\n")
cat("Scoring method: MeanExpr\n")
cat("Module: Cytotoxic\n")
cat("LOGO variants: 8\n")
cat("Module folders prepared:", length(selected_modules), "\n")
cat("Figures generated: 7\n")
cat("PNG files: 7\n")
cat("PDF files: 7\n")
cat("Total figure files: 14\n")
cat("Figure file verification: PASS\n")
cat("No module scores recalculated.\n")
cat("Original results unchanged.\n")
cat("Output directory:", output_dir, "\n")

cat(
  "Runtime:",
  round(
    as.numeric(
      difftime(
        Sys.time(),
        start_time,
        units = "secs"
      )
    ),
    2
  ),
  "seconds\n"
)

cat(
  "\nScript 34b_01b completed successfully.\n"
)
