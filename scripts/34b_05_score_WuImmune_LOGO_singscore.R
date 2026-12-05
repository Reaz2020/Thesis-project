
# ============================================================
# Script 34b_05: Cytotoxic LOGO using singscore
# Dataset: WuImmune
# Scoring, verification, comparison and visualization
# ============================================================

library(Seurat)
library(Matrix)
library(singscore)
library(ggplot2)

start_time <- Sys.time()

method <- "singscore"
original_name <- "Cytotoxic_module"
prefix <- "WuImmune_LOGO_singscore"

# ============================================================
# 1. Output directories
# ============================================================

output_dir <- "results/LOGO/pilot"

figure_dir <- "figures/Leave_out_genes/Cytotoxic/singscore"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ============================================================
# 2. Load dataset and modules
# ============================================================

obj <- readRDS(
  "data/WuImmune_reclustered.rds"
)

expr <- GetAssayData(
  obj,
  assay = "RNA",
  layer = "data"
)

modules <- readRDS(
  "results/LOGO/WuImmune_LOGO_Cytotoxic_pilot.rds"
)

original_modules <- readRDS(
  "data/WuImmune_62_modules_available.rds"
)

# ============================================================
# 3. Validate inputs
# ============================================================

stopifnot(
  ncol(expr) == 50063,
  nrow(expr) == 29733,
  length(original_modules) == 62,
  length(modules) == 9,
  !anyDuplicated(colnames(expr)),
  !anyDuplicated(rownames(expr)),
  !anyDuplicated(names(modules)),
  original_name %in% names(modules),
  identical(
    modules[[original_name]],
    original_modules[[original_name]]
  ),
  length(modules[[original_name]]) == 8
)

stopifnot(
  all(
    unlist(
      modules,
      use.names = FALSE
    ) %in% rownames(expr)
  )
)

logo_names <- setdiff(
  names(modules),
  original_name
)

stopifnot(
  length(logo_names) == 8,
  all(lengths(modules[logo_names]) == 7)
)

removed_genes <- vapply(
  logo_names,
  function(module_name) {

    remaining <- modules[[module_name]]

    removed <- setdiff(
      modules[[original_name]],
      remaining
    )

    stopifnot(
      length(removed) == 1,
      !anyDuplicated(remaining),
      all(
        remaining %in%
          modules[[original_name]]
      ),
      identical(
        module_name,
        paste0(
          original_name,
          "__LOGO__",
          removed
        )
      )
    )

    removed
  },
  character(1)
)

stopifnot(
  setequal(
    removed_genes,
    modules[[original_name]]
  )
)

# Preserve the original gene filtering procedure.

modules <- lapply(
  modules,
  function(g) intersect(g, rownames(expr))
)

cat("Input checks: PASS\n")
cat("Cells:", ncol(expr), "\n")
cat("Genes:", nrow(expr), "\n")
cat("Pilot signatures:", length(modules), "\n")

# ============================================================
# 4. Prepare score matrix and batches
# Same settings as original Script 24
# ============================================================

scores <- matrix(
  NA_real_,
  nrow = ncol(expr),
  ncol = length(modules),
  dimnames = list(
    colnames(expr),
    names(modules)
  )
)

batch_size <- 128L

batches <- split(
  seq_len(ncol(expr)),
  ceiling(
    seq_len(ncol(expr)) / batch_size
  )
)

cat("Batch size:", batch_size, "\n")
cat("Number of batches:", length(batches), "\n")
cat("\nStarting singscore calculation...\n")

gc()

scoring_start <- Sys.time()

# ============================================================
# 5. Calculate singscore
# ============================================================

for (b in seq_along(batches)) {

  idx <- batches[[b]]

  batch_expr <- as.matrix(
    expr[, idx, drop = FALSE]
  )

  # Rank all genes within each cell.

  ranked <- singscore::rankGenes(
    batch_expr,
    tiesMethod = "average"
  )

  # Score original and modified signatures
  # using the same gene rankings.

  for (m in seq_along(modules)) {

    result <- singscore::simpleScore(
      rankData = ranked,
      upSet = modules[[m]],
      centerScore = TRUE
    )

    stopifnot(
      length(result$TotalScore) == length(idx)
    )

    scores[idx, m] <- result$TotalScore
  }

  cat(
    "Batch", b, "of", length(batches),
    "| Cells completed:", max(idx), "\n"
  )

  rm(
    batch_expr,
    ranked,
    result
  )
}

scoring_time <- as.numeric(
  difftime(
    Sys.time(),
    scoring_start,
    units = "secs"
  )
)

stopifnot(
  all(is.finite(scores)),
  all(apply(scores, 2, sd) > 0)
)

cat(
  "\nsingscore completed in",
  scoring_time,
  "seconds.\n"
)

# ============================================================
# 6. Verify original Cytotoxic score
# ============================================================

original_scores <- readRDS(
  "results/WuImmune_singscore_scores.rds"
)

original_column <- paste0(
  method,
  "__",
  original_name
)

stopifnot(
  "cell_id" %in% names(original_scores),
  original_column %in% names(original_scores),
  !anyDuplicated(original_scores$cell_id),
  nrow(original_scores) == nrow(scores),
  setequal(
    original_scores$cell_id,
    rownames(scores)
  )
)

cell_index <- match(
  rownames(scores),
  original_scores$cell_id
)

stopifnot(!anyNA(cell_index))

saved_original <-
  original_scores[[original_column]][cell_index]

recalculated_original <-
  scores[, original_name]

stopifnot(
  all(is.finite(saved_original)),
  sd(saved_original) > 0
)

max_difference <- max(
  abs(
    saved_original -
      recalculated_original
  )
)

original_spearman <- cor(
  saved_original,
  recalculated_original,
  method = "spearman"
)

original_pearson <- cor(
  saved_original,
  recalculated_original,
  method = "pearson"
)

tolerance <- 1e-10

reproducibility_pass <-
  max_difference <= tolerance

verification <- data.frame(
  Method = method,
  Module = original_name,
  Cells = nrow(scores),
  Maximum_absolute_difference = max_difference,
  Spearman = original_spearman,
  Pearson = original_pearson,
  Tolerance = tolerance,
  Reproducibility = ifelse(
    reproducibility_pass,
    "PASS",
    "FAIL"
  )
)

write.csv(
  verification,
  file.path(
    output_dir,
    paste0(prefix, "_verification.csv")
  ),
  row.names = FALSE
)

cat("\n===== ORIGINAL SCORE VERIFICATION =====\n")

print(
  verification,
  row.names = FALSE
)

if (!reproducibility_pass) {

  stop(
    "Original singscore verification failed. ",
    "Investigate before continuing."
  )
}

# ============================================================
# 7. Compare original and modified scores
# ============================================================

comparison_rows <- lapply(
  logo_names,
  function(module_name) {

    modified <- scores[, module_name]

    difference <-
      modified - recalculated_original

    data.frame(
      Method = method,
      Original_module = original_name,
      LOGO_module = module_name,
      Removed_gene = unname(
        removed_genes[module_name]
      ),
      Spearman = cor(
        recalculated_original,
        modified,
        method = "spearman"
      ),
      Pearson = cor(
        recalculated_original,
        modified,
        method = "pearson"
      ),
      Mean_signed_change = mean(
        difference
      ),
      Mean_absolute_change = mean(
        abs(difference)
      ),
      RMSE = sqrt(
        mean(difference^2)
      ),
      stringsAsFactors = FALSE
    )
  }
)

comparison <- do.call(
  rbind,
  comparison_rows
)

comparison <- comparison[
  order(comparison$Spearman),
]

metrics <- c(
  "Spearman",
  "Pearson",
  "Mean_signed_change",
  "Mean_absolute_change",
  "RMSE"
)

stopifnot(
  nrow(comparison) == 8,
  all(
    is.finite(
      as.matrix(comparison[, metrics])
    )
  )
)

cat("\n===== LOGO COMPARISON =====\n")

print(
  comparison[
    , c("Removed_gene", metrics)
  ],
  row.names = FALSE
)

# ============================================================
# 8. Save numerical results
# ============================================================

colnames(scores) <- paste0(
  method,
  "__",
  colnames(scores)
)

output <- data.frame(
  cell_id = rownames(scores),
  scores,
  check.names = FALSE,
  row.names = NULL
)

saveRDS(
  output,
  file.path(
    output_dir,
    paste0(prefix, "_scores.rds")
  )
)

write.csv(
  output,
  file.path(
    output_dir,
    paste0(prefix, "_scores.csv")
  ),
  row.names = FALSE
)

write.csv(
  comparison,
  file.path(
    output_dir,
    paste0(prefix, "_comparison.csv")
  ),
  row.names = FALSE
)

# ============================================================
# 9. Prepare visualization data
# ============================================================

plot_data <- comparison

plot_data$Ranking_disruption <-
  1 - plot_data$Spearman

plot_data$Direction <- ifelse(
  plot_data$Mean_signed_change >= 0,
  "Increase",
  "Decrease"
)

subtitle_text <- paste(
  "singscore | Cytotoxic module |",
  "50,063 cells | 8 LOGO variants"
)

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
    plot.margin = margin(
      15, 25, 15, 15
    )
  )

# ============================================================
# 10. Figure saving function
# ============================================================

save_figure <- function(
    plot,
    suffix,
    width = 10,
    height = 6
) {

  filename <- paste0(
    prefix,
    "_",
    suffix
  )

  ggsave(
    filename = file.path(
      figure_dir,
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
      figure_dir,
      paste0(filename, ".pdf")
    ),
    plot = plot,
    width = width,
    height = height,
    bg = "white"
  )

  cat(
    "Saved figure:",
    filename,
    "\n"
  )
}

# ============================================================
# 11. Correlation visualization function
# ============================================================

correlation_plot <- function(
    metric,
    title,
    colour
) {

  d <- plot_data

  d$Value <- d[[metric]]

  d$Gene_order <- reorder(
    d$Removed_gene,
    -d$Value
  )

  lower_limit <- max(
    -1,
    floor(
      (min(d$Value) - 0.01) * 100
    ) / 100
  )

  upper_limit <- 1 +
    max(
      0.005,
      (1 - lower_limit) * 0.15
    )

  ggplot(
    d,
    aes(
      x = Gene_order,
      y = Value
    )
  ) +
    geom_segment(
      aes(
        xend = Gene_order,
        yend = Value
      ),
      y = lower_limit,
      colour = colour,
      alpha = 0.45,
      linewidth = 1.2
    ) +
    geom_point(
      colour = colour,
      size = 4
    ) +
    geom_text(
      aes(
        label = sprintf("%.4f", Value)
      ),
      hjust = -0.3,
      size = 4
    ) +
    geom_hline(
      yintercept = 1,
      linetype = "dashed",
      colour = "grey45"
    ) +
    coord_flip(
      ylim = c(
        lower_limit,
        upper_limit
      )
    ) +
    labs(
      title = title,
      subtitle = subtitle_text,
      x = "Removed gene",
      y = paste(metric, "correlation"),
      caption = paste(
        "Original versus modified scores.",
        "Axis starts at",
        sprintf("%.2f", lower_limit)
      )
    ) +
    plot_theme
}

# ============================================================
# 12. Figure 1: Spearman correlation
# ============================================================

p1 <- correlation_plot(
  "Spearman",
  "Cell ranking stability after gene removal",
  "#326B9D"
)

save_figure(
  p1,
  "Spearman"
)

# ============================================================
# 13. Figure 2: Pearson correlation
# ============================================================

p2 <- correlation_plot(
  "Pearson",
  "Linear score stability after gene removal",
  "#26835B"
)

save_figure(
  p2,
  "Pearson"
)

# ============================================================
# 14. Gene influence visualization function
# ============================================================

impact_plot <- function(
    metric,
    title,
    axis_label,
    colour,
    caption_text
) {

  d <- plot_data

  d$Value <- d[[metric]]

  d$Gene_order <- reorder(
    d$Removed_gene,
    d$Value
  )

  ggplot(
    d,
    aes(
      x = Gene_order,
      y = Value
    )
  ) +
    geom_col(
      fill = colour,
      width = 0.7
    ) +
    geom_text(
      aes(
        label = sprintf("%.4f", Value)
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
      title = title,
      subtitle = subtitle_text,
      x = "Removed gene",
      y = axis_label,
      caption = caption_text
    ) +
    plot_theme
}

# ============================================================
# 15. Figure 3: Ranking disruption
# ============================================================

p3 <- impact_plot(
  "Ranking_disruption",
  "Individual gene influence on cell ranking",
  "Ranking disruption (1 - Spearman)",
  "#326B9D",
  "Higher values indicate greater ranking disruption."
)

save_figure(
  p3,
  "ranking_disruption"
)

# ============================================================
# 16. Figure 4: Signed score change
# ============================================================

p4 <- ggplot(
  plot_data,
  aes(
    x = reorder(
      Removed_gene,
      Mean_signed_change
    ),
    y = Mean_signed_change,
    fill = Direction
  )
) +
  geom_col(
    width = 0.7
  ) +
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
  "signed_change"
)

# ============================================================
# 17. Figure 5: Mean absolute change
# ============================================================

p5 <- impact_plot(
  "Mean_absolute_change",
  "Magnitude of module score change",
  "Mean absolute score change",
  "#8172B3",
  "Average absolute difference between original and modified scores."
)

save_figure(
  p5,
  "absolute_change"
)

# ============================================================
# 18. Figure 6: RMSE
# ============================================================

p6 <- impact_plot(
  "RMSE",
  "Overall score deviation after gene removal",
  "Root mean squared error (RMSE)",
  "#D49A45",
  "RMSE gives greater weight to larger score differences."
)

save_figure(
  p6,
  "RMSE"
)

# ============================================================
# 19. Figure 7: Combined comparison heatmap
# ============================================================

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

    values <- plot_data[[metric]]

    impact <- if (
      metric %in% c(
        "Spearman",
        "Pearson"
      )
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
      Removed_gene = plot_data$Removed_gene,
      Metric = unname(
        metric_labels[metric]
      ),
      Value = values,
      Relative_impact = scaled
    )
  }
)

heatmap_data <- do.call(
  rbind,
  heatmap_rows
)

gene_order <- plot_data$Removed_gene[
  order(plot_data$Spearman)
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
  "summary_heatmap",
  width = 12,
  height = 7
)

# ============================================================
# 20. Verify figure files
# ============================================================

figure_suffixes <- c(
  "Spearman",
  "Pearson",
  "ranking_disruption",
  "signed_change",
  "absolute_change",
  "RMSE",
  "summary_heatmap"
)

figure_names <- paste0(
  prefix,
  "_",
  figure_suffixes
)

expected_files <- file.path(
  figure_dir,
  c(
    paste0(figure_names, ".png"),
    paste0(figure_names, ".pdf")
  )
)

stopifnot(
  all(file.exists(expected_files)),
  all(file.info(expected_files)$size > 0)
)

# ============================================================
# 21. Save runtime information
# ============================================================

total_time <- as.numeric(
  difftime(
    Sys.time(),
    start_time,
    units = "secs"
  )
)

runtime <- data.frame(
  Method = method,
  Cells = nrow(output),
  Genes = nrow(expr),
  Original_signatures = 1,
  LOGO_signatures = 8,
  Total_signatures = 9,
  Batch_size = batch_size,
  Batches = length(batches),
  Scoring_seconds = scoring_time,
  Total_seconds = total_time,
  Package_version = as.character(
    packageVersion("singscore")
  )
)

write.csv(
  runtime,
  file.path(
    output_dir,
    paste0(prefix, "_runtime.csv")
  ),
  row.names = FALSE
)

# ============================================================
# 22. Save methodological notes
# ============================================================

notes <- c(
  "Method: singscore",
  "Dataset: WuImmune",
  "Assay: RNA",
  "Input: log-normalized expression.",
  "Batch size: 128.",
  "Ranking ties method: average.",
  "Scoring function: simpleScore.",
  "centerScore: TRUE.",
  "Original Script 24 scoring settings retained.",
  "Full expression matrix retained.",
  "One original Cytotoxic signature scored.",
  "Eight LOGO variants scored.",
  "Original Cytotoxic scores reproduced.",
  "Only module membership was modified.",
  paste(
    "Original and modified signatures use",
    "the same within-cell gene rankings."
  ),
  paste(
    "Removing a gene changes module composition",
    "and size-dependent score normalization."
  ),
  paste(
    "Heatmap colours are normalized independently",
    "within each metric."
  ),
  paste(
    "Results describe whole-dataset sensitivity,",
    "not population-specific biological effects."
  )
)

writeLines(
  notes,
  file.path(
    output_dir,
    paste0(prefix, "_methodological_notes.txt")
  )
)

# ============================================================
# 23. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")
cat("Method:", method, "\n")
cat("Module: Cytotoxic\n")
cat("Cells:", nrow(output), "\n")
cat("Original score verification: PASS\n")
cat("Original signatures: 1\n")
cat("LOGO variants: 8\n")
cat("Total score vectors: 9\n")
cat("New LOGO scores:", nrow(output) * 8, "\n")
cat("Figures generated: 7\n")
cat("PNG files: 7\n")
cat("PDF files: 7\n")
cat("Figure verification: PASS\n")
cat("Scoring runtime:", scoring_time, "seconds\n")
cat("Total runtime:", total_time, "seconds\n")
cat("Original score files unchanged.\n")
cat("Results directory:", output_dir, "\n")
cat("Figures directory:", figure_dir, "\n")

cat("\nScript 34b_05 completed successfully.\n")
