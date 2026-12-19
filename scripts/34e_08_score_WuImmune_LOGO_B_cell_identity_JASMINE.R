# ============================================================
# Script 34e_08b
# Complete JASMINE LOGO analysis using saved scores
# Module: B_cell_identity
#
# No score recalculation.
# Recover comparison metrics and visualizations.
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

start_time <- Sys.time()

method <- "JASMINE"
module_name <- "B_cell_identity_module"
prefix <- "WuImmune_LOGO_B_cell_identity_JASMINE"

expected_cells <- 50063
tolerance <- 1e-10

output_dir <- "results/LOGO/B_cell_identity"

figure_dir <- paste0(
  "figures/Leave_out_genes/",
  "B_cell_identity/JASMINE"
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

result_path <- function(suffix) {
  file.path(output_dir, paste0(prefix, suffix))
}

# ============================================================
# 1. Load existing results
# ============================================================

required_files <- c(
  result_path("_scores.rds"),
  result_path("_scores.csv"),
  result_path("_checkpoint.rds"),
  result_path("_verification.csv"),
  result_path("_batch_summary.csv"),
  result_path("_normalization.csv"),
  "results/WuImmune_JASMINE_scores.rds",
  "data/WuImmune_62_modules_available.rds",
  "external/JASMINE/JASMINE_V1_11October2021.r"
)

stopifnot(
  all(file.exists(required_files)),
  all(file.info(required_files)$size > 0)
)

score_data <- readRDS(result_path("_scores.rds"))

checkpoint <- readRDS(result_path("_checkpoint.rds"))

verification <- read.csv(
  result_path("_verification.csv")
)

batch_summary <- read.csv(
  result_path("_batch_summary.csv")
)

normalization_table <- read.csv(
  result_path("_normalization.csv")
)

modules <- readRDS(
  "data/WuImmune_62_modules_available.rds"
)

original_genes <- modules[[module_name]]

expected_genes <- c(
  "CD79A", "MS4A1", "CD19", "CD22",
  "PAX5", "IGHM", "TNFRSF13C"
)

stopifnot(
  length(modules) == 62,
  length(original_genes) == 7,
  setequal(original_genes, expected_genes),
  nrow(score_data) == expected_cells,
  ncol(score_data) == 9,
  !anyNA(score_data$cell_id),
  !anyDuplicated(score_data$cell_id),
  nrow(batch_summary) == 101,
  sum(batch_summary$Cells) == expected_cells,
  all(batch_summary$Validation == "PASS"),
  nrow(normalization_table) == 8,
  all(normalization_table$Validation == "PASS"),
  nrow(verification) == 1,
  verification$Reproducibility == "PASS"
)

logo_modules <- lapply(
  original_genes,
  function(gene) setdiff(original_genes, gene)
)

names(logo_modules) <- paste0(
  module_name,
  "__LOGO__",
  original_genes
)

selected_signatures <- c(
  module_name,
  names(logo_modules)
)

expected_columns <- paste0(
  method,
  "__",
  selected_signatures
)

stopifnot(
  all(expected_columns %in% names(score_data)),
  all(is.finite(as.matrix(
    score_data[, expected_columns]
  ))),
  identical(
    score_data$cell_id,
    checkpoint$cell_ids
  ),
  identical(
    checkpoint$jasmine_source_hash,
    unname(tools::md5sum(
      "external/JASMINE/JASMINE_V1_11October2021.r"
    ))
  )
)

cat("Existing JASMINE inputs: PASS\n")

# ============================================================
# 2. Independently verify saved scores against raw checkpoint
# ============================================================

safe_minmax <- function(x) {

  stopifnot(all(is.finite(x)))

  r <- range(x)

  if (diff(r) == 0) {
    return(rep(0, length(x)))
  }

  (x - r[1]) / diff(r)
}

stopifnot(
  identical(
    dim(checkpoint$raw_rank),
    c(50063L, 8L)
  ),
  identical(
    dim(checkpoint$raw_or),
    c(50063L, 8L)
  ),
  identical(
    colnames(checkpoint$raw_rank),
    selected_signatures
  ),
  identical(
    colnames(checkpoint$raw_or),
    selected_signatures
  ),
  identical(
    rownames(checkpoint$raw_rank),
    score_data$cell_id
  ),
  identical(
    rownames(checkpoint$raw_or),
    score_data$cell_id
  )
)

for (signature in selected_signatures) {

  recovered <- (
    safe_minmax(checkpoint$raw_rank[, signature]) +
      safe_minmax(checkpoint$raw_or[, signature])
  ) / 2

  column <- paste0(method, "__", signature)

  difference <- max(
    abs(recovered - score_data[[column]])
  )

  stopifnot(difference <= tolerance)
}

cat("Saved scores versus raw checkpoint: PASS\n")

# ============================================================
# 3. Verify original JASMINE score vector
# ============================================================

original_scores <- readRDS(
  "results/WuImmune_JASMINE_scores.rds"
)

original_column <- paste0(
  method,
  "__",
  module_name
)

stopifnot(
  nrow(original_scores) == expected_cells,
  !anyNA(original_scores$cell_id),
  !anyDuplicated(original_scores$cell_id),
  setequal(
    original_scores$cell_id,
    score_data$cell_id
  ),
  original_column %in% names(original_scores)
)

original_index <- match(
  score_data$cell_id,
  original_scores$cell_id
)

stopifnot(!anyNA(original_index))

reference_vector <-
  original_scores[[original_column]][original_index]

# Correct double-bracket syntax
original_vector <- score_data[[original_column]]

maximum_difference <- max(
  abs(reference_vector - original_vector)
)

original_spearman <- cor(
  reference_vector,
  original_vector,
  method = "spearman"
)

original_pearson <- cor(
  reference_vector,
  original_vector,
  method = "pearson"
)

stopifnot(
  maximum_difference <= tolerance,
  abs(original_spearman - 1) <= tolerance,
  abs(original_pearson - 1) <= tolerance
)

cat("Independent original score verification: PASS\n")
cat("Maximum original difference:", maximum_difference, "\n")

# ============================================================
# 4. Calculate all six comparison metrics
# ============================================================

comparison <- do.call(
  rbind,
  lapply(original_genes, function(removed_gene) {

    logo_module_name <- paste0(
      module_name,
      "__LOGO__",
      removed_gene
    )

    logo_column <- paste0(
      method,
      "__",
      logo_module_name
    )

    # Correct double-bracket syntax
    modified_vector <- score_data[[logo_column]]

    stopifnot(
      length(modified_vector) == expected_cells,
      all(is.finite(modified_vector))
    )

    differences <- modified_vector - original_vector

    spearman_value <- cor(
      original_vector,
      modified_vector,
      method = "spearman"
    )

    pearson_value <- cor(
      original_vector,
      modified_vector,
      method = "pearson"
    )

    data.frame(
      Method = method,
      Module = module_name,
      LOGO_module = logo_module_name,
      Removed_gene = removed_gene,
      Original_module_size = 7,
      LOGO_module_size = 6,
      Spearman = spearman_value,
      Pearson = pearson_value,
      Ranking_disruption = 1 - spearman_value,
      Mean_signed_change = mean(differences),
      Mean_absolute_change = mean(abs(differences)),
      RMSE = sqrt(mean(differences^2))
    )
  })
)

comparison <- comparison[
  order(comparison$Spearman),
  ,
  drop = FALSE
]

rownames(comparison) <- NULL

metric_columns <- c(
  "Spearman",
  "Pearson",
  "Ranking_disruption",
  "Mean_signed_change",
  "Mean_absolute_change",
  "RMSE"
)

stopifnot(
  nrow(comparison) == 7,
  !anyDuplicated(comparison$Removed_gene),
  setequal(comparison$Removed_gene, expected_genes),
  all(is.finite(as.matrix(
    comparison[, metric_columns]
  ))),
  all(abs(comparison$Spearman) <= 1 + tolerance),
  all(abs(comparison$Pearson) <= 1 + tolerance),
  all(comparison$Mean_absolute_change >= 0),
  all(comparison$RMSE >= 0),
  all(
    abs(comparison$Mean_signed_change) <=
      comparison$Mean_absolute_change + tolerance
  ),
  all(
    comparison$Mean_absolute_change <=
      comparison$RMSE + tolerance
  )
)

write.csv(
  comparison,
  result_path("_comparison.csv"),
  row.names = FALSE
)

cat("\n===== JASMINE LOGO COMPARISON =====\n")

print(
  comparison[, c("Removed_gene", metric_columns)],
  row.names = FALSE
)

cat("LOGO comparison validation: PASS\n")

# ============================================================
# 5. Visualization configuration
# ============================================================

plot_data <- comparison

plot_data$Removed_gene <- factor(
  plot_data$Removed_gene,
  levels = rev(comparison$Removed_gene)
)

subtitle_text <- paste(
  "JASMINE | B cell identity module |",
  "7 individual gene removals | 50,063 cells"
)

thesis_theme <- theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 17
    ),
    plot.subtitle = element_text(size = 11),
    axis.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    plot.caption = element_text(size = 10),
    plot.margin = margin(15, 25, 15, 15)
  )

saved_files <- character()

save_figure <- function(
    plot,
    suffix,
    width = 10,
    height = 6
) {

  filename <- paste0(prefix, "_", suffix)

  png_path <- file.path(
    figure_dir,
    paste0(filename, ".png")
  )

  pdf_path <- file.path(
    figure_dir,
    paste0(filename, ".pdf")
  )

  ggsave(
    png_path,
    plot = plot,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    pdf_path,
    plot = plot,
    width = width,
    height = height,
    bg = "white"
  )

  saved_files <<- c(
    saved_files,
    png_path,
    pdf_path
  )

  cat("Saved figure:", filename, "\n")
}

# ============================================================
# 6. Spearman and Pearson lollipop plots
# ============================================================

make_correlation_plot <- function(
    metric,
    plot_title,
    x_title,
    point_colour
) {

  d <- plot_data
  d$Value <- d[[metric]]

  lower <- max(
    -1,
    floor((min(d$Value) - 0.02) * 20) / 20
  )

  lower <- min(lower, 0.95)

  d$Axis_start <- lower

  ggplot(d) +

    geom_segment(
      aes(
        x = Axis_start,
        xend = Value,
        y = Removed_gene,
        yend = Removed_gene
      ),
      colour = "grey75",
      linewidth = 1.2
    ) +

    geom_point(
      aes(x = Value, y = Removed_gene),
      colour = point_colour,
      size = 4
    ) +

    geom_text(
      aes(
        x = Value,
        y = Removed_gene,
        label = sprintf("%.4f", Value)
      ),
      hjust = -0.2,
      size = 4
    ) +

    scale_x_continuous(
      breaks = function(limits) {
        b <- pretty(c(lower, 1), n = 5)
        b[b >= lower & b <= 1]
      }
    ) +

    coord_cartesian(
      xlim = c(lower, 1.06),
      clip = "off"
    ) +

    labs(
      title = plot_title,
      subtitle = subtitle_text,
      x = x_title,
      y = "Removed gene",
      caption = paste0(
        "Higher correlation indicates greater stability. ",
        "Zoomed x-axis starts at ",
        sprintf("%.2f", lower),
        "; 1.0 is the maximum possible correlation."
      )
    ) +

    thesis_theme
}

p1 <- make_correlation_plot(
  "Spearman",
  "Cell ranking stability after gene removal",
  "Spearman correlation",
  "#326B9D"
)

save_figure(p1, "Spearman")

p2 <- make_correlation_plot(
  "Pearson",
  "Linear score stability after gene removal",
  "Pearson correlation",
  "#26835B"
)

save_figure(p2, "Pearson")

# ============================================================
# 7. General impact plots
# ============================================================

make_impact_plot <- function(
    metric,
    plot_title,
    x_title,
    fill_colour,
    caption_text
) {

  d <- plot_data
  d$Value <- d[[metric]]

  ggplot(
    d,
    aes(
      x = Value,
      y = reorder(Removed_gene, Value)
    )
  ) +

    geom_col(
      fill = fill_colour,
      width = 0.65
    ) +

    geom_text(
      aes(label = sprintf("%.4f", Value)),
      hjust = -0.15,
      size = 4
    ) +

    scale_x_continuous(
      expand = expansion(mult = c(0, 0.25))
    ) +

    labs(
      title = plot_title,
      subtitle = subtitle_text,
      x = x_title,
      y = "Removed gene",
      caption = caption_text
    ) +

    thesis_theme
}

p3 <- make_impact_plot(
  "Ranking_disruption",
  "Individual gene influence on cell ranking",
  "Ranking disruption (1 - Spearman)",
  "#C65D57",
  "Higher values indicate greater disruption of cell rankings."
)

save_figure(p3, "ranking_disruption")

# ============================================================
# 8. Mean signed change
# ============================================================

signed_data <- plot_data

signed_data$Direction <- ifelse(
  signed_data$Mean_signed_change > tolerance,
  "Increase",
  ifelse(
    signed_data$Mean_signed_change < -tolerance,
    "Decrease",
    "Unchanged"
  )
)

signed_data$Label_position <- ifelse(
  signed_data$Mean_signed_change >= 0,
  -0.15,
  1.15
)

p4 <- ggplot(
  signed_data,
  aes(
    x = Mean_signed_change,
    y = reorder(Removed_gene, Mean_signed_change),
    fill = Direction
  )
) +

  geom_col(width = 0.65) +

  geom_vline(
    xintercept = 0,
    colour = "grey40"
  ) +

  geom_text(
    aes(
      label = sprintf("%+.4f", Mean_signed_change),
      hjust = Label_position
    ),
    size = 4
  ) +

  scale_fill_manual(
    values = c(
      Increase = "#326B9D",
      Decrease = "#C65D57",
      Unchanged = "#999999"
    )
  ) +

  scale_x_continuous(
    expand = expansion(mult = c(0.25, 0.25))
  ) +

  labs(
    title = "Direction of module score change",
    subtitle = subtitle_text,
    x = "Mean signed change",
    y = "Removed gene",
    caption = paste(
      "Modified score minus original score.",
      "Positive values indicate an average increase."
    )
  ) +

  thesis_theme

save_figure(p4, "signed_change")

# ============================================================
# 9. Mean absolute change and RMSE
# ============================================================

p5 <- make_impact_plot(
  "Mean_absolute_change",
  "Magnitude of module score change",
  "Mean absolute change",
  "#7666A8",
  "Higher values indicate larger absolute changes in JASMINE scores."
)

save_figure(p5, "absolute_change")

p6 <- make_impact_plot(
  "RMSE",
  "Root mean squared score difference",
  "RMSE",
  "#B5813B",
  "Higher RMSE indicates larger score deviations."
)

save_figure(p6, "RMSE")

# ============================================================
# 10. Summary heatmap
# ============================================================

metric_labels <- c(
  Spearman = "Spearman",
  Pearson = "Pearson",
  Ranking_disruption = "Ranking disruption",
  Mean_signed_change = "Signed change",
  Mean_absolute_change = "Absolute change",
  RMSE = "RMSE"
)

heatmap_data <- do.call(
  rbind,
  lapply(metric_columns, function(metric) {

    raw_values <- comparison[[metric]]

    impact_values <- if (
      metric %in% c("Spearman", "Pearson")
    ) {
      1 - raw_values
    } else if (metric == "Mean_signed_change") {
      abs(raw_values)
    } else {
      raw_values
    }

    data.frame(
      Removed_gene = comparison$Removed_gene,
      Metric = metric_labels[[metric]],
      Raw_value = raw_values,
      Scaled_impact = safe_minmax(impact_values)
    )
  })
)

stopifnot(
  nrow(heatmap_data) == 42,
  all(is.finite(heatmap_data$Scaled_impact))
)

heatmap_data$Metric <- factor(
  heatmap_data$Metric,
  levels = unname(metric_labels)
)

heatmap_data$Removed_gene <- factor(
  heatmap_data$Removed_gene,
  levels = rev(comparison$Removed_gene)
)

p7 <- ggplot(
  heatmap_data,
  aes(
    x = Metric,
    y = Removed_gene,
    fill = Scaled_impact
  )
) +

  geom_tile(
    colour = "white",
    linewidth = 0.8
  ) +

  geom_text(
    aes(
      label = sprintf("%.4f", Raw_value),
      colour = Scaled_impact > 0.6
    ),
    size = 4
  ) +

  scale_colour_manual(
    values = c(
      "TRUE" = "white",
      "FALSE" = "black"
    ),
    guide = "none"
  ) +

  scale_fill_gradient(
    low = "#FFF5F0",
    high = "#A50F15",
    limits = c(0, 1),
    name = "Relative\nimpact"
  ) +

  labs(
    title = "JASMINE LOGO gene influence summary",
    subtitle = subtitle_text,
    x = "Comparison metric",
    y = "Removed gene",
    caption = paste(
      "Tile labels show raw metric values.",
      "Colours represent impact scaled independently",
      "within each metric."
    )
  ) +

  thesis_theme +

  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 35,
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
# 11. Verify all fourteen figure files
# ============================================================

stopifnot(
  length(saved_files) == 14,
  !anyDuplicated(saved_files),
  sum(grepl("\\.png$", saved_files)) == 7,
  sum(grepl("\\.pdf$", saved_files)) == 7,
  all(file.exists(saved_files)),
  all(file.info(saved_files)$size > 0)
)

cat("Figure verification: PASS\n")

# ============================================================
# 12. Save methodological notes
# ============================================================

notes <- c(
  "Branch B: Biological robustness.",
  "Dataset: WuImmune.",
  "Method: JASMINE.",
  paste("Selected module:", module_name),
  paste("Genes:", paste(original_genes, collapse = ", ")),
  "Original module size: 7.",
  "LOGO module size: 6.",
  "Seven individual gene removal experiments.",
  "50,063 cells and 29,733 expression genes.",
  "Normalized RNA expression: RNA assay, data layer.",
  "All expression genes retained.",
  "Original RankCalculation and ORCalculation used.",
  "Enrichment component: odds ratio.",
  "Batch size: 500.",
  "Number of batches: 101.",
  "Random seed: 123.",
  paste("JASMINE source:", checkpoint$jasmine_source),
  paste("Source MD5:", checkpoint$jasmine_source_hash),
  "Global min-max normalization per signature.",
  "Rank and odds ratio normalized separately.",
  "No independent batch normalization.",
  "Constant raw components assigned zero.",
  "Final score = (normalized rank + normalized odds ratio) / 2.",
  "Original score verification: PASS.",
  paste("Maximum original difference:", maximum_difference),
  "Saved score vectors verified against raw checkpoint.",
  "Initial script stopped after scoring due to an indexing syntax error.",
  "Recovery script reused validated scores without expression rescoring.",
  "Primary robustness metric: Spearman correlation.",
  "Ranking disruption = 1 - Spearman.",
  "Pearson measures linear score similarity.",
  "Signed change = modified score minus original score.",
  "Absolute change and RMSE measure numerical deviations.",
  "LOGO effects include changes in signature-specific normalization.",
  "Raw score magnitudes should not be directly compared across methods.",
  "Heatmap impact colours independently scaled within metrics.",
  "Biological specificity is evaluated separately in Script 34e_11.",
  "Original scores and previous module results remain unchanged."
)

writeLines(
  notes,
  result_path("_methodological_notes.txt")
)

# ============================================================
# 13. Save runtime information
# ============================================================

recovery_seconds <- as.numeric(
  difftime(Sys.time(), start_time, units = "secs")
)

runtime_table <- data.frame(
  Method = method,
  Module = module_name,
  Cells = expected_cells,
  Expression_genes = 29733,
  Original_modules_available = 62,
  Original_module_size = 7,
  LOGO_module_size = 6,
  LOGO_variants = 7,
  Total_scoring_signatures = 8,
  Relevant_signatures_saved = 8,
  New_LOGO_scores = 350441,
  Batch_size = 500,
  Number_batches = 101,
  Rank_component = "RankCalculation",
  Enrichment_component = "ORCalculation",
  Global_normalization = TRUE,
  Normalization_scope = "Per signature across all cells",
  Independent_batch_normalization = FALSE,
  Seed = 123,
  Original_score_verification = "PASS",
  Maximum_original_score_difference = maximum_difference,
  Scoring_runtime_seconds = checkpoint$scoring_seconds,
  Recovery_runtime_seconds = recovery_seconds,
  Original_total_runtime_seconds = NA_real_,
  Score_recalculation = FALSE,
  JASMINE_source = checkpoint$jasmine_source,
  JASMINE_source_MD5 = checkpoint$jasmine_source_hash
)

write.csv(
  runtime_table,
  result_path("_runtime.csv"),
  row.names = FALSE
)

# ============================================================
# 14. Verify numerical outputs
# ============================================================

required_outputs <- vapply(
  c(
    "_checkpoint.rds",
    "_batch_summary.csv",
    "_normalization.csv",
    "_scores.rds",
    "_scores.csv",
    "_comparison.csv",
    "_verification.csv",
    "_runtime.csv",
    "_methodological_notes.txt"
  ),
  result_path,
  character(1)
)

stopifnot(
  all(file.exists(required_outputs)),
  all(file.info(required_outputs)$size > 0)
)

cat("Output file verification: PASS\n")

# ============================================================
# 15. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat("Method:", method, "\n")
cat("Module:", module_name, "\n")
cat("Cells:", expected_cells, "\n")
cat("Original score verification: PASS\n")
cat("Maximum original score difference:", maximum_difference, "\n")
cat("Batches completed: 101\n")
cat("Global normalization validation: PASS\n")
cat("LOGO variants: 7\n")
cat("Relevant score vectors saved: 8\n")
cat("New LOGO scores: 350441\n")

cat(
  "Most influential gene(s):",
  paste(
    comparison$Removed_gene[
      comparison$Spearman == min(comparison$Spearman)
    ],
    collapse = "; "
  ),
  "\n"
)

cat(
  "Least influential gene(s):",
  paste(
    comparison$Removed_gene[
      comparison$Spearman == max(comparison$Spearman)
    ],
    collapse = "; "
  ),
  "\n"
)

cat("Figures generated: 7\n")
cat("PNG files: 7\n")
cat("PDF files: 7\n")
cat("Figure verification: PASS\n")
cat("Output file verification: PASS\n")
cat("Score recalculation: NO\n")

cat(
  "Original scoring runtime:",
  checkpoint$scoring_seconds,
  "seconds\n"
)

cat(
  "Recovery runtime:",
  recovery_seconds,
  "seconds\n"
)

cat("Original scores unchanged.\n")
cat("Previous module results unchanged.\n")
cat("Results directory:", output_dir, "\n")
cat("Figures directory:", figure_dir, "\n")

cat("\nScript 34e_08b completed successfully.\n")