
# ============================================================
# Script 34c_08: Plasma cell differentiation LOGO
# Method: JASMINE
# Branch B: Biological robustness
# Scoring, verification and automatic visualization
# ============================================================

library(Seurat)
library(ggplot2)

source(
  "external/JASMINE/JASMINE_V1_11October2021.r"
)

start_time <- Sys.time()

method <- "JASMINE"
module_name <- "Plasma_cell_differentiation_module"

prefix <- "WuImmune_LOGO_Plasma_JASMINE"

output_dir <- "results/LOGO/Plasma_cell_differentiation"

figure_dir <- file.path(
  "figures",
  "Leave_out_genes",
  "Plasma_cell_differentiation",
  "JASMINE"
)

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
# 1. Load dataset and original modules
# ============================================================

wu <- readRDS(
  "data/WuImmune_reclustered.rds"
)

original_modules <- readRDS(
  "data/WuImmune_62_modules_available.rds"
)

DefaultAssay(wu) <- "RNA"

expr <- SeuratObject::GetAssayData(
  wu,
  assay = "RNA",
  layer = "data"
)

cell_ids <- colnames(expr)

stopifnot(
  ncol(expr) == 50063,
  nrow(expr) == 29733,
  length(original_modules) == 62,
  !anyDuplicated(cell_ids),
  !anyDuplicated(rownames(expr)),
  module_name %in% names(original_modules)
)

original_genes <- original_modules[[module_name]]

stopifnot(
  length(original_genes) == 4,
  !anyDuplicated(original_genes),
  setequal(
    original_genes,
    c("XBP1", "PRDM1", "MZB1", "JCHAIN")
  ),
  all(original_genes %in% rownames(expr))
)

rm(wu)
gc()

# ============================================================
# 2. Create LOGO variants
# ============================================================

modules <- list()

modules[[module_name]] <- original_genes

for (gene in original_genes) {

  variant_name <- paste0(
    module_name,
    "__LOGO__",
    gene
  )

  modules[[variant_name]] <- setdiff(
    original_genes,
    gene
  )
}

logo_names <- setdiff(
  names(modules),
  module_name
)

stopifnot(
  length(modules) == 5,
  length(logo_names) == 4,
  all(lengths(modules[logo_names]) == 3),
  all(lengths(modules) >= 2),
  !anyDuplicated(names(modules))
)

cat("Input checks: PASS\n")
cat("Cells:", ncol(expr), "\n")
cat("Genes:", nrow(expr), "\n")
cat("Original module:", module_name, "\n")
cat("Original module size:", length(original_genes), "\n")
cat("LOGO variants:", length(logo_names), "\n")
cat("Total signatures:", length(modules), "\n")

print(modules)

# ============================================================
# 3. Prepare raw JASMINE component matrices
# ============================================================

raw_rank <- matrix(
  NA_real_,
  nrow = length(cell_ids),
  ncol = length(modules),
  dimnames = list(
    cell_ids,
    names(modules)
  )
)

raw_or <- raw_rank

batch_size <- 500L

n_batches <- ceiling(
  length(cell_ids) / batch_size
)

cat("\nStarting JASMINE scoring...\n")
cat("Batch size:", batch_size, "\n")
cat("Number of batches:", n_batches, "\n")

scoring_start <- Sys.time()

# ============================================================
# 4. Calculate raw JASMINE components
# Same procedure as Cytotoxic Script 34b_08
# ============================================================

for (b in seq_len(n_batches)) {

  first_cell <- (b - 1) * batch_size + 1

  last_cell <- min(
    b * batch_size,
    length(cell_ids)
  )

  idx <- seq.int(
    first_cell,
    last_cell
  )

  batch_expr <- as.matrix(
    expr[, idx, drop = FALSE]
  )

  for (m in seq_along(modules)) {

    genes <- modules[[m]]

    stopifnot(length(genes) >= 2)

    # Rank-based component

    rank_values <- apply(
      batch_expr,
      2,
      function(x) {

        names(x) <- rownames(batch_expr)

        RankCalculation(
          x,
          genes
        )
      }
    )

    # Odds-ratio enrichment component

    or_values <- ORCalculation(
      batch_expr,
      genes
    )

    stopifnot(
      length(rank_values) == length(idx),
      length(or_values) == length(idx),
      all(is.finite(rank_values)),
      all(is.finite(or_values))
    )

    raw_rank[idx, m] <- rank_values
    raw_or[idx, m] <- or_values
  }

  rm(batch_expr)

  cat(
    "Batch", b,
    "of", n_batches,
    "| Cells completed:", last_cell,
    "of", length(cell_ids),
    "\n"
  )
}

stopifnot(
  all(is.finite(raw_rank)),
  all(is.finite(raw_or))
)

# ============================================================
# 5. Original JASMINE normalization
# Normalize each component independently
# across ALL 50,063 cells
# ============================================================

safe_minmax <- function(x) {

  if (any(!is.finite(x))) {

    stop(
      "Non-finite JASMINE component detected."
    )
  }

  range_x <- range(x)

  if (range_x[1] == range_x[2]) {

    return(rep(0, length(x)))
  }

  (x - range_x[1]) /
    (range_x[2] - range_x[1])
}

scores <- raw_rank

normalization_summary <- data.frame(
  Signature = names(modules),
  Rank_min = NA_real_,
  Rank_max = NA_real_,
  OR_min = NA_real_,
  OR_max = NA_real_
)

for (m in seq_along(modules)) {

  normalization_summary$Rank_min[m] <-
    min(raw_rank[, m])

  normalization_summary$Rank_max[m] <-
    max(raw_rank[, m])

  normalization_summary$OR_min[m] <-
    min(raw_or[, m])

  normalization_summary$OR_max[m] <-
    max(raw_or[, m])

  normalized_rank <- safe_minmax(
    raw_rank[, m]
  )

  normalized_or <- safe_minmax(
    raw_or[, m]
  )

  scores[, m] <- (
    normalized_rank +
      normalized_or
  ) / 2
}

scoring_time <- as.numeric(
  difftime(
    Sys.time(),
    scoring_start,
    units = "secs"
  )
)

stopifnot(
  nrow(scores) == 50063,
  ncol(scores) == 5,
  identical(rownames(scores), cell_ids),
  identical(colnames(scores), names(modules)),
  all(is.finite(scores)),
  all(apply(scores, 2, sd) > 0),
  all(scores >= -1e-10),
  all(scores <= 1 + 1e-10)
)

cat("\nJASMINE scoring completed.\n")

cat(
  "Scoring runtime:",
  scoring_time,
  "seconds\n"
)

rm(expr)
gc()

# ============================================================
# 6. Save raw scoring checkpoint
# ============================================================

saveRDS(
  list(
    raw_rank = raw_rank,
    raw_or = raw_or,
    scores = scores,
    modules = modules,
    normalization = normalization_summary
  ),
  file.path(
    output_dir,
    paste0(prefix, "_checkpoint.rds")
  )
)

cat("Scoring checkpoint saved.\n")

# ============================================================
# 7. Load previously saved original JASMINE scores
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
  "cell_id" %in% names(original_scores),
  original_column %in% names(original_scores),
  !anyDuplicated(original_scores$cell_id),
  nrow(original_scores) == length(cell_ids),
  setequal(
    original_scores$cell_id,
    cell_ids
  )
)

cell_index <- match(
  cell_ids,
  original_scores$cell_id
)

stopifnot(!anyNA(cell_index))

saved_original <- original_scores[[original_column]][cell_index]

recalculated_original <- scores[, module_name]

stopifnot(
  all(is.finite(saved_original)),
  sd(saved_original) > 0
)

# ============================================================
# 8. Verify original score reproducibility
# ============================================================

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

verification_pass <- (
  max_difference <= tolerance &&
  abs(original_spearman - 1) <= tolerance &&
  abs(original_pearson - 1) <= tolerance
)

verification <- data.frame(
  Method = method,
  Module = module_name,
  Cells = length(cell_ids),
  Maximum_absolute_difference = max_difference,
  Spearman = original_spearman,
  Pearson = original_pearson,
  Tolerance = tolerance,
  Reproducibility = ifelse(
    verification_pass,
    "PASS",
    "FAIL"
  )
)

cat("\n===== ORIGINAL SCORE VERIFICATION =====\n")

print(
  verification,
  row.names = FALSE
)

write.csv(
  verification,
  file.path(
    output_dir,
    paste0(prefix, "_verification.csv")
  ),
  row.names = FALSE
)

if (!verification_pass) {

  stop(
    "Original JASMINE verification failed. ",
    "Checkpoint saved. ",
    "Investigate before continuing."
  )
}

# ============================================================
# 9. Compare original and modified scores
# ============================================================

comparison <- do.call(
  rbind,
  lapply(
    original_genes,
    function(gene) {

      variant_name <- paste0(
        module_name,
        "__LOGO__",
        gene
      )

      modified <- scores[, variant_name]

      difference <- modified -
        recalculated_original

      spearman_value <- cor(
        recalculated_original,
        modified,
        method = "spearman"
      )

      pearson_value <- cor(
        recalculated_original,
        modified,
        method = "pearson"
      )

      data.frame(
        Method = method,
        Module = module_name,
        LOGO_module = variant_name,
        Removed_gene = gene,
        Original_module_size = 4,
        LOGO_module_size = 3,
        Spearman = spearman_value,
        Pearson = pearson_value,
        Ranking_disruption = 1 - spearman_value,
        Mean_signed_change = mean(difference),
        Mean_absolute_change = mean(
          abs(difference)
        ),
        RMSE = sqrt(mean(difference^2))
      )
    }
  )
)

comparison <- comparison[
  order(comparison$Spearman),
]

rownames(comparison) <- NULL

metrics <- c(
  "Spearman",
  "Pearson",
  "Ranking_disruption",
  "Mean_signed_change",
  "Mean_absolute_change",
  "RMSE"
)

stopifnot(
  nrow(comparison) == 4,
  all(
    is.finite(
      as.matrix(comparison[, metrics])
    )
  )
)

cat("\n===== LOGO COMPARISON =====\n")

print(
  comparison[, c(
    "Removed_gene",
    metrics
  )],
  row.names = FALSE
)

# ============================================================
# 10. Save numerical results
# ============================================================

output <- data.frame(
  cell_id = cell_ids,
  scores,
  check.names = FALSE,
  row.names = NULL
)

names(output)[-1] <- paste0(
  method,
  "__",
  names(modules)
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

write.csv(
  normalization_summary,
  file.path(
    output_dir,
    paste0(prefix, "_normalization.csv")
  ),
  row.names = FALSE
)

# ============================================================
# 11. Visualization settings
# ============================================================

plot_data <- comparison

plot_data$Removed_gene <- factor(
  plot_data$Removed_gene,
  levels = rev(comparison$Removed_gene)
)

subtitle_text <- paste(
  "JASMINE | Plasma cell differentiation",
  "| 50,063 cells | 4 LOGO variants"
)

thesis_theme <- theme_minimal(
  base_size = 14
) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 17
    ),
    plot.subtitle = element_text(size = 11),
    axis.title = element_text(face = "bold"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.caption = element_text(size = 10)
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
    plot,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    pdf_path,
    plot,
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
# 12. Correlation plot function
# ============================================================

correlation_plot <- function(
    metric,
    title,
    colour
) {

  d <- plot_data
  d$Value <- d[[metric]]

  lower_limit <- max(
    -1,
    floor(
      (min(d$Value) - 0.01) * 100
    ) / 100
  )

  upper_limit <- 1 + max(
    0.005,
    (1 - lower_limit) * 0.2
  )

  ggplot(
    d,
    aes(
      x = Value,
      y = Removed_gene
    )
  ) +
    geom_segment(
      aes(
        xend = Value,
        yend = Removed_gene
      ),
      x = lower_limit,
      colour = colour,
      alpha = 0.5,
      linewidth = 1
    ) +
    geom_point(
      colour = colour,
      size = 4
    ) +
    geom_text(
      aes(
        label = sprintf("%.4f", Value)
      ),
      hjust = -0.2,
      size = 4.5
    ) +
    geom_vline(
      xintercept = 1,
      linetype = "dashed"
    ) +
    coord_cartesian(
      xlim = c(lower_limit, upper_limit)
    ) +
    labs(
      title = title,
      subtitle = subtitle_text,
      x = paste(metric, "correlation"),
      y = "Removed gene",
      caption = paste(
        "Original versus modified scores.",
        "Axis starts at",
        sprintf("%.2f", lower_limit)
      )
    ) +
    thesis_theme
}

# ============================================================
# 13. Figure 1: Spearman
# ============================================================

p1 <- correlation_plot(
  "Spearman",
  "Cell ranking stability after gene removal",
  "#326B9D"
)

save_figure(p1, "Spearman")

# ============================================================
# 14. Figure 2: Pearson
# ============================================================

p2 <- correlation_plot(
  "Pearson",
  "Linear score stability after gene removal",
  "#26835B"
)

save_figure(p2, "Pearson")

# ============================================================
# 15. Impact plot function
# ============================================================

impact_plot <- function(
    metric,
    title,
    axis_label,
    colour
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
      fill = colour,
      width = 0.65
    ) +
    geom_text(
      aes(
        label = sprintf("%.4f", Value)
      ),
      hjust = -0.15,
      size = 4.5
    ) +
    scale_x_continuous(
      expand = expansion(
        mult = c(0, 0.2)
      )
    ) +
    labs(
      title = title,
      subtitle = subtitle_text,
      x = axis_label,
      y = "Removed gene"
    ) +
    thesis_theme
}

# ============================================================
# 16. Figure 3: Ranking disruption
# ============================================================

p3 <- impact_plot(
  "Ranking_disruption",
  "Individual gene influence on cell ranking",
  "Ranking disruption (1 - Spearman)",
  "#D95F02"
)

save_figure(p3, "ranking_disruption")

# ============================================================
# 17. Figure 4: Signed score change
# ============================================================

plot_data$Direction <- ifelse(
  plot_data$Mean_signed_change >= 0,
  "Increase",
  "Decrease"
)

p4 <- ggplot(
  plot_data,
  aes(
    x = Mean_signed_change,
    y = reorder(
      Removed_gene,
      Mean_signed_change
    ),
    fill = Direction
  )
) +
  geom_col(width = 0.65) +
  geom_vline(
    xintercept = 0,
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
      Increase = "#326B9D",
      Decrease = "#C65D57"
    )
  ) +
  scale_x_continuous(
    expand = expansion(
      mult = c(0.25, 0.25)
    )
  ) +
  labs(
    title = "Direction of module score change",
    subtitle = subtitle_text,
    x = "Mean modified score minus original score",
    y = "Removed gene",
    fill = "Direction"
  ) +
  thesis_theme

save_figure(p4, "signed_change")

# ============================================================
# 18. Figure 5: Mean absolute change
# ============================================================

p5 <- impact_plot(
  "Mean_absolute_change",
  "Magnitude of module score change",
  "Mean absolute score difference",
  "#8172B3"
)

save_figure(p5, "absolute_change")

# ============================================================
# 19. Figure 6: RMSE
# ============================================================

p6 <- impact_plot(
  "RMSE",
  "Overall score deviation after gene removal",
  "Root mean squared error (RMSE)",
  "#CB181D"
)

save_figure(p6, "RMSE")

# ============================================================
# 20. Figure 7: Summary heatmap
# ============================================================

heatmap_data <- do.call(
  rbind,
  lapply(
    metrics,
    function(metric) {

      values <- comparison[[metric]]
      impact <- values

      if (metric %in% c(
        "Spearman",
        "Pearson"
      )) {

        impact <- 1 - values
      }

      if (metric == "Mean_signed_change") {

        impact <- abs(values)
      }

      value_range <- range(impact)

      scaled <- if (
        diff(value_range) == 0
      ) {

        rep(0, length(values))

      } else {

        (impact - value_range[1]) /
          diff(value_range)
      }

      data.frame(
        Removed_gene = comparison$Removed_gene,
        Metric = metric,
        Value = values,
        Relative_impact = scaled
      )
    }
  )
)

heatmap_data$Removed_gene <- factor(
  heatmap_data$Removed_gene,
  levels = rev(comparison$Removed_gene)
)

heatmap_data$Metric <- factor(
  heatmap_data$Metric,
  levels = metrics,
  labels = c(
    "Spearman",
    "Pearson",
    "Ranking disruption",
    "Signed change",
    "Absolute change",
    "RMSE"
  )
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
    linewidth = 0.8
  ) +
  geom_text(
    aes(
      label = sprintf("%.4f", Value),
      colour = Relative_impact > 0.65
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
    low = "#F0F5FA",
    high = "#24578A",
    limits = c(0, 1),
    name = "Relative\nimpact"
  ) +
  labs(
    title = "Plasma cell differentiation LOGO summary",
    subtitle = subtitle_text,
    x = "Comparison measurement",
    y = "Removed gene",
    caption = paste(
      "Labels show original metric values.",
      "Colours are normalized within each metric."
    )
  ) +
  thesis_theme +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 30,
      hjust = 1
    )
  )

save_figure(
  p7,
  "summary_heatmap",
  width = 12,
  height = 6
)

# ============================================================
# 21. Verify figure files
# ============================================================

stopifnot(
  length(saved_files) == 14,
  all(file.exists(saved_files)),
  all(file.info(saved_files)$size > 0)
)

# ============================================================
# 22. Save runtime information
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
  Module = module_name,
  Cells = length(cell_ids),
  Original_signatures = 1,
  LOGO_signatures = 4,
  Total_signatures_scored = 5,
  Batch_size = batch_size,
  Number_of_batches = n_batches,
  Scoring_seconds = scoring_time,
  Total_seconds = total_time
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
# 23. Save methodological notes
# ============================================================

notes <- c(
  "Method: JASMINE oddsratio.",
  "Dataset: WuImmune.",
  "Module: Plasma_cell_differentiation_module.",
  "Branch B: Biological robustness.",
  "Input: log-normalized RNA expression.",
  "Batch size: 500.",
  "RankCalculation and ORCalculation retained.",
  "Each component normalized across all cells.",
  "Final score: average of normalized components.",
  "Each signature normalized independently.",
  "One original signature and four LOGO variants.",
  "Original score verification: PASS.",
  "Full expression matrix retained.",
  "Original dataset and original scores unchanged.",
  "Heatmap colours normalized within each metric.",
  "Score changes may reflect both gene removal and normalization.",
  "Biological specificity requires separate evaluation."
)

writeLines(
  notes,
  file.path(
    output_dir,
    paste0(prefix, "_methodological_notes.txt")
  )
)

# ============================================================
# 24. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat("Method:", method, "\n")
cat("Module:", module_name, "\n")
cat("Cells:", length(cell_ids), "\n")
cat("Original score verification: PASS\n")
cat("Original module genes: 4\n")
cat("LOGO variants: 4\n")
cat("Total score vectors: 5\n")
cat("New LOGO scores:", length(cell_ids) * 4, "\n")

cat(
  "Most influential gene(s) by Spearman:",
  paste(
    comparison$Removed_gene[
      comparison$Spearman ==
        min(comparison$Spearman)
    ],
    collapse = "; "
  ),
  "\n"
)

cat("Figures generated: 7\n")
cat("PNG files: 7\n")
cat("PDF files: 7\n")
cat("Figure verification: PASS\n")
cat("Scoring runtime:", scoring_time, "seconds\n")
cat("Total runtime:", total_time, "seconds\n")
cat("Original score files unchanged.\n")
cat("Results directory:", output_dir, "\n")
cat("Figures directory:", figure_dir, "\n")

cat("\nScript 34c_08 completed successfully.\n")
