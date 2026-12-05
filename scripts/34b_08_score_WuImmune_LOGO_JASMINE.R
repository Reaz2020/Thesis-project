
# ============================================================
# Script 34b_08: JASMINE Leave-One-Gene-Out analysis
# Dataset: WuImmune
# Pilot module: Cytotoxic
# Method: JASMINE oddsratio
# Scoring and visualization
# ============================================================

library(Seurat)
library(ggplot2)

source(
  "external/JASMINE/JASMINE_V1_11October2021.r"
)

total_start <- Sys.time()

method <- "JASMINE"
module_name <- "Cytotoxic_module"

results_dir <- "results/LOGO/pilot"

figures_dir <- file.path(
  "figures",
  "Leave_out_genes",
  "Cytotoxic",
  method
)

dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figures_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ============================================================
# 1. Load original data
# ============================================================

wu <- readRDS(
  "data/WuImmune_reclustered.rds"
)

modules <- readRDS(
  "data/WuImmune_62_modules_available.rds"
)

original_scores <- readRDS(
  "results/WuImmune_JASMINE_scores.rds"
)

DefaultAssay(wu) <- "RNA"

expr <- SeuratObject::GetAssayData(
  wu,
  assay = "RNA",
  layer = "data"
)

cell_ids <- colnames(expr)

rm(wu)
gc()

# ============================================================
# 2. Validate input
# ============================================================

stopifnot(
  ncol(expr) == 50063,
  nrow(expr) == 29733,
  length(modules) == 62,
  module_name %in% names(modules),
  !anyDuplicated(cell_ids),
  !anyDuplicated(original_scores$cell_id),
  setequal(cell_ids, original_scores$cell_id),
  all(
    unlist(modules, use.names = FALSE) %in%
      rownames(expr)
  )
)

original_scores <- original_scores[
  match(cell_ids, original_scores$cell_id),
  ,
  drop = FALSE
]

original_column <- paste0(
  method,
  "__",
  module_name
)

stopifnot(
  original_column %in% names(original_scores)
)

original_reference <- original_scores[[original_column]]

stopifnot(
  all(is.finite(original_reference))
)

# ============================================================
# 3. Prepare Cytotoxic LOGO signatures
# ============================================================

original_genes <- modules[[module_name]]

stopifnot(
  length(original_genes) == 8,
  !anyDuplicated(original_genes)
)

pilot_modules <- list()

pilot_modules[[module_name]] <- original_genes

for (gene in original_genes) {

  variant_name <- paste0(
    module_name,
    "__LOGO__",
    gene
  )

  pilot_modules[[variant_name]] <- setdiff(
    original_genes,
    gene
  )
}

stopifnot(
  length(pilot_modules) == 9,
  all(lengths(pilot_modules)[-1] == 7)
)

cat("Input checks: PASS\n")
cat("Cells:", ncol(expr), "\n")
cat("Genes:", nrow(expr), "\n")
cat("Original module genes:", length(original_genes), "\n")
cat("LOGO variants:", length(pilot_modules) - 1, "\n")
cat("Pilot signatures:", length(pilot_modules), "\n")

print(pilot_modules)

# ============================================================
# 4. Prepare raw component matrices
# ============================================================

raw_rank <- matrix(
  NA_real_,
  nrow = length(cell_ids),
  ncol = length(pilot_modules),
  dimnames = list(
    cell_ids,
    names(pilot_modules)
  )
)

raw_or <- raw_rank

batch_size <- 500

n_batches <- ceiling(
  length(cell_ids) / batch_size
)

cat("\nStarting JASMINE scoring...\n")
cat("Batch size:", batch_size, "\n")
cat("Number of batches:", n_batches, "\n")

scoring_start <- Sys.time()

# ============================================================
# 5. Calculate raw JASMINE components
# Same procedure as original Script 14
# ============================================================

for (b in seq_len(n_batches)) {

  first <- (b - 1) * batch_size + 1

  last <- min(
    b * batch_size,
    length(cell_ids)
  )

  idx <- first:last

  batch_expr <- as.matrix(
    expr[, idx, drop = FALSE]
  )

  for (m in seq_along(pilot_modules)) {

    genes <- pilot_modules[[m]]

    stopifnot(length(genes) >= 2)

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

    or_values <- ORCalculation(
      batch_expr,
      genes
    )

    stopifnot(
      length(rank_values) == length(idx),
      length(or_values) == length(idx)
    )

    raw_rank[idx, m] <- rank_values
    raw_or[idx, m] <- or_values
  }

  rm(batch_expr)

  cat(
    "Batch", b,
    "of", n_batches,
    "| Cells completed:", last,
    "of", length(cell_ids),
    "\n"
  )
}

# ============================================================
# 6. Original JASMINE normalization
# Normalize each component across ALL cells
# ============================================================

safe_minmax <- function(x) {

  if (any(!is.finite(x))) {

    stop(
      "Non-finite raw JASMINE component detected."
    )
  }

  range_x <- range(x)

  if (range_x[1] == range_x[2]) {

    return(rep(0, length(x)))
  }

  (x - range_x[1]) /
    (range_x[2] - range_x[1])
}

score_matrix <- raw_rank

normalization_summary <- data.frame(
  Signature = names(pilot_modules),
  Rank_min = NA_real_,
  Rank_max = NA_real_,
  OR_min = NA_real_,
  OR_max = NA_real_
)

for (m in seq_along(pilot_modules)) {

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

  score_matrix[, m] <- (
    normalized_rank + normalized_or
  ) / 2
}

scoring_runtime <- as.numeric(
  difftime(
    Sys.time(),
    scoring_start,
    units = "secs"
  )
)

stopifnot(
  nrow(score_matrix) == 50063,
  ncol(score_matrix) == 9,
  all(is.finite(score_matrix)),
  all(apply(score_matrix, 2, sd) > 0)
)

cat("\nJASMINE scoring completed.\n")
cat("Scoring runtime:", scoring_runtime, "seconds\n")

# ============================================================
# 7. Verify original Cytotoxic score
# ============================================================

recalculated_original <- score_matrix[, module_name]

max_difference <- max(
  abs(
    recalculated_original -
      original_reference
  )
)

original_spearman <- cor(
  original_reference,
  recalculated_original,
  method = "spearman"
)

original_pearson <- cor(
  original_reference,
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
    results_dir,
    "WuImmune_LOGO_JASMINE_original_verification.csv"
  ),
  row.names = FALSE
)

if (!verification_pass) {

  stop(
    "Original JASMINE score verification failed. ",
    "Do not interpret LOGO results."
  )
}

# ============================================================
# 8. Compare each LOGO variant with original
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

      new_score <- score_matrix[, variant_name]

      difference <- new_score -
        recalculated_original

      spearman_value <- cor(
        recalculated_original,
        new_score,
        method = "spearman"
      )

      pearson_value <- cor(
        recalculated_original,
        new_score,
        method = "pearson"
      )

      data.frame(
        Method = method,
        Module = module_name,
        Removed_gene = gene,
        Original_module_size = 8,
        LOGO_module_size = 7,
        Spearman = spearman_value,
        Pearson = pearson_value,
        Ranking_disruption = 1 - spearman_value,
        Mean_signed_change = mean(difference),
        Mean_absolute_change = mean(abs(difference)),
        RMSE = sqrt(mean(difference^2))
      )
    }
  )
)

comparison <- comparison[
  order(comparison$Spearman),
  ,
  drop = FALSE
]

rownames(comparison) <- NULL

cat("\n===== LOGO COMPARISON =====\n")

print(
  comparison[, c(
    "Removed_gene",
    "Spearman",
    "Pearson",
    "Mean_signed_change",
    "Mean_absolute_change",
    "RMSE"
  )],
  row.names = FALSE
)

# ============================================================
# 9. Save results
# ============================================================

pilot_scores <- data.frame(
  cell_id = cell_ids,
  score_matrix,
  check.names = FALSE,
  row.names = NULL
)

names(pilot_scores)[-1] <- paste0(
  method,
  "__",
  names(pilot_modules)
)

saveRDS(
  pilot_scores,
  file.path(
    results_dir,
    "WuImmune_LOGO_JASMINE_scores.rds"
  )
)

write.csv(
  pilot_scores,
  file.path(
    results_dir,
    "WuImmune_LOGO_JASMINE_scores.csv"
  ),
  row.names = FALSE
)

write.csv(
  comparison,
  file.path(
    results_dir,
    "WuImmune_LOGO_JASMINE_comparison.csv"
  ),
  row.names = FALSE
)

write.csv(
  normalization_summary,
  file.path(
    results_dir,
    "WuImmune_LOGO_JASMINE_normalization.csv"
  ),
  row.names = FALSE
)

saveRDS(
  list(
    raw_rank = raw_rank,
    raw_or = raw_or
  ),
  file.path(
    results_dir,
    "WuImmune_LOGO_JASMINE_raw_components.rds"
  )
)

# ============================================================
# 10. Visualization settings
# ============================================================

plot_data <- comparison

plot_data$Removed_gene <- factor(
  plot_data$Removed_gene,
  levels = rev(comparison$Removed_gene)
)

thesis_theme <- theme_minimal(
  base_size = 13
) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 17
    ),
    plot.subtitle = element_text(
      size = 11
    ),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.caption = element_text(
      size = 10
    )
  )

saved_files <- character()

save_figure <- function(
    plot,
    filename,
    width = 10,
    height = 6
) {

  png_path <- file.path(
    figures_dir,
    paste0(filename, ".png")
  )

  pdf_path <- file.path(
    figures_dir,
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
# 11. Spearman correlation
# ============================================================

p1 <- ggplot(
  plot_data,
  aes(
    x = Spearman,
    y = Removed_gene
  )
) +
  geom_segment(
    aes(
      x = 0,
      xend = Spearman,
      yend = Removed_gene
    ),
    colour = "#A6CEE3",
    linewidth = 1
  ) +
  geom_point(
    colour = "#2166AC",
    size = 4
  ) +
  geom_text(
    aes(label = sprintf("%.4f", Spearman)),
    hjust = -0.25,
    size = 4
  ) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed"
  ) +
  coord_cartesian(
    xlim = c(-1, 1.08)
  ) +
  labs(
    title = "JASMINE: Spearman correlation",
    subtitle = "Cytotoxic module | Leave-one-gene-out",
    x = "Spearman correlation with original score",
    y = "Removed gene",
    caption = "Lower correlation indicates greater ranking disruption."
  ) +
  thesis_theme

save_figure(
  p1,
  "WuImmune_LOGO_JASMINE_Spearman"
)

# ============================================================
# 12. Pearson correlation
# ============================================================

p2 <- ggplot(
  plot_data,
  aes(
    x = Pearson,
    y = Removed_gene
  )
) +
  geom_segment(
    aes(
      x = 0,
      xend = Pearson,
      yend = Removed_gene
    ),
    colour = "#A6CEE3",
    linewidth = 1
  ) +
  geom_point(
    colour = "#238B45",
    size = 4
  ) +
  geom_text(
    aes(label = sprintf("%.4f", Pearson)),
    hjust = -0.25,
    size = 4
  ) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed"
  ) +
  coord_cartesian(
    xlim = c(-1, 1.08)
  ) +
  labs(
    title = "JASMINE: Pearson correlation",
    subtitle = "Cytotoxic module | Leave-one-gene-out",
    x = "Pearson correlation with original score",
    y = "Removed gene"
  ) +
  thesis_theme

save_figure(
  p2,
  "WuImmune_LOGO_JASMINE_Pearson"
)

# ============================================================
# 13. Ranking disruption
# ============================================================

p3 <- ggplot(
  plot_data,
  aes(
    x = Ranking_disruption,
    y = Removed_gene
  )
) +
  geom_col(
    fill = "#D95F02",
    width = 0.65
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
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.2))
  ) +
  labs(
    title = "JASMINE: Ranking disruption",
    subtitle = "Cytotoxic module | 50,063 cells",
    x = "1 - Spearman correlation",
    y = "Removed gene",
    caption = "Higher values indicate greater sensitivity to gene removal."
  ) +
  thesis_theme

save_figure(
  p3,
  "WuImmune_LOGO_JASMINE_ranking_disruption"
)

# ============================================================
# 14. Mean signed score change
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
    y = Removed_gene,
    fill = Direction
  )
) +
  geom_col(width = 0.65) +
  geom_vline(
    xintercept = 0,
    colour = "grey30"
  ) +
  scale_fill_manual(
    values = c(
      Increase = "#2166AC",
      Decrease = "#B2182B"
    )
  ) +
  labs(
    title = "JASMINE: Mean signed score change",
    subtitle = "Cytotoxic module | Leave-one-gene-out",
    x = "Mean LOGO score minus original score",
    y = "Removed gene",
    fill = "Direction"
  ) +
  thesis_theme

save_figure(
  p4,
  "WuImmune_LOGO_JASMINE_signed_change"
)

# ============================================================
# 15. Mean absolute score change
# ============================================================

p5 <- ggplot(
  plot_data,
  aes(
    x = Mean_absolute_change,
    y = Removed_gene
  )
) +
  geom_col(
    fill = "#756BB1",
    width = 0.65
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
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.2))
  ) +
  labs(
    title = "JASMINE: Mean absolute score change",
    subtitle = "Cytotoxic module | Leave-one-gene-out",
    x = "Mean absolute difference",
    y = "Removed gene"
  ) +
  thesis_theme

save_figure(
  p5,
  "WuImmune_LOGO_JASMINE_absolute_change"
)

# ============================================================
# 16. RMSE
# ============================================================

p6 <- ggplot(
  plot_data,
  aes(
    x = RMSE,
    y = Removed_gene
  )
) +
  geom_col(
    fill = "#CB181D",
    width = 0.65
  ) +
  geom_text(
    aes(label = sprintf("%.4f", RMSE)),
    hjust = -0.15,
    size = 4
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.2))
  ) +
  labs(
    title = "JASMINE: Root mean squared error",
    subtitle = "Cytotoxic module | Leave-one-gene-out",
    x = "RMSE relative to original score",
    y = "Removed gene"
  ) +
  thesis_theme

save_figure(
  p6,
  "WuImmune_LOGO_JASMINE_RMSE"
)

# ============================================================
# 17. Summary heatmap
# Colour normalized separately within each metric
# ============================================================

metrics <- c(
  "Spearman",
  "Pearson",
  "Ranking_disruption",
  "Mean_signed_change",
  "Mean_absolute_change",
  "RMSE"
)

heatmap_data <- do.call(
  rbind,
  lapply(
    metrics,
    function(metric) {

      values <- comparison[[metric]]

      colour_values <- values

      if (metric %in% c("Spearman", "Pearson")) {

        colour_values <- 1 - values
      }

      if (metric == "Mean_signed_change") {

        colour_values <- abs(values)
      }

      value_range <- range(colour_values)

      scaled <- if (
        diff(value_range) == 0
      ) {

        rep(0, length(values))

      } else {

        (colour_values - value_range[1]) /
          diff(value_range)
      }

      data.frame(
        Removed_gene = comparison$Removed_gene,
        Metric = metric,
        Value = values,
        Scaled_value = scaled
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
    fill = Scaled_value
  )
) +
  geom_tile(
    colour = "white",
    linewidth = 0.7
  ) +
  geom_text(
    aes(
      label = sprintf("%.4f", Value),
      colour = Scaled_value > 0.6
    ),
    size = 3.8
  ) +
  scale_colour_manual(
    values = c(
      "TRUE" = "white",
      "FALSE" = "black"
    ),
    guide = "none"
  ) +
  scale_fill_gradient(
    low = "#F7FBFF",
    high = "#B2182B",
    limits = c(0, 1),
    name = "Relative\nsensitivity"
  ) +
  labs(
    title = "JASMINE: LOGO summary heatmap",
    subtitle = "Cytotoxic module | Eight individual gene removals",
    x = NULL,
    y = "Removed gene",
    caption = paste(
      "Labels show original metric values.",
      "Colours are normalized within each metric.",
      "Darker colours indicate greater relative sensitivity."
    )
  ) +
  thesis_theme +
  theme(
    axis.text.x = element_text(
      angle = 35,
      hjust = 1
    ),
    panel.grid = element_blank()
  )

save_figure(
  p7,
  "WuImmune_LOGO_JASMINE_summary_heatmap",
  width = 12,
  height = 7
)

# ============================================================
# 18. Verify saved figures
# ============================================================

stopifnot(
  length(saved_files) == 14,
  all(file.exists(saved_files)),
  all(file.info(saved_files)$size > 0)
)

total_runtime <- as.numeric(
  difftime(
    Sys.time(),
    total_start,
    units = "secs"
  )
)

# ============================================================
# 19. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat("Method:", method, "\n")
cat("Module: Cytotoxic\n")
cat("Cells:", length(cell_ids), "\n")
cat("Original score verification: PASS\n")
cat("Original signatures: 1\n")
cat("LOGO variants: 8\n")
cat("Total score vectors: 9\n")
cat("New LOGO scores:", length(cell_ids) * 8, "\n")
cat("Figures generated: 7\n")
cat("PNG files: 7\n")
cat("PDF files: 7\n")
cat("Figure verification: PASS\n")
cat("Scoring runtime:", scoring_runtime, "seconds\n")
cat("Total runtime:", total_runtime, "seconds\n")
cat("Original score files unchanged.\n")
cat("Results directory:", results_dir, "\n")
cat("Figures directory:", figures_dir, "\n")

cat(
  "\nScript 34b_08 completed successfully.\n"
)
