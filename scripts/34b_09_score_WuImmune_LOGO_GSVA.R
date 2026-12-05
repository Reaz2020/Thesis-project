
# ============================================================
# Script 34b_09: GSVA Leave-One-Gene-Out analysis
# Dataset: WuImmune
# Pilot module: Cytotoxic
# Full dataset scoring and visualization
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(GSVA)
  library(Matrix)
  library(ggplot2)
})

set.seed(123)

total_start <- Sys.time()

method <- "GSVA"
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
  "results/WuImmune_GSVA_scores.rds"
)

expr <- SeuratObject::GetAssayData(
  wu,
  assay = "RNA",
  layer = "data"
)

cell_ids <- colnames(expr)
module_names <- names(modules)

rm(wu)
gc()

# ============================================================
# 2. Validate input
# ============================================================

stopifnot(
  ncol(expr) == 50063,
  nrow(expr) == 29733,
  length(modules) == 62,
  module_name %in% module_names,
  !anyDuplicated(module_names),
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

reference_columns <- paste0(
  method,
  "__",
  module_names
)

stopifnot(
  all(reference_columns %in% names(original_scores))
)

reference_matrix <- as.matrix(
  original_scores[, reference_columns, drop = FALSE]
)

stopifnot(
  all(is.finite(reference_matrix)),
  all(apply(reference_matrix, 2, sd) > 0)
)

# ============================================================
# 3. Prepare LOGO variants
# ============================================================

original_genes <- modules[[module_name]]

stopifnot(
  length(original_genes) == 8,
  !anyDuplicated(original_genes)
)

logo_modules <- list()

for (gene in original_genes) {

  variant_name <- paste0(
    module_name,
    "__LOGO__",
    gene
  )

  logo_modules[[variant_name]] <- setdiff(
    original_genes,
    gene
  )
}

all_modules <- c(
  modules,
  logo_modules
)

stopifnot(
  length(logo_modules) == 8,
  length(all_modules) == 70,
  all(lengths(logo_modules) == 7),
  !anyDuplicated(names(all_modules))
)

cat("Input checks: PASS\n")
cat("Cells:", ncol(expr), "\n")
cat("Genes:", nrow(expr), "\n")
cat("Original modules:", length(modules), "\n")
cat("LOGO variants:", length(logo_modules), "\n")
cat("Total signatures:", length(all_modules), "\n")
cat("GSVA version:", as.character(packageVersion("GSVA")), "\n")

print(logo_modules)

# ============================================================
# 4. Create GSVA parameters
# Same settings as original Script 17
# ============================================================

param <- GSVA::gsvaParam(
  exprData = expr,
  geneSets = all_modules,
  kcdf = "Gaussian",
  minSize = 1,
  maxSize = Inf,
  sparse = TRUE
)

cat("\nGSVA parameters:\n")
print(param)

# ============================================================
# 5. Run GSVA on the FULL dataset
# Do not divide cells into independent batches
# ============================================================

cat("\nStarting full GSVA scoring...\n")

gc()

scoring_start <- Sys.time()

scores <- GSVA::gsva(
  param,
  verbose = TRUE
)

scoring_runtime <- as.numeric(
  difftime(
    Sys.time(),
    scoring_start,
    units = "secs"
  )
)

cat("\nGSVA scoring completed.\n")
cat("Scoring runtime:", scoring_runtime, "seconds\n")
cat("Scoring runtime:", scoring_runtime / 60, "minutes\n")

# ============================================================
# 6. Validate GSVA output
# ============================================================

scores <- as.matrix(scores)

stopifnot(
  nrow(scores) == 70,
  ncol(scores) == 50063,
  !anyDuplicated(rownames(scores)),
  !anyDuplicated(colnames(scores)),
  setequal(rownames(scores), names(all_modules)),
  setequal(colnames(scores), cell_ids)
)

scores <- scores[
  names(all_modules),
  cell_ids,
  drop = FALSE
]

stopifnot(
  all(is.finite(scores)),
  all(apply(scores, 1, sd) > 0)
)

cat("Score dimensions:", dim(scores), "\n")
cat("Score quality: PASS\n")

# Save checkpoint before further analysis

saveRDS(
  scores,
  file.path(
    results_dir,
    "WuImmune_LOGO_GSVA_all70_checkpoint.rds"
  )
)

rm(param, expr)
gc()

# ============================================================
# 7. Verify all 62 original modules
# ============================================================

tolerance <- 1e-10

verification <- do.call(
  rbind,
  lapply(
    module_names,
    function(module) {

      reference <- original_scores[[
        paste0(method, "__", module)
      ]]

      recalculated <- scores[module, ]

      max_difference <- max(
        abs(reference - recalculated)
      )

      spearman_value <- cor(
        reference,
        recalculated,
        method = "spearman"
      )

      pearson_value <- cor(
        reference,
        recalculated,
        method = "pearson"
      )

      passed <- (
        max_difference <= tolerance &&
        abs(spearman_value - 1) <= tolerance &&
        abs(pearson_value - 1) <= tolerance
      )

      data.frame(
        Method = method,
        Module = module,
        Cells = length(cell_ids),
        Maximum_absolute_difference = max_difference,
        Spearman = spearman_value,
        Pearson = pearson_value,
        Tolerance = tolerance,
        Reproducibility = ifelse(
          passed,
          "PASS",
          "FAIL"
        )
      )
    }
  )
)

write.csv(
  verification,
  file.path(
    results_dir,
    "WuImmune_LOGO_GSVA_all62_verification.csv"
  ),
  row.names = FALSE
)

cytotoxic_verification <- verification[
  verification$Module == module_name,
  ,
  drop = FALSE
]

write.csv(
  cytotoxic_verification,
  file.path(
    results_dir,
    "WuImmune_LOGO_GSVA_original_verification.csv"
  ),
  row.names = FALSE
)

cat("\n===== ORIGINAL SCORE VERIFICATION =====\n")

cat("Original modules verified:", nrow(verification), "\n")

cat(
  "Modules passing:",
  sum(verification$Reproducibility == "PASS"),
  "\n"
)

cat(
  "Modules failing:",
  sum(verification$Reproducibility == "FAIL"),
  "\n"
)

cat("\nCytotoxic verification:\n")

print(
  cytotoxic_verification,
  row.names = FALSE
)

if (any(verification$Reproducibility != "PASS")) {

  stop(
    "Original GSVA score verification failed. ",
    "Checkpoint saved. Do not interpret LOGO results."
  )
}

# ============================================================
# 8. Extract Cytotoxic pilot scores
# ============================================================

pilot_names <- c(
  module_name,
  names(logo_modules)
)

score_matrix <- t(
  scores[pilot_names, , drop = FALSE]
)

stopifnot(
  nrow(score_matrix) == 50063,
  ncol(score_matrix) == 9
)

recalculated_original <- score_matrix[, module_name]

# ============================================================
# 9. Compare each LOGO variant with original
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
# 10. Save results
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
  pilot_names
)

saveRDS(
  pilot_scores,
  file.path(
    results_dir,
    "WuImmune_LOGO_GSVA_scores.rds"
  )
)

write.csv(
  pilot_scores,
  file.path(
    results_dir,
    "WuImmune_LOGO_GSVA_scores.csv"
  ),
  row.names = FALSE
)

write.csv(
  comparison,
  file.path(
    results_dir,
    "WuImmune_LOGO_GSVA_comparison.csv"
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

thesis_theme <- theme_minimal(
  base_size = 13
) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 17
    ),
    plot.subtitle = element_text(size = 11),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.caption = element_text(size = 10)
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
# 12. Spearman correlation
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
    title = "GSVA: Spearman correlation",
    subtitle = "Cytotoxic module | Leave-one-gene-out",
    x = "Spearman correlation with original score",
    y = "Removed gene",
    caption = "Lower correlation indicates greater ranking disruption."
  ) +
  thesis_theme

save_figure(
  p1,
  "WuImmune_LOGO_GSVA_Spearman"
)

# ============================================================
# 13. Pearson correlation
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
    title = "GSVA: Pearson correlation",
    subtitle = "Cytotoxic module | Leave-one-gene-out",
    x = "Pearson correlation with original score",
    y = "Removed gene"
  ) +
  thesis_theme

save_figure(
  p2,
  "WuImmune_LOGO_GSVA_Pearson"
)

# ============================================================
# 14. Ranking disruption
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
      label = sprintf("%.4f", Ranking_disruption)
    ),
    hjust = -0.15,
    size = 4
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.2))
  ) +
  labs(
    title = "GSVA: Ranking disruption",
    subtitle = "Cytotoxic module | 50,063 cells",
    x = "1 - Spearman correlation",
    y = "Removed gene",
    caption = "Higher values indicate greater sensitivity to gene removal."
  ) +
  thesis_theme

save_figure(
  p3,
  "WuImmune_LOGO_GSVA_ranking_disruption"
)

# ============================================================
# 15. Mean signed score change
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
    title = "GSVA: Mean signed score change",
    subtitle = "Cytotoxic module | Leave-one-gene-out",
    x = "Mean LOGO score minus original score",
    y = "Removed gene",
    fill = "Direction"
  ) +
  thesis_theme

save_figure(
  p4,
  "WuImmune_LOGO_GSVA_signed_change"
)

# ============================================================
# 16. Mean absolute score change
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
      label = sprintf("%.4f", Mean_absolute_change)
    ),
    hjust = -0.15,
    size = 4
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.2))
  ) +
  labs(
    title = "GSVA: Mean absolute score change",
    subtitle = "Cytotoxic module | Leave-one-gene-out",
    x = "Mean absolute difference",
    y = "Removed gene"
  ) +
  thesis_theme

save_figure(
  p5,
  "WuImmune_LOGO_GSVA_absolute_change"
)

# ============================================================
# 17. RMSE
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
    title = "GSVA: Root mean squared error",
    subtitle = "Cytotoxic module | Leave-one-gene-out",
    x = "RMSE relative to original score",
    y = "Removed gene"
  ) +
  thesis_theme

save_figure(
  p6,
  "WuImmune_LOGO_GSVA_RMSE"
)

# ============================================================
# 18. Summary heatmap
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
    title = "GSVA: LOGO summary heatmap",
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
  "WuImmune_LOGO_GSVA_summary_heatmap",
  width = 12,
  height = 7
)

# ============================================================
# 19. Verify saved figures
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
# 20. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat("Method:", method, "\n")
cat("Module: Cytotoxic\n")
cat("Cells:", length(cell_ids), "\n")
cat("Original modules verified: 62\n")
cat("Original score verification: PASS\n")
cat("Total signatures scored: 70\n")
cat("LOGO variants: 8\n")
cat("Pilot score vectors saved: 9\n")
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
  "\nScript 34b_09 completed successfully.\n"
)
