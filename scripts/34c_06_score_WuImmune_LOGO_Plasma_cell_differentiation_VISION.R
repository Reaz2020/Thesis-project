
# ============================================================
# Script 34c_06: Plasma cell differentiation LOGO
# Method: VISION
# Branch B: Biological robustness
# ============================================================

library(Seurat)
library(SeuratObject)
library(VISION)
library(Matrix)
library(ggplot2)

start_time <- Sys.time()

set.seed(123)

method <- "VISION"
module_name <- "Plasma_cell_differentiation_module"

prefix <- "WuImmune_LOGO_Plasma_VISION"

output_dir <- "results/LOGO/Plasma_cell_differentiation"

figure_dir <- file.path(
  "figures",
  "Leave_out_genes",
  "Plasma_cell_differentiation",
  "VISION"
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
  all(lengths(modules) >= 3),
  !anyDuplicated(names(modules))
)

cat("Input checks: PASS\n")
cat("Cells:", ncol(expr), "\n")
cat("Genes:", nrow(expr), "\n")
cat("Original module:", module_name, "\n")
cat("Original module size:", length(original_genes), "\n")
cat("LOGO variants:", length(logo_names), "\n")
cat("Total signatures:", length(modules), "\n")

cat(
  "VISION version:",
  as.character(packageVersion("VISION")),
  "\n"
)

print(modules)

# ============================================================
# 3. Create VISION signatures
# Same parameters as original Script 16
# ============================================================

cat("\nCreating VISION signatures...\n")

signatures <- lapply(
  seq_along(modules),
  function(i) {

    genes <- modules[[i]]

    weights <- setNames(
      rep(1, length(genes)),
      genes
    )

    VISION::createGeneSignature(
      name = names(modules)[i],
      sigData = weights
    )
  }
)

names(signatures) <- names(modules)

cat(
  "Signatures created:",
  length(signatures),
  "\n"
)

# ============================================================
# 4. Create VISION object
# ============================================================

cat("\nCreating VISION object...\n")

vision <- VISION::Vision(expr)

cat("VISION object created.\n")

# ============================================================
# 5. Add signatures
# ============================================================

cat("\nAdding VISION signatures...\n")

vision <- VISION::addSignatures(
  object = vision,
  signatures = signatures,
  min_signature_genes = 3,
  sig_gene_threshold = 0
)

retained_names <- names(vision@sigData)

cat(
  "Signatures retained:",
  length(retained_names),
  "\n"
)

stopifnot(
  length(retained_names) == 5,
  setequal(
    retained_names,
    names(modules)
  )
)

cat("Signature retention: PASS\n")

# ============================================================
# 6. Calculate VISION signature scores
# ============================================================

cat("\nStarting VISION scoring...\n")

gc()

scoring_start <- Sys.time()

vision <- VISION::calcSignatureScores(
  object = vision,
  sig_norm_method = NULL,
  sig_gene_importance = TRUE
)

scoring_time <- as.numeric(
  difftime(
    Sys.time(),
    scoring_start,
    units = "secs"
  )
)

cat("\nVISION scoring completed.\n")

cat(
  "Scoring runtime:",
  scoring_time,
  "seconds\n"
)

# ============================================================
# 7. Extract calculated scores
# ============================================================

scores <- as.matrix(
  VISION::getSignatureScores(vision)
)

cat("Raw score dimensions:", dim(scores), "\n")

stopifnot(
  nrow(scores) == length(cell_ids),
  ncol(scores) == length(modules),
  !anyDuplicated(rownames(scores)),
  !anyDuplicated(colnames(scores)),
  setequal(rownames(scores), cell_ids),
  setequal(colnames(scores), names(modules))
)

scores <- scores[
  cell_ids,
  names(modules),
  drop = FALSE
]

stopifnot(
  nrow(scores) == 50063,
  ncol(scores) == 5,
  identical(rownames(scores), cell_ids),
  identical(colnames(scores), names(modules)),
  all(is.finite(scores)),
  all(apply(scores, 2, sd) > 0)
)

cat("Score quality: PASS\n")

rm(vision, expr, signatures)
gc()

# ============================================================
# 8. Load previously saved original VISION scores
# ============================================================

original_scores <- readRDS(
  "results/WuImmune_VISION_scores.rds"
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
# 9. Verify original score reproducibility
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
    "Original VISION verification failed. ",
    "Investigate scoring parameters before continuing."
  )
}

# ============================================================
# 10. Compare original and modified scores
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
        Mean_absolute_change = mean(abs(difference)),
        RMSE = sqrt(mean(difference^2))
      )
    }
  )
)

comparison <- comparison[
  order(comparison$Spearman),
]

rownames(comparison) <- NULL

cat("\n===== LOGO COMPARISON =====\n")

print(
  comparison[, c(
    "Removed_gene",
    "Spearman",
    "Pearson",
    "Ranking_disruption",
    "Mean_signed_change",
    "Mean_absolute_change",
    "RMSE"
  )],
  row.names = FALSE
)

# ============================================================
# 11. Save numerical results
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

# ============================================================
# 12. Visualization settings
# ============================================================

plot_data <- comparison

plot_data$Removed_gene <- factor(
  plot_data$Removed_gene,
  levels = rev(comparison$Removed_gene)
)

subtitle_text <- paste(
  "VISION | Plasma cell differentiation",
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
# 13. Correlation plot function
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
# 14. Figure 1: Spearman
# ============================================================

p1 <- correlation_plot(
  "Spearman",
  "Cell ranking stability after gene removal",
  "#326B9D"
)

save_figure(p1, "Spearman")

# ============================================================
# 15. Figure 2: Pearson
# ============================================================

p2 <- correlation_plot(
  "Pearson",
  "Linear score stability after gene removal",
  "#26835B"
)

save_figure(p2, "Pearson")

# ============================================================
# 16. Impact plot function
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
# 17. Figure 3: Ranking disruption
# ============================================================

p3 <- impact_plot(
  "Ranking_disruption",
  "Individual gene influence on cell ranking",
  "Ranking disruption (1 - Spearman)",
  "#D95F02"
)

save_figure(p3, "ranking_disruption")

# ============================================================
# 18. Figure 4: Signed score change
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
# 19. Figure 5: Mean absolute change
# ============================================================

p5 <- impact_plot(
  "Mean_absolute_change",
  "Magnitude of module score change",
  "Mean absolute score difference",
  "#8172B3"
)

save_figure(p5, "absolute_change")

# ============================================================
# 20. Figure 6: RMSE
# ============================================================

p6 <- impact_plot(
  "RMSE",
  "Overall score deviation after gene removal",
  "Root mean squared error (RMSE)",
  "#CB181D"
)

save_figure(p6, "RMSE")

# ============================================================
# 21. Figure 7: Summary heatmap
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
# 22. Verify figure files
# ============================================================

stopifnot(
  length(saved_files) == 14,
  all(file.exists(saved_files)),
  all(file.info(saved_files)$size > 0)
)

# ============================================================
# 23. Save runtime information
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
  Minimum_signature_genes = 3,
  Signature_gene_threshold = 0,
  Signature_normalization = "NULL",
  Signature_gene_importance = TRUE,
  Random_seed = 123,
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

cat("\nScript 34c_06 completed successfully.\n")
