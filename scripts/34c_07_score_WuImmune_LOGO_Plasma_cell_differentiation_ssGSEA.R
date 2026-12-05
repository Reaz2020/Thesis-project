
# ============================================================
# Script 34c_07: Plasma cell differentiation LOGO
# Method: ssGSEA
# Branch B: Biological robustness
# Scoring, verification and automatic visualization
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(GSVA)
  library(BiocParallel)
  library(ggplot2)
})

start_time <- Sys.time()

method <- "ssGSEA"
module_name <- "Plasma_cell_differentiation_module"

prefix <- "WuImmune_LOGO_Plasma_ssGSEA"

output_dir <- "results/LOGO/Plasma_cell_differentiation"

figure_dir <- file.path(
  "figures",
  "Leave_out_genes",
  "Plasma_cell_differentiation",
  "ssGSEA"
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

expr <- SeuratObject::GetAssayData(
  wu,
  assay = "RNA",
  layer = "data"
)

original_modules <- readRDS(
  "data/WuImmune_62_modules_available.rds"
)

cell_ids <- colnames(expr)

rm(wu)
gc()

# ============================================================
# 2. Validate inputs
# ============================================================

stopifnot(
  ncol(expr) == 50063,
  nrow(expr) == 29733,
  length(original_modules) == 62,
  !anyDuplicated(cell_ids),
  !anyDuplicated(rownames(expr)),
  !anyDuplicated(names(original_modules)),
  module_name %in% names(original_modules),
  all(
    unlist(
      original_modules,
      use.names = FALSE
    ) %in% rownames(expr)
  )
)

original_genes <- original_modules[[module_name]]

stopifnot(
  length(original_genes) == 4,
  !anyDuplicated(original_genes),
  setequal(
    original_genes,
    c("XBP1", "PRDM1", "MZB1", "JCHAIN")
  )
)

# ============================================================
# 3. Create four LOGO variants
# ============================================================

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

logo_names <- names(logo_modules)

stopifnot(
  length(logo_modules) == 4,
  all(lengths(logo_modules) == 3)
)

# Retain all original modules in their original order.

modules <- c(
  original_modules,
  logo_modules
)

stopifnot(
  length(modules) == 66,
  !anyDuplicated(names(modules)),
  identical(
    modules[seq_along(original_modules)],
    original_modules
  )
)

modules <- lapply(
  modules,
  function(g) intersect(g, rownames(expr))
)

stopifnot(all(lengths(modules) > 0))

cat("Input checks: PASS\n")
cat("Cells:", ncol(expr), "\n")
cat("Genes:", nrow(expr), "\n")
cat("Original modules:", length(original_modules), "\n")
cat("LOGO variants:", length(logo_modules), "\n")
cat("Total scoring signatures:", length(modules), "\n")

cat(
  "GSVA version:",
  as.character(packageVersion("GSVA")),
  "\n"
)

print(logo_modules)

# ============================================================
# 4. Define unnormalized ssGSEA scoring
# Same settings as Cytotoxic Script 34b_07
# ============================================================

run_ssgsea <- function(
    expression_matrix,
    gene_sets = modules
) {

  param <- GSVA::ssgseaParam(
    exprData = expression_matrix,
    geneSets = gene_sets,
    minSize = 1,
    maxSize = Inf,
    alpha = 0.25,
    normalize = FALSE
  )

  result <- GSVA::gsva(
    param,
    verbose = FALSE,
    BPPARAM = BiocParallel::SerialParam()
  )

  stopifnot(
    all(names(gene_sets) %in% rownames(result)),
    all(
      colnames(expression_matrix) %in%
        colnames(result)
    )
  )

  result <- as.matrix(
    result[
      names(gene_sets),
      colnames(expression_matrix),
      drop = FALSE
    ]
  )

  stopifnot(all(is.finite(result)))

  result
}

# ============================================================
# 5. Validate batch-based scoring
# ============================================================

cat("\nValidating batch-based scoring...\n")

set.seed(42)

test_idx <- sort(
  sample(seq_len(ncol(expr)), 100)
)

test_expr <- expr[
  , test_idx, drop = FALSE
]

test_full <- run_ssgsea(test_expr)

test_batch1 <- run_ssgsea(
  test_expr[, 1:50, drop = FALSE]
)

test_batch2 <- run_ssgsea(
  test_expr[, 51:100, drop = FALSE]
)

test_combined <- cbind(
  test_batch1,
  test_batch2
)

batch_difference <- max(
  abs(test_full - test_combined)
)

cat(
  "Maximum batch difference:",
  batch_difference,
  "\n"
)

stopifnot(
  isTRUE(
    all.equal(
      test_full,
      test_combined,
      tolerance = 1e-8
    )
  )
)

# Check whether adding LOGO signatures changes
# the unnormalized original signature scores.

test_original_only <- run_ssgsea(
  test_expr,
  modules[names(original_modules)]
)

signature_difference <- max(
  abs(
    test_original_only -
      test_full[
        names(original_modules),
        ,
        drop = FALSE
      ]
  )
)

cat(
  "Original signature context difference:",
  signature_difference,
  "\n"
)

stopifnot(
  isTRUE(
    all.equal(
      test_original_only,
      test_full[
        names(original_modules),
        ,
        drop = FALSE
      ],
      tolerance = 1e-8
    )
  )
)

cat("Batch and signature validation: PASS\n")

rm(
  test_expr,
  test_full,
  test_batch1,
  test_batch2,
  test_combined,
  test_original_only
)

gc()

# ============================================================
# 6. Prepare batches
# ============================================================

batch_size <- 500L

batches <- split(
  seq_len(ncol(expr)),
  ceiling(
    seq_len(ncol(expr)) / batch_size
  )
)

cat("\nBatch size:", batch_size, "\n")
cat("Number of batches:", length(batches), "\n")

raw_scores <- matrix(
  NA_real_,
  nrow = length(modules),
  ncol = ncol(expr),
  dimnames = list(
    names(modules),
    cell_ids
  )
)

# ============================================================
# 7. Score all 66 signatures
# ============================================================

cat("\nStarting ssGSEA scoring...\n")

scoring_start <- Sys.time()

for (b in seq_along(batches)) {

  idx <- batches[[b]]

  batch_expr <- expr[
    , idx, drop = FALSE
  ]

  batch_scores <- run_ssgsea(
    batch_expr
  )

  raw_scores[, idx] <- batch_scores

  cat(
    "Batch", b,
    "of", length(batches),
    "| Cells completed:", max(idx),
    "of", ncol(expr),
    "\n"
  )

  rm(batch_expr, batch_scores)

  gc(verbose = FALSE)
}

stopifnot(
  all(is.finite(raw_scores))
)

# ============================================================
# 8. Preserve original global normalization
# ============================================================

cat("\nApplying original normalization...\n")

original_raw <- raw_scores[
  names(original_modules),
  ,
  drop = FALSE
]

original_range <- range(original_raw)

normalization_factor <- diff(
  original_range
)

stopifnot(
  is.finite(normalization_factor),
  normalization_factor > 0
)

# Apply the same original normalization factor
# to both original and modified modules.

normalized_scores <- raw_scores /
  normalization_factor

cat(
  "Original raw minimum:",
  original_range[1],
  "\n"
)

cat(
  "Original raw maximum:",
  original_range[2],
  "\n"
)

cat(
  "Original normalization factor:",
  normalization_factor,
  "\n"
)

scores <- t(normalized_scores)

stopifnot(
  nrow(scores) == 50063,
  ncol(scores) == 66,
  all(is.finite(scores)),
  all(apply(scores, 2, sd) > 0)
)

scoring_time <- as.numeric(
  difftime(
    Sys.time(),
    scoring_start,
    units = "secs"
  )
)

rm(
  original_raw,
  normalized_scores,
  raw_scores,
  expr
)

gc()

cat("ssGSEA scoring completed.\n")

cat(
  "Scoring runtime:",
  scoring_time,
  "seconds\n"
)

# ============================================================
# 9. Load previously saved original ssGSEA scores
# ============================================================

original_scores <- readRDS(
  "results/WuImmune_ssGSEA_scores.rds"
)

stopifnot(
  "cell_id" %in% names(original_scores),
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

# ============================================================
# 10. Verify all 62 original module scores
# ============================================================

tolerance <- 1e-10

verification_rows <- lapply(
  names(original_modules),
  function(m) {

    original_column <- paste0(
      method,
      "__",
      m
    )

    stopifnot(
      original_column %in%
        names(original_scores)
    )

    saved_original <- original_scores[[original_column]][cell_index]

    recalculated_original <- scores[, m]

    stopifnot(
      all(is.finite(saved_original)),
      sd(saved_original) > 0,
      sd(recalculated_original) > 0
    )

    max_difference <- max(
      abs(
        saved_original -
          recalculated_original
      )
    )

    spearman_value <- cor(
      saved_original,
      recalculated_original,
      method = "spearman"
    )

    pearson_value <- cor(
      saved_original,
      recalculated_original,
      method = "pearson"
    )

    passed <- (
      max_difference <= tolerance &&
      abs(spearman_value - 1) <= tolerance &&
      abs(pearson_value - 1) <= tolerance
    )

    data.frame(
      Method = method,
      Module = m,
      Cells = length(saved_original),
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

verification <- do.call(
  rbind,
  verification_rows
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

cat(
  "Original modules verified:",
  nrow(verification),
  "\n"
)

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

cat("\nPlasma cell differentiation verification:\n")

print(
  verification[
    verification$Module == module_name,
    ,
    drop = FALSE
  ],
  row.names = FALSE
)

if (any(verification$Reproducibility != "PASS")) {

  stop(
    "Original ssGSEA verification failed. ",
    "Investigate before continuing."
  )
}

# ============================================================
# 11. Extract five relevant signatures
# ============================================================

selected_names <- c(
  module_name,
  logo_names
)

scores <- scores[
  ,
  selected_names,
  drop = FALSE
]

stopifnot(
  nrow(scores) == 50063,
  ncol(scores) == 5,
  all(is.finite(scores)),
  all(apply(scores, 2, sd) > 0)
)

recalculated_original <- scores[, module_name]

# ============================================================
# 12. Compare original and modified scores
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
# 13. Save numerical results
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
  selected_names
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
# 14. Visualization settings
# ============================================================

plot_data <- comparison

plot_data$Removed_gene <- factor(
  plot_data$Removed_gene,
  levels = rev(comparison$Removed_gene)
)

subtitle_text <- paste(
  "ssGSEA | Plasma cell differentiation",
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
# 15. Correlation plot function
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
# 16. Figure 1: Spearman
# ============================================================

p1 <- correlation_plot(
  "Spearman",
  "Cell ranking stability after gene removal",
  "#326B9D"
)

save_figure(p1, "Spearman")

# ============================================================
# 17. Figure 2: Pearson
# ============================================================

p2 <- correlation_plot(
  "Pearson",
  "Linear score stability after gene removal",
  "#26835B"
)

save_figure(p2, "Pearson")

# ============================================================
# 18. Impact plot function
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
# 19. Figure 3: Ranking disruption
# ============================================================

p3 <- impact_plot(
  "Ranking_disruption",
  "Individual gene influence on cell ranking",
  "Ranking disruption (1 - Spearman)",
  "#D95F02"
)

save_figure(p3, "ranking_disruption")

# ============================================================
# 20. Figure 4: Signed score change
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
# 21. Figure 5: Mean absolute change
# ============================================================

p5 <- impact_plot(
  "Mean_absolute_change",
  "Magnitude of module score change",
  "Mean absolute score difference",
  "#8172B3"
)

save_figure(p5, "absolute_change")

# ============================================================
# 22. Figure 6: RMSE
# ============================================================

p6 <- impact_plot(
  "RMSE",
  "Overall score deviation after gene removal",
  "Root mean squared error (RMSE)",
  "#CB181D"
)

save_figure(p6, "RMSE")

# ============================================================
# 23. Figure 7: Summary heatmap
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
# 24. Verify figure files
# ============================================================

stopifnot(
  length(saved_files) == 14,
  all(file.exists(saved_files)),
  all(file.info(saved_files)$size > 0)
)

# ============================================================
# 25. Save runtime information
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
  Original_signatures = 62,
  LOGO_signatures = 4,
  Total_signatures_scored = 66,
  Relevant_signatures_saved = 5,
  Batch_size = batch_size,
  Number_of_batches = length(batches),
  Alpha = 0.25,
  Batch_validation_difference = batch_difference,
  Signature_context_difference = signature_difference,
  Original_raw_minimum = original_range[1],
  Original_raw_maximum = original_range[2],
  Normalization_factor = normalization_factor,
  Scoring_seconds = scoring_time,
  Total_seconds = total_time,
  Package_version = as.character(
    packageVersion("GSVA")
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
# 26. Save methodological notes
# ============================================================

notes <- c(
  "Method: ssGSEA",
  "Dataset: WuImmune",
  "Module: Plasma_cell_differentiation_module",
  "Branch B: Biological robustness.",
  "Input: log-normalized RNA expression.",
  "Alpha: 0.25.",
  "Batch size: 500.",
  "minSize: 1.",
  "maxSize: Inf.",
  "normalize: FALSE during batch scoring.",
  "Parallel processing: SerialParam.",
  "All 62 original modules retained.",
  "Four LOGO variants appended.",
  "Normalization factor derived from original modules only.",
  "Same normalization factor applied to all 66 signatures.",
  "All 62 original scores verified.",
  "Full expression matrix retained.",
  "Only module membership was modified.",
  "Five relevant score vectors saved.",
  "Heatmap colours normalized within each metric.",
  "Results measure whole-dataset gene removal sensitivity.",
  "Biological cell-type specificity requires separate evaluation."
)

writeLines(
  notes,
  file.path(
    output_dir,
    paste0(prefix, "_methodological_notes.txt")
  )
)

# ============================================================
# 27. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat("Method:", method, "\n")
cat("Module:", module_name, "\n")
cat("Cells:", length(cell_ids), "\n")
cat("Original modules verified: 62\n")
cat("Original score verification: PASS\n")
cat("Batch validation: PASS\n")
cat("Signature context validation: PASS\n")
cat("Total signatures scored: 66\n")
cat("Original module genes: 4\n")
cat("LOGO variants: 4\n")
cat("Relevant score vectors saved: 5\n")
cat("New LOGO scores:", length(cell_ids) * 4, "\n")

cat(
  "Normalization factor:",
  normalization_factor,
  "\n"
)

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

cat("\nScript 34c_07 completed successfully.\n")
