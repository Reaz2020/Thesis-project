
# ============================================================
# Script 34b_07: Cytotoxic LOGO using ssGSEA
# Original scoring settings preserved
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
original_name <- "Cytotoxic_module"
prefix <- "WuImmune_LOGO_ssGSEA"

output_dir <- "results/LOGO/pilot"

figure_dir <-
  "figures/Leave_out_genes/Cytotoxic/ssGSEA"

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
# 1. Load dataset and modules
# ============================================================

obj <- readRDS(
  "data/WuImmune_reclustered.rds"
)

expr <- GetAssayData(
  obj,
  assay = "RNA",
  layer = "data"
)

original_modules <- readRDS(
  "data/WuImmune_62_modules_available.rds"
)

pilot_modules <- readRDS(
  "results/LOGO/WuImmune_LOGO_Cytotoxic_pilot.rds"
)

rm(obj)
gc()

# ============================================================
# 2. Validate inputs
# ============================================================

stopifnot(
  ncol(expr) == 50063,
  nrow(expr) == 29733,
  length(original_modules) == 62,
  length(pilot_modules) == 9,
  !anyDuplicated(colnames(expr)),
  !anyDuplicated(rownames(expr)),
  !anyDuplicated(names(original_modules)),
  !anyDuplicated(names(pilot_modules)),
  original_name %in% names(pilot_modules),
  identical(
    original_modules[[original_name]],
    pilot_modules[[original_name]]
  ),
  length(original_modules[[original_name]]) == 8
)

logo_names <- setdiff(
  names(pilot_modules),
  original_name
)

stopifnot(
  length(logo_names) == 8,
  all(lengths(pilot_modules[logo_names]) == 7)
)

removed_genes <- vapply(
  logo_names,
  function(module_name) {

    remaining <- pilot_modules[[module_name]]

    removed <- setdiff(
      original_modules[[original_name]],
      remaining
    )

    stopifnot(
      length(removed) == 1,
      !anyDuplicated(remaining),
      all(
        remaining %in%
          original_modules[[original_name]]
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
    original_modules[[original_name]]
  )
)

# ============================================================
# 3. Combine original and modified modules
# ============================================================

modules <- c(
  original_modules,
  pilot_modules[logo_names]
)

stopifnot(
  length(modules) == 70,
  !anyDuplicated(names(modules)),
  all(
    unlist(
      modules,
      use.names = FALSE
    ) %in% rownames(expr)
  )
)

modules <- lapply(
  modules,
  function(g) intersect(g, rownames(expr))
)

stopifnot(all(lengths(modules) > 0))

cell_ids <- colnames(expr)

cat("Input checks: PASS\n")
cat("Cells:", ncol(expr), "\n")
cat("Genes:", nrow(expr), "\n")
cat("Original modules: 62\n")
cat("LOGO variants: 8\n")
cat("Total scoring signatures: 70\n")
cat("GSVA version:",
    as.character(packageVersion("GSVA")), "\n")

# ============================================================
# 4. Define unnormalized ssGSEA scoring
# Original Script 26 settings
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

test_expr <- expr[, test_idx, drop = FALSE]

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
      test_full[names(original_modules), , drop = FALSE]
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
      test_full[names(original_modules), , drop = FALSE],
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
# 7. Score all 70 signatures
# ============================================================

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

# Apply the SAME original normalization factor
# to all original and LOGO signatures.

normalized_scores <- raw_scores /
  normalization_factor

cat("Original raw minimum:",
    original_range[1], "\n")

cat("Original raw maximum:",
    original_range[2], "\n")

cat("Original normalization factor:",
    normalization_factor, "\n")

cat("Range across all 70 raw signatures:",
    range(raw_scores), "\n")

scores <- t(normalized_scores)

stopifnot(
  nrow(scores) == 50063,
  ncol(scores) == 70,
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

rm(original_raw, normalized_scores, raw_scores)

gc()

# ============================================================
# 9. Verify all 62 original module scores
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

tolerance <- 1e-10

verification_rows <- lapply(
  names(original_modules),
  function(module_name) {

    original_column <- paste0(
      method,
      "__",
      module_name
    )

    stopifnot(
      original_column %in%
        names(original_scores)
    )

    saved_original <-
      original_scores[[original_column]][cell_index]

    recalculated_original <-
      scores[, module_name]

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

    data.frame(
      Method = method,
      Module = module_name,
      Cells = length(saved_original),
      Maximum_absolute_difference = max_difference,
      Spearman = cor(
        saved_original,
        recalculated_original,
        method = "spearman"
      ),
      Pearson = cor(
        saved_original,
        recalculated_original,
        method = "pearson"
      ),
      Tolerance = tolerance,
      Reproducibility = ifelse(
        max_difference <= tolerance,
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

cat("Original modules verified:",
    nrow(verification), "\n")

cat("Modules passing:",
    sum(verification$Reproducibility == "PASS"), "\n")

cat("Modules failing:",
    sum(verification$Reproducibility == "FAIL"), "\n")

cat("\nCytotoxic verification:\n")

print(
  verification[
    verification$Module == original_name,
  ],
  row.names = FALSE
)

if (
  any(verification$Reproducibility != "PASS")
) {
  stop(
    "Original ssGSEA verification failed. ",
    "Investigate before continuing."
  )
}

# ============================================================
# 10. Extract nine Cytotoxic signatures
# ============================================================

scores <- scores[
  ,
  c(original_name, logo_names),
  drop = FALSE
]

recalculated_original <-
  scores[, original_name]

stopifnot(ncol(scores) == 9)

# ============================================================
# 11. Compare original and LOGO scores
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
# 12. Save numerical results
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
# 13. Prepare visualization data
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
  "ssGSEA | Cytotoxic module |",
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
# 14. Figure saving function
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

  cat("Saved figure:", filename, "\n")
}

# ============================================================
# 15. Correlation visualization function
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
# 18. Gene influence visualization function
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
# 19. Figure 3: Ranking disruption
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
# 20. Figure 4: Signed score change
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
  "signed_change"
)

# ============================================================
# 21. Figure 5: Mean absolute change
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
# 22. Figure 6: RMSE
# ============================================================

p6 <- impact_plot(
  "RMSE",
  "Overall score deviation after gene removal",
  "Root mean squared error (RMSE)",
  "#D49A45",
  "RMSE gives greater weight to larger score differences."
)

save_figure(p6, "RMSE")

# ============================================================
# 23. Figure 7: Combined comparison heatmap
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
# 24. Verify all figure files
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
# 25. Save runtime and normalization information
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
  Original_signatures = 62,
  LOGO_signatures = 8,
  Total_signatures_scored = 70,
  Pilot_signatures_saved = 9,
  Batch_size = batch_size,
  Number_of_batches = length(batches),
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
  "Assay: RNA",
  "Input: log-normalized expression.",
  "Alpha: 0.25.",
  "minSize: 1.",
  "maxSize: Inf.",
  "normalize: FALSE during batch scoring.",
  "Parallel processing: SerialParam.",
  "Batch size: 500.",
  "Batch validation seed: 42.",
  "Original Script 26 scoring settings retained.",
  "Full expression matrix retained.",
  "All 62 original signatures retained.",
  "Eight Cytotoxic LOGO variants appended.",
  paste(
    "Normalization factor calculated from",
    "the 62 original signatures only."
  ),
  paste(
    "The same normalization factor was applied",
    "to all original and modified signatures."
  ),
  paste(
    "Normalization factor:",
    format(normalization_factor, digits = 17)
  ),
  "All 62 original score vectors verified.",
  "Only module membership was modified.",
  "Nine Cytotoxic pilot score vectors saved.",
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
# 27. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")
cat("Method:", method, "\n")
cat("Module: Cytotoxic\n")
cat("Cells:", nrow(output), "\n")
cat("Original modules verified: 62\n")
cat("Original score verification: PASS\n")
cat("Batch validation: PASS\n")
cat("Signature context validation: PASS\n")
cat("Normalization factor:",
    normalization_factor, "\n")
cat("LOGO variants: 8\n")
cat("Pilot score vectors saved: 9\n")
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

cat("\nScript 34b_07 completed successfully.\n")
