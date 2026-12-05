
# ============================================================
# Script 34b_04: Cytotoxic LOGO using AUCell
# Dataset: WuImmune
# Scoring, verification, comparison and visualization
# ============================================================

library(Seurat)
library(AUCell)
library(BiocParallel)
library(ggplot2)

start_time <- Sys.time()

method <- "AUCell"
original_name <- "Cytotoxic_module"
prefix <- "WuImmune_LOGO_AUCell"

# ============================================================
# 1. Output directories
# ============================================================

output_dir <- "results/LOGO/pilot"

figure_dir <- "figures/Leave_out_genes/Cytotoxic/AUCell"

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
# 2. Load original dataset and module definitions
# ============================================================

wu <- readRDS(
  "data/WuImmune_reclustered.rds"
)

original_modules <- readRDS(
  "data/WuImmune_62_modules_available.rds"
)

pilot_modules <- readRDS(
  "results/LOGO/WuImmune_LOGO_Cytotoxic_pilot.rds"
)

DefaultAssay(wu) <- "RNA"

expr <- SeuratObject::GetAssayData(
  wu,
  assay = "RNA",
  layer = "data"
)

# ============================================================
# 3. Validate inputs
# ============================================================

stopifnot(
  ncol(expr) == 50063,
  nrow(expr) == 29733,
  length(original_modules) == 62,
  length(pilot_modules) == 9,
  !anyDuplicated(names(original_modules)),
  !anyDuplicated(names(pilot_modules)),
  !anyDuplicated(colnames(expr)),
  identical(
    original_modules[[original_name]],
    pilot_modules[[original_name]]
  ),
  length(pilot_modules[[original_name]]) == 8
)

logo_names <- setdiff(
  names(pilot_modules),
  original_name
)

logo_modules <- pilot_modules[logo_names]

stopifnot(
  length(logo_modules) == 8,
  all(lengths(logo_modules) == 7)
)

removed_genes <- vapply(
  logo_names,
  function(module_name) {

    remaining <- logo_modules[[module_name]]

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

# Keep all original modules in their original order.
# Append the eight LOGO variants.

scoring_modules <- c(
  original_modules,
  logo_modules
)

stopifnot(
  length(scoring_modules) == 70,
  !anyDuplicated(names(scoring_modules)),
  all(
    unlist(
      scoring_modules,
      use.names = FALSE
    ) %in% rownames(expr)
  )
)

cat("Input checks: PASS\n")
cat("Cells:", ncol(expr), "\n")
cat("Genes:", nrow(expr), "\n")
cat("Original modules:", length(original_modules), "\n")
cat("LOGO variants:", length(logo_modules), "\n")
cat("Total scoring signatures:", length(scoring_modules), "\n")

# ============================================================
# 4. Original AUCell scoring parameters
# ============================================================

auc_max_rank <- ceiling(
  0.05 * nrow(expr)
)

batch_size <- 500

cell_ids <- colnames(expr)

n_cells <- length(cell_ids)

n_batches <- ceiling(
  n_cells / batch_size
)

cat("AUC maximum rank:", auc_max_rank, "\n")
cat("Batch size:", batch_size, "\n")
cat("Number of batches:", n_batches, "\n")

# ============================================================
# 5. Prepare score matrix
# ============================================================

all_scores <- matrix(
  NA_real_,
  nrow = n_cells,
  ncol = length(scoring_modules),
  dimnames = list(
    cell_ids,
    names(scoring_modules)
  )
)

ranking_seconds <- 0
auc_seconds <- 0

gc()

scoring_start <- Sys.time()

# Preserve original random seed.
# Do not reset the seed inside each batch.

set.seed(123)

# ============================================================
# 6. AUCell scoring in batches
# ============================================================

for (batch in seq_len(n_batches)) {

  first <- (batch - 1) * batch_size + 1

  last <- min(
    batch * batch_size,
    n_cells
  )

  idx <- first:last

  cat(
    "Batch", batch, "of", n_batches,
    "- cells", first, "to", last, "\n"
  )

  batch_expr <- expr[
    , idx,
    drop = FALSE
  ]

  # A. Build gene rankings

  rank_start <- Sys.time()

  rankings <- AUCell::AUCell_buildRankings(
    batch_expr,
    plotStats = FALSE,
    BPPARAM = BiocParallel::SerialParam(),
    verbose = FALSE
  )

  ranking_seconds <- ranking_seconds +
    as.numeric(
      difftime(
        Sys.time(),
        rank_start,
        units = "secs"
      )
    )

  # B. Calculate AUC scores

  auc_start <- Sys.time()

  auc_result <- AUCell::AUCell_calcAUC(
    geneSets = scoring_modules,
    rankings = rankings,
    aucMaxRank = auc_max_rank,
    normAUC = TRUE,
    nCores = 1,
    verbose = FALSE
  )

  auc_seconds <- auc_seconds +
    as.numeric(
      difftime(
        Sys.time(),
        auc_start,
        units = "secs"
      )
    )

  auc_values <- AUCell::getAUC(
    auc_result
  )

  stopifnot(
    all(
      names(scoring_modules) %in%
        rownames(auc_values)
    ),
    all(
      cell_ids[idx] %in%
        colnames(auc_values)
    )
  )

  all_scores[idx, ] <- t(
    auc_values[
      names(scoring_modules),
      cell_ids[idx],
      drop = FALSE
    ]
  )

  rm(
    batch_expr,
    rankings,
    auc_result,
    auc_values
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
  nrow(all_scores) == 50063,
  ncol(all_scores) == 70,
  all(is.finite(all_scores))
)

cat("\nAUCell scoring completed.\n")

# ============================================================
# 7. Verify all 62 original module scores
# ============================================================

saved_scores <- readRDS(
  "results/WuImmune_AUCell_scores.rds"
)

original_columns <- paste0(
  method,
  "__",
  names(original_modules)
)

stopifnot(
  "cell_id" %in% names(saved_scores),
  all(original_columns %in% names(saved_scores)),
  !anyDuplicated(saved_scores$cell_id),
  nrow(saved_scores) == nrow(all_scores),
  setequal(
    saved_scores$cell_id,
    rownames(all_scores)
  )
)

cell_index <- match(
  rownames(all_scores),
  saved_scores$cell_id
)

stopifnot(!anyNA(cell_index))

tolerance <- 1e-10

verification_rows <- lapply(
  names(original_modules),
  function(module_name) {

    column_name <- paste0(
      method,
      "__",
      module_name
    )

    old <- saved_scores[[column_name]][cell_index]

    new <- all_scores[, module_name]

    stopifnot(
      all(is.finite(old)),
      all(is.finite(new))
    )

    max_difference <- max(
      abs(old - new)
    )

    data.frame(
      Method = method,
      Module = module_name,
      Cells = length(old),
      Maximum_absolute_difference = max_difference,
      Spearman = cor(
        old,
        new,
        method = "spearman"
      ),
      Pearson = cor(
        old,
        new,
        method = "pearson"
      ),
      Tolerance = tolerance,
      Reproducibility = ifelse(
        max_difference <= tolerance,
        "PASS",
        "FAIL"
      ),
      stringsAsFactors = FALSE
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
  nrow(verification), "\n"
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

cat("\nCytotoxic verification:\n")

print(
  verification[
    verification$Module == original_name,
  ],
  row.names = FALSE
)

if (any(verification$Reproducibility != "PASS")) {

  stop(
    "Original AUCell score verification failed. ",
    "Investigate random ranking and package settings ",
    "before interpreting LOGO results."
  )
}

# ============================================================
# 8. Extract Cytotoxic pilot scores
# ============================================================

pilot_names <- c(
  original_name,
  logo_names
)

scores <- all_scores[
  , pilot_names,
  drop = FALSE
]

stopifnot(
  nrow(scores) == 50063,
  ncol(scores) == 9,
  all(is.finite(scores))
)

original_score <- scores[, original_name]

stopifnot(
  all(apply(scores, 2, sd) > 0)
)

# ============================================================
# 9. Quantitative LOGO comparison
# ============================================================

comparison_rows <- lapply(
  logo_names,
  function(module_name) {

    modified <- scores[, module_name]

    difference <- modified - original_score

    data.frame(
      Method = method,
      Original_module = original_name,
      LOGO_module = module_name,
      Removed_gene = unname(
        removed_genes[module_name]
      ),
      Spearman = cor(
        original_score,
        modified,
        method = "spearman"
      ),
      Pearson = cor(
        original_score,
        modified,
        method = "pearson"
      ),
      Mean_signed_change = mean(difference),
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

# ============================================================
# 10. Save numerical results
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

cat("\n===== LOGO COMPARISON =====\n")

print(
  comparison[, c("Removed_gene", metrics)],
  row.names = FALSE
)

# ============================================================
# 11. Prepare visualization data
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
  "AUCell | Cytotoxic module |",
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

# Save every figure as PNG and PDF.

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
# 12. Figures 1 and 2: Correlation plots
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

p1 <- correlation_plot(
  "Spearman",
  "Cell ranking stability after gene removal",
  "#326B9D"
)

save_figure(
  p1,
  "Spearman"
)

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
# 13. Function for gene influence bar plots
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
# 14. Figure 3: Ranking disruption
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
# 15. Figure 4: Signed score change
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
# 16. Figure 5: Mean absolute change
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
# 17. Figure 6: RMSE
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
# 18. Figure 7: Combined comparison heatmap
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
# 19. Verify generated figures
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
# 20. Runtime and methodological notes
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
  Original_signatures_scored = 62,
  LOGO_signatures = 8,
  Total_signatures_scored = 70,
  Pilot_signatures_saved = 9,
  Batch_size = batch_size,
  Batches = n_batches,
  AUC_max_rank = auc_max_rank,
  Ranking_seconds = ranking_seconds,
  AUC_seconds = auc_seconds,
  Scoring_seconds = scoring_time,
  Total_seconds = total_time,
  Package_version = as.character(
    packageVersion("AUCell")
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

notes <- c(
  "Method: AUCell",
  "Dataset: WuImmune",
  "Assay: RNA",
  "Normalized expression data used.",
  "Random seed: 123",
  "Batch size: 500",
  "Number of cores: 1",
  "AUC maximum rank: top 5 percent of genes.",
  "Normalized AUC: TRUE",
  "Original Script 13 parameters retained.",
  "All original 62 modules retained in original order.",
  "Eight Cytotoxic LOGO variants appended.",
  "All original module scores verified.",
  "Only Cytotoxic pilot scores saved.",
  "Full expression matrix retained.",
  "Only module membership was modified.",
  paste(
    "AUCell may randomly resolve tied gene ranks.",
    "Original seed and batch structure were retained."
  ),
  paste(
    "Original and modified signatures were scored",
    "using the same rankings within each batch."
  ),
  paste(
    "Removing a gene changes both signature",
    "composition and size-dependent AUC normalization."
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
# 21. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")
cat("Method:", method, "\n")
cat("Module: Cytotoxic\n")
cat("Cells:", nrow(output), "\n")
cat("Original modules verified: 62\n")
cat("Original score verification: PASS\n")
cat("LOGO variants: 8\n")
cat("Pilot score vectors saved: 9\n")
cat("New LOGO scores:", nrow(output) * 8, "\n")
cat("Figures generated: 7\n")
cat("PNG files: 7\n")
cat("PDF files: 7\n")
cat("Figure verification: PASS\n")
cat("Ranking runtime:", ranking_seconds, "seconds\n")
cat("AUC runtime:", auc_seconds, "seconds\n")
cat("Scoring runtime:", scoring_time, "seconds\n")
cat("Total runtime:", total_time, "seconds\n")
cat("Original score files unchanged.\n")
cat("Results directory:", output_dir, "\n")
cat("Figures directory:", figure_dir, "\n")

cat("\nScript 34b_04 completed successfully.\n")
