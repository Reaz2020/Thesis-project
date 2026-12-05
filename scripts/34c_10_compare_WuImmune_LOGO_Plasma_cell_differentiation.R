# ============================================================
# Script 34c_10: Compare Plasma LOGO across nine methods
# Branch B: Biological robustness
# Dataset: WuImmune
# No module score recalculation
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

start_time <- Sys.time()

# ============================================================
# 1. Define paths, methods and genes
# ============================================================

input_dir <- "results/LOGO/Plasma_cell_differentiation"

output_dir <- "results/LOGO/Plasma_cell_differentiation_comparison"

figure_dir <- file.path(
  "figures",
  "Leave_out_genes",
  "Plasma_cell_differentiation",
  "Combined_9_methods"
)

prefix <- "WuImmune_Plasma_cell_differentiation_LOGO"

module_name <- "Plasma_cell_differentiation_module"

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

methods <- c(
  "MeanExpr",
  "AddModuleScore",
  "UCell",
  "AUCell",
  "singscore",
  "VISION",
  "ssGSEA",
  "JASMINE",
  "GSVA"
)

genes <- c(
  "XBP1",
  "PRDM1",
  "MZB1",
  "JCHAIN"
)

metrics <- c(
  "Spearman",
  "Pearson",
  "Mean_signed_change",
  "Mean_absolute_change",
  "RMSE"
)

cat("\n===== COMBINED LOGO ANALYSIS =====\n")

cat("Module:", module_name, "\n")
cat("Methods:", length(methods), "\n")
cat("Genes:", length(genes), "\n")
cat("Expected experiments: 36\n")

# ============================================================
# 2. Load and validate all nine comparison files
# ============================================================

all_results <- lapply(
  methods,
  function(method) {

    path <- file.path(
      input_dir,
      paste0(
        "WuImmune_LOGO_Plasma_",
        method,
        "_comparison.csv"
      )
    )

    if (!file.exists(path)) {
      stop("Missing comparison file: ", path)
    }

    d <- read.csv(
      path,
      stringsAsFactors = FALSE
    )

    required_columns <- c(
      "Removed_gene",
      metrics
    )

    stopifnot(
      all(required_columns %in% names(d)),
      nrow(d) == 4,
      !anyDuplicated(d$Removed_gene),
      setequal(d$Removed_gene, genes),
      all(
        vapply(
          d[, metrics, drop = FALSE],
          is.numeric,
          logical(1)
        )
      ),
      all(
        is.finite(
          as.matrix(d[, metrics])
        )
      ),
      all(abs(d$Spearman) <= 1 + 1e-10),
      all(abs(d$Pearson) <= 1 + 1e-10),
      all(d$RMSE >= 0),
      all(d$Mean_absolute_change >= 0)
    )

    if ("Method" %in% names(d)) {
      stopifnot(all(d$Method == method))
    }

    if ("Module" %in% names(d)) {
      stopifnot(all(d$Module == module_name))
    }

    # Keep common columns to maintain compatibility
    # with individual scoring scripts.

    d <- d[, required_columns]

    d$Method <- method

    d$Module <- module_name

    cat(
      "Loaded:", method,
      "| LOGO variants:", nrow(d),
      "| PASS\n"
    )

    d
  }
)

combined <- do.call(
  rbind,
  all_results
)

rownames(combined) <- NULL

stopifnot(
  nrow(combined) == 36,
  length(unique(combined$Method)) == 9,
  length(unique(combined$Removed_gene)) == 4,
  !anyDuplicated(
    combined[, c("Method", "Removed_gene")]
  )
)

experiment_counts <- table(
  combined$Method,
  combined$Removed_gene
)

stopifnot(
  all(experiment_counts == 1)
)

cat("\nCombined input validation: PASS\n")
cat("Methods:", length(methods), "\n")
cat("Genes:", length(genes), "\n")
cat("Experiments:", nrow(combined), "\n")

print(experiment_counts)

# ============================================================
# 3. Calculate ranking disruption
# ============================================================

combined$Ranking_disruption <-
  1 - combined$Spearman

combined$Linear_disruption <-
  1 - combined$Pearson

# Rank 1 = most influential removed gene
# within each scoring method.

combined$Gene_influence_rank <- ave(
  combined$Ranking_disruption,
  combined$Method,
  FUN = function(x) {
    rank(
      -x,
      ties.method = "average"
    )
  }
)

write.csv(
  combined,
  file.path(
    output_dir,
    paste0(
      prefix,
      "_all9_comparison.csv"
    )
  ),
  row.names = FALSE
)

# ============================================================
# 4. Summarize gene influence across methods
# ============================================================

gene_summary <- do.call(
  rbind,
  lapply(
    genes,
    function(gene) {

      d <- combined[
        combined$Removed_gene == gene,
        ,
        drop = FALSE
      ]

      data.frame(
        Gene = gene,

        Number_of_methods = nrow(d),

        Mean_Spearman = mean(d$Spearman),

        SD_Spearman = sd(d$Spearman),

        Minimum_Spearman = min(d$Spearman),

        Maximum_Spearman = max(d$Spearman),

        Mean_Pearson = mean(d$Pearson),

        SD_Pearson = sd(d$Pearson),

        Mean_ranking_disruption = mean(
          d$Ranking_disruption
        ),

        SD_ranking_disruption = sd(
          d$Ranking_disruption
        ),

        Mean_influence_rank = mean(
          d$Gene_influence_rank
        ),

        Times_most_influential = sum(
          d$Ranking_disruption ==
            ave(
              combined$Ranking_disruption,
              combined$Method,
              FUN = max
            )[combined$Removed_gene == gene]
        ),

        Times_least_influential = sum(
          d$Ranking_disruption ==
            ave(
              combined$Ranking_disruption,
              combined$Method,
              FUN = min
            )[combined$Removed_gene == gene]
        )
      )
    }
  )
)

gene_summary <- gene_summary[
  order(
    -gene_summary$Mean_ranking_disruption
  ),
  ,
  drop = FALSE
]

gene_summary$Overall_gene_influence_rank <- rank(
  -gene_summary$Mean_ranking_disruption,
  ties.method = "average"
)

rownames(gene_summary) <- NULL

write.csv(
  gene_summary,
  file.path(
    output_dir,
    paste0(
      prefix,
      "_gene_summary.csv"
    )
  ),
  row.names = FALSE
)

cat("\n===== OVERALL GENE INFLUENCE =====\n")

print(
  gene_summary[, c(
    "Gene",
    "Mean_Spearman",
    "SD_Spearman",
    "Mean_ranking_disruption",
    "Times_most_influential",
    "Overall_gene_influence_rank"
  )],
  row.names = FALSE
)

# ============================================================
# 5. Summarize scoring method robustness
# ============================================================

method_summary <- do.call(
  rbind,
  lapply(
    methods,
    function(method) {

      d <- combined[
        combined$Method == method,
        ,
        drop = FALSE
      ]

      data.frame(
        Method = method,

        Number_of_LOGO_variants = nrow(d),

        Mean_Spearman = mean(d$Spearman),

        SD_Spearman = sd(d$Spearman),

        Minimum_Spearman = min(d$Spearman),

        Maximum_Spearman = max(d$Spearman),

        Mean_Pearson = mean(d$Pearson),

        Mean_ranking_disruption = mean(
          d$Ranking_disruption
        ),

        SD_ranking_disruption = sd(
          d$Ranking_disruption
        ),

        Maximum_ranking_disruption = max(
          d$Ranking_disruption
        ),

        Most_influential_gene = paste(
          d$Removed_gene[
            d$Ranking_disruption ==
              max(d$Ranking_disruption)
          ],
          collapse = "; "
        ),

        Least_influential_gene = paste(
          d$Removed_gene[
            d$Ranking_disruption ==
              min(d$Ranking_disruption)
          ],
          collapse = "; "
        )
      )
    }
  )
)

method_summary <- method_summary[
  order(-method_summary$Mean_Spearman),
  ,
  drop = FALSE
]

# Preliminary Plasma-specific ranking.
# Rank 1 = highest average ranking stability.

method_summary$Preliminary_robustness_rank <- rank(
  -method_summary$Mean_Spearman,
  ties.method = "average"
)

rownames(method_summary) <- NULL

write.csv(
  method_summary,
  file.path(
    output_dir,
    paste0(
      prefix,
      "_method_robustness.csv"
    )
  ),
  row.names = FALSE
)

cat("\n===== PRELIMINARY METHOD ROBUSTNESS =====\n")

print(
  method_summary[, c(
    "Method",
    "Mean_Spearman",
    "SD_Spearman",
    "Mean_ranking_disruption",
    "Most_influential_gene",
    "Preliminary_robustness_rank"
  )],
  row.names = FALSE
)

# ============================================================
# 6. Compare gene influence rankings between methods
# ============================================================

influence_matrix <- matrix(
  NA_real_,
  nrow = length(genes),
  ncol = length(methods),
  dimnames = list(
    genes,
    methods
  )
)

for (method in methods) {

  d <- combined[
    combined$Method == method,
    ,
    drop = FALSE
  ]

  influence_matrix[, method] <-
    d$Ranking_disruption[
      match(
        genes,
        d$Removed_gene
      )
    ]
}

stopifnot(
  all(is.finite(influence_matrix)),
  all(apply(influence_matrix, 2, sd) > 0)
)

influence_agreement <- cor(
  influence_matrix,
  method = "spearman"
)

write.csv(
  influence_matrix,
  file.path(
    output_dir,
    paste0(
      prefix,
      "_gene_influence_matrix.csv"
    )
  )
)

write.csv(
  influence_agreement,
  file.path(
    output_dir,
    paste0(
      prefix,
      "_influence_agreement.csv"
    )
  )
)

cat("\n===== GENE INFLUENCE AGREEMENT =====\n")

print(
  round(
    influence_agreement,
    3
  )
)

# ============================================================
# 7. Visualization settings
# ============================================================

plot_data <- combined

plot_data$Removed_gene <- factor(
  plot_data$Removed_gene,
  levels = rev(gene_summary$Gene)
)

plot_data$Method <- factor(
  plot_data$Method,
  levels = methods
)

subtitle_text <- paste(
  "Plasma cell differentiation | 9 scoring methods |",
  "4 gene removals | 50,063 cells"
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
    axis.title = element_text(
      face = "bold"
    ),
    panel.grid.minor = element_blank(),
    plot.caption = element_text(
      size = 10
    ),
    plot.margin = margin(
      15, 20, 15, 15
    )
  )

saved_files <- character()

# ============================================================
# Function to save both PNG and PDF figures
# ============================================================

save_figure <- function(
    plot,
    suffix,
    width = 12,
    height = 7
) {

  filename <- paste0(
    prefix,
    "_",
    suffix
  )

  png_path <- file.path(
    figure_dir,
    paste0(filename, ".png")
  )

  pdf_path <- file.path(
    figure_dir,
    paste0(filename, ".pdf")
  )

  ggsave(
    filename = png_path,
    plot = plot,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    filename = pdf_path,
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

  cat(
    "Saved figure:",
    filename,
    "\n"
  )
}

# ============================================================
# 8. Heatmap function
# ============================================================

make_heatmap <- function(
    metric,
    title,
    legend_title,
    low_colour,
    high_colour,
    caption_text,
    digits = 4,
    fixed_limits = NULL
) {

  d <- plot_data

  d$Value <- d[[metric]]

  midpoint <- mean(
    range(d$Value)
  )

  ggplot(
    d,
    aes(
      x = Method,
      y = Removed_gene,
      fill = Value
    )
  ) +
    geom_tile(
      colour = "white",
      linewidth = 0.8
    ) +
    geom_text(
      aes(
        label = sprintf(
          paste0("%.", digits, "f"),
          Value
        ),
        colour = Value > midpoint
      ),
      size = 3.6
    ) +
    scale_colour_manual(
      values = c(
        "TRUE" = "white",
        "FALSE" = "black"
      ),
      guide = "none"
    ) +
    scale_fill_gradient(
      low = low_colour,
      high = high_colour,
      limits = fixed_limits,
      name = legend_title
    ) +
    labs(
      title = title,
      subtitle = subtitle_text,
      x = "Scoring method",
      y = "Removed gene",
      caption = caption_text
    ) +
    thesis_theme +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(
        angle = 40,
        hjust = 1
      )
    )
}

# ============================================================
# 9. Figure 1: Spearman heatmap
# ============================================================

p1 <- make_heatmap(
  "Spearman",
  "Cell ranking stability across scoring methods",
  "Spearman",
  "#F7FBFF",
  "#08519C",
  "Higher correlation indicates greater ranking stability."
)

save_figure(
  p1,
  "Spearman_heatmap"
)

# ============================================================
# 10. Figure 2: Pearson heatmap
# ============================================================

p2 <- make_heatmap(
  "Pearson",
  "Linear score stability across scoring methods",
  "Pearson",
  "#F7FCF5",
  "#006D2C",
  "Higher correlation indicates greater linear similarity."
)

save_figure(
  p2,
  "Pearson_heatmap"
)

# ============================================================
# 11. Figure 3: Ranking disruption heatmap
# ============================================================

p3 <- make_heatmap(
  "Ranking_disruption",
  "Individual gene influence across scoring methods",
  "1 - Spearman",
  "#FFF5F0",
  "#A50F15",
  "Higher values indicate greater disruption after gene removal.",
  fixed_limits = c(
    0,
    max(plot_data$Ranking_disruption)
  )
)

save_figure(
  p3,
  "ranking_disruption_heatmap"
)

# ============================================================
# 12. Figure 4: Overall gene influence
# ============================================================

p4 <- ggplot(
  gene_summary,
  aes(
    x = Mean_ranking_disruption,
    y = reorder(
      Gene,
      Mean_ranking_disruption
    )
  )
) +
  geom_col(
    fill = "#326B9D",
    width = 0.65
  ) +
  geom_errorbar(
    aes(
      xmin = Mean_ranking_disruption -
        SD_ranking_disruption,

      xmax = Mean_ranking_disruption +
        SD_ranking_disruption
    ),
    orientation = "y",
    width = 0.2
  ) +
  labs(
    title = "Overall influence of individual Plasma genes",
    subtitle = subtitle_text,
    x = "Mean ranking disruption",
    y = "Removed gene",
    caption = paste(
      "Mean across nine methods.",
      "Error bars represent +/- 1 SD."
    )
  ) +
  thesis_theme

save_figure(
  p4,
  "overall_gene_influence"
)

# ============================================================
# 13. Figure 5: Method robustness ranking
# ============================================================

p5 <- ggplot(
  method_summary,
  aes(
    x = Mean_ranking_disruption,
    y = reorder(
      Method,
      -Mean_ranking_disruption
    )
  )
) +
  geom_col(
    fill = "#26835B",
    width = 0.65
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.4f",
        Mean_ranking_disruption
      )
    ),
    hjust = -0.15,
    size = 4
  ) +
  scale_x_continuous(
    expand = expansion(
      mult = c(0, 0.2)
    )
  ) +
  labs(
    title = "Preliminary scoring method robustness",
    subtitle = "Plasma cell differentiation module only",
    x = "Mean ranking disruption across four gene removals",
    y = "Scoring method",
    caption = paste(
      "Lower values indicate greater ranking stability.",
      "This is not the final Branch B ranking."
    )
  ) +
  thesis_theme

save_figure(
  p5,
  "preliminary_method_robustness"
)

# ============================================================
# 14. Figure 6: Gene influence rank heatmap
# ============================================================

p6 <- make_heatmap(
  "Gene_influence_rank",
  "Gene influence rankings across nine methods",
  "Gene rank",
  "#08519C",
  "#F7FBFF",
  "Rank 1 = most influential; rank 4 = least influential.",
  digits = 1,
  fixed_limits = c(1, 4)
)

# White labels on dark tiles.
# Black labels on light tiles.

p6$layers[[2]] <- geom_text(
  aes(
    label = sprintf("%.1f", Value),
    colour = Value <= 2.5
  ),
  size = 4
)

save_figure(
  p6,
  "gene_influence_rank_heatmap"
)

# ============================================================
# 15. Figure 7: Method sensitivity boxplot
# ============================================================

p7 <- ggplot(
  plot_data,
  aes(
    x = reorder(
      Method,
      Ranking_disruption,
      FUN = mean
    ),
    y = Ranking_disruption
  )
) +
  geom_boxplot(
    fill = "#B8D8CB",
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.12,
    height = 0,
    size = 2.7,
    colour = "#245D49",
    alpha = 0.8
  ) +
  coord_flip() +
  labs(
    title = "Sensitivity of scoring methods to gene removal",
    subtitle = subtitle_text,
    x = "Scoring method",
    y = "Ranking disruption (1 - Spearman)",
    caption = "Each dot represents one removed gene."
  ) +
  thesis_theme

save_figure(
  p7,
  "method_sensitivity_boxplot"
)

# ============================================================
# 16. Figure 8: Gene sensitivity boxplot
# ============================================================

p8 <- ggplot(
  plot_data,
  aes(
    x = Removed_gene,
    y = Ranking_disruption
  )
) +
  geom_boxplot(
    fill = "#B8CFE5",
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.12,
    height = 0,
    size = 2.7,
    colour = "#24578A",
    alpha = 0.8
  ) +
  coord_flip() +
  labs(
    title = "Consistency of individual gene influence",
    subtitle = subtitle_text,
    x = "Removed gene",
    y = "Ranking disruption (1 - Spearman)",
    caption = "Each dot represents one scoring method."
  ) +
  thesis_theme

save_figure(
  p8,
  "gene_sensitivity_boxplot"
)

# ============================================================
# 17. Figure 9: Agreement in gene influence rankings
# ============================================================

agreement_data <- as.data.frame(
  as.table(influence_agreement)
)

names(agreement_data) <- c(
  "Method_1",
  "Method_2",
  "Correlation"
)

p9 <- ggplot(
  agreement_data,
  aes(
    x = Method_1,
    y = Method_2,
    fill = Correlation
  )
) +
  geom_tile(
    colour = "white",
    linewidth = 0.8
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.2f",
        Correlation
      ),
      colour = abs(Correlation) > 0.65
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
  scale_fill_gradient2(
    low = "#B2182B",
    mid = "white",
    high = "#2166AC",
    midpoint = 0,
    limits = c(-1, 1),
    name = "Spearman"
  ) +
  labs(
    title = "Agreement between gene influence rankings",
    subtitle = "Spearman correlation across four removed genes",
    x = "Scoring method",
    y = "Scoring method",
    caption = paste(
      "Correlations compare gene influence patterns,",
      "not individual cell scores."
    )
  ) +
  thesis_theme +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 40,
      hjust = 1
    )
  )

save_figure(
  p9,
  "gene_influence_agreement_heatmap",
  width = 12,
  height = 9
)

# ============================================================
# 18. Verify all saved figures
# ============================================================

stopifnot(
  length(saved_files) == 18,
  all(file.exists(saved_files)),
  all(file.info(saved_files)$size > 0)
)

cat("\nFigure verification: PASS\n")

# ============================================================
# 19. Save methodological notes
# ============================================================

notes <- c(

  "Branch B: Biological robustness.",

  "Dataset: WuImmune.",

  "Module: Plasma_cell_differentiation.",

  "Nine scoring methods.",

  "Four leave-one-gene-out variants per method.",

  "36 gene removal experiments.",

  "No module scores recalculated.",

  "Primary metric: Spearman correlation.",

  "Ranking disruption = 1 - Spearman.",

  paste(
    "Gene influence is ranked from highest",
    "to lowest ranking disruption."
  ),

  paste(
    "Method robustness is ranked from lowest",
    "to highest mean ranking disruption."
  ),

  paste(
    "The method ranking is preliminary",
    "and specific to the Plasma cell differentiation module."
  ),

  paste(
    "Raw RMSE and absolute score changes",
    "are not averaged across methods",
    "because score scales differ."
  ),

  paste(
    "Standard deviations are descriptive",
    "and are not confidence intervals."
  ),

  paste(
    "Gene influence agreement compares",
    "four gene-removal effects between methods."
  ),

  paste(
    "High robustness does not necessarily",
    "indicate biological correctness."
  ),

  paste(
    "Biological cell-type specificity must",
    "be evaluated before module refinement."
  ),

  paste(
    "Original score verification was performed",
    "in the preceding scoring scripts."
  )
)

writeLines(
  notes,
  file.path(
    output_dir,
    paste0(
      prefix,
      "_analysis_notes.txt"
    )
  )
)

# ============================================================
# 20. Final summary
# ============================================================

runtime <- as.numeric(
  difftime(
    Sys.time(),
    start_time,
    units = "secs"
  )
)

cat("\n===== FINAL SUMMARY =====\n")

cat("Branch: Biological robustness\n")

cat("Module:", module_name, "\n")

cat(
  "Scoring methods:",
  length(methods),
  "\n"
)

cat(
  "Removed genes:",
  length(genes),
  "\n"
)

cat(
  "Experiments:",
  nrow(combined),
  "\n"
)

cat(
  "Most influential gene(s):",
  paste(
    gene_summary$Gene[
      gene_summary$Overall_gene_influence_rank ==
        min(gene_summary$Overall_gene_influence_rank)
    ],
    collapse = "; "
  ),
  "\n"
)

cat(
  "Least influential gene(s):",
  paste(
    gene_summary$Gene[
      gene_summary$Mean_ranking_disruption ==
        min(gene_summary$Mean_ranking_disruption)
    ],
    collapse = "; "
  ),
  "\n"
)

cat(
  "Most robust method(s):",
  paste(
    method_summary$Method[
      method_summary$Preliminary_robustness_rank ==
        min(method_summary$Preliminary_robustness_rank)
    ],
    collapse = "; "
  ),
  "\n"
)

cat("Figures generated: 9\n")
cat("PNG files: 9\n")
cat("PDF files: 9\n")
cat("Figure verification: PASS\n")
cat("No module scores recalculated.\n")
cat("Original results unchanged.\n")

cat(
  "Results directory:",
  output_dir,
  "\n"
)

cat(
  "Figures directory:",
  figure_dir,
  "\n"
)

cat(
  "Runtime:",
  runtime,
  "seconds\n"
)

cat("\nScript 34c_10 completed successfully.\n")