# ============================================================
# Script 34e_10
# Compare B cell identity LOGO across nine scoring methods
# Branch B: Biological robustness
# Dataset: WuImmune
#
# Original module size: 7
# Scoring methods: 9
# LOGO experiments: 63
# Cells per experiment: 50,063
# Unique method pairs: 36
#
# No module score recalculation.
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

start_time <- Sys.time()

set.seed(123)

# ============================================================
# 1. Configuration
# ============================================================

module_name <- "B_cell_identity_module"

prefix <- "WuImmune_B_cell_identity_LOGO"

input_dir <- "results/LOGO/B_cell_identity"

output_dir <- "results/LOGO/B_cell_identity_comparison"

figure_dir <- paste0(
  "figures/Leave_out_genes/",
  "B_cell_identity/Combined_9_methods"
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
  "CD79A",
  "MS4A1",
  "CD19",
  "CD22",
  "PAX5",
  "IGHM",
  "TNFRSF13C"
)

expected_methods <- 9
expected_genes <- 7
expected_cells <- 50063
expected_experiments <- 63
expected_method_pairs <- 36

tolerance <- 1e-10

metrics <- c(
  "Spearman",
  "Pearson",
  "Mean_signed_change",
  "Mean_absolute_change",
  "RMSE"
)

result_path <- function(suffix) {

  file.path(
    output_dir,
    paste0(prefix, suffix)
  )
}

save_result <- function(
    data,
    suffix,
    row_names = FALSE
) {

  path <- result_path(suffix)

  write.csv(
    data,
    path,
    row.names = row_names
  )

  cat("Saved:", path, "\n")
}

cat("\n===== B CELL IDENTITY COMBINED LOGO ANALYSIS =====\n")

cat("Module:", module_name, "\n")

cat("Methods:", length(methods), "\n")

cat("Genes:", length(genes), "\n")

cat("Expected LOGO experiments:", expected_experiments, "\n")

cat("Start time:", format(start_time), "\n")

# ============================================================
# 2. Locate all comparison and verification files
# ============================================================

comparison_files <- setNames(
  file.path(
    input_dir,

    paste0(
      "WuImmune_LOGO_B_cell_identity_",
      methods,
      "_comparison.csv"
    )
  ),

  methods
)

verification_files <- setNames(
  file.path(
    input_dir,

    paste0(
      "WuImmune_LOGO_B_cell_identity_",
      methods,
      "_verification.csv"
    )
  ),

  methods
)

required_files <- c(
  comparison_files,
  verification_files
)

if (!all(file.exists(required_files))) {

  stop(
    "Missing input files:\n",

    paste(
      required_files[!file.exists(required_files)],
      collapse = "\n"
    )
  )
}

stopifnot(
  all(file.info(required_files)$size > 0),

  length(comparison_files) == expected_methods,

  length(verification_files) == expected_methods
)

cat("\nAll nine comparison files available: PASS\n")

print(comparison_files)

# ============================================================
# 3. Verify original score reproducibility
#
# All nine scoring methods must have passed their
# original module score verification.
# ============================================================

verification_list <- lapply(
  methods,

  function(method) {

    d <- read.csv(
      verification_files[[method]],
      stringsAsFactors = FALSE
    )

    required_columns <- c(
      "Method",
      "Module",
      "Cells",
      "Maximum_absolute_difference",
      "Spearman",
      "Pearson",
      "Tolerance",
      "Reproducibility"
    )

    stopifnot(
      all(required_columns %in% names(d)),

      all(d$Method == method),

      all(d$Reproducibility == "PASS")
    )

    target <- d[
      d$Module == module_name,
      ,
      drop = FALSE
    ]

    stopifnot(
      nrow(target) == 1,

      target$Cells == expected_cells,

      is.finite(
        target$Maximum_absolute_difference
      ),

      target$Maximum_absolute_difference <= tolerance,

      is.finite(target$Spearman),

      is.finite(target$Pearson),

      abs(target$Spearman - 1) <= tolerance,

      abs(target$Pearson - 1) <= tolerance,

      target$Reproducibility == "PASS"
    )

    cat(
      method,
      "| Original score verification: PASS\n"
    )

    target[, required_columns, drop = FALSE]
  }
)

verification <- do.call(
  rbind,
  verification_list
)

rownames(verification) <- NULL

stopifnot(
  nrow(verification) == expected_methods,

  !anyDuplicated(verification$Method),

  setequal(verification$Method, methods),

  all(verification$Cells == expected_cells),

  all(verification$Reproducibility == "PASS")
)

save_result(
  verification,
  "_verification.csv"
)

cat("\nAll nine original-score checks: PASS\n")

# ============================================================
# 4. Load and validate all nine comparison files
# ============================================================

all_results <- lapply(
  methods,

  function(method) {

    d <- read.csv(
      comparison_files[[method]],

      stringsAsFactors = FALSE
    )

    required_columns <- c(
      "Removed_gene",
      metrics
    )

    stopifnot(
      all(required_columns %in% names(d)),

      nrow(d) == expected_genes,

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

      all(abs(d$Spearman) <= 1 + tolerance),

      all(abs(d$Pearson) <= 1 + tolerance),

      all(d$RMSE >= 0),

      all(d$Mean_absolute_change >= 0),

      all(
        abs(d$Mean_signed_change) <=
          d$Mean_absolute_change + tolerance
      ),

      all(
        d$Mean_absolute_change <=
          d$RMSE + tolerance
      )
    )

    if ("Method" %in% names(d)) {

      stopifnot(
        all(d$Method == method)
      )
    }

    if ("Module" %in% names(d)) {

      stopifnot(
        all(d$Module == module_name)
      )
    }

    if ("Original_module_size" %in% names(d)) {

      stopifnot(
        all(d$Original_module_size == 7)
      )
    }

    if ("LOGO_module_size" %in% names(d)) {

      stopifnot(
        all(d$LOGO_module_size == 6)
      )
    }

    if ("Ranking_disruption" %in% names(d)) {

      stopifnot(
        max(
          abs(
            d$Ranking_disruption -
              (1 - d$Spearman)
          )
        ) <= tolerance
      )
    }

    # Retain the common comparison columns.

    d <- d[
      ,
      required_columns,
      drop = FALSE
    ]

    d$Method <- method

    d$Module <- module_name

    cat(
      method,

      "| LOGO comparisons loaded:",
      nrow(d),

      "| Validation: PASS\n"
    )

    d
  }
)

# ============================================================
# 5. Combine all 63 LOGO experiments
# ============================================================

combined <- do.call(
  rbind,
  all_results
)

rownames(combined) <- NULL

stopifnot(
  nrow(combined) == expected_experiments,

  length(unique(combined$Method)) ==
    expected_methods,

  length(unique(combined$Removed_gene)) ==
    expected_genes,

  !anyDuplicated(
    combined[, c("Method", "Removed_gene")]
  ),

  setequal(
    combined$Method,
    methods
  ),

  setequal(
    combined$Removed_gene,
    genes
  )
)

experiment_counts <- table(
  combined$Method,
  combined$Removed_gene
)

stopifnot(
  nrow(experiment_counts) == expected_methods,

  ncol(experiment_counts) == expected_genes,

  all(experiment_counts == 1)
)

cat("\n===== EXPERIMENT COUNTS =====\n")

print(experiment_counts)

cat("\nCombined experiment validation: PASS\n")

# ============================================================
# 6. Calculate ranking and linear disruption
#
# Ranking disruption = 1 - Spearman
# Linear disruption = 1 - Pearson
#
# Gene influence rank:
# Rank 1 = most influential removed gene
# within each scoring method.
# ============================================================

combined$Ranking_disruption <-
  1 - combined$Spearman

combined$Linear_disruption <-
  1 - combined$Pearson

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

stopifnot(
  all(
    is.finite(
      combined$Ranking_disruption
    )
  ),

  all(
    is.finite(
      combined$Linear_disruption
    )
  ),

  all(
    combined$Ranking_disruption >= -tolerance
  ),

  all(
    combined$Linear_disruption >= -tolerance
  ),

  all(
    combined$Gene_influence_rank >= 1
  ),

  all(
    combined$Gene_influence_rank <= expected_genes
  )
)

save_result(
  combined,

  "_all9_comparison.csv"
)

cat("\nGene influence calculation: PASS\n")

# ============================================================
# 7. Summarize gene influence across methods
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

        Mean_Spearman = mean(
          d$Spearman
        ),

        SD_Spearman = sd(
          d$Spearman
        ),

        Minimum_Spearman = min(
          d$Spearman
        ),

        Maximum_Spearman = max(
          d$Spearman
        ),

        Mean_Pearson = mean(
          d$Pearson
        ),

        SD_Pearson = sd(
          d$Pearson
        ),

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

stopifnot(
  nrow(gene_summary) == expected_genes,

  all(
    gene_summary$Number_of_methods ==
      expected_methods
  ),

  all(
    is.finite(
      gene_summary$Mean_ranking_disruption
    )
  ),

  all(
    gene_summary$Times_most_influential <=
      expected_methods
  ),

  all(
    gene_summary$Times_least_influential <=
      expected_methods
  ),

  max(
    abs(
      gene_summary$Mean_ranking_disruption -

        (1 - gene_summary$Mean_Spearman)
    )
  ) <= tolerance
)

save_result(
  gene_summary,

  "_gene_summary.csv"
)

cat("\n===== OVERALL GENE INFLUENCE =====\n")

print(
  gene_summary[, c(
    "Gene",

    "Mean_Spearman",

    "SD_Spearman",

    "Mean_ranking_disruption",

    "Mean_influence_rank",

    "Times_most_influential",

    "Times_least_influential",

    "Overall_gene_influence_rank"
  )],

  row.names = FALSE
)

# ============================================================
# 8. Summarize scoring method robustness
#
# Higher mean Spearman indicates greater
# ranking stability after individual gene removal.
#
# This ranking is specific to B cell identity.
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

        Mean_Spearman = mean(
          d$Spearman
        ),

        SD_Spearman = sd(
          d$Spearman
        ),

        Minimum_Spearman = min(
          d$Spearman
        ),

        Maximum_Spearman = max(
          d$Spearman
        ),

        Mean_Pearson = mean(
          d$Pearson
        ),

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
  order(
    -method_summary$Mean_Spearman
  ),
  ,
  drop = FALSE
]

method_summary$Preliminary_robustness_rank <- rank(
  -method_summary$Mean_Spearman,

  ties.method = "average"
)

rownames(method_summary) <- NULL

stopifnot(
  nrow(method_summary) == expected_methods,

  all(
    method_summary$Number_of_LOGO_variants ==
      expected_genes
  ),

  all(
    is.finite(
      method_summary$Mean_Spearman
    )
  ),

  max(
    abs(
      method_summary$Mean_ranking_disruption -

        (1 - method_summary$Mean_Spearman)
    )
  ) <= tolerance
)

save_result(
  method_summary,

  "_method_robustness.csv"
)

cat("\n===== PRELIMINARY METHOD ROBUSTNESS =====\n")

print(
  method_summary[, c(
    "Method",

    "Mean_Spearman",

    "SD_Spearman",

    "Mean_Pearson",

    "Mean_ranking_disruption",

    "Most_influential_gene",

    "Least_influential_gene",

    "Preliminary_robustness_rank"
  )],

  row.names = FALSE
)

# ============================================================
# 9. Construct gene influence matrix
#
# Rows: seven removed genes
# Columns: nine scoring methods
# Values: ranking disruption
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

  gene_index <- match(
    genes,
    d$Removed_gene
  )

  stopifnot(
    !anyNA(gene_index)
  )

  influence_matrix[, method] <-
    d$Ranking_disruption[gene_index]
}

stopifnot(
  nrow(influence_matrix) == expected_genes,

  ncol(influence_matrix) == expected_methods,

  identical(
    rownames(influence_matrix),
    genes
  ),

  identical(
    colnames(influence_matrix),
    methods
  ),

  all(
    is.finite(influence_matrix)
  ),

  all(
    apply(
      influence_matrix,
      2,
      sd
    ) > 0
  )
)

save_result(
  influence_matrix,

  "_gene_influence_matrix.csv",

  row_names = TRUE
)

cat("\n===== GENE INFLUENCE MATRIX =====\n")

print(
  round(
    influence_matrix,
    4
  )
)

# ============================================================
# 10. Compare gene influence rankings between methods
#
# Spearman correlation is calculated across
# the seven gene removal effects.
#
# This does not compare the original cell scores.
# ============================================================

influence_agreement <- cor(
  influence_matrix,

  method = "spearman"
)

stopifnot(
  nrow(influence_agreement) == expected_methods,

  ncol(influence_agreement) == expected_methods,

  all(
    is.finite(influence_agreement)
  ),

  all(
    abs(influence_agreement) <=
      1 + tolerance
  ),

  max(
    abs(
      diag(influence_agreement) - 1
    )
  ) <= tolerance,

  max(
    abs(
      influence_agreement -

        t(influence_agreement)
    )
  ) <= tolerance
)

save_result(
  influence_agreement,

  "_influence_agreement.csv",

  row_names = TRUE
)

# ============================================================
# 11. Extract 36 unique method pairs
# ============================================================

pair_indices <- which(
  upper.tri(influence_agreement),

  arr.ind = TRUE
)

pairwise_agreement <- data.frame(
  Method_1 = rownames(
    influence_agreement
  )[pair_indices[, 1]],

  Method_2 = colnames(
    influence_agreement
  )[pair_indices[, 2]],

  Spearman = influence_agreement[
    pair_indices
  ]
)

pairwise_agreement <- pairwise_agreement[
  order(
    -pairwise_agreement$Spearman
  ),
  ,
  drop = FALSE
]

rownames(pairwise_agreement) <- NULL

stopifnot(
  nrow(pairwise_agreement) ==
    expected_method_pairs,

  all(
    pairwise_agreement$Method_1 !=
      pairwise_agreement$Method_2
  ),

  all(
    is.finite(
      pairwise_agreement$Spearman
    )
  ),

  !anyDuplicated(
    pairwise_agreement[, c(
      "Method_1",
      "Method_2"
    )]
  )
)

save_result(
  pairwise_agreement,

  "_pairwise_influence_agreement.csv"
)

mean_pairwise_agreement <- mean(
  pairwise_agreement$Spearman
)

minimum_pairwise_agreement <- min(
  pairwise_agreement$Spearman
)

maximum_pairwise_agreement <- max(
  pairwise_agreement$Spearman
)

cat("\n===== GENE INFLUENCE AGREEMENT =====\n")

print(
  round(
    influence_agreement,
    4
  )
)

cat(
  "Unique method pairs:",
  nrow(pairwise_agreement),
  "\n"
)

cat(
  "Mean pairwise agreement:",
  mean_pairwise_agreement,
  "\n"
)

cat(
  "Minimum pairwise agreement:",
  minimum_pairwise_agreement,
  "\n"
)

cat(
  "Maximum pairwise agreement:",
  maximum_pairwise_agreement,
  "\n"
)

cat("\nInfluence agreement validation: PASS\n")

# ============================================================
# 12. Visualization configuration
# ============================================================

plot_data <- combined

plot_data$Removed_gene <- factor(
  plot_data$Removed_gene,

  levels = rev(
    gene_summary$Gene
  )
)

plot_data$Method <- factor(
  plot_data$Method,

  levels = methods
)

subtitle_text <- paste(
  "B cell identity module | 9 scoring methods |",

  "7 gene removals | 50,063 cells"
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

    panel.grid.minor =
      element_blank(),

    plot.caption = element_text(
      size = 10
    ),

    plot.margin = margin(
      15, 20, 15, 15
    )
  )

saved_files <- character()

# ============================================================
# 13. Save figures in PNG and PDF formats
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

    paste0(
      filename,
      ".png"
    )
  )

  pdf_path <- file.path(
    figure_dir,

    paste0(
      filename,
      ".pdf"
    )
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

  cat(
    "Saved figure:",
    filename,
    "\n"
  )
}

# ============================================================
# 14. General heatmap function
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
          paste0(
            "%.",
            digits,
            "f"
          ),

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
# 15. Figure 1: Spearman heatmap
# ============================================================

p1 <- make_heatmap(
  metric = "Spearman",

  title =
    "Cell ranking stability across scoring methods",

  legend_title =
    "Spearman",

  low_colour =
    "#F7FBFF",

  high_colour =
    "#08519C",

  caption_text =
    "Higher correlation indicates greater ranking stability."
)

save_figure(
  p1,

  "Spearman_heatmap"
)

# ============================================================
# 16. Figure 2: Pearson heatmap
# ============================================================

p2 <- make_heatmap(
  metric = "Pearson",

  title =
    "Linear score stability across scoring methods",

  legend_title =
    "Pearson",

  low_colour =
    "#F7FCF5",

  high_colour =
    "#006D2C",

  caption_text =
    "Higher correlation indicates greater linear similarity."
)

save_figure(
  p2,

  "Pearson_heatmap"
)

# ============================================================
# 17. Figure 3: Ranking disruption heatmap
# ============================================================

p3 <- make_heatmap(
  metric =
    "Ranking_disruption",

  title =
    "Individual gene influence across scoring methods",

  legend_title =
    "1 - Spearman",

  low_colour =
    "#FFF5F0",

  high_colour =
    "#A50F15",

  caption_text =
    "Higher values indicate greater disruption after gene removal.",

  fixed_limits = c(
    0,

    max(
      plot_data$Ranking_disruption
    )
  )
)

save_figure(
  p3,

  "ranking_disruption_heatmap"
)

# ============================================================
# 18. Figure 4: Overall gene influence
#
# Mean ranking disruption across nine methods.
# Error bars represent +/- 1 standard deviation.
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
    title =
      "Overall influence of individual B cell identity genes",

    subtitle =
      subtitle_text,

    x =
      "Mean ranking disruption",

    y =
      "Removed gene",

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
# 19. Figure 5: Preliminary method robustness
#
# Lower mean ranking disruption indicates
# greater robustness.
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
      mult = c(
        0,
        0.2
      )
    )
  ) +

  labs(
    title =
      "Preliminary scoring method robustness",

    subtitle =
      "B cell identity module only",

    x =
      "Mean ranking disruption across seven gene removals",

    y =
      "Scoring method",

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
# 20. Figure 6: Gene influence rank heatmap
#
# Rank 1 = most influential.
# Rank 7 = least influential.
# ============================================================

p6 <- make_heatmap(
  metric =
    "Gene_influence_rank",

  title =
    "Gene influence rankings across nine methods",

  legend_title =
    "Gene rank",

  low_colour =
    "#08519C",

  high_colour =
    "#F7FBFF",

  caption_text =
    "Rank 1 = most influential; rank 7 = least influential.",

  digits = 1,

  fixed_limits = c(
    1,
    7
  )
)

p6$layers[[2]] <- geom_text(
  aes(
    label = sprintf(
      "%.1f",
      Value
    ),

    colour = Value <= 4
  ),

  size = 4
)

save_figure(
  p6,

  "gene_influence_rank_heatmap"
)

# ============================================================
# 21. Figure 7: Method sensitivity boxplot
#
# Each dot represents one gene removal.
# Seven observations per scoring method.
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
    title =
      "Sensitivity of scoring methods to gene removal",

    subtitle =
      subtitle_text,

    x =
      "Scoring method",

    y =
      "Ranking disruption (1 - Spearman)",

    caption =
      "Each dot represents one removed gene."
  ) +

  thesis_theme

save_figure(
  p7,

  "method_sensitivity_boxplot"
)

# ============================================================
# 22. Figure 8: Gene sensitivity boxplot
#
# Each dot represents one scoring method.
# Nine observations per removed gene.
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
    title =
      "Consistency of individual gene influence",

    subtitle =
      subtitle_text,

    x =
      "Removed gene",

    y =
      "Ranking disruption (1 - Spearman)",

    caption =
      "Each dot represents one scoring method."
  ) +

  thesis_theme

save_figure(
  p8,

  "gene_sensitivity_boxplot"
)

# ============================================================
# 23. Figure 9: Gene influence agreement heatmap
#
# Spearman correlations between method-specific
# gene influence patterns.
# ============================================================

agreement_data <- as.data.frame(
  as.table(
    influence_agreement
  )
)

names(agreement_data) <- c(
  "Method_1",

  "Method_2",

  "Correlation"
)

stopifnot(
  nrow(agreement_data) == 81,

  all(
    is.finite(
      agreement_data$Correlation
    )
  )
)

agreement_data$Method_1 <- factor(
  agreement_data$Method_1,

  levels = methods
)

agreement_data$Method_2 <- factor(
  agreement_data$Method_2,

  levels = methods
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

    limits = c(
      -1,
      1
    ),

    name = "Spearman"
  ) +

  labs(
    title =
      "Agreement between gene influence rankings",

    subtitle =
      "Spearman correlation across seven removed genes",

    x =
      "Scoring method",

    y =
      "Scoring method",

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
# 24. Verify all generated figures
# ============================================================

stopifnot(
  length(saved_files) == 18,

  !anyDuplicated(saved_files),

  sum(
    grepl(
      "\\.png$",
      saved_files
    )
  ) == 9,

  sum(
    grepl(
      "\\.pdf$",
      saved_files
    )
  ) == 9,

  all(
    file.exists(saved_files)
  ),

  all(
    file.info(saved_files)$size > 0
  )
)

cat("\nFigure verification: PASS\n")

# ============================================================
# 25. Save methodological notes
# ============================================================

notes <- c(

  "Branch B: Biological robustness.",

  "Dataset: WuImmune.",

  "Module: B_cell_identity_module.",

  paste(
    "Original genes:",

    paste(
      genes,
      collapse = ", "
    )
  ),

  "Seven original module genes.",

  "Six genes per modified LOGO signature.",

  "Nine scoring methods.",

  paste(
    "Methods:",

    paste(
      methods,
      collapse = ", "
    )
  ),

  "Seven leave-one-gene-out variants per method.",

  "63 gene removal experiments.",

  "50,063 cells per experiment.",

  "No module scores recalculated.",

  "All nine original score verification checks passed.",

  paste(
    "Original score verification tolerance:",

    tolerance
  ),

  "Primary robustness metric: Spearman correlation.",

  "Ranking disruption = 1 - Spearman.",

  "Linear disruption = 1 - Pearson.",

  paste(
    "Gene influence is ranked from highest",

    "to lowest ranking disruption."
  ),

  paste(
    "Rank 1 represents the most influential",

    "removed gene within a scoring method."
  ),

  paste(
    "Tied gene influence ranks use",

    "average ranking."
  ),

  paste(
    "Overall gene influence is summarized using",

    "mean ranking disruption across nine methods."
  ),

  paste(
    "Method robustness is ranked from lowest",

    "to highest mean ranking disruption."
  ),

  paste(
    "This is mathematically equivalent to ranking",

    "methods by descending mean Spearman correlation."
  ),

  paste(
    "The method ranking is preliminary",

    "and specific to the B cell identity module."
  ),

  paste(
    "Raw RMSE, signed score changes and absolute",

    "score changes are not averaged across methods",

    "because score scales differ."
  ),

  paste(
    "Standard deviations are descriptive",

    "and are not confidence intervals."
  ),

  paste(
    "Gene influence agreement compares",

    "seven gene-removal effects between methods."
  ),

  "Gene influence agreement is calculated using Spearman correlation.",

  "36 unique pairwise method comparisons.",

  paste(
    "Gene influence correlations are calculated",

    "across removed genes, not across individual cells."
  ),

  paste(
    "High ranking robustness does not necessarily",

    "indicate biological correctness."
  ),

  paste(
    "Ranking sensitivity should not be interpreted",

    "as causal biological gene importance."
  ),

  paste(
    "Biological cell-type specificity must",

    "be evaluated before module refinement."
  ),

  "Biological specificity will be evaluated in Script 34e_11.",

  "Nine standard visualizations generated.",

  "All figures saved in PNG and PDF formats.",

  "PNG resolution: 300 DPI.",

  "Original scoring results remain unchanged.",

  "Previous module results remain unchanged."
)

writeLines(
  notes,

  result_path(
    "_analysis_notes.txt"
  )
)

# ============================================================
# 26. Identify most and least influential genes
# ============================================================

most_influential_genes <- gene_summary$Gene[
  gene_summary$Mean_ranking_disruption ==

    max(
      gene_summary$Mean_ranking_disruption
    )
]

least_influential_genes <- gene_summary$Gene[
  gene_summary$Mean_ranking_disruption ==

    min(
      gene_summary$Mean_ranking_disruption
    )
]

most_robust_methods <- method_summary$Method[
  method_summary$Mean_Spearman ==

    max(
      method_summary$Mean_Spearman
    )
]

least_robust_methods <- method_summary$Method[
  method_summary$Mean_Spearman ==

    min(
      method_summary$Mean_Spearman
    )
]

# ============================================================
# 27. Save runtime information
# ============================================================

total_seconds <- as.numeric(
  difftime(
    Sys.time(),

    start_time,

    units = "secs"
  )
)

runtime_table <- data.frame(

  Module = module_name,

  Methods = expected_methods,

  Original_module_size = expected_genes,

  LOGO_module_size = expected_genes - 1,

  Genes_evaluated = expected_genes,

  Total_LOGO_experiments =
    nrow(combined),

  Cells_per_experiment =
    expected_cells,

  Original_score_verification =
    "PASS",

  Combined_experiment_validation =
    "PASS",

  Influence_agreement_validation =
    "PASS",

  Unique_method_pairs =
    nrow(pairwise_agreement),

  Mean_gene_influence_agreement =
    mean_pairwise_agreement,

  Minimum_gene_influence_agreement =
    minimum_pairwise_agreement,

  Maximum_gene_influence_agreement =
    maximum_pairwise_agreement,

  Most_influential_gene = paste(
    most_influential_genes,

    collapse = "; "
  ),

  Least_influential_gene = paste(
    least_influential_genes,

    collapse = "; "
  ),

  Most_robust_method = paste(
    most_robust_methods,

    collapse = "; "
  ),

  Least_robust_method = paste(
    least_robust_methods,

    collapse = "; "
  ),

  Figures_generated = 9,

  PNG_files = 9,

  PDF_files = 9,

  Score_recalculation = FALSE,

  Total_runtime_seconds =
    total_seconds
)

save_result(
  runtime_table,

  "_runtime.csv"
)

# ============================================================
# 28. Verify all numerical output files
# ============================================================

required_outputs <- vapply(
  c(
    "_verification.csv",

    "_all9_comparison.csv",

    "_gene_summary.csv",

    "_method_robustness.csv",

    "_gene_influence_matrix.csv",

    "_influence_agreement.csv",

    "_pairwise_influence_agreement.csv",

    "_analysis_notes.txt",

    "_runtime.csv"
  ),

  result_path,

  character(1)
)

stopifnot(
  all(
    file.exists(required_outputs)
  ),

  all(
    file.info(required_outputs)$size > 0
  )
)

cat("\nOutput file verification: PASS\n")

# ============================================================
# 29. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat(
  "Module:",

  module_name,

  "\n"
)

cat(
  "Methods loaded:",

  length(methods),

  "\n"
)

cat(
  "Genes evaluated:",

  length(genes),

  "\n"
)

cat(
  "Total LOGO experiments:",

  nrow(combined),

  "\n"
)

cat(
  "Cells per experiment:",

  expected_cells,

  "\n"
)

cat(
  "Original score verification: PASS for all nine methods\n"
)

cat(
  "Combined experiment validation: PASS\n"
)

cat(
  "Most influential gene(s):",

  paste(
    most_influential_genes,

    collapse = "; "
  ),

  "\n"
)

cat(
  "Least influential gene(s):",

  paste(
    least_influential_genes,

    collapse = "; "
  ),

  "\n"
)

cat(
  "Most robust method(s) by mean Spearman:",

  paste(
    most_robust_methods,

    collapse = "; "
  ),

  "\n"
)

cat(
  "Least robust method(s) by mean Spearman:",

  paste(
    least_robust_methods,

    collapse = "; "
  ),

  "\n"
)

cat(
  "Unique method pairs:",

  nrow(pairwise_agreement),

  "\n"
)

cat(
  "Mean gene influence agreement:",

  mean_pairwise_agreement,

  "\n"
)

cat(
  "Minimum gene influence agreement:",

  minimum_pairwise_agreement,

  "\n"
)

cat(
  "Maximum gene influence agreement:",

  maximum_pairwise_agreement,

  "\n"
)

cat("Figures generated: 9\n")

cat("PNG files: 9\n")

cat("PDF files: 9\n")

cat("Figure verification: PASS\n")

cat("Output file verification: PASS\n")

cat("Score recalculation: NO\n")

cat("Original scoring results unchanged.\n")

cat("Previous module results unchanged.\n")

cat(
  "Total runtime:",

  total_seconds,

  "seconds\n"
)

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
  "\nScript 34e_10 completed successfully.\n"
)