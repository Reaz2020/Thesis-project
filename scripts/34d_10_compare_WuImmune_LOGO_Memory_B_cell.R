# ============================================================
# Script 34d_10
# Combined LOGO comparison across nine scoring methods
# Module: Memory_B_cell
# Dataset: WuImmune
# Branch B: Biological robustness
#
# Original genes: 6
# Scoring methods: 9
# LOGO experiments: 54
# Unique method pairs: 36
#
# Primary metric: Spearman correlation
# Ranking disruption: 1 - Spearman
#
# No module scores are recalculated.
# Original scoring results remain unchanged.
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

start_time <- Sys.time()

set.seed(123)

# ============================================================
# 1. Configuration
# ============================================================

module_name <- "Memory_B_cell_module"

prefix <- "WuImmune_Memory_B_cell_LOGO"

input_prefix <- "WuImmune_LOGO_Memory_B_cell"

input_dir <- "results/LOGO/Memory_B_cell"

output_dir <- "results/LOGO/Memory_B_cell_comparison"

figure_dir <- file.path(
  "figures",
  "Leave_out_genes",
  "Memory_B_cell",
  "Combined_9_methods"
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

expected_genes <- c(
  "CD27",
  "TNFRSF13B",
  "BANK1",
  "CD80",
  "IGHG1",
  "IGHA1"
)

expected_methods <- 9

expected_genes_count <- 6

expected_experiments <- 54

expected_method_pairs <- 36

expected_cells <- 50063

tolerance <- 1e-10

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

cat("\n===== MEMORY B CELL COMBINED LOGO ANALYSIS =====\n")

cat("Module:", module_name, "\n")
cat("Methods:", expected_methods, "\n")
cat("Genes:", expected_genes_count, "\n")
cat("Expected LOGO experiments:", expected_experiments, "\n")
cat("Start time:", format(start_time), "\n")

# ============================================================
# 2. Output helper
# ============================================================

save_table <- function(data, suffix, row_names = FALSE) {

  path <- file.path(
    output_dir,
    paste0(prefix, "_", suffix, ".csv")
  )

  write.csv(
    data,
    path,
    row.names = row_names
  )

  cat("Saved:", path, "\n")

  invisible(path)
}

# ============================================================
# 3. Check all nine comparison files
# ============================================================

comparison_files <- setNames(
  file.path(
    input_dir,
    paste0(
      input_prefix,
      "_",
      methods,
      "_comparison.csv"
    )
  ),
  methods
)

missing_files <- comparison_files[
  !file.exists(comparison_files)
]

if (length(missing_files) > 0) {

  stop(
    "Missing comparison files:\n",
    paste(missing_files, collapse = "\n")
  )
}

stopifnot(
  all(file.info(comparison_files)$size > 0)
)

cat("\nAll nine comparison files available: PASS\n")

print(comparison_files)

# ============================================================
# 4. Check original-score verification files
#
# Some previous scripts use:
# _verification.csv
#
# Others use:
# _original_verification.csv
#
# Both naming conventions are supported.
# ============================================================

verification_list <- lapply(
  methods,
  function(current_method) {

    candidates <- file.path(
      input_dir,
      paste0(
        input_prefix,
        "_",
        current_method,
        c(
          "_verification.csv",
          "_original_verification.csv"
        )
      )
    )

    existing <- candidates[file.exists(candidates)]

    if (length(existing) == 0) {

      stop(
        "Missing verification file for ",
        current_method
      )
    }

    verification_file <- existing[1]

    verification <- read.csv(
      verification_file,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )

    required_columns <- c(
      "Module",
      "Maximum_absolute_difference",
      "Spearman",
      "Pearson",
      "Reproducibility"
    )

    stopifnot(
      nrow(verification) > 0,

      all(
        required_columns %in%
          names(verification)
      ),

      !anyNA(verification$Reproducibility),

      all(
        verification$Reproducibility == "PASS"
      )
    )

    target <- verification[
      verification$Module == module_name,
      ,
      drop = FALSE
    ]

    stopifnot(
      nrow(target) == 1,

      is.finite(
        target$Maximum_absolute_difference
      ),

      target$Maximum_absolute_difference <=
        tolerance,

      is.finite(target$Spearman),

      is.finite(target$Pearson),

      abs(target$Spearman - 1) <= tolerance,

      abs(target$Pearson - 1) <= tolerance
    )

    if ("Cells" %in% names(target)) {

      stopifnot(
        target$Cells == expected_cells
      )
    }

    if ("Method" %in% names(verification)) {

      stopifnot(
        all(
          verification$Method == current_method
        )
      )
    }

    cat(
      current_method,
      "| Original score verification: PASS\n"
    )

    data.frame(
      Method = current_method,

      Module = module_name,

      Modules_verified = nrow(verification),

      Maximum_absolute_difference =
        target$Maximum_absolute_difference,

      Spearman = target$Spearman,

      Pearson = target$Pearson,

      Verification_file = verification_file,

      Reproducibility = "PASS"
    )
  }
)

verification_summary <- do.call(
  rbind,
  verification_list
)

stopifnot(
  nrow(verification_summary) == 9,

  all(
    verification_summary$Reproducibility ==
      "PASS"
  )
)

save_table(
  verification_summary,
  "verification"
)

cat("\nAll nine original-score checks: PASS\n")

# ============================================================
# 5. Load and validate individual comparison results
# ============================================================

required_metrics <- c(
  "Removed_gene",
  "Spearman",
  "Pearson",
  "Mean_signed_change",
  "Mean_absolute_change",
  "RMSE"
)

numeric_metrics <- c(
  "Spearman",
  "Pearson",
  "Mean_signed_change",
  "Mean_absolute_change",
  "RMSE"
)

comparison_list <- lapply(
  methods,
  function(current_method) {

    path <- comparison_files[[current_method]]

    d <- read.csv(
      path,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )

    stopifnot(
      nrow(d) == expected_genes_count,

      all(
        required_metrics %in% names(d)
      ),

      !anyNA(d$Removed_gene),

      !anyDuplicated(d$Removed_gene),

      setequal(
        d$Removed_gene,
        expected_genes
      )
    )

    if ("Method" %in% names(d)) {

      stopifnot(
        all(d$Method == current_method)
      )
    }

    if ("Module" %in% names(d)) {

      stopifnot(
        all(d$Module == module_name)
      )
    }

    if ("Original_module_size" %in% names(d)) {

      stopifnot(
        all(d$Original_module_size == 6)
      )
    }

    if ("LOGO_module_size" %in% names(d)) {

      stopifnot(
        all(d$LOGO_module_size == 5)
      )
    }

    stopifnot(
      all(
        vapply(
          d[, numeric_metrics, drop = FALSE],
          is.numeric,
          logical(1)
        )
      ),

      all(
        is.finite(
          as.matrix(
            d[, numeric_metrics, drop = FALSE]
          )
        )
      ),

      all(abs(d$Spearman) <= 1 + tolerance),

      all(abs(d$Pearson) <= 1 + tolerance),

      all(d$Mean_absolute_change >= 0),

      all(d$RMSE >= 0),

      all(
        abs(d$Mean_signed_change) <=
          d$Mean_absolute_change + tolerance
      ),

      all(
        d$Mean_absolute_change <=
          d$RMSE + tolerance
      )
    )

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

    standardized <- data.frame(
      Method = current_method,

      Module = module_name,

      LOGO_module = paste0(
        module_name,
        "__LOGO__",
        d$Removed_gene
      ),

      Removed_gene = d$Removed_gene,

      Original_module_size = 6,

      LOGO_module_size = 5,

      Spearman = d$Spearman,

      Pearson = d$Pearson,

      Mean_signed_change =
        d$Mean_signed_change,

      Mean_absolute_change =
        d$Mean_absolute_change,

      RMSE = d$RMSE
    )

    cat(
      current_method,
      "| LOGO comparisons loaded:",
      nrow(standardized),
      "| Validation: PASS\n"
    )

    standardized
  }
)

# ============================================================
# 6. Combine all 54 LOGO experiments
# ============================================================

combined <- do.call(
  rbind,
  comparison_list
)

rownames(combined) <- NULL

stopifnot(
  nrow(combined) == expected_experiments,

  length(unique(combined$Method)) ==
    expected_methods,

  length(unique(combined$Removed_gene)) ==
    expected_genes_count,

  !anyDuplicated(
    combined[, c("Method", "Removed_gene")]
  ),

  setequal(
    combined$Method,
    methods
  ),

  setequal(
    combined$Removed_gene,
    expected_genes
  )
)

experiment_counts <- table(
  combined$Method,
  combined$Removed_gene
)

stopifnot(
  identical(
    dim(experiment_counts),
    c(9L, 6L)
  ),

  all(experiment_counts == 1)
)

cat("\n===== EXPERIMENT COUNTS =====\n")

print(experiment_counts)

cat("\nCombined experiment validation: PASS\n")

# ============================================================
# 7. Calculate gene influence metrics
#
# Ranking disruption = 1 - Spearman
#
# Linear disruption = 1 - Pearson
#
# Rank 1 = most influential gene within a method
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
    is.finite(combined$Ranking_disruption)
  ),

  all(
    is.finite(combined$Linear_disruption)
  ),

  all(
    combined$Gene_influence_rank >= 1
  ),

  all(
    combined$Gene_influence_rank <= 6
  )
)

combined <- combined[
  order(
    match(combined$Method, methods),
    combined$Gene_influence_rank
  ),
  ,
  drop = FALSE
]

rownames(combined) <- NULL

save_table(
  combined,
  "all9_comparison"
)

cat("\nGene influence calculation: PASS\n")

# ============================================================
# 8. Overall gene influence summary
#
# Compare each gene across all nine methods.
#
# Important:
# Raw RMSE and absolute score changes are not averaged
# across methods because their score scales differ.
# ============================================================

gene_summary_list <- lapply(
  expected_genes,

  function(gene) {

    d <- combined[
      combined$Removed_gene == gene,
      ,
      drop = FALSE
    ]

    stopifnot(
      nrow(d) == 9
    )

    most_count <- sum(
      vapply(
        methods,

        function(m) {

          method_data <- combined[
            combined$Method == m,
            ,
            drop = FALSE
          ]

          gene_value <- method_data$Ranking_disruption[
            method_data$Removed_gene == gene
          ]

          gene_value ==
            max(method_data$Ranking_disruption)
        },

        logical(1)
      )
    )

    least_count <- sum(
      vapply(
        methods,

        function(m) {

          method_data <- combined[
            combined$Method == m,
            ,
            drop = FALSE
          ]

          gene_value <- method_data$Ranking_disruption[
            method_data$Removed_gene == gene
          ]

          gene_value ==
            min(method_data$Ranking_disruption)
        },

        logical(1)
      )
    )

    data.frame(
      Gene = gene,

      Number_of_methods = nrow(d),

      Mean_Spearman = mean(d$Spearman),

      SD_Spearman = sd(d$Spearman),

      Minimum_Spearman = min(d$Spearman),

      Maximum_Spearman = max(d$Spearman),

      Mean_Pearson = mean(d$Pearson),

      SD_Pearson = sd(d$Pearson),

      Mean_ranking_disruption =
        mean(d$Ranking_disruption),

      SD_ranking_disruption =
        sd(d$Ranking_disruption),

      Mean_influence_rank =
        mean(d$Gene_influence_rank),

      Times_most_influential =
        most_count,

      Times_least_influential =
        least_count
    )
  }
)

gene_summary <- do.call(
  rbind,
  gene_summary_list
)

gene_summary$Overall_gene_influence_rank <- rank(
  -gene_summary$Mean_ranking_disruption,
  ties.method = "average"
)

gene_summary <- gene_summary[
  order(
    gene_summary$Overall_gene_influence_rank
  ),
  ,
  drop = FALSE
]

rownames(gene_summary) <- NULL

stopifnot(
  nrow(gene_summary) == 6,

  all(gene_summary$Number_of_methods == 9),

  all(
    is.finite(
      as.matrix(
        gene_summary[
          ,
          setdiff(names(gene_summary), "Gene")
        ]
      )
    )
  ),

  max(
    abs(
      gene_summary$Mean_ranking_disruption -
        (1 - gene_summary$Mean_Spearman)
    )
  ) <= tolerance
)

save_table(
  gene_summary,
  "gene_summary"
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
# 9. Preliminary method robustness summary
#
# Higher mean Spearman = greater ranking robustness.
#
# This is not a final biological performance ranking.
# ============================================================

method_summary_list <- lapply(
  methods,

  function(current_method) {

    d <- combined[
      combined$Method == current_method,
      ,
      drop = FALSE
    ]

    stopifnot(
      nrow(d) == 6
    )

    most_influential <- d$Removed_gene[
      d$Ranking_disruption ==
        max(d$Ranking_disruption)
    ]

    least_influential <- d$Removed_gene[
      d$Ranking_disruption ==
        min(d$Ranking_disruption)
    ]

    data.frame(
      Method = current_method,

      Number_of_LOGO_variants = nrow(d),

      Mean_Spearman = mean(d$Spearman),

      SD_Spearman = sd(d$Spearman),

      Minimum_Spearman = min(d$Spearman),

      Maximum_Spearman = max(d$Spearman),

      Mean_Pearson = mean(d$Pearson),

      Mean_ranking_disruption =
        mean(d$Ranking_disruption),

      SD_ranking_disruption =
        sd(d$Ranking_disruption),

      Maximum_ranking_disruption =
        max(d$Ranking_disruption),

      Most_influential_gene =
        paste(
          most_influential,
          collapse = "; "
        ),

      Least_influential_gene =
        paste(
          least_influential,
          collapse = "; "
        )
    )
  }
)

method_summary <- do.call(
  rbind,
  method_summary_list
)

method_summary$Preliminary_robustness_rank <- rank(
  -method_summary$Mean_Spearman,
  ties.method = "average"
)

method_summary <- method_summary[
  order(
    method_summary$Preliminary_robustness_rank
  ),
  ,
  drop = FALSE
]

rownames(method_summary) <- NULL

stopifnot(
  nrow(method_summary) == 9,

  all(
    method_summary$Number_of_LOGO_variants == 6
  ),

  all(
    is.finite(method_summary$Mean_Spearman)
  ),

  max(
    abs(
      method_summary$Mean_ranking_disruption -
        (1 - method_summary$Mean_Spearman)
    )
  ) <= tolerance
)

save_table(
  method_summary,
  "method_robustness"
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
# 10. Construct gene influence matrix
#
# Rows: six genes
# Columns: nine methods
#
# Values: 1 - Spearman
# ============================================================

influence_matrix <- matrix(
  NA_real_,

  nrow = expected_genes_count,

  ncol = expected_methods,

  dimnames = list(
    gene_summary$Gene,
    methods
  )
)

for (current_method in methods) {

  d <- combined[
    combined$Method == current_method,
    ,
    drop = FALSE
  ]

  index <- match(
    rownames(influence_matrix),
    d$Removed_gene
  )

  stopifnot(
    !anyNA(index)
  )

  influence_matrix[, current_method] <-
    d$Ranking_disruption[index]
}

stopifnot(
  identical(
    dim(influence_matrix),
    c(6L, 9L)
  ),

  all(is.finite(influence_matrix)),

  identical(
    colnames(influence_matrix),
    methods
  )
)

save_table(
  influence_matrix,
  "gene_influence_matrix",
  row_names = TRUE
)

cat("\n===== GENE INFLUENCE MATRIX =====\n")

print(
  round(influence_matrix, 4)
)

# ============================================================
# 11. Agreement between scoring methods
#
# Spearman correlation of the six gene influence
# values across pairs of methods.
#
# This evaluates agreement about relative gene
# influence, NOT agreement of individual cell scores.
# ============================================================

stopifnot(
  all(
    apply(influence_matrix, 2, sd) > 0
  )
)

influence_agreement <- cor(
  influence_matrix,
  method = "spearman"
)

stopifnot(
  identical(
    dim(influence_agreement),
    c(9L, 9L)
  ),

  all(is.finite(influence_agreement)),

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

save_table(
  influence_agreement,
  "influence_agreement",
  row_names = TRUE
)

pair_index <- which(
  upper.tri(influence_agreement),
  arr.ind = TRUE
)

pairwise_agreement <- data.frame(
  Method_1 = rownames(influence_agreement)[
    pair_index[, 1]
  ],

  Method_2 = colnames(influence_agreement)[
    pair_index[, 2]
  ],

  Spearman_gene_influence =
    influence_agreement[pair_index]
)

stopifnot(
  nrow(pairwise_agreement) ==
    expected_method_pairs
)

pairwise_agreement <- pairwise_agreement[
  order(
    -pairwise_agreement$Spearman_gene_influence
  ),
  ,
  drop = FALSE
]

rownames(pairwise_agreement) <- NULL

save_table(
  pairwise_agreement,
  "pairwise_influence_agreement"
)

mean_agreement <- mean(
  pairwise_agreement$Spearman_gene_influence
)

cat("\n===== GENE INFLUENCE AGREEMENT =====\n")

print(
  round(influence_agreement, 4)
)

cat(
  "Unique method pairs:",
  nrow(pairwise_agreement),
  "\n"
)

cat(
  "Mean pairwise agreement:",
  mean_agreement,
  "\n"
)

cat(
  "Minimum pairwise agreement:",
  min(pairwise_agreement$Spearman_gene_influence),
  "\n"
)

cat(
  "Maximum pairwise agreement:",
  max(pairwise_agreement$Spearman_gene_influence),
  "\n"
)

cat("\nInfluence agreement validation: PASS\n")

# ============================================================
# 12. Visualization settings
# ============================================================

plot_data <- combined

plot_data$Method <- factor(
  plot_data$Method,
  levels = methods
)

plot_data$Removed_gene <- factor(
  plot_data$Removed_gene,
  levels = rev(gene_summary$Gene)
)

subtitle_text <- paste(
  "Memory B cell module |",
  "9 scoring methods |",
  "54 LOGO experiments |",
  "50,063 cells"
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
      15, 25, 15, 15
    )
  )

saved_files <- character()

# ============================================================
# 13. Save PNG and PDF figures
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
# 14. General metric heatmap function
# ============================================================

make_metric_heatmap <- function(
    metric,
    plot_title,
    legend_title,
    low_colour,
    high_colour,
    caption_text,
    digits = 4,
    limits = NULL,
    reverse_text = FALSE
) {

  d <- plot_data

  d$Value <- d[[metric]]

  d$Label <- formatC(
    d$Value,
    format = "f",
    digits = digits
  )

  colour_range <- if (is.null(limits)) {
    range(d$Value)
  } else {
    limits
  }

  midpoint <- mean(colour_range)

  d$Dark_tile <- if (reverse_text) {
    d$Value < midpoint
  } else {
    d$Value > midpoint
  }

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
        label = Label,
        colour = Dark_tile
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
      low = low_colour,
      high = high_colour,
      limits = colour_range,
      name = legend_title
    ) +

    labs(
      title = plot_title,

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

p1 <- make_metric_heatmap(
  metric = "Spearman",

  plot_title =
    "Cell ranking stability across nine scoring methods",

  legend_title = "Spearman",

  low_colour = "#F7FBFF",

  high_colour = "#08519C",

  caption_text = paste(
    "Higher Spearman values indicate greater",
    "preservation of original cell rankings."
  )
)

save_figure(
  p1,
  "Spearman_heatmap"
)

# ============================================================
# 16. Figure 2: Pearson heatmap
# ============================================================

p2 <- make_metric_heatmap(
  metric = "Pearson",

  plot_title =
    "Linear score stability across nine scoring methods",

  legend_title = "Pearson",

  low_colour = "#F7FCF5",

  high_colour = "#006D2C",

  caption_text = paste(
    "Higher Pearson values indicate greater",
    "linear similarity between original and LOGO scores."
  )
)

save_figure(
  p2,
  "Pearson_heatmap"
)

# ============================================================
# 17. Figure 3: Ranking disruption heatmap
# ============================================================

p3 <- make_metric_heatmap(
  metric = "Ranking_disruption",

  plot_title =
    "Gene removal impact across nine scoring methods",

  legend_title = "1 - Spearman",

  low_colour = "#FFF5F0",

  high_colour = "#A50F15",

  caption_text = paste(
    "Higher ranking disruption indicates greater",
    "influence on original cell rankings."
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
# Error bars = descriptive standard deviation.
# ============================================================

gene_plot <- gene_summary

gene_plot$Gene <- factor(
  gene_plot$Gene,
  levels = rev(gene_summary$Gene)
)

gene_plot$Lower <- pmax(
  0,
  gene_plot$Mean_ranking_disruption -
    gene_plot$SD_ranking_disruption
)

gene_plot$Upper <- pmin(
  2,
  gene_plot$Mean_ranking_disruption +
    gene_plot$SD_ranking_disruption
)

p4 <- ggplot(
  gene_plot,

  aes(
    x = Mean_ranking_disruption,
    y = Gene
  )
) +

  geom_col(
    fill = "#C65D57",
    width = 0.65
  ) +

  geom_errorbar(
    aes(
      xmin = Lower,
      xmax = Upper
    ),
    orientation = "y",
    width = 0.18,
    linewidth = 0.8
  ) +

  geom_text(
    aes(
      x = Upper,
      label = sprintf(
        "%.4f",
        Mean_ranking_disruption
      )
    ),
    hjust = -0.2,
    size = 4
  ) +

  scale_x_continuous(
    expand = expansion(
      mult = c(0, 0.2)
    )
  ) +

  labs(
    title = "Overall gene influence across nine methods",

    subtitle = subtitle_text,

    x = "Mean ranking disruption (1 - Spearman)",

    y = "Removed gene",

    caption = paste(
      "Bars represent the mean across nine methods.",
      "Error bars show +/- 1 SD, clipped to the valid metric range.",
      "SD is descriptive, not a confidence interval."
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
# Higher mean Spearman = more stable rankings.
# ============================================================

method_plot <- method_summary

method_plot$Method <- factor(
  method_plot$Method,
  levels = rev(method_summary$Method)
)

lower_axis <- max(
  -1,
  floor(
    (min(method_plot$Mean_Spearman) - 0.02) * 20
  ) / 20
)

lower_axis <- min(
  lower_axis,
  0.95
)

method_plot$Axis_start <- lower_axis

p5 <- ggplot(method_plot) +

  geom_segment(
    aes(
      x = Axis_start,
      xend = Mean_Spearman,
      y = Method,
      yend = Method
    ),
    colour = "grey75",
    linewidth = 1.2
  ) +

  geom_point(
    aes(
      x = Mean_Spearman,
      y = Method
    ),
    colour = "#326B9D",
    size = 4
  ) +

  geom_text(
    aes(
      x = Mean_Spearman,
      y = Method,
      label = sprintf(
        "%.4f",
        Mean_Spearman
      )
    ),
    hjust = -0.2,
    size = 4
  ) +

  scale_x_continuous(
    breaks = pretty(
      c(lower_axis, 1),
      n = 5
    )
  ) +

  coord_cartesian(
    xlim = c(lower_axis, 1.06),
    clip = "off"
  ) +

  labs(
    title = "Preliminary method robustness ranking",

    subtitle = subtitle_text,

    x = "Mean Spearman across six gene removals",

    y = "Scoring method",

    caption = paste0(
      "Higher values indicate greater ranking robustness. ",
      "Zoomed x-axis starts at ",
      sprintf("%.2f", lower_axis),
      ". This is not a final biological performance ranking."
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
# Rank 1 = most influential gene.
# Rank 6 = least influential gene.
# ============================================================

rank_plot <- plot_data

rank_plot$Rank_label <- format(
  rank_plot$Gene_influence_rank,
  trim = TRUE
)

p6 <- ggplot(
  rank_plot,

  aes(
    x = Method,
    y = Removed_gene,
    fill = Gene_influence_rank
  )
) +

  geom_tile(
    colour = "white",
    linewidth = 0.8
  ) +

  geom_text(
    aes(
      label = Rank_label,
      colour = Gene_influence_rank <= 3
    ),
    size = 5
  ) +

  scale_colour_manual(
    values = c(
      "TRUE" = "white",
      "FALSE" = "black"
    ),
    guide = "none"
  ) +

  scale_fill_gradient(
    low = "#A50F15",
    high = "#FFF5F0",
    limits = c(1, 6),
    breaks = 1:6,
    name = "Influence rank"
  ) +

  labs(
    title = "Relative gene influence ranks across methods",

    subtitle = subtitle_text,

    x = "Scoring method",

    y = "Removed gene",

    caption = paste(
      "Rank 1 represents the most influential gene.",
      "Rank 6 represents the least influential gene.",
      "Tied values receive average ranks."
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
  p6,
  "gene_influence_rank_heatmap"
)

# ============================================================
# 21. Figure 7: Method sensitivity boxplot
#
# Distribution of ranking disruption over six genes
# for each method.
# ============================================================

method_boxplot_data <- plot_data

method_boxplot_data$Method <- factor(
  method_boxplot_data$Method,
  levels = rev(method_summary$Method)
)

p7 <- ggplot(
  method_boxplot_data,

  aes(
    x = Ranking_disruption,
    y = Method
  )
) +

  geom_boxplot(
    fill = "#B8D4E8",
    colour = "#326B9D",
    width = 0.6,
    outlier.shape = NA
  ) +

  geom_jitter(
    width = 0,
    height = 0.1,
    size = 2.8,
    alpha = 0.85,
    colour = "#263F55"
  ) +

  labs(
    title = "Method sensitivity to individual gene removal",

    subtitle = subtitle_text,

    x = "Ranking disruption (1 - Spearman)",

    y = "Scoring method",

    caption = paste(
      "Each box contains six gene-removal experiments.",
      "Individual points represent individual removed genes."
    )
  ) +

  thesis_theme

save_figure(
  p7,
  "method_sensitivity_boxplot"
)

# ============================================================
# 22. Figure 8: Gene sensitivity boxplot
#
# Distribution of gene influence across nine methods.
# ============================================================

p8 <- ggplot(
  plot_data,

  aes(
    x = Ranking_disruption,
    y = Removed_gene
  )
) +

  geom_boxplot(
    fill = "#F2C6C2",
    colour = "#A94442",
    width = 0.6,
    outlier.shape = NA
  ) +

  geom_jitter(
    aes(colour = Method),
    width = 0,
    height = 0.12,
    size = 3,
    alpha = 0.9
  ) +

  scale_colour_brewer(
    palette = "Set1"
  ) +

  labs(
    title = "Gene influence variability across scoring methods",

    subtitle = subtitle_text,

    x = "Ranking disruption (1 - Spearman)",

    y = "Removed gene",

    colour = "Scoring method",

    caption = paste(
      "Each box contains nine method-specific",
      "gene influence measurements."
    )
  ) +

  thesis_theme

save_figure(
  p8,
  "gene_sensitivity_boxplot"
)

# ============================================================
# 23. Figure 9: Gene influence agreement heatmap
#
# Spearman correlation across six gene influences
# for each pair of methods.
# ============================================================

agreement_plot <- as.data.frame(
  as.table(influence_agreement),
  stringsAsFactors = FALSE
)

names(agreement_plot) <- c(
  "Method_1",
  "Method_2",
  "Agreement"
)

agreement_plot$Method_1 <- factor(
  agreement_plot$Method_1,
  levels = methods
)

agreement_plot$Method_2 <- factor(
  agreement_plot$Method_2,
  levels = rev(methods)
)

stopifnot(
  nrow(agreement_plot) == 81,

  all(
    is.finite(agreement_plot$Agreement)
  )
)

p9 <- ggplot(
  agreement_plot,

  aes(
    x = Method_1,
    y = Method_2,
    fill = Agreement
  )
) +

  geom_tile(
    colour = "white",
    linewidth = 0.8
  ) +

  geom_text(
    aes(
      label = sprintf(
        "%.3f",
        Agreement
      ),

      colour = abs(Agreement) > 0.6
    ),
    size = 3.7
  ) +

  scale_colour_manual(
    values = c(
      "TRUE" = "white",
      "FALSE" = "black"
    ),
    guide = "none"
  ) +

  scale_fill_gradient2(
    low = "#A50F15",
    mid = "white",
    high = "#08519C",
    midpoint = 0,
    limits = c(-1, 1),
    name = "Spearman"
  ) +

  coord_fixed() +

  labs(
    title = "Agreement of gene influence across scoring methods",

    subtitle = paste(
      "Six genes | Nine methods |",
      "36 unique method pairs"
    ),

    x = "Scoring method",

    y = "Scoring method",

    caption = paste(
      "Correlations compare the six gene influence values.",
      "They do not represent agreement between individual cell scores."
    )
  ) +

  thesis_theme +

  theme(
    panel.grid = element_blank(),

    axis.text.x = element_text(
      angle = 45,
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
    grepl("\\.png$", saved_files)
  ) == 9,

  sum(
    grepl("\\.pdf$", saved_files)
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
# 25. Save combined analysis notes
# ============================================================

notes <- c(
  "Branch B: Biological robustness.",

  "Dataset: WuImmune.",

  paste(
    "Module:",
    module_name
  ),

  paste(
    "Original genes:",
    paste(
      expected_genes,
      collapse = ", "
    )
  ),

  paste(
    "Scoring methods:",
    paste(
      methods,
      collapse = ", "
    )
  ),

  "Six individual gene removals per method.",

  "Nine scoring methods.",

  "54 LOGO experiments.",

  "50,063 cells per experiment.",

  "No expression data or scores recalculated.",

  "All original-score reproducibility checks passed.",

  "Primary robustness metric: Spearman correlation.",

  "Ranking disruption = 1 - Spearman.",

  "Linear disruption = 1 - Pearson.",

  paste(
    "Within-method gene influence ranks are calculated",
    "from descending ranking disruption."
  ),

  "Rank 1 indicates the most influential gene.",

  "Tied values receive average ranks.",

  paste(
    "Overall gene influence rank is calculated",
    "from mean ranking disruption across nine methods."
  ),

  paste(
    "Preliminary method robustness rank is calculated",
    "from descending mean Spearman across six LOGO variants."
  ),

  paste(
    "Methods have equal weight in the",
    "overall gene influence summary."
  ),

  paste(
    "Genes have equal weight in the",
    "preliminary method robustness summary."
  ),

  paste(
    "Gene influence agreement compares",
    "the six gene influence values across methods."
  ),

  "36 unique method pairs evaluated.",

  paste(
    "Gene influence agreement does not measure",
    "agreement of individual cell-level module scores."
  ),

  paste(
    "Standard deviations describe variation",
    "across scoring methods or gene removals."
  ),

  "Standard deviations are not confidence intervals.",

  paste(
    "Raw score differences and RMSE are retained",
    "but not averaged across methods because",
    "their score scales differ."
  ),

  paste(
    "High robustness does not necessarily indicate",
    "high biological annotation accuracy."
  ),

  paste(
    "Large ranking disruption does not independently",
    "establish functional or causal gene importance."
  ),

  paste(
    "Low ranking disruption is not sufficient",
    "evidence for removing a gene from a module."
  ),

  paste(
    "Biological specificity must be evaluated",
    "before considering module refinement."
  ),

  paste(
    "Biological specificity will be evaluated",
    "in script 34d_11."
  ),

  "All previous scoring results remain unchanged."
)

notes_file <- file.path(
  output_dir,
  paste0(prefix, "_analysis_notes.txt")
)

writeLines(
  notes,
  notes_file
)

# ============================================================
# 26. Save runtime information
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

  Original_module_size =
    expected_genes_count,

  LOGO_variants_per_method =
    expected_genes_count,

  Total_LOGO_experiments =
    expected_experiments,

  Cells_per_experiment =
    expected_cells,

  Unique_method_pairs =
    expected_method_pairs,

  Methods_original_scores_verified =
    nrow(verification_summary),

  Mean_gene_influence_agreement =
    mean_agreement,

  Figures = 9,

  PNG_files = 9,

  PDF_files = 9,

  Score_recalculation = FALSE,

  Validation = "PASS",

  Total_runtime_seconds =
    total_seconds
)

save_table(
  runtime_table,
  "runtime"
)

# ============================================================
# 27. Verify numerical output files
# ============================================================

required_outputs <- file.path(
  output_dir,

  paste0(
    prefix,

    c(
      "_all9_comparison.csv",

      "_gene_summary.csv",

      "_method_robustness.csv",

      "_gene_influence_matrix.csv",

      "_influence_agreement.csv",

      "_pairwise_influence_agreement.csv",

      "_verification.csv",

      "_runtime.csv",

      "_analysis_notes.txt"
    )
  )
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
# 28. Identify most and least influential genes
# ============================================================

most_influential <- gene_summary$Gene[
  gene_summary$Mean_ranking_disruption ==
    max(gene_summary$Mean_ranking_disruption)
]

least_influential <- gene_summary$Gene[
  gene_summary$Mean_ranking_disruption ==
    min(gene_summary$Mean_ranking_disruption)
]

most_robust <- method_summary$Method[
  method_summary$Mean_Spearman ==
    max(method_summary$Mean_Spearman)
]

least_robust <- method_summary$Method[
  method_summary$Mean_Spearman ==
    min(method_summary$Mean_Spearman)
]

# ============================================================
# 29. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat("Module:", module_name, "\n")

cat("Methods loaded:", expected_methods, "\n")

cat("Genes evaluated:", expected_genes_count, "\n")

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
  "Original score verification:",
  "PASS for all nine methods\n"
)

cat(
  "Combined experiment validation:",
  "PASS\n"
)

cat(
  "Most influential gene(s):",
  paste(
    most_influential,
    collapse = "; "
  ),
  "\n"
)

cat(
  "Least influential gene(s):",
  paste(
    least_influential,
    collapse = "; "
  ),
  "\n"
)

cat(
  "Most robust method(s) by mean Spearman:",
  paste(
    most_robust,
    collapse = "; "
  ),
  "\n"
)

cat(
  "Least robust method(s) by mean Spearman:",
  paste(
    least_robust,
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
  mean_agreement,
  "\n"
)

cat(
  "Minimum gene influence agreement:",
  min(
    pairwise_agreement$Spearman_gene_influence
  ),
  "\n"
)

cat(
  "Maximum gene influence agreement:",
  max(
    pairwise_agreement$Spearman_gene_influence
  ),
  "\n"
)

cat("Figures generated: 9\n")

cat("PNG files: 9\n")

cat("PDF files: 9\n")

cat("Figure verification: PASS\n")

cat("Output file verification: PASS\n")

cat("Score recalculation: NO\n")

cat("Original scoring results unchanged.\n")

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
  "\nScript 34d_10 completed successfully.\n"
)