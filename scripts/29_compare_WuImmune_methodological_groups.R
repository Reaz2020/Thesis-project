
# ============================================================
# Script 29: WuImmune methodological group comparison
#
# Objectives:
# 1. Classify nine scoring methods by scoring principle
# 2. Compare within-group and between-group agreement
# 3. Investigate agreement across immune populations
# 4. Compare literature groups with observed clustering
#
# Uses existing correlation results from Script 28.
# No module rescoring is performed.
# ============================================================

library(ggplot2)

# ------------------------------------------------------------
# 1. Define input and output directories
# ------------------------------------------------------------

input_dir <- "results/nine_methods"

results_dir <- "results/methodological_groups"
figures_dir <- "figures/methodological_groups"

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

# ------------------------------------------------------------
# 2. Load correlation results from Script 28
# ------------------------------------------------------------

input_file <- file.path(
  input_dir,
  "WuImmune_all_population_correlation_summary.csv"
)

if (!file.exists(input_file)) {
  stop("Missing input file: ", input_file)
}

correlations <- read.csv(
  input_file,
  stringsAsFactors = FALSE
)

required_columns <- c(
  "Population",
  "Method1",
  "Method2",
  "Mean_Spearman",
  "SD_Spearman",
  "Mean_Pearson",
  "SD_Pearson",
  "Valid_Spearman_Modules",
  "Valid_Pearson_Modules",
  "Total_Modules"
)

stopifnot(
  all(required_columns %in% colnames(correlations)),
  nrow(correlations) == 216,
  all(correlations$Total_Modules == 62),
  all(correlations$Valid_Spearman_Modules == 62),
  all(correlations$Valid_Pearson_Modules == 62),
  all(is.finite(correlations$Mean_Spearman)),
  all(is.finite(correlations$Mean_Pearson))
)

cat("Correlation results loaded successfully.\n")
cat("Total method-pair rows:", nrow(correlations), "\n")

# ------------------------------------------------------------
# 3. Define methodological groups
# ------------------------------------------------------------

method_groups <- data.frame(

  Method = c(
    "AddModuleScore",
    "VISION",
    "MeanExpr",
    "UCell",
    "AUCell",
    "singscore",
    "JASMINE",
    "GSVA",
    "ssGSEA"
  ),

  Group = c(
    "Expression-based",
    "Expression-based",
    "Expression-based",
    "Rank-based",
    "Rank-based",
    "Rank-based",
    "Hybrid",
    "Enrichment-based",
    "Enrichment-based"
  ),

  stringsAsFactors = FALSE
)

methods <- method_groups$Method

group_lookup <- setNames(
  method_groups$Group,
  method_groups$Method
)

cat("\nMETHODOLOGICAL GROUPS\n")

print(
  method_groups,
  row.names = FALSE
)

write.csv(
  method_groups,
  file.path(
    results_dir,
    "WuImmune_methodological_groups.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 4. Define populations
# ------------------------------------------------------------

populations <- c(
  "All_cells",
  "B_cells",
  "T_cells",
  "CD4_T_cells",
  "Myeloid_cells",
  "NK_cells"
)

stopifnot(
  setequal(
    unique(correlations$Population),
    populations
  ),
  setequal(
    unique(c(
      correlations$Method1,
      correlations$Method2
    )),
    methods
  )
)

# Validate 36 unique method pairs per population

for (population in populations) {

  x <- correlations[
    correlations$Population == population,
    ,
    drop = FALSE
  ]

  pair_keys <- paste(
    pmin(x$Method1, x$Method2),
    pmax(x$Method1, x$Method2),
    sep = "__"
  )

  stopifnot(
    nrow(x) == 36,
    !anyDuplicated(pair_keys),
    all(x$Method1 != x$Method2)
  )
}

# ------------------------------------------------------------
# 5. Assign a methodological group to every method
# ------------------------------------------------------------

correlations$Group1 <- unname(
  group_lookup[correlations$Method1]
)

correlations$Group2 <- unname(
  group_lookup[correlations$Method2]
)

stopifnot(
  !anyNA(correlations$Group1),
  !anyNA(correlations$Group2)
)

# Classify each method pair

correlations$Relationship <- ifelse(
  correlations$Group1 == correlations$Group2,
  "Same group",
  "Different groups"
)

write.csv(
  correlations,
  file.path(
    results_dir,
    "WuImmune_method_pairs_with_groups.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 6. Count same-group and different-group pairs
# ------------------------------------------------------------

full_data <- correlations[
  correlations$Population == "All_cells",
  ,
  drop = FALSE
]

cat("\nMETHOD PAIR COUNTS\n")

print(
  table(full_data$Relationship)
)

stopifnot(
  sum(full_data$Relationship == "Same group") == 7,
  sum(full_data$Relationship == "Different groups") == 29
)

# ------------------------------------------------------------
# 7. Compare same-group and different-group agreement
# ------------------------------------------------------------

group_summary_list <- list()

counter <- 1

for (population in populations) {

  for (relationship in c(
    "Same group",
    "Different groups"
  )) {

    x <- correlations[
      correlations$Population == population &
      correlations$Relationship == relationship,
      ,
      drop = FALSE
    ]

    group_summary_list[[counter]] <- data.frame(

      Population = population,

      Relationship = relationship,

      Number_of_pairs = nrow(x),

      Mean_Spearman = mean(
        x$Mean_Spearman
      ),

      Mean_Pearson = mean(
        x$Mean_Pearson
      ),

      Average_SD_Spearman = mean(
        x$SD_Spearman
      ),

      Average_SD_Pearson = mean(
        x$SD_Pearson
      )
    )

    counter <- counter + 1
  }
}

group_summary <- do.call(
  rbind,
  group_summary_list
)

rownames(group_summary) <- NULL

write.csv(
  group_summary,
  file.path(
    results_dir,
    "WuImmune_within_between_group_summary.csv"
  ),
  row.names = FALSE
)

cat("\nWITHIN-GROUP VS BETWEEN-GROUP AGREEMENT\n")

print(
  group_summary,
  row.names = FALSE
)

# ------------------------------------------------------------
# 8. Calculate agreement differences
# ------------------------------------------------------------

difference_summary <- do.call(
  rbind,

  lapply(
    populations,

    function(population) {

      same <- group_summary[
        group_summary$Population == population &
        group_summary$Relationship == "Same group",
        ,
        drop = FALSE
      ]

      different <- group_summary[
        group_summary$Population == population &
        group_summary$Relationship == "Different groups",
        ,
        drop = FALSE
      ]

      data.frame(

        Population = population,

        Same_group_Spearman =
          same$Mean_Spearman,

        Different_group_Spearman =
          different$Mean_Spearman,

        Spearman_difference =
          same$Mean_Spearman -
          different$Mean_Spearman,

        Same_group_Pearson =
          same$Mean_Pearson,

        Different_group_Pearson =
          different$Mean_Pearson,

        Pearson_difference =
          same$Mean_Pearson -
          different$Mean_Pearson
      )
    }
  )
)

write.csv(
  difference_summary,
  file.path(
    results_dir,
    "WuImmune_group_agreement_differences.csv"
  ),
  row.names = FALSE
)

cat("\nAGREEMENT DIFFERENCES\n")

print(
  difference_summary,
  row.names = FALSE
)

# ------------------------------------------------------------
# 9. Prepare plotting labels
# ------------------------------------------------------------

population_labels <- c(
  All_cells = "All cells",
  B_cells = "B cells",
  T_cells = "T cells",
  CD4_T_cells = "CD4 T cells",
  Myeloid_cells = "Myeloid cells",
  NK_cells = "NK cells"
)

plot_data <- group_summary

plot_data$Population <- factor(
  unname(
    population_labels[plot_data$Population]
  ),
  levels = unname(population_labels)
)

plot_data$Relationship <- factor(
  plot_data$Relationship,
  levels = c(
    "Same group",
    "Different groups"
  )
)

# ------------------------------------------------------------
# 10. Plot same-group vs different-group agreement
# ------------------------------------------------------------

plot_group_agreement <- function(
    metric,
    metric_label
) {

  plot_data$Agreement <- plot_data[[metric]]

  p <- ggplot(
    plot_data,

    aes(
      x = Population,
      y = Agreement,
      fill = Relationship
    )
  ) +

    geom_col(
      position = position_dodge(width = 0.8),
      width = 0.7
    ) +

    geom_text(
      aes(
        label = sprintf("%.3f", Agreement)
      ),
      position = position_dodge(width = 0.8),
      vjust = -0.5,
      size = 3.3
    ) +

    scale_fill_manual(
      values = c(
        "Same group" = "#3975C6",
        "Different groups" = "#E69F00"
      )
    ) +

    scale_y_continuous(
      breaks = seq(-1, 1, by = 0.2)
    ) +

    coord_cartesian(
      ylim = c(
        min(0, plot_data$Agreement),
        1.08
      )
    ) +

    labs(
      title = paste(
        metric_label,
        "agreement by methodological group"
      ),

      subtitle =
        "7 same-group pairs and 29 different-group pairs",

      x = NULL,
      y = paste("Mean", metric_label, "correlation"),
      fill = NULL
    ) +

    theme_minimal(base_size = 12) +

    theme(
      axis.text.x = element_text(
        angle = 30,
        hjust = 1
      ),

      panel.grid.major.x = element_blank(),

      legend.position = "top",

      plot.title = element_text(
        face = "bold"
      )
    )

  filename <- paste0(
    "WuImmune_group_comparison_",
    metric_label
  )

  ggsave(
    file.path(
      figures_dir,
      paste0(filename, ".png")
    ),
    plot = p,
    width = 11,
    height = 6,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(
      figures_dir,
      paste0(filename, ".pdf")
    ),
    plot = p,
    width = 11,
    height = 6,
    bg = "white"
  )
}

plot_group_agreement(
  "Mean_Spearman",
  "Spearman"
)

plot_group_agreement(
  "Mean_Pearson",
  "Pearson"
)

# ------------------------------------------------------------
# 11. Compare individual methodological group combinations
# ------------------------------------------------------------

# Sort group names so that A vs B and B vs A
# are treated as the same group combination.

correlations$Group_A <- pmin(
  correlations$Group1,
  correlations$Group2
)

correlations$Group_B <- pmax(
  correlations$Group1,
  correlations$Group2
)

group_combinations <- aggregate(

  cbind(
    Mean_Spearman,
    Mean_Pearson,
    SD_Spearman,
    SD_Pearson
  ) ~ Population + Group_A + Group_B,

  data = correlations,

  FUN = mean
)

group_pair_counts <- aggregate(
  Method1 ~ Population + Group_A + Group_B,
  data = correlations,
  FUN = length
)

colnames(group_pair_counts)[4] <-
  "Number_of_pairs"

group_combinations <- merge(
  group_combinations,
  group_pair_counts,
  by = c(
    "Population",
    "Group_A",
    "Group_B"
  )
)

write.csv(
  group_combinations,
  file.path(
    results_dir,
    "WuImmune_group_combination_agreement.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 12. Identify strongest and weakest method pairs
# ------------------------------------------------------------

extreme_pairs <- list()

counter <- 1

for (population in populations) {

  x <- correlations[
    correlations$Population == population,
    ,
    drop = FALSE
  ]

  for (metric in c(
    "Mean_Spearman",
    "Mean_Pearson"
  )) {

    strongest <- x[
      which.max(x[[metric]]),
      ,
      drop = FALSE
    ]

    weakest <- x[
      which.min(x[[metric]]),
      ,
      drop = FALSE
    ]

    strongest$Metric <- metric
    strongest$Agreement_type <- "Strongest"

    weakest$Metric <- metric
    weakest$Agreement_type <- "Weakest"

    extreme_pairs[[counter]] <- rbind(
      strongest,
      weakest
    )

    counter <- counter + 1
  }
}

extreme_summary <- do.call(
  rbind,
  extreme_pairs
)

write.csv(
  extreme_summary,
  file.path(
    results_dir,
    "WuImmune_strongest_weakest_pairs.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 13. Hierarchical clustering of the nine methods
# ------------------------------------------------------------

# Use the full-dataset mean correlation matrices.
#
# Distance = 1 - mean correlation
#
# Stronger agreement produces smaller distance.
# Average linkage is used for descriptive clustering.

group_colors <- c(
  "Expression-based" = "#3975C6",
  "Rank-based" = "#009E73",
  "Hybrid" = "#CC79A7",
  "Enrichment-based" = "#E69F00"
)

cluster_methods <- function(
    metric,
    metric_label
) {

  correlation_matrix <- matrix(
    NA_real_,
    nrow = length(methods),
    ncol = length(methods),
    dimnames = list(methods, methods)
  )

  diag(correlation_matrix) <- 1

  for (i in seq_len(nrow(full_data))) {

    method1 <- full_data$Method1[i]
    method2 <- full_data$Method2[i]

    value <- full_data[[metric]][i]

    correlation_matrix[method1, method2] <- value
    correlation_matrix[method2, method1] <- value
  }

  stopifnot(
    all(is.finite(correlation_matrix)),
    isSymmetric(correlation_matrix)
  )

  distance_matrix <- 1 - correlation_matrix

  # Protect against negligible floating-point errors

  distance_matrix[distance_matrix < 0] <- 0

  diag(distance_matrix) <- 0

  hc <- hclust(
    as.dist(distance_matrix),
    method = "average"
  )

  # Save clustering object

  saveRDS(
    hc,
    file.path(
      results_dir,
      paste0(
        "WuImmune_",
        metric_label,
        "_hierarchical_clustering.rds"
      )
    )
  )

  # Save method order from the dendrogram

  ordered_methods <- hc$labels[hc$order]

  cluster_order <- data.frame(
    Position = seq_along(ordered_methods),
    Method = ordered_methods,
    Literature_group = unname(
      group_lookup[ordered_methods]
    )
  )

  write.csv(
    cluster_order,
    file.path(
      results_dir,
      paste0(
        "WuImmune_",
        metric_label,
        "_clustering_order.csv"
      )
    ),
    row.names = FALSE
  )

  # Save dendrogram merge information

  merge_table <- data.frame(
    Step = seq_along(hc$height),
    Left = hc$merge[, 1],
    Right = hc$merge[, 2],
    Height = hc$height
  )

  write.csv(
    merge_table,
    file.path(
      results_dir,
      paste0(
        "WuImmune_",
        metric_label,
        "_clustering_merges.csv"
      )
    ),
    row.names = FALSE
  )

  # Create dendrogram

  draw_dendrogram <- function() {

    par(
      mar = c(10, 5, 5, 2)
    )

    plot(
      hc,
      labels = FALSE,
      hang = -1,

      main = paste(
        metric_label,
        "clustering of scoring methods"
      ),

      sub = "",
      xlab = "",
      ylab = "Distance (1 - mean correlation)"
    )

    label_colors <- unname(
      group_colors[
        group_lookup[ordered_methods]
      ]
    )

    text(
      x = seq_along(ordered_methods),
      y = 0,
      labels = ordered_methods,
      srt = 55,
      adj = 1,
      xpd = NA,
      col = label_colors,
      cex = 0.9
    )

    legend(
      "topright",
      legend = names(group_colors),
      col = group_colors,
      pch = 15,
      bty = "n",
      cex = 0.8
    )
  }

  png(
    file.path(
      figures_dir,
      paste0(
        "WuImmune_",
        metric_label,
        "_dendrogram.png"
      )
    ),
    width = 3000,
    height = 2400,
    res = 300
  )

  draw_dendrogram()
  dev.off()

  pdf(
    file.path(
      figures_dir,
      paste0(
        "WuImmune_",
        metric_label,
        "_dendrogram.pdf"
      )
    ),
    width = 10,
    height = 8
  )

  draw_dendrogram()
  dev.off()

  cat(
    "\n",
    metric_label,
    "clustering order:\n"
  )

  print(
    cluster_order,
    row.names = FALSE
  )
}

cluster_methods(
  "Mean_Spearman",
  "Spearman"
)

cluster_methods(
  "Mean_Pearson",
  "Pearson"
)

# ------------------------------------------------------------
# 14. Final results summary
# ------------------------------------------------------------

cat("\n============================================\n")
cat("METHODOLOGICAL GROUP COMPARISON COMPLETED\n")
cat("============================================\n")

cat("Methods:", length(methods), "\n")

cat(
  "Methodological groups:",
  length(unique(method_groups$Group)),
  "\n"
)

cat("Populations:", length(populations), "\n")
cat("Unique method pairs per population: 36\n")
cat("Same-group pairs per population: 7\n")
cat("Different-group pairs per population: 29\n")
cat("Total method-pair rows:", nrow(correlations), "\n")

cat("\nFINAL GROUP AGREEMENT SUMMARY\n")

print(
  difference_summary,
  row.names = FALSE
)

cat("\nFULL DATASET STRONGEST AND WEAKEST PAIRS\n")

print(
  extreme_summary[
    extreme_summary$Population == "All_cells",
    c(
      "Metric",
      "Agreement_type",
      "Method1",
      "Method2",
      "Relationship",
      "Mean_Spearman",
      "Mean_Pearson"
    )
  ],
  row.names = FALSE
)

cat("\nResults saved to:", results_dir, "\n")
cat("Figures saved to:", figures_dir, "\n")

cat("\nAnalysis completed successfully.\n")
