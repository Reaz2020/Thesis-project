
# ============================================================
# Script 28: WuImmune nine-method correlation analysis
#
# Supervisor-recommended analyses:
# 1. Mean Spearman correlation
# 2. SD Spearman correlation
# 3. Mean Pearson correlation
# 4. SD Pearson correlation
#
# Full dataset and selected immune cell populations
# ============================================================

library(Seurat)
library(ggplot2)

start_time <- Sys.time()

# ------------------------------------------------------------
# 1. Create output directories
# ------------------------------------------------------------

results_dir <- "results/nine_methods"
figures_dir <- "figures/nine_methods"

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
# 2. Load original dataset and modules
# ------------------------------------------------------------

cat("Loading WuImmune dataset...\n")

obj <- readRDS(
  "data/WuImmune_reclustered.rds"
)

modules <- readRDS(
  "data/WuImmune_62_modules_available.rds"
)

cell_ids <- colnames(obj)
module_names <- names(modules)

metadata <- obj@meta.data[
  cell_ids, , drop = FALSE
]

stopifnot(
  length(cell_ids) == 50063,
  length(module_names) == 62,
  !anyDuplicated(cell_ids),
  !anyDuplicated(module_names),
  identical(rownames(metadata), cell_ids),
  all(c("celltype_major", "celltype_minor") %in%
        colnames(metadata))
)

cat("Total cells:", length(cell_ids), "\n")
cat("Total modules:", length(module_names), "\n")

rm(obj, modules)
gc()

# ------------------------------------------------------------
# 3. Define all nine scoring methods
# ------------------------------------------------------------

methods <- c(
  "AddModuleScore",
  "UCell",
  "AUCell",
  "JASMINE",
  "VISION",
  "GSVA",
  "singscore",
  "MeanExpr",
  "ssGSEA"
)

method_pairs <- combn(
  methods,
  2,
  simplify = FALSE
)

cat("Methods:", length(methods), "\n")
cat("Unique method pairs:", length(method_pairs), "\n")

# ------------------------------------------------------------
# 4. Load and align scoring matrices
# ------------------------------------------------------------

score_list <- list()

for (method in methods) {

  cat("Loading scores:", method, "\n")

  file_path <- paste0(
    "results/WuImmune_",
    method,
    "_scores.rds"
  )

  if (!file.exists(file_path)) {
    stop("Missing scoring file: ", file_path)
  }

  scores <- readRDS(file_path)

  expected_columns <- paste0(
    method,
    "__",
    module_names
  )

  stopifnot(
    "cell_id" %in% colnames(scores),
    nrow(scores) == length(cell_ids),
    ncol(scores) == length(module_names) + 1,
    !anyDuplicated(scores$cell_id),
    !anyDuplicated(colnames(scores)),
    setequal(scores$cell_id, cell_ids),
    all(expected_columns %in% colnames(scores))
  )

  # Align cells by cell ID

  cell_index <- match(
    cell_ids,
    scores$cell_id
  )

  # Align columns by module name

  aligned_scores <- as.matrix(
    scores[
      cell_index,
      expected_columns,
      drop = FALSE
    ]
  )

  rownames(aligned_scores) <- cell_ids
  colnames(aligned_scores) <- module_names

  stopifnot(
    is.numeric(aligned_scores),
    all(is.finite(aligned_scores)),
    identical(rownames(aligned_scores), cell_ids),
    identical(colnames(aligned_scores), module_names)
  )

  score_list[[method]] <- aligned_scores

  rm(scores, aligned_scores)
}

gc()

cat("\nAll nine scoring matrices loaded and aligned.\n")

# ------------------------------------------------------------
# 5. Define immune cell populations
# ------------------------------------------------------------

populations <- list(

  All_cells = seq_along(cell_ids),

  B_cells = which(
    metadata$celltype_major == "B-cells"
  ),

  T_cells = which(
    metadata$celltype_major == "T-cells"
  ),

  CD4_T_cells = which(
    metadata$celltype_minor == "T cells CD4+"
  ),

  Myeloid_cells = which(
    metadata$celltype_major == "Myeloid"
  ),

  NK_cells = which(
    metadata$celltype_minor == "NK cells"
  )
)

population_counts <- data.frame(
  Population = names(populations),
  Number_of_cells = lengths(populations)
)

cat("\nPOPULATION COUNTS\n")

print(
  population_counts,
  row.names = FALSE
)

stopifnot(
  all(lengths(populations) >= 3)
)

cat(
  "Missing major annotations:",
  sum(is.na(metadata$celltype_major)),
  "\n"
)

cat(
  "Missing minor annotations:",
  sum(is.na(metadata$celltype_minor)),
  "\n"
)

write.csv(
  population_counts,
  file.path(
    results_dir,
    "WuImmune_population_counts.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 6. Safe mean and standard deviation functions
# ------------------------------------------------------------

safe_mean <- function(x) {

  x <- x[is.finite(x)]

  if (length(x) == 0) {
    return(NA_real_)
  }

  mean(x)
}

safe_sd <- function(x) {

  x <- x[is.finite(x)]

  if (length(x) < 2) {
    return(NA_real_)
  }

  sd(x)
}

# ------------------------------------------------------------
# 7. Calculate module-level correlations
# ------------------------------------------------------------

calculate_correlations <- function(
    population_name,
    cell_index
) {

  cat("\n====================================\n")
  cat("Population:", population_name, "\n")
  cat("Cells:", length(cell_index), "\n")
  cat("====================================\n")

  output <- vector(
    "list",
    length(module_names)
  )

  for (m in seq_along(module_names)) {

    module <- module_names[m]

    # Extract scores for the same module and cells
    # from all nine methods

    module_scores <- vapply(
      methods,
      function(method) {
        score_list[[method]][cell_index, m]
      },
      numeric(length(cell_index))
    )

    colnames(module_scores) <- methods

    # Identify methods with nonconstant scores

    valid_methods <- apply(
      module_scores,
      2,
      function(x) sd(x) > 0
    )

    valid_names <- methods[valid_methods]

    spearman_matrix <- matrix(
      NA_real_,
      nrow = length(methods),
      ncol = length(methods),
      dimnames = list(methods, methods)
    )

    pearson_matrix <- spearman_matrix

    if (length(valid_names) >= 2) {

      valid_scores <- module_scores[
        , valid_names,
        drop = FALSE
      ]

      # Spearman correlation:
      # Agreement between cell rankings

      spearman_matrix[
        valid_names,
        valid_names
      ] <- cor(
        valid_scores,
        method = "spearman"
      )

      # Pearson correlation:
      # Linear association between numerical scores

      pearson_matrix[
        valid_names,
        valid_names
      ] <- cor(
        valid_scores,
        method = "pearson"
      )
    }

    # Store all 36 unique method comparisons

    output[[m]] <- do.call(
      rbind,
      lapply(
        method_pairs,
        function(pair) {

          data.frame(
            Population = population_name,
            Module = module,
            Method1 = pair[1],
            Method2 = pair[2],
            Number_of_cells = length(cell_index),

            Spearman = spearman_matrix[
              pair[1], pair[2]
            ],

            Pearson = pearson_matrix[
              pair[1], pair[2]
            ]
          )
        }
      )
    )

    cat(
      "Module", m,
      "of", length(module_names),
      "|", module,
      "\n"
    )
  }

  result <- do.call(rbind, output)
  rownames(result) <- NULL

  return(result)
}

# ------------------------------------------------------------
# 8. Calculate mean and SD across all 62 modules
# ------------------------------------------------------------

summarize_correlations <- function(correlations) {

  summary_list <- lapply(
    method_pairs,
    function(pair) {

      x <- correlations[
        correlations$Method1 == pair[1] &
        correlations$Method2 == pair[2],
        ,
        drop = FALSE
      ]

      data.frame(
        Population = x$Population[1],
        Method1 = pair[1],
        Method2 = pair[2],
        Number_of_cells = x$Number_of_cells[1],

        Mean_Spearman = safe_mean(
          x$Spearman
        ),

        SD_Spearman = safe_sd(
          x$Spearman
        ),

        Mean_Pearson = safe_mean(
          x$Pearson
        ),

        SD_Pearson = safe_sd(
          x$Pearson
        ),

        Valid_Spearman_Modules = sum(
          is.finite(x$Spearman)
        ),

        Valid_Pearson_Modules = sum(
          is.finite(x$Pearson)
        ),

        Total_Modules = nrow(x)
      )
    }
  )

  result <- do.call(rbind, summary_list)
  rownames(result) <- NULL

  return(result)
}

# ------------------------------------------------------------
# 9. Create symmetric 9 x 9 matrices
# ------------------------------------------------------------

create_matrix <- function(
    summary_data,
    metric,
    cell_index
) {

  mat <- matrix(
    NA_real_,
    nrow = length(methods),
    ncol = length(methods),
    dimnames = list(methods, methods)
  )

  for (i in seq_len(nrow(summary_data))) {

    method1 <- summary_data$Method1[i]
    method2 <- summary_data$Method2[i]

    value <- summary_data[[metric]][i]

    mat[method1, method2] <- value
    mat[method2, method1] <- value
  }

  # Diagonal:
  # Self-correlation = 1
  # SD of self-correlation = 0
  # Only when mathematically defined

  for (method in methods) {

    valid_modules <- sum(
      apply(
        score_list[[method]][
          cell_index, , drop = FALSE
        ],
        2,
        function(x) sd(x) > 0
      )
    )

    if (
      startsWith(metric, "Mean") &&
      valid_modules >= 1
    ) {

      mat[method, method] <- 1

    } else if (
      startsWith(metric, "SD") &&
      valid_modules >= 2
    ) {

      mat[method, method] <- 0
    }
  }

  return(mat)
}

# ------------------------------------------------------------
# 10. Define heatmap plotting function
# ------------------------------------------------------------

plot_heatmap <- function(
    mat,
    population_name,
    metric,
    number_of_cells,
    sd_max
) {

  plot_data <- as.data.frame(
    as.table(mat)
  )

  colnames(plot_data) <- c(
    "Method1",
    "Method2",
    "Value"
  )

  plot_data$Method1 <- factor(
    plot_data$Method1,
    levels = rev(methods)
  )

  plot_data$Method2 <- factor(
    plot_data$Method2,
    levels = methods
  )

  plot_data$Label <- ifelse(
    is.na(plot_data$Value),
    "NA",
    sprintf("%.3f", plot_data$Value)
  )

  population_label <- gsub(
    "_", " ", population_name
  )

  metric_label <- gsub(
    "_", " ", metric
  )

  p <- ggplot(
    plot_data,
    aes(
      x = Method2,
      y = Method1,
      fill = Value
    )
  ) +

    geom_tile(
      color = "white",
      linewidth = 0.6
    ) +

    geom_text(
      aes(label = Label),
      size = 3.4,
      color = "black"
    ) +

    coord_fixed() +

    labs(
      title = paste(
        metric_label,
        "-",
        population_label
      ),

      subtitle = paste0(
        format(
          number_of_cells,
          big.mark = ","
        ),
        " cells | 62 modules | 9 methods"
      ),

      x = NULL,
      y = NULL,
      fill = metric_label
    ) +

    theme_minimal(base_size = 12) +

    theme(
      panel.grid = element_blank(),

      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        color = "black"
      ),

      axis.text.y = element_text(
        color = "black"
      ),

      plot.title = element_text(
        face = "bold",
        size = 15
      ),

      plot.subtitle = element_text(
        size = 11
      ),

      legend.position = "right"
    )

  # Mean correlation heatmaps:
  # Blue = negative
  # White = zero
  # Red = positive

  if (startsWith(metric, "Mean")) {

    p <- p + scale_fill_gradient2(
      low = "#67A9CF",
      mid = "#FFFFFF",
      high = "#EF8A62",
      midpoint = 0,
      limits = c(-1, 1),
      na.value = "grey85"
    )

  } else {

    # SD heatmaps:
    # White = low variability
    # Orange = high variability

    p <- p + scale_fill_gradient(
      low = "#FFFFFF",
      high = "#E66101",
      limits = c(0, sd_max),
      na.value = "grey85"
    )
  }

  output_name <- paste0(
    "WuImmune_",
    population_name,
    "_",
    metric,
    "_heatmap"
  )

  # Save high-resolution PNG

  ggsave(
    filename = file.path(
      figures_dir,
      paste0(output_name, ".png")
    ),
    plot = p,
    width = 10,
    height = 8,
    dpi = 300,
    bg = "white"
  )

  # Save vector PDF

  ggsave(
    filename = file.path(
      figures_dir,
      paste0(output_name, ".pdf")
    ),
    plot = p,
    width = 10,
    height = 8,
    bg = "white"
  )
}

# ------------------------------------------------------------
# 11. Run analysis for every population
# ------------------------------------------------------------

all_correlations <- list()
all_summaries <- list()

for (population_name in names(populations)) {

  cell_index <- populations[[population_name]]

  correlations <- calculate_correlations(
    population_name,
    cell_index
  )

  summary_data <- summarize_correlations(
    correlations
  )

  stopifnot(
    nrow(correlations) ==
      length(method_pairs) * length(module_names),

    nrow(summary_data) ==
      length(method_pairs)
  )

  all_correlations[[population_name]] <-
    correlations

  all_summaries[[population_name]] <-
    summary_data

  # Save individual module correlations

  write.csv(
    correlations,
    file.path(
      results_dir,
      paste0(
        "WuImmune_",
        population_name,
        "_module_correlations.csv"
      )
    ),
    row.names = FALSE
  )

  # Save mean and SD for every method pair

  write.csv(
    summary_data,
    file.path(
      results_dir,
      paste0(
        "WuImmune_",
        population_name,
        "_correlation_summary.csv"
      )
    ),
    row.names = FALSE
  )

  cat(
    "\nCompleted population:",
    population_name,
    "\n"
  )

  cat(
    "Undefined Spearman correlations:",
    sum(is.na(correlations$Spearman)),
    "\n"
  )

  cat(
    "Undefined Pearson correlations:",
    sum(is.na(correlations$Pearson)),
    "\n"
  )
}

# ------------------------------------------------------------
# 12. Combine all population results
# ------------------------------------------------------------

combined_correlations <- do.call(
  rbind,
  all_correlations
)

combined_summary <- do.call(
  rbind,
  all_summaries
)

rownames(combined_correlations) <- NULL
rownames(combined_summary) <- NULL

write.csv(
  combined_correlations,
  file.path(
    results_dir,
    "WuImmune_all_population_module_correlations.csv"
  ),
  row.names = FALSE
)

write.csv(
  combined_summary,
  file.path(
    results_dir,
    "WuImmune_all_population_correlation_summary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 13. Determine common SD heatmap color scale
# ------------------------------------------------------------

sd_values <- c(
  combined_summary$SD_Spearman,
  combined_summary$SD_Pearson
)

sd_values <- sd_values[
  is.finite(sd_values)
]

sd_max <- if (length(sd_values) > 0) {

  max(
    0.1,
    ceiling(max(sd_values) * 10) / 10
  )

} else {

  1
}

cat(
  "\nShared SD color scale: 0 to",
  sd_max,
  "\n"
)

# ------------------------------------------------------------
# 14. Generate four heatmaps for every population
# ------------------------------------------------------------

metrics <- c(
  "Mean_Spearman",
  "SD_Spearman",
  "Mean_Pearson",
  "SD_Pearson"
)

for (population_name in names(populations)) {

  summary_data <- all_summaries[[population_name]]
  cell_index <- populations[[population_name]]

  for (metric in metrics) {

    mat <- create_matrix(
      summary_data,
      metric,
      cell_index
    )

    # Save numerical matrix

    write.csv(
      mat,
      file.path(
        results_dir,
        paste0(
          "WuImmune_",
          population_name,
          "_",
          metric,
          "_matrix.csv"
        )
      ),
      row.names = TRUE
    )

    # Save heatmap

    plot_heatmap(
      mat,
      population_name,
      metric,
      length(cell_index),
      sd_max
    )

    cat(
      "Saved heatmap:",
      population_name,
      metric,
      "\n"
    )
  }
}

# ------------------------------------------------------------
# 15. Summarize overall agreement by population
# ------------------------------------------------------------

population_summary <- do.call(
  rbind,
  lapply(
    names(populations),
    function(population_name) {

      x <- all_summaries[[population_name]]
      y <- all_correlations[[population_name]]

      data.frame(
        Population = population_name,

        Number_of_cells = length(
          populations[[population_name]]
        ),

        Mean_pairwise_Spearman = safe_mean(
          x$Mean_Spearman
        ),

        Mean_pairwise_Pearson = safe_mean(
          x$Mean_Pearson
        ),

        Average_SD_Spearman = safe_mean(
          x$SD_Spearman
        ),

        Average_SD_Pearson = safe_mean(
          x$SD_Pearson
        ),

        Undefined_Spearman = sum(
          is.na(y$Spearman)
        ),

        Undefined_Pearson = sum(
          is.na(y$Pearson)
        )
      )
    }
  )
)

write.csv(
  population_summary,
  file.path(
    results_dir,
    "WuImmune_population_agreement_summary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 16. Save undefined correlations separately
# ------------------------------------------------------------

undefined_correlations <- combined_correlations[
  is.na(combined_correlations$Spearman) |
  is.na(combined_correlations$Pearson),
  ,
  drop = FALSE
]

write.csv(
  undefined_correlations,
  file.path(
    results_dir,
    "WuImmune_undefined_correlations.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 17. Final analysis summary
# ------------------------------------------------------------

elapsed <- as.numeric(
  difftime(
    Sys.time(),
    start_time,
    units = "secs"
  )
)

cat("\n============================================\n")
cat("NINE-METHOD CORRELATION ANALYSIS COMPLETED\n")
cat("============================================\n")

cat("Methods:", length(methods), "\n")
cat("Modules:", length(module_names), "\n")
cat("Method pairs:", length(method_pairs), "\n")
cat("Populations:", length(populations), "\n")

cat(
  "Module-level comparison rows:",
  nrow(combined_correlations),
  "\n"
)

cat(
  "Total attempted correlations:",
  nrow(combined_correlations) * 2,
  "\n"
)

cat(
  "Valid Spearman correlations:",
  sum(is.finite(combined_correlations$Spearman)),
  "\n"
)

cat(
  "Valid Pearson correlations:",
  sum(is.finite(combined_correlations$Pearson)),
  "\n"
)

cat(
  "Undefined Spearman correlations:",
  sum(is.na(combined_correlations$Spearman)),
  "\n"
)

cat(
  "Undefined Pearson correlations:",
  sum(is.na(combined_correlations$Pearson)),
  "\n"
)

cat(
  "Heatmaps:",
  length(populations) * length(metrics),
  "\n"
)

cat("Runtime in seconds:", elapsed, "\n")
cat("Runtime in minutes:", elapsed / 60, "\n")

cat("\nPOPULATION AGREEMENT SUMMARY\n")

print(
  population_summary,
  row.names = FALSE
)

cat("\nFULL DATASET METHOD AGREEMENT\n")

print(
  all_summaries$All_cells[
    order(
      -all_summaries$All_cells$Mean_Spearman
    ),
    ,
    drop = FALSE
  ],
  row.names = FALSE
)

cat("\nResults saved to:", results_dir, "\n")
cat("Figures saved to:", figures_dir, "\n")

cat("\nAnalysis completed successfully.\n")
