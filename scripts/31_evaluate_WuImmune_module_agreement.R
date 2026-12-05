
# ============================================================
# Script 31: Quantitative evaluation of module agreement
#
# Objective:
# Identify the highest-scoring cell type for every module
# and method, and classify agreement across nine methods.
#
# Uses existing scores. No module rescoring.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
})

start_time <- Sys.time()

# ------------------------------------------------------------
# 1. Output directories
# ------------------------------------------------------------

output_dir <- "results/module_agreement"
figure_dir <- "figures/module_agreement"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

save_table <- function(x, filename) {
  write.csv(
    x,
    file.path(output_dir, filename),
    row.names = FALSE
  )
}

cat("\n========================================\n")
cat("WuImmune quantitative module agreement\n")
cat("========================================\n")

# ------------------------------------------------------------
# 2. Load metadata and modules
# ------------------------------------------------------------

cat("\nLoading metadata and modules...\n")

obj <- readRDS(
  "data/WuImmune_reclustered.rds"
)

modules <- readRDS(
  "data/WuImmune_62_modules_available.rds"
)

cell_ids <- colnames(obj)

metadata <- obj@meta.data[
  cell_ids, , drop = FALSE
]

module_names <- names(modules)

annotation_levels <- c(
  "celltype_major",
  "celltype_minor",
  "celltype_subset"
)

stopifnot(
  length(cell_ids) == 50063,
  length(modules) == 62,
  !anyDuplicated(cell_ids),
  !anyDuplicated(module_names),
  identical(rownames(metadata), cell_ids),
  all(annotation_levels %in% colnames(metadata))
)

for (level in annotation_levels) {

  labels <- as.character(metadata[[level]])

  stopifnot(
    !anyNA(labels),
    all(trimws(labels) != "")
  )
}

# Release the expression object.
# Only metadata and existing module scores are needed.

rm(obj)
gc()

# ------------------------------------------------------------
# 3. Define scoring methods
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

cat("\nCells:", length(cell_ids))
cat("\nModules:", length(module_names))
cat("\nMethods:", length(methods), "\n")

# ------------------------------------------------------------
# 4. Record cell populations
# ------------------------------------------------------------

population_counts <- do.call(
  rbind,
  lapply(annotation_levels, function(level) {

    counts <- table(metadata[[level]])

    data.frame(
      Annotation_level = level,
      Cell_type = names(counts),
      Number_of_cells = as.integer(counts)
    )
  })
)

print(population_counts)

save_table(
  population_counts,
  "WuImmune_agreement_population_counts.csv"
)

# ------------------------------------------------------------
# 5. Calculate mean module scores by cell type
# ------------------------------------------------------------

cat("\nCalculating cell-type mean module scores...\n")

mean_results <- list()
result_index <- 1

for (method in methods) {

  cat("\nProcessing:", method, "\n")

  file_path <- paste0(
    "results/WuImmune_",
    method,
    "_scores.rds"
  )

  if (!file.exists(file_path)) {
    stop("Missing file: ", file_path)
  }

  scores <- readRDS(file_path)

  expected_columns <- paste0(
    method,
    "__",
    module_names
  )

  # Verify cell IDs and module names

  stopifnot(
    "cell_id" %in% colnames(scores),
    !anyDuplicated(scores$cell_id),
    setequal(scores$cell_id, cell_ids),
    setequal(
      setdiff(colnames(scores), "cell_id"),
      expected_columns
    )
  )

  # Align scores to metadata

  score_matrix <- as.matrix(
    scores[
      match(cell_ids, scores$cell_id),
      expected_columns,
      drop = FALSE
    ]
  )

  colnames(score_matrix) <- module_names
  rownames(score_matrix) <- cell_ids

  stopifnot(
    is.numeric(score_matrix),
    all(is.finite(score_matrix))
  )

  # Repeat for major, minor and subset annotations

  for (level in annotation_levels) {

    labels <- as.character(metadata[[level]])

    populations <- sort(unique(labels))

    for (population in populations) {

      idx <- which(labels == population)

      # Calculate one mean score for each module
      # across all cells in this population

      mean_scores <- colMeans(
        score_matrix[idx, , drop = FALSE]
      )

      mean_results[[result_index]] <- data.frame(
        Annotation_level = level,
        Method = method,
        Cell_type = population,
        Number_of_cells = length(idx),
        Module = module_names,
        Mean_score = as.numeric(mean_scores)
      )

      result_index <- result_index + 1
    }
  }

  rm(scores, score_matrix)
  gc()
}

mean_scores_all <- do.call(
  rbind,
  mean_results
)

save_table(
  mean_scores_all,
  "WuImmune_all_celltype_mean_module_scores.csv"
)

cat(
  "\nTotal mean score records:",
  nrow(mean_scores_all),
  "\n"
)

# ------------------------------------------------------------
# 6. Identify highest-scoring cell types
# ------------------------------------------------------------

cat("\nIdentifying highest-scoring cell types...\n")

winner_results <- list()
result_index <- 1

for (level in annotation_levels) {

  for (module in module_names) {

    for (method in methods) {

      current <- mean_scores_all[
        mean_scores_all$Annotation_level == level &
        mean_scores_all$Module == module &
        mean_scores_all$Method == method,
        ,
        drop = FALSE
      ]

      stopifnot(nrow(current) >= 2)

      highest_score <- max(current$Mean_score)

      # Detect numerical ties instead of arbitrarily
      # assigning a winning cell type.

      tolerance <- 1e-10 * max(
        1,
        abs(highest_score)
      )

      top_idx <- which(
        abs(current$Mean_score - highest_score) <= tolerance
      )

      top_types <- sort(
        current$Cell_type[top_idx]
      )

      ordered_scores <- sort(
        current$Mean_score,
        decreasing = TRUE
      )

      winner_results[[result_index]] <- data.frame(
        Annotation_level = level,
        Module = module,
        Method = method,
        Highest_scoring_cell_type =
          if (length(top_types) == 1) {
            top_types
          } else {
            NA_character_
          },
        Highest_mean_score = highest_score,
        Second_highest_mean_score = ordered_scores[2],
        Top_score_gap =
          ordered_scores[1] - ordered_scores[2],
        Number_of_tied_cell_types = length(top_types),
        Tied_cell_types = paste(
          top_types,
          collapse = "; "
        ),
        Unique_winner = length(top_types) == 1
      )

      result_index <- result_index + 1
    }
  }
}

winners <- do.call(
  rbind,
  winner_results
)

stopifnot(
  nrow(winners) ==
    length(annotation_levels) *
    length(module_names) *
    length(methods)
)

save_table(
  winners,
  "WuImmune_highest_scoring_celltypes.csv"
)

# Save tied results separately

save_table(
  winners[!winners$Unique_winner, , drop = FALSE],
  "WuImmune_tied_highest_celltypes.csv"
)

# ------------------------------------------------------------
# 7. Classify agreement across nine methods
# ------------------------------------------------------------

cat("\nClassifying module agreement...\n")

agreement_results <- list()
result_index <- 1

for (level in annotation_levels) {

  for (module in module_names) {

    current <- winners[
      winners$Annotation_level == level &
      winners$Module == module,
      ,
      drop = FALSE
    ]

    stopifnot(nrow(current) == 9)

    # Count votes only from methods with a unique winner.
    # Methods with tied winners are reported separately.

    valid_winners <- current$Highest_scoring_cell_type[
      current$Unique_winner
    ]

    votes <- sort(
      table(valid_winners),
      decreasing = TRUE
    )

    max_agreement <- if (length(votes) > 0) {
      as.integer(max(votes))
    } else {
      0L
    }

    consensus_types <- if (length(votes) > 0) {
      names(votes)[votes == max_agreement]
    } else {
      character(0)
    }

    category <- if (max_agreement == 9) {
      "High"
    } else if (max_agreement >= 7) {
      "Intermediate"
    } else {
      "Lower"
    }

    agreeing_methods <- current$Method[
      current$Unique_winner &
      current$Highest_scoring_cell_type %in%
        consensus_types
    ]

    # If multiple cell types share the most votes,
    # do not treat their combined votes as agreement.

    unique_consensus <- length(consensus_types) == 1

    agreement_results[[result_index]] <- data.frame(
      Annotation_level = level,
      Module = module,
      Consensus_cell_type = paste(
        consensus_types,
        collapse = "; "
      ),
      Unique_consensus = unique_consensus,
      Methods_agreeing = max_agreement,
      Total_methods = 9,
      Agreement_percentage =
        100 * max_agreement / 9,
      Agreement_category = category,
      Methods_with_tied_winners =
        sum(!current$Unique_winner),
      Agreeing_methods =
        if (unique_consensus) {
          paste(agreeing_methods, collapse = "; ")
        } else {
          NA_character_
        },
      Vote_distribution = paste(
        paste(names(votes), as.integer(votes), sep = ": "),
        collapse = "; "
      )
    )

    result_index <- result_index + 1
  }
}

agreement <- do.call(
  rbind,
  agreement_results
)

stopifnot(
  nrow(agreement) == 186,
  all(agreement$Methods_agreeing >= 0),
  all(agreement$Methods_agreeing <= 9)
)

save_table(
  agreement,
  "WuImmune_module_agreement_all_levels.csv"
)

# ------------------------------------------------------------
# 8. Create a detailed comparison table
# ------------------------------------------------------------

cat("\nCreating method-by-method comparison tables...\n")

detailed_results <- list()

for (level in annotation_levels) {

  current <- agreement[
    agreement$Annotation_level == level,
    ,
    drop = FALSE
  ]

  for (method in methods) {

    method_winners <- winners[
      winners$Annotation_level == level &
      winners$Method == method,
      ,
      drop = FALSE
    ]

    matched <- method_winners[
      match(current$Module, method_winners$Module),
      ,
      drop = FALSE
    ]

    current[[method]] <- ifelse(
      matched$Unique_winner,
      matched$Highest_scoring_cell_type,
      paste0("TIE: ", matched$Tied_cell_types)
    )
  }

  current <- current[
    order(
      -current$Methods_agreeing,
      current$Module
    ),
    ,
    drop = FALSE
  ]

  detailed_results[[level]] <- current

  save_table(
    current,
    paste0(
      "WuImmune_module_agreement_",
      level,
      ".csv"
    )
  )
}

# ------------------------------------------------------------
# 9. Summarize agreement categories
# ------------------------------------------------------------

categories <- c(
  "High",
  "Intermediate",
  "Lower"
)

summary_results <- list()

for (level in annotation_levels) {

  current <- agreement[
    agreement$Annotation_level == level,
    ,
    drop = FALSE
  ]

  counts <- table(
    factor(
      current$Agreement_category,
      levels = categories
    )
  )

  stopifnot(sum(counts) == 62)

  summary_results[[level]] <- data.frame(
    Annotation_level = level,
    Agreement_category = categories,
    Number_of_modules = as.integer(counts),
    Percentage = 100 * as.integer(counts) / 62
  )
}

agreement_summary <- do.call(
  rbind,
  summary_results
)

save_table(
  agreement_summary,
  "WuImmune_agreement_category_summary.csv"
)

# ------------------------------------------------------------
# 10. Compare agreement across annotation levels
# ------------------------------------------------------------

level_comparison <- data.frame(
  Module = module_names
)

for (level in annotation_levels) {

  current <- agreement[
    agreement$Annotation_level == level,
    ,
    drop = FALSE
  ]

  current <- current[
    match(module_names, current$Module),
    ,
    drop = FALSE
  ]

  level_comparison[[paste0(level, "_votes")]] <-
    current$Methods_agreeing

  level_comparison[[paste0(level, "_category")]] <-
    current$Agreement_category

  level_comparison[[paste0(level, "_consensus")]] <-
    current$Consensus_cell_type
}

save_table(
  level_comparison,
  "WuImmune_annotation_level_comparison.csv"
)

# ------------------------------------------------------------
# 11. Extract primary analysis results
# ------------------------------------------------------------

primary <- detailed_results[["celltype_minor"]]

for (category in categories) {

  save_table(
    primary[
      primary$Agreement_category == category,
      ,
      drop = FALSE
    ],
    paste0(
      "WuImmune_",
      tolower(category),
      "_agreement_modules.csv"
    )
  )
}

# ------------------------------------------------------------
# 12. Create agreement category comparison plot
# ------------------------------------------------------------

plot_matrix <- table(
  factor(
    agreement$Agreement_category,
    levels = categories
  ),
  factor(
    agreement$Annotation_level,
    levels = annotation_levels
  )
)

colnames(plot_matrix) <- c(
  "Major",
  "Minor",
  "Subset"
)

plot_colors <- c(
  "#32845B",
  "#D5A13C",
  "#BE6262"
)

draw_agreement_plot <- function() {

  par(mar = c(5, 5, 4, 2))

  positions <- barplot(
    plot_matrix,
    beside = TRUE,
    col = plot_colors,
    ylim = c(0, 72),
    ylab = "Number of modules",
    main = "Module agreement across annotation levels",
    border = NA
  )

  text(
    x = positions,
    y = plot_matrix,
    labels = plot_matrix,
    pos = 3,
    cex = 0.9
  )

  legend(
    "topright",
    legend = categories,
    fill = plot_colors,
    bty = "n",
    cex = 0.85
  )
}

png(
  file.path(
    figure_dir,
    "WuImmune_module_agreement_categories.png"
  ),
  width = 1800,
  height = 1200,
  res = 180
)

draw_agreement_plot()
dev.off()

pdf(
  file.path(
    figure_dir,
    "WuImmune_module_agreement_categories.pdf"
  ),
  width = 10,
  height = 7
)

draw_agreement_plot()
dev.off()

# ------------------------------------------------------------
# 13. Plot agreement for individual modules
# ------------------------------------------------------------

draw_module_plot <- function() {

  ordered <- primary[
    order(
      primary$Methods_agreeing,
      primary$Module
    ),
    ,
    drop = FALSE
  ]

  colors <- plot_colors[
    match(ordered$Agreement_category, categories)
  ]

  par(mar = c(5, 17, 4, 3))

  positions <- barplot(
    ordered$Methods_agreeing,
    names.arg = ordered$Module,
    horiz = TRUE,
    las = 1,
    col = colors,
    border = NA,
    xlim = c(0, 10),
    cex.names = 0.7,
    xlab = "Number of agreeing methods",
    main = "Module agreement: minor cell types"
  )

  abline(
    v = c(6.5, 8.5),
    lty = 2,
    col = "grey50"
  )

  text(
    ordered$Methods_agreeing + 0.2,
    positions,
    labels = ordered$Methods_agreeing,
    cex = 0.7
  )
}

png(
  file.path(
    figure_dir,
    "WuImmune_individual_module_agreement.png"
  ),
  width = 2000,
  height = 3200,
  res = 180
)

draw_module_plot()
dev.off()

pdf(
  file.path(
    figure_dir,
    "WuImmune_individual_module_agreement.pdf"
  ),
  width = 11,
  height = 18
)

draw_module_plot()
dev.off()

# ------------------------------------------------------------
# 14. Final verification and summary
# ------------------------------------------------------------

elapsed_time <- as.numeric(
  difftime(
    Sys.time(),
    start_time,
    units = "secs"
  )
)

cat("\n========================================\n")
cat("FINAL MODULE AGREEMENT SUMMARY\n")
cat("========================================\n")

print(agreement_summary, row.names = FALSE)

cat("\nPRIMARY ANALYSIS: MINOR CELL TYPES\n")

print(
  primary[
    ,
    c(
      "Module",
      "Consensus_cell_type",
      "Methods_agreeing",
      "Agreement_category"
    )
  ],
  row.names = FALSE
)

cat("\nNumber of cells:", length(cell_ids))
cat("\nNumber of modules:", length(module_names))
cat("\nNumber of methods:", length(methods))
cat("\nAnnotation levels:", length(annotation_levels))
cat("\nHighest-cell-type records:", nrow(winners))
cat("\nModule agreement records:", nrow(agreement))
cat("\nMethods with tied highest scores:",
    sum(!winners$Unique_winner))

cat("\n\nResults saved in:", output_dir)
cat("\nFigures saved in:", figure_dir)
cat("\nRuntime:", round(elapsed_time, 2), "seconds\n")

capture.output(
  agreement_summary,
  primary[
    ,
    c(
      "Module",
      "Consensus_cell_type",
      "Methods_agreeing",
      "Agreement_category"
    )
  ],
  file = file.path(
    output_dir,
    "WuImmune_module_agreement_report.txt"
  )
)

cat("\nNo original scores or modules were modified.\n")
cat("Script 31 completed successfully.\n")
