# ============================================================
# Script 34d_11
# Biological specificity analysis across nine scoring methods
# Module: Memory_B_cell
# Dataset: WuImmune
# Branch B: Biological robustness
#
# Target population: B cells Memory
# Annotation column: celltype_minor
#
# Original evaluations: 9
# LOGO evaluations: 54
# Total evaluations: 63
#
# Primary metric: AUROC
# Delta AUROC = LOGO AUROC - Original AUROC
#
# No module scores recalculated.
# Original scoring results remain unchanged.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

start_time <- Sys.time()

set.seed(123)

# ============================================================
# 1. Configuration
# ============================================================

module_name <- "Memory_B_cell_module"

prefix <- "WuImmune_Memory_B_cell_LOGO_specificity"

input_prefix <- "WuImmune_LOGO_Memory_B_cell"

annotation_column <- "celltype_minor"

target_population <- "B cells Memory"

expected_cells <- 50063

expected_target_cells <- 2503

expected_other_cells <- 47560

expected_methods <- 9

expected_genes_count <- 6

expected_LOGO_experiments <- 54

expected_total_evaluations <- 63

tolerance <- 1e-10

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

variants <- c(
  "Original",
  expected_genes
)

expression_file <- "data/WuImmune_reclustered.rds"

input_dir <- "results/LOGO/Memory_B_cell"

combined_file <- file.path(
  "results",
  "LOGO",
  "Memory_B_cell_comparison",
  "WuImmune_Memory_B_cell_LOGO_all9_comparison.csv"
)

output_dir <- "results/LOGO/Memory_B_cell_specificity"

figure_dir <- file.path(
  "figures",
  "Leave_out_genes",
  "Memory_B_cell",
  "Biological_specificity"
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

cat("\n===== MEMORY B CELL BIOLOGICAL SPECIFICITY =====\n")

cat("Module:", module_name, "\n")
cat("Annotation column:", annotation_column, "\n")
cat("Target population:", target_population, "\n")
cat("Scoring methods:", expected_methods, "\n")
cat("Expected LOGO experiments:", expected_LOGO_experiments, "\n")
cat("Expected total evaluations:", expected_total_evaluations, "\n")
cat("Start time:", format(start_time), "\n")

# ============================================================
# 2. Output helper
# ============================================================

saved_tables <- character()

save_table <- function(data, suffix) {

  path <- file.path(
    output_dir,
    paste0(prefix, "_", suffix, ".csv")
  )

  write.csv(
    data,
    path,
    row.names = FALSE
  )

  saved_tables <<- c(
    saved_tables,
    path
  )

  cat("Saved:", path, "\n")

  invisible(path)
}

# ============================================================
# 3. Check required input files
# ============================================================

score_files <- setNames(
  file.path(
    input_dir,
    paste0(
      input_prefix,
      "_",
      methods,
      "_scores.rds"
    )
  ),
  methods
)

original_score_files <- setNames(
  file.path(
    "results",
    paste0(
      "WuImmune_",
      methods,
      "_scores.rds"
    )
  ),
  methods
)

required_files <- c(
  expression_file,
  combined_file,
  score_files,
  original_score_files
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0) {

  stop(
    "Missing required input files:\n",
    paste(missing_files, collapse = "\n")
  )
}

stopifnot(
  all(file.info(required_files)$size > 0)
)

cat("\nRequired input files: PASS\n")

# ============================================================
# 4. Load WuImmune annotations
#
# Only metadata is required.
# No expression scores are recalculated.
# ============================================================

cat("\nLoading WuImmune annotations...\n")

wu <- readRDS(expression_file)

metadata <- wu[[]]

cell_ids <- rownames(metadata)

stopifnot(
  nrow(metadata) == expected_cells,

  !is.null(cell_ids),

  !anyNA(cell_ids),

  !anyDuplicated(cell_ids),

  annotation_column %in% names(metadata)
)

annotations <- as.character(
  metadata[[annotation_column]]
)

rm(wu, metadata)

gc()

cat("\n===== AVAILABLE CELL ANNOTATIONS =====\n")

print(
  table(
    annotations,
    useNA = "ifany"
  )
)

stopifnot(
  target_population %in% annotations
)

# ============================================================
# 5. Define target and comparison populations
#
# Positive class:
# B cells Memory
#
# Negative class:
# All other valid annotated cells
#
# Missing or empty annotations are excluded.
# ============================================================

valid_cells <- (
  !is.na(annotations) &
    nzchar(trimws(annotations))
)

evaluation_cells <- cell_ids[valid_cells]

evaluation_annotations <- annotations[valid_cells]

target_labels <- (
  evaluation_annotations == target_population
)

number_target <- sum(target_labels)

number_other <- sum(!target_labels)

number_evaluated <- length(evaluation_cells)

number_excluded <- sum(!valid_cells)

stopifnot(
  number_target == expected_target_cells,

  number_other == expected_other_cells,

  number_evaluated == expected_cells,

  number_excluded == 0,

  number_target + number_other ==
    number_evaluated
)

population_levels <- sort(
  unique(evaluation_annotations)
)

population_counts <- data.frame(
  Population = population_levels,

  Cells = vapply(
    population_levels,
    function(x) {
      sum(evaluation_annotations == x)
    },
    integer(1)
  )
)

population_counts$Group <- ifelse(
  population_counts$Population == target_population,
  "Target",
  "Other"
)

population_counts$Percentage <- (
  population_counts$Cells /
    number_evaluated
) * 100

stopifnot(
  sum(population_counts$Cells) ==
    number_evaluated
)

save_table(
  population_counts,
  "population_counts"
)

cat("\n===== EVALUATION POPULATIONS =====\n")

cat("Annotation:", annotation_column, "\n")
cat("Target population:", target_population, "\n")
cat("Target cells:", number_target, "\n")
cat("Other cells:", number_other, "\n")
cat("Evaluated cells:", number_evaluated, "\n")
cat("Excluded cells:", number_excluded, "\n")

cat("Population validation: PASS\n")

# ============================================================
# 6. AUROC calculation function
#
# Uses the Mann-Whitney U statistic.
#
# Average ranks are assigned to tied scores.
#
# Direction is fixed:
# Higher module score should indicate the target population.
#
# No automatic reversal of AUROC direction.
# ============================================================

calculate_auroc <- function(scores, labels) {

  stopifnot(
    is.numeric(scores),

    is.logical(labels),

    length(scores) == length(labels),

    all(is.finite(scores)),

    !anyNA(labels)
  )

  n_positive <- as.numeric(sum(labels))

  n_negative <- as.numeric(sum(!labels))

  stopifnot(
    n_positive > 0,

    n_negative > 0
  )

  score_ranks <- rank(
    scores,
    ties.method = "average"
  )

  rank_sum_positive <- sum(
    score_ranks[labels]
  )

  u_statistic <- rank_sum_positive -
    n_positive * (n_positive + 1) / 2

  auroc <- u_statistic /
    (n_positive * n_negative)

  stopifnot(
    is.finite(auroc),

    auroc >= -tolerance,

    auroc <= 1 + tolerance
  )

  auroc
}

# ============================================================
# 7. Validate AUROC implementation
# ============================================================

test_labels <- c(
  FALSE,
  FALSE,
  TRUE,
  TRUE
)

perfect_test <- calculate_auroc(
  c(1, 2, 3, 4),
  test_labels
)

reverse_test <- calculate_auroc(
  c(4, 3, 2, 1),
  test_labels
)

tied_test <- calculate_auroc(
  c(1, 1, 1, 1),
  test_labels
)

stopifnot(
  abs(perfect_test - 1) <= tolerance,

  abs(reverse_test - 0) <= tolerance,

  abs(tied_test - 0.5) <= tolerance
)

cat("\n===== AUROC FUNCTION VALIDATION =====\n")

cat("Perfect discrimination:", perfect_test, "\n")
cat("Reversed discrimination:", reverse_test, "\n")
cat("Identical scores:", tied_test, "\n")

cat("AUROC implementation: PASS\n")

# ============================================================
# 8. Prepare evaluation storage
# ============================================================

specificity_list <- list()

population_summary_list <- list()

verification_list <- list()

evaluation_counter <- 0

population_counter <- 0

# ============================================================
# 9. Evaluate all nine scoring methods
# ============================================================

for (current_method in methods) {

  cat(
    "\n===== EVALUATING",
    current_method,
    "=====\n"
  )

  # ----------------------------------------------------------
  # 9A. Load original-score verification
  #
  # Supports both naming conventions used previously:
  # _verification.csv
  # _original_verification.csv
  # ----------------------------------------------------------

  verification_candidates <- file.path(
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

  existing_verification <- verification_candidates[
    file.exists(verification_candidates)
  ]

  if (length(existing_verification) == 0) {

    stop(
      "Missing verification file for ",
      current_method
    )
  }

  previous_verification <- read.csv(
    existing_verification[1],
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  stopifnot(
    nrow(previous_verification) > 0,

    "Module" %in%
      names(previous_verification),

    "Reproducibility" %in%
      names(previous_verification),

    !anyNA(previous_verification$Reproducibility),

    all(
      previous_verification$Reproducibility ==
        "PASS"
    )
  )

  target_verification <- previous_verification[
    previous_verification$Module == module_name,
    ,
    drop = FALSE
  ]

  stopifnot(
    nrow(target_verification) == 1
  )

  cat("Previous original-score verification: PASS\n")

  # ----------------------------------------------------------
  # 9B. Load saved original and LOGO score vectors
  # ----------------------------------------------------------

  score_data <- readRDS(
    score_files[[current_method]]
  )

  reference_data <- readRDS(
    original_score_files[[current_method]]
  )

  stopifnot(
    is.data.frame(score_data),

    is.data.frame(reference_data),

    "cell_id" %in% names(score_data),

    "cell_id" %in% names(reference_data),

    nrow(score_data) == expected_cells,

    nrow(reference_data) == expected_cells,

    !anyNA(score_data$cell_id),

    !anyNA(reference_data$cell_id),

    !anyDuplicated(score_data$cell_id),

    !anyDuplicated(reference_data$cell_id),

    setequal(
      score_data$cell_id,
      cell_ids
    ),

    setequal(
      reference_data$cell_id,
      cell_ids
    )
  )

  score_index <- match(
    cell_ids,
    score_data$cell_id
  )

  reference_index <- match(
    cell_ids,
    reference_data$cell_id
  )

  stopifnot(
    !anyNA(score_index),

    !anyNA(reference_index)
  )

  original_column <- paste0(
    current_method,
    "__",
    module_name
  )

  logo_columns <- paste0(
    current_method,
    "__",
    module_name,
    "__LOGO__",
    expected_genes
  )

  expected_columns <- c(
    original_column,
    logo_columns
  )

  stopifnot(
    all(
      expected_columns %in%
        names(score_data)
    ),

    original_column %in%
      names(reference_data)
  )

  # ----------------------------------------------------------
  # 9C. Independently verify original scores again
  # ----------------------------------------------------------

  original_vector <-
    score_data[[original_column]][score_index]

  reference_vector <-
    reference_data[[original_column]][reference_index]

  stopifnot(
    is.numeric(original_vector),

    is.numeric(reference_vector),

    all(is.finite(original_vector)),

    all(is.finite(reference_vector))
  )

  maximum_difference <- max(
    abs(
      original_vector -
        reference_vector
    )
  )

  spearman_verification <- cor(
    original_vector,
    reference_vector,
    method = "spearman"
  )

  pearson_verification <- cor(
    original_vector,
    reference_vector,
    method = "pearson"
  )

  passed <- (
    maximum_difference <= tolerance &&

      is.finite(spearman_verification) &&

      is.finite(pearson_verification) &&

      abs(spearman_verification - 1) <= tolerance &&

      abs(pearson_verification - 1) <= tolerance
  )

  verification_list[[current_method]] <- data.frame(
    Method = current_method,

    Module = module_name,

    Cells = expected_cells,

    Maximum_absolute_difference =
      maximum_difference,

    Spearman =
      spearman_verification,

    Pearson =
      pearson_verification,

    Tolerance =
      tolerance,

    Reproducibility = ifelse(
      passed,
      "PASS",
      "FAIL"
    )
  )

  if (!passed) {

    save_table(
      do.call(rbind, verification_list),
      "verification"
    )

    stop(
      "Original score verification failed for ",
      current_method
    )
  }

  cat("Independent original-score verification: PASS\n")

  cat(
    "Maximum original score difference:",
    maximum_difference,
    "\n"
  )

  # ----------------------------------------------------------
  # 9D. Evaluate original module and six LOGO variants
  # ----------------------------------------------------------

  for (variant in variants) {

    is_original <- variant == "Original"

    current_column <- if (is_original) {

      original_column

    } else {

      paste0(
        current_method,
        "__",
        module_name,
        "__LOGO__",
        variant
      )
    }

    removed_gene <- if (is_original) {
      NA_character_
    } else {
      variant
    }

    current_module_size <- if (is_original) {
      6L
    } else {
      5L
    }

    full_vector <-
      score_data[[current_column]][score_index]

    stopifnot(
      is.numeric(full_vector),

      length(full_vector) ==
        expected_cells,

      all(is.finite(full_vector))
    )

    current_scores <- full_vector[valid_cells]

    stopifnot(
      length(current_scores) ==
        number_evaluated,

      all(is.finite(current_scores))
    )

    positive_scores <- current_scores[
      target_labels
    ]

    negative_scores <- current_scores[
      !target_labels
    ]

    auroc <- calculate_auroc(
      current_scores,
      target_labels
    )

    rank_biserial <- 2 * auroc - 1

    evaluation_counter <-
      evaluation_counter + 1

    specificity_list[[evaluation_counter]] <-
      data.frame(
        Method = current_method,

        Module = module_name,

        Variant = variant,

        Removed_gene = removed_gene,

        Annotation = annotation_column,

        Target_population = target_population,

        Total_cells = number_evaluated,

        Target_cells = number_target,

        Other_cells = number_other,

        Module_size = current_module_size,

        AUROC = auroc,

        Rank_biserial = rank_biserial,

        Target_mean = mean(positive_scores),

        Other_mean = mean(negative_scores),

        Target_median = median(positive_scores),

        Other_median = median(negative_scores),

        Mean_difference =
          mean(positive_scores) -
          mean(negative_scores),

        Median_difference =
          median(positive_scores) -
          median(negative_scores)
      )

    # --------------------------------------------------------
    # 9E. Summarize scores for each annotated population
    # --------------------------------------------------------

    for (population in population_levels) {

      population_scores <- current_scores[
        evaluation_annotations == population
      ]

      stopifnot(
        length(population_scores) > 0
      )

      population_counter <-
        population_counter + 1

      population_summary_list[[population_counter]] <-
        data.frame(
          Method = current_method,

          Module = module_name,

          Variant = variant,

          Removed_gene = removed_gene,

          Population = population,

          Group = ifelse(
            population == target_population,
            "Target",
            "Other"
          ),

          Cells = length(population_scores),

          Mean_score = mean(population_scores),

          Median_score = median(population_scores),

          SD_score = sd(population_scores)
        )
    }

    cat(
      "Variant:",
      variant,

      "| AUROC:",
      sprintf("%.6f", auroc),

      "| Validation: PASS\n"
    )
  }

  rm(
    score_data,
    reference_data,
    original_vector,
    reference_vector,
    full_vector,
    current_scores,
    positive_scores,
    negative_scores
  )

  gc()

  cat(
    current_method,
    "| All seven evaluations completed.\n"
  )
}

# ============================================================
# 10. Combine and validate original-score verification
# ============================================================

verification <- do.call(
  rbind,
  verification_list
)

rownames(verification) <- NULL

stopifnot(
  nrow(verification) == expected_methods,

  setequal(
    verification$Method,
    methods
  ),

  all(
    verification$Reproducibility == "PASS"
  ),

  all(
    verification$Maximum_absolute_difference <=
      tolerance
  )
)

save_table(
  verification,
  "verification"
)

cat("\n===== ORIGINAL SCORE VERIFICATION =====\n")

print(
  verification,
  row.names = FALSE
)

cat("All nine methods verified: PASS\n")

# ============================================================
# 11. Combine all 63 biological evaluations
# ============================================================

specificity <- do.call(
  rbind,
  specificity_list
)

rownames(specificity) <- NULL

stopifnot(
  nrow(specificity) ==
    expected_total_evaluations,

  !anyDuplicated(
    specificity[, c("Method", "Variant")]
  ),

  setequal(
    specificity$Method,
    methods
  ),

  setequal(
    specificity$Variant,
    variants
  ),

  all(is.finite(specificity$AUROC)),

  all(specificity$AUROC >= 0),

  all(specificity$AUROC <= 1),

  all(
    specificity$Total_cells ==
      expected_cells
  ),

  all(
    specificity$Target_cells ==
      expected_target_cells
  ),

  all(
    specificity$Other_cells ==
      expected_other_cells
  )
)

evaluation_counts <- table(
  specificity$Method,
  specificity$Variant
)

stopifnot(
  identical(
    dim(evaluation_counts),
    c(9L, 7L)
  ),

  all(evaluation_counts == 1)
)

cat("\n===== EVALUATION COUNTS =====\n")

print(evaluation_counts)

cat("\nAll 63 evaluations: PASS\n")

# ============================================================
# 12. Extract original AUROC values
# ============================================================

original_AUROC <- specificity[
  specificity$Variant == "Original",
  ,
  drop = FALSE
]

stopifnot(
  nrow(original_AUROC) == 9,

  !anyDuplicated(original_AUROC$Method),

  all(original_AUROC$Module_size == 6)
)

original_AUROC <- original_AUROC[
  order(-original_AUROC$AUROC),
  ,
  drop = FALSE
]

rownames(original_AUROC) <- NULL

original_AUROC$Original_AUROC_rank <- rank(
  -original_AUROC$AUROC,
  ties.method = "average"
)

save_table(
  original_AUROC,
  "original_AUROC"
)

cat("\n===== ORIGINAL MODULE AUROC =====\n")

print(
  original_AUROC[, c(
    "Method",
    "AUROC",
    "Rank_biserial",
    "Original_AUROC_rank"
  )],
  row.names = FALSE
)

# ============================================================
# 13. Calculate Delta AUROC
#
# Delta AUROC = modified AUROC - original AUROC
#
# Positive = Improved discrimination
# Negative = Reduced discrimination
# Zero = Unchanged
# ============================================================

baseline_index <- match(
  specificity$Method,
  original_AUROC$Method
)

stopifnot(
  !anyNA(baseline_index)
)

specificity$Original_AUROC <-
  original_AUROC$AUROC[baseline_index]

specificity$Delta_AUROC <-
  specificity$AUROC -
  specificity$Original_AUROC

specificity$Direction <- ifelse(
  specificity$Delta_AUROC > tolerance,

  "Improved",

  ifelse(
    specificity$Delta_AUROC < -tolerance,

    "Reduced",

    "Unchanged"
  )
)

stopifnot(
  all(
    abs(
      specificity$Delta_AUROC[
        specificity$Variant == "Original"
      ]
    ) <= tolerance
  )
)

save_table(
  specificity,
  "all63_specificity"
)

logo_comparison <- specificity[
  specificity$Variant != "Original",
  ,
  drop = FALSE
]

stopifnot(
  nrow(logo_comparison) ==
    expected_LOGO_experiments,

  !anyDuplicated(
    logo_comparison[, c(
      "Method",
      "Removed_gene"
    )]
  ),

  setequal(
    logo_comparison$Removed_gene,
    expected_genes
  ),

  all(
    logo_comparison$Module_size == 5
  ),

  all(
    is.finite(
      logo_comparison$Delta_AUROC
    )
  )
)

logo_comparison <- logo_comparison[
  order(
    match(logo_comparison$Method, methods),
    logo_comparison$Delta_AUROC
  ),
  ,
  drop = FALSE
]

rownames(logo_comparison) <- NULL

save_table(
  logo_comparison,
  "all54_LOGO_comparison"
)

cat("\n===== LOGO BIOLOGICAL SPECIFICITY =====\n")

print(
  logo_comparison[, c(
    "Method",
    "Removed_gene",
    "Original_AUROC",
    "AUROC",
    "Delta_AUROC",
    "Direction"
  )],
  row.names = FALSE
)

# ============================================================
# 14. Save population-level score summaries
# ============================================================

population_score_summary <- do.call(
  rbind,
  population_summary_list
)

rownames(population_score_summary) <- NULL

stopifnot(
  nrow(population_score_summary) ==
    expected_total_evaluations *
    length(population_levels),

  !anyDuplicated(
    population_score_summary[, c(
      "Method",
      "Variant",
      "Population"
    )]
  ),

  all(
    is.finite(
      population_score_summary$Mean_score
    )
  ),

  all(
    is.finite(
      population_score_summary$Median_score
    )
  ),

  all(
    is.finite(
      population_score_summary$SD_score
    )
  )
)

population_totals <- aggregate(
  Cells ~ Method + Variant,

  data = population_score_summary,

  FUN = sum
)

stopifnot(
  nrow(population_totals) == 63,

  all(
    population_totals$Cells ==
      expected_cells
  )
)

save_table(
  population_score_summary,
  "population_score_summary"
)

cat("Population score summary: PASS\n")

# ============================================================
# 15. Overall gene specificity summary
#
# Mean Delta AUROC across all nine methods.
#
# Negative mean Delta AUROC:
# Gene removal generally reduces discrimination.
#
# Positive mean Delta AUROC:
# Gene removal generally improves discrimination.
# ============================================================

gene_summary_list <- lapply(
  expected_genes,

  function(gene) {

    d <- logo_comparison[
      logo_comparison$Removed_gene == gene,
      ,
      drop = FALSE
    ]

    stopifnot(
      nrow(d) == expected_methods
    )

    data.frame(
      Gene = gene,

      Number_of_methods = nrow(d),

      Mean_original_AUROC =
        mean(d$Original_AUROC),

      Mean_LOGO_AUROC =
        mean(d$AUROC),

      Mean_delta_AUROC =
        mean(d$Delta_AUROC),

      SD_delta_AUROC =
        sd(d$Delta_AUROC),

      Minimum_delta_AUROC =
        min(d$Delta_AUROC),

      Maximum_delta_AUROC =
        max(d$Delta_AUROC),

      Mean_absolute_delta_AUROC =
        mean(abs(d$Delta_AUROC)),

      Methods_improved =
        sum(d$Direction == "Improved"),

      Methods_reduced =
        sum(d$Direction == "Reduced"),

      Methods_unchanged =
        sum(d$Direction == "Unchanged")
    )
  }
)

gene_summary <- do.call(
  rbind,
  gene_summary_list
)

gene_summary <- gene_summary[
  order(gene_summary$Mean_delta_AUROC),
  ,
  drop = FALSE
]

rownames(gene_summary) <- NULL

gene_summary$Specificity_importance_rank <- rank(
  gene_summary$Mean_delta_AUROC,
  ties.method = "average"
)

stopifnot(
  nrow(gene_summary) == 6,

  all(
    gene_summary$Number_of_methods ==
      expected_methods
  ),

  all(
    gene_summary$Methods_improved +
      gene_summary$Methods_reduced +
      gene_summary$Methods_unchanged ==
      expected_methods
  ),

  max(
    abs(
      gene_summary$Mean_delta_AUROC -
        (
          gene_summary$Mean_LOGO_AUROC -
          gene_summary$Mean_original_AUROC
        )
    )
  ) <= tolerance
)

save_table(
  gene_summary,
  "gene_summary"
)

cat("\n===== OVERALL GENE SPECIFICITY =====\n")

print(
  gene_summary[, c(
    "Gene",
    "Mean_original_AUROC",
    "Mean_LOGO_AUROC",
    "Mean_delta_AUROC",
    "SD_delta_AUROC",
    "Methods_improved",
    "Methods_reduced",
    "Methods_unchanged",
    "Specificity_importance_rank"
  )],
  row.names = FALSE
)

# ============================================================
# 16. Method specificity stability summary
#
# Lower mean absolute Delta AUROC indicates more
# stable biological discrimination after gene removal.
#
# This is different from original biological accuracy.
# ============================================================

method_summary_list <- lapply(
  methods,

  function(current_method) {

    d <- logo_comparison[
      logo_comparison$Method == current_method,
      ,
      drop = FALSE
    ]

    stopifnot(
      nrow(d) == expected_genes_count,

      length(unique(d$Original_AUROC)) == 1
    )

    worst_removal <- d$Removed_gene[
      d$Delta_AUROC ==
        min(d$Delta_AUROC)
    ]

    best_removal <- d$Removed_gene[
      d$Delta_AUROC ==
        max(d$Delta_AUROC)
    ]

    data.frame(
      Method = current_method,

      Number_of_LOGO_variants =
        nrow(d),

      Original_AUROC =
        unique(d$Original_AUROC),

      Mean_LOGO_AUROC =
        mean(d$AUROC),

      Mean_delta_AUROC =
        mean(d$Delta_AUROC),

      SD_delta_AUROC =
        sd(d$Delta_AUROC),

      Mean_absolute_delta_AUROC =
        mean(abs(d$Delta_AUROC)),

      Minimum_LOGO_AUROC =
        min(d$AUROC),

      Maximum_LOGO_AUROC =
        max(d$AUROC),

      Methods_variants_improved =
        sum(d$Direction == "Improved"),

      Methods_variants_reduced =
        sum(d$Direction == "Reduced"),

      Methods_variants_unchanged =
        sum(d$Direction == "Unchanged"),

      Most_damaging_removal =
        paste(
          worst_removal,
          collapse = "; "
        ),

      Best_removal =
        paste(
          best_removal,
          collapse = "; "
        )
    )
  }
)

method_summary <- do.call(
  rbind,
  method_summary_list
)

method_summary$Specificity_stability_rank <- rank(
  method_summary$Mean_absolute_delta_AUROC,
  ties.method = "average"
)

method_summary <- method_summary[
  order(
    method_summary$Specificity_stability_rank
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
    method_summary$Methods_variants_improved +
      method_summary$Methods_variants_reduced +
      method_summary$Methods_variants_unchanged ==
      expected_genes_count
  )
)

save_table(
  method_summary,
  "method_summary"
)

cat("\n===== METHOD SPECIFICITY STABILITY =====\n")

print(
  method_summary[, c(
    "Method",
    "Original_AUROC",
    "Mean_LOGO_AUROC",
    "Mean_delta_AUROC",
    "Mean_absolute_delta_AUROC",
    "Most_damaging_removal",
    "Specificity_stability_rank"
  )],
  row.names = FALSE
)

# ============================================================
# 17. Load combined ranking robustness results
#
# Produced by Script 34d_10.
# ============================================================

ranking_results <- read.csv(
  combined_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_ranking_columns <- c(
  "Method",
  "Module",
  "Removed_gene",
  "Spearman",
  "Pearson",
  "Ranking_disruption",
  "Gene_influence_rank"
)

stopifnot(
  nrow(ranking_results) ==
    expected_LOGO_experiments,

  all(
    required_ranking_columns %in%
      names(ranking_results)
  ),

  all(
    ranking_results$Module ==
      module_name
  ),

  !anyDuplicated(
    ranking_results[, c(
      "Method",
      "Removed_gene"
    )]
  ),

  setequal(
    ranking_results$Method,
    methods
  ),

  setequal(
    ranking_results$Removed_gene,
    expected_genes
  )
)

stopifnot(
  all(
    is.finite(
      as.matrix(
        ranking_results[, c(
          "Spearman",
          "Pearson",
          "Ranking_disruption",
          "Gene_influence_rank"
        )]
      )
    )
  ),

  max(
    abs(
      ranking_results$Ranking_disruption -
        (1 - ranking_results$Spearman)
    )
  ) <= tolerance
)

cat("\nCombined ranking robustness input: PASS\n")

# ============================================================
# 18. Integrate ranking robustness and biological specificity
#
# Ranking disruption:
# 1 - Spearman
#
# AUROC loss:
# Original AUROC - LOGO AUROC
#
# Positive AUROC loss = poorer discrimination.
# Negative AUROC loss = improved discrimination.
# ============================================================

ranking_subset <- ranking_results[, c(
  "Method",
  "Removed_gene",
  "Spearman",
  "Pearson",
  "Ranking_disruption",
  "Gene_influence_rank"
)]

ranking_specificity <- merge(
  logo_comparison,

  ranking_subset,

  by = c(
    "Method",
    "Removed_gene"
  ),

  all = FALSE,

  sort = FALSE
)

stopifnot(
  nrow(ranking_specificity) ==
    expected_LOGO_experiments,

  !anyDuplicated(
    ranking_specificity[, c(
      "Method",
      "Removed_gene"
    )]
  )
)

ranking_specificity$AUROC_loss <-
  -ranking_specificity$Delta_AUROC

ranking_specificity <-
  ranking_specificity[
    order(
      match(
        ranking_specificity$Method,
        methods
      ),

      ranking_specificity$Gene_influence_rank
    ),
    ,
    drop = FALSE
  ]

rownames(ranking_specificity) <- NULL

save_table(
  ranking_specificity,
  "ranking_specificity_comparison"
)

cat("\nRanking-specificity integration: PASS\n")

# ============================================================
# 19. Visualization configuration
# ============================================================

method_levels <- original_AUROC$Method

gene_levels <- gene_summary$Gene

variant_levels <- c(
  "Original",
  gene_levels
)

subtitle_text <- paste(
  "Memory B cell module |",
  "9 scoring methods |",
  "2,503 target cells |",
  "47,560 other cells"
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

    strip.text = element_text(
      face = "bold"
    ),

    plot.margin = margin(
      15, 25, 15, 15
    )
  )

saved_figures <- character()

# ============================================================
# 20. Save PNG and PDF helper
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

  saved_figures <<- c(
    saved_figures,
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
# 21. Figure 1: Original module AUROC
#
# Higher AUROC indicates better discrimination of
# annotated memory B cells from other cells.
# ============================================================

original_plot <- original_AUROC

original_plot$Method <- factor(
  original_plot$Method,

  levels = rev(
    original_AUROC$Method
  )
)

p1 <- ggplot(
  original_plot,

  aes(
    x = AUROC,
    y = Method
  )
) +

  geom_col(
    fill = "#326B9D",
    width = 0.65
  ) +

  geom_vline(
    xintercept = 0.5,

    linetype = "dashed",

    colour = "grey40"
  ) +

  geom_text(
    aes(
      label = sprintf("%.4f", AUROC)
    ),

    hjust = -0.15,

    size = 4
  ) +

  scale_x_continuous(
    breaks = seq(0, 1, 0.2),

    limits = c(0, 1.08)
  ) +

  labs(
    title = "Original Memory B cell module discrimination",

    subtitle = subtitle_text,

    x = "AUROC",

    y = "Scoring method",

    caption = paste(
      "Dashed line indicates AUROC = 0.5.",
      "Higher scores are expected in annotated memory B cells."
    )
  ) +

  thesis_theme

save_figure(
  p1,
  "original_AUROC"
)

# ============================================================
# 22. Figure 2: AUROC heatmap
#
# Original module and all six gene-removal variants.
# ============================================================

auroc_heatmap <- specificity

auroc_heatmap$Method <- factor(
  auroc_heatmap$Method,

  levels = method_levels
)

auroc_heatmap$Variant <- factor(
  auroc_heatmap$Variant,

  levels = rev(variant_levels)
)

auroc_range <- range(
  auroc_heatmap$AUROC
)

auroc_midpoint <- mean(
  auroc_range
)

p2 <- ggplot(
  auroc_heatmap,

  aes(
    x = Method,
    y = Variant,
    fill = AUROC
  )
) +

  geom_tile(
    colour = "white",

    linewidth = 0.8
  ) +

  geom_text(
    aes(
      label = sprintf("%.4f", AUROC),

      colour = AUROC > auroc_midpoint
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
    low = "#F7FBFF",

    high = "#08519C",

    limits = auroc_range,

    name = "AUROC"
  ) +

  labs(
    title = "Biological specificity of original and LOGO modules",

    subtitle = subtitle_text,

    x = "Scoring method",

    y = "Module variant / removed gene",

    caption = paste(
      "All AUROC values use the same",
      "one-versus-rest reference annotations."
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
  p2,

  "AUROC_heatmap",

  width = 12,

  height = 9
)

# ============================================================
# 23. Figure 3: Delta AUROC heatmap
#
# Red = reduced discrimination
# Blue = improved discrimination
# White = approximately unchanged
# ============================================================

delta_heatmap <- logo_comparison

delta_heatmap$Method <- factor(
  delta_heatmap$Method,

  levels = method_levels
)

delta_heatmap$Removed_gene <- factor(
  delta_heatmap$Removed_gene,

  levels = rev(gene_levels)
)

delta_limit <- max(
  abs(delta_heatmap$Delta_AUROC)
)

delta_limit <- max(
  delta_limit,
  tolerance
)

p3 <- ggplot(
  delta_heatmap,

  aes(
    x = Method,
    y = Removed_gene,
    fill = Delta_AUROC
  )
) +

  geom_tile(
    colour = "white",

    linewidth = 0.8
  ) +

  geom_text(
    aes(
      label = sprintf(
        "%+.4f",
        Delta_AUROC
      ),

      colour = abs(Delta_AUROC) >
        0.55 * delta_limit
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
      -delta_limit,
      delta_limit
    ),

    name = "Delta AUROC"
  ) +

  labs(
    title = "Effect of individual gene removal on biological specificity",

    subtitle = subtitle_text,

    x = "Scoring method",

    y = "Removed gene",

    caption = paste(
      "Delta AUROC = LOGO AUROC - original AUROC.",
      "Negative values indicate reduced discrimination."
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
  p3,

  "delta_AUROC_heatmap",

  width = 12,

  height = 9
)

# ============================================================
# 24. Figure 4: Overall gene specificity
#
# Mean Delta AUROC across nine methods.
# Error bars show descriptive +/- 1 SD.
# ============================================================

gene_plot <- gene_summary

gene_plot$Gene <- factor(
  gene_plot$Gene,

  levels = rev(
    gene_summary$Gene
  )
)

gene_plot$Lower <-
  gene_plot$Mean_delta_AUROC -
  gene_plot$SD_delta_AUROC

gene_plot$Upper <-
  gene_plot$Mean_delta_AUROC +
  gene_plot$SD_delta_AUROC

gene_plot$Direction <- ifelse(
  gene_plot$Mean_delta_AUROC > tolerance,

  "Improved",

  ifelse(
    gene_plot$Mean_delta_AUROC < -tolerance,

    "Reduced",

    "Unchanged"
  )
)

gene_plot$Label_position <- ifelse(
  gene_plot$Mean_delta_AUROC >= 0,

  gene_plot$Upper,

  gene_plot$Lower
)

gene_plot$Label_justification <- ifelse(
  gene_plot$Mean_delta_AUROC >= 0,

  -0.15,

  1.15
)

p4 <- ggplot(
  gene_plot,

  aes(
    x = Mean_delta_AUROC,

    y = Gene,

    fill = Direction
  )
) +

  geom_col(
    width = 0.65
  ) +

  geom_errorbar(
    aes(
      xmin = Lower,
      xmax = Upper
    ),

    orientation = "y",

    width = 0.18
  ) +

  geom_vline(
    xintercept = 0,

    colour = "grey40"
  ) +

  geom_text(
    aes(
      x = Label_position,

      label = sprintf(
        "%+.4f",
        Mean_delta_AUROC
      ),

      hjust = Label_justification
    ),

    size = 4
  ) +

  scale_fill_manual(
    values = c(
      Improved = "#326B9D",

      Reduced = "#C65D57",

      Unchanged = "#999999"
    )
  ) +

  scale_x_continuous(
    expand = expansion(
      mult = c(0.25, 0.25)
    )
  ) +

  labs(
    title = "Overall biological influence of individual genes",

    subtitle = subtitle_text,

    x = "Mean Delta AUROC across nine methods",

    y = "Removed gene",

    caption = paste(
      "Error bars show +/- 1 SD across scoring methods.",
      "They describe variation, not confidence intervals."
    )
  ) +

  thesis_theme

save_figure(
  p4,
  "overall_gene_specificity"
)

# ============================================================
# 25. Figure 5: Method specificity stability
#
# Lower mean absolute Delta AUROC = greater stability
# of biological discrimination.
# ============================================================

method_plot <- method_summary

method_plot$Method <- factor(
  method_plot$Method,

  levels = rev(
    method_summary$Method
  )
)

p5 <- ggplot(
  method_plot,

  aes(
    x = Mean_absolute_delta_AUROC,

    y = Method
  )
) +

  geom_col(
    fill = "#26835B",

    width = 0.65
  ) +

  geom_text(
    aes(
      label = sprintf(
        "%.5f",
        Mean_absolute_delta_AUROC
      )
    ),

    hjust = -0.15,

    size = 4
  ) +

  scale_x_continuous(
    expand = expansion(
      mult = c(0, 0.25)
    )
  ) +

  labs(
    title = "Stability of biological specificity across methods",

    subtitle = subtitle_text,

    x = "Mean absolute Delta AUROC",

    y = "Scoring method",

    caption = paste(
      "Lower values indicate smaller changes in discrimination.",
      "This does not necessarily indicate higher original AUROC."
    )
  ) +

  thesis_theme

save_figure(
  p5,
  "method_specificity_stability"
)

# ============================================================
# 26. Figure 6: Original versus LOGO AUROC
#
# One panel per method.
# Dashed line represents original AUROC.
# All panels use the same AUROC scale.
# ============================================================

original_logo_plot <- logo_comparison

original_logo_plot$Method <- factor(
  original_logo_plot$Method,

  levels = method_levels
)

original_logo_plot$Removed_gene <- factor(
  original_logo_plot$Removed_gene,

  levels = rev(gene_levels)
)

baseline_plot <- original_AUROC

baseline_plot$Method <- factor(
  baseline_plot$Method,

  levels = method_levels
)

p6 <- ggplot(
  original_logo_plot,

  aes(
    x = AUROC,

    y = Removed_gene,

    colour = Direction
  )
) +

  geom_vline(
    data = baseline_plot,

    aes(
      xintercept = AUROC
    ),

    linetype = "dashed",

    colour = "grey35"
  ) +

  geom_segment(
    aes(
      x = Original_AUROC,

      xend = AUROC,

      yend = Removed_gene
    ),

    linewidth = 1
  ) +

  geom_point(
    size = 3
  ) +

  scale_colour_manual(
    values = c(
      Improved = "#326B9D",

      Reduced = "#C65D57",

      Unchanged = "#999999"
    )
  ) +

  scale_x_continuous(
    limits = c(0, 1),

    breaks = seq(0, 1, 0.25)
  ) +

  facet_wrap(
    ~ Method,

    ncol = 3
  ) +

  labs(
    title = "Original versus LOGO biological discrimination",

    subtitle = subtitle_text,

    x = "AUROC",

    y = "Removed gene",

    colour = "Effect",

    caption = paste(
      "Dashed lines show each method's original AUROC.",
      "Points show AUROC after individual gene removal."
    )
  ) +

  thesis_theme +

  theme(
    legend.position = "bottom"
  )

save_figure(
  p6,

  "original_vs_LOGO_AUROC",

  width = 12,

  height = 11
)

# ============================================================
# 27. Figure 7: Ranking disruption versus AUROC loss
#
# X-axis:
# 1 - Spearman
#
# Y-axis:
# Original AUROC - modified AUROC
#
# Positive AUROC loss indicates reduced discrimination.
# ============================================================

ranking_plot <- ranking_specificity

ranking_plot$Method <- factor(
  ranking_plot$Method,

  levels = methods
)

p7 <- ggplot(
  ranking_plot,

  aes(
    x = Ranking_disruption,

    y = AUROC_loss,

    colour = Removed_gene
  )
) +

  geom_hline(
    yintercept = 0,

    colour = "grey50",

    linetype = "dashed"
  ) +

  geom_point(
    size = 3.4,

    alpha = 0.9
  ) +

  scale_colour_brewer(
    palette = "Dark2"
  ) +

  facet_wrap(
    ~ Method,

    ncol = 3
  ) +

  labs(
    title = "Relationship between ranking disruption and biological specificity",

    subtitle = subtitle_text,

    x = "Ranking disruption (1 - Spearman)",

    y = "AUROC loss (original - LOGO)",

    colour = "Removed gene",

    caption = paste(
      "Ranking disruption and biological discrimination",
      "measure different aspects of robustness.",
      "Negative AUROC loss indicates improvement."
    )
  ) +

  thesis_theme +

  theme(
    legend.position = "bottom"
  )

save_figure(
  p7,

  "ranking_vs_specificity",

  width = 13,

  height = 10
)

# ============================================================
# 28. Figure 8: Population score heatmap
#
# Standardize population median scores independently
# within each method and variant.
#
# This permits visualization of relative enrichment
# patterns without directly comparing raw score scales.
#
# Numerical AUROC calculations remain unchanged.
# ============================================================

population_plot <- population_score_summary

standardize_medians <- function(x) {

  current_sd <- sd(x)

  if (
    !is.finite(current_sd) ||
    current_sd <= tolerance
  ) {

    return(
      rep(0, length(x))
    )
  }

  (
    x - mean(x)
  ) / current_sd
}

population_plot$Standardized_median <- ave(
  population_plot$Median_score,

  population_plot$Method,

  population_plot$Variant,

  FUN = standardize_medians
)

stopifnot(
  all(
    is.finite(
      population_plot$Standardized_median
    )
  )
)

ordered_populations <- c(
  target_population,

  setdiff(
    population_levels,
    target_population
  )
)

population_plot$Population <- factor(
  population_plot$Population,

  levels = rev(
    ordered_populations
  )
)

population_plot$Variant <- factor(
  population_plot$Variant,

  levels = variant_levels
)

population_plot$Method <- factor(
  population_plot$Method,

  levels = methods
)

population_colour_limit <- max(
  abs(
    population_plot$Standardized_median
  )
)

population_colour_limit <- max(
  population_colour_limit,
  tolerance
)

p8 <- ggplot(
  population_plot,

  aes(
    x = Variant,

    y = Population,

    fill = Standardized_median
  )
) +

  geom_tile(
    colour = "white",

    linewidth = 0.4
  ) +

  geom_text(
    aes(
      label = sprintf(
        "%.1f",
        Standardized_median
      ),

      colour = abs(
        Standardized_median
      ) > 0.55 * population_colour_limit
    ),

    size = 2.7
  ) +

  scale_colour_manual(
    values = c(
      "TRUE" = "white",

      "FALSE" = "black"
    ),

    guide = "none"
  ) +

  scale_fill_gradient2(
    low = "#2166AC",

    mid = "white",

    high = "#B2182B",

    midpoint = 0,

    limits = c(
      -population_colour_limit,

      population_colour_limit
    ),

    name = "Standardized\nmedian"
  ) +

  facet_wrap(
    ~ Method,

    ncol = 3
  ) +

  labs(
    title = "Relative module enrichment across annotated cell populations",

    subtitle = paste(
      "Original and six LOGO variants",
      "for each of the nine methods"
    ),

    x = "Module variant / removed gene",

    y = "Annotated cell population",

    caption = paste(
      "Population medians are standardized within",
      "each method and variant across cell populations.",
      "This transformation is for visualization only."
    )
  ) +

  thesis_theme +

  theme(
    panel.grid = element_blank(),

    axis.text.x = element_text(
      angle = 45,

      hjust = 1,

      size = 9
    ),

    axis.text.y = element_text(
      size = 9
    )
  )

save_figure(
  p8,

  "population_score_heatmap",

  width = 19,

  height = 13
)

# ============================================================
# 29. Figure 9: Gene specificity boxplot
#
# Each gene has nine Delta AUROC observations.
# Each observation corresponds to one scoring method.
# ============================================================

gene_boxplot <- logo_comparison

gene_boxplot$Removed_gene <- factor(
  gene_boxplot$Removed_gene,

  levels = rev(gene_levels)
)

gene_boxplot$Method <- factor(
  gene_boxplot$Method,

  levels = methods
)

p9 <- ggplot(
  gene_boxplot,

  aes(
    x = Delta_AUROC,

    y = Removed_gene
  )
) +

  geom_vline(
    xintercept = 0,

    colour = "grey50",

    linetype = "dashed"
  ) +

  geom_boxplot(
    fill = "#DCE7F1",

    colour = "#326B9D",

    width = 0.6,

    outlier.shape = NA
  ) +

  geom_jitter(
    aes(
      colour = Method
    ),

    width = 0,

    height = 0.12,

    size = 3,

    alpha = 0.9
  ) +

  scale_colour_brewer(
    palette = "Set1"
  ) +

  labs(
    title = "Consistency of biological gene influence across methods",

    subtitle = subtitle_text,

    x = "Delta AUROC",

    y = "Removed gene",

    colour = "Scoring method",

    caption = paste(
      "Each box contains nine method-specific evaluations.",
      "Negative values represent reduced discrimination after removal."
    )
  ) +

  thesis_theme

save_figure(
  p9,
  "gene_specificity_boxplot"
)

# ============================================================
# 30. Verify generated figures
# ============================================================

stopifnot(
  length(saved_figures) == 18,

  !anyDuplicated(saved_figures),

  sum(
    grepl("\\.png$", saved_figures)
  ) == 9,

  sum(
    grepl("\\.pdf$", saved_figures)
  ) == 9,

  all(file.exists(saved_figures)),

  all(
    file.info(saved_figures)$size > 0
  )
)

cat("\nFigure verification: PASS\n")

# ============================================================
# 31. Identify main descriptive results
# ============================================================

best_original_method <- original_AUROC$Method[
  original_AUROC$AUROC ==
    max(original_AUROC$AUROC)
]

most_damaging_gene <- gene_summary$Gene[
  gene_summary$Mean_delta_AUROC ==
    min(gene_summary$Mean_delta_AUROC)
]

best_removal_gene <- gene_summary$Gene[
  gene_summary$Mean_delta_AUROC ==
    max(gene_summary$Mean_delta_AUROC)
]

most_stable_method <- method_summary$Method[
  method_summary$Mean_absolute_delta_AUROC ==
    min(
      method_summary$Mean_absolute_delta_AUROC
    )
]

mean_original_AUROC <- mean(
  original_AUROC$AUROC
)

mean_LOGO_AUROC <- mean(
  logo_comparison$AUROC
)

total_improved <- sum(
  logo_comparison$Direction == "Improved"
)

total_reduced <- sum(
  logo_comparison$Direction == "Reduced"
)

total_unchanged <- sum(
  logo_comparison$Direction == "Unchanged"
)

stopifnot(
  total_improved +
    total_reduced +
    total_unchanged ==
    expected_LOGO_experiments
)

# ============================================================
# 32. Save methodological notes
# ============================================================

notes <- c(
  "Branch B: Biological robustness.",

  "Dataset: WuImmune.",

  paste(
    "Module:",
    module_name
  ),

  paste(
    "Reference annotation:",
    annotation_column
  ),

  paste(
    "Target population:",
    target_population
  ),

  paste(
    "Target cells:",
    number_target
  ),

  paste(
    "Other annotated cells:",
    number_other
  ),

  paste(
    "Total evaluated cells:",
    number_evaluated
  ),

  paste(
    "Excluded cells:",
    number_excluded
  ),

  "Original module size: 6.",

  "LOGO module size: 5.",

  "Nine scoring methods.",

  "Nine original module evaluations.",

  "54 LOGO evaluations.",

  "63 total biological specificity evaluations.",

  "No expression data or module scores recalculated.",

  "Cell identifiers explicitly matched across datasets and score files.",

  "Original module scores independently verified for all nine methods.",

  paste(
    "Original score verification tolerance:",
    tolerance
  ),

  "One-versus-rest biological discrimination evaluation.",

  "Positive class: B cells Memory.",

  "Negative class: all other annotated cells.",

  "Primary biological specificity metric: AUROC.",

  "AUROC calculated using the Mann-Whitney U statistic.",

  "Tied scores assigned average ranks.",

  "AUROC direction fixed so higher scores indicate the target class.",

  "AUROC below 0.5 is retained and not automatically reversed.",

  "Rank-biserial correlation = 2 * AUROC - 1.",

  "Delta AUROC = LOGO AUROC - original AUROC.",

  "Positive Delta AUROC indicates improved discrimination.",

  "Negative Delta AUROC indicates reduced discrimination.",

  paste(
    "Changes within the numerical tolerance",
    "are classified as unchanged."
  ),

  paste(
    "Overall gene specificity is summarized",
    "using mean Delta AUROC across nine methods."
  ),

  paste(
    "Specificity importance rank is based",
    "on ascending mean Delta AUROC."
  ),

  paste(
    "Method specificity stability is summarized",
    "using mean absolute Delta AUROC."
  ),

  paste(
    "Smaller mean absolute Delta AUROC",
    "indicates greater stability of discrimination."
  ),

  "Original AUROC and specificity stability are separate metrics.",

  "Ranking disruption = 1 - Spearman.",

  "AUROC loss = original AUROC - LOGO AUROC.",

  paste(
    "Ranking robustness results were imported",
    "from Script 34d_10."
  ),

  paste(
    "Population median scores are standardized",
    "within each method and variant for visualization only."
  ),

  "Original AUROC values are not affected by visualization scaling.",

  "Raw score magnitudes are not averaged across different methods.",

  "Standard deviations are descriptive and not confidence intervals.",

  paste(
    "Reference cell annotations are used as",
    "a proxy for biological cell identity."
  ),

  paste(
    "The analysis evaluates discrimination of annotated",
    "memory B cells, not independent functional validation."
  ),

  paste(
    "The primary comparison includes all other",
    "annotated immune cell populations."
  ),

  paste(
    "One-versus-rest AUROC does not independently establish",
    "discrimination between memory and naive B cells."
  ),

  paste(
    "The composition of the heterogeneous negative population",
    "can influence pooled AUROC values."
  ),

  paste(
    "Cell-level pooled AUROC is descriptive.",
    "Patient-level independence and external validation",
    "are not established by this analysis."
  ),

  "No statistical significance or causal inference is claimed.",

  paste(
    "An improvement after gene removal is not sufficient",
    "evidence for permanently removing a gene."
  ),

  paste(
    "Gene removal changes signature composition, size",
    "and potentially method-specific normalization."
  ),

  paste(
    "Biological specificity, ranking stability",
    "and independent biological evidence should",
    "be considered jointly before module refinement."
  ),

  "Original scoring files remain unchanged.",

  "Previous Cytotoxic and Plasma results remain unchanged."
)

notes_file <- file.path(
  output_dir,

  paste0(
    prefix,
    "_methodological_notes.txt"
  )
)

writeLines(
  notes,
  notes_file
)

# ============================================================
# 33. Save runtime information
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

  Annotation = annotation_column,

  Target_population = target_population,

  Total_cells = number_evaluated,

  Target_cells = number_target,

  Other_cells = number_other,

  Excluded_cells = number_excluded,

  Methods = expected_methods,

  Original_evaluations = 9,

  LOGO_evaluations = 54,

  Total_evaluations = 63,

  Original_methods_verified =
    nrow(verification),

  Mean_original_AUROC =
    mean_original_AUROC,

  Mean_LOGO_AUROC =
    mean_LOGO_AUROC,

  LOGO_improved =
    total_improved,

  LOGO_reduced =
    total_reduced,

  LOGO_unchanged =
    total_unchanged,

  Ranking_specificity_integration =
    "PASS",

  Score_recalculation =
    FALSE,

  Figures = 9,

  PNG_files = 9,

  PDF_files = 9,

  Total_runtime_seconds =
    total_seconds
)

save_table(
  runtime_table,
  "runtime"
)

# ============================================================
# 34. Verify all numerical output files
# ============================================================

required_outputs <- file.path(
  output_dir,

  paste0(
    prefix,

    c(
      "_population_counts.csv",

      "_all63_specificity.csv",

      "_original_AUROC.csv",

      "_all54_LOGO_comparison.csv",

      "_population_score_summary.csv",

      "_gene_summary.csv",

      "_method_summary.csv",

      "_ranking_specificity_comparison.csv",

      "_verification.csv",

      "_runtime.csv",

      "_methodological_notes.txt"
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
# 35. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat("Module:", module_name, "\n")

cat("Annotation column:", annotation_column, "\n")

cat("Target population:", target_population, "\n")

cat("Total cells:", number_evaluated, "\n")

cat("Target cells:", number_target, "\n")

cat("Other cells:", number_other, "\n")

cat("Excluded cells:", number_excluded, "\n")

cat("Methods evaluated:", expected_methods, "\n")

cat("Original evaluations: 9\n")

cat("LOGO evaluations: 54\n")

cat("Total AUROC evaluations: 63\n")

cat("AUROC function validation: PASS\n")

cat("Original score verification: PASS for all nine methods\n")

cat(
  "Mean original AUROC:",
  mean_original_AUROC,
  "\n"
)

cat(
  "Mean LOGO AUROC:",
  mean_LOGO_AUROC,
  "\n"
)

cat(
  "Best original method(s):",
  paste(
    best_original_method,
    collapse = "; "
  ),
  "\n"
)

cat(
  "Highest original AUROC:",
  max(original_AUROC$AUROC),
  "\n"
)

cat(
  "Lowest mean Delta AUROC gene removal:",
  paste(
    most_damaging_gene,
    collapse = "; "
  ),
  "\n"
)

cat(
  "Lowest mean Delta AUROC:",
  min(gene_summary$Mean_delta_AUROC),
  "\n"
)

cat(
  "Highest mean Delta AUROC gene removal:",
  paste(
    best_removal_gene,
    collapse = "; "
  ),
  "\n"
)

cat(
  "Highest mean Delta AUROC:",
  max(gene_summary$Mean_delta_AUROC),
  "\n"
)

cat(
  "Most specificity-stable method(s):",
  paste(
    most_stable_method,
    collapse = "; "
  ),
  "\n"
)

cat(
  "LOGO variants improved:",
  total_improved,
  "\n"
)

cat(
  "LOGO variants reduced:",
  total_reduced,
  "\n"
)

cat(
  "LOGO variants unchanged:",
  total_unchanged,
  "\n"
)

cat("Ranking-specificity integration: PASS\n")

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
  "\nScript 34d_11 completed successfully.\n"
)