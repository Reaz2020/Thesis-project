# ============================================================
# Script 34e_11
# Biological specificity of B cell identity LOGO variants
# Branch B: Biological robustness
# Dataset: WuImmune
#
# Target population: B-cells
# Annotation level: celltype_major
#
# Scoring methods: 9
# Original module genes: 7
# Original evaluations: 9
# LOGO evaluations: 63
# Total AUROC evaluations: 72
#
# No module score recalculation.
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

module_name <- "B_cell_identity_module"

annotation_column <- "celltype_major"

target_population <- "B-cells"

prefix <- "WuImmune_B_cell_identity_LOGO_specificity"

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

expected_cells <- 50063
expected_target_cells <- 3128
expected_other_cells <- 46935

expected_methods <- 9
expected_genes <- 7
expected_LOGO_experiments <- 63
expected_total_evaluations <- 72

tolerance <- 1e-10

expression_file <- "data/WuImmune_reclustered.rds"

module_file <- "data/WuImmune_62_modules_available.rds"

input_dir <- "results/LOGO/B_cell_identity"

comparison_dir <- "results/LOGO/B_cell_identity_comparison"

comparison_file <- file.path(
  comparison_dir,
  "WuImmune_B_cell_identity_LOGO_all9_comparison.csv"
)

output_dir <- "results/LOGO/B_cell_identity_specificity"

figure_dir <- paste0(
  "figures/Leave_out_genes/",
  "B_cell_identity/Biological_specificity"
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

cat("\n===== B CELL IDENTITY BIOLOGICAL SPECIFICITY =====\n")

cat("Module:", module_name, "\n")

cat("Annotation column:", annotation_column, "\n")

cat("Target population:", target_population, "\n")

cat("Scoring methods:", length(methods), "\n")

cat(
  "Expected LOGO experiments:",
  expected_LOGO_experiments,
  "\n"
)

cat(
  "Expected total evaluations:",
  expected_total_evaluations,
  "\n"
)

cat("Start time:", format(start_time), "\n")

# ============================================================
# 2. Locate input files
# ============================================================

logo_score_files <- setNames(
  file.path(
    input_dir,
    paste0(
      "WuImmune_LOGO_B_cell_identity_",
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
  expression_file,
  module_file,
  comparison_file,
  logo_score_files,
  original_score_files,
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
  length(logo_score_files) == expected_methods,
  length(original_score_files) == expected_methods,
  length(verification_files) == expected_methods
)

cat("\nRequired input files: PASS\n")

# ============================================================
# 3. Validate selected gene module
# ============================================================

modules <- readRDS(module_file)

stopifnot(
  is.list(modules),
  length(modules) == 62,
  module_name %in% names(modules)
)

original_genes <- modules[[module_name]]

stopifnot(
  length(original_genes) == expected_genes,
  !anyDuplicated(original_genes),
  setequal(original_genes, genes)
)

cat("Original module validation: PASS\n")

# ============================================================
# 4. Load WuImmune cell annotations
#
# Existing cell labels are used as reference labels.
# No clustering or annotation recalculation.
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

stopifnot(
  length(annotations) == expected_cells,
  !anyNA(annotations),
  all(nzchar(annotations))
)

names(annotations) <- cell_ids

rm(wu, metadata)

gc()

cat("\n===== AVAILABLE CELL ANNOTATIONS =====\n")

print(table(annotations))

# ============================================================
# 5. Define target and comparison populations
#
# Positive class:
# B-cells from celltype_major.
#
# Negative class:
# All remaining cells.
#
# Plasmablasts remain outside the target population
# under the original major annotation definition.
# ============================================================

if (!target_population %in% annotations) {

  stop(
    "Target population not found: ",
    target_population,
    "\nAvailable annotations:\n",
    paste(
      sort(unique(annotations)),
      collapse = ", "
    )
  )
}

target <- annotations == target_population

number_target <- sum(target)

number_other <- sum(!target)

stopifnot(
  number_target > 0,
  number_other > 0,
  length(target) == expected_cells,
  number_target + number_other == expected_cells,
  number_target == expected_target_cells,
  number_other == expected_other_cells
)

population_counts <- as.data.frame(
  table(annotations),
  stringsAsFactors = FALSE
)

names(population_counts) <- c(
  "Population",
  "Cells"
)

population_counts$Annotation_column <-
  annotation_column

population_counts$Evaluation_group <- ifelse(
  population_counts$Population == target_population,
  "Target",
  "Other"
)

save_result(
  population_counts,
  "_population_counts.csv"
)

cat("\n===== EVALUATION POPULATIONS =====\n")

cat("Annotation:", annotation_column, "\n")

cat("Target population:", target_population, "\n")

cat("Target cells:", number_target, "\n")

cat("Other cells:", number_other, "\n")

cat("Evaluated cells:", length(target), "\n")

cat("Excluded cells: 0\n")

cat("Population validation: PASS\n")

# ============================================================
# 6. Define AUROC function
#
# Rank-based Mann-Whitney AUROC.
#
# Higher module scores are expected in target cells.
#
# Tied scores receive average ranks.
#
# Direction remains fixed:
# AUROC = 1.0: perfect target discrimination
# AUROC = 0.5: no ranking discrimination
# AUROC = 0.0: completely reversed discrimination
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

  n_positive <- sum(labels)

  n_negative <- sum(!labels)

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
  FALSE, FALSE, TRUE, TRUE
)

perfect_auroc <- calculate_auroc(
  c(1, 2, 3, 4),
  test_labels
)

reversed_auroc <- calculate_auroc(
  c(4, 3, 2, 1),
  test_labels
)

identical_auroc <- calculate_auroc(
  c(1, 1, 1, 1),
  test_labels
)

stopifnot(
  abs(perfect_auroc - 1) <= tolerance,
  abs(reversed_auroc) <= tolerance,
  abs(identical_auroc - 0.5) <= tolerance
)

cat("\n===== AUROC FUNCTION VALIDATION =====\n")

cat("Perfect discrimination:", perfect_auroc, "\n")

cat("Reversed discrimination:", reversed_auroc, "\n")

cat("Identical scores:", identical_auroc, "\n")

cat("AUROC implementation: PASS\n")

# ============================================================
# 8. Prepare evaluation containers
# ============================================================

evaluation_results <- vector(
  "list",
  expected_methods
)

verification_results <- vector(
  "list",
  expected_methods
)

population_score_results <- vector(
  "list",
  expected_methods
)

variants <- c(
  "Original",
  genes
)

population_names <- sort(
  unique(annotations)
)

# ============================================================
# 9. Evaluate all nine scoring methods
#
# For each method:
#
# 1. Check previous original-score verification.
# 2. Load original and LOGO score tables.
# 3. Align cell identifiers.
# 4. Independently verify original scores.
# 5. Calculate eight AUROC values.
#
# One original + seven LOGO variants.
# ============================================================

for (i in seq_along(methods)) {

  method <- methods[i]

  cat(
    "\n===== EVALUATING ",
    method,
    " =====\n",
    sep = ""
  )

  # ----------------------------------------------------------
  # 9.1 Check previous original-score verification
  # ----------------------------------------------------------

  previous_verification <- read.csv(
    verification_files[[method]],
    stringsAsFactors = FALSE
  )

  required_verification_columns <- c(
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
    all(
      required_verification_columns %in%
        names(previous_verification)
    ),
    all(previous_verification$Method == method),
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
    nrow(target_verification) == 1,
    target_verification$Cells == expected_cells,
    target_verification$Maximum_absolute_difference <=
      tolerance,
    abs(target_verification$Spearman - 1) <= tolerance,
    abs(target_verification$Pearson - 1) <= tolerance,
    target_verification$Reproducibility == "PASS"
  )

  cat("Previous original-score verification: PASS\n")

  # ----------------------------------------------------------
  # 9.2 Load saved score tables
  # ----------------------------------------------------------

  logo_scores <- readRDS(
    logo_score_files[[method]]
  )

  original_scores <- readRDS(
    original_score_files[[method]]
  )

  original_column <- paste0(
    method,
    "__",
    module_name
  )

  logo_columns <- paste0(
    original_column,
    "__LOGO__",
    genes
  )

  required_score_columns <- c(
    original_column,
    logo_columns
  )

  stopifnot(
    is.data.frame(logo_scores),
    is.data.frame(original_scores),
    nrow(logo_scores) == expected_cells,
    nrow(original_scores) == expected_cells,
    "cell_id" %in% names(logo_scores),
    "cell_id" %in% names(original_scores),
    !anyNA(logo_scores$cell_id),
    !anyNA(original_scores$cell_id),
    !anyDuplicated(logo_scores$cell_id),
    !anyDuplicated(original_scores$cell_id),
    setequal(logo_scores$cell_id, cell_ids),
    setequal(original_scores$cell_id, cell_ids),
    all(
      required_score_columns %in%
        names(logo_scores)
    ),
    original_column %in% names(original_scores)
  )

  # ----------------------------------------------------------
  # 9.3 Align all scores with annotation cell identifiers
  # ----------------------------------------------------------

  logo_index <- match(
    cell_ids,
    logo_scores$cell_id
  )

  original_index <- match(
    cell_ids,
    original_scores$cell_id
  )

  stopifnot(
    !anyNA(logo_index),
    !anyNA(original_index)
  )

  logo_scores <- logo_scores[
    logo_index,
    ,
    drop = FALSE
  ]

  stopifnot(
    identical(
      as.character(logo_scores$cell_id),
      cell_ids
    )
  )

  reference_vector <-
    original_scores[[original_column]][original_index]

  original_vector <-
    logo_scores[[original_column]]

  stopifnot(
    length(reference_vector) == expected_cells,
    length(original_vector) == expected_cells,
    all(is.finite(reference_vector)),
    all(is.finite(original_vector))
  )

  # ----------------------------------------------------------
  # 9.4 Independent original-score verification
  # ----------------------------------------------------------

  maximum_difference <- max(
    abs(
      reference_vector -
        original_vector
    )
  )

  original_spearman <- cor(
    reference_vector,
    original_vector,
    method = "spearman"
  )

  original_pearson <- cor(
    reference_vector,
    original_vector,
    method = "pearson"
  )

  verification_pass <- (
    maximum_difference <= tolerance &&
    is.finite(original_spearman) &&
    is.finite(original_pearson) &&
    abs(original_spearman - 1) <= tolerance &&
    abs(original_pearson - 1) <= tolerance
  )

  verification_results[[i]] <- data.frame(
    Method = method,
    Module = module_name,
    Cells = expected_cells,
    Maximum_absolute_difference = maximum_difference,
    Spearman = original_spearman,
    Pearson = original_pearson,
    Tolerance = tolerance,
    Reproducibility = ifelse(
      verification_pass,
      "PASS",
      "FAIL"
    )
  )

  if (!verification_pass) {

    stop(
      "Independent original-score verification failed: ",
      method
    )
  }

  cat("Independent original-score verification: PASS\n")

  cat(
    "Maximum original score difference:",
    maximum_difference,
    "\n"
  )

  # ----------------------------------------------------------
  # 9.5 Calculate original AUROC
  # ----------------------------------------------------------

  original_auroc <- calculate_auroc(
    original_vector,
    target
  )

  method_evaluations <- vector(
    "list",
    length(variants)
  )

  method_population_scores <- vector(
    "list",
    length(variants)
  )

  # ----------------------------------------------------------
  # 9.6 Evaluate original and seven LOGO variants
  # ----------------------------------------------------------

  for (j in seq_along(variants)) {

    variant <- variants[j]

    if (variant == "Original") {

      score_column <- original_column

      removed_gene <- "Original"

      signature_name <- module_name

      signature_size <- expected_genes

      variant_type <- "Original"

    } else {

      score_column <- paste0(
        original_column,
        "__LOGO__",
        variant
      )

      removed_gene <- variant

      signature_name <- paste0(
        module_name,
        "__LOGO__",
        variant
      )

      signature_size <- expected_genes - 1

      variant_type <- "LOGO"
    }

    stopifnot(
      score_column %in% names(logo_scores)
    )

    scores <- logo_scores[[score_column]]

    stopifnot(
      is.numeric(scores),
      length(scores) == expected_cells,
      all(is.finite(scores))
    )

    auroc <- calculate_auroc(
      scores,
      target
    )

    delta_auroc <- auroc - original_auroc

    rank_biserial <- 2 * auroc - 1

    direction <- if (
      delta_auroc > tolerance
    ) {

      "Improved"

    } else if (
      delta_auroc < -tolerance
    ) {

      "Reduced"

    } else {

      "Unchanged"
    }

    stopifnot(
      is.finite(auroc),
      is.finite(delta_auroc),
      abs(rank_biserial) <= 1 + tolerance
    )

    method_evaluations[[j]] <- data.frame(
      Method = method,
      Module = module_name,
      Annotation_column = annotation_column,
      Target_population = target_population,
      Variant = variant,
      Variant_type = variant_type,
      Removed_gene = removed_gene,
      Signature = signature_name,
      Signature_size = signature_size,
      Cells = expected_cells,
      Target_cells = number_target,
      Other_cells = number_other,
      Original_AUROC = original_auroc,
      AUROC = auroc,
      Delta_AUROC = delta_auroc,
      Absolute_delta_AUROC = abs(delta_auroc),
      Rank_biserial = rank_biserial,
      Direction = direction,
      Mean_target_score = mean(scores[target]),
      Mean_other_score = mean(scores[!target]),
      Median_target_score = median(scores[target]),
      Median_other_score = median(scores[!target]),
      Validation = "PASS",
      stringsAsFactors = FALSE
    )

    # --------------------------------------------------------
    # 9.7 Summarize population-level module scores
    #
    # Raw population means and medians are retained.
    #
    # Standardized mean scores are calculated within each
    # method/signature across the complete cell population.
    # This avoids comparing different raw score scales.
    # --------------------------------------------------------

    global_mean <- mean(scores)

    global_sd <- sd(scores)

    standardized_scores <- if (global_sd > 0) {

      (scores - global_mean) / global_sd

    } else {

      rep(0, length(scores))
    }

    method_population_scores[[j]] <- do.call(
      rbind,
      lapply(
        population_names,
        function(population) {

          population_index <- annotations == population

          population_scores <- scores[
            population_index
          ]

          data.frame(
            Method = method,
            Module = module_name,
            Variant = variant,
            Variant_type = variant_type,
            Removed_gene = removed_gene,
            Annotation_column = annotation_column,
            Population = population,
            Evaluation_group = ifelse(
              population == target_population,
              "Target",
              "Other"
            ),
            Cells = sum(population_index),
            Mean_score = mean(population_scores),
            Median_score = median(population_scores),
            SD_score = if (
              length(population_scores) > 1
            ) {
              sd(population_scores)
            } else {
              0
            },
            Mean_standardized_score = mean(
              standardized_scores[population_index]
            ),
            stringsAsFactors = FALSE
          )
        }
      )
    )

    cat(
      "Variant:", variant,
      "| AUROC:", sprintf("%.6f", auroc),
      "| Validation: PASS\n"
    )
  }

  evaluation_results[[i]] <- do.call(
    rbind,
    method_evaluations
  )

  population_score_results[[i]] <- do.call(
    rbind,
    method_population_scores
  )

  stopifnot(
    nrow(evaluation_results[[i]]) == 8,
    all(
      evaluation_results[[i]]$Validation ==
        "PASS"
    )
  )

  cat(
    method,
    "| All eight evaluations completed.\n"
  )

  rm(
    logo_scores,
    original_scores,
    reference_vector,
    original_vector,
    scores,
    standardized_scores
  )

  invisible(gc())
}

# ============================================================
# 10. Verify all nine original score vectors
# ============================================================

verification <- do.call(
  rbind,
  verification_results
)

rownames(verification) <- NULL

stopifnot(
  nrow(verification) == expected_methods,
  !anyDuplicated(verification$Method),
  setequal(verification$Method, methods),
  all(verification$Cells == expected_cells),
  all(
    verification$Maximum_absolute_difference <=
      tolerance
  ),
  all(verification$Reproducibility == "PASS")
)

save_result(
  verification,
  "_verification.csv"
)

cat("\n===== ORIGINAL SCORE VERIFICATION =====\n")

print(
  verification,
  row.names = FALSE
)

cat("All nine methods verified: PASS\n")

# ============================================================
# 11. Combine and validate all 72 evaluations
# ============================================================

all_specificity <- do.call(
  rbind,
  evaluation_results
)

rownames(all_specificity) <- NULL

stopifnot(
  nrow(all_specificity) ==
    expected_total_evaluations,
  !anyDuplicated(
    all_specificity[, c("Method", "Variant")]
  ),
  setequal(all_specificity$Method, methods),
  setequal(all_specificity$Variant, variants),
  all(all_specificity$Cells == expected_cells),
  all(all_specificity$Target_cells == number_target),
  all(all_specificity$Other_cells == number_other),
  all(is.finite(all_specificity$AUROC)),
  all(all_specificity$AUROC >= -tolerance),
  all(all_specificity$AUROC <= 1 + tolerance),
  all(all_specificity$Validation == "PASS")
)

evaluation_counts <- table(
  all_specificity$Method,
  all_specificity$Variant
)

stopifnot(
  nrow(evaluation_counts) == 9,
  ncol(evaluation_counts) == 8,
  all(evaluation_counts == 1)
)

cat("\n===== EVALUATION COUNTS =====\n")

print(evaluation_counts)

cat("\nAll 72 evaluations: PASS\n")

# ============================================================
# 12. Extract original AUROC results
# ============================================================

original_specificity <- all_specificity[
  all_specificity$Variant_type == "Original",
  ,
  drop = FALSE
]

stopifnot(
  nrow(original_specificity) == 9,
  all(
    abs(original_specificity$Delta_AUROC) <=
      tolerance
  ),
  all(
    original_specificity$Signature_size == 7
  )
)

original_specificity <- original_specificity[
  order(-original_specificity$AUROC),
  ,
  drop = FALSE
]

original_specificity$Original_AUROC_rank <- rank(
  -original_specificity$AUROC,
  ties.method = "average"
)

rownames(original_specificity) <- NULL

save_result(
  original_specificity,
  "_original_AUROC.csv"
)

cat("\n===== ORIGINAL MODULE AUROC =====\n")

print(
  original_specificity[, c(
    "Method",
    "AUROC",
    "Rank_biserial",
    "Original_AUROC_rank"
  )],
  row.names = FALSE
)

# ============================================================
# 13. Extract 63 LOGO specificity comparisons
# ============================================================

logo_specificity <- all_specificity[
  all_specificity$Variant_type == "LOGO",
  ,
  drop = FALSE
]

logo_specificity <- logo_specificity[
  order(
    match(logo_specificity$Method, methods),
    logo_specificity$Delta_AUROC
  ),
  ,
  drop = FALSE
]

rownames(logo_specificity) <- NULL

stopifnot(
  nrow(logo_specificity) ==
    expected_LOGO_experiments,
  !anyDuplicated(
    logo_specificity[, c(
      "Method",
      "Removed_gene"
    )]
  ),
  setequal(logo_specificity$Removed_gene, genes),
  all(logo_specificity$Signature_size == 6),
  max(
    abs(
      logo_specificity$Delta_AUROC -
        (
          logo_specificity$AUROC -
            logo_specificity$Original_AUROC
        )
    )
  ) <= tolerance
)

save_result(
  all_specificity,
  "_all72_specificity.csv"
)

save_result(
  logo_specificity,
  "_all63_LOGO_comparison.csv"
)

cat("\n===== LOGO BIOLOGICAL SPECIFICITY =====\n")

print(
  logo_specificity[, c(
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
# 14. Combine population score summaries
# ============================================================

population_score_summary <- do.call(
  rbind,
  population_score_results
)

rownames(population_score_summary) <- NULL

stopifnot(
  nrow(population_score_summary) ==
    expected_total_evaluations *
      length(population_names),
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
      population_score_summary$Mean_standardized_score
    )
  ),
  !anyDuplicated(
    population_score_summary[, c(
      "Method",
      "Variant",
      "Population"
    )]
  )
)

population_totals <- aggregate(
  Cells ~ Method + Variant,
  data = population_score_summary,
  FUN = sum
)

stopifnot(
  nrow(population_totals) ==
    expected_total_evaluations,
  all(
    population_totals$Cells ==
      expected_cells
  )
)

save_result(
  population_score_summary,
  "_population_score_summary.csv"
)

cat("Population score summary: PASS\n")

# ============================================================
# 15. Summarize gene specificity across nine methods
#
# Negative Delta AUROC:
# Removing the gene reduces discrimination.
#
# Positive Delta AUROC:
# Removing the gene improves discrimination.
#
# Rank 1:
# Most damaging mean AUROC change after removal.
# ============================================================

gene_summary <- do.call(
  rbind,
  lapply(
    genes,
    function(gene) {

      d <- logo_specificity[
        logo_specificity$Removed_gene == gene,
        ,
        drop = FALSE
      ]

      data.frame(
        Gene = gene,

        Number_of_methods = nrow(d),

        Mean_original_AUROC = mean(
          d$Original_AUROC
        ),

        Mean_LOGO_AUROC = mean(
          d$AUROC
        ),

        Mean_delta_AUROC = mean(
          d$Delta_AUROC
        ),

        SD_delta_AUROC = sd(
          d$Delta_AUROC
        ),

        Minimum_delta_AUROC = min(
          d$Delta_AUROC
        ),

        Maximum_delta_AUROC = max(
          d$Delta_AUROC
        ),

        Mean_absolute_delta_AUROC = mean(
          abs(d$Delta_AUROC)
        ),

        Methods_improved = sum(
          d$Direction == "Improved"
        ),

        Methods_reduced = sum(
          d$Direction == "Reduced"
        ),

        Methods_unchanged = sum(
          d$Direction == "Unchanged"
        )
      )
    }
  )
)

gene_summary <- gene_summary[
  order(gene_summary$Mean_delta_AUROC),
  ,
  drop = FALSE
]

gene_summary$Specificity_importance_rank <- rank(
  gene_summary$Mean_delta_AUROC,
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
    gene_summary$Methods_improved +
      gene_summary$Methods_reduced +
      gene_summary$Methods_unchanged ==
      expected_methods
  ),
  all(is.finite(gene_summary$Mean_delta_AUROC))
)

save_result(
  gene_summary,
  "_gene_summary.csv"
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
# 16. Summarize method specificity stability
#
# Mean absolute Delta AUROC measures the magnitude
# of specificity changes across seven removals.
#
# Smaller values indicate greater specificity stability.
#
# This does not necessarily mean better baseline AUROC.
# ============================================================

method_summary <- do.call(
  rbind,
  lapply(
    methods,
    function(method) {

      d <- logo_specificity[
        logo_specificity$Method == method,
        ,
        drop = FALSE
      ]

      stopifnot(
        length(unique(d$Original_AUROC)) == 1
      )

      data.frame(
        Method = method,

        Number_of_LOGO_variants = nrow(d),

        Original_AUROC = unique(
          d$Original_AUROC
        ),

        Mean_LOGO_AUROC = mean(
          d$AUROC
        ),

        SD_LOGO_AUROC = sd(
          d$AUROC
        ),

        Minimum_LOGO_AUROC = min(
          d$AUROC
        ),

        Maximum_LOGO_AUROC = max(
          d$AUROC
        ),

        Mean_delta_AUROC = mean(
          d$Delta_AUROC
        ),

        SD_delta_AUROC = sd(
          d$Delta_AUROC
        ),

        Mean_absolute_delta_AUROC = mean(
          abs(d$Delta_AUROC)
        ),

        Maximum_absolute_delta_AUROC = max(
          abs(d$Delta_AUROC)
        ),

        Most_damaging_removal = paste(
          d$Removed_gene[
            d$Delta_AUROC ==
              min(d$Delta_AUROC)
          ],
          collapse = "; "
        ),

        Most_improving_removal = paste(
          d$Removed_gene[
            d$Delta_AUROC ==
              max(d$Delta_AUROC)
          ],
          collapse = "; "
        ),

        Variants_improved = sum(
          d$Direction == "Improved"
        ),

        Variants_reduced = sum(
          d$Direction == "Reduced"
        ),

        Variants_unchanged = sum(
          d$Direction == "Unchanged"
        )
      )
    }
  )
)

method_summary <- method_summary[
  order(
    method_summary$Mean_absolute_delta_AUROC
  ),
  ,
  drop = FALSE
]

method_summary$Specificity_stability_rank <- rank(
  method_summary$Mean_absolute_delta_AUROC,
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
    method_summary$Variants_improved +
      method_summary$Variants_reduced +
      method_summary$Variants_unchanged ==
      expected_genes
  )
)

save_result(
  method_summary,
  "_method_summary.csv"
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
# Source: Script 34e_10
#
# Ranking disruption and biological specificity
# are evaluated as distinct properties.
# ============================================================

ranking_results <- read.csv(
  comparison_file,
  stringsAsFactors = FALSE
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
  all(
    required_ranking_columns %in%
      names(ranking_results)
  ),
  nrow(ranking_results) ==
    expected_LOGO_experiments,
  all(ranking_results$Module == module_name),
  setequal(ranking_results$Method, methods),
  setequal(ranking_results$Removed_gene, genes),
  !anyDuplicated(
    ranking_results[, c(
      "Method",
      "Removed_gene"
    )]
  ),
  all(
    is.finite(
      ranking_results$Ranking_disruption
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
# 18. Integrate ranking robustness and specificity
# ============================================================

ranking_specificity <- merge(
  ranking_results[, c(
    "Method",
    "Removed_gene",
    "Spearman",
    "Pearson",
    "Ranking_disruption",
    "Gene_influence_rank"
  )],

  logo_specificity[, c(
    "Method",
    "Removed_gene",
    "Original_AUROC",
    "AUROC",
    "Delta_AUROC",
    "Absolute_delta_AUROC",
    "Rank_biserial",
    "Direction"
  )],

  by = c(
    "Method",
    "Removed_gene"
  ),

  all = FALSE,
  sort = FALSE
)

ranking_specificity$Specificity_loss <-
  -ranking_specificity$Delta_AUROC

ranking_specificity$Module <- module_name

ranking_specificity$Target_population <-
  target_population

stopifnot(
  nrow(ranking_specificity) ==
    expected_LOGO_experiments,
  !anyDuplicated(
    ranking_specificity[, c(
      "Method",
      "Removed_gene"
    )]
  ),
  all(
    is.finite(
      ranking_specificity$Ranking_disruption
    )
  ),
  all(
    is.finite(
      ranking_specificity$Delta_AUROC
    )
  ),
  all(
    is.finite(
      ranking_specificity$Specificity_loss
    )
  )
)

save_result(
  ranking_specificity,
  "_ranking_specificity_comparison.csv"
)

cat("\nRanking-specificity integration: PASS\n")

# ============================================================
# 19. Visualization configuration
# ============================================================

subtitle_text <- paste(
  "B cell identity | 9 scoring methods |",
  "3,128 B-cells versus 46,935 other cells"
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

plot_data <- logo_specificity

plot_data$Removed_gene <- factor(
  plot_data$Removed_gene,
  levels = rev(gene_summary$Gene)
)

plot_data$Method <- factor(
  plot_data$Method,
  levels = methods
)

saved_files <- character()

# ============================================================
# 20. Save figures in PNG and PDF formats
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
# 21. Figure 1: Original module AUROC
# ============================================================

p1 <- ggplot(
  original_specificity,
  aes(
    x = AUROC,
    y = reorder(Method, AUROC)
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
    breaks = seq(0, 1, 0.2)
  ) +

  coord_cartesian(
    xlim = c(0, 1.08),
    clip = "off"
  ) +

  labs(
    title = "Original B cell identity module specificity",
    subtitle = subtitle_text,
    x = "AUROC",
    y = "Scoring method",
    caption = paste(
      "Higher AUROC indicates better discrimination.",
      "Dashed line represents AUROC = 0.5."
    )
  ) +

  thesis_theme

save_figure(
  p1,
  "original_AUROC"
)

# ============================================================
# 22. Figure 2: LOGO AUROC heatmap
# ============================================================

p2 <- ggplot(
  plot_data,
  aes(
    x = Method,
    y = Removed_gene,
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
      colour = AUROC > 0.75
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
    low = "#F7FBFF",
    high = "#08519C",
    limits = c(0, 1),
    name = "AUROC"
  ) +

  labs(
    title = "Biological specificity after individual gene removal",
    subtitle = subtitle_text,
    x = "Scoring method",
    y = "Removed gene",
    caption = "Higher AUROC indicates better target discrimination."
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
  "AUROC_heatmap"
)

# ============================================================
# 23. Figure 3: Delta AUROC heatmap
#
# Red: reduced specificity
# Blue: improved specificity
# White: approximately unchanged
# ============================================================

delta_limit <- max(
  abs(plot_data$Delta_AUROC)
)

if (delta_limit == 0) {

  delta_limit <- tolerance
}

p3 <- ggplot(
  plot_data,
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
      label = sprintf("%+.4f", Delta_AUROC),
      colour = abs(Delta_AUROC) >
        0.6 * delta_limit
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
    title = "Change in biological specificity after gene removal",
    subtitle = subtitle_text,
    x = "Scoring method",
    y = "Removed gene",
    caption = paste(
      "Delta AUROC = modified AUROC minus original AUROC.",
      "Negative values indicate reduced specificity."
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
  "delta_AUROC_heatmap"
)

# ============================================================
# 24. Figure 4: Overall gene specificity
#
# Mean Delta AUROC across nine methods.
# Error bars represent +/- 1 SD.
# ============================================================

gene_plot <- gene_summary

gene_plot$Direction <- ifelse(
  gene_plot$Mean_delta_AUROC > tolerance,
  "Improved",
  ifelse(
    gene_plot$Mean_delta_AUROC < -tolerance,
    "Reduced",
    "Unchanged"
  )
)

p4 <- ggplot(
  gene_plot,
  aes(
    x = Mean_delta_AUROC,
    y = reorder(
      Gene,
      Mean_delta_AUROC
    ),
    fill = Direction
  )
) +

  geom_col(
    width = 0.65
  ) +

  geom_errorbar(
    aes(
      xmin = Mean_delta_AUROC -
        SD_delta_AUROC,

      xmax = Mean_delta_AUROC +
        SD_delta_AUROC
    ),
    orientation = "y",
    width = 0.2
  ) +

  geom_vline(
    xintercept = 0,
    colour = "grey40"
  ) +

  scale_fill_manual(
    values = c(
      Improved = "#326B9D",
      Reduced = "#C65D57",
      Unchanged = "#999999"
    )
  ) +

  labs(
    title = "Overall gene contribution to B cell specificity",
    subtitle = subtitle_text,
    x = "Mean Delta AUROC",
    y = "Removed gene",
    caption = paste(
      "Mean across nine scoring methods.",
      "Error bars represent +/- 1 SD."
    )
  ) +

  thesis_theme

save_figure(
  p4,
  "overall_gene_specificity"
)

# ============================================================
# 25. Figure 5: Method specificity stability
# ============================================================

p5 <- ggplot(
  method_summary,
  aes(
    x = Mean_absolute_delta_AUROC,
    y = reorder(
      Method,
      -Mean_absolute_delta_AUROC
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
    title = "Specificity stability across scoring methods",
    subtitle = subtitle_text,
    x = "Mean absolute Delta AUROC",
    y = "Scoring method",
    caption = paste(
      "Lower values indicate greater specificity stability.",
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
# ============================================================

original_plot_data <- original_specificity

original_plot_data$Method <- factor(
  original_plot_data$Method,
  levels = methods
)

p6 <- ggplot(
  plot_data,
  aes(
    x = Method,
    y = AUROC
  )
) +

  geom_boxplot(
    fill = "#B8CFE5",
    outlier.shape = NA,
    width = 0.6
  ) +

  geom_jitter(
    width = 0.12,
    height = 0,
    size = 2.5,
    colour = "#24578A",
    alpha = 0.8
  ) +

  geom_point(
    data = original_plot_data,
    aes(
      x = Method,
      y = AUROC,
      colour = "Original"
    ),
    shape = 18,
    size = 4.5
  ) +

  scale_colour_manual(
    name = NULL,
    values = c(
      Original = "#B2182B"
    )
  ) +

  geom_hline(
    yintercept = 0.5,
    linetype = "dashed",
    colour = "grey45"
  ) +

  coord_flip() +

  labs(
    title = "Original and modified module specificity",
    subtitle = subtitle_text,
    x = "Scoring method",
    y = "AUROC",
    caption = paste(
      "Each blue dot represents one gene removal.",
      "Red diamonds indicate original module AUROC."
    )
  ) +

  thesis_theme

save_figure(
  p6,
  "original_vs_LOGO_AUROC"
)

# ============================================================
# 27. Figure 7: Ranking robustness versus specificity
#
# A high ranking disruption does not necessarily
# imply a loss of biological specificity.
# ============================================================

p7 <- ggplot(
  ranking_specificity,
  aes(
    x = Ranking_disruption,
    y = Delta_AUROC,
    colour = Removed_gene
  )
) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey40"
  ) +

  geom_point(
    size = 3,
    alpha = 0.85
  ) +

  labs(
    title = "Ranking disruption versus biological specificity",
    subtitle = subtitle_text,
    x = "Ranking disruption (1 - Spearman)",
    y = "Delta AUROC",
    colour = "Removed gene",
    caption = paste(
      "Each dot represents one method-gene experiment.",
      "Ranking instability can accompany improved or reduced specificity."
    )
  ) +

  thesis_theme

save_figure(
  p7,
  "ranking_vs_specificity"
)

# ============================================================
# 28. Figure 8: Original population score heatmap
#
# Original module scores only.
#
# Standardization within each method is used to
# accommodate differences in numerical score scales.
# ============================================================

population_plot <- population_score_summary[
  population_score_summary$Variant == "Original",
  ,
  drop = FALSE
]

population_plot$Method <- factor(
  population_plot$Method,
  levels = methods
)

population_order <- c(
  target_population,
  setdiff(
    population_names,
    target_population
  )
)

population_plot$Population <- factor(
  population_plot$Population,
  levels = rev(population_order)
)

population_limit <- max(
  abs(
    population_plot$Mean_standardized_score
  )
)

if (population_limit == 0) {

  population_limit <- tolerance
}

p8 <- ggplot(
  population_plot,
  aes(
    x = Method,
    y = Population,
    fill = Mean_standardized_score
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
        Mean_standardized_score
      ),

      colour = abs(
        Mean_standardized_score
      ) > 0.6 * population_limit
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

  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(
      -population_limit,
      population_limit
    ),
    name = "Mean\nstandardized\nscore"
  ) +

  labs(
    title = "Original B cell identity scores across populations",
    subtitle = paste(
      "WuImmune major cell annotations |",
      "50,063 cells"
    ),
    x = "Scoring method",
    y = "Cell population",
    caption = paste(
      "Scores standardized within each method",
      "across the complete cell population."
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
  p8,
  "population_score_heatmap"
)

# ============================================================
# 29. Figure 9: Gene specificity boxplot
#
# Nine observations per removed gene.
# ============================================================

p9 <- ggplot(
  plot_data,
  aes(
    x = Removed_gene,
    y = Delta_AUROC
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

  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey40"
  ) +

  coord_flip() +

  labs(
    title = "Consistency of gene-specific biological effects",
    subtitle = subtitle_text,
    x = "Removed gene",
    y = "Delta AUROC",
    caption = paste(
      "Each dot represents one scoring method.",
      "Negative values indicate specificity loss."
    )
  ) +

  thesis_theme

save_figure(
  p9,
  "gene_specificity_boxplot"
)

# ============================================================
# 30. Verify all eighteen figure files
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
  all(file.exists(saved_files)),
  all(file.info(saved_files)$size > 0)
)

cat("\nFigure verification: PASS\n")

# ============================================================
# 31. Calculate final summary statistics
# ============================================================

best_original_methods <- original_specificity$Method[
  original_specificity$AUROC ==
    max(original_specificity$AUROC)
]

highest_original_auroc <- max(
  original_specificity$AUROC
)

most_damaging_genes <- gene_summary$Gene[
  gene_summary$Mean_delta_AUROC ==
    min(gene_summary$Mean_delta_AUROC)
]

most_improving_genes <- gene_summary$Gene[
  gene_summary$Mean_delta_AUROC ==
    max(gene_summary$Mean_delta_AUROC)
]

most_specificity_stable_methods <- method_summary$Method[
  method_summary$Mean_absolute_delta_AUROC ==
    min(method_summary$Mean_absolute_delta_AUROC)
]

mean_original_auroc <- mean(
  original_specificity$AUROC
)

mean_logo_auroc <- mean(
  logo_specificity$AUROC
)

number_improved <- sum(
  logo_specificity$Direction == "Improved"
)

number_reduced <- sum(
  logo_specificity$Direction == "Reduced"
)

number_unchanged <- sum(
  logo_specificity$Direction == "Unchanged"
)

stopifnot(
  number_improved +
    number_reduced +
    number_unchanged ==
    expected_LOGO_experiments
)

# ============================================================
# 32. Save methodological notes
# ============================================================

notes <- c(

  "Branch B: Biological robustness.",

  "Dataset: WuImmune.",

  "Module: B_cell_identity_module.",

  paste(
    "Original genes:",
    paste(genes, collapse = ", ")
  ),

  "Seven original module genes.",

  "Six genes per modified LOGO signature.",

  "Nine scoring methods.",

  "Nine original module evaluations.",

  "63 leave-one-gene-out evaluations.",

  "72 total AUROC evaluations.",

  "50,063 cells evaluated.",

  paste(
    "Annotation column:",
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
    "Other cells:",
    number_other
  ),

  "Excluded cells: 0.",

  paste(
    "Major cell annotations were selected because",
    "the B cell identity module represents broad",
    "B cell identity rather than a specific subtype."
  ),

  paste(
    "Plasmablasts remain in the comparison population",
    "under the original major annotation definition."
  ),

  "Existing annotations were used without modification.",

  "No new cell clustering or annotation performed.",

  "No module scores recalculated.",

  "Cell identifiers explicitly matched across score tables.",

  "Previous original-score verification checked.",

  "Independent original-score verification performed.",

  "Original-score verification: PASS for all nine methods.",

  paste(
    "Original-score verification tolerance:",
    tolerance
  ),

  "Primary biological specificity metric: AUROC.",

  "AUROC calculated using the Mann-Whitney rank statistic.",

  "Tied scores receive average ranks.",

  "Higher scores are expected in the target population.",

  "AUROC direction remains fixed for all evaluations.",

  "No automatic reversal of AUROC direction.",

  "AUROC implementation validated using synthetic examples.",

  "Perfect discrimination: AUROC = 1.",

  "Identical scores: AUROC = 0.5.",

  "Reversed discrimination: AUROC = 0.",

  "Rank-biserial correlation = 2 * AUROC - 1.",

  "Delta AUROC = modified AUROC minus original AUROC.",

  "Negative Delta AUROC indicates reduced specificity.",

  "Positive Delta AUROC indicates improved specificity.",

  "Absolute Delta AUROC measures specificity change magnitude.",

  paste(
    "Gene specificity importance is ranked using",
    "ascending mean Delta AUROC."
  ),

  paste(
    "Method specificity stability is ranked using",
    "ascending mean absolute Delta AUROC."
  ),

  paste(
    "Specificity stability and original AUROC",
    "are distinct evaluation properties."
  ),

  paste(
    "Ranking disruption and specificity results",
    "were integrated using Method and Removed_gene."
  ),

  paste(
    "Ranking disruption = 1 - Spearman correlation",
    "between original and modified cell scores."
  ),

  paste(
    "High ranking disruption does not necessarily",
    "indicate reduced biological specificity."
  ),

  paste(
    "Population-level raw means, medians and",
    "standard deviations were retained."
  ),

  paste(
    "Population visualization uses standardized",
    "scores within each method and signature."
  ),

  paste(
    "Raw scores are not directly comparable",
    "across scoring methods with different scales."
  ),

  paste(
    "Standard deviations across methods and genes",
    "are descriptive, not confidence intervals."
  ),

  paste(
    "AUROC evaluations describe discrimination",
    "within the WuImmune dataset."
  ),

  paste(
    "These results are not independent external",
    "validation or causal gene importance estimates."
  ),

  paste(
    "Module refinement decisions require both",
    "ranking robustness and biological specificity."
  ),

  "Nine standard visualizations generated.",

  "Figures saved in PNG and PDF formats.",

  "PNG resolution: 300 DPI.",

  "Original scoring results remain unchanged.",

  "Previous module results remain unchanged."
)

writeLines(
  notes,
  result_path("_analysis_notes.txt")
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

  Annotation_column = annotation_column,

  Target_population = target_population,

  Cells = expected_cells,

  Target_cells = number_target,

  Other_cells = number_other,

  Excluded_cells = 0,

  Methods = expected_methods,

  Original_module_size = expected_genes,

  LOGO_module_size = expected_genes - 1,

  Original_evaluations = nrow(
    original_specificity
  ),

  LOGO_evaluations = nrow(
    logo_specificity
  ),

  Total_AUROC_evaluations = nrow(
    all_specificity
  ),

  AUROC_function_validation = "PASS",

  Original_score_verification = "PASS",

  Ranking_specificity_integration = "PASS",

  Mean_original_AUROC = mean_original_auroc,

  Mean_LOGO_AUROC = mean_logo_auroc,

  Best_original_method = paste(
    best_original_methods,
    collapse = "; "
  ),

  Highest_original_AUROC =
    highest_original_auroc,

  Most_damaging_gene_removal = paste(
    most_damaging_genes,
    collapse = "; "
  ),

  Lowest_mean_delta_AUROC = min(
    gene_summary$Mean_delta_AUROC
  ),

  Most_improving_gene_removal = paste(
    most_improving_genes,
    collapse = "; "
  ),

  Highest_mean_delta_AUROC = max(
    gene_summary$Mean_delta_AUROC
  ),

  Most_specificity_stable_method = paste(
    most_specificity_stable_methods,
    collapse = "; "
  ),

  LOGO_variants_improved = number_improved,

  LOGO_variants_reduced = number_reduced,

  LOGO_variants_unchanged = number_unchanged,

  Figures_generated = 9,

  PNG_files = 9,

  PDF_files = 9,

  Score_recalculation = FALSE,

  Total_runtime_seconds = total_seconds
)

save_result(
  runtime_table,
  "_runtime.csv"
)

# ============================================================
# 34. Verify all numerical output files
# ============================================================

required_outputs <- vapply(
  c(
    "_population_counts.csv",

    "_verification.csv",

    "_original_AUROC.csv",

    "_all72_specificity.csv",

    "_all63_LOGO_comparison.csv",

    "_population_score_summary.csv",

    "_gene_summary.csv",

    "_method_summary.csv",

    "_ranking_specificity_comparison.csv",

    "_analysis_notes.txt",

    "_runtime.csv"
  ),

  result_path,

  character(1)
)

stopifnot(
  all(file.exists(required_outputs)),
  all(file.info(required_outputs)$size > 0)
)

cat("\nOutput file verification: PASS\n")

# ============================================================
# 35. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat("Module:", module_name, "\n")

cat(
  "Annotation column:",
  annotation_column,
  "\n"
)

cat(
  "Target population:",
  target_population,
  "\n"
)

cat("Total cells:", expected_cells, "\n")

cat("Target cells:", number_target, "\n")

cat("Other cells:", number_other, "\n")

cat("Excluded cells: 0\n")

cat("Methods evaluated:", expected_methods, "\n")

cat(
  "Original evaluations:",
  nrow(original_specificity),
  "\n"
)

cat(
  "LOGO evaluations:",
  nrow(logo_specificity),
  "\n"
)

cat(
  "Total AUROC evaluations:",
  nrow(all_specificity),
  "\n"
)

cat("AUROC function validation: PASS\n")

cat(
  "Original score verification: PASS for all nine methods\n"
)

cat(
  "Mean original AUROC:",
  mean_original_auroc,
  "\n"
)

cat(
  "Mean LOGO AUROC:",
  mean_logo_auroc,
  "\n"
)

cat(
  "Best original method(s):",
  paste(
    best_original_methods,
    collapse = "; "
  ),
  "\n"
)

cat(
  "Highest original AUROC:",
  highest_original_auroc,
  "\n"
)

cat(
  "Lowest mean Delta AUROC gene removal:",
  paste(
    most_damaging_genes,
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
    most_improving_genes,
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
    most_specificity_stable_methods,
    collapse = "; "
  ),
  "\n"
)

cat(
  "LOGO variants improved:",
  number_improved,
  "\n"
)

cat(
  "LOGO variants reduced:",
  number_reduced,
  "\n"
)

cat(
  "LOGO variants unchanged:",
  number_unchanged,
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
  "\nScript 34e_11 completed successfully.\n"
)