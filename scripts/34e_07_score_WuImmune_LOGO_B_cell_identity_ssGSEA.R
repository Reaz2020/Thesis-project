
# ============================================================
# Script 34e_07
# ssGSEA leave-one-gene-out scoring
# Module: B_cell_identity
# Dataset: WuImmune
# Branch B: Biological robustness
#
# Original modules: 62
# Original module size: 7
# LOGO module size: 6
# LOGO variants: 7
# Total scoring signatures: 69
#
# ssGSEA configuration:
# GSVA::ssgseaParam
# Alpha: 0.25
# Internal normalization: FALSE
# Global normalization: original 62 modules
# Batch size: 500
# Parallel backend: SerialParam
# Random seed: 123
#
# All 62 original scores verified.
# Automatic PNG and PDF visualizations.
# Previous scoring results remain unchanged.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(GSVA)
  library(BiocParallel)
  library(ggplot2)
})

start_time <- Sys.time()

set.seed(123)

# ============================================================
# 1. Configuration
# ============================================================

method <- "ssGSEA"

module_name <- "B_cell_identity_module"

prefix <- "WuImmune_LOGO_B_cell_identity_ssGSEA"

expected_genes <- c(
  "CD79A",
  "MS4A1",
  "CD19",
  "CD22",
  "PAX5",
  "IGHM",
  "TNFRSF13C"
)

expected_cells <- 50063
expected_expression_genes <- 29733
expected_original_modules <- 62
expected_original_module_size <- 7
expected_LOGO_module_size <- 6
expected_LOGO_variants <- 7
expected_total_signatures <- 69
expected_relevant_signatures <- 8

batch_size <- 500

alpha_value <- 0.25

minimum_gene_set_size <- 1
maximum_gene_set_size <- Inf

internal_normalization <- FALSE

seed <- 123
tolerance <- 1e-10

expression_file <- "data/WuImmune_reclustered.rds"

module_file <- "data/WuImmune_62_modules_available.rds"

original_score_file <- "results/WuImmune_ssGSEA_scores.rds"

output_dir <- "results/LOGO/B_cell_identity"

figure_dir <- file.path(
  "figures",
  "Leave_out_genes",
  "B_cell_identity",
  "ssGSEA"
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

package_version <- as.character(
  packageVersion("GSVA")
)

cat("\n===== B CELL IDENTITY SSGSEA LOGO =====\n")

cat("Method:", method, "\n")
cat("Module:", module_name, "\n")
cat("GSVA version:", package_version, "\n")
cat("Random seed:", seed, "\n")
cat("Start time:", format(start_time), "\n")

# ============================================================
# 2. Check input files
# ============================================================

required_files <- c(
  expression_file,
  module_file,
  original_score_file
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
  all(file.info(required_files)$size > 0)
)

cat("Input files: PASS\n")

# ============================================================
# 3. Load normalized RNA expression
# ============================================================

cat("\nLoading WuImmune dataset...\n")

wu <- readRDS(expression_file)

expr <- GetAssayData(
  object = wu,
  assay = "RNA",
  layer = "data"
)

cell_ids <- colnames(expr)

expression_gene_ids <- rownames(expr)

stopifnot(
  ncol(expr) == expected_cells,

  nrow(expr) == expected_expression_genes,

  !is.null(cell_ids),

  !is.null(expression_gene_ids),

  !anyNA(cell_ids),

  !anyNA(expression_gene_ids),

  !anyDuplicated(cell_ids),

  !anyDuplicated(expression_gene_ids),

  inherits(expr, "sparseMatrix"),

  all(is.finite(expr@x))
)

rm(wu)

gc()

cat("\nExpression input validation: PASS\n")

cat("Cells:", ncol(expr), "\n")

cat("Genes:", nrow(expr), "\n")

# ============================================================
# 4. Load original 62 gene modules
# ============================================================

modules <- readRDS(module_file)

stopifnot(
  is.list(modules),

  length(modules) == expected_original_modules,

  !is.null(names(modules)),

  !anyNA(names(modules)),

  !anyDuplicated(names(modules)),

  module_name %in% names(modules)
)

stopifnot(
  all(
    vapply(
      modules,
      function(x) {

        is.character(x) &&
          length(x) > 0 &&
          !anyNA(x) &&
          !anyDuplicated(x)
      },
      logical(1)
    )
  ),

  all(
    unlist(
      modules,
      use.names = FALSE
    ) %in% expression_gene_ids
  )
)

original_genes <- modules[[module_name]]

stopifnot(
  length(original_genes) ==
    expected_original_module_size,

  setequal(
    original_genes,
    expected_genes
  ),

  all(
    original_genes %in%
      expression_gene_ids
  )
)

cat("\nOriginal module genes:\n")

print(original_genes)

cat("\nOriginal module validation: PASS\n")

# ============================================================
# 5. Generate seven LOGO variants
# ============================================================

logo_modules <- lapply(
  original_genes,

  function(gene) {

    setdiff(
      original_genes,
      gene
    )
  }
)

names(logo_modules) <- paste0(
  module_name,
  "__LOGO__",
  original_genes
)

stopifnot(
  length(logo_modules) ==
    expected_LOGO_variants,

  all(
    lengths(logo_modules) ==
      expected_LOGO_module_size
  ),

  !anyDuplicated(
    names(logo_modules)
  )
)

for (i in seq_along(original_genes)) {

  removed_gene <- original_genes[i]

  remaining_genes <- logo_modules[[i]]

  stopifnot(
    !removed_gene %in% remaining_genes,

    setequal(
      remaining_genes,

      setdiff(
        original_genes,
        removed_gene
      )
    )
  )
}

# Preserve all original 62 signatures.
# Append seven LOGO variants.

all_modules <- c(
  modules,
  logo_modules
)

selected_signatures <- c(
  module_name,
  names(logo_modules)
)

stopifnot(
  length(all_modules) ==
    expected_total_signatures,

  length(selected_signatures) ==
    expected_relevant_signatures,

  !anyDuplicated(
    names(all_modules)
  ),

  identical(
    all_modules[seq_along(modules)],
    modules
  )
)

cat("\n===== LOGO MODULES =====\n")

print(logo_modules)

cat("\nInput checks: PASS\n")

cat("Cells:", expected_cells, "\n")
cat("Expression genes:", expected_expression_genes, "\n")
cat("Original modules:", length(modules), "\n")
cat("Selected module:", module_name, "\n")
cat("Original module size:", length(original_genes), "\n")
cat("LOGO variants:", length(logo_modules), "\n")
cat("Total scoring signatures:", length(all_modules), "\n")

# ============================================================
# 6. Load original ssGSEA reference scores
# ============================================================

original_scores <- readRDS(
  original_score_file
)

original_columns <- paste0(
  method,
  "__",
  names(modules)
)

stopifnot(
  is.data.frame(original_scores),

  "cell_id" %in% names(original_scores),

  nrow(original_scores) == expected_cells,

  !anyNA(original_scores$cell_id),

  !anyDuplicated(original_scores$cell_id),

  setequal(
    original_scores$cell_id,
    cell_ids
  ),

  all(
    original_columns %in%
      names(original_scores)
  )
)

original_index <- match(
  cell_ids,
  original_scores$cell_id
)

stopifnot(
  !anyNA(original_index)
)

for (column in original_columns) {

  stopifnot(
    is.numeric(original_scores[[column]]),

    all(
      is.finite(original_scores[[column]])
    )
  )
}

cat("\nOriginal ssGSEA reference input: PASS\n")

# ============================================================
# 7. ssGSEA scoring configuration
#
# All expression genes are retained.
#
# Internal ssGSEA normalization is disabled.
#
# Raw scores are calculated in batches.
#
# Global normalization is calculated after
# all batches have completed.
#
# Only original 62 modules define the
# normalization factor.
#
# The same factor is applied to all 69
# original and modified signatures.
# ============================================================

number_batches <- ceiling(
  expected_cells / batch_size
)

stopifnot(
  number_batches == 101
)

batch_indices <- split(
  seq_len(expected_cells),

  ceiling(
    seq_len(expected_cells) /
      batch_size
  )
)

stopifnot(
  length(batch_indices) ==
    number_batches,

  identical(
    unlist(
      batch_indices,
      use.names = FALSE
    ),

    seq_len(expected_cells)
  ),

  max(lengths(batch_indices)) ==
    batch_size
)

cat("\n===== SSGSEA SCORING CONFIGURATION =====\n")

cat("Expression assay: RNA\n")

cat("Expression layer: data\n")

cat("Alpha:", alpha_value, "\n")

cat(
  "Minimum gene-set size:",
  minimum_gene_set_size,
  "\n"
)

cat(
  "Maximum gene-set size:",
  maximum_gene_set_size,
  "\n"
)

cat(
  "Internal normalization:",
  internal_normalization,
  "\n"
)

cat("Global normalization: TRUE\n")

cat("Normalization reference: Original 62 modules\n")

cat("Batch size:", batch_size, "\n")

cat("Number of batches:", number_batches, "\n")

cat("Parallel backend: SerialParam\n")

cat("Random seed:", seed, "\n")

cat(
  "Total scoring signatures:",
  length(all_modules),
  "\n"
)

# ============================================================
# 8. Prepare output matrices
# ============================================================

raw_score_matrix <- matrix(
  NA_real_,

  nrow = expected_cells,

  ncol = length(all_modules),

  dimnames = list(
    cell_ids,
    names(all_modules)
  )
)

batch_summary_list <- vector(
  "list",
  number_batches
)

# ============================================================
# 9. Calculate raw ssGSEA scores in batches
# ============================================================

cat("\nStarting ssGSEA scoring...\n")

set.seed(seed)

scoring_start <- Sys.time()

for (batch_number in seq_along(batch_indices)) {

  batch_start <- Sys.time()

  current_indices <- batch_indices[[batch_number]]

  batch_cell_ids <- cell_ids[current_indices]

  batch_expr <- expr[
    ,
    current_indices,
    drop = FALSE
  ]

  stopifnot(
    nrow(batch_expr) ==
      expected_expression_genes,

    ncol(batch_expr) ==
      length(current_indices),

    identical(
      rownames(batch_expr),
      expression_gene_ids
    ),

    identical(
      colnames(batch_expr),
      batch_cell_ids
    )
  )

  # ----------------------------------------------------------
  # 9.1 Create ssGSEA parameter object
  # ----------------------------------------------------------

  ssgsea_parameters <- GSVA::ssgseaParam(
    exprData = batch_expr,

    geneSets = all_modules,

    minSize = minimum_gene_set_size,

    maxSize = maximum_gene_set_size,

    alpha = alpha_value,

    normalize = internal_normalization
  )

  # ----------------------------------------------------------
  # 9.2 Calculate unnormalized ssGSEA scores
  # ----------------------------------------------------------

  batch_result <- GSVA::gsva(
    ssgsea_parameters,

    verbose = FALSE,

    BPPARAM = BiocParallel::SerialParam()
  )

  batch_result <- as.matrix(
    batch_result
  )

  stopifnot(
    !is.null(
      rownames(batch_result)
    ),

    !is.null(
      colnames(batch_result)
    ),

    !anyDuplicated(
      rownames(batch_result)
    ),

    !anyDuplicated(
      colnames(batch_result)
    ),

    setequal(
      rownames(batch_result),
      names(all_modules)
    ),

    setequal(
      colnames(batch_result),
      batch_cell_ids
    )
  )

  # ----------------------------------------------------------
  # 9.3 Align score matrix
  #
  # GSVA output: signatures x cells.
  # Required output: cells x signatures.
  # ----------------------------------------------------------

  batch_scores <- t(
    batch_result[
      names(all_modules),
      batch_cell_ids,
      drop = FALSE
    ]
  )

  stopifnot(
    nrow(batch_scores) ==
      length(current_indices),

    ncol(batch_scores) ==
      expected_total_signatures,

    identical(
      rownames(batch_scores),
      batch_cell_ids
    ),

    identical(
      colnames(batch_scores),
      names(all_modules)
    ),

    all(
      is.finite(batch_scores)
    )
  )

  raw_score_matrix[
    current_indices,
    names(all_modules)
  ] <- batch_scores

  batch_seconds <- as.numeric(
    difftime(
      Sys.time(),
      batch_start,
      units = "secs"
    )
  )

  batch_summary_list[[batch_number]] <- data.frame(
    Batch = batch_number,

    First_cell_index = min(current_indices),

    Last_cell_index = max(current_indices),

    Cells = length(current_indices),

    Expression_genes = nrow(batch_expr),

    Signatures = ncol(batch_scores),

    Minimum_raw_score = min(batch_scores),

    Maximum_raw_score = max(batch_scores),

    Runtime_seconds = batch_seconds,

    Validation = "PASS"
  )

  cat(
    "Batch",
    batch_number,
    "of",
    number_batches,

    "| Cells completed:",
    max(current_indices),
    "of",
    expected_cells,

    "| Validation: PASS",

    "| Runtime:",
    round(batch_seconds, 2),
    "seconds\n"
  )

  rm(
    batch_expr,
    ssgsea_parameters,
    batch_result,
    batch_scores
  )

  if (batch_number %% 10 == 0) {

    invisible(gc())
  }
}

scoring_end <- Sys.time()

scoring_seconds <- as.numeric(
  difftime(
    scoring_end,
    scoring_start,
    units = "secs"
  )
)

cat("\nssGSEA raw scoring completed.\n")

cat(
  "Scoring runtime:",
  scoring_seconds,
  "seconds\n"
)

cat(
  "Scoring runtime:",
  scoring_seconds / 60,
  "minutes\n"
)

# ============================================================
# 10. Validate completed batch calculations
# ============================================================

batch_summary <- do.call(
  rbind,
  batch_summary_list
)

rownames(batch_summary) <- NULL

stopifnot(
  nrow(batch_summary) ==
    number_batches,

  sum(batch_summary$Cells) ==
    expected_cells,

  all(
    batch_summary$Validation == "PASS"
  ),

  all(
    batch_summary$Signatures ==
      expected_total_signatures
  ),

  identical(
    batch_summary$Batch,
    seq_len(number_batches)
  ),

  nrow(raw_score_matrix) ==
    expected_cells,

  ncol(raw_score_matrix) ==
    expected_total_signatures,

  identical(
    rownames(raw_score_matrix),
    cell_ids
  ),

  identical(
    colnames(raw_score_matrix),
    names(all_modules)
  ),

  all(
    is.finite(raw_score_matrix)
  )
)

write.csv(
  batch_summary,

  result_path("_batch_summary.csv"),

  row.names = FALSE
)

cat(
  "\nAll batches verified:",
  number_batches,
  "\n"
)

cat("Batch validation: PASS\n")

cat(
  "Raw score dimensions:",
  dim(raw_score_matrix),
  "\n"
)

cat("Raw score quality: PASS\n")

# ============================================================
# 11. Save raw ssGSEA checkpoint
# ============================================================

checkpoint_file <- result_path(
  "_checkpoint.rds"
)

saveRDS(
  list(
    raw_score_matrix = raw_score_matrix,

    modules = all_modules,

    original_module_names = names(modules),

    cell_ids = cell_ids,

    selected_module = module_name,

    batch_size = batch_size,

    number_batches = number_batches,

    alpha = alpha_value,

    internal_normalization =
      internal_normalization,

    seed = seed,

    scoring_seconds = scoring_seconds,

    package_version = package_version
  ),

  checkpoint_file
)

stopifnot(
  file.exists(checkpoint_file),

  file.info(checkpoint_file)$size > 0
)

cat("\nRaw ssGSEA checkpoint saved.\n")

cat(
  "Checkpoint:",
  checkpoint_file,
  "\n"
)

# ============================================================
# 12. Calculate original global normalization factor
#
# IMPORTANT:
#
# The original ssGSEA normalization factor is
# the global range of raw scores:
#
# maximum raw original score -
# minimum raw original score
#
# Only the original 62 modules are included.
#
# LOGO signatures must not redefine this factor.
#
# Do not perform min-max normalization.
# Divide raw scores by the original score range.
# ============================================================

original_raw_scores <- raw_score_matrix[
  cell_ids,

  names(modules),

  drop = FALSE
]

stopifnot(
  nrow(original_raw_scores) ==
    expected_cells,

  ncol(original_raw_scores) ==
    expected_original_modules,

  all(
    is.finite(original_raw_scores)
  )
)

original_raw_minimum <- min(
  original_raw_scores
)

original_raw_maximum <- max(
  original_raw_scores
)

normalization_factor <-
  original_raw_maximum -
    original_raw_minimum

stopifnot(
  is.finite(normalization_factor),

  normalization_factor > 0
)

cat("\n===== GLOBAL NORMALIZATION =====\n")

cat(
  "Normalization reference modules:",
  ncol(original_raw_scores),
  "\n"
)

cat(
  "Minimum original raw score:",
  original_raw_minimum,
  "\n"
)

cat(
  "Maximum original raw score:",
  original_raw_maximum,
  "\n"
)

cat(
  "Global normalization factor:",
  normalization_factor,
  "\n"
)

cat(
  "Reference factor from Script 26:",
  17306.22,
  "(rounded reference)\n"
)

# Compare the rounded historical value for information.
# Exact reproducibility is evaluated using saved scores,
# not the rounded normalization factor.

cat(
  "Difference from rounded reference:",
  abs(normalization_factor - 17306.22),
  "\n"
)

# ============================================================
# 13. Apply the same normalization to all signatures
# ============================================================

score_matrix <- raw_score_matrix /
  normalization_factor

stopifnot(
  nrow(score_matrix) ==
    expected_cells,

  ncol(score_matrix) ==
    expected_total_signatures,

  identical(
    rownames(score_matrix),
    cell_ids
  ),

  identical(
    colnames(score_matrix),
    names(all_modules)
  ),

  all(
    is.finite(score_matrix)
  )
)

# The normalized range of the original 62 modules
# must equal one, within numerical tolerance.

original_normalized_range <- diff(
  range(
    score_matrix[
      ,
      names(modules),
      drop = FALSE
    ]
  )
)

stopifnot(
  abs(
    original_normalized_range - 1
  ) <= tolerance
)

normalization_table <- data.frame(
  Method = method,

  Module = module_name,

  Reference_modules =
    expected_original_modules,

  Reference_cells =
    expected_cells,

  Minimum_original_raw_score =
    original_raw_minimum,

  Maximum_original_raw_score =
    original_raw_maximum,

  Global_normalization_factor =
    normalization_factor,

  Original_normalized_range =
    original_normalized_range,

  Historical_rounded_factor =
    17306.22,

  Internal_normalization = FALSE,

  LOGO_signatures_in_reference = FALSE,

  Validation = "PASS"
)

write.csv(
  normalization_table,

  result_path("_normalization.csv"),

  row.names = FALSE
)

cat(
  "Original normalized score range:",
  original_normalized_range,
  "\n"
)

cat("Global normalization validation: PASS\n")

cat(
  "Normalized score dimensions:",
  dim(score_matrix),
  "\n"
)

cat("Score quality: PASS\n")

rm(
  original_raw_scores,
  raw_score_matrix
)

gc()

# ============================================================
# 14. Verify batch and signature-context consistency
#
# Recalculate the first 500 cells using only
# the original 62 signatures.
#
# Compare against the corresponding original
# signatures calculated with all 69 signatures.
#
# The same global normalization factor is used.
# ============================================================

cat("\n===== BATCH AND CONTEXT VALIDATION =====\n")

validation_indices <- batch_indices[[1]]

validation_cells <- cell_ids[
  validation_indices
]

validation_expr <- expr[
  ,
  validation_indices,
  drop = FALSE
]

validation_parameters <- GSVA::ssgseaParam(
  exprData = validation_expr,

  geneSets = modules,

  minSize = minimum_gene_set_size,

  maxSize = maximum_gene_set_size,

  alpha = alpha_value,

  normalize = FALSE
)

validation_result <- GSVA::gsva(
  validation_parameters,

  verbose = FALSE,

  BPPARAM = BiocParallel::SerialParam()
)

validation_result <- as.matrix(
  validation_result
)

stopifnot(
  setequal(
    rownames(validation_result),
    names(modules)
  ),

  setequal(
    colnames(validation_result),
    validation_cells
  ),

  all(
    is.finite(validation_result)
  )
)

validation_scores <- t(
  validation_result[
    names(modules),
    validation_cells,
    drop = FALSE
  ]
) / normalization_factor

context_difference <- max(
  abs(
    validation_scores -

      score_matrix[
        validation_cells,
        names(modules),
        drop = FALSE
      ]
  )
)

stopifnot(
  is.finite(context_difference),

  context_difference <= tolerance
)

context_validation <- data.frame(
  Method = method,

  Module = module_name,

  Validation_cells =
    length(validation_cells),

  Original_signatures = 62,

  Expanded_signatures = 69,

  Global_normalization_factor =
    normalization_factor,

  Maximum_absolute_difference =
    context_difference,

  Tolerance = tolerance,

  Validation = "PASS"
)

write.csv(
  context_validation,

  result_path("_context_validation.csv"),

  row.names = FALSE
)

cat(
  "Context validation cells:",
  length(validation_cells),
  "\n"
)

cat(
  "Maximum context difference:",
  context_difference,
  "\n"
)

cat("Batch/context validation: PASS\n")

rm(
  validation_expr,
  validation_parameters,
  validation_result,
  validation_scores,
  expr
)

gc()

# ============================================================
# 15. Verify all 62 original ssGSEA scores
# ============================================================

verification_list <- lapply(
  names(modules),

  function(current_module) {

    original_column <- paste0(
      method,
      "__",
      current_module
    )

    reference_score <-
      original_scores[[original_column]][original_index]

    recalculated_score <-
      score_matrix[, current_module]

    maximum_difference <- max(
      abs(
        reference_score -
          recalculated_score
      )
    )

    spearman_value <- suppressWarnings(
      cor(
        reference_score,
        recalculated_score,
        method = "spearman"
      )
    )

    pearson_value <- suppressWarnings(
      cor(
        reference_score,
        recalculated_score,
        method = "pearson"
      )
    )

    passed <- (
      maximum_difference <= tolerance &&

      is.finite(spearman_value) &&

      is.finite(pearson_value) &&

      abs(spearman_value - 1) <= tolerance &&

      abs(pearson_value - 1) <= tolerance
    )

    data.frame(
      Method = method,

      Module = current_module,

      Cells = expected_cells,

      Maximum_absolute_difference =
        maximum_difference,

      Spearman = spearman_value,

      Pearson = pearson_value,

      Tolerance = tolerance,

      Reproducibility = ifelse(
        passed,
        "PASS",
        "FAIL"
      )
    )
  }
)

verification <- do.call(
  rbind,
  verification_list
)

rownames(verification) <- NULL

stopifnot(
  nrow(verification) ==
    expected_original_modules
)

write.csv(
  verification,

  result_path("_verification.csv"),

  row.names = FALSE
)

number_passing <- sum(
  verification$Reproducibility == "PASS"
)

number_failing <- sum(
  verification$Reproducibility == "FAIL"
)

cat("\n===== ORIGINAL SCORE VERIFICATION =====\n")

cat(
  "Original modules verified:",
  nrow(verification),
  "\n"
)

cat("Modules passing:", number_passing, "\n")

cat("Modules failing:", number_failing, "\n")

target_verification <- verification[
  verification$Module == module_name,
  ,
  drop = FALSE
]

stopifnot(
  nrow(target_verification) == 1
)

cat("\nB cell identity verification:\n")

print(
  target_verification,
  row.names = FALSE
)

if (number_failing > 0) {

  cat("\nFailed modules:\n")

  print(
    verification[
      verification$Reproducibility == "FAIL",
      ,
      drop = FALSE
    ]
  )

  stop(
    paste(
      "Original ssGSEA score verification failed.",
      "The raw scoring checkpoint has been preserved.",
      "Do not interpret the LOGO results."
    )
  )
}

stopifnot(
  number_passing ==
    expected_original_modules
)

cat("\nOriginal score verification: PASS\n")

rm(
  original_scores,
  original_index
)

gc()

# ============================================================
# 16. Extract original and seven LOGO score vectors
# ============================================================

selected_scores <- score_matrix[
  cell_ids,

  selected_signatures,

  drop = FALSE
]

stopifnot(
  nrow(selected_scores) ==
    expected_cells,

  ncol(selected_scores) ==
    expected_relevant_signatures,

  all(
    is.finite(selected_scores)
  )
)

score_data <- data.frame(
  cell_id = cell_ids,

  selected_scores,

  check.names = FALSE,

  stringsAsFactors = FALSE
)

names(score_data) <- c(
  "cell_id",

  paste0(
    method,
    "__",
    selected_signatures
  )
)

stopifnot(
  nrow(score_data) ==
    expected_cells,

  ncol(score_data) == 9,

  !anyDuplicated(
    score_data$cell_id
  ),

  identical(
    score_data$cell_id,
    cell_ids
  )
)

saveRDS(
  score_data,

  result_path("_scores.rds")
)

write.csv(
  score_data,

  result_path("_scores.csv"),

  row.names = FALSE
)

cat("\nRelevant ssGSEA score vectors saved: 8\n")

cat(
  "New LOGO scores:",
  expected_cells * length(logo_modules),
  "\n"
)

rm(
  score_matrix,
  selected_scores
)

gc()

# ============================================================
# 17. Compare original and LOGO scores
#
# Primary metric:
# Spearman correlation.
#
# Ranking disruption:
# 1 - Spearman.
#
# Signed change:
# Modified score - Original score.
# ============================================================

original_column <- paste0(
  method,
  "__",
  module_name
)

original_vector <- score_data[[original_column]]

comparison_list <- lapply(
  original_genes,

  function(removed_gene) {

    logo_module_name <- paste0(
      module_name,
      "__LOGO__",
      removed_gene
    )

    logo_column <- paste0(
      method,
      "__",
      logo_module_name
    )

    modified_vector <- score_data[[logo_column]]

    stopifnot(
      length(modified_vector) ==
        expected_cells,

      all(
        is.finite(modified_vector)
      )
    )

    differences <- modified_vector -
      original_vector

    spearman_value <- cor(
      original_vector,
      modified_vector,
      method = "spearman"
    )

    pearson_value <- cor(
      original_vector,
      modified_vector,
      method = "pearson"
    )

    data.frame(
      Method = method,

      Module = module_name,

      LOGO_module = logo_module_name,

      Removed_gene = removed_gene,

      Original_module_size =
        length(original_genes),

      LOGO_module_size =
        length(logo_modules[[logo_module_name]]),

      Spearman = spearman_value,

      Pearson = pearson_value,

      Ranking_disruption =
        1 - spearman_value,

      Mean_signed_change =
        mean(differences),

      Mean_absolute_change =
        mean(abs(differences)),

      RMSE =
        sqrt(mean(differences^2))
    )
  }
)

comparison <- do.call(
  rbind,
  comparison_list
)

comparison <- comparison[
  order(comparison$Spearman),
  ,
  drop = FALSE
]

rownames(comparison) <- NULL

metric_columns <- c(
  "Spearman",
  "Pearson",
  "Ranking_disruption",
  "Mean_signed_change",
  "Mean_absolute_change",
  "RMSE"
)

# ============================================================
# 18. Validate comparison metrics
# ============================================================

stopifnot(
  nrow(comparison) ==
    expected_LOGO_variants,

  !anyDuplicated(
    comparison$Removed_gene
  ),

  setequal(
    comparison$Removed_gene,
    expected_genes
  ),

  all(
    comparison$Original_module_size ==
      expected_original_module_size
  ),

  all(
    comparison$LOGO_module_size ==
      expected_LOGO_module_size
  ),

  all(
    is.finite(
      as.matrix(
        comparison[, metric_columns]
      )
    )
  ),

  all(
    abs(comparison$Spearman) <=
      1 + tolerance
  ),

  all(
    abs(comparison$Pearson) <=
      1 + tolerance
  ),

  all(
    comparison$Mean_absolute_change >= 0
  ),

  all(
    comparison$RMSE >= 0
  ),

  all(
    abs(comparison$Mean_signed_change) <=
      comparison$Mean_absolute_change +
      tolerance
  ),

  all(
    comparison$Mean_absolute_change <=
      comparison$RMSE +
      tolerance
  ),

  max(
    abs(
      comparison$Ranking_disruption -
        (1 - comparison$Spearman)
    )
  ) <= tolerance
)

write.csv(
  comparison,

  result_path("_comparison.csv"),

  row.names = FALSE
)

cat("\n===== LOGO COMPARISON =====\n")

print(
  comparison[, c(
    "Removed_gene",
    "Spearman",
    "Pearson",
    "Ranking_disruption",
    "Mean_signed_change",
    "Mean_absolute_change",
    "RMSE"
  )],

  row.names = FALSE
)

cat("\nLOGO comparison validation: PASS\n")

# ============================================================
# 19. Visualization configuration
# ============================================================

plot_data <- comparison

plot_data$Removed_gene <- factor(
  plot_data$Removed_gene,

  levels = rev(
    comparison$Removed_gene
  )
)

subtitle_text <- paste(
  "ssGSEA | B cell identity module |",
  "7 individual gene removals |",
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
# 20. Save figures in PNG and PDF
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
# 21. Correlation lollipop plotting function
# ============================================================

make_correlation_plot <- function(
    metric,
    plot_title,
    x_title,
    point_colour
) {

  d <- plot_data

  d$Value <- d[[metric]]

  lower <- max(
    -1,

    floor(
      (min(d$Value) - 0.02) * 20
    ) / 20
  )

  lower <- min(
    lower,
    0.95
  )

  d$Axis_start <- lower

  ggplot(d) +

    geom_segment(
      aes(
        x = Axis_start,
        xend = Value,
        y = Removed_gene,
        yend = Removed_gene
      ),

      colour = "grey75",

      linewidth = 1.2
    ) +

    geom_point(
      aes(
        x = Value,
        y = Removed_gene
      ),

      colour = point_colour,

      size = 4
    ) +

    geom_text(
      aes(
        x = Value,

        y = Removed_gene,

        label = sprintf(
          "%.4f",
          Value
        )
      ),

      hjust = -0.2,

      size = 4
    ) +

    scale_x_continuous(
      breaks = function(limits) {

        b <- pretty(
          c(lower, 1),
          n = 5
        )

        b[b >= lower & b <= 1]
      }
    ) +

    coord_cartesian(
      xlim = c(
        lower,
        1.06
      ),

      clip = "off"
    ) +

    labs(
      title = plot_title,

      subtitle = subtitle_text,

      x = x_title,

      y = "Removed gene",

      caption = paste0(
        "Higher correlation indicates greater stability. ",
        "Zoomed x-axis starts at ",
        sprintf("%.2f", lower),
        "; 1.0 is the maximum possible correlation."
      )
    ) +

    thesis_theme
}

# ============================================================
# 22. Figure 1: Spearman correlation
# ============================================================

p1 <- make_correlation_plot(
  metric = "Spearman",

  plot_title =
    "Cell ranking stability after gene removal",

  x_title =
    "Spearman correlation",

  point_colour =
    "#326B9D"
)

save_figure(
  p1,
  "Spearman"
)

# ============================================================
# 23. Figure 2: Pearson correlation
# ============================================================

p2 <- make_correlation_plot(
  metric = "Pearson",

  plot_title =
    "Linear score stability after gene removal",

  x_title =
    "Pearson correlation",

  point_colour =
    "#26835B"
)

save_figure(
  p2,
  "Pearson"
)

# ============================================================
# 24. General impact plotting function
# ============================================================

make_impact_plot <- function(
    metric,
    plot_title,
    x_title,
    fill_colour,
    caption_text
) {

  d <- plot_data

  d$Value <- d[[metric]]

  ggplot(
    d,

    aes(
      x = Value,

      y = reorder(
        Removed_gene,
        Value
      )
    )
  ) +

    geom_col(
      fill = fill_colour,

      width = 0.65
    ) +

    geom_text(
      aes(
        label = sprintf(
          "%.4f",
          Value
        )
      ),

      hjust = -0.15,

      size = 4
    ) +

    scale_x_continuous(
      expand = expansion(
        mult = c(
          0,
          0.25
        )
      )
    ) +

    labs(
      title = plot_title,

      subtitle = subtitle_text,

      x = x_title,

      y = "Removed gene",

      caption = caption_text
    ) +

    thesis_theme
}

# ============================================================
# 25. Figure 3: Ranking disruption
# ============================================================

p3 <- make_impact_plot(
  metric = "Ranking_disruption",

  plot_title =
    "Individual gene influence on cell ranking",

  x_title =
    "Ranking disruption (1 - Spearman)",

  fill_colour =
    "#C65D57",

  caption_text = paste(
    "Higher values indicate greater disruption",
    "of the original cell rankings."
  )
)

save_figure(
  p3,
  "ranking_disruption"
)

# ============================================================
# 26. Figure 4: Mean signed score change
# ============================================================

signed_data <- plot_data

signed_data$Direction <- ifelse(
  signed_data$Mean_signed_change >
    tolerance,

  "Increase",

  ifelse(
    signed_data$Mean_signed_change <
      -tolerance,

    "Decrease",

    "Unchanged"
  )
)

signed_data$Label_position <- ifelse(
  signed_data$Mean_signed_change >= 0,

  -0.15,

  1.15
)

p4 <- ggplot(
  signed_data,

  aes(
    x = Mean_signed_change,

    y = reorder(
      Removed_gene,
      Mean_signed_change
    ),

    fill = Direction
  )
) +

  geom_col(
    width = 0.65
  ) +

  geom_vline(
    xintercept = 0,

    colour = "grey40"
  ) +

  geom_text(
    aes(
      label = sprintf(
        "%+.4f",
        Mean_signed_change
      ),

      hjust = Label_position
    ),

    size = 4
  ) +

  scale_fill_manual(
    values = c(
      Increase = "#326B9D",

      Decrease = "#C65D57",

      Unchanged = "#999999"
    )
  ) +

  scale_x_continuous(
    expand = expansion(
      mult = c(
        0.25,
        0.25
      )
    )
  ) +

  labs(
    title = "Direction of module score change",

    subtitle = subtitle_text,

    x = "Mean signed change",

    y = "Removed gene",

    caption = paste(
      "Modified score minus original score.",
      "Positive values indicate an average increase."
    )
  ) +

  thesis_theme

save_figure(
  p4,
  "signed_change"
)

# ============================================================
# 27. Figure 5: Mean absolute score change
# ============================================================

p5 <- make_impact_plot(
  metric = "Mean_absolute_change",

  plot_title =
    "Magnitude of module score change",

  x_title =
    "Mean absolute change",

  fill_colour =
    "#7666A8",

  caption_text = paste(
    "Higher values indicate larger absolute",
    "changes in ssGSEA scores."
  )
)

save_figure(
  p5,
  "absolute_change"
)

# ============================================================
# 28. Figure 6: RMSE
# ============================================================

p6 <- make_impact_plot(
  metric = "RMSE",

  plot_title =
    "Root mean squared score difference",

  x_title =
    "RMSE",

  fill_colour =
    "#B5813B",

  caption_text = paste(
    "Higher RMSE indicates larger score deviations.",
    "RMSE is expressed on the ssGSEA score scale."
  )
)

save_figure(
  p6,
  "RMSE"
)

# ============================================================
# 29. Figure 7: Summary heatmap
#
# Tile labels contain original numerical values.
#
# Colours represent independently scaled impact
# within each comparison metric.
#
# Correlation impact = 1 - correlation.
# Signed change impact = absolute signed change.
# Other metrics = raw nonnegative impact.
# ============================================================

metric_labels <- c(
  Spearman = "Spearman",

  Pearson = "Pearson",

  Ranking_disruption =
    "Ranking disruption",

  Mean_signed_change =
    "Signed change",

  Mean_absolute_change =
    "Absolute change",

  RMSE = "RMSE"
)

heatmap_list <- lapply(
  metric_columns,

  function(metric) {

    raw_values <- comparison[[metric]]

    impact_values <- if (
      metric %in% c(
        "Spearman",
        "Pearson"
      )
    ) {

      1 - raw_values

    } else if (
      metric == "Mean_signed_change"
    ) {

      abs(raw_values)

    } else {

      raw_values
    }

    impact_range <- range(
      impact_values
    )

    range_difference <- diff(
      impact_range
    )

    scaled_values <- if (
      range_difference > 0
    ) {

      (
        impact_values -
          impact_range[1]
      ) / range_difference

    } else {

      rep(
        0,
        length(impact_values)
      )
    }

    data.frame(
      Removed_gene =
        comparison$Removed_gene,

      Metric =
        metric_labels[[metric]],

      Raw_value =
        raw_values,

      Scaled_impact =
        scaled_values
    )
  }
)

heatmap_data <- do.call(
  rbind,
  heatmap_list
)

stopifnot(
  nrow(heatmap_data) == 42,

  all(
    is.finite(
      heatmap_data$Scaled_impact
    )
  )
)

heatmap_data$Metric <- factor(
  heatmap_data$Metric,

  levels = unname(
    metric_labels
  )
)

heatmap_data$Removed_gene <- factor(
  heatmap_data$Removed_gene,

  levels = rev(
    comparison$Removed_gene
  )
)

p7 <- ggplot(
  heatmap_data,

  aes(
    x = Metric,

    y = Removed_gene,

    fill = Scaled_impact
  )
) +

  geom_tile(
    colour = "white",

    linewidth = 0.8
  ) +

  geom_text(
    aes(
      label = sprintf(
        "%.4f",
        Raw_value
      ),

      colour =
        Scaled_impact > 0.6
    ),

    size = 4
  ) +

  scale_colour_manual(
    values = c(
      "TRUE" = "white",

      "FALSE" = "black"
    ),

    guide = "none"
  ) +

  scale_fill_gradient(
    low = "#FFF5F0",

    high = "#A50F15",

    limits = c(0, 1),

    name = "Relative\nimpact"
  ) +

  labs(
    title = "ssGSEA LOGO gene influence summary",

    subtitle = subtitle_text,

    x = "Comparison metric",

    y = "Removed gene",

    caption = paste(
      "Tile labels show raw metric values.",
      "Colours represent impact scaled independently",
      "within each metric."
    )
  ) +

  thesis_theme +

  theme(
    panel.grid = element_blank(),

    axis.text.x = element_text(
      angle = 35,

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
# 30. Verify generated figures
# ============================================================

stopifnot(
  length(saved_files) == 14,

  !anyDuplicated(saved_files),

  sum(
    grepl(
      "\\.png$",
      saved_files
    )
  ) == 7,

  sum(
    grepl(
      "\\.pdf$",
      saved_files
    )
  ) == 7,

  all(
    file.exists(saved_files)
  ),

  all(
    file.info(saved_files)$size > 0
  )
)

cat("\nFigure verification: PASS\n")

# ============================================================
# 31. Save methodological notes
# ============================================================

notes <- c(

  "Branch B: Biological robustness.",

  "Dataset: WuImmune.",

  "Method: ssGSEA.",

  paste(
    "GSVA version:",
    package_version
  ),

  paste(
    "Seurat version:",
    packageVersion("Seurat")
  ),

  paste(
    "BiocParallel version:",
    packageVersion("BiocParallel")
  ),

  paste(
    "Selected module:",
    module_name
  ),

  paste(
    "Original genes:",
    paste(
      original_genes,
      collapse = ", "
    )
  ),

  "Original module size: 7.",

  "LOGO module size: 6.",

  "Seven individual gene removal experiments.",

  "50,063 cells and 29,733 expression genes.",

  "Normalized RNA expression from assay RNA, layer data.",

  "All expression genes retained as ranking input.",

  "No highly variable gene filtering before scoring.",

  "GSVA::ssgseaParam used.",

  "GSVA::gsva used to calculate ssGSEA scores.",

  "Original 62 modules retained in original order.",

  "Seven LOGO variants appended.",

  "Total scoring signatures: 69.",

  "Eight relevant score vectors saved.",

  paste(
    "Alpha:",
    alpha_value
  ),

  paste(
    "Minimum gene-set size:",
    minimum_gene_set_size
  ),

  paste(
    "Maximum gene-set size:",
    maximum_gene_set_size
  ),

  "Internal ssGSEA normalization disabled.",

  "No independent normalization within batches.",

  "Global normalization performed after all batches.",

  "Global normalization reference: original 62 modules only.",

  paste(
    "Global normalization factor:",
    format(
      normalization_factor,
      digits = 17
    )
  ),

  paste(
    "Normalization calculated as the maximum",
    "original raw score minus the minimum",
    "original raw score."
  ),

  paste(
    "Raw scores divided by the normalization factor.",
    "The minimum score is not subtracted."
  ),

  paste(
    "The same normalization factor applied",
    "to all original and LOGO signatures."
  ),

  "LOGO variants do not redefine the normalization factor.",

  paste(
    "Batch size:",
    batch_size
  ),

  paste(
    "Number of batches:",
    number_batches
  ),

  "Parallel backend: BiocParallel::SerialParam().",

  paste(
    "Random seed:",
    seed
  ),

  "All batch validation checks: PASS.",

  "Batch and signature-context validation: PASS.",

  paste(
    "Maximum context validation difference:",
    context_difference
  ),

  "Raw 69-signature checkpoint saved.",

  paste(
    "All 62 original module scores compared against",
    "previously saved ssGSEA reference scores."
  ),

  paste(
    "Original score verification tolerance:",
    tolerance
  ),

  "All 62 original module verification checks: PASS.",

  paste(
    "Maximum original target-module score difference:",
    target_verification$Maximum_absolute_difference
  ),

  paste(
    "Gene removal changes signature composition",
    "and signature size."
  ),

  paste(
    "Observed score differences reflect the complete",
    "ssGSEA scoring procedure after individual gene removal."
  ),

  "Primary robustness metric: Spearman correlation.",

  "Ranking disruption = 1 - Spearman.",

  "Pearson measures linear score similarity.",

  "Signed change = modified score minus original score.",

  "Absolute change and RMSE measure numerical deviations.",

  paste(
    "Raw score magnitudes should not be directly",
    "compared across scoring methods."
  ),

  paste(
    "Summary heatmap colours use independent",
    "min-max scaling within each impact metric."
  ),

  paste(
    "Ranking robustness alone does not establish",
    "biological discrimination or causal gene importance."
  ),

  "Biological specificity will be evaluated in Script 34e_11.",

  "Original score files remain unchanged.",

  "Previous module results remain unchanged.",

  "Other B cell identity scoring results remain unchanged."
)

writeLines(
  notes,

  result_path("_methodological_notes.txt")
)

# ============================================================
# 32. Save runtime information
# ============================================================

total_seconds <- as.numeric(
  difftime(
    Sys.time(),
    start_time,
    units = "secs"
  )
)

runtime_table <- data.frame(
  Method = method,

  Module = module_name,

  GSVA_version = package_version,

  Seurat_version = as.character(
    packageVersion("Seurat")
  ),

  Cells = expected_cells,

  Expression_genes =
    expected_expression_genes,

  Original_modules =
    expected_original_modules,

  Original_module_size =
    length(original_genes),

  LOGO_module_size =
    length(original_genes) - 1,

  LOGO_variants =
    length(logo_modules),

  Total_scoring_signatures =
    length(all_modules),

  Relevant_signatures_saved =
    length(selected_signatures),

  Original_modules_verified =
    number_passing,

  New_LOGO_scores =
    expected_cells * length(logo_modules),

  Batch_size = batch_size,

  Number_batches = number_batches,

  Alpha = alpha_value,

  Minimum_gene_set_size =
    minimum_gene_set_size,

  Maximum_gene_set_size =
    maximum_gene_set_size,

  Internal_normalization =
    internal_normalization,

  Global_normalization = TRUE,

  Normalization_reference_modules = 62,

  Global_normalization_factor =
    normalization_factor,

  Batch_context_validation = "PASS",

  Maximum_context_difference =
    context_difference,

  Parallel_backend = "SerialParam",

  Seed = seed,

  Original_score_verification = "PASS",

  Maximum_original_score_difference =
    target_verification$Maximum_absolute_difference,

  Scoring_runtime_seconds =
    scoring_seconds,

  Total_runtime_seconds =
    total_seconds
)

write.csv(
  runtime_table,

  result_path("_runtime.csv"),

  row.names = FALSE
)

# ============================================================
# 33. Verify numerical output files
# ============================================================

required_outputs <- file.path(
  output_dir,

  paste0(
    prefix,

    c(
      "_checkpoint.rds",

      "_batch_summary.csv",

      "_normalization.csv",

      "_context_validation.csv",

      "_scores.rds",

      "_scores.csv",

      "_comparison.csv",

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
# 34. Identify gene influence results
# ============================================================

most_influential_genes <- comparison$Removed_gene[
  comparison$Spearman ==
    min(comparison$Spearman)
]

least_influential_genes <- comparison$Removed_gene[
  comparison$Spearman ==
    max(comparison$Spearman)
]

# ============================================================
# 35. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat("Method:", method, "\n")

cat("Module:", module_name, "\n")

cat("Cells:", expected_cells, "\n")

cat(
  "Original modules verified:",
  number_passing,
  "\n"
)

cat("Original score verification: PASS\n")

cat(
  "Maximum absolute original module score difference:",
  target_verification$Maximum_absolute_difference,
  "\n"
)

cat(
  "Original module genes:",
  length(original_genes),
  "\n"
)

cat(
  "LOGO variants:",
  length(logo_modules),
  "\n"
)

cat(
  "Total signatures scored:",
  length(all_modules),
  "\n"
)

cat(
  "Batch size:",
  batch_size,
  "\n"
)

cat(
  "Batches completed:",
  number_batches,
  "\n"
)

cat("Batch validation: PASS\n")

cat("Alpha:", alpha_value, "\n")

cat(
  "Internal normalization:",
  internal_normalization,
  "\n"
)

cat("Global normalization: TRUE\n")

cat("Normalization reference modules: 62\n")

cat(
  "Global normalization factor:",
  normalization_factor,
  "\n"
)

cat("Global normalization validation: PASS\n")

cat("Batch/context validation: PASS\n")

cat(
  "Maximum context difference:",
  context_difference,
  "\n"
)

cat("Relevant score vectors saved: 8\n")

cat(
  "New LOGO scores:",
  expected_cells * length(logo_modules),
  "\n"
)

cat(
  "Most influential gene(s) by Spearman:",
  paste(
    most_influential_genes,
    collapse = "; "
  ),
  "\n"
)

cat(
  "Least influential gene(s) by Spearman:",
  paste(
    least_influential_genes,
    collapse = "; "
  ),
  "\n"
)

cat("Figures generated: 7\n")

cat("PNG files: 7\n")

cat("PDF files: 7\n")

cat("Figure verification: PASS\n")

cat("Output file verification: PASS\n")

cat(
  "Scoring runtime:",
  scoring_seconds,
  "seconds\n"
)

cat(
  "Total runtime:",
  total_seconds,
  "seconds\n"
)

cat("Original score files unchanged.\n")

cat("Previous module results unchanged.\n")

cat("Other B cell identity scoring results unchanged.\n")

cat(
  "Checkpoint:",
  checkpoint_file,
  "\n"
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
  "\nScript 34e_07 completed successfully.\n"
)
