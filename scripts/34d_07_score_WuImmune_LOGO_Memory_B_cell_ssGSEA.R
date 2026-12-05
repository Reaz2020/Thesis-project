# ============================================================
# Script 34d_07
# ssGSEA leave-one-gene-out scoring
# Module: Memory_B_cell
# Dataset: WuImmune
# Branch B: Biological robustness
#
# Original modules: 62
# LOGO variants: 6
# Total scoring signatures: 68
#
# Batch size: 500
# Alpha: 0.25
# Internal normalization: FALSE
# Global normalization based on original 62 modules
#
# Original scores verified before LOGO comparison.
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

module_name <- "Memory_B_cell_module"

prefix <- "WuImmune_LOGO_Memory_B_cell_ssGSEA"

expected_genes <- c(
  "CD27",
  "TNFRSF13B",
  "BANK1",
  "CD80",
  "IGHG1",
  "IGHA1"
)

expected_cells <- 50063

expected_expression_genes <- 29733

expected_original_modules <- 62

expected_LOGO_variants <- 6

expected_total_signatures <- 68

batch_size <- 500

validation_cells <- 100

alpha <- 0.25

seed <- 123

tolerance <- 1e-10

expression_file <- "data/WuImmune_reclustered.rds"

module_file <- "data/WuImmune_62_modules_available.rds"

original_score_file <- "results/WuImmune_ssGSEA_scores.rds"

output_dir <- "results/LOGO/Memory_B_cell"

figure_dir <- file.path(
  "figures",
  "Leave_out_genes",
  "Memory_B_cell",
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

package_version <- as.character(
  packageVersion("GSVA")
)

cat("\n===== MEMORY B CELL SSGSEA LOGO =====\n")

cat("Method:", method, "\n")
cat("Module:", module_name, "\n")
cat("GSVA version:", package_version, "\n")
cat("Batch size:", batch_size, "\n")
cat("Alpha:", alpha, "\n")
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
    "Missing input files: ",
    paste(
      required_files[!file.exists(required_files)],
      collapse = "; "
    )
  )
}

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
  length(original_genes) == 6,

  !anyNA(original_genes),

  !anyDuplicated(original_genes),

  setequal(
    original_genes,
    expected_genes
  ),

  all(
    original_genes %in% expression_gene_ids
  )
)

cat("\nOriginal module genes:\n")

print(original_genes)

cat("\nOriginal module validation: PASS\n")

# ============================================================
# 5. Generate six LOGO variants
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
  length(logo_modules) == expected_LOGO_variants,

  all(lengths(logo_modules) == 5),

  !anyDuplicated(names(logo_modules))
)

for (i in seq_along(original_genes)) {

  removed_gene <- original_genes[i]

  remaining_genes <- logo_modules[[i]]

  stopifnot(
    !removed_gene %in% remaining_genes,

    setequal(
      remaining_genes,
      setdiff(original_genes, removed_gene)
    )
  )
}

# Preserve all original modules in original order.
# Append six modified Memory B cell signatures.

all_modules <- c(
  modules,
  logo_modules
)

stopifnot(
  length(all_modules) == expected_total_signatures,

  !anyDuplicated(names(all_modules)),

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
# 6. Load previously saved original ssGSEA scores
# ============================================================

original_scores <- readRDS(original_score_file)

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
    original_columns %in% names(original_scores)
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
# 7. Raw ssGSEA scoring function
#
# Internal normalization is disabled.
#
# Global normalization will be applied only after
# all cells and signatures have been scored.
# ============================================================

calculate_raw_ssgsea <- function(
    expression_matrix,
    gene_sets
) {

  expected_batch_cells <- colnames(expression_matrix)

  expected_signatures <- names(gene_sets)

  stopifnot(
    !is.null(expected_batch_cells),

    !is.null(expected_signatures),

    !anyDuplicated(expected_batch_cells),

    !anyDuplicated(expected_signatures)
  )

  param <- GSVA::ssgseaParam(
    exprData = expression_matrix,

    geneSets = gene_sets,

    minSize = 1,

    maxSize = Inf,

    alpha = alpha,

    normalize = FALSE
  )

  result <- GSVA::gsva(
    param,

    verbose = FALSE,

    BPPARAM = BiocParallel::SerialParam()
  )

  result <- as.matrix(result)

  stopifnot(
    nrow(result) == length(expected_signatures),

    ncol(result) == length(expected_batch_cells),

    !anyDuplicated(rownames(result)),

    !anyDuplicated(colnames(result)),

    setequal(
      rownames(result),
      expected_signatures
    ),

    setequal(
      colnames(result),
      expected_batch_cells
    )
  )

  result <- result[
    expected_signatures,
    expected_batch_cells,
    drop = FALSE
  ]

  stopifnot(
    all(is.finite(result))
  )

  result
}

# ============================================================
# 8. Validate batch equivalence
#
# Compare raw scores obtained from 100 cells together
# with scores from the same cells in two smaller batches.
#
# This checks that batching does not change raw scores
# for the tested subset.
# ============================================================

cat("\n===== BATCH EQUIVALENCE VALIDATION =====\n")

validation_index <- seq_len(validation_cells)

validation_expr <- expr[
  ,
  validation_index,
  drop = FALSE
]

validation_cell_ids <- colnames(validation_expr)

set.seed(seed)

validation_full <- calculate_raw_ssgsea(
  expression_matrix = validation_expr,

  gene_sets = all_modules
)

validation_first <- calculate_raw_ssgsea(
  expression_matrix = validation_expr[
    ,
    1:50,
    drop = FALSE
  ],

  gene_sets = all_modules
)

validation_second <- calculate_raw_ssgsea(
  expression_matrix = validation_expr[
    ,
    51:100,
    drop = FALSE
  ],

  gene_sets = all_modules
)

validation_split <- cbind(
  validation_first,
  validation_second
)

validation_split <- validation_split[
  names(all_modules),
  validation_cell_ids,
  drop = FALSE
]

batch_equivalence_difference <- max(
  abs(
    validation_full -
      validation_split
  )
)

batch_equivalence_pass <- (
  batch_equivalence_difference <= tolerance
)

cat(
  "Validation cells:",
  validation_cells,
  "\n"
)

cat(
  "Maximum batch equivalence difference:",
  batch_equivalence_difference,
  "\n"
)

cat(
  "Batch equivalence:",
  ifelse(
    batch_equivalence_pass,
    "PASS",
    "FAIL"
  ),
  "\n"
)

# ============================================================
# 9. Validate signature context independence
#
# Compare original 62 signatures scored alone
# with the same original 62 signatures when
# the six LOGO variants are included.
#
# Raw scores must remain unchanged.
# ============================================================

cat("\n===== SIGNATURE CONTEXT VALIDATION =====\n")

validation_original_only <- calculate_raw_ssgsea(
  expression_matrix = validation_expr,

  gene_sets = modules
)

validation_original_with_logo <- validation_full[
  names(modules),
  validation_cell_ids,
  drop = FALSE
]

signature_context_difference <- max(
  abs(
    validation_original_only -
      validation_original_with_logo
  )
)

signature_context_pass <- (
  signature_context_difference <= tolerance
)

cat(
  "Maximum signature context difference:",
  signature_context_difference,
  "\n"
)

cat(
  "Signature context validation:",
  ifelse(
    signature_context_pass,
    "PASS",
    "FAIL"
  ),
  "\n"
)

validation_summary <- data.frame(
  Method = method,

  Module = module_name,

  Test = c(
    "Batch_equivalence",
    "Signature_context"
  ),

  Validation_cells = validation_cells,

  Maximum_absolute_difference = c(
    batch_equivalence_difference,
    signature_context_difference
  ),

  Tolerance = tolerance,

  Validation = c(
    ifelse(
      batch_equivalence_pass,
      "PASS",
      "FAIL"
    ),

    ifelse(
      signature_context_pass,
      "PASS",
      "FAIL"
    )
  )
)

write.csv(
  validation_summary,

  file.path(
    output_dir,
    paste0(prefix, "_validation.csv")
  ),

  row.names = FALSE
)

if (
  !batch_equivalence_pass ||
  !signature_context_pass
) {

  stop(
    paste(
      "ssGSEA preliminary validation failed.",
      "Full scoring has not been started."
    )
  )
}

rm(
  validation_expr,

  validation_full,

  validation_first,

  validation_second,

  validation_split,

  validation_original_only,

  validation_original_with_logo
)

gc()

cat("\nPreliminary ssGSEA validations: PASS\n")

# ============================================================
# 10. Prepare full scoring batches
# ============================================================

batch_starts <- seq(
  from = 1,
  to = expected_cells,
  by = batch_size
)

number_of_batches <- length(batch_starts)

stopifnot(
  number_of_batches == 101
)

raw_score_matrix <- matrix(
  NA_real_,

  nrow = expected_cells,

  ncol = length(all_modules),

  dimnames = list(
    cell_ids,
    names(all_modules)
  )
)

completed_cells <- rep(
  FALSE,
  expected_cells
)

batch_results <- vector(
  "list",
  number_of_batches
)

cat("\n===== SSGSEA SCORING CONFIGURATION =====\n")

cat("Batch size:", batch_size, "\n")
cat("Number of batches:", number_of_batches, "\n")
cat("Total signatures:", length(all_modules), "\n")
cat("Alpha:", alpha, "\n")
cat("Internal normalization: FALSE\n")
cat("Global normalization: original 62 modules\n")
cat("Parallel backend: SerialParam\n")

# ============================================================
# 11. Run full batched raw ssGSEA scoring
# ============================================================

cat("\nStarting full ssGSEA scoring...\n")

set.seed(seed)

scoring_start <- Sys.time()

for (batch_number in seq_along(batch_starts)) {

  batch_start_time <- Sys.time()

  first_cell <- batch_starts[batch_number]

  last_cell <- min(
    first_cell + batch_size - 1,
    expected_cells
  )

  batch_index <- seq.int(
    first_cell,
    last_cell
  )

  batch_cells <- cell_ids[batch_index]

  stopifnot(
    !any(completed_cells[batch_index])
  )

  cat(
    "\nProcessing batch",

    batch_number,

    "of",

    number_of_batches,

    "| Cells:",

    first_cell,

    "to",

    last_cell,

    "\n"
  )

  batch_expr <- expr[
    ,
    batch_index,
    drop = FALSE
  ]

  stopifnot(
    nrow(batch_expr) == expected_expression_genes,

    ncol(batch_expr) == length(batch_cells),

    identical(
      rownames(batch_expr),
      expression_gene_ids
    ),

    identical(
      colnames(batch_expr),
      batch_cells
    )
  )

  batch_raw <- calculate_raw_ssgsea(
    expression_matrix = batch_expr,

    gene_sets = all_modules
  )

  batch_score_matrix <- t(batch_raw)

  stopifnot(
    identical(
      rownames(batch_score_matrix),
      batch_cells
    ),

    identical(
      colnames(batch_score_matrix),
      names(all_modules)
    ),

    all(is.finite(batch_score_matrix))
  )

  raw_score_matrix[
    batch_index,
    names(all_modules)
  ] <- batch_score_matrix

  completed_cells[batch_index] <- TRUE

  batch_seconds <- as.numeric(
    difftime(
      Sys.time(),
      batch_start_time,
      units = "secs"
    )
  )

  batch_results[[batch_number]] <- data.frame(
    Batch = batch_number,

    First_cell = first_cell,

    Last_cell = last_cell,

    Number_of_cells = length(batch_cells),

    Signatures = length(all_modules),

    Runtime_seconds = batch_seconds,

    Validation = "PASS"
  )

  cat(
    "Batch",

    batch_number,

    "| Validation: PASS",

    "| Runtime:",

    round(batch_seconds, 2),

    "seconds\n"
  )

  rm(
    batch_expr,
    batch_raw,
    batch_score_matrix
  )

  if (
    batch_number %% 10 == 0 ||
    batch_number == number_of_batches
  ) {

    gc()

    cat(
      "Completed cells:",

      sum(completed_cells),

      "/",

      expected_cells,

      "\n"
    )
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

# ============================================================
# 12. Validate full raw scoring matrix
# ============================================================

stopifnot(
  all(completed_cells),

  sum(completed_cells) == expected_cells,

  nrow(raw_score_matrix) == expected_cells,

  ncol(raw_score_matrix) == expected_total_signatures,

  identical(
    rownames(raw_score_matrix),
    cell_ids
  ),

  identical(
    colnames(raw_score_matrix),
    names(all_modules)
  ),

  all(is.finite(raw_score_matrix))
)

batch_summary <- do.call(
  rbind,
  batch_results
)

stopifnot(
  nrow(batch_summary) == number_of_batches,

  sum(batch_summary$Number_of_cells) == expected_cells,

  all(batch_summary$Validation == "PASS")
)

write.csv(
  batch_summary,

  file.path(
    output_dir,
    paste0(prefix, "_batch_summary.csv")
  ),

  row.names = FALSE
)

cat("\nRaw ssGSEA scoring completed.\n")

cat(
  "Scoring runtime:",
  scoring_seconds,
  "seconds\n"
)

cat(
  "Raw score dimensions:",
  dim(raw_score_matrix),
  "\n"
)

cat("Raw score quality: PASS\n")

cat(
  "All batches verified:",
  number_of_batches,
  "\n"
)

# ============================================================
# 13. Save raw scoring checkpoint
#
# Preserve expensive raw calculations before
# normalization, verification and plotting.
# ============================================================

checkpoint_file <- file.path(
  output_dir,
  paste0(prefix, "_checkpoint.rds")
)

saveRDS(
  list(
    raw_scores = raw_score_matrix,

    modules = all_modules,

    cell_ids = cell_ids,

    selected_module = module_name,

    batch_size = batch_size,

    alpha = alpha,

    normalize = FALSE,

    batch_equivalence_difference =
      batch_equivalence_difference,

    signature_context_difference =
      signature_context_difference,

    scoring_seconds = scoring_seconds,

    package_version = package_version,

    seed = seed
  ),

  checkpoint_file
)

stopifnot(
  file.exists(checkpoint_file),

  file.info(checkpoint_file)$size > 0
)

cat("Raw ssGSEA checkpoint saved.\n")

cat("Checkpoint:", checkpoint_file, "\n")

rm(expr)

gc()

# ============================================================
# 14. Global normalization
#
# CRITICAL:
#
# Derive normalization factor from the raw scores of
# the ORIGINAL 62 modules across ALL 50,063 cells.
#
# normalization_factor = maximum - minimum
#
# Apply this same factor to every original and
# modified signature.
#
# Do not normalize individual batches.
# Do not normalize individual signatures.
# Do not subtract the global minimum.
# Do not include LOGO variants in the denominator.
# ============================================================

cat("\n===== GLOBAL SSGSEA NORMALIZATION =====\n")

original_raw_scores <- raw_score_matrix[
  ,
  names(modules),
  drop = FALSE
]

stopifnot(
  nrow(original_raw_scores) == expected_cells,

  ncol(original_raw_scores) == expected_original_modules,

  all(is.finite(original_raw_scores))
)

original_raw_minimum <- min(original_raw_scores)

original_raw_maximum <- max(original_raw_scores)

normalization_factor <- (
  original_raw_maximum -
    original_raw_minimum
)

stopifnot(
  is.finite(normalization_factor),

  normalization_factor > 0
)

score_matrix <- raw_score_matrix /
  normalization_factor

stopifnot(
  nrow(score_matrix) == expected_cells,

  ncol(score_matrix) == expected_total_signatures,

  identical(
    rownames(score_matrix),
    cell_ids
  ),

  identical(
    colnames(score_matrix),
    names(all_modules)
  ),

  all(is.finite(score_matrix))
)

normalization_summary <- data.frame(
  Method = method,

  Module = module_name,

  Reference_modules = expected_original_modules,

  Reference_cells = expected_cells,

  Raw_minimum = original_raw_minimum,

  Raw_maximum = original_raw_maximum,

  Normalization_factor = normalization_factor,

  LOGO_variants_in_denominator = FALSE,

  Internal_normalization = FALSE,

  Normalization = "Raw_score_divided_by_original62_range"
)

write.csv(
  normalization_summary,

  file.path(
    output_dir,
    paste0(prefix, "_normalization.csv")
  ),

  row.names = FALSE
)

cat(
  "Original raw minimum:",
  original_raw_minimum,
  "\n"
)

cat(
  "Original raw maximum:",
  original_raw_maximum,
  "\n"
)

cat(
  "Global normalization factor:",
  normalization_factor,
  "\n"
)

cat(
  "Normalization reference modules:",
  expected_original_modules,
  "\n"
)

cat("Global normalization: PASS\n")

cat(
  "Normalized score dimensions:",
  dim(score_matrix),
  "\n"
)

rm(
  original_raw_scores,
  raw_score_matrix
)

gc()

# ============================================================
# 15. Verify all 62 original ssGSEA modules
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

    stopifnot(
      length(reference_score) == expected_cells,

      length(recalculated_score) == expected_cells,

      all(is.finite(reference_score)),

      all(is.finite(recalculated_score))
    )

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
  nrow(verification) == expected_original_modules
)

write.csv(
  verification,

  file.path(
    output_dir,
    paste0(prefix, "_verification.csv")
  ),

  row.names = FALSE
)

number_passing <- sum(
  verification$Reproducibility == "PASS"
)

number_failing <- sum(
  verification$Reproducibility == "FAIL"
)

cat("\n===== ORIGINAL SCORE VERIFICATION =====\n")

cat("Original modules verified:", nrow(verification), "\n")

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

cat("\nMemory B cell verification:\n")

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
      "Original ssGSEA verification failed.",
      "The raw scoring checkpoint has been preserved.",
      "Do not interpret the LOGO results."
    )
  )
}

stopifnot(
  number_passing == expected_original_modules
)

cat("\nOriginal score verification: PASS\n")

rm(
  original_scores,
  original_index
)

gc()

# ============================================================
# 16. Extract original and six LOGO score vectors
# ============================================================

selected_signatures <- c(
  module_name,
  names(logo_modules)
)

selected_scores <- score_matrix[
  cell_ids,
  selected_signatures,
  drop = FALSE
]

stopifnot(
  nrow(selected_scores) == expected_cells,

  ncol(selected_scores) == 7,

  all(is.finite(selected_scores))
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
  nrow(score_data) == expected_cells,

  ncol(score_data) == 8,

  !anyDuplicated(score_data$cell_id),

  identical(
    score_data$cell_id,
    cell_ids
  )
)

saveRDS(
  score_data,

  file.path(
    output_dir,
    paste0(prefix, "_scores.rds")
  )
)

write.csv(
  score_data,

  file.path(
    output_dir,
    paste0(prefix, "_scores.csv")
  ),

  row.names = FALSE
)

cat("\nRelevant ssGSEA score vectors saved: 7\n")

cat(
  "New LOGO scores:",

  expected_cells *
    length(logo_modules),

  "\n"
)

rm(
  score_matrix,
  selected_scores
)

gc()

# ============================================================
# 17. Compare original and LOGO scores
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
      length(modified_vector) == expected_cells,

      all(is.finite(modified_vector))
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
  nrow(comparison) == 6,

  !anyDuplicated(comparison$Removed_gene),

  setequal(
    comparison$Removed_gene,
    expected_genes
  ),

  all(comparison$Original_module_size == 6),

  all(comparison$LOGO_module_size == 5),

  all(
    is.finite(
      as.matrix(comparison[, metric_columns])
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

  all(comparison$Mean_absolute_change >= 0),

  all(comparison$RMSE >= 0),

  all(
    abs(comparison$Mean_signed_change) <=
      comparison$Mean_absolute_change + tolerance
  ),

  all(
    comparison$Mean_absolute_change <=
      comparison$RMSE + tolerance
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

  file.path(
    output_dir,
    paste0(prefix, "_comparison.csv")
  ),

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
# 19. Visualization settings
# ============================================================

plot_data <- comparison

plot_data$Removed_gene <- factor(
  plot_data$Removed_gene,

  levels = rev(comparison$Removed_gene)
)

subtitle_text <- paste(
  "ssGSEA | Memory B cell module |",
  "6 individual gene removals |",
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
      15,
      25,
      15,
      15
    )
  )

saved_files <- character()

# ============================================================
# 20. Save PNG and PDF figures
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

  lower <- min(lower, 0.95)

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

        label = sprintf("%.4f", Value)
      ),

      hjust = -0.2,

      size = 4
    ) +

    scale_x_continuous(
      breaks = function(limits) {

        pretty(
          c(lower, 1),
          n = 5
        )
      }
    ) +

    coord_cartesian(
      xlim = c(lower, 1.06),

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
# 24. General impact bar plotting function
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
        label = sprintf("%.4f", Value)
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
  signed_data$Mean_signed_change > tolerance,

  "Increase",

  ifelse(
    signed_data$Mean_signed_change < -tolerance,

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
      mult = c(0.25, 0.25)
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
# Colours represent independently scaled impact
# within each comparison metric.
# ============================================================

metric_labels <- c(
  Spearman = "Spearman",

  Pearson = "Pearson",

  Ranking_disruption = "Ranking disruption",

  Mean_signed_change = "Signed change",

  Mean_absolute_change = "Absolute change",

  RMSE = "RMSE"
)

heatmap_list <- lapply(
  metric_columns,

  function(metric) {

    raw_values <- comparison[[metric]]

    impact_values <- if (
      metric %in% c("Spearman", "Pearson")
    ) {

      1 - raw_values

    } else if (
      metric == "Mean_signed_change"
    ) {

      abs(raw_values)

    } else {

      raw_values
    }

    impact_range <- range(impact_values)

    range_difference <- diff(impact_range)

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
  nrow(heatmap_data) == 36,

  all(
    is.finite(heatmap_data$Scaled_impact)
  )
)

heatmap_data$Metric <- factor(
  heatmap_data$Metric,

  levels = unname(metric_labels)
)

heatmap_data$Removed_gene <- factor(
  heatmap_data$Removed_gene,

  levels = rev(comparison$Removed_gene)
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
      label = sprintf("%.4f", Raw_value),

      colour = Scaled_impact > 0.6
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

  sum(grepl("\\.png$", saved_files)) == 7,

  sum(grepl("\\.pdf$", saved_files)) == 7,

  all(file.exists(saved_files)),

  all(file.info(saved_files)$size > 0)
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

  "Original module size: 6.",

  "LOGO module size: 5.",

  "Six individual gene removal experiments.",

  "50,063 cells and 29,733 expression genes.",

  "Normalized RNA expression from assay RNA, layer data.",

  "All 62 original modules retained in original order.",

  "Six LOGO variants appended.",

  "Total scoring signatures: 68.",

  "Batch size: 500 cells.",

  "Number of batches: 101.",

  "Alpha: 0.25.",

  "Minimum gene-set size: 1.",

  "Maximum gene-set size: Inf.",

  "Internal ssGSEA normalization: FALSE.",

  "Parallel backend: BiocParallel::SerialParam().",

  "Random seed: 123.",

  "Full expression gene universe retained.",

  "No highly variable gene filtering.",

  "Batch equivalence tested on 100 cells.",

  paste(
    "Maximum batch equivalence difference:",
    batch_equivalence_difference
  ),

  "Batch equivalence validation: PASS.",

  paste(
    "Signature context tested using original 62",
    "modules alone and with all six LOGO variants."
  ),

  paste(
    "Maximum signature context difference:",
    signature_context_difference
  ),

  "Signature context validation: PASS.",

  paste(
    "Global normalization factor derived exclusively",
    "from original 62 raw module scores",
    "across all 50,063 cells."
  ),

  paste(
    "Global normalization factor:",
    normalization_factor
  ),

  "Normalization formula: raw score / global range.",

  "Global minimum is not subtracted.",

  "LOGO variants excluded from normalization denominator.",

  "No independent normalization of batches or signatures.",

  paste(
    "Same normalization factor applied",
    "to original and LOGO scores."
  ),

  "Raw scoring checkpoint saved before normalization.",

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
    "Gene removal changes signature composition",
    "and signature size."
  ),

  paste(
    "Observed score changes reflect the complete",
    "ssGSEA scoring procedure after gene removal."
  ),

  "Primary robustness metric: Spearman correlation.",

  "Ranking disruption = 1 - Spearman.",

  "Pearson measures linear score similarity.",

  "Signed change = modified score minus original score.",

  "Absolute change and RMSE measure score deviation.",

  paste(
    "Raw score magnitudes should not be directly",
    "compared across scoring methods."
  ),

  paste(
    "Summary heatmap colours use independent",
    "min-max scaling within each impact metric."
  ),

  "Raw numerical metrics remain unchanged.",

  paste(
    "Ranking robustness alone does not establish",
    "biological discrimination or functional importance."
  ),

  "Biological specificity will be evaluated in script 34d_11.",

  "Original score files remain unchanged.",

  "Previous Cytotoxic and Plasma results remain unchanged.",

  "Other Memory B cell scoring results remain unchanged."
)

writeLines(
  notes,

  file.path(
    output_dir,
    paste0(prefix, "_methodological_notes.txt")
  )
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

  Cells = expected_cells,

  Expression_genes = expected_expression_genes,

  Original_modules = expected_original_modules,

  Original_module_size = length(original_genes),

  LOGO_module_size = length(original_genes) - 1,

  LOGO_variants = length(logo_modules),

  Total_scoring_signatures = length(all_modules),

  Original_modules_verified = number_passing,

  New_LOGO_scores =
    expected_cells * length(logo_modules),

  Batch_size = batch_size,

  Number_of_batches = number_of_batches,

  Alpha = alpha,

  Internal_normalization = FALSE,

  Global_normalization_factor =
    normalization_factor,

  Normalization_reference_modules =
    expected_original_modules,

  Batch_equivalence_difference =
    batch_equivalence_difference,

  Signature_context_difference =
    signature_context_difference,

  Batch_equivalence_validation = "PASS",

  Signature_context_validation = "PASS",

  Seed = seed,

  Original_score_verification = "PASS",

  Scoring_runtime_seconds = scoring_seconds,

  Total_runtime_seconds = total_seconds
)

write.csv(
  runtime_table,

  file.path(
    output_dir,
    paste0(prefix, "_runtime.csv")
  ),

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

      "_scores.rds",

      "_scores.csv",

      "_comparison.csv",

      "_verification.csv",

      "_validation.csv",

      "_normalization.csv",

      "_batch_summary.csv",

      "_runtime.csv",

      "_methodological_notes.txt"
    )
  )
)

stopifnot(
  all(file.exists(required_outputs)),

  all(file.info(required_outputs)$size > 0)
)

cat("\nOutput file verification: PASS\n")

# ============================================================
# 34. Final summary
# ============================================================

most_influential_genes <- comparison$Removed_gene[
  comparison$Spearman ==
    min(comparison$Spearman)
]

least_influential_genes <- comparison$Removed_gene[
  comparison$Spearman ==
    max(comparison$Spearman)
]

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

cat("Batch size:", batch_size, "\n")

cat(
  "Batches completed:",
  number_of_batches,
  "\n"
)

cat("Alpha:", alpha, "\n")

cat("Internal normalization: FALSE\n")

cat(
  "Global normalization factor:",
  normalization_factor,
  "\n"
)

cat(
  "Normalization reference modules:",
  expected_original_modules,
  "\n"
)

cat(
  "Batch equivalence difference:",
  batch_equivalence_difference,
  "\n"
)

cat(
  "Signature context difference:",
  signature_context_difference,
  "\n"
)

cat("Batch equivalence validation: PASS\n")

cat("Signature context validation: PASS\n")

cat("Relevant score vectors saved: 7\n")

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

cat("Other Memory B cell scoring results unchanged.\n")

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
  "\nScript 34d_07 completed successfully.\n"
)