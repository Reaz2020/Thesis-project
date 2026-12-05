# ============================================================
# Script 34d_08
# JASMINE leave-one-gene-out scoring
# Module: Memory_B_cell
# Dataset: WuImmune
# Branch B: Biological robustness
#
# Original module size: 6
# LOGO module size: 5
# LOGO variants: 6
# Relevant scoring signatures: 7
#
# Original JASMINE implementation:
# RankCalculation()
# ORCalculation()
# NormalizationJAS()
#
# Batch size: 500
# Global component normalization across all cells
# Final score: (Normalized rank + Normalized OR) / 2
#
# Original scores verified before LOGO comparison.
# Previous scoring results remain unchanged.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
})

start_time <- Sys.time()

set.seed(123)

# ============================================================
# 1. Configuration
# ============================================================

method <- "JASMINE"

module_name <- "Memory_B_cell_module"

prefix <- "WuImmune_LOGO_Memory_B_cell_JASMINE"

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

batch_size <- 500

seed <- 123

tolerance <- 1e-10

expression_file <- "data/WuImmune_reclustered.rds"

module_file <- "data/WuImmune_62_modules_available.rds"

original_score_file <- "results/WuImmune_JASMINE_scores.rds"

jasmine_source_file <- file.path(
  "external",
  "JASMINE",
  "JASMINE_V1_11October2021.r"
)

output_dir <- "results/LOGO/Memory_B_cell"

figure_dir <- file.path(
  "figures",
  "Leave_out_genes",
  "Memory_B_cell",
  "JASMINE"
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

cat("\n===== MEMORY B CELL JASMINE LOGO =====\n")

cat("Method:", method, "\n")
cat("Module:", module_name, "\n")
cat("Batch size:", batch_size, "\n")
cat("Random seed:", seed, "\n")
cat("Start time:", format(start_time), "\n")

# ============================================================
# 2. Check input files
# ============================================================

required_files <- c(
  expression_file,
  module_file,
  original_score_file,
  jasmine_source_file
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
# 3. Load original JASMINE functions
# ============================================================

cat("\nLoading original JASMINE implementation...\n")

source(jasmine_source_file)

required_functions <- c(
  "RankCalculation",
  "ORCalculation",
  "NormalizationJAS"
)

stopifnot(
  all(
    vapply(
      required_functions,
      function(x) {
        exists(
          x,
          mode = "function",
          inherits = TRUE
        )
      },
      logical(1)
    )
  )
)

jasmine_source_checksum <- unname(
  tools::md5sum(jasmine_source_file)
)

cat("Original JASMINE source:", jasmine_source_file, "\n")

cat("Source MD5:", jasmine_source_checksum, "\n")

cat("JASMINE functions loaded: PASS\n")

# ============================================================
# 4. Load normalized RNA expression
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
# 5. Load original gene modules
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
# 6. Generate six LOGO variants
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

# JASMINE evaluates signatures independently.
# Only the selected original module and its six
# LOGO variants are required.

selected_modules <- c(
  setNames(
    list(original_genes),
    module_name
  ),

  logo_modules
)

stopifnot(
  length(selected_modules) == 7,

  !anyDuplicated(names(selected_modules))
)

cat("\n===== LOGO MODULES =====\n")

print(logo_modules)

cat("\nInput checks: PASS\n")

cat("Cells:", expected_cells, "\n")

cat("Expression genes:", expected_expression_genes, "\n")

cat("Original modules available:", length(modules), "\n")

cat("Selected module:", module_name, "\n")

cat("Original module size:", length(original_genes), "\n")

cat("LOGO variants:", length(logo_modules), "\n")

cat("Relevant scoring signatures:", length(selected_modules), "\n")

# ============================================================
# 7. Load previously saved original JASMINE scores
# ============================================================

original_scores <- readRDS(original_score_file)

original_column <- paste0(
  method,
  "__",
  module_name
)

stopifnot(
  is.data.frame(original_scores),

  "cell_id" %in% names(original_scores),

  original_column %in% names(original_scores),

  nrow(original_scores) == expected_cells,

  !anyNA(original_scores$cell_id),

  !anyDuplicated(original_scores$cell_id),

  setequal(
    original_scores$cell_id,
    cell_ids
  )
)

original_index <- match(
  cell_ids,
  original_scores$cell_id
)

stopifnot(
  !anyNA(original_index)
)

reference_vector <-
  original_scores[[original_column]][original_index]

stopifnot(
  is.numeric(reference_vector),

  length(reference_vector) == expected_cells,

  all(is.finite(reference_vector))
)

rm(
  original_scores,
  original_index
)

gc()

cat("\nOriginal JASMINE reference input: PASS\n")

# ============================================================
# 8. Prepare scoring batches
#
# Full expression gene universe retained.
# Convert only 500 cells to dense format at a time.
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

cat("\n===== JASMINE SCORING CONFIGURATION =====\n")

cat("Batch size:", batch_size, "\n")

cat("Number of batches:", number_of_batches, "\n")

cat("Total scoring signatures:", length(selected_modules), "\n")

cat("Enrichment component: odds ratio\n")

cat("Rank component: original RankCalculation\n")

cat("Normalization: global per signature\n")

cat("Random seed:", seed, "\n")

# ============================================================
# 9. Prepare raw component matrices
#
# Matrix 1: raw rank scores
# Matrix 2: raw odds-ratio scores
#
# Rows: cells
# Columns: original module + six LOGO variants
# ============================================================

raw_rank_matrix <- matrix(
  NA_real_,

  nrow = expected_cells,

  ncol = length(selected_modules),

  dimnames = list(
    cell_ids,
    names(selected_modules)
  )
)

raw_or_matrix <- matrix(
  NA_real_,

  nrow = expected_cells,

  ncol = length(selected_modules),

  dimnames = list(
    cell_ids,
    names(selected_modules)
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

# ============================================================
# 10. Run batched JASMINE scoring
#
# Step A:
# Calculate raw rank component using RankCalculation.
#
# Step B:
# Calculate raw odds-ratio component using ORCalculation.
#
# Step C:
# Store both raw components in their original cell order.
#
# IMPORTANT:
# Do not normalize individual batches.
# ============================================================

cat("\nStarting JASMINE scoring...\n")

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

  # ----------------------------------------------------------
  # 10A. Extract current expression batch
  # ----------------------------------------------------------

  batch_expr <- as.matrix(
    expr[
      ,
      batch_index,
      drop = FALSE
    ]
  )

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
    ),

    all(is.finite(batch_expr))
  )

  # ----------------------------------------------------------
  # 10B. Score each signature
  # ----------------------------------------------------------

  for (current_module in names(selected_modules)) {

    current_genes <- selected_modules[[current_module]]

    # --------------------------------------------------------
    # Raw rank component
    #
    # Original JASMINE RankCalculation function.
    # Gene names explicitly preserved for each cell.
    # --------------------------------------------------------

    rank_values <- vapply(
      seq_len(ncol(batch_expr)),

      function(cell_index) {

        x <- batch_expr[, cell_index]

        names(x) <- rownames(batch_expr)

        result <- RankCalculation(
          x,
          current_genes
        )

        stopifnot(
          length(result) == 1
        )

        as.numeric(result)
      },

      numeric(1)
    )

    # --------------------------------------------------------
    # Raw odds-ratio component
    #
    # Original JASMINE ORCalculation function.
    # --------------------------------------------------------

    or_result <- ORCalculation(
      batch_expr,
      current_genes
    )

    # Preserve the cell order returned by the source
    # function. If named scores are available, align
    # explicitly using cell identifiers.

    if (
      !is.null(names(or_result)) &&
      setequal(names(or_result), batch_cells)
    ) {

      or_result <- or_result[batch_cells]
    }

    or_values <- as.numeric(or_result)

    stopifnot(
      length(rank_values) == length(batch_cells),

      length(or_values) == length(batch_cells),

      all(is.finite(rank_values)),

      all(is.finite(or_values)),

      all(rank_values >= 0),

      all(or_values >= 0)
    )

    raw_rank_matrix[
      batch_index,
      current_module
    ] <- rank_values

    raw_or_matrix[
      batch_index,
      current_module
    ] <- or_values
  }

  # ----------------------------------------------------------
  # 10C. Validate current batch
  # ----------------------------------------------------------

  stopifnot(
    all(
      is.finite(
        raw_rank_matrix[
          batch_index,
          ,
          drop = FALSE
        ]
      )
    ),

    all(
      is.finite(
        raw_or_matrix[
          batch_index,
          ,
          drop = FALSE
        ]
      )
    )
  )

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

    Signatures = length(selected_modules),

    Runtime_seconds = batch_seconds,

    Validation = "PASS"
  )

  cat(
    "Batch",

    batch_number,

    "of",

    number_of_batches,

    "| Cells completed:",

    sum(completed_cells),

    "of",

    expected_cells,

    "| Validation: PASS",

    "| Runtime:",

    round(batch_seconds, 2),

    "seconds\n"
  )

  rm(
    batch_expr,
    rank_values,
    or_values,
    or_result
  )

  if (
    batch_number %% 10 == 0 ||
    batch_number == number_of_batches
  ) {

    gc()
  }
}

# ============================================================
# 11. Validate completed raw component matrices
# ============================================================

stopifnot(
  all(completed_cells),

  sum(completed_cells) == expected_cells,

  nrow(raw_rank_matrix) == expected_cells,

  ncol(raw_rank_matrix) == 7,

  nrow(raw_or_matrix) == expected_cells,

  ncol(raw_or_matrix) == 7,

  identical(
    dimnames(raw_rank_matrix),
    dimnames(raw_or_matrix)
  ),

  identical(
    rownames(raw_rank_matrix),
    cell_ids
  ),

  identical(
    colnames(raw_rank_matrix),
    names(selected_modules)
  ),

  all(is.finite(raw_rank_matrix)),

  all(is.finite(raw_or_matrix))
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

cat("\nAll raw JASMINE components calculated.\n")

cat("Raw rank dimensions:", dim(raw_rank_matrix), "\n")

cat("Raw OR dimensions:", dim(raw_or_matrix), "\n")

cat("All batches verified:", number_of_batches, "\n")

cat("Raw component validation: PASS\n")

# ============================================================
# 12. Save raw component checkpoint
#
# Preserve calculated raw components before
# normalization, verification and plotting.
# ============================================================

checkpoint_file <- file.path(
  output_dir,
  paste0(prefix, "_checkpoint.rds")
)

raw_scoring_seconds <- as.numeric(
  difftime(
    Sys.time(),
    scoring_start,
    units = "secs"
  )
)

saveRDS(
  list(
    raw_rank_matrix = raw_rank_matrix,

    raw_or_matrix = raw_or_matrix,

    modules = selected_modules,

    cell_ids = cell_ids,

    selected_module = module_name,

    batch_size = batch_size,

    seed = seed,

    scoring_seconds = raw_scoring_seconds,

    jasmine_source_file = jasmine_source_file,

    jasmine_source_checksum = jasmine_source_checksum
  ),

  checkpoint_file
)

stopifnot(
  file.exists(checkpoint_file),

  file.info(checkpoint_file)$size > 0
)

cat("\nRaw component checkpoint saved.\n")

cat("Checkpoint:", checkpoint_file, "\n")

rm(expr)

gc()

# ============================================================
# 13. Global JASMINE normalization
#
# CRITICAL:
#
# Normalize each component independently for
# each signature across ALL 50,063 cells.
#
# Normalized rank:
# (Rank - min(Rank)) / (max(Rank) - min(Rank))
#
# Normalized OR:
# (OR - min(OR)) / (max(OR) - min(OR))
#
# Final JASMINE score:
# (Normalized rank + Normalized OR) / 2
#
# Use the original NormalizationJAS function.
# No independent normalization of batches.
# ============================================================

cat("\n===== GLOBAL JASMINE NORMALIZATION =====\n")

score_matrix <- matrix(
  NA_real_,

  nrow = expected_cells,

  ncol = length(selected_modules),

  dimnames = list(
    cell_ids,
    names(selected_modules)
  )
)

normalization_results <- vector(
  "list",
  length(selected_modules)
)

for (i in seq_along(selected_modules)) {

  current_module <- names(selected_modules)[i]

  rank_raw <- raw_rank_matrix[, current_module]

  or_raw <- raw_or_matrix[, current_module]

  rank_minimum <- min(rank_raw)

  rank_maximum <- max(rank_raw)

  or_minimum <- min(or_raw)

  or_maximum <- max(or_raw)

  rank_range <- rank_maximum - rank_minimum

  or_range <- or_maximum - or_minimum

  stopifnot(
    is.finite(rank_range),

    is.finite(or_range),

    rank_range > 0,

    or_range > 0
  )

  normalized_rank <- as.numeric(
    NormalizationJAS(rank_raw)
  )

  normalized_or <- as.numeric(
    NormalizationJAS(or_raw)
  )

  stopifnot(
    length(normalized_rank) == expected_cells,

    length(normalized_or) == expected_cells,

    all(is.finite(normalized_rank)),

    all(is.finite(normalized_or)),

    all(normalized_rank >= -tolerance),

    all(normalized_rank <= 1 + tolerance),

    all(normalized_or >= -tolerance),

    all(normalized_or <= 1 + tolerance)
  )

  # Verify that the original source function
  # reproduces standard min-max normalization.

  manual_rank <- (
    rank_raw - rank_minimum
  ) / rank_range

  manual_or <- (
    or_raw - or_minimum
  ) / or_range

  stopifnot(
    max(
      abs(normalized_rank - manual_rank)
    ) <= tolerance,

    max(
      abs(normalized_or - manual_or)
    ) <= tolerance
  )

  final_scores <- (
    normalized_rank +
      normalized_or
  ) / 2

  stopifnot(
    length(final_scores) == expected_cells,

    all(is.finite(final_scores)),

    all(final_scores >= -tolerance),

    all(final_scores <= 1 + tolerance)
  )

  score_matrix[, current_module] <- final_scores

  normalization_results[[i]] <- data.frame(
    Method = method,

    Module = current_module,

    Cells = expected_cells,

    Rank_minimum = rank_minimum,

    Rank_maximum = rank_maximum,

    Rank_range = rank_range,

    OR_minimum = or_minimum,

    OR_maximum = or_maximum,

    OR_range = or_range,

    Final_score_minimum = min(final_scores),

    Final_score_maximum = max(final_scores),

    Validation = "PASS"
  )

  cat(
    "Normalized:",

    current_module,

    "| Validation: PASS\n"
  )
}

normalization_summary <- do.call(
  rbind,
  normalization_results
)

stopifnot(
  nrow(normalization_summary) == 7,

  all(normalization_summary$Validation == "PASS")
)

write.csv(
  normalization_summary,

  file.path(
    output_dir,
    paste0(prefix, "_normalization.csv")
  ),

  row.names = FALSE
)

scoring_end <- Sys.time()

scoring_seconds <- as.numeric(
  difftime(
    scoring_end,
    scoring_start,
    units = "secs"
  )
)

cat("\nJASMINE scoring completed.\n")

cat(
  "Scoring runtime:",
  scoring_seconds,
  "seconds\n"
)

cat("Global component normalization: PASS\n")

# ============================================================
# 14. Validate final scoring matrix
# ============================================================

stopifnot(
  nrow(score_matrix) == expected_cells,

  ncol(score_matrix) == 7,

  identical(
    rownames(score_matrix),
    cell_ids
  ),

  identical(
    colnames(score_matrix),
    names(selected_modules)
  ),

  all(is.finite(score_matrix)),

  all(score_matrix >= -tolerance),

  all(score_matrix <= 1 + tolerance)
)

cat(
  "Score dimensions:",
  dim(score_matrix),
  "\n"
)

cat("Score quality: PASS\n")

rm(
  raw_rank_matrix,
  raw_or_matrix
)

gc()

# ============================================================
# 15. Verify original JASMINE score reproducibility
# ============================================================

recalculated_original <- score_matrix[, module_name]

maximum_difference <- max(
  abs(
    reference_vector -
      recalculated_original
  )
)

spearman_verification <- cor(
  reference_vector,
  recalculated_original,
  method = "spearman"
)

pearson_verification <- cor(
  reference_vector,
  recalculated_original,
  method = "pearson"
)

verification_passed <- (
  maximum_difference <= tolerance &&

  is.finite(spearman_verification) &&

  is.finite(pearson_verification) &&

  abs(spearman_verification - 1) <= tolerance &&

  abs(pearson_verification - 1) <= tolerance
)

verification <- data.frame(
  Method = method,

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
    verification_passed,
    "PASS",
    "FAIL"
  )
)

write.csv(
  verification,

  file.path(
    output_dir,
    paste0(prefix, "_verification.csv")
  ),

  row.names = FALSE
)

cat("\n===== ORIGINAL SCORE VERIFICATION =====\n")

print(
  verification,
  row.names = FALSE
)

if (!verification_passed) {

  stop(
    paste(
      "Original JASMINE score verification failed.",
      "The raw component checkpoint has been preserved.",
      "Do not interpret the LOGO results."
    )
  )
}

cat("\nOriginal score verification: PASS\n")

# ============================================================
# 16. Standardize and save scoring results
# ============================================================

score_data <- data.frame(
  cell_id = cell_ids,

  score_matrix,

  check.names = FALSE,

  stringsAsFactors = FALSE
)

names(score_data) <- c(
  "cell_id",

  paste0(
    method,
    "__",
    names(selected_modules)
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

cat("\nRelevant JASMINE score vectors saved: 7\n")

cat(
  "New LOGO scores:",
  expected_cells * length(logo_modules),
  "\n"
)

rm(score_matrix)

gc()

# ============================================================
# 17. Compare original and LOGO scores
# ============================================================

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
  "JASMINE | Memory B cell module |",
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
    "changes in JASMINE scores."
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
    "RMSE is expressed on the JASMINE score scale."
  )
)

save_figure(
  p6,
  "RMSE"
)

# ============================================================
# 29. Figure 7: Summary heatmap
#
# Numerical labels: original metric values.
# Colours: independently scaled impact within each metric.
#
# Correlation impact = 1 - correlation.
# Signed change impact = absolute signed change.
# Other metrics = raw nonnegative impact values.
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
    title = "JASMINE LOGO gene influence summary",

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

  "Method: JASMINE.",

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

  paste(
    "Original JASMINE source:",
    jasmine_source_file
  ),

  paste(
    "Source MD5 checksum:",
    jasmine_source_checksum
  ),

  "Original RankCalculation function used.",

  "Original ORCalculation function used.",

  "Original NormalizationJAS function used.",

  "JASMINE enrichment method: odds ratio.",

  "Batch size: 500 cells.",

  "Number of batches: 101.",

  "Random seed: 123.",

  "Full expression gene universe retained.",

  "No highly variable gene filtering.",

  paste(
    "Only the selected original module",
    "and six LOGO variants scored."
  ),

  "Raw rank and odds-ratio components stored separately.",

  paste(
    "Normalization performed independently",
    "for each component and signature",
    "across all 50,063 cells."
  ),

  "No independent normalization of batches.",

  paste(
    "Final JASMINE score equals the average",
    "of normalized rank and normalized odds ratio."
  ),

  "Raw component checkpoint saved before normalization.",

  paste(
    "Original module scores verified against",
    "previously saved JASMINE reference scores."
  ),

  paste(
    "Original score reproducibility tolerance:",
    tolerance
  ),

  "Original score verification: PASS.",

  paste(
    "Gene removal changes signature composition,",
    "signature size and component normalization ranges."
  ),

  paste(
    "Observed score changes reflect the complete",
    "JASMINE scoring procedure after gene removal."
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

  JASMINE_source = jasmine_source_file,

  Source_MD5 = jasmine_source_checksum,

  Cells = expected_cells,

  Expression_genes = expected_expression_genes,

  Original_modules_available = length(modules),

  Original_module_size = length(original_genes),

  LOGO_module_size = length(original_genes) - 1,

  LOGO_variants = length(logo_modules),

  Total_scoring_signatures = length(selected_modules),

  New_LOGO_scores =
    expected_cells * length(logo_modules),

  Batch_size = batch_size,

  Number_of_batches = number_of_batches,

  Enrichment_method = "oddsratio",

  Normalization = "Global_per_signature_per_component",

  Seed = seed,

  Original_score_verification = "PASS",

  Raw_scoring_runtime_seconds = raw_scoring_seconds,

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

cat("Original score verification: PASS\n")

cat(
  "Maximum absolute original score difference:",
  maximum_difference,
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
  "Total score vectors:",
  length(selected_modules),
  "\n"
)

cat("Batch size:", batch_size, "\n")

cat(
  "Batches completed:",
  number_of_batches,
  "\n"
)

cat("Enrichment method: oddsratio\n")

cat("Global component normalization: PASS\n")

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
  "\nScript 34d_08 completed successfully.\n"
)