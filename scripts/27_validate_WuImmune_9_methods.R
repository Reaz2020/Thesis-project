
# ============================================================
# Script 27: Validate all nine WuImmune scoring methods
# ============================================================

library(Seurat)

dir.create("results", showWarnings = FALSE)

# ------------------------------------------------------------
# 1. Load original dataset and gene modules
# ------------------------------------------------------------

cat("Loading original WuImmune dataset...\n")

obj <- readRDS(
  "data/WuImmune_reclustered.rds"
)

modules <- readRDS(
  "data/WuImmune_62_modules_available.rds"
)

expected_cells <- colnames(obj)
expected_modules <- names(modules)

stopifnot(
  length(expected_cells) == 50063,
  length(expected_modules) == 62,
  !anyDuplicated(expected_cells),
  !anyDuplicated(expected_modules)
)

cat("Expected cells:", length(expected_cells), "\n")
cat("Expected modules:", length(expected_modules), "\n")

rm(obj, modules)
gc()

# ------------------------------------------------------------
# 2. Define all nine scoring methods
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

validation_results <- list()

# ------------------------------------------------------------
# 3. Validate each scoring method
# ------------------------------------------------------------

for (method in methods) {

  cat("\n====================================\n")
  cat("Validating:", method, "\n")
  cat("====================================\n")

  file_path <- paste0(
    "results/WuImmune_",
    method,
    "_scores.rds"
  )

  # Check whether the scoring file exists

  if (!file.exists(file_path)) {
    stop("Missing scoring file: ", file_path)
  }

  scores <- readRDS(file_path)

  # Check cell ID column

  if (!"cell_id" %in% colnames(scores)) {
    stop(method, ": Missing cell_id column")
  }

  cell_ids <- as.character(scores$cell_id)

  # Check expected module columns

  expected_columns <- paste0(
    method,
    "__",
    expected_modules
  )

  actual_columns <- colnames(scores)[
    colnames(scores) != "cell_id"
  ]

  # Check dimensions

  correct_dimensions <- (
    nrow(scores) == length(expected_cells) &&
    ncol(scores) == length(expected_modules) + 1
  )

  # Check cell IDs

  missing_cell_ids <- sum(
    is.na(cell_ids) | cell_ids == ""
  )

  duplicate_cells <- sum(
    duplicated(cell_ids)
  )

  same_cells <- setequal(
    cell_ids,
    expected_cells
  )

  same_cell_order <- identical(
    cell_ids,
    expected_cells
  )

  # Check module names

  duplicate_columns <- sum(
    duplicated(colnames(scores))
  )

  same_modules <- setequal(
    actual_columns,
    expected_columns
  )

  same_module_order <- identical(
    actual_columns,
    expected_columns
  )

  # Check whether all module scores are numeric

  numeric_scores <- all(
    vapply(
      scores[, actual_columns, drop = FALSE],
      is.numeric,
      logical(1)
    )
  )

  invalid_scores <- NA_integer_
  constant_modules <- NA_integer_

  if (numeric_scores) {

    score_matrix <- as.matrix(
      scores[, actual_columns, drop = FALSE]
    )

    # Count NA, NaN and infinite values

    invalid_scores <- sum(
      !is.finite(score_matrix)
    )

    # Count constant modules

    if (invalid_scores == 0) {

      module_sd <- apply(
        score_matrix,
        2,
        sd
      )

      constant_modules <- sum(
        module_sd == 0
      )
    }
  }

  # Determine validation status

  passed <- (
    correct_dimensions &&
    missing_cell_ids == 0 &&
    duplicate_cells == 0 &&
    duplicate_columns == 0 &&
    same_cells &&
    same_modules &&
    numeric_scores &&
    isTRUE(invalid_scores == 0) &&
    isTRUE(constant_modules == 0)
  )

  status <- if (passed) "PASS" else "FAIL"

  # Store validation results

  validation_results[[method]] <- data.frame(
    Method = method,
    Cells = nrow(scores),
    Modules = length(actual_columns),
    Total_scores = nrow(scores) *
      length(actual_columns),
    Correct_dimensions = correct_dimensions,
    Missing_cell_IDs = missing_cell_ids,
    Duplicate_cells = duplicate_cells,
    Duplicate_columns = duplicate_columns,
    Same_cells = same_cells,
    Same_cell_order = same_cell_order,
    Same_modules = same_modules,
    Same_module_order = same_module_order,
    Numeric_scores = numeric_scores,
    Invalid_scores = invalid_scores,
    Constant_modules = constant_modules,
    Status = status
  )

  # Print individual method summary

  cat("Cells:", nrow(scores), "\n")
  cat("Modules:", length(actual_columns), "\n")
  cat("Correct dimensions:", correct_dimensions, "\n")
  cat("Missing cell IDs:", missing_cell_ids, "\n")
  cat("Duplicate cells:", duplicate_cells, "\n")
  cat("Duplicate columns:", duplicate_columns, "\n")
  cat("Same cells:", same_cells, "\n")
  cat("Same cell order:", same_cell_order, "\n")
  cat("Same modules:", same_modules, "\n")
  cat("Same module order:", same_module_order, "\n")
  cat("Numeric scores:", numeric_scores, "\n")
  cat("Invalid scores:", invalid_scores, "\n")
  cat("Constant modules:", constant_modules, "\n")
  cat("Validation status:", status, "\n")

  rm(scores)

  if (exists("score_matrix")) {
    rm(score_matrix)
  }

  gc(verbose = FALSE)
}

# ------------------------------------------------------------
# 4. Combine validation results
# ------------------------------------------------------------

validation_table <- do.call(
  rbind,
  validation_results
)

rownames(validation_table) <- NULL

# ------------------------------------------------------------
# 5. Save validation results
# ------------------------------------------------------------

write.csv(
  validation_table,
  "results/WuImmune_9_methods_validation.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 6. Print final validation summary
# ------------------------------------------------------------

cat("\n")
cat("============================================\n")
cat("FINAL VALIDATION SUMMARY\n")
cat("============================================\n")

print(
  validation_table[, c(
    "Method",
    "Cells",
    "Modules",
    "Same_cells",
    "Same_modules",
    "Invalid_scores",
    "Constant_modules",
    "Status"
  )],
  row.names = FALSE
)

cat("\nTotal methods:", length(methods), "\n")

cat(
  "Methods passed:",
  sum(validation_table$Status == "PASS"),
  "\n"
)

cat(
  "Methods failed:",
  sum(validation_table$Status == "FAIL"),
  "\n"
)

cat(
  "Total module scores:",
  sum(validation_table$Total_scores),
  "\n"
)

cat(
  "\nValidation table saved to:\n",
  "results/WuImmune_9_methods_validation.csv\n"
)

# ------------------------------------------------------------
# 7. Final decision
# ------------------------------------------------------------

if (all(validation_table$Status == "PASS")) {

  cat("\n============================================\n")
  cat("ALL NINE METHODS PASSED VALIDATION\n")
  cat("Ready for correlation analysis\n")
  cat("============================================\n")

} else {

  stop(
    "Validation failed for one or more methods. ",
    "Check the validation table before proceeding."
  )
}
