# ============================================================
# Script 15: PBMCpedia joint score matrix validation
# ============================================================

start_time <- Sys.time()

# 1. Define scoring methods

methods <- c(
  "MeanExpr",
  "AddModuleScore",
  "UCell",
  "VISION",
  "singscore",
  "GSVA",
  "AUCell",
  "ssGSEA",
  "JASMINE"
)

results_dir <- "PBMCpedia/results"

validation_dir <- file.path(
  results_dir,
  "score_validation"
)

dir.create(
  validation_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# 2. Load reference cells and modules

metadata <- read.csv(
  "PBMCpedia/results/cell_selection/PBMCpedia_selected_cells.csv",
  stringsAsFactors = FALSE
)

cell_ids <- metadata$Cell_ID

modules <- readRDS(
  "PBMCpedia/data/PBMCpedia_modules_final_detected.rds"
)

module_names <- names(modules)

stopifnot(
  length(cell_ids) == 10000,
  !anyNA(cell_ids),
  all(nzchar(cell_ids)),
  !anyDuplicated(cell_ids),
  length(module_names) == 62,
  !anyDuplicated(module_names),
  length(unique(unlist(modules))) == 326
)

cat("\n===== JOINT SCORE MATRIX VALIDATION =====\n")

cat("Expected cells:", length(cell_ids), "\n")
cat("Expected modules:", length(module_names), "\n")
cat("Expected methods:", length(methods), "\n")

# 3. Prepare storage

validated_scores <- setNames(
  vector("list", length(methods)),
  methods
)

validation_results <- vector(
  "list",
  length(methods)
)

# 4. Validate and align every scoring method

for (i in seq_along(methods)) {

  method <- methods[i]

  cat("\nValidating:", method, "\n")

  score_file <- file.path(
    results_dir,
    paste0(
      "PBMCpedia_",
      method,
      "_scores.rds"
    )
  )

  stopifnot(file.exists(score_file))

  scores <- readRDS(score_file)

  expected_columns <- paste0(
    method,
    "__",
    module_names
  )

  # Validate structure and identifiers

  stopifnot(
    is.data.frame(scores),
    nrow(scores) == 10000,
    ncol(scores) == 63,
    "cell_id" %in% names(scores),
    !anyDuplicated(names(scores)),
    !anyNA(scores$cell_id),
    !anyDuplicated(scores$cell_id),
    setequal(scores$cell_id, cell_ids),
    setequal(
      names(scores),
      c("cell_id", expected_columns)
    ),
    all(vapply(
      scores[expected_columns],
      is.numeric,
      logical(1)
    ))
  )

  # Record original ordering

  original_cell_order <- identical(
    as.character(scores$cell_id),
    cell_ids
  )

  original_module_order <- identical(
    names(scores)[names(scores) != "cell_id"],
    expected_columns
  )

  # Align using reference identifiers

  aligned <- scores[
    match(cell_ids, scores$cell_id),
    expected_columns,
    drop = FALSE
  ]

  score_matrix <- as.matrix(aligned)

  rownames(score_matrix) <- cell_ids
  colnames(score_matrix) <- module_names

  # Final quality checks

  missing_scores <- sum(is.na(score_matrix))

  infinite_scores <- sum(
    is.infinite(score_matrix)
  )

  stopifnot(
    all(is.finite(score_matrix))
  )

  constant_modules <- sum(
    apply(score_matrix, 2, sd) == 0
  )

  stopifnot(
    nrow(score_matrix) == 10000,
    ncol(score_matrix) == 62,
    identical(
      rownames(score_matrix),
      cell_ids
    ),
    identical(
      colnames(score_matrix),
      module_names
    ),
    missing_scores == 0,
    infinite_scores == 0,
    constant_modules == 0
  )

  # Store validated matrix

  validated_scores[[method]] <- score_matrix

  validation_results[[i]] <- data.frame(
    Method = method,
    Cells = nrow(score_matrix),
    Modules = ncol(score_matrix),
    Total_scores = length(score_matrix),
    Missing_scores = missing_scores,
    Infinite_scores = infinite_scores,
    Constant_modules = constant_modules,
    Original_cell_order = original_cell_order,
    Original_module_order = original_module_order,
    Minimum = min(score_matrix),
    Maximum = max(score_matrix),
    Validation = "PASS"
  )

  cat(method, ": PASS\n")
}

# 5. Combine validation results

validation_summary <- do.call(
  rbind,
  validation_results
)

print(
  validation_summary,
  row.names = FALSE
)

# 6. Check total number of scores

total_scores <- sum(
  vapply(
    validated_scores,
    length,
    integer(1)
  )
)

stopifnot(
  length(validated_scores) == 9,
  total_scores == 5580000,
  all(validation_summary$Validation == "PASS")
)

# 7. Save validated matrices

saveRDS(
  validated_scores,
  file.path(
    validation_dir,
    "PBMCpedia_validated_9_methods.rds"
  )
)

write.csv(
  validation_summary,
  file.path(
    validation_dir,
    "PBMCpedia_score_validation_summary.csv"
  ),
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = file.path(
    validation_dir,
    "sessionInfo.txt"
  )
)

# 8. Final summary

cat("\n===== FINAL VALIDATION SUMMARY =====\n")

cat("Methods validated:", length(methods), "\n")
cat("Cells:", length(cell_ids), "\n")
cat("Modules:", length(module_names), "\n")
cat("Total scores:", total_scores, "\n")

cat(
  "Missing scores:",
  sum(validation_summary$Missing_scores),
  "\n"
)

cat(
  "Infinite scores:",
  sum(validation_summary$Infinite_scores),
  "\n"
)

cat(
  "Constant modules:",
  sum(validation_summary$Constant_modules),
  "\n"
)

cat("Cell alignment: PASS\n")
cat("Module alignment: PASS\n")

cat(
  "Runtime:",
  as.numeric(
    difftime(
      Sys.time(),
      start_time,
      units = "secs"
    )
  ),
  "seconds\n"
)

cat("\nJOINT SCORE VALIDATION COMPLETED\n")