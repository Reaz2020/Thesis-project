library(Seurat)

start_time <- Sys.time()

cat("\n===== cRA SCORE VALIDATION =====\n")

# Load reference dataset and modules

obj <- readRDS(
  "cRA_full/data/cRA_all_324genes.rds"
)

modules <- readRDS(
  "cRA_full/data/cRA_modules_final.rds"
)

cells <- colnames(obj)
module_names <- names(modules)

rm(obj)
gc()

# Define scoring methods

methods <- c(
  "VISION",
  "AddModuleScore",
  "singscore",
  "GSVA"
)

input_dir <- "cRA_full/results/module_scores"
output_dir <- "cRA_full/results/score_validation"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Load and validate score matrices

validated_scores <- list()
reports <- list()

for (method in methods) {

  cat("\n===== VALIDATING", method, "=====\n")

  file <- file.path(
    input_dir,
    paste0("cRA_", method, "_scores.rds")
  )

  stopifnot(file.exists(file))

  scores <- as.matrix(readRDS(file))

  stopifnot(
    is.numeric(scores),
    nrow(scores) == length(cells),
    ncol(scores) == length(module_names),
    !anyDuplicated(rownames(scores)),
    !anyDuplicated(colnames(scores)),
    setequal(rownames(scores), cells),
    setequal(colnames(scores), module_names)
  )

  # Align cells and modules

  scores <- scores[
    cells,
    module_names,
    drop = FALSE
  ]

  missing <- sum(is.na(scores))
  infinite <- sum(is.infinite(scores))
  constant <- sum(apply(scores, 2, sd) == 0)

  stopifnot(
    identical(rownames(scores), cells),
    identical(colnames(scores), module_names),
    missing == 0,
    infinite == 0,
    constant == 0
  )

  validated_scores[[method]] <- scores

  reports[[method]] <- data.frame(
    Method = method,
    Cells = nrow(scores),
    Modules = ncol(scores),
    Total_scores = length(scores),
    Missing_scores = missing,
    Infinite_scores = infinite,
    Constant_modules = constant,
    Minimum_score = min(scores),
    Maximum_score = max(scores),
    Mean_score = mean(scores),
    SD_score = sd(as.vector(scores)),
    Status = "PASS"
  )

  cat("Cells:", nrow(scores), "\n")
  cat("Modules:", ncol(scores), "\n")
  cat("Total scores:", length(scores), "\n")
  cat("Missing scores:", missing, "\n")
  cat("Infinite scores:", infinite, "\n")
  cat("Constant modules:", constant, "\n")

  cat("Cell alignment: PASS\n")
  cat("Module alignment: PASS\n")
  cat("Score validation: PASS\n")
}

# Cross-method consistency check

for (method in methods) {

  stopifnot(
    identical(
      dimnames(validated_scores[[method]]),
      dimnames(validated_scores[["VISION"]])
    )
  )
}

cat("\nCross-method alignment: PASS\n")

# Combine validation reports

report <- do.call(rbind, reports)
rownames(report) <- NULL

# Save validated matrices

saveRDS(
  validated_scores,
  file.path(
    output_dir,
    "cRA_validated_4_methods.rds"
  )
)

write.csv(
  report,
  file.path(
    output_dir,
    "cRA_score_validation_summary.csv"
  ),
  row.names = FALSE
)

# Save session information

capture.output(
  sessionInfo(),
  file = file.path(
    output_dir,
    "sessionInfo.txt"
  )
)

# Final summary

cat("\n===== FINAL VALIDATION SUMMARY =====\n")

print(report, row.names = FALSE)

cat("\nMethods:", length(methods), "\n")
cat("Cells:", length(cells), "\n")
cat("Modules:", length(module_names), "\n")
cat("Total validated scores:",
    sum(report$Total_scores), "\n")

cat("Methods passing validation:",
    sum(report$Status == "PASS"), "\n")

cat("Runtime:",
    as.numeric(
      difftime(Sys.time(), start_time, units = "secs")
    ), "seconds\n")

cat("\nALL FOUR METHODS VALIDATED SUCCESSFULLY\n")