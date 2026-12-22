# ============================================================
# Script 13: PBMCpedia ssGSEA scoring
# Cells: 10,000
# Modules: 62
# Unique module genes: 326
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(GSVA)
  library(BiocParallel)
})

start_time <- Sys.time()

set.seed(123)

# ============================================================
# 1. Load normalized data and module library
# ============================================================

pbmc <- readRDS(
  "PBMCpedia/data/PBMCpedia_preprocessed.rds"
)

modules <- readRDS(
  "PBMCpedia/data/PBMCpedia_modules_final_detected.rds"
)

expr <- SeuratObject::GetAssayData(
  pbmc,
  assay = "RNA",
  layer = "data"
)

# ============================================================
# 2. Validate input
# ============================================================

stopifnot(
  ncol(expr) == 10000,
  nrow(expr) == 33861,
  length(modules) == 62,
  length(unique(unlist(modules))) == 326,
  all(unlist(modules) %in% rownames(expr)),
  all(lengths(modules) > 0),
  !anyDuplicated(colnames(expr)),
  !anyDuplicated(rownames(expr))
)

cat("\n===== PBMCPEDIA SSGSEA SCORING =====\n")

cat("Cells:", ncol(expr), "\n")
cat("Gene features:", nrow(expr), "\n")
cat("Modules:", length(modules), "\n")

cat(
  "GSVA version:",
  as.character(packageVersion("GSVA")),
  "\n"
)

rm(pbmc)
gc()

# ============================================================
# 3. Configure ssGSEA
# ============================================================

batch_size <- 500
alpha <- 0.25

batches <- split(
  seq_len(ncol(expr)),
  ceiling(seq_len(ncol(expr)) / batch_size)
)

cat("\n===== SSGSEA CONFIGURATION =====\n")

cat("Batch size:", batch_size, "\n")
cat("Total batches:", length(batches), "\n")
cat("Alpha:", alpha, "\n")
cat("Internal normalization: FALSE\n")
cat("Global normalization: TRUE\n")

# ============================================================
# 4. Prepare raw score matrix
# ============================================================

raw_scores <- matrix(
  NA_real_,
  nrow = ncol(expr),
  ncol = length(modules),
  dimnames = list(
    colnames(expr),
    names(modules)
  )
)

# ============================================================
# 5. Define ssGSEA scoring function
# ============================================================

score_batch <- function(batch_expr) {

  parameters <- GSVA::ssgseaParam(
    exprData = batch_expr,
    geneSets = modules,
    minSize = 1,
    maxSize = Inf,
    alpha = alpha,
    normalize = FALSE
  )

  result <- GSVA::gsva(
    parameters,
    verbose = FALSE,
    BPPARAM = BiocParallel::SerialParam()
  )

  batch_result <- as.matrix(result)

  stopifnot(
    setequal(
      rownames(batch_result),
      names(modules)
    ),
    setequal(
      colnames(batch_result),
      colnames(batch_expr)
    ),
    !anyDuplicated(rownames(batch_result)),
    !anyDuplicated(colnames(batch_result))
  )

  batch_scores <- t(
    batch_result[
      names(modules),
      colnames(batch_expr),
      drop = FALSE
    ]
  )

  stopifnot(
    all(is.finite(batch_scores))
  )

  batch_scores
}

# ============================================================
# 6. Calculate raw ssGSEA scores in batches
# ============================================================

cat("\nStarting ssGSEA scoring...\n")

scoring_start <- Sys.time()

for (b in seq_along(batches)) {

  idx <- batches[[b]]

  batch_expr <- expr[
    , idx, drop = FALSE
  ]

  batch_scores <- score_batch(batch_expr)

  stopifnot(
    nrow(batch_scores) == length(idx),
    ncol(batch_scores) == 62,
    identical(
      rownames(batch_scores),
      colnames(expr)[idx]
    )
  )

  raw_scores[idx, ] <- batch_scores

  cat(
    "Completed batch:",
    b, "/", length(batches),
    "| Cells completed:", max(idx),
    "| Validation: PASS\n"
  )

  rm(batch_expr, batch_scores)
  gc()
}

scoring_time <- as.numeric(
  difftime(
    Sys.time(),
    scoring_start,
    units = "secs"
  )
)

# ============================================================
# 7. Validate raw scores
# ============================================================

stopifnot(
  nrow(raw_scores) == 10000,
  ncol(raw_scores) == 62,
  all(is.finite(raw_scores)),
  identical(
    rownames(raw_scores),
    colnames(expr)
  )
)

cat("\nRaw score quality: PASS\n")

results_dir <- "PBMCpedia/results"

# Save raw scores before normalization

saveRDS(
  raw_scores,
  file.path(
    results_dir,
    "PBMCpedia_ssGSEA_raw_scores.rds"
  )
)

# ============================================================
# 8. Global normalization
# ============================================================

raw_min <- min(raw_scores)
raw_max <- max(raw_scores)

normalization_factor <- raw_max - raw_min

stopifnot(
  is.finite(normalization_factor),
  normalization_factor > 0
)

scores <- raw_scores / normalization_factor

cat("\n===== GLOBAL NORMALIZATION =====\n")

cat("Minimum raw score:", raw_min, "\n")
cat("Maximum raw score:", raw_max, "\n")

cat(
  "Global normalization factor:",
  normalization_factor,
  "\n"
)

cat(
  "Normalized score range:",
  diff(range(scores)),
  "\n"
)

stopifnot(
  abs(diff(range(scores)) - 1) < 1e-10
)

cat("Global normalization validation: PASS\n")

# ============================================================
# 9. Batch/context consistency test
# ============================================================

cat("\n===== BATCH CONTEXT VALIDATION =====\n")

# Recalculate the same 100 cells separately.
# Their raw scores should not depend on other cells
# included in the scoring batch.

test_idx <- seq_len(100)

test_scores <- score_batch(
  expr[, test_idx, drop = FALSE]
)

context_difference <- max(
  abs(
    test_scores -
      raw_scores[test_idx, , drop = FALSE]
  )
)

cat(
  "Maximum context difference:",
  context_difference,
  "\n"
)

stopifnot(
  context_difference < 1e-8
)

cat("Batch/context validation: PASS\n")

rm(test_scores)
gc()

# ============================================================
# 10. Validate final normalized scores
# ============================================================

stopifnot(
  nrow(scores) == 10000,
  ncol(scores) == 62,
  all(is.finite(scores)),
  identical(
    rownames(scores),
    colnames(expr)
  )
)

cat("Score quality validation: PASS\n")

# ============================================================
# 11. Save standardized module scores
# ============================================================

colnames(scores) <- paste0(
  "ssGSEA__",
  names(modules)
)

output <- data.frame(
  cell_id = rownames(scores),
  scores,
  check.names = FALSE
)

saveRDS(
  output,
  file.path(
    results_dir,
    "PBMCpedia_ssGSEA_scores.rds"
  )
)

write.csv(
  output,
  file.path(
    results_dir,
    "PBMCpedia_ssGSEA_scores.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 12. Module score summary
# ============================================================

summary <- data.frame(
  Module = names(modules),
  Genes = lengths(modules),
  Mean = colMeans(scores),
  SD = apply(scores, 2, sd),
  Minimum = apply(scores, 2, min),
  Maximum = apply(scores, 2, max)
)

write.csv(
  summary,
  file.path(
    results_dir,
    "PBMCpedia_ssGSEA_summary.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 13. Save normalization information
# ============================================================

normalization_summary <- data.frame(
  Minimum_raw_score = raw_min,
  Maximum_raw_score = raw_max,
  Normalization_factor = normalization_factor,
  Minimum_normalized_score = min(scores),
  Maximum_normalized_score = max(scores),
  Normalized_range = diff(range(scores)),
  Context_difference = context_difference
)

write.csv(
  normalization_summary,
  file.path(
    results_dir,
    "PBMCpedia_ssGSEA_normalization.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 14. Save methodological settings
# ============================================================

writeLines(
  c(
    "Method: ssGSEA",
    "Input: Normalized RNA data layer",
    "Cells: 10000",
    "Modules: 62",
    "Unique module genes: 326",
    "Background gene features: 33861",
    "Alpha: 0.25",
    "Batch size: 500",
    "Number of batches: 20",
    "Internal normalization: FALSE",
    "Global normalization: TRUE",
    "Normalization: raw score / global range",
    paste(
      "Normalization factor:",
      normalization_factor
    ),
    paste(
      "Maximum context difference:",
      context_difference
    ),
    "CPU cores: 1",
    "Random seed: 123",
    paste(
      "GSVA version:",
      packageVersion("GSVA")
    )
  ),
  file.path(
    results_dir,
    "PBMCpedia_ssGSEA_parameters.txt"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    results_dir,
    "PBMCpedia_ssGSEA_sessionInfo.txt"
  )
)

# ============================================================
# 15. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat("Cells:", nrow(scores), "\n")
cat("Modules:", ncol(scores), "\n")
cat("Total scores:", length(scores), "\n")
cat("Batches completed:", length(batches), "\n")
cat("Missing scores:", sum(is.na(scores)), "\n")
cat("Infinite scores:", sum(is.infinite(scores)), "\n")
cat("Constant modules:", sum(summary$SD == 0), "\n")
cat("Minimum score:", min(scores), "\n")
cat("Maximum score:", max(scores), "\n")

cat(
  "Global normalization factor:",
  normalization_factor,
  "\n"
)

cat(
  "Maximum context difference:",
  context_difference,
  "\n"
)

cat(
  "Scoring runtime:",
  scoring_time,
  "seconds\n"
)

cat(
  "Total runtime:",
  as.numeric(
    difftime(
      Sys.time(),
      start_time,
      units = "secs"
    )
  ),
  "seconds\n"
)

cat("\nSSGSEA SCORING COMPLETED\n")