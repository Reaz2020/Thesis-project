
# ============================================================
# Script 26: WuImmune ssGSEA scoring
# Memory-efficient batch-based implementation
# ============================================================

library(Seurat)
library(Matrix)
library(GSVA)
library(BiocParallel)

dir.create("results", showWarnings = FALSE)

# ------------------------------------------------------------
# 1. Load dataset and gene modules
# ------------------------------------------------------------

cat("Loading WuImmune dataset...\n")

obj <- readRDS(
  "data/WuImmune_reclustered.rds"
)

modules <- readRDS(
  "data/WuImmune_62_modules_available.rds"
)

expr <- GetAssayData(
  obj,
  assay = "RNA",
  layer = "data"
)

stopifnot(
  ncol(expr) == 50063,
  nrow(expr) == 29733,
  length(modules) == 62,
  !anyDuplicated(colnames(expr)),
  !anyDuplicated(rownames(expr)),
  !anyDuplicated(names(modules))
)

modules <- lapply(
  modules,
  function(g) intersect(g, rownames(expr))
)

stopifnot(all(lengths(modules) > 0))

cat("Genes:", nrow(expr), "\n")
cat("Cells:", ncol(expr), "\n")
cat("Modules:", length(modules), "\n")
cat("GSVA version:", 
    as.character(packageVersion("GSVA")), "\n")

# Release the Seurat object to reduce memory usage

rm(obj)
gc()

# ------------------------------------------------------------
# 2. Define unnormalized ssGSEA scoring function
# ------------------------------------------------------------

run_ssgsea <- function(expression_matrix) {

  param <- GSVA::ssgseaParam(
    exprData = expression_matrix,
    geneSets = modules,
    minSize = 1,
    maxSize = Inf,
    alpha = 0.25,
    normalize = FALSE
  )

  result <- GSVA::gsva(
    param,
    verbose = FALSE,
    BPPARAM = BiocParallel::SerialParam()
  )

  stopifnot(
    all(names(modules) %in% rownames(result)),
    all(colnames(expression_matrix) %in%
          colnames(result))
  )

  result <- result[
    names(modules),
    colnames(expression_matrix),
    drop = FALSE
  ]

  result <- as.matrix(result)

  stopifnot(all(is.finite(result)))

  return(result)
}

# ------------------------------------------------------------
# 3. Validate batching on a small dataset
# ------------------------------------------------------------

cat("\nValidating batch-based scoring...\n")

set.seed(42)

test_idx <- sort(
  sample(seq_len(ncol(expr)), 100)
)

test_expr <- expr[, test_idx, drop = FALSE]

# Score 100 cells together

test_full <- run_ssgsea(test_expr)

# Score the same cells in two batches

test_batch1 <- run_ssgsea(
  test_expr[, 1:50, drop = FALSE]
)

test_batch2 <- run_ssgsea(
  test_expr[, 51:100, drop = FALSE]
)

test_combined <- cbind(
  test_batch1,
  test_batch2
)

test_combined <- test_combined[
  rownames(test_full),
  colnames(test_full),
  drop = FALSE
]

max_difference <- max(
  abs(test_full - test_combined)
)

cat(
  "Maximum difference between batched",
  "and unbatched scores:",
  max_difference, "\n"
)

if (!isTRUE(all.equal(
  test_full,
  test_combined,
  tolerance = 1e-8
))) {

  stop(
    "Batch validation failed. ",
    "Do not proceed with full scoring."
  )
}

cat("Batch validation passed.\n")

rm(
  test_expr,
  test_full,
  test_batch1,
  test_batch2,
  test_combined
)

gc()

# ------------------------------------------------------------
# 4. Prepare batches
# ------------------------------------------------------------

batch_size <- 500L

batches <- split(
  seq_len(ncol(expr)),
  ceiling(seq_len(ncol(expr)) / batch_size)
)

cat("\nBatch size:", batch_size, "\n")
cat("Total batches:", length(batches), "\n")

# Rows = modules
# Columns = cells

raw_scores <- matrix(
  NA_real_,
  nrow = length(modules),
  ncol = ncol(expr),
  dimnames = list(
    names(modules),
    colnames(expr)
  )
)

# ------------------------------------------------------------
# 5. Score all cells in batches
# ------------------------------------------------------------

start_time <- Sys.time()

for (b in seq_along(batches)) {

  idx <- batches[[b]]

  batch_expr <- expr[
    , idx, drop = FALSE
  ]

  batch_scores <- run_ssgsea(batch_expr)

  raw_scores[, idx] <- batch_scores

  cat(
    "Batch", b,
    "of", length(batches),
    "| Cells completed:", max(idx),
    "of", ncol(expr),
    "\n"
  )

  rm(batch_expr, batch_scores)

  gc(verbose = FALSE)
}

stopifnot(all(is.finite(raw_scores)))

# ------------------------------------------------------------
# 6. Apply global ssGSEA normalization
# ------------------------------------------------------------

cat("\nApplying global normalization...\n")

score_range <- range(raw_scores)

normalization_factor <- diff(score_range)

stopifnot(
  is.finite(normalization_factor),
  normalization_factor > 0
)

normalized_scores <- raw_scores /
  normalization_factor

cat("Raw score minimum:", score_range[1], "\n")
cat("Raw score maximum:", score_range[2], "\n")
cat("Normalization factor:",
    normalization_factor, "\n")

stopifnot(all(is.finite(normalized_scores)))

elapsed <- as.numeric(
  difftime(
    Sys.time(),
    start_time,
    units = "secs"
  )
)

# ------------------------------------------------------------
# 7. Format final scoring matrix
# ------------------------------------------------------------

scores <- t(normalized_scores)

colnames(scores) <- paste0(
  "ssGSEA__",
  colnames(scores)
)

output <- data.frame(
  cell_id = rownames(scores),
  scores,
  check.names = FALSE
)

stopifnot(
  nrow(output) == 50063,
  ncol(output) == 63,
  !anyDuplicated(output$cell_id)
)

constant_modules <- sum(
  apply(scores, 2, sd) == 0
)

# ------------------------------------------------------------
# 8. Save results
# ------------------------------------------------------------

saveRDS(
  output,
  "results/WuImmune_ssGSEA_scores.rds"
)

write.csv(
  output,
  "results/WuImmune_ssGSEA_scores.csv",
  row.names = FALSE
)

# Save scoring information

benchmark <- data.frame(
  Method = "ssGSEA",
  Package = "GSVA",
  Version = as.character(
    packageVersion("GSVA")
  ),
  Cells = nrow(scores),
  Genes = nrow(expr),
  Modules = ncol(scores),
  Batch_size = batch_size,
  Total_batches = length(batches),
  Alpha = 0.25,
  Normalization = "Global",
  Normalization_factor = normalization_factor,
  Validation_max_difference = max_difference,
  Runtime_seconds = elapsed,
  Runtime_minutes = elapsed / 60,
  Invalid_scores = sum(!is.finite(scores)),
  Constant_modules = constant_modules
)

write.csv(
  benchmark,
  "results/WuImmune_ssGSEA_benchmark.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 9. Final summary
# ------------------------------------------------------------

cat("\n")
cat("====================================\n")
cat("ssGSEA scoring completed successfully\n")
cat("====================================\n")

cat("Genes:", nrow(expr), "\n")
cat("Cells:", nrow(scores), "\n")
cat("Modules:", ncol(scores), "\n")
cat("Total scores:", length(scores), "\n")
cat("Total batches:", length(batches), "\n")
cat("Invalid scores:",
    sum(!is.finite(scores)), "\n")
cat("Constant modules:", constant_modules, "\n")
cat("Runtime in seconds:", elapsed, "\n")
cat("Runtime in minutes:", elapsed / 60, "\n")

cat("\nResults saved in results/\n")

print(benchmark, row.names = FALSE)
