# ============================================================
# Script 14: PBMCpedia JASMINE scoring
# Cells: 10,000
# Modules: 62
# Unique module genes: 326
# Method: JASMINE odds ratio
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

start_time <- Sys.time()

set.seed(123)

# ============================================================
# 1. Load original JASMINE implementation
# ============================================================

jasmine_source <-
  "external/JASMINE/JASMINE_V1_11October2021.r"

stopifnot(
  file.exists(jasmine_source)
)

source(jasmine_source)

stopifnot(
  exists("RankCalculation", mode = "function"),
  exists("ORCalculation", mode = "function")
)

source_md5 <- unname(
  tools::md5sum(jasmine_source)
)

cat("\n===== PBMCPEDIA JASMINE SCORING =====\n")

cat("Original JASMINE implementation loaded.\n")
cat("JASMINE source MD5:", source_md5, "\n")

if (source_md5 != "13fa3ee79e14fa69eb554c7256856c04") {
  warning(
    "JASMINE source differs from WuImmune reference."
  )
}

# ============================================================
# 2. Load normalized data and module library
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
# 3. Validate input
# ============================================================

stopifnot(
  ncol(expr) == 10000,
  nrow(expr) == 33861,
  length(modules) == 62,
  length(unique(unlist(modules))) == 326,
  all(unlist(modules) %in% rownames(expr)),
  all(lengths(modules) >= 2),
  !anyDuplicated(colnames(expr)),
  !anyDuplicated(rownames(expr))
)

cell_ids <- colnames(expr)
module_names <- names(modules)

cat("Cells:", ncol(expr), "\n")
cat("Gene features:", nrow(expr), "\n")
cat("Modules:", length(modules), "\n")

cat("Input validation: PASS\n")

rm(pbmc)
gc()

# ============================================================
# 4. Configure JASMINE
# ============================================================

batch_size <- 500

batches <- split(
  seq_len(ncol(expr)),
  ceiling(seq_len(ncol(expr)) / batch_size)
)

cat("\n===== JASMINE CONFIGURATION =====\n")

cat("Batch size:", batch_size, "\n")
cat("Total batches:", length(batches), "\n")
cat("Rank component: TRUE\n")
cat("Odds ratio component: TRUE\n")
cat("Global component normalization: TRUE\n")
cat("Component weights: 0.5 and 0.5\n")

# ============================================================
# 5. Prepare raw component matrices
# ============================================================

raw_rank <- matrix(
  NA_real_,
  nrow = length(cell_ids),
  ncol = length(modules),
  dimnames = list(
    cell_ids,
    module_names
  )
)

raw_or <- raw_rank

# ============================================================
# 6. Calculate raw JASMINE components
# ============================================================

cat("\nStarting JASMINE scoring...\n")

scoring_start <- Sys.time()

for (b in seq_along(batches)) {

  batch_start <- Sys.time()

  idx <- batches[[b]]

  batch_expr <- as.matrix(
    expr[, idx, drop = FALSE]
  )

  stopifnot(
    nrow(batch_expr) == 33861,
    identical(
      colnames(batch_expr),
      cell_ids[idx]
    )
  )

  for (m in seq_along(modules)) {

    genes <- modules[[m]]

    # Rank-based component

    rank_values <- apply(
      batch_expr,
      2,
      function(x) {

        names(x) <- rownames(batch_expr)

        RankCalculation(
          x,
          genes
        )
      }
    )

    # Odds-ratio component

    or_values <- ORCalculation(
      batch_expr,
      genes
    )

    stopifnot(
      length(rank_values) == length(idx),
      length(or_values) == length(idx),
      all(is.finite(rank_values)),
      all(is.finite(or_values))
    )

    raw_rank[idx, m] <- rank_values
    raw_or[idx, m] <- or_values
  }

  stopifnot(
    all(is.finite(
      raw_rank[idx, , drop = FALSE]
    )),
    all(is.finite(
      raw_or[idx, , drop = FALSE]
    ))
  )

  batch_seconds <- as.numeric(
    difftime(
      Sys.time(),
      batch_start,
      units = "secs"
    )
  )

  cat(
    "Completed batch:",
    b, "/", length(batches),
    "| Cells completed:", max(idx),
    "| Runtime:", round(batch_seconds, 2),
    "seconds | Validation: PASS\n"
  )

  rm(batch_expr, rank_values, or_values)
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
# 7. Validate raw component matrices
# ============================================================

stopifnot(
  nrow(raw_rank) == 10000,
  ncol(raw_rank) == 62,
  identical(dim(raw_rank), dim(raw_or)),
  identical(dimnames(raw_rank), dimnames(raw_or)),
  all(is.finite(raw_rank)),
  all(is.finite(raw_or))
)

cat("\nRaw rank component validation: PASS\n")
cat("Raw odds-ratio validation: PASS\n")

results_dir <- "PBMCpedia/results"

# Save raw components for reproducibility

saveRDS(
  list(
    rank = raw_rank,
    odds_ratio = raw_or
  ),
  file.path(
    results_dir,
    "PBMCpedia_JASMINE_raw_components.rds"
  )
)

# ============================================================
# 8. Define original WuImmune normalization
# ============================================================

safe_minmax <- function(x) {

  if (any(!is.finite(x))) {

    stop(
      "Non-finite raw JASMINE component detected."
    )
  }

  range_x <- range(x)

  if (range_x[1] == range_x[2]) {

    # Same handling as original WuImmune script

    return(rep(0, length(x)))
  }

  (x - range_x[1]) /
    (range_x[2] - range_x[1])
}

# ============================================================
# 9. Normalize components across ALL cells
# ============================================================

cat("\nStarting global component normalization...\n")

scores <- matrix(
  NA_real_,
  nrow = length(cell_ids),
  ncol = length(modules),
  dimnames = list(
    cell_ids,
    module_names
  )
)

for (m in seq_along(modules)) {

  normalized_rank <- safe_minmax(
    raw_rank[, m]
  )

  normalized_or <- safe_minmax(
    raw_or[, m]
  )

  # Equal weighting of both components

  scores[, m] <- (
    normalized_rank +
      normalized_or
  ) / 2
}

cat("Global component normalization: PASS\n")

# ============================================================
# 10. Validate final scores
# ============================================================

stopifnot(
  nrow(scores) == 10000,
  ncol(scores) == 62,
  identical(rownames(scores), cell_ids),
  identical(colnames(scores), module_names),
  all(is.finite(scores)),
  all(scores >= -1e-10),
  all(scores <= 1 + 1e-10)
)

cat("Score quality validation: PASS\n")

# ============================================================
# 11. Save standardized scores
# ============================================================

colnames(scores) <- paste0(
  "JASMINE__",
  module_names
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
    "PBMCpedia_JASMINE_scores.rds"
  )
)

write.csv(
  output,
  file.path(
    results_dir,
    "PBMCpedia_JASMINE_scores.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 12. Module score summary
# ============================================================

summary <- data.frame(
  Module = module_names,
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
    "PBMCpedia_JASMINE_summary.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 13. Raw component diagnostics
# ============================================================

component_summary <- data.frame(
  Module = module_names,

  Rank_minimum = apply(raw_rank, 2, min),
  Rank_maximum = apply(raw_rank, 2, max),
  Rank_SD = apply(raw_rank, 2, sd),

  OR_minimum = apply(raw_or, 2, min),
  OR_maximum = apply(raw_or, 2, max),
  OR_SD = apply(raw_or, 2, sd)
)

write.csv(
  component_summary,
  file.path(
    results_dir,
    "PBMCpedia_JASMINE_component_summary.csv"
  ),
  row.names = FALSE
)

cat(
  "Constant rank components:",
  sum(component_summary$Rank_SD == 0),
  "\n"
)

cat(
  "Constant odds-ratio components:",
  sum(component_summary$OR_SD == 0),
  "\n"
)

# ============================================================
# 14. Save methodological settings
# ============================================================

writeLines(
  c(
    "Method: JASMINE odds ratio",
    "Input: Normalized RNA data layer",
    "Cells: 10000",
    "Modules: 62",
    "Unique module genes: 326",
    "Background gene features: 33861",
    "Batch size: 500",
    "Number of batches: 20",
    "Rank component: RankCalculation",
    "Odds ratio component: ORCalculation",
    "Normalization: Min-max per component per module",
    "Normalization performed across all cells",
    "Constant components normalized to zero",
    "Final score: Mean of both normalized components",
    "Component weights: 0.5 and 0.5",
    "Random seed: 123",
    paste("Source file:", jasmine_source),
    paste("Source MD5:", source_md5)
  ),
  file.path(
    results_dir,
    "PBMCpedia_JASMINE_parameters.txt"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    results_dir,
    "PBMCpedia_JASMINE_sessionInfo.txt"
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

cat("\nJASMINE SCORING COMPLETED\n")