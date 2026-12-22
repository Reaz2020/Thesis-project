# ============================================================
# Script 10: PBMCpedia singscore
# Cells: 10,000
# Modules: 62
# Unique module genes: 326
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(singscore)
})

start_time <- Sys.time()

set.seed(123)

# 1. Load normalized data and module library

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

# 2. Validate input

stopifnot(
  ncol(expr) == 10000,
  nrow(expr) == 33861,
  length(modules) == 62,
  length(unique(unlist(modules))) == 326,
  all(unlist(modules) %in% rownames(expr)),
  all(lengths(modules) > 0),
  !anyDuplicated(colnames(expr))
)

cat("\n===== PBMCPEDIA SINGSCORE =====\n")

cat("Cells:", ncol(expr), "\n")
cat("Gene features:", nrow(expr), "\n")
cat("Modules:", length(modules), "\n")

cat(
  "singscore version:",
  as.character(packageVersion("singscore")),
  "\n"
)

rm(pbmc)
gc()

# 3. Prepare cell batches

batch_size <- 128

batches <- split(
  seq_len(ncol(expr)),
  ceiling(seq_len(ncol(expr)) / batch_size)
)

cat("Batch size:", batch_size, "\n")
cat("Total batches:", length(batches), "\n")
cat("Ranking ties method: average\n")
cat("centerScore: TRUE\n")

# 4. Prepare score matrix

scores <- matrix(
  NA_real_,
  nrow = ncol(expr),
  ncol = length(modules),
  dimnames = list(
    colnames(expr),
    names(modules)
  )
)

# 5. Calculate singscore in batches

cat("\nStarting singscore scoring...\n")

for (b in seq_along(batches)) {

  idx <- batches[[b]]

  # Keep all gene features for each cell

  expr_batch <- as.matrix(
    expr[, idx, drop = FALSE]
  )

  # Rank genes within each cell

  ranked <- singscore::rankGenes(
    expr_batch,
    tiesMethod = "average"
  )

  stopifnot(
    identical(dim(ranked), dim(expr_batch)),
    identical(rownames(ranked), rownames(expr_batch)),
    identical(colnames(ranked), colnames(expr_batch))
  )

  # Calculate scores for all 62 modules

  for (m in names(modules)) {

    result <- singscore::simpleScore(
      rankData = ranked,
      upSet = modules[[m]],
      centerScore = TRUE,
      knownDirection = TRUE
    )

    stopifnot(
      nrow(result) == length(idx),
      all(colnames(expr_batch) %in% rownames(result))
    )

    scores[idx, m] <- result[
      colnames(expr_batch),
      "TotalScore"
    ]
  }

  stopifnot(
    all(is.finite(scores[idx, , drop = FALSE]))
  )

  cat(
    "Completed batch:",
    b, "/", length(batches),
    "| Cells completed:", max(idx),
    "\n"
  )

  rm(expr_batch, ranked, result)

  if (b %% 10 == 0) {
    gc()
  }
}

# 6. Validate final scores

stopifnot(
  nrow(scores) == 10000,
  ncol(scores) == 62,
  identical(rownames(scores), colnames(expr)),
  all(is.finite(scores))
)

cat("\nScore quality validation: PASS\n")

# 7. Prepare output

results_dir <- "PBMCpedia/results"

colnames(scores) <- paste0(
  "singscore__",
  names(modules)
)

output <- data.frame(
  cell_id = rownames(scores),
  scores,
  check.names = FALSE
)

# 8. Save module scores

saveRDS(
  output,
  file.path(
    results_dir,
    "PBMCpedia_singscore_scores.rds"
  )
)

write.csv(
  output,
  file.path(
    results_dir,
    "PBMCpedia_singscore_scores.csv"
  ),
  row.names = FALSE
)

# 9. Module score summary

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
    "PBMCpedia_singscore_summary.csv"
  ),
  row.names = FALSE
)

# 10. Save methodological settings

writeLines(
  c(
    "Method: singscore",
    "Input: Normalized RNA data layer",
    "Cells: 10000",
    "Modules: 62",
    "Unique module genes: 326",
    "Background gene features: 33861",
    "Ranking: Within each cell",
    "tiesMethod: average",
    "centerScore: TRUE",
    "knownDirection: TRUE",
    "Batch size: 128",
    "Random seed: 123",
    paste(
      "singscore version:",
      packageVersion("singscore")
    )
  ),
  file.path(
    results_dir,
    "PBMCpedia_singscore_parameters.txt"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    results_dir,
    "PBMCpedia_singscore_sessionInfo.txt"
  )
)

# 11. Final summary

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

cat("\nSINGSCORE SCORING COMPLETED\n")