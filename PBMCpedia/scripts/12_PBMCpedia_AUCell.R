# ============================================================
# Script 12: PBMCpedia AUCell scoring
# Cells: 10,000
# Modules: 62
# Unique module genes: 326
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(AUCell)
  library(BiocParallel)
})

start_time <- Sys.time()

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

cat("\n===== PBMCPEDIA AUCELL SCORING =====\n")

cat("Cells:", ncol(expr), "\n")
cat("Gene features:", nrow(expr), "\n")
cat("Modules:", length(modules), "\n")

cat(
  "AUCell version:",
  as.character(packageVersion("AUCell")),
  "\n"
)

rm(pbmc)
gc()

# ============================================================
# 3. Configure AUCell
# ============================================================

batch_size <- 500
auc_fraction <- 0.05
auc_max_rank <- ceiling(
  auc_fraction * nrow(expr)
)

seed <- 123
number_cores <- 1
normalize_auc <- TRUE

batches <- split(
  seq_len(ncol(expr)),
  ceiling(seq_len(ncol(expr)) / batch_size)
)

stopifnot(
  auc_max_rank == 1694,
  length(batches) == 20
)

cat("\n===== AUCELL CONFIGURATION =====\n")

cat("Batch size:", batch_size, "\n")
cat("Total batches:", length(batches), "\n")
cat("Ranking fraction:", auc_fraction, "\n")
cat("aucMaxRank:", auc_max_rank, "\n")
cat("normAUC:", normalize_auc, "\n")
cat("CPU cores:", number_cores, "\n")
cat("Random seed:", seed, "\n")

# ============================================================
# 4. Check detected genes per cell
# ============================================================

detected_per_cell <- Matrix::colSums(expr > 0)

cat("\n===== CELL DETECTION SUMMARY =====\n")

print(summary(detected_per_cell))

cat(
  "Cells below aucMaxRank:",
  sum(detected_per_cell < auc_max_rank),
  "\n"
)

# ============================================================
# 5. Prepare score matrix
# ============================================================

scores <- matrix(
  NA_real_,
  nrow = ncol(expr),
  ncol = length(modules),
  dimnames = list(
    colnames(expr),
    names(modules)
  )
)

# ============================================================
# 6. Calculate AUCell scores
# ============================================================

cat("\nStarting AUCell scoring...\n")

# Set seed once before the complete batch loop.

set.seed(seed)

for (b in seq_along(batches)) {

  idx <- batches[[b]]

  batch_expr <- expr[
    , idx, drop = FALSE
  ]

  batch_cell_ids <- colnames(batch_expr)

  # Build within-cell gene rankings

  rankings <- AUCell::AUCell_buildRankings(
    batch_expr,
    plotStats = FALSE,
    BPPARAM = BiocParallel::SerialParam(),
    verbose = FALSE
  )

  # Calculate normalized AUC

  auc_result <- AUCell::AUCell_calcAUC(
    geneSets = modules,
    rankings = rankings,
    aucMaxRank = auc_max_rank,
    normAUC = normalize_auc,
    nCores = number_cores,
    verbose = FALSE
  )

  # Extract module scores

  batch_auc <- as.matrix(
    AUCell::getAUC(auc_result)
  )

  stopifnot(
    setequal(
      rownames(batch_auc),
      names(modules)
    ),
    setequal(
      colnames(batch_auc),
      batch_cell_ids
    ),
    !anyDuplicated(rownames(batch_auc)),
    !anyDuplicated(colnames(batch_auc))
  )

  # Convert modules x cells to cells x modules

  batch_scores <- t(
    batch_auc[
      names(modules),
      batch_cell_ids,
      drop = FALSE
    ]
  )

  stopifnot(
    nrow(batch_scores) == length(idx),
    ncol(batch_scores) == 62,
    identical(
      rownames(batch_scores),
      batch_cell_ids
    ),
    all(is.finite(batch_scores)),
    all(batch_scores >= -1e-10),
    all(batch_scores <= 1 + 1e-10)
  )

  scores[idx, ] <- batch_scores

  cat(
    "Completed batch:",
    b, "/", length(batches),
    "| Cells completed:", max(idx),
    "\n"
  )

  rm(
    batch_expr,
    rankings,
    auc_result,
    batch_auc,
    batch_scores
  )

  gc()
}

# ============================================================
# 7. Validate final scores
# ============================================================

stopifnot(
  nrow(scores) == 10000,
  ncol(scores) == 62,
  identical(
    rownames(scores),
    colnames(expr)
  ),
  all(is.finite(scores))
)

cat("\nScore quality validation: PASS\n")

# ============================================================
# 8. Prepare output
# ============================================================

results_dir <- "PBMCpedia/results"

colnames(scores) <- paste0(
  "AUCell__",
  names(modules)
)

output <- data.frame(
  cell_id = rownames(scores),
  scores,
  check.names = FALSE
)

# ============================================================
# 9. Save scores
# ============================================================

saveRDS(
  output,
  file.path(
    results_dir,
    "PBMCpedia_AUCell_scores.rds"
  )
)

write.csv(
  output,
  file.path(
    results_dir,
    "PBMCpedia_AUCell_scores.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 10. Module score summary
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
    "PBMCpedia_AUCell_summary.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 11. Save cell detection diagnostics
# ============================================================

detection_summary <- data.frame(
  cell_id = colnames(expr),
  Detected_genes = detected_per_cell,
  Below_aucMaxRank =
    detected_per_cell < auc_max_rank
)

write.csv(
  detection_summary,
  file.path(
    results_dir,
    "PBMCpedia_AUCell_cell_detection.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 12. Save methodological settings
# ============================================================

writeLines(
  c(
    "Method: AUCell",
    "Input: Normalized RNA data layer",
    "Cells: 10000",
    "Modules: 62",
    "Unique module genes: 326",
    "Background gene features: 33861",
    "Ranking: Within each cell",
    "Ranking fraction: 0.05",
    paste("aucMaxRank:", auc_max_rank),
    "normAUC: TRUE",
    "Batch size: 500",
    "Number of batches: 20",
    "CPU cores: 1",
    "Parallel backend: SerialParam",
    "Random seed: 123",
    "Seed set once before batch loop",
    paste(
      "AUCell version:",
      packageVersion("AUCell")
    )
  ),
  file.path(
    results_dir,
    "PBMCpedia_AUCell_parameters.txt"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    results_dir,
    "PBMCpedia_AUCell_sessionInfo.txt"
  )
)

# ============================================================
# 13. Final summary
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
cat("aucMaxRank:", auc_max_rank, "\n")

cat(
  "Cells below aucMaxRank:",
  sum(detected_per_cell < auc_max_rank),
  "\n"
)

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

cat("\nAUCELL SCORING COMPLETED\n")