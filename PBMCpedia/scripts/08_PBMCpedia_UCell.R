# ============================================================
# Script 08: PBMCpedia UCell scoring
# Cells: 10,000
# Modules: 62
# Unique module genes: 326
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(UCell)
})

start_time <- Sys.time()

set.seed(123)

# 1. Load normalized data

pbmc <- readRDS(
  "PBMCpedia/data/PBMCpedia_preprocessed.rds"
)

modules <- readRDS(
  "PBMCpedia/data/PBMCpedia_modules_final_detected.rds"
)

expr <- GetAssayData(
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

cat("\n===== PBMCPEDIA UCELL SCORING =====\n")

cat("Cells:", ncol(expr), "\n")
cat("Gene features:", nrow(expr), "\n")
cat("Modules:", length(modules), "\n")
cat("Random seed: 123\n")
cat("Chunk size: 500\n")
cat("CPU cores: 1\n")
cat("Maximum rank: 1500\n")

# 3. Calculate UCell scores

cat("\nStarting UCell scoring...\n")

pbmc <- UCell::AddModuleScore_UCell(
  obj = pbmc,
  features = modules,
  assay = "RNA",
  slot = "data",
  maxRank = 1500,
  chunk.size = 500,
  ncores = 1,
  name = "_UCell"
)

# 4. Extract calculated scores

score_columns <- paste0(
  names(modules), "_UCell"
)

stopifnot(
  all(score_columns %in% colnames(pbmc@meta.data))
)

scores <- as.matrix(
  pbmc@meta.data[, score_columns, drop = FALSE]
)

scores <- scores[colnames(expr), , drop = FALSE]

colnames(scores) <- paste0(
  "UCell__",
  names(modules)
)

# 5. Validate scores

stopifnot(
  nrow(scores) == 10000,
  ncol(scores) == 62,
  identical(rownames(scores), colnames(expr)),
  all(is.finite(scores)),
  all(scores >= 0),
  all(scores <= 1 + 1e-10)
)

# 6. Prepare output

results_dir <- "PBMCpedia/results"

output <- data.frame(
  cell_id = rownames(scores),
  scores,
  check.names = FALSE
)

# 7. Save module scores

saveRDS(
  output,
  file.path(
    results_dir,
    "PBMCpedia_UCell_scores.rds"
  )
)

write.csv(
  output,
  file.path(
    results_dir,
    "PBMCpedia_UCell_scores.csv"
  ),
  row.names = FALSE
)

# 8. Module score summary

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
    "PBMCpedia_UCell_summary.csv"
  ),
  row.names = FALSE
)

# 9. Save method settings

writeLines(
  c(
    "Method: UCell",
    "Input: Normalized RNA data layer",
    "Cells: 10000",
    "Modules: 62",
    "Unique module genes: 326",
    "Background gene features: 33861",
    "maxRank: 1500",
    "Chunk size: 500",
    "CPU cores: 1",
    "Seed: 123",
    paste("UCell version:", packageVersion("UCell"))
  ),
  file.path(
    results_dir,
    "PBMCpedia_UCell_parameters.txt"
  )
)

# 10. Final summary

cat("\n===== FINAL SUMMARY =====\n")

cat("Cells:", nrow(scores), "\n")
cat("Modules:", ncol(scores), "\n")
cat("Total scores:", length(scores), "\n")
cat("Missing scores:", sum(is.na(scores)), "\n")
cat("Infinite scores:", sum(is.infinite(scores)), "\n")
cat("Constant modules:", sum(summary$SD == 0), "\n")
cat("Minimum score:", min(scores), "\n")
cat("Maximum score:", max(scores), "\n")

cat(
  "Runtime:",
  as.numeric(
    difftime(
      Sys.time(), start_time,
      units = "secs"
    )
  ),
  "seconds\n"
)

cat("\nUCELL SCORING COMPLETED\n")