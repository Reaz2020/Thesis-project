# ============================================================
# Script 07: PBMCpedia AddModuleScore
# Cells: 10,000
# Modules: 62
# Unique module genes: 326
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

start_time <- Sys.time()

set.seed(123)

# 1. Load normalized data and final module library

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

cat("\n===== PBMCPEDIA ADDMODULESCORE =====\n")

cat("Cells:", ncol(expr), "\n")
cat("Gene features:", nrow(expr), "\n")
cat("Modules:", length(modules), "\n")
cat("Random seed: 123\n")

# 3. Calculate module scores

cat("\nStarting AddModuleScore...\n")

pbmc <- AddModuleScore(
  object = pbmc,
  features = modules,
  assay = "RNA",
  slot = "data",
  name = "AMS_",
  nbin = 24,
  ctrl = 100,
  seed = 123,
  search = FALSE
)

# 4. Extract calculated scores

score_columns <- paste0(
  "AMS_", seq_along(modules)
)

scores <- as.matrix(
  pbmc@meta.data[, score_columns, drop = FALSE]
)

scores <- scores[colnames(expr), , drop = FALSE]

colnames(scores) <- paste0(
  "AddModuleScore__",
  names(modules)
)

# 5. Validate scores

stopifnot(
  nrow(scores) == 10000,
  ncol(scores) == 62,
  identical(rownames(scores), colnames(expr)),
  all(is.finite(scores))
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
    "PBMCpedia_AddModuleScore_scores.rds"
  )
)

write.csv(
  output,
  file.path(
    results_dir,
    "PBMCpedia_AddModuleScore_scores.csv"
  ),
  row.names = FALSE
)

# 8. Calculate module score summary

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
    "PBMCpedia_AddModuleScore_summary.csv"
  ),
  row.names = FALSE
)

# 9. Save method settings

writeLines(
  c(
    "Method: AddModuleScore",
    "Input: Normalized RNA data layer",
    "Cells: 10000",
    "Modules: 62",
    "Unique module genes: 326",
    "Background gene features: 33861",
    "nbin: 24",
    "ctrl: 100",
    "seed: 123",
    paste("Seurat version:", packageVersion("Seurat"))
  ),
  file.path(
    results_dir,
    "PBMCpedia_AddModuleScore_parameters.txt"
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

cat("\nADDMODULESCORE SCORING COMPLETED\n")