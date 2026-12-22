# ============================================================
# Script 06: PBMCpedia MeanExpr scoring
# Dataset: 10,000 cells
# Modules: 62
# Method: Mean normalized gene expression
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

start_time <- Sys.time()

# 1. Load normalized data

pbmc <- readRDS(
  "PBMCpedia/data/PBMCpedia_preprocessed.rds"
)

modules <- readRDS(
  "PBMCpedia/data/PBMCpedia_modules_final_detected.rds"
)

# 2. Extract normalized RNA expression

expr <- GetAssayData(
  pbmc,
  assay = "RNA",
  layer = "data"
)

stopifnot(
  ncol(expr) == 10000,
  nrow(expr) == 33861,
  length(modules) == 62,
  length(unique(unlist(modules))) == 326,
  all(unlist(modules) %in% rownames(expr)),
  all(lengths(modules) > 0),
  !anyDuplicated(colnames(expr))
)

cat("\n===== PBMCPEDIA MEANEXPR SCORING =====\n")

cat("Cells:", ncol(expr), "\n")
cat("Gene features:", nrow(expr), "\n")
cat("Modules:", length(modules), "\n")

# 3. Prepare score matrix

scores <- matrix(
  NA_real_,
  nrow = ncol(expr),
  ncol = length(modules),
  dimnames = list(
    colnames(expr),
    names(modules)
  )
)

# 4. Calculate MeanExpr scores

for (m in names(modules)) {

  genes <- modules[[m]]

  scores[, m] <- Matrix::colMeans(
    expr[genes, , drop = FALSE]
  )

  cat(
    "Completed:", m,
    "| Genes:", length(genes),
    "\n"
  )
}

# 5. Validate scores

stopifnot(
  nrow(scores) == 10000,
  ncol(scores) == 62,
  all(is.finite(scores)),
  all(scores >= 0)
)

# 6. Prepare output

results_dir <- "PBMCpedia/results"

dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

colnames(scores) <- paste0(
  "MeanExpr__",
  names(modules)
)

output <- data.frame(
  cell_id = rownames(scores),
  scores,
  check.names = FALSE
)

# 7. Save scores

saveRDS(
  output,
  file.path(
    results_dir,
    "PBMCpedia_MeanExpr_scores.rds"
  )
)

write.csv(
  output,
  file.path(
    results_dir,
    "PBMCpedia_MeanExpr_scores.csv"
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
    "PBMCpedia_MeanExpr_summary.csv"
  ),
  row.names = FALSE
)

# 9. Final validation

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

cat("\nMEANEXPR SCORING COMPLETED\n")