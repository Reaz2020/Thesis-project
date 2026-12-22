# ============================================================
# Script 09: PBMCpedia VISION scoring
# Cells: 10,000
# Modules: 62
# Unique module genes: 326
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(VISION)
})

start_time <- Sys.time()

set.seed(123)

# ============================================================
# 1. Load normalized data and final module library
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
  all(lengths(modules) >= 3),
  !anyDuplicated(colnames(expr))
)

cat("\n===== PBMCPEDIA VISION SCORING =====\n")

cat("Cells:", ncol(expr), "\n")
cat("Gene features:", nrow(expr), "\n")
cat("Modules:", length(modules), "\n")

cat(
  "VISION version:",
  as.character(packageVersion("VISION")),
  "\n"
)

cat("Random seed: 123\n")

# Release unnecessary Seurat object

rm(pbmc)
gc()

# ============================================================
# 3. Create VISION gene signatures
# ============================================================

signatures <- lapply(
  names(modules),
  function(m) {

    genes <- modules[[m]]

    weights <- setNames(
      rep(1, length(genes)),
      genes
    )

    VISION::createGeneSignature(
      name = m,
      sigData = weights
    )
  }
)

names(signatures) <- names(modules)

stopifnot(
  length(signatures) == 62
)

cat(
  "VISION signatures created:",
  length(signatures),
  "\n"
)

# ============================================================
# 4. Initialize VISION object
# ============================================================

cat("\nInitializing VISION object...\n")

vis <- VISION::Vision(
  data = expr,
  signatures = list(),
  pool = FALSE
)

# ============================================================
# 5. Add all module signatures
# ============================================================

vis <- VISION::addSignatures(
  object = vis,
  signatures = signatures,
  min_signature_genes = 3,
  sig_gene_threshold = 0
)

# Verify that all signatures were retained

stopifnot(
  length(vis@sigData) == 62,
  setequal(
    names(vis@sigData),
    names(modules)
  )
)

# Verify retained genes for every module

for (m in names(modules)) {

  retained_genes <- names(
    vis@sigData[[m]]@sigDict
  )

  stopifnot(
    setequal(
      retained_genes,
      modules[[m]]
    )
  )
}

cat("Signature retention validation: PASS\n")
cat("Signature gene validation: PASS\n")

# ============================================================
# 6. Check effective signature normalization
# ============================================================

effective_norm <-
  vis@params$signatures$sigNormMethod

cat(
  "Effective normalization:",
  effective_norm,
  "\n"
)

stopifnot(
  identical(
    effective_norm,
    "znorm_columns"
  )
)

# ============================================================
# 7. Calculate VISION scores
# ============================================================

cat("\nStarting VISION scoring...\n")

scoring_start <- Sys.time()

vis <- VISION::calcSignatureScores(
  object = vis,
  sig_norm_method = NULL,
  sig_gene_importance = TRUE
)

scoring_time <- as.numeric(
  difftime(
    Sys.time(),
    scoring_start,
    units = "secs"
  )
)

cat("VISION scoring completed.\n")

# ============================================================
# 8. Extract and align module scores
# ============================================================

scores <- as.matrix(
  VISION::getSignatureScores(vis)
)

cat(
  "Raw score dimensions:",
  dim(scores),
  "\n"
)

stopifnot(
  nrow(scores) == 10000,
  ncol(scores) == 62,
  !anyDuplicated(rownames(scores)),
  setequal(
    rownames(scores),
    colnames(expr)
  ),
  setequal(
    colnames(scores),
    names(modules)
  )
)

scores <- scores[
  colnames(expr),
  names(modules),
  drop = FALSE
]

colnames(scores) <- paste0(
  "VISION__",
  names(modules)
)

# ============================================================
# 9. Validate scores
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

cat("Score quality validation: PASS\n")

# ============================================================
# 10. Prepare output
# ============================================================

results_dir <- "PBMCpedia/results"

output <- data.frame(
  cell_id = rownames(scores),
  scores,
  check.names = FALSE
)

# ============================================================
# 11. Save module scores
# ============================================================

saveRDS(
  output,
  file.path(
    results_dir,
    "PBMCpedia_VISION_scores.rds"
  )
)

write.csv(
  output,
  file.path(
    results_dir,
    "PBMCpedia_VISION_scores.csv"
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
    "PBMCpedia_VISION_summary.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 13. Save signature gene importance
# ============================================================

saveRDS(
  vis@SigGeneImportance,
  file.path(
    results_dir,
    "PBMCpedia_VISION_gene_importance.rds"
  )
)

# ============================================================
# 14. Save methodological settings
# ============================================================

writeLines(
  c(
    "Method: VISION",
    "Input: Normalized RNA data layer",
    "Cells: 10000",
    "Modules: 62",
    "Unique module genes: 326",
    "Background gene features: 33861",
    "Minimum signature genes: 3",
    "Signature gene threshold: 0",
    "Gene weights: 1",
    "Signature normalization override: NULL",
    paste(
      "Effective normalization:",
      effective_norm
    ),
    "Signature gene importance: TRUE",
    "Cell pooling: FALSE",
    "Independent cell batching: FALSE",
    "Random seed: 123",
    paste(
      "VISION version:",
      packageVersion("VISION")
    )
  ),
  file.path(
    results_dir,
    "PBMCpedia_VISION_parameters.txt"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    results_dir,
    "PBMCpedia_VISION_sessionInfo.txt"
  )
)

# ============================================================
# 15. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat("Cells:", nrow(scores), "\n")
cat("Modules:", ncol(scores), "\n")
cat("Total scores:", length(scores), "\n")
cat("Missing scores:", sum(is.na(scores)), "\n")
cat("Infinite scores:", sum(is.infinite(scores)), "\n")

cat(
  "Constant modules:",
  sum(summary$SD == 0),
  "\n"
)

cat("Minimum score:", min(scores), "\n")
cat("Maximum score:", max(scores), "\n")
cat("Scoring runtime:", scoring_time, "seconds\n")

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

cat("\nVISION SCORING COMPLETED\n")