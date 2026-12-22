# ============================================================
# Script 11: PBMCpedia GSVA scoring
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
  !anyDuplicated(colnames(expr))
)

cat("\n===== PBMCPEDIA GSVA SCORING =====\n")

cat("Cells:", ncol(expr), "\n")
cat("Gene features:", nrow(expr), "\n")
cat("Modules:", length(modules), "\n")

cat(
  "GSVA version:",
  as.character(packageVersion("GSVA")),
  "\n"
)

if (packageVersion("GSVA") != "2.6.12") {
  warning("GSVA version differs from WuImmune.")
}

# Release unnecessary Seurat object

rm(pbmc)
gc()

# ============================================================
# 3. Prepare GSVA parameters
# ============================================================

param_args <- list(
  exprData = expr,
  geneSets = modules,
  kcdf = "Gaussian",
  minSize = 1,
  maxSize = Inf,
  tau = 1,
  maxDiff = TRUE,
  absRanking = FALSE,
  sparse = TRUE,
  filterRows = TRUE
)

# Preserve ECDF-based normalization if using a newer GSVA
# version that supports alternative row normalization.

if ("rowNorm" %in% names(formals(GSVA::gsvaParam))) {
  param_args$rowNorm <- "ecdf"
}

gsva_parameters <- do.call(
  GSVA::gsvaParam,
  param_args
)

cat("\n===== GSVA PARAMETERS =====\n")

print(gsva_parameters)

# ============================================================
# 4. Calculate GSVA scores
# ============================================================

cat("\nStarting full GSVA scoring...\n")

scoring_start <- Sys.time()

gsva_result <- GSVA::gsva(
  gsva_parameters,
  verbose = TRUE,
  BPPARAM = BiocParallel::SerialParam()
)

scoring_time <- as.numeric(
  difftime(
    Sys.time(),
    scoring_start,
    units = "secs"
  )
)

cat("\nGSVA scoring completed.\n")

# ============================================================
# 5. Check retained module genes
# ============================================================

results_dir <- "PBMCpedia/results"

used_sets <- tryCatch(
  GSVA::geneSets(gsva_result),
  error = function(e) {
    attr(gsva_result, "geneSets")
  }
)

if (is.list(used_sets) && !is.null(names(used_sets))) {

  saveRDS(
    used_sets,
    file.path(
      results_dir,
      "PBMCpedia_GSVA_retained_gene_sets.rds"
    )
  )

  coverage <- data.frame(
    Module = names(modules),
    Input_genes = lengths(modules),
    Retained_genes = vapply(
      names(modules),
      function(m) length(used_sets[[m]]),
      integer(1)
    )
  )

  write.csv(
    coverage,
    file.path(
      results_dir,
      "PBMCpedia_GSVA_gene_retention.csv"
    ),
    row.names = FALSE
  )

  cat("\nModules affected by internal filtering:\n")

  print(
    coverage[
      coverage$Input_genes != coverage$Retained_genes,
    ]
  )

} else {

  warning(
    "Retained gene sets could not be extracted."
  )
}

# ============================================================
# 6. Convert and align score matrix
# ============================================================

raw_scores <- as.matrix(gsva_result)

cat("\nRaw score dimensions:", dim(raw_scores), "\n")

missing_modules <- setdiff(
  names(modules),
  rownames(raw_scores)
)

cat("Missing modules:", length(missing_modules), "\n")

if (length(missing_modules) > 0) {

  print(missing_modules)

  stop("GSVA did not retain all 62 modules.")
}

stopifnot(
  nrow(raw_scores) == 62,
  ncol(raw_scores) == 10000,
  !anyDuplicated(colnames(raw_scores)),
  setequal(colnames(raw_scores), colnames(expr)),
  setequal(rownames(raw_scores), names(modules))
)

# Convert modules x cells into cells x modules

scores <- t(
  raw_scores[
    names(modules),
    colnames(expr),
    drop = FALSE
  ]
)

colnames(scores) <- paste0(
  "GSVA__",
  names(modules)
)

# ============================================================
# 7. Validate scores
# ============================================================

stopifnot(
  nrow(scores) == 10000,
  ncol(scores) == 62,
  identical(rownames(scores), colnames(expr)),
  all(is.finite(scores))
)

cat("Score quality validation: PASS\n")

# ============================================================
# 8. Prepare output
# ============================================================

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
    "PBMCpedia_GSVA_scores.rds"
  )
)

write.csv(
  output,
  file.path(
    results_dir,
    "PBMCpedia_GSVA_scores.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 10. Module score summary
# ============================================================

summary <- data.frame(
  Module = names(modules),
  Input_genes = lengths(modules),
  Mean = colMeans(scores),
  SD = apply(scores, 2, sd),
  Minimum = apply(scores, 2, min),
  Maximum = apply(scores, 2, max)
)

write.csv(
  summary,
  file.path(
    results_dir,
    "PBMCpedia_GSVA_summary.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 11. Save methodological settings
# ============================================================

capture.output(
  print(gsva_parameters),
  file = file.path(
    results_dir,
    "PBMCpedia_GSVA_parameters.txt"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    results_dir,
    "PBMCpedia_GSVA_sessionInfo.txt"
  )
)

# ============================================================
# 12. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat("Cells:", nrow(scores), "\n")
cat("Modules:", ncol(scores), "\n")
cat("Total scores:", length(scores), "\n")
cat("Missing scores:", sum(is.na(scores)), "\n")
cat("Infinite scores:", sum(is.infinite(scores)), "\n")
cat("Constant modules:", sum(summary$SD == 0), "\n")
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

cat("\nGSVA SCORING COMPLETED\n")