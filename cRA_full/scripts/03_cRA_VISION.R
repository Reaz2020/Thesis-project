library(Seurat)
library(Matrix)
library(VISION)

set.seed(123)
start_time <- Sys.time()

obj <- readRDS("cRA_full/data/cRA_all_324genes.rds")
modules <- readRDS("cRA_full/data/cRA_modules_final.rds")

expr <- LayerData(obj, assay = "RNA", layer = "data")
expr <- as(expr, "dgCMatrix")

cat("\n===== cRA VISION SCORING =====\n")

cat("Cells:", ncol(expr), "\n")
cat("Genes:", nrow(expr), "\n")
cat("Modules:", length(modules), "\n")
cat("VISION version:",
    as.character(packageVersion("VISION")), "\n")

stopifnot(
  ncol(expr) == 96857,
  nrow(expr) == 324,
  length(modules) == 62,
  all(unlist(modules) %in% rownames(expr)),
  all(lengths(modules) >= 3)
)

rm(obj)
gc()

# Create VISION signatures

signatures <- lapply(names(modules), function(nm) {

  genes <- modules[[nm]]

  VISION::createGeneSignature(
    name = nm,
    sigData = setNames(rep(1, length(genes)), genes)
  )
})

names(signatures) <- names(modules)

cat("Signatures created:", length(signatures), "\n")

# Initialize VISION

vis <- VISION::Vision(
  data = expr,
  signatures = signatures,
  min_signature_genes = 3,
  sig_gene_threshold = 0,
  sig_norm_method = "znorm_columns",
  pool = FALSE
)

stopifnot(length(vis@sigData) == 62)
stopifnot(setequal(names(vis@sigData), names(modules)))

for (nm in names(modules)) {
  stopifnot(setequal(
    names(vis@sigData[[nm]]@sigDict),
    modules[[nm]]
  ))
}

cat("Signature retention validation: PASS\n")
cat("Signature gene validation: PASS\n")

# Calculate signature scores

cat("\nStarting VISION scoring...\n")

score_start <- Sys.time()

vis <- VISION:::calcSignatureScores(
  vis,
  sig_norm_method = "znorm_columns",
  sig_gene_importance = TRUE
)

scores <- as.matrix(VISION::getSignatureScores(vis))

score_runtime <- as.numeric(
  difftime(Sys.time(), score_start, units = "secs")
)

# Validate score matrix

stopifnot(
  setequal(rownames(scores), colnames(expr)),
  setequal(colnames(scores), names(modules))
)

scores <- scores[colnames(expr), names(modules), drop = FALSE]

missing <- sum(is.na(scores))
infinite <- sum(is.infinite(scores))
constant <- sum(apply(scores, 2, sd) == 0)

stopifnot(
  nrow(scores) == 96857,
  ncol(scores) == 62,
  missing == 0,
  infinite == 0,
  constant == 0
)

# Save results

dir.create(
  "cRA_full/results/module_scores",
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  scores,
  "cRA_full/results/module_scores/cRA_VISION_scores.rds"
)

# Final summary

cat("\n===== FINAL SUMMARY =====\n")

cat("Cells:", nrow(scores), "\n")
cat("Modules:", ncol(scores), "\n")
cat("Total scores:", length(scores), "\n")
cat("Missing scores:", missing, "\n")
cat("Infinite scores:", infinite, "\n")
cat("Constant modules:", constant, "\n")
cat("Minimum score:", min(scores), "\n")
cat("Maximum score:", max(scores), "\n")
cat("Scoring runtime:", score_runtime, "seconds\n")

cat("Total runtime:",
    as.numeric(difftime(
      Sys.time(), start_time, units = "secs"
    )), "seconds\n")

cat("\nVISION SCORING COMPLETED\n")