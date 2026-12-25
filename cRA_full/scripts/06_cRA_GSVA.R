library(Seurat)
library(Matrix)
library(GSVA)
library(BiocParallel)

set.seed(123)
start_time <- Sys.time()

# Load dataset and modules

obj <- readRDS("cRA_full/data/cRA_all_324genes.rds")

modules <- readRDS(
  "cRA_full/data/cRA_modules_final.rds"
)

expr <- LayerData(
  obj,
  assay = "RNA",
  layer = "data"
)

expr <- as(expr, "dgCMatrix")

cat("\n===== cRA GSVA SCORING =====\n")

cat("Cells:", ncol(expr), "\n")
cat("Genes:", nrow(expr), "\n")
cat("Modules:", length(modules), "\n")

cat("GSVA version:",
    as.character(packageVersion("GSVA")), "\n")

# Validate input

stopifnot(
  ncol(expr) == 96857,
  nrow(expr) == 324,
  length(modules) == 62,
  all(unlist(modules) %in% rownames(expr)),
  all(lengths(modules) >= 3)
)

cat("Input validation: PASS\n")

rm(obj)
gc()

# GSVA parameters following WuImmune

param <- GSVA::gsvaParam(
  exprData = expr,
  geneSets = modules,
  minSize = 1,
  maxSize = Inf,
  kcdf = "Gaussian",
  tau = 1,
  maxDiff = TRUE,
  absRanking = FALSE,
  sparse = TRUE,
  filterRows = TRUE
)

cat("\n===== GSVA PARAMETERS =====\n")

print(param)

# Run GSVA on all cells together

cat("\nStarting full GSVA scoring...\n")

score_start <- Sys.time()

raw_scores <- GSVA::gsva(
  param,
  verbose = TRUE,
  BPPARAM = BiocParallel::SerialParam()
)

score_runtime <- as.numeric(
  difftime(Sys.time(), score_start, units = "secs")
)

cat("\nGSVA scoring finished.\n")

cat("Raw score dimensions:",
    dim(raw_scores), "\n")

# Record effective gene sets if available

effective_sets <- attr(raw_scores, "geneSets")

if (is.list(effective_sets) &&
    !is.null(names(effective_sets))) {

  coverage <- data.frame(
    Module = names(modules),
    Input_genes = lengths(modules),
    Effective_genes = lengths(
      effective_sets[names(modules)]
    )
  )

  print(coverage, row.names = FALSE)

  write.csv(
    coverage,
    "cRA_full/results/GSVA_effective_gene_coverage.csv",
    row.names = FALSE
  )
}

# Convert modules x cells to cells x modules

scores <- t(as.matrix(raw_scores))

stopifnot(
  setequal(rownames(scores), colnames(expr)),
  setequal(colnames(scores), names(modules))
)

scores <- scores[
  colnames(expr),
  names(modules),
  drop = FALSE
]

# Validate score matrix

missing <- sum(is.na(scores))
infinite <- sum(is.infinite(scores))
constant <- sum(apply(scores, 2, sd) == 0)

stopifnot(
  nrow(scores) == 96857,
  ncol(scores) == 62,
  identical(rownames(scores), colnames(expr)),
  identical(colnames(scores), names(modules)),
  missing == 0,
  infinite == 0,
  constant == 0
)

cat("Score quality validation: PASS\n")

# Save results

dir.create(
  "cRA_full/results/module_scores",
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  scores,
  "cRA_full/results/module_scores/cRA_GSVA_scores.rds"
)

# Save scoring parameters

parameters <- data.frame(
  Method = "GSVA",
  Assay = "RNA",
  Layer = "data",
  Cells = nrow(scores),
  Modules = ncol(scores),
  Background_genes = nrow(expr),
  kcdf = "Gaussian",
  minSize = 1,
  maxSize = Inf,
  tau = 1,
  maxDiff = TRUE,
  absRanking = FALSE,
  sparse = TRUE,
  filterRows = TRUE,
  Seed = 123,
  Scoring_runtime_seconds = score_runtime,
  GSVA_version = as.character(
    packageVersion("GSVA")
  )
)

write.csv(
  parameters,
  "cRA_full/results/module_scores/cRA_GSVA_parameters.csv",
  row.names = FALSE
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

cat("Scoring runtime:",
    score_runtime, "seconds\n")

cat("Total runtime:",
    as.numeric(
      difftime(Sys.time(), start_time, units = "secs")
    ), "seconds\n")

cat("\nGSVA SCORING COMPLETED\n")