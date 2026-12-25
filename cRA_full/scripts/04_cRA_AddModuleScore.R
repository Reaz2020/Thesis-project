library(Seurat)
library(Matrix)

set.seed(123)
start_time <- Sys.time()

# Load dataset and modules

obj <- readRDS("cRA_full/data/cRA_all_324genes.rds")

modules <- readRDS(
  "cRA_full/data/cRA_modules_final.rds"
)

DefaultAssay(obj) <- "RNA"

expr <- LayerData(
  obj,
  assay = "RNA",
  layer = "data"
)

cat("\n===== cRA AddModuleScore SCORING =====\n")

cat("Cells:", ncol(expr), "\n")
cat("Genes:", nrow(expr), "\n")
cat("Modules:", length(modules), "\n")

cat("Seurat version:",
    as.character(packageVersion("Seurat")), "\n")

# Validate input

stopifnot(
  ncol(expr) == 96857,
  nrow(expr) == 324,
  length(modules) == 62,
  all(unlist(modules) %in% rownames(expr)),
  all(lengths(modules) >= 3)
)

cat("Input validation: PASS\n")

# Scoring parameters

nbin_value <- 24
ctrl_value <- 10
seed_value <- 123
gene_pool <- rownames(expr)

cat("\n===== SCORING PARAMETERS =====\n")

cat("Assay: RNA\n")
cat("Layer: data\n")
cat("Background genes:", length(gene_pool), "\n")
cat("Expression bins:", nbin_value, "\n")
cat("Control genes per target:", ctrl_value, "\n")
cat("Random seed:", seed_value, "\n")

# Run AddModuleScore

cat("\nStarting AddModuleScore scoring...\n")

score_start <- Sys.time()

obj <- AddModuleScore(
  object = obj,
  features = modules,
  pool = gene_pool,
  nbin = nbin_value,
  ctrl = ctrl_value,
  assay = "RNA",
  slot = "data",
  name = "cRA_AMS_",
  seed = seed_value,
  search = FALSE
)

score_runtime <- as.numeric(
  difftime(Sys.time(), score_start, units = "secs")
)

# Extract module scores

score_columns <- paste0(
  "cRA_AMS_",
  seq_along(modules)
)

stopifnot(
  all(score_columns %in% colnames(obj@meta.data))
)

scores <- as.matrix(
  obj@meta.data[, score_columns, drop = FALSE]
)

colnames(scores) <- names(modules)

scores <- scores[
  colnames(expr),
  names(modules),
  drop = FALSE
]

# Validate scores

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
  "cRA_full/results/module_scores/cRA_AddModuleScore_scores.rds"
)

# Save scoring parameters

parameters <- data.frame(
  Method = "AddModuleScore",
  Assay = "RNA",
  Layer = "data",
  Cells = nrow(scores),
  Modules = ncol(scores),
  Background_genes = length(gene_pool),
  nbin = nbin_value,
  ctrl = ctrl_value,
  Seed = seed_value,
  Scoring_runtime_seconds = score_runtime,
  Seurat_version = as.character(packageVersion("Seurat"))
)

write.csv(
  parameters,
  "cRA_full/results/module_scores/cRA_AddModuleScore_parameters.csv",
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

cat("\nADDMODULESCORE SCORING COMPLETED\n")