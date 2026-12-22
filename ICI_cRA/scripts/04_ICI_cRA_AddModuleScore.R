# ============================================================
# Script 04: ICI_cRA AddModuleScore
# 7,788 cells x 61 gene modules
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

start <- Sys.time()

set.seed(123)

rdir <- "ICI_cRA/results"

# ============================================================
# 1. Load finalized scoring input
# ============================================================

input <- readRDS(
  "ICI_cRA/data/ICI_cRA_final_scoring_input.rds"
)

modules <- input$Modules

stopifnot(
  length(modules) == 61,
  all(lengths(modules) >= 3),
  !"Th2_module" %in% names(modules)
)

# ============================================================
# 2. Load joint dataset
# ============================================================

env <- new.env()

load(input$Source_file, envir = env)

obj <- get(input$Object_name, envir = env)

DefaultAssay(obj) <- input$Assay

expr <- LayerData(
  obj,
  assay = input$Assay,
  layer = input$Layer
)

stopifnot(
  nrow(expr) == 14559,
  ncol(expr) == 7788,
  identical(rownames(expr), input$Gene_background),
  !anyDuplicated(colnames(expr)),
  all(is.finite(expr@x)),
  all(expr@x >= 0),
  all(unlist(modules) %in% rownames(expr))
)

cell_ids <- colnames(expr)

cat("\n===== ICI_cRA ADDMODULESCORE =====\n")

cat("Cells:", ncol(expr), "\n")
cat("Gene features:", nrow(expr), "\n")
cat("Modules:", length(modules), "\n")

cat(
  "Seurat version:",
  as.character(packageVersion("Seurat")),
  "\n"
)

cat("Random seed: 123\n")

# ============================================================
# 3. Scoring parameters
# ============================================================

nbin_value <- 24
ctrl_value <- 100

gene_pool <- rownames(expr)

prefix <- "ICIcRA_AMS_"

score_columns <- paste0(
  prefix,
  seq_along(modules)
)

stopifnot(
  !any(score_columns %in% colnames(obj[[]]))
)

cat("Expression bins:", nbin_value, "\n")
cat("Control genes per gene:", ctrl_value, "\n")
cat("Gene pool:", length(gene_pool), "\n")

# ============================================================
# 4. Calculate module scores
# ============================================================

cat("\nStarting AddModuleScore...\n")

scoring_start <- Sys.time()

obj <- AddModuleScore(
  object = obj,
  features = modules,
  pool = gene_pool,
  nbin = nbin_value,
  ctrl = ctrl_value,
  assay = input$Assay,
  name = prefix,
  seed = 123,
  search = FALSE,
  slot = input$Layer
)

scoring_runtime <- as.numeric(
  difftime(
    Sys.time(),
    scoring_start,
    units = "secs"
  )
)

# ============================================================
# 5. Extract scores
# ============================================================

meta <- obj[[]]

stopifnot(
  all(score_columns %in% colnames(meta)),
  setequal(rownames(meta), cell_ids)
)

scores <- as.matrix(
  meta[
    cell_ids,
    score_columns,
    drop = FALSE
  ]
)

colnames(scores) <- names(modules)

cat(
  "Raw score dimensions:",
  dim(scores),
  "\n"
)

# ============================================================
# 6. Validate scores
# ============================================================

stopifnot(
  nrow(scores) == 7788,
  ncol(scores) == 61,
  identical(rownames(scores), cell_ids),
  identical(colnames(scores), names(modules)),
  all(is.finite(scores))
)

module_sd <- apply(scores, 2, sd)

constant_modules <- sum(module_sd == 0)

quality <- data.frame(
  Module = colnames(scores),
  Genes = lengths(modules),
  Minimum = apply(scores, 2, min),
  Maximum = apply(scores, 2, max),
  Mean = colMeans(scores),
  SD = module_sd,
  Missing = colSums(is.na(scores)),
  Infinite = colSums(is.infinite(scores))
)

write.csv(
  quality,
  file.path(
    rdir,
    "ICI_cRA_AddModuleScore_quality_report.csv"
  ),
  row.names = FALSE
)

stopifnot(constant_modules == 0)

cat("Score quality validation: PASS\n")

# ============================================================
# 7. Save scores
# ============================================================

colnames(scores) <- paste0(
  "AddModuleScore__",
  colnames(scores)
)

output <- data.frame(
  cell_id = cell_ids,
  scores,
  check.names = FALSE,
  row.names = NULL
)

saveRDS(
  output,
  file.path(
    rdir,
    "ICI_cRA_AddModuleScore_scores.rds"
  )
)

write.csv(
  output,
  file.path(
    rdir,
    "ICI_cRA_AddModuleScore_scores.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 8. Save parameters
# ============================================================

parameters <- data.frame(
  Method = "AddModuleScore",
  Version = as.character(packageVersion("Seurat")),
  Assay = input$Assay,
  Layer = input$Layer,
  Cells = nrow(scores),
  Gene_background = length(gene_pool),
  Modules = ncol(scores),
  Seed = 123,
  Expression_bins = nbin_value,
  Control_genes = ctrl_value,
  Scoring_runtime_seconds = scoring_runtime
)

write.csv(
  parameters,
  file.path(
    rdir,
    "ICI_cRA_AddModuleScore_parameters.csv"
  ),
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = file.path(
    rdir,
    "ICI_cRA_AddModuleScore_sessionInfo.txt"
  )
)

# ============================================================
# 9. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat("Cells:", nrow(scores), "\n")
cat("Modules:", ncol(scores), "\n")
cat("Total scores:", length(scores), "\n")
cat("Missing scores:", sum(is.na(scores)), "\n")
cat("Infinite scores:", sum(is.infinite(scores)), "\n")
cat("Constant modules:", constant_modules, "\n")
cat("Minimum score:", min(scores), "\n")
cat("Maximum score:", max(scores), "\n")

cat(
  "Scoring runtime:",
  scoring_runtime,
  "seconds\n"
)

cat(
  "Total runtime:",
  as.numeric(
    difftime(Sys.time(), start, units = "secs")
  ),
  "seconds\n"
)

cat("\nADDMODULESCORE SCORING COMPLETED\n")