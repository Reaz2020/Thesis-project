# ============================================================
# Script 03: ICI_cRA VISION module scoring
# 7,788 cells x 61 gene modules
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(VISION)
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

rm(obj, env)
invisible(gc())

cat("\n===== ICI_cRA VISION SCORING =====\n")

cat("Cells:", ncol(expr), "\n")
cat("Gene features:", nrow(expr), "\n")
cat("Modules:", length(modules), "\n")
cat("VISION version:",
    as.character(packageVersion("VISION")), "\n")
cat("Random seed: 123\n")

# ============================================================
# 3. Create VISION signatures
# ============================================================

signatures <- lapply(
  names(modules),

  function(mod) {

    genes <- modules[[mod]]

    weights <- setNames(
      rep(1, length(genes)),
      genes
    )

    VISION::createGeneSignature(
      name = mod,
      sigData = weights
    )
  }
)

names(signatures) <- names(modules)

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
  signatures = signatures,
  pool = FALSE,
  min_signature_genes = 3,
  sig_gene_threshold = 0,
  sig_norm_method = "znorm_columns"
)

# ============================================================
# 5. Validate retained signatures
# ============================================================

stopifnot(
  length(vis@sigData) == 61,
  setequal(names(vis@sigData), names(modules)),
  identical(colnames(vis@exprData), cell_ids)
)

for (mod in names(modules)) {

  retained_genes <- names(
    vis@sigData[[mod]]@sigDict
  )

  stopifnot(
    setequal(retained_genes, modules[[mod]])
  )
}

cat("Signature retention validation: PASS\n")
cat("Signature gene validation: PASS\n")

cat(
  "Effective normalization:",
  vis@params$signatures$sigNormMethod,
  "\n"
)

# ============================================================
# 6. Calculate module scores
# ============================================================

cat("\nStarting VISION scoring...\n")

scoring_start <- Sys.time()

vis <- VISION::calcSignatureScores(
  vis,
  sig_norm_method = NULL,
  sig_gene_importance = TRUE
)

scoring_runtime <- as.numeric(
  difftime(
    Sys.time(),
    scoring_start,
    units = "secs"
  )
)

scores <- as.matrix(
  VISION::getSignatureScores(vis)
)

cat(
  "Raw score dimensions:",
  dim(scores),
  "\n"
)

# ============================================================
# 7. Validate and align scores
# ============================================================

stopifnot(
  nrow(scores) == 7788,
  ncol(scores) == 61,
  !anyDuplicated(rownames(scores)),
  !anyDuplicated(colnames(scores)),
  setequal(rownames(scores), cell_ids),
  setequal(colnames(scores), names(modules))
)

scores <- scores[
  cell_ids,
  names(modules),
  drop = FALSE
]

stopifnot(all(is.finite(scores)))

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
    "ICI_cRA_VISION_quality_report.csv"
  ),
  row.names = FALSE
)

stopifnot(constant_modules == 0)

cat("Score quality validation: PASS\n")

# ============================================================
# 8. Save module scores
# ============================================================

colnames(scores) <- paste0(
  "VISION__",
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
    "ICI_cRA_VISION_scores.rds"
  )
)

write.csv(
  output,
  file.path(
    rdir,
    "ICI_cRA_VISION_scores.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 9. Save parameters
# ============================================================

parameters <- data.frame(
  Method = "VISION",
  Version = as.character(packageVersion("VISION")),
  Assay = input$Assay,
  Layer = input$Layer,
  Cells = nrow(scores),
  Gene_background = nrow(expr),
  Modules = ncol(scores),
  Seed = 123,
  Minimum_signature_genes = 3,
  Signature_gene_threshold = 0,
  Normalization = vis@params$signatures$sigNormMethod,
  Pooling = FALSE,
  Signature_gene_importance = TRUE,
  Scoring_runtime_seconds = scoring_runtime
)

write.csv(
  parameters,
  file.path(
    rdir,
    "ICI_cRA_VISION_parameters.csv"
  ),
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = file.path(
    rdir,
    "ICI_cRA_VISION_sessionInfo.txt"
  )
)

# ============================================================
# 10. Final summary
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

cat("\nVISION SCORING COMPLETED\n")