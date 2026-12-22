# ============================================================
# Script 06: ICI_cRA GSVA module scoring
# 7,788 cells x 61 gene modules
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(GSVA)
  library(BiocParallel)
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
  !anyDuplicated(rownames(expr)),
  !anyDuplicated(colnames(expr)),
  inherits(expr, "dgCMatrix"),
  all(is.finite(expr@x)),
  all(expr@x >= 0),
  all(unlist(modules) %in% rownames(expr))
)

cell_ids <- colnames(expr)

rm(obj, env)
invisible(gc())

cat("\n===== ICI_cRA GSVA SCORING =====\n")

cat("Cells:", ncol(expr), "\n")
cat("Gene features:", nrow(expr), "\n")
cat("Modules:", length(modules), "\n")

cat(
  "GSVA version:",
  as.character(packageVersion("GSVA")),
  "\n"
)

# ============================================================
# 3. Create GSVA parameters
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

# Preserve ECDF normalization if a newer GSVA
# version provides the rowNorm parameter.

if ("rowNorm" %in% names(formals(GSVA::gsvaParam))) {
  param_args$rowNorm <- "ecdf"
}

gsva_param <- do.call(
  GSVA::gsvaParam,
  param_args
)

cat("\n===== GSVA PARAMETERS =====\n")

print(gsva_param)

capture.output(
  print(gsva_param),
  file = file.path(
    rdir,
    "ICI_cRA_GSVA_parameter_details.txt"
  )
)

# ============================================================
# 4. Calculate GSVA scores
# ============================================================

cat("\nStarting full GSVA scoring...\n")

scoring_start <- Sys.time()

gsva_result <- GSVA::gsva(
  gsva_param,
  verbose = TRUE,
  BPPARAM = BiocParallel::SerialParam()
)

scoring_runtime <- as.numeric(
  difftime(
    Sys.time(),
    scoring_start,
    units = "secs"
  )
)

cat("\nGSVA scoring completed.\n")

cat(
  "Raw score dimensions:",
  dim(gsva_result),
  "\n"
)

# ============================================================
# 5. Check genes retained by GSVA
# ============================================================

effective_modules <- GSVA::geneSets(gsva_result)

stopifnot(
  setequal(
    names(effective_modules),
    names(modules)
  )
)

effective_modules <- effective_modules[
  names(modules)
]

stopifnot(
  all(
    vapply(
      names(modules),
      function(m) {
        all(effective_modules[[m]] %in% modules[[m]])
      },
      logical(1)
    )
  )
)

gene_retention <- data.frame(
  Module = names(modules),

  Input_genes = lengths(modules),

  Retained_genes = lengths(effective_modules),

  Removed_genes = sapply(
    names(modules),
    function(mod) {

      paste(
        setdiff(
          modules[[mod]],
          effective_modules[[mod]]
        ),
        collapse = "; "
      )
    }
  ),

  row.names = NULL
)

write.csv(
  gene_retention,
  file.path(
    rdir,
    "ICI_cRA_GSVA_gene_retention.csv"
  ),
  row.names = FALSE
)

saveRDS(
  effective_modules,
  file.path(
    rdir,
    "ICI_cRA_GSVA_effective_modules.rds"
  )
)

cat("\n===== GSVA GENE RETENTION =====\n")

cat(
  "Input modules:",
  length(modules),
  "\n"
)

cat(
  "Retained modules:",
  length(effective_modules),
  "\n"
)

cat(
  "Modules with internally removed genes:",
  sum(
    gene_retention$Retained_genes <
    gene_retention$Input_genes
  ),
  "\n"
)

cat(
  "Minimum retained module size:",
  min(lengths(effective_modules)),
  "\n"
)

reduced_modules <- gene_retention[
  gene_retention$Retained_genes <
    gene_retention$Input_genes,
]

if (nrow(reduced_modules) > 0) {

  print(reduced_modules)

} else {

  cat("All module genes retained.\n")
}

if (any(lengths(effective_modules) < 3)) {

  warning(
    "Some effective GSVA modules contain fewer ",
    "than three genes after internal filtering. ",
    "Review before final comparative evaluation."
  )
}

# ============================================================
# 6. Align module scores
# ============================================================

# GSVA returns modules x cells.
# Convert to cells x modules.

scores <- t(as.matrix(gsva_result))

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

stopifnot(
  identical(rownames(scores), cell_ids),
  identical(colnames(scores), names(modules)),
  all(is.finite(scores))
)

# ============================================================
# 7. Validate score quality
# ============================================================

module_sd <- apply(scores, 2, sd)

constant_modules <- sum(module_sd == 0)

quality <- data.frame(
  Module = colnames(scores),

  Input_genes = lengths(modules),

  Effective_genes = lengths(effective_modules),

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
    "ICI_cRA_GSVA_quality_report.csv"
  ),
  row.names = FALSE
)

stopifnot(constant_modules == 0)

cat("\nScore quality validation: PASS\n")

# ============================================================
# 8. Save module scores
# ============================================================

colnames(scores) <- paste0(
  "GSVA__",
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
    "ICI_cRA_GSVA_scores.rds"
  )
)

write.csv(
  output,
  file.path(
    rdir,
    "ICI_cRA_GSVA_scores.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 9. Save parameters
# ============================================================

parameters <- data.frame(
  Method = "GSVA",

  Version = as.character(packageVersion("GSVA")),

  Assay = input$Assay,

  Layer = input$Layer,

  Cells = nrow(scores),

  Initial_gene_background = nrow(expr),

  Modules = ncol(scores),

  Seed = 123,

  Kernel = "Gaussian",

  Row_normalization = "ECDF",

  Minimum_gene_set_size = 1,

  Maximum_gene_set_size = Inf,

  Tau = 1,

  MaxDiff = TRUE,

  AbsRanking = FALSE,

  Sparse = TRUE,

  FilterRows = TRUE,

  CPU_cores = 1,

  Scoring_runtime_seconds = scoring_runtime
)

write.csv(
  parameters,
  file.path(
    rdir,
    "ICI_cRA_GSVA_parameters.csv"
  ),
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = file.path(
    rdir,
    "ICI_cRA_GSVA_sessionInfo.txt"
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

cat("\nGSVA SCORING COMPLETED\n")