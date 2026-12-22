# ============================================================
# Script 02: ICI_cRA expression preparation
# Validate SCT expression and prepare gene modules
# No new normalization or module scoring
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

start <- Sys.time()

input_file <-
  "data/ICI_cRA_joint_small_for_module_pipeline.RData"

module_file <-
  "PBMCpedia/data/PBMCpedia_original_62_modules.rds"

rdir <- "ICI_cRA/results/expression_preparation"
ddir <- "ICI_cRA/data"

dir.create(rdir, recursive = TRUE, showWarnings = FALSE)
dir.create(ddir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 1. Load dataset
# ============================================================

env <- new.env()

load(input_file, envir = env)

obj <- env$obj_small

stopifnot(
  inherits(obj, "Seurat"),
  ncol(obj) == 7788,
  "SCT" %in% Assays(obj)
)

meta <- obj[[]]

cat("\n===== DATASET LOADED =====\n")

cat("Cells:", ncol(obj), "\n")
cat("Features:", nrow(obj), "\n")

# ============================================================
# 2. Extract SCT expression layers
# ============================================================

expr <- LayerData(
  obj,
  assay = "SCT",
  layer = "data"
)

counts <- LayerData(
  obj,
  assay = "SCT",
  layer = "counts"
)

stopifnot(
  identical(dim(expr), dim(counts)),
  identical(rownames(expr), rownames(counts)),
  identical(colnames(expr), colnames(counts)),
  identical(colnames(expr), rownames(meta)),
  !anyDuplicated(rownames(expr)),
  !anyDuplicated(colnames(expr))
)

cat("\n===== EXPRESSION LAYERS =====\n")

cat("Expression dimensions:", dim(expr), "\n")
cat("Counts dimensions:", dim(counts), "\n")

# ============================================================
# 3. Validate expression values
# ============================================================

stopifnot(
  inherits(expr, "dgCMatrix"),
  inherits(counts, "dgCMatrix"),
  all(is.finite(expr@x)),
  all(is.finite(counts@x)),
  all(expr@x >= 0),
  all(counts@x >= 0)
)

expression_summary <- data.frame(
  Layer = c("SCT_counts", "SCT_data"),

  Genes = c(nrow(counts), nrow(expr)),

  Cells = c(ncol(counts), ncol(expr)),

  Minimum = c(min(counts), min(expr)),

  Maximum = c(max(counts), max(expr)),

  Nonzero_entries = c(
    Matrix::nnzero(counts),
    Matrix::nnzero(expr)
  )
)

cat("\n===== EXPRESSION VALIDATION =====\n")

print(expression_summary)

write.csv(
  expression_summary,
  file.path(rdir, "Expression_validation.csv"),
  row.names = FALSE
)

cat("Missing or infinite values: NONE\n")
cat("Negative values: NONE\n")
cat("Expression validation: PASS\n")

# ============================================================
# 4. Check SCT data transformation
# ============================================================

log_counts <- counts

log_counts@x <- log1p(log_counts@x)

max_difference <- max(
  abs(expr - log_counts)
)

log1p_match <- max_difference < 1e-8

cat("\n===== SCT TRANSFORMATION CHECK =====\n")

cat(
  "Maximum difference from log1p(SCT counts):",
  max_difference,
  "\n"
)

cat("Matches log1p(SCT counts):", log1p_match, "\n")

write.csv(
  data.frame(
    Maximum_difference = max_difference,
    Matches_log1p_counts = log1p_match
  ),
  file.path(rdir, "SCT_transformation_check.csv"),
  row.names = FALSE
)

rm(log_counts)

# Note:
# SCT counts are not assumed to be original raw RNA counts.

# ============================================================
# 5. Check full gene background
# ============================================================

positive_cells <- Matrix::rowSums(expr > 0)

all_detected_genes <- rownames(expr)[
  positive_cells > 0
]

all_zero_genes <- rownames(expr)[
  positive_cells == 0
]

cat("\n===== GENE BACKGROUND =====\n")

cat("Total genes:", nrow(expr), "\n")

cat(
  "Genes with positive expression:",
  length(all_detected_genes),
  "\n"
)

cat(
  "All-zero genes:",
  length(all_zero_genes),
  "\n"
)

cat(
  "Genes retained in initial scoring background:",
  nrow(expr),
  "\n"
)

# ============================================================
# 6. Load original gene modules
# ============================================================

modules <- readRDS(module_file)

stopifnot(
  is.list(modules),
  length(modules) == 62,
  !is.null(names(modules)),
  !anyDuplicated(names(modules))
)

original_genes <- unique(
  unlist(modules, use.names = FALSE)
)

stopifnot(length(original_genes) == 327)

available_genes <- intersect(
  original_genes,
  rownames(expr)
)

detected_genes <- intersect(
  original_genes,
  all_detected_genes
)

missing_genes <- setdiff(
  original_genes,
  rownames(expr)
)

undetected_genes <- setdiff(
  available_genes,
  detected_genes
)

cat("\n===== MODULE GENE VALIDATION =====\n")

cat("Original genes:", length(original_genes), "\n")
cat("Available genes:", length(available_genes), "\n")
cat("Detected genes:", length(detected_genes), "\n")

cat("\nMissing genes:\n")
print(missing_genes)

cat("\nAvailable but undetected genes:\n")
print(undetected_genes)

# ============================================================
# 7. Check detection separately in RA and ICI
# ============================================================

disease <- ifelse(
  grepl("^ICI_", meta$ACPA_group),
  "ICI",
  ifelse(
    grepl("^RA_", meta$ACPA_group),
    "RA",
    NA_character_
  )
)

stopifnot(!anyNA(disease))

ra_cells <- which(disease == "RA")
ici_cells <- which(disease == "ICI")

module_expr <- expr[
  available_genes,
  ,
  drop = FALSE
]

ra_detection <- Matrix::rowSums(
  module_expr[, ra_cells, drop = FALSE] > 0
)

ici_detection <- Matrix::rowSums(
  module_expr[, ici_cells, drop = FALSE] > 0
)

gene_detection <- data.frame(
  Gene = original_genes,

  Available =
    original_genes %in% available_genes,

  Detected =
    original_genes %in% detected_genes,

  RA_positive_cells =
    as.numeric(ra_detection[original_genes]),

  ICI_positive_cells =
    as.numeric(ici_detection[original_genes])
)

gene_detection$RA_detection_percentage <-
  100 * gene_detection$RA_positive_cells /
  length(ra_cells)

gene_detection$ICI_detection_percentage <-
  100 * gene_detection$ICI_positive_cells /
  length(ici_cells)

write.csv(
  gene_detection,
  file.path(rdir, "Gene_detection_by_disease.csv"),
  row.names = FALSE
)

cat("\n===== DETECTION BY DISEASE =====\n")

cat("RA cells:", length(ra_cells), "\n")
cat("ICI cells:", length(ici_cells), "\n")

cat(
  "Module genes detected in RA:",
  sum(ra_detection > 0),
  "\n"
)

cat(
  "Module genes detected in ICI:",
  sum(ici_detection > 0),
  "\n"
)

cat(
  "Module genes detected in both:",
  sum(ra_detection > 0 & ici_detection > 0),
  "\n"
)

# ============================================================
# 8. Prepare available and detected modules
# ============================================================

modules_available <- lapply(
  modules,
  function(genes) {
    intersect(unique(genes), available_genes)
  }
)

modules_detected <- lapply(
  modules,
  function(genes) {
    intersect(unique(genes), detected_genes)
  }
)

stopifnot(
  identical(names(modules), names(modules_available)),
  identical(names(modules), names(modules_detected))
)

# ============================================================
# 9. Final module coverage
# ============================================================

coverage <- data.frame(
  Module = names(modules),

  Original_genes = lengths(modules),

  Available_genes = lengths(modules_available),

  Detected_genes = lengths(modules_detected),

  Missing_genes = sapply(
    modules,
    function(g) {
      paste(
        setdiff(g, available_genes),
        collapse = "; "
      )
    }
  ),

  Undetected_genes = sapply(
    modules,
    function(g) {
      paste(
        intersect(g, undetected_genes),
        collapse = "; "
      )
    }
  ),

  row.names = NULL
)

coverage$Detected_coverage_percentage <-
  100 * coverage$Detected_genes /
  coverage$Original_genes

write.csv(
  coverage,
  file.path(rdir, "Final_module_coverage.csv"),
  row.names = FALSE
)

cat("\n===== FINAL MODULE COVERAGE =====\n")

cat(
  "Fully detected modules:",
  sum(
    coverage$Detected_genes ==
      coverage$Original_genes
  ),
  "\n"
)

cat(
  "Partially detected modules:",
  sum(
    coverage$Detected_genes > 0 &
      coverage$Detected_genes <
      coverage$Original_genes
  ),
  "\n"
)

cat(
  "Empty modules:",
  sum(coverage$Detected_genes == 0),
  "\n"
)

cat(
  "Minimum detected module size:",
  min(coverage$Detected_genes),
  "\n"
)

cat("\nModules with incomplete detection:\n")

print(
  coverage[
    coverage$Detected_coverage_percentage < 100,
  ],
  row.names = FALSE
)

# ============================================================
# 10. Check minimum module size
# ============================================================

# VISION previously used a minimum of three genes.

small_modules <- coverage[
  coverage$Detected_genes < 3,
]

cat("\n===== MINIMUM MODULE SIZE CHECK =====\n")

cat(
  "Modules with fewer than three detected genes:",
  nrow(small_modules),
  "\n"
)

if (nrow(small_modules) > 0) {

  print(small_modules)

  warning(
    "Some modules require review before scoring."
  )

} else {

  cat("Minimum module size check: PASS\n")

}

# ============================================================
# 11. Save prepared gene modules
# ============================================================

saveRDS(
  modules_available,
  file.path(
    ddir,
    "ICI_cRA_modules_available.rds"
  )
)

saveRDS(
  modules_detected,
  file.path(
    ddir,
    "ICI_cRA_modules_detected.rds"
  )
)

# Keep the original dataset unchanged.
# No need to duplicate the large expression matrix.

scoring_input <- list(
  Source_file = input_file,
  Object_name = "obj_small",
  Assay = "SCT",
  Layer = "data",
  Cells = ncol(expr),
  Features = nrow(expr),
  Gene_background = rownames(expr),
  Modules = modules_detected,
  Methods = c(
    "VISION",
    "AddModuleScore",
    "singscore",
    "GSVA"
  ),
  Log1p_counts_match = log1p_match,
  Minimum_module_size = min(
    lengths(modules_detected)
  )
)

saveRDS(
  scoring_input,
  file.path(
    ddir,
    "ICI_cRA_scoring_input.rds"
  )
)

# ============================================================
# 12. Methodological documentation
# ============================================================

writeLines(
  c(
    "Existing SCT data layer is the proposed scoring input.",
    "All methods start from the same joint expression matrix.",
    "Original raw RNA counts are not available in this object.",
    "SCT counts are not assumed to represent raw RNA counts.",
    "Positive SCT expression is used to assess gene detection.",
    "Non-detection does not establish biological absence.",
    "Original 62-module definitions are retained separately.",
    "Detected genes define the proposed scoring modules.",
    "Same module definitions are used for both diseases.",
    "The full initial gene background is retained.",
    "Method-specific internal filtering must be documented.",
    "No new normalization or integration was performed.",
    "No module scores have been calculated.",
    "Cross-sample SCT comparability requires confirmation.",
    "Disease comparisons require confirmed sample metadata."
  ),
  file.path(rdir, "methodological_notes.txt")
)

capture.output(
  sessionInfo(),
  file = file.path(rdir, "sessionInfo.txt")
)

# ============================================================
# 13. Final summary
# ============================================================

cat("\n===== FINAL EXPRESSION SUMMARY =====\n")

cat("Cells:", ncol(expr), "\n")
cat("Initial gene background:", nrow(expr), "\n")
cat("Original modules:", length(modules), "\n")
cat("Original module genes:", length(original_genes), "\n")
cat("Available module genes:", length(available_genes), "\n")
cat("Detected module genes:", length(detected_genes), "\n")
cat("Prepared modules:", length(modules_detected), "\n")
cat("Empty modules:", sum(lengths(modules_detected) == 0), "\n")
cat("Selected methods: 4\n")

cat("\nExpression preparation completed.\n")

cat("Results directory:", rdir, "\n")
cat("Prepared modules directory:", ddir, "\n")

cat(
  "Runtime:",
  as.numeric(
    difftime(Sys.time(), start, units = "secs")
  ),
  "seconds\n"
)

cat("\nICI_cRA EXPRESSION PREPARATION COMPLETED\n")