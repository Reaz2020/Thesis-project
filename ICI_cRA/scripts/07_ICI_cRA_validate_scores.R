# ============================================================
# Script 07: Validate all four ICI_cRA scoring methods
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
})

start <- Sys.time()

rdir <- "ICI_cRA/results"

outdir <- file.path(
  rdir,
  "score_validation"
)

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ============================================================
# 1. Load finalized scoring input
# ============================================================

input <- readRDS(
  "ICI_cRA/data/ICI_cRA_final_scoring_input.rds"
)

modules <- input$Modules

module_names <- names(modules)

methods <- c(
  "VISION",
  "AddModuleScore",
  "singscore",
  "GSVA"
)

stopifnot(
  length(modules) == 61,
  !anyDuplicated(module_names),
  all(lengths(modules) >= 3),
  setequal(input$Methods, methods)
)

# ============================================================
# 2. Establish original cell order
# ============================================================

env <- new.env()

load(input$Source_file, envir = env)

obj <- get(input$Object_name, envir = env)

expr <- LayerData(
  obj,
  assay = input$Assay,
  layer = input$Layer
)

cell_ids <- colnames(expr)

stopifnot(
  length(cell_ids) == 7788,
  !anyNA(cell_ids),
  !anyDuplicated(cell_ids),
  identical(rownames(expr), input$Gene_background)
)

rm(obj, env, expr)
invisible(gc())

cat("\n===== COMBINED SCORE VALIDATION =====\n")

cat("Expected cells:", length(cell_ids), "\n")
cat("Expected modules:", length(modules), "\n")
cat("Expected methods:", length(methods), "\n")

# ============================================================
# 3. Initialize storage
# ============================================================

validated_scores <- setNames(
  vector("list", length(methods)),
  methods
)

validation_summary <- list()

module_quality <- list()

# ============================================================
# 4. Validate each scoring method
# ============================================================

for (method in methods) {

  cat("\nValidating:", method, "\n")

  score_file <- file.path(
    rdir,
    paste0(
      "ICI_cRA_",
      method,
      "_scores.rds"
    )
  )

  stopifnot(file.exists(score_file))

  dat <- readRDS(score_file)

  stopifnot(
    "cell_id" %in% colnames(dat),
    nrow(dat) == 7788,
    ncol(dat) == 62,
    !anyNA(dat$cell_id),
    !anyDuplicated(dat$cell_id),
    !anyDuplicated(colnames(dat)),
    setequal(dat$cell_id, cell_ids)
  )

  expected_columns <- paste0(
    method,
    "__",
    module_names
  )

  actual_columns <- setdiff(
    colnames(dat),
    "cell_id"
  )

  stopifnot(
    setequal(
      actual_columns,
      expected_columns
    )
  )

  original_cell_order <- identical(
    dat$cell_id,
    cell_ids
  )

  original_module_order <- identical(
    actual_columns,
    expected_columns
  )

  # Align cells and modules

  row_index <- match(
    cell_ids,
    dat$cell_id
  )

  stopifnot(
    all(
      vapply(
        dat[, expected_columns, drop = FALSE],
        is.numeric,
        logical(1)
      )
    )
  )

  scores <- as.matrix(
    dat[
      row_index,
      expected_columns,
      drop = FALSE
    ]
  )

  rownames(scores) <- cell_ids

  colnames(scores) <- module_names

  # Validate score quality

  stopifnot(
    nrow(scores) == 7788,
    ncol(scores) == 61,
    identical(rownames(scores), cell_ids),
    identical(colnames(scores), module_names)
  )

  missing_scores <- sum(is.na(scores))

  infinite_scores <- sum(is.infinite(scores))

  stopifnot(
    missing_scores == 0,
    infinite_scores == 0,
    all(is.finite(scores))
  )

  module_sd <- apply(scores, 2, sd)

  constant_modules <- sum(module_sd == 0)

  stopifnot(constant_modules == 0)

  validated_scores[[method]] <- scores

  # Method-level summary

  validation_summary[[method]] <- data.frame(
    Method = method,
    Cells = nrow(scores),
    Modules = ncol(scores),
    Total_scores = length(scores),
    Missing_scores = missing_scores,
    Infinite_scores = infinite_scores,
    Constant_modules = constant_modules,
    Minimum_score = min(scores),
    Maximum_score = max(scores),
    Original_cell_order = original_cell_order,
    Original_module_order = original_module_order,
    Validation = "PASS"
  )

  # Module-level summary

  module_quality[[method]] <- data.frame(
    Method = method,
    Module = module_names,
    Minimum = apply(scores, 2, min),
    Maximum = apply(scores, 2, max),
    Mean = colMeans(scores),
    SD = module_sd
  )

  cat("Cells:", nrow(scores), "\n")
  cat("Modules:", ncol(scores), "\n")
  cat("Total scores:", length(scores), "\n")
  cat("Missing scores:", missing_scores, "\n")
  cat("Infinite scores:", infinite_scores, "\n")
  cat("Constant modules:", constant_modules, "\n")
  cat("Validation: PASS\n")
}

# ============================================================
# 5. Verify identical matrix alignment
# ============================================================

for (method in methods) {

  stopifnot(
    identical(
      rownames(validated_scores[[method]]),
      cell_ids
    ),

    identical(
      colnames(validated_scores[[method]]),
      module_names
    )
  )
}

cat("\nCross-method cell alignment: PASS\n")
cat("Cross-method module alignment: PASS\n")

# ============================================================
# 6. Validate GSVA effective module definitions
# ============================================================

gsva_modules <- readRDS(
  "ICI_cRA/results/ICI_cRA_GSVA_effective_modules.rds"
)

stopifnot(
  setequal(names(gsva_modules), module_names)
)

gsva_modules <- gsva_modules[module_names]

stopifnot(
  all(lengths(gsva_modules) >= 3),

  all(
    vapply(
      module_names,
      function(m) {
        all(gsva_modules[[m]] %in% modules[[m]])
      },
      logical(1)
    )
  )
)

gene_retention <- data.frame(
  Module = module_names,
  Input_genes = lengths(modules),
  GSVA_retained_genes = lengths(gsva_modules),

  GSVA_removed_genes = vapply(
    module_names,
    function(m) {
      paste(
        setdiff(modules[[m]], gsva_modules[[m]]),
        collapse = "; "
      )
    },
    character(1)
  )
)

cat("\n===== GSVA GENE RETENTION =====\n")

print(
  gene_retention[
    gene_retention$Input_genes >
      gene_retention$GSVA_retained_genes,
  ]
)

cat("GSVA effective module validation: PASS\n")

# ============================================================
# 7. Combined validation
# ============================================================

summary_table <- do.call(
  rbind,
  validation_summary
)

module_summary <- do.call(
  rbind,
  module_quality
)

rownames(summary_table) <- NULL
rownames(module_summary) <- NULL

total_scores <- sum(
  summary_table$Total_scores
)

stopifnot(
  total_scores == 1900272,
  nrow(module_summary) == 244,
  all(summary_table$Validation == "PASS")
)

# ============================================================
# 8. Save validated scores
# ============================================================

saveRDS(
  validated_scores,
  file.path(
    outdir,
    "ICI_cRA_validated_4_methods.rds"
  )
)

write.csv(
  summary_table,
  file.path(
    outdir,
    "ICI_cRA_score_validation_summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  module_summary,
  file.path(
    outdir,
    "ICI_cRA_module_quality_summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  gene_retention,
  file.path(
    outdir,
    "ICI_cRA_GSVA_gene_retention_validation.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 9. Methodological documentation
# ============================================================

writeLines(
  c(
    "All four scoring methods validated.",
    "Common input: SCT data layer.",
    "Cells: 7788.",
    "Selected modules: 61.",
    "Th2_module excluded before scoring.",
    "Cell and module orders aligned across methods.",
    "GSVA effective gene membership checked separately.",
    "Method-specific score ranges preserved.",
    "No additional normalization performed.",
    "Numerical validation does not establish biological accuracy.",
    "Disease-level interpretation requires further validation."
  ),
  file.path(
    outdir,
    "methodological_notes.txt"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    outdir,
    "sessionInfo.txt"
  )
)

# ============================================================
# 10. Final summary
# ============================================================

cat("\n===== METHOD VALIDATION SUMMARY =====\n")

print(summary_table)

cat("\n===== FINAL VALIDATION =====\n")

cat("Cells:", length(cell_ids), "\n")
cat("Modules:", length(modules), "\n")
cat("Methods:", length(methods), "\n")
cat("Total scores:", total_scores, "\n")

cat(
  "Missing scores:",
  sum(summary_table$Missing_scores),
  "\n"
)

cat(
  "Infinite scores:",
  sum(summary_table$Infinite_scores),
  "\n"
)

cat(
  "Constant modules:",
  sum(summary_table$Constant_modules),
  "\n"
)

cat("Cell alignment: PASS\n")
cat("Module alignment: PASS\n")
cat("Combined validation: PASS\n")

cat("\nResults directory:", outdir, "\n")

cat(
  "Runtime:",
  as.numeric(
    difftime(Sys.time(), start, units = "secs")
  ),
  "seconds\n"
)

cat("\nALL FOUR SCORING METHODS VALIDATED\n")