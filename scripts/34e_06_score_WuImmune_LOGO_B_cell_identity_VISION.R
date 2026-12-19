
# ============================================================
# Script 34e_06 - CORRECTED VERSION
# VISION leave-one-gene-out scoring
# Module: B_cell_identity
# Dataset: WuImmune
# Branch B: Biological robustness
#
# Original modules: 62
# Original module size: 7
# LOGO module size: 6
# LOGO variants: 7
# Total scoring signatures: 69
#
# VISION compatibility correction:
# sig_gene_importance belongs in calcSignatureScores()
# and not in the Vision() constructor.
#
# Explicit signature filtering in addSignatures().
# All 62 original scores verified.
# Automatic PNG and PDF visualizations.
# Previous scoring results remain unchanged.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(VISION)
  library(ggplot2)
})

start_time <- Sys.time()

set.seed(123)

# ============================================================
# 1. Configuration
# ============================================================

method <- "VISION"

module_name <- "B_cell_identity_module"

prefix <- "WuImmune_LOGO_B_cell_identity_VISION"

expected_genes <- c(
  "CD79A",
  "MS4A1",
  "CD19",
  "CD22",
  "PAX5",
  "IGHM",
  "TNFRSF13C"
)

expected_cells <- 50063
expected_expression_genes <- 29733
expected_original_modules <- 62
expected_original_module_size <- 7
expected_LOGO_module_size <- 6
expected_LOGO_variants <- 7
expected_total_signatures <- 69
expected_relevant_signatures <- 8

seed <- 123
tolerance <- 1e-10

minimum_signature_genes <- 3
signature_gene_threshold <- 0

# Retain the constructor's default normalization.
# NULL in calcSignatureScores() means use the
# normalization already configured in the object.

signature_normalization <- NULL
signature_gene_importance <- TRUE

expression_file <- "data/WuImmune_reclustered.rds"

module_file <- "data/WuImmune_62_modules_available.rds"

original_score_file <- "results/WuImmune_VISION_scores.rds"

output_dir <- "results/LOGO/B_cell_identity"

figure_dir <- file.path(
  "figures",
  "Leave_out_genes",
  "B_cell_identity",
  "VISION"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

result_path <- function(suffix) {

  file.path(
    output_dir,
    paste0(prefix, suffix)
  )
}

package_version <- as.character(
  packageVersion("VISION")
)

cat("\n===== B CELL IDENTITY VISION LOGO =====\n")

cat("Script version: Corrected\n")
cat("Method:", method, "\n")
cat("Module:", module_name, "\n")
cat("VISION version:", package_version, "\n")
cat("Random seed:", seed, "\n")
cat("Start time:", format(start_time), "\n")

# ============================================================
# 2. Check input files
# ============================================================

required_files <- c(
  expression_file,
  module_file,
  original_score_file
)

if (!all(file.exists(required_files))) {

  stop(
    "Missing input files:\n",
    paste(
      required_files[!file.exists(required_files)],
      collapse = "\n"
    )
  )
}

stopifnot(
  all(file.info(required_files)$size > 0)
)

cat("Input files: PASS\n")

# ============================================================
# 3. Check VISION API compatibility
# ============================================================

required_functions <- c(
  "Vision",
  "createGeneSignature",
  "addSignatures",
  "calcSignatureScores",
  "getSignatureScores"
)

vision_exports <- getNamespaceExports(
  "VISION"
)

stopifnot(
  all(required_functions %in% vision_exports)
)

scoring_arguments <- names(
  formals(VISION::calcSignatureScores)
)

addition_arguments <- names(
  formals(VISION::addSignatures)
)

stopifnot(
  all(
    c(
      "sig_norm_method",
      "sig_gene_importance"
    ) %in% scoring_arguments
  ),

  all(
    c(
      "min_signature_genes",
      "sig_gene_threshold"
    ) %in% addition_arguments
  )
)

cat("VISION API compatibility: PASS\n")

# ============================================================
# 4. Load normalized RNA expression
# ============================================================

cat("\nLoading WuImmune dataset...\n")

wu <- readRDS(expression_file)

expr <- GetAssayData(
  object = wu,
  assay = "RNA",
  layer = "data"
)

cell_ids <- colnames(expr)

expression_gene_ids <- rownames(expr)

stopifnot(
  ncol(expr) == expected_cells,

  nrow(expr) == expected_expression_genes,

  !is.null(cell_ids),

  !is.null(expression_gene_ids),

  !anyNA(cell_ids),

  !anyNA(expression_gene_ids),

  !anyDuplicated(cell_ids),

  !anyDuplicated(expression_gene_ids),

  inherits(expr, "sparseMatrix"),

  all(is.finite(expr@x))
)

rm(wu)

gc()

cat("\nExpression input validation: PASS\n")

cat("Cells:", ncol(expr), "\n")

cat("Genes:", nrow(expr), "\n")

# ============================================================
# 5. Load original 62 gene modules
# ============================================================

modules <- readRDS(module_file)

stopifnot(
  is.list(modules),

  length(modules) == expected_original_modules,

  !is.null(names(modules)),

  !anyNA(names(modules)),

  !anyDuplicated(names(modules)),

  module_name %in% names(modules)
)

stopifnot(
  all(
    vapply(
      modules,

      function(x) {

        is.character(x) &&
          length(x) >= minimum_signature_genes &&
          !anyNA(x) &&
          !anyDuplicated(x)
      },

      logical(1)
    )
  ),

  all(
    unlist(
      modules,
      use.names = FALSE
    ) %in% expression_gene_ids
  )
)

original_genes <- modules[[module_name]]

stopifnot(
  length(original_genes) ==
    expected_original_module_size,

  setequal(
    original_genes,
    expected_genes
  ),

  all(
    original_genes %in%
      expression_gene_ids
  )
)

cat("\nOriginal module genes:\n")

print(original_genes)

cat("\nOriginal module validation: PASS\n")

# ============================================================
# 6. Generate seven LOGO variants
# ============================================================

logo_modules <- lapply(
  original_genes,

  function(gene) {

    setdiff(
      original_genes,
      gene
    )
  }
)

names(logo_modules) <- paste0(
  module_name,
  "__LOGO__",
  original_genes
)

stopifnot(
  length(logo_modules) ==
    expected_LOGO_variants,

  all(
    lengths(logo_modules) ==
      expected_LOGO_module_size
  ),

  !anyDuplicated(
    names(logo_modules)
  )
)

for (i in seq_along(original_genes)) {

  removed_gene <- original_genes[i]

  remaining_genes <- logo_modules[[i]]

  stopifnot(
    !removed_gene %in% remaining_genes,

    setequal(
      remaining_genes,

      setdiff(
        original_genes,
        removed_gene
      )
    )
  )
}

# Preserve all original 62 signatures.
# Append the seven LOGO variants.

all_modules <- c(
  modules,
  logo_modules
)

selected_signatures <- c(
  module_name,
  names(logo_modules)
)

stopifnot(
  length(all_modules) ==
    expected_total_signatures,

  length(selected_signatures) ==
    expected_relevant_signatures,

  !anyDuplicated(
    names(all_modules)
  ),

  identical(
    all_modules[seq_along(modules)],
    modules
  )
)

cat("\n===== LOGO MODULES =====\n")

print(logo_modules)

cat("\nInput checks: PASS\n")

cat("Cells:", expected_cells, "\n")

cat("Expression genes:", expected_expression_genes, "\n")

cat("Original modules:", length(modules), "\n")

cat("Selected module:", module_name, "\n")

cat("Original module size:", length(original_genes), "\n")

cat("LOGO variants:", length(logo_modules), "\n")

cat("Total scoring signatures:", length(all_modules), "\n")

# ============================================================
# 7. Load original VISION reference scores
# ============================================================

original_scores <- readRDS(
  original_score_file
)

original_columns <- paste0(
  method,
  "__",
  names(modules)
)

stopifnot(
  is.data.frame(original_scores),

  "cell_id" %in% names(original_scores),

  nrow(original_scores) == expected_cells,

  !anyNA(original_scores$cell_id),

  !anyDuplicated(original_scores$cell_id),

  setequal(
    original_scores$cell_id,
    cell_ids
  ),

  all(
    original_columns %in%
      names(original_scores)
  )
)

original_index <- match(
  cell_ids,
  original_scores$cell_id
)

stopifnot(
  !anyNA(original_index)
)

for (column in original_columns) {

  stopifnot(
    is.numeric(original_scores[[column]]),

    all(
      is.finite(original_scores[[column]])
    )
  )
}

cat("\nOriginal VISION reference input: PASS\n")

# ============================================================
# 8. VISION scoring configuration
# ============================================================

cat("\n===== VISION SCORING CONFIGURATION =====\n")

cat("Expression assay: RNA\n")

cat("Expression layer: data\n")

cat(
  "Minimum signature genes:",
  minimum_signature_genes,
  "\n"
)

cat(
  "Signature gene threshold:",
  signature_gene_threshold,
  "\n"
)

cat("Signature normalization: object default\n")

cat(
  "Signature gene importance:",
  signature_gene_importance,
  "\n"
)

cat("Gene weights: 1\n")

cat("Independent cell batching: FALSE\n")

cat(
  "Total scoring signatures:",
  length(all_modules),
  "\n"
)

cat("Random seed:", seed, "\n")

# ============================================================
# 9. Construct VISION gene signatures
# ============================================================

cat("\nCreating VISION gene signatures...\n")

vision_signatures <- lapply(
  names(all_modules),

  function(current_module) {

    current_genes <- all_modules[[current_module]]

    stopifnot(
      length(current_genes) >=
        minimum_signature_genes,

      all(
        current_genes %in%
          expression_gene_ids
      ),

      !anyDuplicated(current_genes)
    )

    gene_weights <- setNames(
      rep(
        1,
        length(current_genes)
      ),

      current_genes
    )

    VISION::createGeneSignature(
      name = current_module,

      sigData = gene_weights,

      metadata = ""
    )
  }
)

names(vision_signatures) <- names(all_modules)

stopifnot(
  length(vision_signatures) ==
    expected_total_signatures,

  identical(
    names(vision_signatures),
    names(all_modules)
  )
)

cat(
  "VISION signatures created:",
  length(vision_signatures),
  "\n"
)

cat("Signature construction: PASS\n")

# ============================================================
# 10. Construct VISION object - CORRECTED
#
# IMPORTANT:
#
# sig_gene_importance must NOT be supplied
# to the Vision() constructor.
#
# Leave sig_norm_method unspecified when NULL,
# allowing VISION to select its default.
#
# Disable pooling because this analysis requires
# one score per original cell.
# ============================================================

cat("\nCreating VISION object...\n")

set.seed(seed)

vision_arguments <- list(
  data = expr,

  min_signature_genes =
    minimum_signature_genes,

  sig_gene_threshold =
    signature_gene_threshold,

  pool = FALSE
)

if (!is.null(signature_normalization)) {

  vision_arguments$sig_norm_method <-
    signature_normalization
}

vision_object <- do.call(
  VISION::Vision,

  vision_arguments
)

stopifnot(
  methods::is(
    vision_object,
    "Vision"
  ),

  ncol(vision_object@exprData) ==
    expected_cells,

  identical(
    colnames(vision_object@exprData),
    cell_ids
  )
)

effective_normalization <-
  vision_object@params$signatures$sigNormMethod

stopifnot(
  length(effective_normalization) == 1,

  !is.na(effective_normalization)
)

cat("VISION object created.\n")

cat("VISION object validation: PASS\n")

cat(
  "Effective signature normalization:",
  effective_normalization,
  "\n"
)

rm(vision_arguments)

gc()

# ============================================================
# 11. Add original and LOGO signatures - CORRECTED
#
# Explicitly preserve signature filtering parameters.
# ============================================================

cat("\nAdding VISION signatures...\n")

vision_object <- VISION::addSignatures(
  vision_object,

  vision_signatures,

  min_signature_genes =
    minimum_signature_genes,

  sig_gene_threshold =
    signature_gene_threshold
)

retained_signature_names <- names(
  vision_object@sigData
)

stopifnot(
  !anyDuplicated(retained_signature_names),

  length(retained_signature_names) ==
    expected_total_signatures,

  setequal(
    retained_signature_names,
    names(all_modules)
  )
)

# Verify that VISION retained every expected gene
# and every positive gene weight in each signature.

for (current_module in names(all_modules)) {

  retained_signature <-
    vision_object@sigData[[current_module]]

  retained_weights <-
    retained_signature@sigDict

  stopifnot(
    setequal(
      names(retained_weights),
      all_modules[[current_module]]
    ),

    all(retained_weights == 1)
  )
}

cat(
  "Signatures supplied:",
  length(vision_signatures),
  "\n"
)

cat(
  "Signatures retained:",
  length(retained_signature_names),
  "\n"
)

cat("Signature retention validation: PASS\n")

cat("Signature gene validation: PASS\n")

rm(
  vision_signatures,
  retained_signature,
  retained_weights
)

gc()

# ============================================================
# 12. Calculate VISION signature scores - CORRECTED
#
# sig_gene_importance belongs here.
#
# NULL preserves the object's configured
# normalization method.
#
# No clustering or UMAP calculation is required.
# ============================================================

cat("\nStarting VISION scoring...\n")

set.seed(seed)

scoring_start <- Sys.time()

vision_object <- VISION::calcSignatureScores(
  vision_object,

  sig_norm_method =
    signature_normalization,

  sig_gene_importance =
    signature_gene_importance
)

scoring_end <- Sys.time()

scoring_seconds <- as.numeric(
  difftime(
    scoring_end,

    scoring_start,

    units = "secs"
  )
)

cat("\nVISION scoring completed.\n")

cat(
  "Scoring runtime:",
  scoring_seconds,
  "seconds\n"
)

cat(
  "Scoring runtime:",
  scoring_seconds / 60,
  "minutes\n"
)

# ============================================================
# 13. Extract and align VISION scores
#
# Final orientation:
# Cells x signatures
# ============================================================

raw_scores <- as.matrix(
  VISION::getSignatureScores(
    vision_object
  )
)

stopifnot(
  !is.null(rownames(raw_scores)),

  !is.null(colnames(raw_scores)),

  !anyDuplicated(rownames(raw_scores)),

  !anyDuplicated(colnames(raw_scores))
)

if (

  all(
    cell_ids %in% rownames(raw_scores)
  ) &&

  all(
    names(all_modules) %in%
      colnames(raw_scores)
  )

) {

  score_matrix <- raw_scores[
    cell_ids,
    names(all_modules),
    drop = FALSE
  ]

} else if (

  all(
    names(all_modules) %in%
      rownames(raw_scores)
  ) &&

  all(
    cell_ids %in%
      colnames(raw_scores)
  )

) {

  score_matrix <- t(
    raw_scores[
      names(all_modules),
      cell_ids,
      drop = FALSE
    ]
  )

} else {

  stop(
    paste(
      "VISION score matrix could not be aligned",
      "with expected cell and signature identifiers."
    )
  )
}

stopifnot(
  nrow(score_matrix) ==
    expected_cells,

  ncol(score_matrix) ==
    expected_total_signatures,

  identical(
    rownames(score_matrix),
    cell_ids
  ),

  identical(
    colnames(score_matrix),
    names(all_modules)
  ),

  is.numeric(score_matrix),

  all(
    is.finite(score_matrix)
  )
)

cat(
  "Score dimensions:",
  dim(score_matrix),
  "\n"
)

cat(
  "Minimum score:",
  min(score_matrix),
  "\n"
)

cat(
  "Maximum score:",
  max(score_matrix),
  "\n"
)

cat("Score quality: PASS\n")

# ============================================================
# 14. Save full VISION checkpoint
#
# Preserve all 69 calculated score vectors
# before reproducibility verification.
# ============================================================

checkpoint_file <- result_path(
  "_checkpoint.rds"
)

saveRDS(
  list(
    score_matrix = score_matrix,

    modules = all_modules,

    cell_ids = cell_ids,

    selected_module = module_name,

    minimum_signature_genes =
      minimum_signature_genes,

    signature_gene_threshold =
      signature_gene_threshold,

    signature_normalization =
      signature_normalization,

    effective_normalization =
      effective_normalization,

    signature_gene_importance =
      signature_gene_importance,

    pooling = FALSE,

    seed = seed,

    scoring_seconds = scoring_seconds,

    package_version = package_version
  ),

  checkpoint_file
)

stopifnot(
  file.exists(checkpoint_file),

  file.info(checkpoint_file)$size > 0
)

cat("\nVISION checkpoint saved.\n")

cat(
  "Checkpoint:",
  checkpoint_file,
  "\n"
)

rm(
  vision_object,
  raw_scores,
  expr
)

gc()

# ============================================================
# 15. Verify all 62 original VISION module scores
#
# The LOGO results must not be interpreted
# unless the original scores are reproduced.
# ============================================================

verification_list <- lapply(
  names(modules),

  function(current_module) {

    original_column <- paste0(
      method,
      "__",
      current_module
    )

    reference_score <-
      original_scores[[original_column]][original_index]

    recalculated_score <-
      score_matrix[, current_module]

    maximum_difference <- max(
      abs(
        reference_score -
          recalculated_score
      )
    )

    spearman_value <- suppressWarnings(
      cor(
        reference_score,
        recalculated_score,
        method = "spearman"
      )
    )

    pearson_value <- suppressWarnings(
      cor(
        reference_score,
        recalculated_score,
        method = "pearson"
      )
    )

    passed <- (
      maximum_difference <= tolerance &&

      is.finite(spearman_value) &&

      is.finite(pearson_value) &&

      abs(spearman_value - 1) <= tolerance &&

      abs(pearson_value - 1) <= tolerance
    )

    data.frame(
      Method = method,

      Module = current_module,

      Cells = expected_cells,

      Maximum_absolute_difference =
        maximum_difference,

      Spearman = spearman_value,

      Pearson = pearson_value,

      Tolerance = tolerance,

      Reproducibility = ifelse(
        passed,
        "PASS",
        "FAIL"
      )
    )
  }
)

verification <- do.call(
  rbind,
  verification_list
)

rownames(verification) <- NULL

stopifnot(
  nrow(verification) ==
    expected_original_modules
)

write.csv(
  verification,

  result_path("_verification.csv"),

  row.names = FALSE
)

number_passing <- sum(
  verification$Reproducibility == "PASS"
)

number_failing <- sum(
  verification$Reproducibility == "FAIL"
)

cat("\n===== ORIGINAL SCORE VERIFICATION =====\n")

cat(
  "Original modules verified:",
  nrow(verification),
  "\n"
)

cat("Modules passing:", number_passing, "\n")

cat("Modules failing:", number_failing, "\n")

target_verification <- verification[
  verification$Module == module_name,
  ,
  drop = FALSE
]

stopifnot(
  nrow(target_verification) == 1
)

cat("\nB cell identity verification:\n")

print(
  target_verification,

  row.names = FALSE
)

if (number_failing > 0) {

  cat("\nFailed modules:\n")

  print(
    verification[
      verification$Reproducibility == "FAIL",
      ,
      drop = FALSE
    ],

    row.names = FALSE
  )

  stop(
    paste(
      "Original VISION verification failed.",
      "The full scoring checkpoint has been preserved.",
      "Do not interpret the LOGO results."
    )
  )
}

stopifnot(
  number_passing ==
    expected_original_modules
)

cat("\nOriginal score verification: PASS\n")

rm(
  original_scores,
  original_index
)

gc()

# ============================================================
# 16. Extract original and seven LOGO score vectors
# ============================================================

selected_scores <- score_matrix[
  cell_ids,

  selected_signatures,

  drop = FALSE
]

stopifnot(
  nrow(selected_scores) ==
    expected_cells,

  ncol(selected_scores) ==
    expected_relevant_signatures,

  all(
    is.finite(selected_scores)
  )
)

score_data <- data.frame(
  cell_id = cell_ids,

  selected_scores,

  check.names = FALSE,

  stringsAsFactors = FALSE
)

names(score_data) <- c(
  "cell_id",

  paste0(
    method,
    "__",
    selected_signatures
  )
)

stopifnot(
  nrow(score_data) ==
    expected_cells,

  ncol(score_data) == 9,

  !anyDuplicated(score_data$cell_id),

  identical(
    score_data$cell_id,
    cell_ids
  )
)

saveRDS(
  score_data,

  result_path("_scores.rds")
)

write.csv(
  score_data,

  result_path("_scores.csv"),

  row.names = FALSE
)

cat("\nRelevant VISION score vectors saved: 8\n")

cat(
  "New LOGO scores:",
  expected_cells * length(logo_modules),
  "\n"
)

rm(
  score_matrix,
  selected_scores
)

gc()

# ============================================================
# 17. Compare original and LOGO scores
#
# Spearman measures cell ranking stability.
#
# Pearson measures linear score similarity.
#
# Ranking disruption = 1 - Spearman.
#
# Signed change = modified score - original score.
# ============================================================

original_column <- paste0(
  method,
  "__",
  module_name
)

original_vector <- score_data[[original_column]]

comparison_list <- lapply(
  original_genes,

  function(removed_gene) {

    logo_module_name <- paste0(
      module_name,
      "__LOGO__",
      removed_gene
    )

    logo_column <- paste0(
      method,
      "__",
      logo_module_name
    )

    modified_vector <- score_data[[logo_column]]

    stopifnot(
      length(modified_vector) ==
        expected_cells,

      all(
        is.finite(modified_vector)
      )
    )

    differences <- modified_vector -
      original_vector

    spearman_value <- cor(
      original_vector,

      modified_vector,

      method = "spearman"
    )

    pearson_value <- cor(
      original_vector,

      modified_vector,

      method = "pearson"
    )

    data.frame(
      Method = method,

      Module = module_name,

      LOGO_module = logo_module_name,

      Removed_gene = removed_gene,

      Original_module_size =
        length(original_genes),

      LOGO_module_size =
        length(logo_modules[[logo_module_name]]),

      Spearman = spearman_value,

      Pearson = pearson_value,

      Ranking_disruption =
        1 - spearman_value,

      Mean_signed_change =
        mean(differences),

      Mean_absolute_change =
        mean(abs(differences)),

      RMSE =
        sqrt(mean(differences^2))
    )
  }
)

comparison <- do.call(
  rbind,

  comparison_list
)

comparison <- comparison[
  order(comparison$Spearman),
  ,
  drop = FALSE
]

rownames(comparison) <- NULL

metric_columns <- c(
  "Spearman",
  "Pearson",
  "Ranking_disruption",
  "Mean_signed_change",
  "Mean_absolute_change",
  "RMSE"
)

# ============================================================
# 18. Validate comparison metrics
# ============================================================

stopifnot(
  nrow(comparison) ==
    expected_LOGO_variants,

  !anyDuplicated(
    comparison$Removed_gene
  ),

  setequal(
    comparison$Removed_gene,
    expected_genes
  ),

  all(
    comparison$Original_module_size ==
      expected_original_module_size
  ),

  all(
    comparison$LOGO_module_size ==
      expected_LOGO_module_size
  ),

  all(
    is.finite(
      as.matrix(
        comparison[, metric_columns]
      )
    )
  ),

  all(
    abs(comparison$Spearman) <=
      1 + tolerance
  ),

  all(
    abs(comparison$Pearson) <=
      1 + tolerance
  ),

  all(
    comparison$Mean_absolute_change >= 0
  ),

  all(
    comparison$RMSE >= 0
  ),

  all(
    abs(comparison$Mean_signed_change) <=
      comparison$Mean_absolute_change +
      tolerance
  ),

  all(
    comparison$Mean_absolute_change <=
      comparison$RMSE +
      tolerance
  ),

  max(
    abs(
      comparison$Ranking_disruption -
        (1 - comparison$Spearman)
    )
  ) <= tolerance
)

write.csv(
  comparison,

  result_path("_comparison.csv"),

  row.names = FALSE
)

cat("\n===== LOGO COMPARISON =====\n")

print(
  comparison[, c(
    "Removed_gene",
    "Spearman",
    "Pearson",
    "Ranking_disruption",
    "Mean_signed_change",
    "Mean_absolute_change",
    "RMSE"
  )],

  row.names = FALSE
)

cat("\nLOGO comparison validation: PASS\n")

# ============================================================
# 19. Visualization configuration
# ============================================================

plot_data <- comparison

plot_data$Removed_gene <- factor(
  plot_data$Removed_gene,

  levels = rev(
    comparison$Removed_gene
  )
)

subtitle_text <- paste(
  "VISION | B cell identity module |",
  "7 individual gene removals |",
  "50,063 cells"
)

thesis_theme <- theme_minimal(
  base_size = 13
) +

  theme(
    plot.title = element_text(
      face = "bold",
      size = 17
    ),

    plot.subtitle = element_text(
      size = 11
    ),

    axis.title = element_text(
      face = "bold"
    ),

    panel.grid.minor =
      element_blank(),

    plot.caption = element_text(
      size = 10
    ),

    plot.margin = margin(
      15, 25, 15, 15
    )
  )

saved_files <- character()

# ============================================================
# 20. Save figures in PNG and PDF
# ============================================================

save_figure <- function(
    plot,
    suffix,
    width = 10,
    height = 6
) {

  filename <- paste0(
    prefix,
    "_",
    suffix
  )

  png_path <- file.path(
    figure_dir,
    paste0(filename, ".png")
  )

  pdf_path <- file.path(
    figure_dir,
    paste0(filename, ".pdf")
  )

  ggsave(
    filename = png_path,

    plot = plot,

    width = width,

    height = height,

    dpi = 300,

    bg = "white"
  )

  ggsave(
    filename = pdf_path,

    plot = plot,

    width = width,

    height = height,

    bg = "white"
  )

  saved_files <<- c(
    saved_files,

    png_path,

    pdf_path
  )

  cat(
    "Saved figure:",
    filename,
    "\n"
  )
}

# ============================================================
# 21. Correlation lollipop plotting function
# ============================================================

make_correlation_plot <- function(
    metric,
    plot_title,
    x_title,
    point_colour
) {

  d <- plot_data

  d$Value <- d[[metric]]

  lower <- max(
    -1,

    floor(
      (min(d$Value) - 0.02) * 20
    ) / 20
  )

  lower <- min(
    lower,
    0.95
  )

  d$Axis_start <- lower

  ggplot(d) +

    geom_segment(
      aes(
        x = Axis_start,
        xend = Value,
        y = Removed_gene,
        yend = Removed_gene
      ),

      colour = "grey75",

      linewidth = 1.2
    ) +

    geom_point(
      aes(
        x = Value,
        y = Removed_gene
      ),

      colour = point_colour,

      size = 4
    ) +

    geom_text(
      aes(
        x = Value,

        y = Removed_gene,

        label = sprintf(
          "%.4f",
          Value
        )
      ),

      hjust = -0.2,

      size = 4
    ) +

    scale_x_continuous(
      breaks = function(limits) {

        b <- pretty(
          c(lower, 1),
          n = 5
        )

        b[b >= lower & b <= 1]
      }
    ) +

    coord_cartesian(
      xlim = c(
        lower,
        1.06
      ),

      clip = "off"
    ) +

    labs(
      title = plot_title,

      subtitle = subtitle_text,

      x = x_title,

      y = "Removed gene",

      caption = paste0(
        "Higher correlation indicates greater stability. ",
        "Zoomed x-axis starts at ",
        sprintf("%.2f", lower),
        "; 1.0 is the maximum possible correlation."
      )
    ) +

    thesis_theme
}

# ============================================================
# 22. Figure 1: Spearman correlation
# ============================================================

p1 <- make_correlation_plot(
  metric = "Spearman",

  plot_title =
    "Cell ranking stability after gene removal",

  x_title =
    "Spearman correlation",

  point_colour =
    "#326B9D"
)

save_figure(
  p1,
  "Spearman"
)

# ============================================================
# 23. Figure 2: Pearson correlation
# ============================================================

p2 <- make_correlation_plot(
  metric = "Pearson",

  plot_title =
    "Linear score stability after gene removal",

  x_title =
    "Pearson correlation",

  point_colour =
    "#26835B"
)

save_figure(
  p2,
  "Pearson"
)

# ============================================================
# 24. General impact plotting function
# ============================================================

make_impact_plot <- function(
    metric,
    plot_title,
    x_title,
    fill_colour,
    caption_text
) {

  d <- plot_data

  d$Value <- d[[metric]]

  ggplot(
    d,

    aes(
      x = Value,

      y = reorder(
        Removed_gene,
        Value
      )
    )
  ) +

    geom_col(
      fill = fill_colour,

      width = 0.65
    ) +

    geom_text(
      aes(
        label = sprintf(
          "%.4f",
          Value
        )
      ),

      hjust = -0.15,

      size = 4
    ) +

    scale_x_continuous(
      expand = expansion(
        mult = c(
          0,
          0.25
        )
      )
    ) +

    labs(
      title = plot_title,

      subtitle = subtitle_text,

      x = x_title,

      y = "Removed gene",

      caption = caption_text
    ) +

    thesis_theme
}

# ============================================================
# 25. Figure 3: Ranking disruption
# ============================================================

p3 <- make_impact_plot(
  metric = "Ranking_disruption",

  plot_title =
    "Individual gene influence on cell ranking",

  x_title =
    "Ranking disruption (1 - Spearman)",

  fill_colour =
    "#C65D57",

  caption_text = paste(
    "Higher values indicate greater disruption",
    "of the original cell rankings."
  )
)

save_figure(
  p3,
  "ranking_disruption"
)

# ============================================================
# 26. Figure 4: Mean signed score change
# ============================================================

signed_data <- plot_data

signed_data$Direction <- ifelse(
  signed_data$Mean_signed_change >
    tolerance,

  "Increase",

  ifelse(
    signed_data$Mean_signed_change <
      -tolerance,

    "Decrease",

    "Unchanged"
  )
)

signed_data$Label_position <- ifelse(
  signed_data$Mean_signed_change >= 0,

  -0.15,

  1.15
)

p4 <- ggplot(
  signed_data,

  aes(
    x = Mean_signed_change,

    y = reorder(
      Removed_gene,
      Mean_signed_change
    ),

    fill = Direction
  )
) +

  geom_col(
    width = 0.65
  ) +

  geom_vline(
    xintercept = 0,

    colour = "grey40"
  ) +

  geom_text(
    aes(
      label = sprintf(
        "%+.4f",
        Mean_signed_change
      ),

      hjust = Label_position
    ),

    size = 4
  ) +

  scale_fill_manual(
    values = c(
      Increase = "#326B9D",

      Decrease = "#C65D57",

      Unchanged = "#999999"
    )
  ) +

  scale_x_continuous(
    expand = expansion(
      mult = c(
        0.25,
        0.25
      )
    )
  ) +

  labs(
    title = "Direction of module score change",

    subtitle = subtitle_text,

    x = "Mean signed change",

    y = "Removed gene",

    caption = paste(
      "Modified score minus original score.",
      "Positive values indicate an average increase."
    )
  ) +

  thesis_theme

save_figure(
  p4,
  "signed_change"
)

# ============================================================
# 27. Figure 5: Mean absolute score change
# ============================================================

p5 <- make_impact_plot(
  metric = "Mean_absolute_change",

  plot_title =
    "Magnitude of module score change",

  x_title =
    "Mean absolute change",

  fill_colour =
    "#7666A8",

  caption_text = paste(
    "Higher values indicate larger absolute",
    "changes in VISION scores."
  )
)

save_figure(
  p5,
  "absolute_change"
)

# ============================================================
# 28. Figure 6: RMSE
# ============================================================

p6 <- make_impact_plot(
  metric = "RMSE",

  plot_title =
    "Root mean squared score difference",

  x_title =
    "RMSE",

  fill_colour =
    "#B5813B",

  caption_text = paste(
    "Higher RMSE indicates larger score deviations.",
    "RMSE is expressed on the VISION score scale."
  )
)

save_figure(
  p6,
  "RMSE"
)

# ============================================================
# 29. Figure 7: Summary heatmap
#
# Tile labels contain original numerical values.
#
# Colours represent independently scaled impact
# within each comparison metric.
# ============================================================

metric_labels <- c(
  Spearman = "Spearman",

  Pearson = "Pearson",

  Ranking_disruption =
    "Ranking disruption",

  Mean_signed_change =
    "Signed change",

  Mean_absolute_change =
    "Absolute change",

  RMSE = "RMSE"
)

heatmap_list <- lapply(
  metric_columns,

  function(metric) {

    raw_values <- comparison[[metric]]

    impact_values <- if (

      metric %in% c(
        "Spearman",
        "Pearson"
      )

    ) {

      1 - raw_values

    } else if (

      metric == "Mean_signed_change"

    ) {

      abs(raw_values)

    } else {

      raw_values
    }

    impact_range <- range(
      impact_values
    )

    range_difference <- diff(
      impact_range
    )

    scaled_values <- if (

      range_difference > 0

    ) {

      (
        impact_values -
          impact_range[1]
      ) / range_difference

    } else {

      rep(
        0,
        length(impact_values)
      )
    }

    data.frame(
      Removed_gene =
        comparison$Removed_gene,

      Metric =
        metric_labels[[metric]],

      Raw_value =
        raw_values,

      Scaled_impact =
        scaled_values
    )
  }
)

heatmap_data <- do.call(
  rbind,

  heatmap_list
)

stopifnot(
  nrow(heatmap_data) == 42,

  all(
    is.finite(
      heatmap_data$Scaled_impact
    )
  )
)

heatmap_data$Metric <- factor(
  heatmap_data$Metric,

  levels = unname(
    metric_labels
  )
)

heatmap_data$Removed_gene <- factor(
  heatmap_data$Removed_gene,

  levels = rev(
    comparison$Removed_gene
  )
)

p7 <- ggplot(
  heatmap_data,

  aes(
    x = Metric,

    y = Removed_gene,

    fill = Scaled_impact
  )
) +

  geom_tile(
    colour = "white",

    linewidth = 0.8
  ) +

  geom_text(
    aes(
      label = sprintf(
        "%.4f",
        Raw_value
      ),

      colour =
        Scaled_impact > 0.6
    ),

    size = 4
  ) +

  scale_colour_manual(
    values = c(
      "TRUE" = "white",

      "FALSE" = "black"
    ),

    guide = "none"
  ) +

  scale_fill_gradient(
    low = "#FFF5F0",

    high = "#A50F15",

    limits = c(0, 1),

    name = "Relative\nimpact"
  ) +

  labs(
    title = "VISION LOGO gene influence summary",

    subtitle = subtitle_text,

    x = "Comparison metric",

    y = "Removed gene",

    caption = paste(
      "Tile labels show raw metric values.",
      "Colours represent impact scaled independently",
      "within each metric."
    )
  ) +

  thesis_theme +

  theme(
    panel.grid = element_blank(),

    axis.text.x = element_text(
      angle = 35,

      hjust = 1
    )
  )

save_figure(
  p7,

  "summary_heatmap",

  width = 12,

  height = 7
)

# ============================================================
# 30. Verify generated figures
# ============================================================

stopifnot(
  length(saved_files) == 14,

  !anyDuplicated(saved_files),

  sum(
    grepl(
      "\\.png$",
      saved_files
    )
  ) == 7,

  sum(
    grepl(
      "\\.pdf$",
      saved_files
    )
  ) == 7,

  all(
    file.exists(saved_files)
  ),

  all(
    file.info(saved_files)$size > 0
  )
)

cat("\nFigure verification: PASS\n")

# ============================================================
# 31. Save methodological notes
# ============================================================

notes <- c(

  "Branch B: Biological robustness.",

  "Dataset: WuImmune.",

  "Method: VISION.",

  "Script version: Corrected.",

  paste(
    "VISION version:",
    package_version
  ),

  paste(
    "Seurat version:",
    packageVersion("Seurat")
  ),

  paste(
    "Matrix version:",
    packageVersion("Matrix")
  ),

  paste(
    "Selected module:",
    module_name
  ),

  paste(
    "Original genes:",
    paste(
      original_genes,
      collapse = ", "
    )
  ),

  "Original module size: 7.",

  "LOGO module size: 6.",

  "Seven individual gene removal experiments.",

  "50,063 cells and 29,733 expression genes.",

  "Normalized RNA expression from assay RNA, layer data.",

  "Actual VISION package implementation used.",

  "VISION::Vision used to construct the scoring object.",

  "VISION::createGeneSignature used for each signature.",

  "VISION::addSignatures used to add the signatures.",

  "VISION::calcSignatureScores used for scoring.",

  "VISION::getSignatureScores used for score extraction.",

  "VISION API compatibility validation: PASS.",

  paste(
    "sig_gene_importance supplied to",
    "calcSignatureScores rather than Vision."
  ),

  paste(
    "Signature filtering parameters explicitly",
    "supplied to addSignatures."
  ),

  "All original 62 modules retained in original order.",

  "Seven LOGO variants appended.",

  "Total scoring signatures: 69.",

  "All 69 signatures retained and verified.",

  "All expected signature genes and weights verified.",

  "Eight relevant score vectors saved.",

  "All gene signature input weights set to 1.",

  paste(
    "Minimum signature genes:",
    minimum_signature_genes
  ),

  paste(
    "Signature gene threshold:",
    signature_gene_threshold
  ),

  "Signature normalization override: NULL.",

  paste(
    "Effective signature normalization:",
    effective_normalization
  ),

  paste(
    "Signature gene importance:",
    signature_gene_importance
  ),

  "Cell pooling: FALSE.",

  "Independent cell batching: FALSE.",

  "No highly variable gene filtering before scoring.",

  "No new clustering analysis performed.",

  "No new UMAP calculated.",

  "No complete VISION analysis pipeline executed.",

  "Signature scoring performed on the complete cell population.",

  "VISION scores are not restricted to the interval 0 to 1.",

  paste(
    "Random seed:",
    seed
  ),

  "Full 69-signature scoring checkpoint saved.",

  paste(
    "All 62 original module scores compared against",
    "previously saved VISION reference scores."
  ),

  paste(
    "Original score verification tolerance:",
    tolerance
  ),

  "All 62 original module verification checks: PASS.",

  paste(
    "Maximum original target-module score difference:",
    target_verification$Maximum_absolute_difference
  ),

  paste(
    "Gene removal changes signature composition",
    "and signature size."
  ),

  paste(
    "Observed score differences reflect the complete",
    "VISION scoring procedure after individual gene removal."
  ),

  "Primary robustness metric: Spearman correlation.",

  "Ranking disruption = 1 - Spearman.",

  "Pearson measures linear score similarity.",

  "Signed change = modified score minus original score.",

  "Absolute change and RMSE measure numerical deviations.",

  paste(
    "Raw score magnitudes should not be directly",
    "compared across scoring methods."
  ),

  paste(
    "Summary heatmap colours use independent",
    "min-max scaling within each impact metric."
  ),

  paste(
    "Ranking robustness alone does not establish",
    "biological discrimination or causal gene importance."
  ),

  "Biological specificity will be evaluated in Script 34e_11.",

  "Original score files remain unchanged.",

  "Previous module results remain unchanged.",

  "Other B cell identity scoring results remain unchanged."
)

writeLines(
  notes,

  result_path("_methodological_notes.txt")
)

# ============================================================
# 32. Save runtime information
# ============================================================

total_seconds <- as.numeric(
  difftime(
    Sys.time(),
    start_time,
    units = "secs"
  )
)

runtime_table <- data.frame(
  Method = method,

  Module = module_name,

  VISION_version = package_version,

  Seurat_version = as.character(
    packageVersion("Seurat")
  ),

  Cells = expected_cells,

  Expression_genes =
    expected_expression_genes,

  Original_modules =
    expected_original_modules,

  Original_module_size =
    length(original_genes),

  LOGO_module_size =
    length(original_genes) - 1,

  LOGO_variants =
    length(logo_modules),

  Total_scoring_signatures =
    length(all_modules),

  Relevant_signatures_saved =
    length(selected_signatures),

  Original_modules_verified =
    number_passing,

  New_LOGO_scores =
    expected_cells * length(logo_modules),

  Minimum_signature_genes =
    minimum_signature_genes,

  Signature_gene_threshold =
    signature_gene_threshold,

  Signature_normalization = "NULL",

  Effective_normalization =
    effective_normalization,

  Signature_gene_importance =
    signature_gene_importance,

  Independent_cell_batching = FALSE,

  Cell_pooling = FALSE,

  Seed = seed,

  Original_score_verification = "PASS",

  Maximum_original_score_difference =
    target_verification$Maximum_absolute_difference,

  Scoring_runtime_seconds =
    scoring_seconds,

  Total_runtime_seconds =
    total_seconds
)

write.csv(
  runtime_table,

  result_path("_runtime.csv"),

  row.names = FALSE
)

# ============================================================
# 33. Verify numerical output files
# ============================================================

required_outputs <- file.path(
  output_dir,

  paste0(
    prefix,

    c(
      "_checkpoint.rds",

      "_scores.rds",

      "_scores.csv",

      "_comparison.csv",

      "_verification.csv",

      "_runtime.csv",

      "_methodological_notes.txt"
    )
  )
)

stopifnot(
  all(
    file.exists(required_outputs)
  ),

  all(
    file.info(required_outputs)$size > 0
  )
)

cat("\nOutput file verification: PASS\n")

# ============================================================
# 34. Identify gene influence results
# ============================================================

most_influential_genes <- comparison$Removed_gene[
  comparison$Spearman ==
    min(comparison$Spearman)
]

least_influential_genes <- comparison$Removed_gene[
  comparison$Spearman ==
    max(comparison$Spearman)
]

# ============================================================
# 35. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat("Method:", method, "\n")

cat("Module:", module_name, "\n")

cat("VISION version:", package_version, "\n")

cat("Script version: Corrected\n")

cat("VISION API compatibility: PASS\n")

cat("Cells:", expected_cells, "\n")

cat(
  "Original modules verified:",
  number_passing,
  "\n"
)

cat("Original score verification: PASS\n")

cat(
  "Maximum absolute original module score difference:",
  target_verification$Maximum_absolute_difference,
  "\n"
)

cat(
  "Original module genes:",
  length(original_genes),
  "\n"
)

cat(
  "LOGO variants:",
  length(logo_modules),
  "\n"
)

cat(
  "Total signatures scored:",
  length(all_modules),
  "\n"
)

cat("Signature retention validation: PASS\n")

cat("Signature gene validation: PASS\n")

cat(
  "Minimum signature genes:",
  minimum_signature_genes,
  "\n"
)

cat(
  "Signature gene threshold:",
  signature_gene_threshold,
  "\n"
)

cat("Signature normalization override: NULL\n")

cat(
  "Effective signature normalization:",
  effective_normalization,
  "\n"
)

cat(
  "Signature gene importance:",
  signature_gene_importance,
  "\n"
)

cat("Cell pooling: FALSE\n")

cat("Independent cell batching: FALSE\n")

cat("Relevant score vectors saved: 8\n")

cat(
  "New LOGO scores:",
  expected_cells * length(logo_modules),
  "\n"
)

cat(
  "Most influential gene(s) by Spearman:",
  paste(
    most_influential_genes,
    collapse = "; "
  ),
  "\n"
)

cat(
  "Least influential gene(s) by Spearman:",
  paste(
    least_influential_genes,
    collapse = "; "
  ),
  "\n"
)

cat("Figures generated: 7\n")

cat("PNG files: 7\n")

cat("PDF files: 7\n")

cat("Figure verification: PASS\n")

cat("Output file verification: PASS\n")

cat(
  "Scoring runtime:",
  scoring_seconds,
  "seconds\n"
)

cat(
  "Total runtime:",
  total_seconds,
  "seconds\n"
)

cat("Original score files unchanged.\n")

cat("Previous module results unchanged.\n")

cat("Other B cell identity scoring results unchanged.\n")

cat(
  "Checkpoint:",
  checkpoint_file,
  "\n"
)

cat(
  "Results directory:",
  output_dir,
  "\n"
)

cat(
  "Figures directory:",
  figure_dir,
  "\n"
)

cat(
  "\nScript 34e_06 completed successfully.\n"
)
