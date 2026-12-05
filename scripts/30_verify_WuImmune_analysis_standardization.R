
# ============================================================
# Script 30: WuImmune analysis standardization and verification
#
# Supervisor task:
# Confirm consistent input data, gene coverage, scoring
# parameters, patient identifiers and cell-type annotations.
#
# This script does NOT modify data or recalculate scores.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

start_time <- Sys.time()

# ------------------------------------------------------------
# 1. Create output directory
# ------------------------------------------------------------

output_dir <- "results/standardization"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

save_table <- function(x, filename) {
  write.csv(
    x,
    file.path(output_dir, filename),
    row.names = FALSE
  )
}

cat("\n========================================\n")
cat("WuImmune standardization and verification\n")
cat("========================================\n")

# ------------------------------------------------------------
# 2. Load dataset and gene modules
# ------------------------------------------------------------

cat("\nLoading dataset and modules...\n")

obj <- readRDS(
  "data/WuImmune_reclustered.rds"
)

modules <- readRDS(
  "data/WuImmune_62_modules_available.rds"
)

expr <- GetAssayData(
  obj,
  assay = "RNA",
  layer = "data"
)

cell_ids <- colnames(expr)
gene_names <- rownames(expr)
module_names <- names(modules)

metadata <- obj@meta.data[
  cell_ids, , drop = FALSE
]

stopifnot(
  !anyDuplicated(cell_ids),
  !anyDuplicated(gene_names),
  !anyDuplicated(module_names),
  identical(rownames(metadata), cell_ids),
  setequal(cell_ids, colnames(obj)),
  length(modules) == 62
)

# ------------------------------------------------------------
# 3. Verify dataset dimensions and expression input
# ------------------------------------------------------------

cat("\nChecking dataset dimensions...\n")

expression_values <- if (inherits(expr, "sparseMatrix")) {
  expr@x
} else {
  as.vector(expr)
}

dataset_summary <- data.frame(
  Dataset = "WuImmune",
  Cells = ncol(expr),
  Genes = nrow(expr),
  Modules = length(modules),
  Assay = "RNA",
  Layer = "data",
  Non_finite_values = sum(!is.finite(expression_values)),
  Negative_values = sum(expression_values < 0, na.rm = TRUE),
  Zero_percentage = 100 * (
    1 - Matrix::nnzero(expr) /
      (as.double(nrow(expr)) * ncol(expr))
  )
)

print(dataset_summary)

save_table(
  dataset_summary,
  "WuImmune_dataset_verification.csv"
)

stopifnot(
  ncol(expr) == 50063,
  nrow(expr) == 29733,
  all(is.finite(expression_values)),
  all(expression_values >= 0)
)

rm(expression_values)

# Export cell IDs and gene names for comparison

save_table(
  data.frame(cell_id = cell_ids),
  "WuImmune_cell_IDs.csv"
)

save_table(
  data.frame(Gene = gene_names),
  "WuImmune_gene_names.csv"
)

# ------------------------------------------------------------
# 4. Verify patient identifiers and cell annotations
# ------------------------------------------------------------

cat("\nChecking patient identifiers and annotations...\n")

required_columns <- c(
  "Patient",
  "celltype_major",
  "celltype_minor",
  "celltype_subset"
)

cat("Available metadata columns:\n")
print(colnames(metadata))

stopifnot(
  all(required_columns %in% colnames(metadata))
)

is_missing <- function(x) {
  is.na(x) | trimws(as.character(x)) == ""
}

metadata_summary <- data.frame(
  Metadata_column = required_columns,
  Missing_values = sapply(
    required_columns,
    function(x) sum(is_missing(metadata[[x]]))
  ),
  Unique_values = sapply(
    required_columns,
    function(x) {
      values <- metadata[[x]]
      length(unique(values[!is_missing(values)]))
    }
  )
)

print(metadata_summary)

save_table(
  metadata_summary,
  "WuImmune_metadata_verification.csv"
)

patient_ids <- as.character(metadata$Patient)
valid_patient <- !is_missing(patient_ids)

cat(
  "\nNumber of patients:",
  length(unique(patient_ids[valid_patient])),
  "\n"
)

# Number of cells per patient

patient_counts <- as.data.frame(
  table(
    Patient = patient_ids[valid_patient]
  ),
  stringsAsFactors = FALSE
)

colnames(patient_counts) <- c(
  "Patient",
  "Number_of_cells"
)

save_table(
  patient_counts,
  "WuImmune_cells_per_patient.csv"
)

# ------------------------------------------------------------
# 5. Cell populations and patient representation
# ------------------------------------------------------------

cat("\nChecking immune-cell populations...\n")

annotation_levels <- c(
  "celltype_major",
  "celltype_minor",
  "celltype_subset"
)

population_results <- list()
patient_population_results <- list()

for (level in annotation_levels) {

  labels <- as.character(metadata[[level]])

  valid_labels <- !is_missing(labels)

  populations <- sort(
    unique(labels[valid_labels])
  )

  population_results[[level]] <- do.call(
    rbind,
    lapply(populations, function(population) {

      idx <- which(
        valid_labels & labels == population
      )

      patients <- patient_ids[idx]

      data.frame(
        Annotation_level = level,
        Cell_type = population,
        Number_of_cells = length(idx),
        Number_of_patients = length(
          unique(patients[!is_missing(patients)])
        ),
        Cells_with_missing_patient = sum(
          is_missing(patients)
        )
      )
    })
  )

  valid <- valid_labels & valid_patient

  patient_table <- as.data.frame(
    table(
      Patient = patient_ids[valid],
      Cell_type = labels[valid]
    ),
    stringsAsFactors = FALSE
  )

  colnames(patient_table)[3] <- "Number_of_cells"

  patient_table$Annotation_level <- level

  patient_population_results[[level]] <- patient_table
}

population_summary <- do.call(
  rbind,
  population_results
)

patient_population_summary <- do.call(
  rbind,
  patient_population_results
)

print(population_summary)

save_table(
  population_summary,
  "WuImmune_population_patient_summary.csv"
)

save_table(
  patient_population_summary,
  "WuImmune_patient_by_celltype.csv"
)

# Export relevant cell metadata

save_table(
  data.frame(
    cell_id = cell_ids,
    metadata[, required_columns, drop = FALSE]
  ),
  "WuImmune_cell_metadata.csv"
)

# ------------------------------------------------------------
# 6. Gene detection frequency
# ------------------------------------------------------------

cat("\nCalculating gene detection frequencies...\n")

# A gene is considered detected in a cell
# when its normalized expression is greater than zero.

detected_cells <- Matrix::rowSums(expr > 0)

gene_detection <- data.frame(
  Gene = gene_names,
  Detected_cells = as.numeric(detected_cells),
  Detection_percentage = 100 *
    as.numeric(detected_cells) / ncol(expr)
)

save_table(
  gene_detection,
  "WuImmune_gene_detection_frequency.csv"
)

# ------------------------------------------------------------
# 7. Module size and gene coverage
# ------------------------------------------------------------

cat("\nChecking all 62 gene modules...\n")

module_summary_list <- list()
module_gene_list <- list()

for (module in module_names) {

  original_entries <- as.character(
    modules[[module]]
  )

  valid_entries <- original_entries[
    !is_missing(original_entries)
  ]

  genes <- unique(valid_entries)

  available_genes <- intersect(
    genes,
    gene_names
  )

  missing_genes <- setdiff(
    genes,
    gene_names
  )

  detection <- gene_detection$Detection_percentage[
    match(available_genes, gene_detection$Gene)
  ]

  module_summary_list[[module]] <- data.frame(
    Module = module,
    Module_size = length(genes),
    Available_genes = length(available_genes),
    Missing_genes = length(missing_genes),
    Duplicate_entries = anyDuplicated(valid_entries) > 0,
    Invalid_entries = sum(is_missing(original_entries)),
    Coverage_percentage = if (length(genes) > 0) {
      100 * length(available_genes) / length(genes)
    } else {
      NA_real_
    },
    Mean_gene_detection_percentage =
      if (length(detection) > 0) {
        mean(detection)
      } else {
        NA_real_
      },
    Median_gene_detection_percentage =
      if (length(detection) > 0) {
        median(detection)
      } else {
        NA_real_
      },
    Never_detected_genes = sum(detection == 0),
    Missing_gene_names = paste(
      missing_genes,
      collapse = "; "
    )
  )

  module_gene_list[[module]] <- data.frame(
    Module = rep(module, length(genes)),
    Gene = genes,
    Available = genes %in% gene_names,
    Detection_percentage =
      gene_detection$Detection_percentage[
        match(genes, gene_detection$Gene)
      ]
  )
}

module_summary <- do.call(
  rbind,
  module_summary_list
)

module_gene_details <- do.call(
  rbind,
  module_gene_list
)

print(module_summary)

save_table(
  module_summary,
  "WuImmune_module_coverage_summary.csv"
)

save_table(
  module_gene_details,
  "WuImmune_module_gene_details.csv"
)

cat(
  "\nModules with complete gene coverage:",
  sum(
    module_summary$Coverage_percentage == 100,
    na.rm = TRUE
  ),
  "out of",
  length(modules),
  "\n"
)

# Release the large expression object before checking scores

rm(obj, expr)
gc()

# ------------------------------------------------------------
# 8. Verify all nine scoring matrices
# ------------------------------------------------------------

cat("\nVerifying the nine scoring matrices...\n")

methods <- c(
  "AddModuleScore",
  "UCell",
  "AUCell",
  "JASMINE",
  "VISION",
  "GSVA",
  "singscore",
  "MeanExpr",
  "ssGSEA"
)

score_verification_list <- list()

for (method in methods) {

  cat("\nChecking:", method, "\n")

  file_path <- paste0(
    "results/WuImmune_",
    method,
    "_scores.rds"
  )

  if (!file.exists(file_path)) {
    stop("Missing score file: ", file_path)
  }

  scores <- readRDS(file_path)

  expected_columns <- paste0(
    method,
    "__",
    module_names
  )

  stopifnot(
    "cell_id" %in% colnames(scores),
    !anyDuplicated(colnames(scores)),
    !anyDuplicated(scores$cell_id),
    setequal(scores$cell_id, cell_ids),
    setequal(
      setdiff(colnames(scores), "cell_id"),
      expected_columns
    )
  )

  aligned_scores <- as.matrix(
    scores[
      match(cell_ids, scores$cell_id),
      expected_columns,
      drop = FALSE
    ]
  )

  stopifnot(is.numeric(aligned_scores))

  non_finite <- sum(
    !is.finite(aligned_scores)
  )

  constant_modules <- sum(
    apply(
      aligned_scores,
      2,
      function(x) {
        all(is.finite(x)) &&
          length(unique(x)) == 1
      }
    )
  )

  status <- if (
    non_finite == 0 &&
    constant_modules == 0 &&
    nrow(aligned_scores) == length(cell_ids) &&
    ncol(aligned_scores) == length(module_names)
  ) {
    "PASS"
  } else {
    "FAIL"
  }

  score_verification_list[[method]] <- data.frame(
    Method = method,
    Number_of_cells = nrow(aligned_scores),
    Number_of_modules = ncol(aligned_scores),
    Same_cell_IDs = TRUE,
    Same_module_names = TRUE,
    Original_cell_order_identical = identical(
      as.character(scores$cell_id),
      cell_ids
    ),
    Missing_scores = sum(is.na(aligned_scores)),
    Non_finite_scores = non_finite,
    Constant_modules = constant_modules,
    Status = status
  )

  cat("Verification status:", status, "\n")

  rm(scores, aligned_scores)
  gc()
}

score_verification <- do.call(
  rbind,
  score_verification_list
)

print(score_verification)

save_table(
  score_verification,
  "WuImmune_nine_method_verification.csv"
)

# ------------------------------------------------------------
# 9. Document scoring implementations
# ------------------------------------------------------------

cat("\nDocumenting scoring implementations...\n")

# Based on the existing scoring scripts.
# This is a documented summary, not a new scoring run.

method_parameters <- data.frame(

  Method = methods,

  Script_number = c(
    11, 12, 13, 14, 16, 17, 24, 25, 26
  ),

  Starting_input = rep(
    "Normalized RNA expression (data layer)",
    9
  ),

  Methodological_group = c(
    "Expression-based",
    "Rank-based",
    "Rank-based",
    "Hybrid",
    "Expression-based",
    "Enrichment-based",
    "Rank-based",
    "Expression-based",
    "Enrichment-based"
  ),

  Scoring_implementation = c(
    "Module expression with matched control correction",
    "Internal gene ranking and U statistic",
    "Explicit gene ranking followed by AUC",
    "Gene ranking and odds-ratio enrichment",
    "Expression-based signature scoring",
    "Gaussian kernel transformation and enrichment",
    "Explicit gene ranking followed by simpleScore",
    "Arithmetic mean of module gene expression",
    "Rank-based gene-set enrichment"
  ),

  Documented_parameters = c(
    "seed = 123",
    "RNA data slot; internal ranking",
    "aucMaxRank = ceiling(0.05 * nrow(expr)); seed = 123",
    "Custom RankCalculation and ORCalculation",
    "sig_norm_method = NULL; seed = 123",
    "kcdf = Gaussian; seed = 123",
    "tiesMethod = average; centerScore = TRUE",
    "Matrix::colMeans; includes zero expression",
    "alpha = 0.25; normalize = FALSE in batches; global normalization afterward"
  )
)

print(method_parameters)

save_table(
  method_parameters,
  "WuImmune_scoring_parameters.csv"
)

# Preserve the actual scoring scripts used for documentation

scoring_script_numbers <- c(
  "11", "12", "13", "14", "16",
  "17", "24", "25", "26"
)

scoring_scripts <- unlist(
  lapply(scoring_script_numbers, function(n) {
    list.files(
      "scripts",
      pattern = paste0("^", n, "_.*\\.R$"),
      full.names = TRUE
    )
  })
)

snapshot_dir <- file.path(
  output_dir,
  "scoring_scripts"
)

dir.create(
  snapshot_dir,
  showWarnings = FALSE
)

if (length(scoring_scripts) > 0) {

  copied <- file.copy(
    scoring_scripts,
    snapshot_dir,
    overwrite = TRUE
  )

  save_table(
    data.frame(
      Script = basename(scoring_scripts),
      MD5 = unname(tools::md5sum(scoring_scripts)),
      Copied = copied
    ),
    "WuImmune_scoring_script_manifest.csv"
  )
}

# Record package versions in the current environment

packages <- c(
  "Seurat", "Matrix", "UCell",
  "AUCell", "VISION", "GSVA", "singscore"
)

package_versions <- data.frame(
  Package = packages,
  Current_version = sapply(
    packages,
    function(pkg) {
      if (requireNamespace(pkg, quietly = TRUE)) {
        as.character(packageVersion(pkg))
      } else {
        "Not installed"
      }
    }
  )
)

save_table(
  package_versions,
  "WuImmune_current_package_versions.csv"
)

capture.output(
  sessionInfo(),
  file = file.path(
    output_dir,
    "WuImmune_session_info.txt"
  )
)

# ------------------------------------------------------------
# 10. Final verification report
# ------------------------------------------------------------

metadata_pass <- all(
  metadata_summary$Missing_values == 0
)

module_pass <- all(
  !is.na(module_summary$Coverage_percentage) &
    module_summary$Coverage_percentage == 100 &
    !module_summary$Duplicate_entries &
    module_summary$Invalid_entries == 0
)

score_pass <- all(
  score_verification$Status == "PASS"
)

script_pass <- all(
  sapply(
    scoring_script_numbers,
    function(n) {
      sum(startsWith(
        basename(scoring_scripts),
        paste0(n, "_")
      )) == 1
    }
  )
)

verification_summary <- data.frame(
  Check = c(
    "Dataset dimensions",
    "Normalized expression values",
    "Patient identifiers and annotations",
    "Coverage of saved module gene lists",
    "Nine scoring matrices",
    "Scoring script availability",
    "Comparison with Mahnoor",
    "Shared workflow standardization"
  ),
  Status = c(
    "PASS",
    "PASS",
    ifelse(metadata_pass, "PASS", "REVIEW"),
    ifelse(module_pass, "PASS", "REVIEW"),
    ifelse(score_pass, "PASS", "FAIL"),
    ifelse(script_pass, "PASS", "REVIEW"),
    "PENDING",
    "PENDING"
  )
)

save_table(
  verification_summary,
  "WuImmune_standardization_summary.csv"
)

elapsed_time <- as.numeric(
  difftime(
    Sys.time(),
    start_time,
    units = "secs"
  )
)

cat("\n========================================\n")
cat("FINAL STANDARDIZATION SUMMARY\n")
cat("========================================\n")

print(verification_summary)

cat("\nTotal cells:", length(cell_ids))
cat("\nTotal genes:", length(gene_names))
cat("\nTotal modules:", length(modules))
cat("\nTotal methods:", length(methods))
cat("\nTotal patients:",
    length(unique(patient_ids[valid_patient])))
cat("\nMethods passing verification:",
    sum(score_verification$Status == "PASS"),
    "out of 9")

cat("\n\nResults saved in:", output_dir)
cat("\nRuntime:", round(elapsed_time, 2), "seconds\n")

cat("\nComparison with Mahnoor remains pending.\n")
cat("No original data or module scores were modified.\n")

capture.output(
  verification_summary,
  dataset_summary,
  metadata_summary,
  population_summary,
  score_verification,
  cat("\nRuntime:", elapsed_time, "seconds\n"),
  file = file.path(
    output_dir,
    "WuImmune_standardization_report.txt"
  )
)

cat("\nScript 30 completed.\n")
