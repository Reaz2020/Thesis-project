
# ============================================================
# Script 01: Complete PBMCpedia dataset exploration
#
# Purpose:
# - Inspect the complete H5AD dataset
# - Identify processed and raw expression matrices
# - Identify available genes and cell annotations
# - Explore without loading the full expression matrix
# ============================================================

suppressPackageStartupMessages({
  library(rhdf5)
})

# 1. File paths

data_file <- paste0(
  "PBMCpedia/data/",
  "pbmcpedia-v20250925-complete.h5ad"
)

results_dir <- "PBMCpedia/results"

dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(file.exists(data_file))

cat("\n============================================\n")
cat("COMPLETE PBMCPEDIA DATASET EXPLORATION\n")
cat("============================================\n")

# 2. File size

cat("\n===== FILE SIZE =====\n")

cat(
  "Size:",
  round(file.info(data_file)$size / 1024^3, 3),
  "GiB\n"
)

# 3. Explore HDF5 structure

cat("\n===== HDF5 STRUCTURE =====\n")

structure <- h5ls(
  data_file,
  recursive = 3
)

print(structure)

write.csv(
  structure,
  file.path(results_dir, "01_H5AD_structure.csv"),
  row.names = FALSE
)

# 4. Helper function for checking HDF5 paths

paths <- ifelse(
  structure$group == "/",
  paste0("/", structure$name),
  paste0(structure$group, "/", structure$name)
)

path_exists <- function(path) {
  path %in% paths
}

# 5. Processed expression matrix

cat("\n===== PROCESSED EXPRESSION MATRIX =====\n")

if (path_exists("/X")) {

  print(structure[paths == "/X", ])

  print(
    h5readAttributes(data_file, "/X")
  )

  print(
    structure[structure$group == "/X", ]
  )
}

# 6. Raw expression matrix

cat("\n===== RAW EXPRESSION MATRIX =====\n")

raw_available <- path_exists("/raw")

cat("Raw group available:", raw_available, "\n")

if (raw_available) {

  print(
    structure[
      grepl("^/raw($|/)", structure$group),
    ]
  )

  if (path_exists("/raw/X")) {

    cat("\nRaw expression matrix attributes:\n")

    print(
      h5readAttributes(data_file, "/raw/X")
    )
  }
}

# 7. Helper function to inspect gene identifiers

inspect_genes <- function(var_path, output_name) {

  if (!path_exists(var_path)) {
    cat("Path not available:", var_path, "\n")
    return(NULL)
  }

  attributes <- h5readAttributes(
    data_file,
    var_path
  )

  print(attributes)

  index_name <- attributes[["_index"]]

  if (is.null(index_name)) {
    index_name <- "_index"
  }

  gene_path <- paste0(
    var_path,
    "/",
    index_name
  )

  if (!path_exists(gene_path)) {
    cat("Gene index not found:", gene_path, "\n")
    return(NULL)
  }

  genes <- h5read(data_file, gene_path)

  if (!is.atomic(genes)) {
    cat("Gene index requires additional decoding.\n")
    return(NULL)
  }

  genes <- as.character(genes)

  cat("Number of genes:", length(genes), "\n")
  cat("Unique identifiers:", length(unique(genes)), "\n")

  cat("\nFirst 20 gene identifiers:\n")
  print(head(genes, 20))

  write.csv(
    data.frame(Gene = genes),
    file.path(results_dir, output_name),
    row.names = FALSE
  )

  return(genes)
}

# 8. Processed gene identifiers

cat("\n===== PROCESSED GENE IDENTIFIERS =====\n")

processed_genes <- inspect_genes(
  "/var",
  "01_PBMCpedia_processed_genes.csv"
)

# 9. Raw gene identifiers

cat("\n===== RAW GENE IDENTIFIERS =====\n")

raw_genes <- inspect_genes(
  "/raw/var",
  "01_PBMCpedia_raw_genes.csv"
)

# 10. Cell metadata

cat("\n===== CELL METADATA =====\n")

print(
  structure[structure$group == "/obs", ]
)

if (path_exists("/obs")) {

  cat("\nCell metadata attributes:\n")

  print(
    h5readAttributes(data_file, "/obs")
  )
}

# 11. Expression layers

cat("\n===== EXPRESSION LAYERS =====\n")

print(
  structure[
    grepl("^/layers($|/)", structure$group),
  ]
)

# 12. Dimensionality reductions

cat("\n===== DIMENSIONALITY REDUCTIONS =====\n")

print(
  structure[structure$group == "/obsm", ]
)

# 13. Gene feature comparison

cat("\n===== GENE FEATURE COMPARISON =====\n")

cat(
  "Processed genes:",
  length(processed_genes),
  "\n"
)

cat(
  "Raw genes:",
  length(raw_genes),
  "\n"
)

if (!is.null(raw_genes) &&
    !is.null(processed_genes)) {

  cat(
    "Shared gene identifiers:",
    length(intersect(processed_genes, raw_genes)),
    "\n"
  )

  cat(
    "Additional raw gene identifiers:",
    length(setdiff(raw_genes, processed_genes)),
    "\n"
  )
}

# 14. Save summary

summary_table <- data.frame(
  Dataset = "PBMCpedia_complete",
  File_size_GiB = round(
    file.info(data_file)$size / 1024^3,
    3
  ),
  Processed_genes = if (is.null(processed_genes)) {
    NA_integer_
  } else {
    length(processed_genes)
  },
  Raw_genes = if (is.null(raw_genes)) {
    NA_integer_
  } else {
    length(raw_genes)
  },
  Raw_group_available = raw_available
)

write.csv(
  summary_table,
  file.path(results_dir, "01_dataset_summary.csv"),
  row.names = FALSE
)

print(summary_table)

capture.output(
  sessionInfo(),
  file = file.path(results_dir, "01_sessionInfo.txt")
)

h5closeAll()

cat("\n============================================\n")
cat("DATASET EXPLORATION COMPLETED\n")
cat("============================================\n")

cat("Results saved in:", results_dir, "\n")
