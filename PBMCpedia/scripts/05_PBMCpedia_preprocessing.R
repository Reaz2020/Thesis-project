# ============================================================
# Script 05: PBMCpedia preprocessing and normalization
#
# Purpose:
# - Load reduced expression matrix
# - Convert to an R sparse matrix
# - Create a Seurat object
# - Prepare compatible module gene identifiers
# - Normalize expression
# - Save scoring-ready data
# ============================================================

suppressPackageStartupMessages({
  library(rhdf5)
  library(Matrix)
  library(Seurat)
})

# 1. File paths

data_file <- "PBMCpedia/data/PBMCpedia_10000_cells.h5"

results_dir <- "PBMCpedia/results/preprocessing"

dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

cat("\n===== PBMCPEDIA PREPROCESSING =====\n")

# 2. Read reduced sparse expression matrix

values <- as.numeric(
  h5read(data_file, "/data")
)

indices <- as.integer(
  h5read(data_file, "/indices")
)

pointers <- as.integer(
  h5read(data_file, "/indptr")
)

gene_ids <- as.character(
  h5read(data_file, "/gene_ids")
)

cell_ids <- as.character(
  h5read(data_file, "/cell_ids")
)

stopifnot(
  length(gene_ids) == 33861,
  length(cell_ids) == 10000,
  !anyDuplicated(gene_ids),
  !anyDuplicated(cell_ids),
  length(pointers) == 10001,
  length(indices) == length(values),
  all(is.finite(values)),
  all(values >= 0),
  all(abs(values - round(values)) < 1e-6)
)

# 3. Reconstruct gene-by-cell sparse matrix

counts <- Matrix::sparseMatrix(
  i = indices + 1L,
  p = pointers,
  x = values,
  dims = c(length(gene_ids), length(cell_ids)),
  dimnames = list(gene_ids, cell_ids)
)

counts <- Matrix::drop0(counts)

cat("\n===== EXPRESSION MATRIX =====\n")

cat("Genes:", nrow(counts), "\n")
cat("Cells:", ncol(counts), "\n")
cat("Nonzero entries:", nnzero(counts), "\n")

stopifnot(
  all(Matrix::colSums(counts) > 0)
)

rm(values, indices, pointers)
gc()

# 4. Read gene identifier mapping

mapping <- read.csv(
  paste0(
    "PBMCpedia/results/gene_availability/",
    "PBMCpedia_ensembl_to_symbol.csv"
  ),
  stringsAsFactors = FALSE
)

mapped <- mapping[
  mapping$Mapping_status == "Mapped",
]

symbol_to_id <- setNames(
  mapped$Original_ID,
  mapped$Gene_symbol
)

# 5. Prepare module library using Ensembl IDs

modules_symbols <- readRDS(
  "PBMCpedia/data/PBMCpedia_62_modules_available.rds"
)

modules_ensembl <- lapply(
  modules_symbols,
  function(genes) {
    unname(symbol_to_id[genes])
  }
)

stopifnot(
  length(modules_ensembl) == 62,
  !anyNA(unlist(modules_ensembl)),
  all(unlist(modules_ensembl) %in% rownames(counts)),
  all(lengths(modules_ensembl) > 0)
)

# 6. Check detectable module genes again

detected_genes <- rownames(counts)[
  Matrix::rowSums(counts != 0) > 0
]

modules_detected <- lapply(
  modules_ensembl,
  function(genes) {
    intersect(genes, detected_genes)
  }
)

coverage <- data.frame(
  Module = names(modules_ensembl),
  Mapped_genes = lengths(modules_ensembl),
  Detected_genes = lengths(modules_detected)
)

coverage$Zero_expression_genes <-
  coverage$Mapped_genes - coverage$Detected_genes

cat("\n===== MODULE COVERAGE =====\n")

cat(
  "Mapped unique module genes:",
  length(unique(unlist(modules_ensembl))),
  "\n"
)

cat(
  "Detected unique module genes:",
  length(unique(unlist(modules_detected))),
  "\n"
)

cat(
  "Empty detected modules:",
  sum(lengths(modules_detected) == 0),
  "\n"
)

cat("\nModules affected by zero expression:\n")

print(
  coverage[coverage$Zero_expression_genes > 0, ]
)

write.csv(
  coverage,
  file.path(results_dir, "Module_expression_coverage.csv"),
  row.names = FALSE
)

# 7. Load selected cell annotations

metadata <- read.csv(
  paste0(
    "PBMCpedia/results/cell_selection/",
    "PBMCpedia_selected_cells.csv"
  ),
  stringsAsFactors = FALSE
)

stopifnot(
  !anyDuplicated(metadata$Cell_ID),
  all(cell_ids %in% metadata$Cell_ID)
)

rownames(metadata) <- metadata$Cell_ID

metadata <- metadata[cell_ids, , drop = FALSE]

stopifnot(
  identical(rownames(metadata), colnames(counts))
)

# 8. Create Seurat object

pbmc <- CreateSeuratObject(
  counts = counts,
  project = "PBMCpedia",
  meta.data = metadata,
  min.cells = 0,
  min.features = 0
)

stopifnot(
  nrow(pbmc) == 33861,
  ncol(pbmc) == 10000,
  identical(rownames(pbmc), gene_ids),
  identical(colnames(pbmc), cell_ids)
)

# 9. Normalize expression

cat("\n===== NORMALIZATION =====\n")

pbmc <- NormalizeData(
  pbmc,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = TRUE
)

# 10. Verify normalized expression

expr <- SeuratObject::GetAssayData(
  pbmc,
  assay = "RNA",
  layer = "data"
)

stopifnot(
  identical(dim(expr), dim(counts)),
  identical(rownames(expr), gene_ids),
  identical(colnames(expr), cell_ids),
  all(is.finite(expr@x))
)

cat("\n===== NORMALIZED MATRIX =====\n")

cat("Genes:", nrow(expr), "\n")
cat("Cells:", ncol(expr), "\n")
cat("Minimum stored value:", min(expr@x), "\n")
cat("Maximum stored value:", max(expr@x), "\n")

# 11. Save Seurat object and module libraries

saveRDS(
  pbmc,
  "PBMCpedia/data/PBMCpedia_preprocessed.rds"
)

saveRDS(
  modules_ensembl,
  "PBMCpedia/data/PBMCpedia_modules_ensembl.rds"
)

saveRDS(
  modules_detected,
  "PBMCpedia/data/PBMCpedia_modules_detected.rds"
)

# 12. Save methodological information

writeLines(
  c(
    "Selected cells: 10000",
    "Original gene features retained: 33861",
    "Gene identifiers: Ensembl",
    "Normalization: LogNormalize",
    "Scale factor: 10000",
    "No highly variable gene selection",
    "No scaling",
    "No PCA",
    "No clustering",
    "No UMAP",
    "Mapped and detected module libraries saved separately"
  ),
  file.path(results_dir, "methodological_notes.txt")
)

capture.output(
  sessionInfo(),
  file = file.path(results_dir, "sessionInfo.txt")
)

h5closeAll()

cat("\n============================================\n")
cat("PREPROCESSING COMPLETED\n")
cat("============================================\n")

print(pbmc)