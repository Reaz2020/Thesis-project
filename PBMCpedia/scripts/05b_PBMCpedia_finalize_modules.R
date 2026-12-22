# ============================================================
# Script 05b: Finalize PBMCpedia module library
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

base <- "PBMCpedia"

results_dir <- file.path(
  base, "results/final_gene_coverage"
)

dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# 1. Load normalized data

pbmc <- readRDS(
  "PBMCpedia/data/PBMCpedia_preprocessed.rds"
)

expr <- GetAssayData(
  pbmc,
  assay = "RNA",
  layer = "data"
)

# 2. Load original module library

original_modules <- readRDS(
  "PBMCpedia/data/PBMCpedia_original_62_modules.rds"
)

original_genes <- sort(
  unique(unlist(original_modules))
)

stopifnot(
  length(original_modules) == 62,
  length(original_genes) == 327
)

# 3. Load existing gene mapping

mapping <- read.csv(
  paste0(
    "PBMCpedia/results/gene_availability/",
    "PBMCpedia_ensembl_to_symbol.csv"
  ),
  stringsAsFactors = FALSE
)

# 4. Correct RUNX1 mapping

runx1_id <- "ENSG00000159216"

idx <- which(mapping$Original_ID == runx1_id)

stopifnot(
  length(idx) == 1,
  runx1_id %in% rownames(expr)
)

mapping$Gene_symbol[idx] <- "RUNX1"
mapping$Mapping_status[idx] <- "Mapped"

# Document the correction

correction <- data.frame(
  Ensembl_ID = runx1_id,
  Previous_candidates = "RUNX1; LOC100506403",
  Corrected_symbol = "RUNX1",
  Source = "Ensembl / HGNC:10471",
  URL = paste0(
    "https://www.ensembl.org/id/",
    runx1_id
  ),
  Date = as.character(Sys.Date())
)

write.csv(
  correction,
  file.path(results_dir, "Mapping_correction.csv"),
  row.names = FALSE
)

# 5. Create corrected mapping

mapped <- mapping[
  mapping$Mapping_status == "Mapped",
]

stopifnot(!anyDuplicated(mapped$Gene_symbol))

symbol_to_id <- setNames(
  mapped$Original_ID,
  mapped$Gene_symbol
)

modules_final <- lapply(
  original_modules,
  function(genes) {
    unname(symbol_to_id[genes])
  }
)

stopifnot(
  !anyNA(unlist(modules_final)),
  length(unique(unlist(modules_final))) == 327,
  all(unlist(modules_final) %in% rownames(expr))
)

# 6. Check actual gene expression

module_ids <- unname(
  symbol_to_id[original_genes]
)

expressing_cells <- Matrix::rowSums(
  expr[module_ids, , drop = FALSE] > 0
)

detection <- data.frame(
  Gene = original_genes,
  Ensembl_ID = module_ids,
  Expressing_cells = as.integer(expressing_cells),
  Expressing_percent = round(
    100 * expressing_cells / ncol(expr), 4
  ),
  Status = ifelse(
    expressing_cells > 0,
    "Detected",
    "Zero_expression"
  )
)

detected_ids <- detection$Ensembl_ID[
  detection$Status == "Detected"
]

# 7. Prepare detected-only module library

modules_detected <- lapply(
  modules_final,
  function(genes) {
    intersect(genes, detected_ids)
  }
)

stopifnot(
  all(lengths(modules_detected) > 0)
)

# 8. Module-level coverage

coverage <- data.frame(
  Module = names(original_modules),
  Original_genes = lengths(original_modules),
  Mapped_genes = lengths(modules_final),
  Detected_genes = lengths(modules_detected)
)

coverage$Detected_coverage <- round(
  100 * coverage$Detected_genes /
    coverage$Original_genes, 2
)

# 9. Save final libraries

saveRDS(
  modules_final,
  "PBMCpedia/data/PBMCpedia_modules_final_mapped.rds"
)

saveRDS(
  modules_detected,
  "PBMCpedia/data/PBMCpedia_modules_final_detected.rds"
)

# 10. Save corrected results

write.csv(
  mapping,
  file.path(results_dir, "Final_gene_mapping.csv"),
  row.names = FALSE
)

write.csv(
  detection,
  file.path(results_dir, "Final_gene_detection.csv"),
  row.names = FALSE
)

write.csv(
  coverage,
  file.path(results_dir, "Final_module_coverage.csv"),
  row.names = FALSE
)

# 11. Print final results

cat("\n===== FINAL GENE COVERAGE =====\n")

cat("Cells:", ncol(expr), "\n")
cat("Gene features:", nrow(expr), "\n")
cat("Modules:", length(modules_final), "\n")
cat("Original module genes:", length(original_genes), "\n")
cat("Mapped genes:", length(unique(module_ids)), "\n")
cat("Detected genes:", length(detected_ids), "\n")

cat(
  "Detectable coverage:",
  round(100 * length(detected_ids) / 327, 2),
  "%\n"
)

cat("\n===== RUNX1 =====\n")

print(detection[detection$Gene == "RUNX1", ])

cat("\n===== ZERO EXPRESSION GENES =====\n")

print(
  detection[detection$Status == "Zero_expression", ]
)

cat("\n===== INCOMPLETE DETECTED MODULES =====\n")

print(
  coverage[coverage$Detected_coverage < 100, ]
)

cat("\nFINAL MODULE LIBRARY COMPLETED\n")