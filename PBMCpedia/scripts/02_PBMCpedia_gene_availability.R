
# ============================================================
# Script 02: PBMCpedia complete gene availability
#
# Purpose:
# - Load the original 62 gene modules
# - Map all 33,861 Ensembl IDs to gene symbols
# - Identify available and missing module genes
# - Compare gene coverage with WuImmune
# - Save PBMCpedia-compatible modules
# ============================================================

suppressPackageStartupMessages({
  library(rhdf5)
  library(readxl)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

# ============================================================
# 1. File paths
# ============================================================

data_file <- paste0(
  "PBMCpedia/data/",
  "pbmcpedia-v20250925-complete.h5ad"
)

module_file <- "data/ICI_62_modules_annotation_references.xlsx"

wu_file <- "data/WuImmune_62_modules_available.rds"

results_dir <- "PBMCpedia/results/gene_availability"
figures_dir <- "PBMCpedia/figures/gene_availability"

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(
  file.exists(data_file),
  file.exists(module_file),
  file.exists(wu_file)
)

cat("\n============================================\n")
cat("COMPLETE PBMCPEDIA GENE AVAILABILITY\n")
cat("============================================\n")

# ============================================================
# 2. Load original module library
# ============================================================

module_table <- read_excel(
  module_file,
  sheet = "62 Modules"
)

wu_modules <- readRDS(wu_file)

normalize_name <- function(x) {
  x <- tolower(trimws(x))
  x <- gsub("[^a-z0-9]", "", x)
  sub("module$", "", x)
}

excel_keys <- normalize_name(module_table[["Module name"]])
wu_keys <- normalize_name(names(wu_modules))

stopifnot(
  length(wu_modules) == 62,
  !anyDuplicated(wu_keys),
  all(wu_keys %in% excel_keys)
)

original_modules <- lapply(wu_keys, function(key) {

  gene_text <- module_table[["Genes included"]][
    which(excel_keys == key)
  ]

  gene_text <- gene_text[!is.na(gene_text)]

  genes <- unlist(
    strsplit(
      as.character(gene_text),
      "[,;|/[:space:]]+"
    )
  )

  genes <- trimws(genes)

  sort(unique(genes[nzchar(genes)]))
})

names(original_modules) <- names(wu_modules)

original_genes <- sort(unique(unlist(original_modules)))
wu_genes <- sort(unique(unlist(wu_modules)))

stopifnot(
  length(original_modules) == 62,
  length(original_genes) == 327,
  length(wu_genes) == 324,
  all(vapply(
    names(wu_modules),
    function(m) {
      all(wu_modules[[m]] %in% original_modules[[m]])
    },
    logical(1)
  ))
)

cat("\n===== ORIGINAL MODULE LIBRARY =====\n")
cat("Modules:", length(original_modules), "\n")
cat("Unique module genes:", length(original_genes), "\n")

# ============================================================
# 3. Read ALL PBMCpedia gene identifiers
# ============================================================

# IMPORTANT:
# /var contains only 2,000 genes.
# /raw/var contains all 33,861 gene features.

ensembl_original <- as.character(
  h5read(data_file, "/raw/var/gene_symbols")
)

ensembl_ids <- sub(
  "\\.[0-9]+$",
  "",
  ensembl_original
)

stopifnot(
  length(ensembl_ids) == 33861,
  !anyNA(ensembl_ids),
  !anyDuplicated(ensembl_ids)
)

cat("\n===== PBMCPEDIA GENE FEATURES =====\n")
cat("Total gene features:", length(ensembl_ids), "\n")

# ============================================================
# 4. Ensembl-to-gene-symbol mapping
# ============================================================

annotation_db <- org.Hs.eg.db::org.Hs.eg.db

valid_keys <- intersect(
  ensembl_ids,
  AnnotationDbi::keys(
    annotation_db,
    keytype = "ENSEMBL"
  )
)

stopifnot(length(valid_keys) > 0)

mapping_raw <- AnnotationDbi::select(
  annotation_db,
  keys = valid_keys,
  columns = "SYMBOL",
  keytype = "ENSEMBL"
)

write.csv(
  mapping_raw,
  file.path(results_dir, "PBMCpedia_raw_mapping.csv"),
  row.names = FALSE
)

# Group possible gene symbols by Ensembl ID

valid_mapping <- mapping_raw[
  !is.na(mapping_raw$SYMBOL) &
    nzchar(mapping_raw$SYMBOL),
]

symbol_groups <- split(
  valid_mapping$SYMBOL,
  valid_mapping$ENSEMBL
)

symbol_groups <- lapply(symbol_groups, unique)

symbols_by_id <- lapply(
  ensembl_ids,
  function(id) symbol_groups[[id]]
)

mapped_symbols <- vapply(
  symbols_by_id,
  function(x) {
    if (length(x) == 1) x else NA_character_
  },
  character(1)
)

mapping_status <- ifelse(
  lengths(symbols_by_id) == 0,
  "Unmapped",
  ifelse(
    lengths(symbols_by_id) > 1,
    "Ambiguous",
    "Mapped"
  )
)

# Identify different Ensembl IDs mapping to the same symbol

duplicate_rows <- !is.na(mapped_symbols) &
  (
    duplicated(mapped_symbols) |
    duplicated(mapped_symbols, fromLast = TRUE)
  )

mapping_status[duplicate_rows] <- "Duplicate_symbol"

mapping <- data.frame(
  Original_ID = ensembl_original,
  Ensembl_ID = ensembl_ids,
  Gene_symbol = mapped_symbols,
  Mapping_status = mapping_status,
  Candidate_symbols = vapply(
    symbols_by_id,
    function(x) paste(x, collapse = "; "),
    character(1)
  )
)

pbmc_genes <- sort(unique(
  mapping$Gene_symbol[
    mapping$Mapping_status == "Mapped"
  ]
))

cat("\n===== MAPPING SUMMARY =====\n")
print(table(mapping$Mapping_status))

cat("Usable gene symbols:", length(pbmc_genes), "\n")

write.csv(
  mapping,
  file.path(results_dir, "PBMCpedia_ensembl_to_symbol.csv"),
  row.names = FALSE
)

write.csv(
  mapping[mapping$Mapping_status != "Mapped", ],
  file.path(results_dir, "PBMCpedia_mapping_issues.csv"),
  row.names = FALSE
)

# ============================================================
# 5. Identify available and missing module genes
# ============================================================

available_genes <- intersect(
  original_genes,
  pbmc_genes
)

missing_genes <- setdiff(
  original_genes,
  pbmc_genes
)

outside_module_genes <- setdiff(
  pbmc_genes,
  original_genes
)

cat("\n===== GENE AVAILABILITY =====\n")
cat("Original module genes:", length(original_genes), "\n")
cat("Available:", length(available_genes), "\n")
cat("Unavailable:", length(missing_genes), "\n")

cat(
  "Coverage:",
  round(
    100 * length(available_genes) / length(original_genes),
    2
  ),
  "%\n"
)

cat("\nUnavailable module genes:\n")
print(missing_genes)

write.csv(
  data.frame(Gene = available_genes),
  file.path(results_dir, "PBMCpedia_available_module_genes.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(Gene = missing_genes),
  file.path(results_dir, "PBMCpedia_missing_module_genes.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(Gene = outside_module_genes),
  file.path(results_dir, "PBMCpedia_genes_outside_modules.csv"),
  row.names = FALSE
)

# ============================================================
# 6. Prepare compatible module lists
# ============================================================

pbmc_modules <- lapply(
  original_modules,
  function(x) intersect(x, pbmc_genes)
)

pbmc_missing_modules <- lapply(
  original_modules,
  function(x) setdiff(x, pbmc_genes)
)

saveRDS(
  original_modules,
  "PBMCpedia/data/PBMCpedia_original_62_modules.rds"
)

saveRDS(
  pbmc_modules,
  "PBMCpedia/data/PBMCpedia_62_modules_available.rds"
)

# ============================================================
# 7. Per-module gene coverage
# ============================================================

collapse_genes <- function(x) {
  paste(sort(x), collapse = "; ")
}

coverage <- data.frame(
  Module = names(original_modules),

  Original_genes = lengths(original_modules),

  WuImmune_available = lengths(wu_modules),

  PBMCpedia_available = lengths(pbmc_modules),

  PBMCpedia_missing = lengths(pbmc_missing_modules),

  WuImmune_coverage = round(
    100 * lengths(wu_modules) /
      lengths(original_modules), 2
  ),

  PBMCpedia_coverage = round(
    100 * lengths(pbmc_modules) /
      lengths(original_modules), 2
  ),

  Available_genes = vapply(
    pbmc_modules,
    collapse_genes,
    character(1)
  ),

  Missing_genes = vapply(
    pbmc_missing_modules,
    collapse_genes,
    character(1)
  )
)

coverage$Status <- ifelse(
  coverage$PBMCpedia_available == 0,
  "Empty",
  ifelse(
    coverage$PBMCpedia_available == coverage$Original_genes,
    "Complete",
    "Partial"
  )
)

write.csv(
  coverage,
  file.path(results_dir, "PBMCpedia_module_gene_coverage.csv"),
  row.names = FALSE
)

cat("\n===== MODULE COVERAGE =====\n")

print(
  coverage[, c(
    "Module",
    "Original_genes",
    "WuImmune_available",
    "PBMCpedia_available",
    "PBMCpedia_missing",
    "PBMCpedia_coverage",
    "Status"
  )],
  row.names = FALSE
)

# ============================================================
# 8. Individual gene comparison between datasets
# ============================================================

comparison <- data.frame(
  Gene = original_genes,
  WuImmune = original_genes %in% wu_genes,
  PBMCpedia = original_genes %in% pbmc_genes
)

comparison$Status <- with(
  comparison,
  ifelse(
    WuImmune & PBMCpedia,
    "Available_in_both",
    ifelse(
      WuImmune,
      "WuImmune_only",
      ifelse(
        PBMCpedia,
        "PBMCpedia_only",
        "Unavailable_in_both"
      )
    )
  )
)

write.csv(
  comparison,
  file.path(results_dir, "WuImmune_PBMCpedia_gene_comparison.csv"),
  row.names = FALSE
)

cat("\n===== CROSS-DATASET GENE COMPARISON =====\n")
print(table(comparison$Status))

# ============================================================
# 9. Overall dataset comparison
# ============================================================

summary_table <- data.frame(
  Dataset = c("WuImmune", "PBMCpedia_complete"),

  Dataset_genes = c(29733, 33861),

  Original_module_genes = 327,

  Available_module_genes = c(
    length(wu_genes),
    length(available_genes)
  ),

  Missing_module_genes = c(
    length(setdiff(original_genes, wu_genes)),
    length(missing_genes)
  ),

  Nonempty_modules = c(
    sum(lengths(wu_modules) > 0),
    sum(lengths(pbmc_modules) > 0)
  ),

  Empty_modules = c(
    sum(lengths(wu_modules) == 0),
    sum(lengths(pbmc_modules) == 0)
  )
)

summary_table$Coverage_percent <- round(
  100 * summary_table$Available_module_genes /
    summary_table$Original_module_genes,
  2
)

write.csv(
  summary_table,
  file.path(results_dir, "WuImmune_PBMCpedia_coverage_summary.csv"),
  row.names = FALSE
)

cat("\n===== OVERALL COVERAGE SUMMARY =====\n")
print(summary_table, row.names = FALSE)

cat("\n===== MODULE STATUS =====\n")
print(table(coverage$Status))

cat(
  "Single-gene modules:",
  sum(lengths(pbmc_modules) == 1),
  "\n"
)

# ============================================================
# 10. Plot cross-dataset gene coverage
# ============================================================

plot_coverage <- function() {

  par(mar = c(5, 5, 4, 2))

  positions <- barplot(
    summary_table$Coverage_percent,
    names.arg = c("WuImmune", "PBMCpedia"),
    col = c("steelblue", "seagreen"),
    border = NA,
    ylim = c(0, 115),
    ylab = "Available original module genes (%)",
    main = "Cross-dataset gene coverage"
  )

  text(
    positions,
    summary_table$Coverage_percent + 5,
    labels = paste0(
      summary_table$Coverage_percent, "%"
    ),
    font = 2
  )
}

png(
  file.path(figures_dir, "Gene_coverage_comparison.png"),
  width = 2000,
  height = 1500,
  res = 250
)

plot_coverage()
dev.off()

pdf(
  file.path(figures_dir, "Gene_coverage_comparison.pdf"),
  width = 8,
  height = 6
)

plot_coverage()
dev.off()

# ============================================================
# 11. Save methodological information
# ============================================================

writeLines(
  c(
    "Complete PBMCpedia gene availability assessment",
    paste("Date:", Sys.Date()),
    paste("Dataset:", data_file),
    "Gene source: /raw/var/gene_symbols",
    paste("Original modules:", length(original_modules)),
    paste("Original module genes:", length(original_genes)),
    paste("Available module genes:", length(available_genes)),
    paste("Unavailable module genes:", length(missing_genes)),
    paste(
      "Annotation database version:",
      packageVersion("org.Hs.eg.db")
    ),
    "Ambiguous and duplicate symbol mappings excluded.",
    "Unavailable genes may include mapping-related exclusions.",
    "All original module definitions preserved.",
    "No expression matrix loaded.",
    "No cells removed.",
    "No normalization or scoring performed."
  ),
  file.path(results_dir, "methodological_notes.txt")
)

capture.output(
  sessionInfo(),
  file = file.path(results_dir, "sessionInfo.txt")
)

h5closeAll()

cat("\n============================================\n")
cat("GENE AVAILABILITY ASSESSMENT COMPLETED\n")
cat("============================================\n")

cat("Results:", results_dir, "\n")
cat("Figures:", figures_dir, "\n")
