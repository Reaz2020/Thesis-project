# ============================================================
# Script 16: PBMCpedia biological target selection
# 9 identity modules
# 5 functional/shared modules
# Literature-supported reference populations
# ============================================================

suppressPackageStartupMessages({
  library(readxl)
})

# 1. Load validated inputs

metadata <- read.csv(
  "PBMCpedia/results/cell_selection/PBMCpedia_selected_cells.csv",
  stringsAsFactors = FALSE
)

modules <- readRDS(
  "PBMCpedia/data/PBMCpedia_modules_final_detected.rds"
)

library_table <- read_excel(
  "data/ICI_62_modules_annotation_references.xlsx",
  sheet = "62 Modules"
)

stopifnot(
  nrow(metadata) == 10000,
  length(modules) == 62,
  !anyDuplicated(metadata$Cell_ID),
  !anyNA(metadata$AIFI_L2_name),
  all(c(
    "Module name",
    "Genes included",
    "Description",
    "References"
  ) %in% names(library_table))
)

cat("\n===== BIOLOGICAL TARGET SELECTION =====\n")

# 2. Define biological reference populations

b_cells <- c(
  "Naive B cell",
  "Memory B cell"
)

cd4_cells <- c(
  "Naive CD4 T cell",
  "Memory CD4 T cell",
  "Treg"
)

cd8_cells <- c(
  "Naive CD8 T cell",
  "Memory CD8 T cell"
)

dc_cells <- c(
  "cDC1",
  "cDC2",
  "pDC"
)

t_cells <- c(
  cd4_cells,
  cd8_cells,
  "Proliferating T cell"
)

nk_cells <- c(
  "CD56dim NK cell",
  "CD56bright NK cell",
  "Proliferating NK cell"
)

# 3. Define identity modules

identity_targets <- list(

  B_cell_identity_module = b_cells,

  Naive_B_cell_module = "Naive B cell",

  Memory_B_cell_module = "Memory B cell",

  CD4_identity_module = cd4_cells,

  CD8_identity_module = cd8_cells,

  Treg_module = "Treg",

  cDC1_identity_module = "cDC1",

  cDC2_identity_module = "cDC2",

  pDC_identity_module = "pDC"
)

# 4. Define functional/shared modules

functional_targets <- list(

  Proliferating_module =
    "Proliferating T cell",

  Cytotoxic_module =
    "CD56dim NK cell",

  Cycling_centrosome_module =
    "Proliferating T cell",

  Antigen_cross_presentation_module =
    "cDC1",

  MHCII_antigen_presentation_module =
    c(b_cells, dc_cells)
)

targets <- c(
  identity_targets,
  functional_targets
)

stopifnot(
  length(identity_targets) == 9,
  length(functional_targets) == 5,
  length(targets) == 14,
  all(names(targets) %in% names(modules)),
  all(unlist(targets) %in% metadata$AIFI_L2_name)
)

# 5. Supporting literature

lymphocyte_ref <- paste(
  "Dominguez Conde et al. (2022).",
  "Cross-tissue immune cell analysis",
  "reveals tissue-specific features in humans."
)

dc_ref <- paste(
  "Villani et al. (2017).",
  "Single-cell RNA-seq reveals new types",
  "of human blood dendritic cells,",
  "monocytes, and progenitors."
)

references <- c(
  rep(lymphocyte_ref, 6),
  rep(dc_ref, 3),

  lymphocyte_ref,

  paste(
    "Cooper et al. (2001).",
    "The biology of human natural killer-cell subsets."
  ),

  paste(
    "Nigg and Holland (2018).",
    "Once and only once: mechanisms of",
    "centriole duplication and their",
    "deregulation in disease."
  ),

  paste(
    "Bachem et al. (2010);",
    "Jongbloed et al. (2010).",
    "Human dendritic cell cross-presentation."
  ),

  paste(
    "Roche and Furuta (2015).",
    "The ins and outs of MHC class II-mediated",
    "antigen processing and presentation."
  )
)

reference_urls <- c(
  rep("https://pubmed.ncbi.nlm.nih.gov/35549406/", 6),
  rep("https://pubmed.ncbi.nlm.nih.gov/28428369/", 3),

  "https://pubmed.ncbi.nlm.nih.gov/35549406/",

  "https://pubmed.ncbi.nlm.nih.gov/11698225/",

  "https://pubmed.ncbi.nlm.nih.gov/29363672/",

  paste(
    "https://pubmed.ncbi.nlm.nih.gov/20479115/",
    "https://pubmed.ncbi.nlm.nih.gov/20479116/",
    sep = "; "
  ),

  "https://pmc.ncbi.nlm.nih.gov/articles/PMC6314495/"
)

# 6. Biological rationale

rationale <- c(

  "B lineage identity",

  "Naive B lymphocyte identity",

  "Memory B lymphocyte identity",

  "CD4 T lymphocyte identity",

  "CD8 T lymphocyte identity",

  "Regulatory T lymphocyte identity",

  "Conventional dendritic cell type 1",

  "Conventional dendritic cell type 2",

  "Plasmacytoid dendritic cell identity",

  "Annotation-supported cell proliferation",

  "Cytotoxic capacity of CD56dim NK cells",

  "Cell-cycle-associated centrosome program",

  "Specialized cross-presentation capacity",

  "Professional antigen-presentation capacity"
)

reference_type <- c(
  rep("Identity annotation", 9),
  "Proliferation annotation",
  "Functional capacity proxy",
  "Proliferation proxy",
  "Functional capacity proxy",
  "Functional capacity proxy"
)

# 7. Specify functional comparison populations
#
# These restricted comparisons will be used
# for supplementary biological recognition.
# Main AUROC will use target versus all other cells,
# following WuImmune Script 36.

functional_comparison <- list(

  Proliferating_module = t_cells,

  Cytotoxic_module = c(
    "CD56dim NK cell",
    "CD56bright NK cell"
  ),

  Cycling_centrosome_module = t_cells,

  Antigen_cross_presentation_module = dc_cells,

  MHCII_antigen_presentation_module =
    c(b_cells, dc_cells, t_cells, nk_cells)
)

# 8. Match original Excel module references

normalize_name <- function(x) {

  x <- tolower(trimws(x))
  x <- gsub("[^a-z0-9]", "", x)
  sub("module$", "", x)
}

excel_names <- normalize_name(
  library_table[["Module name"]]
)

stopifnot(!anyDuplicated(excel_names))

excel_idx <- match(
  normalize_name(names(targets)),
  excel_names
)

stopifnot(!anyNA(excel_idx))

original_library <- library_table[
  excel_idx, , drop = FALSE
]

# 9. Calculate target population counts

target_counts <- vapply(

  targets,

  function(labels) {

    sum(metadata$AIFI_L2_name %in% labels)
  },

  integer(1)
)

expected_counts <- c(
  2500, 1250, 1250,
  1250, 1250, 138,
  238, 812, 200,
  1250, 1146, 1250,
  238, 3750
)

stopifnot(
  all(target_counts == expected_counts)
)

# 10. Build reference justification table

target_table <- data.frame(

  Module = names(targets),

  Group = c(
    rep("Identity", 9),
    rep("State_shared", 5)
  ),

  Target_population = vapply(
    targets,
    paste,
    collapse = "; ",
    FUN.VALUE = character(1)
  ),

  Target_cells = target_counts,

  Other_cells = 10000 - target_counts,

  Available_genes = lengths(
    modules[names(targets)]
  ),

  Reference_type = reference_type,

  Biological_rationale = rationale,

  Cross_dataset_matched = c(
    rep(TRUE, 10),
    rep(FALSE, 4)
  ),

  Supporting_reference = references,

  Reference_URL = reference_urls,

  Original_genes = as.character(
    original_library[["Genes included"]]
  ),

  Original_description = as.character(
    original_library[["Description"]]
  ),

  Original_module_references = as.character(
    original_library[["References"]]
  ),

  row.names = NULL,

  stringsAsFactors = FALSE
)

# 11. Create target membership matrix
#
# TRUE = cell belongs to proposed reference population
# FALSE = cell does not belong to reference population

target_membership <- sapply(

  targets,

  function(labels) {

    metadata$AIFI_L2_name %in% labels
  }
)

rownames(target_membership) <- metadata$Cell_ID

stopifnot(
  nrow(target_membership) == 10000,
  ncol(target_membership) == 14,
  all(colSums(target_membership) == target_counts)
)

# 12. Record unmatched original WuImmune modules

unmatched <- data.frame(

  Module = c(
    "LAMP3_DC_module",
    "Activated_migratory_DC_module",
    "Terminal_exhaustion_module",
    "Plasma_cell_differentiation_module",
    "IFN_stimulated_lymphocyte_module"
  ),

  Reason = c(
    "No LAMP3 DC annotation",
    "No activated migratory DC annotation",
    "No terminal exhaustion annotation",
    "Plasma cells not included in selected subset",
    "No IFN-stimulated lymphocyte annotation"
  ),

  Status = "Not evaluated biologically",

  stringsAsFactors = FALSE
)

# 13. Save results

results_dir <-
  "PBMCpedia/results/biological_targets"

dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  target_table,
  file.path(
    results_dir,
    "PBMCpedia_biological_targets.csv"
  ),
  row.names = FALSE
)

write.csv(
  unmatched,
  file.path(
    results_dir,
    "PBMCpedia_unmatched_WuImmune_modules.csv"
  ),
  row.names = FALSE
)

saveRDS(
  targets,
  file.path(
    results_dir,
    "PBMCpedia_target_populations.rds"
  )
)

saveRDS(
  target_membership,
  file.path(
    results_dir,
    "PBMCpedia_target_membership.rds"
  )
)

saveRDS(
  functional_comparison,
  file.path(
    results_dir,
    "PBMCpedia_functional_comparisons.rds"
  )
)

writeLines(
  c(
    "Dataset reference:",
    "Hoffmann et al. (2026). PBMCpedia.",
    "https://doi.org/10.1093/nar/gkaf1245",
    "",
    "Targets selected before examining score results.",
    "Identity modules: 9",
    "Functional/shared modules: 5",
    "Matched original WuImmune modules: 10",
    "Functional capacity is not measured activity.",
    "Proliferation modules represent related programs.",
    "Original module references require review."
  ),
  file.path(
    results_dir,
    "methodological_notes.txt"
  )
)

# 14. Print results

cat("\n===== IDENTITY MODULES =====\n")

print(
  target_table[
    target_table$Group == "Identity",
    c(
      "Module",
      "Target_population",
      "Target_cells",
      "Available_genes"
    )
  ],
  row.names = FALSE
)

cat("\n===== FUNCTIONAL/SHARED MODULES =====\n")

print(
  target_table[
    target_table$Group == "State_shared",
    c(
      "Module",
      "Target_population",
      "Target_cells",
      "Available_genes"
    )
  ],
  row.names = FALSE
)

cat("\n===== ORIGINAL MODULE REFERENCES =====\n")

print(
  target_table[, c(
    "Module",
    "Original_genes",
    "Original_module_references"
  )],
  row.names = FALSE
)

cat("\n===== FINAL SUMMARY =====\n")

cat("Cells:", nrow(metadata), "\n")
cat("Identity modules:", length(identity_targets), "\n")
cat("Functional/shared modules:", length(functional_targets), "\n")
cat("Total biological modules:", length(targets), "\n")

cat(
  "Matched WuImmune modules:",
  sum(target_table$Cross_dataset_matched),
  "\n"
)

cat("Expected AUROC calculations:", 14 * 9, "\n")
cat("Target membership validation: PASS\n")
cat("Original library matching: PASS\n")
cat("Results directory:", results_dir, "\n")

cat("\nBIOLOGICAL TARGET SELECTION COMPLETED\n")