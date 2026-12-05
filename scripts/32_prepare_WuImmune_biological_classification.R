
# ============================================================
# Script 32: Biological classification of 62 WuImmune modules
# ============================================================
#
# Objectives:
# 1. Prepare provisional biological classifications.
# 2. Combine classifications with module agreement results.
# 3. Examine module gene composition and overlap.
# 4. Identify modules requiring biological investigation.
#
# Original gene lists and scoring matrices remain unchanged.
# Biological classifications are provisional.
# ============================================================

options(stringsAsFactors = FALSE)

start_time <- Sys.time()

# ============================================================
# 1. Define input and output paths
# ============================================================

module_path <- "data/WuImmune_62_modules_available.rds"

input_dir <- "results/module_agreement"

output_dir <- "results/biological_classification"

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

needed <- c(
  file.path(
    input_dir,
    "WuImmune_module_agreement_celltype_major.csv"
  ),
  file.path(
    input_dir,
    "WuImmune_module_agreement_celltype_minor.csv"
  ),
  file.path(
    input_dir,
    "WuImmune_module_agreement_celltype_subset.csv"
  ),
  module_path
)

missing_files <- needed[!file.exists(needed)]

if (length(missing_files)) {
  stop(
    "Missing required files: ",
    paste(missing_files, collapse = ", ")
  )
}

# ============================================================
# 2. Load and verify the 62 gene modules
# ============================================================

cat("\nLoading gene modules...\n")

modules <- readRDS(module_path)

stopifnot(
  is.list(modules),
  !is.null(names(modules)),
  length(modules) == 62L
)

stopifnot(
  !anyDuplicated(names(modules)),
  all(vapply(modules, is.character, logical(1)))
)

cat("Total modules:", length(modules), "\n")

# ============================================================
# 3. Load agreement results from Script 31
# ============================================================

cat("\nLoading module agreement results...\n")

levels <- c(
  major = "Major",
  minor = "Minor",
  subset = "Subset"
)

agreement <- lapply(names(levels), function(level) {

  path <- file.path(
    input_dir,
    paste0(
      "WuImmune_module_agreement_celltype_",
      level,
      ".csv"
    )
  )

  dat <- read.csv(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  required <- c(
    "Module",
    "Methods_agreeing",
    "Consensus_cell_type",
    "Agreement_category"
  )

  if (!all(required %in% names(dat))) {
    stop("Missing columns in ", path)
  }

  if (
    nrow(dat) != 62L ||
    anyDuplicated(dat$Module) ||
    !setequal(dat$Module, names(modules))
  ) {
    stop("Invalid module entries in ", path)
  }

  dat
})

names(agreement) <- names(levels)

cat("All three annotation levels loaded successfully.\n")

# ============================================================
# 4. Provisional biological classification
# ============================================================
#
# Category 1: Cell identity/subtype
# Category 2: Functional cell state
# Category 3: Shared biological program
#
# These are proposed primary categories.
# Some modules may have secondary biological functions.
# Final classification requires manual and literature review.
# ============================================================

# ------------------------------------------------------------
# Category 1: Cell identity/subtype
# ------------------------------------------------------------

identity <- c(
  "Age_associated_B_module",
  "B_cell_identity_module",
  "C1Q_module",
  "CD3_module",
  "CD4_identity_module",
  "CD8_identity_module",
  "cDC1_identity_module",
  "cDC2_identity_module",
  "cDC3_identity_module",
  "Innate_NK_like_T_module",
  "LAMP3_DC_module",
  "MAIT_like_T_module",
  "Memory_B_cell_module",
  "Naive_B_cell_module",
  "pDC_identity_module",
  "Tissue_resident_macrophage_module",
  "Treg_module"
)

# ------------------------------------------------------------
# Category 2: Functional cell state
# ------------------------------------------------------------

state <- c(
  "Activated_B_cell_module",
  "Activated_migratory_DC_module",
  "CD39_IL18R_T_module",
  "Class_switch_module",
  "Early_dysfunction_module",
  "Effector_activation_module",
  "GC_dark_zone_module",
  "GC_light_zone_module",
  "HOBIT_tissue_adaptation_module",
  "Inflammatory_cDC3_module",
  "Inflammatory_monocyte_core_module",
  "Lipid_handling_DC_module",
  "Naive_memory_module",
  "NFkB_activated_DC_module",
  "pDC_IFN_producer_module",
  "Plasma_cell_differentiation_module",
  "Regulatory_B_module",
  "TCR_NFkB_activation_module",
  "Terminal_exhaustion_module",
  "Th1_effector_module",
  "Th2_module",
  "Tolerogenic_DC_module",
  "Tpex_stemlike_module",
  "Tph_B_help_module"
)

# ------------------------------------------------------------
# Category 3: Shared biological program
# ------------------------------------------------------------

shared <- c(
  "Adhesion_retention_egress_module",
  "Adhesion_stromal_interaction_module",
  "Antigen_cross_presentation_module",
  "Autophagy_lysosomal_module",
  "Chemokines_IFNG_module",
  "Cycling_centrosome_module",
  "Cytotoxic_module",
  "ECM_remodeling_migration_module",
  "Endocytic_uptake_module",
  "IFN_high_DC_module",
  "IFN_responsive_B_module",
  "IFN_stimulated_lymphocyte_module",
  "IFN_stimulated_module",
  "IL1B_inflammasome_effector_module",
  "Immediate_early_response_module",
  "Innate_sensing_regulation_module",
  "Metabolic_rewiring_module",
  "MHCII_antigen_presentation_module",
  "NFkB_feedback_response_module",
  "Proliferating_module",
  "S_phase_module"
)

# ============================================================
# 5. Verify classification coverage
# ============================================================

proposed <- c(
  setNames(
    rep("Cell identity/subtype", length(identity)),
    identity
  ),
  setNames(
    rep("Functional cell state", length(state)),
    state
  ),
  setNames(
    rep("Shared biological program", length(shared)),
    shared
  )
)

if (anyDuplicated(names(proposed))) {
  stop("Overlapping provisional classification lists")
}

if (!setequal(names(proposed), names(modules))) {
  stop(
    "Classification must cover all 62 modules exactly once.",
    "\nMissing: ",
    paste(
      setdiff(names(modules), names(proposed)),
      collapse = ", "
    ),
    "\nUnexpected: ",
    paste(
      setdiff(names(proposed), names(modules)),
      collapse = ", "
    )
  )
}

cat("\nPROVISIONAL BIOLOGICAL CLASSIFICATION\n")
cat("Cell identity/subtype:", length(identity), "\n")
cat("Functional cell state:", length(state), "\n")
cat("Shared biological program:", length(shared), "\n")
cat("Total classified:", length(proposed), "\n")

# ============================================================
# 6. Create the biological review table
# ============================================================

result <- data.frame(
  Module = names(modules),

  Module_size = vapply(
    modules,
    length,
    integer(1)
  ),

  Genes = vapply(
    modules,
    function(x) paste(x, collapse = "; "),
    character(1)
  ),

  Proposed_primary_category =
    unname(proposed[names(modules)]),

  Final_primary_category = "",

  Possible_secondary_category = "",

  Biological_review_status = "Needs manual review",

  Biological_interpretation_notes = "",

  Literature_or_evidence = "",

  stringsAsFactors = FALSE
)

# ============================================================
# 7. Add agreement results at all annotation levels
# ============================================================

for (level in names(levels)) {

  dat <- agreement[[level]]

  ix <- match(result$Module, dat$Module)

  prefix <- levels[[level]]

  result[[paste0(prefix, "_methods_agreeing")]] <-
    dat$Methods_agreeing[ix]

  result[[paste0(prefix, "_agreement_category")]] <-
    dat$Agreement_category[ix]

  result[[paste0(prefix, "_highest_scoring_population")]] <-
    dat$Consensus_cell_type[ix]
}

# ============================================================
# 8. Identify modules requiring priority biological review
# ============================================================
#
# These observations are investigation priorities.
# They are not evidence that the modules are incorrect.
# ============================================================

review_flags <- c(

  "Activated_B_cell_module" =
    "Minor winner is NK cells; activation genes are not B-specific",

  "Memory_B_cell_module" =
    "Minor winner is Plasmablasts; inspect IGHG1 and IGHA1 contributions",

  "Class_switch_module" =
    "Minor winner is Plasmablasts; inspect immunoglobulin and repair-gene contributions",

  "GC_light_zone_module" =
    "Minor winner is DCs; CD83/CD86/CD40/MYC may reflect APC activation",

  "IFN_responsive_B_module" =
    "Minor winner is DCs with 4/9 votes; genes are shared IFN-response markers",

  "IFN_high_DC_module" =
    "Minor winner is Macrophage; shares IFN genes with other modules",

  "Treg_module" =
    "Minor winner is Cycling T-cells but subset winner is FOXP3 Tregs",

  "Tph_B_help_module" =
    "Minor winner is Cycling T-cells but subset winner is CXCL13 Tfh",

  "CD8_identity_module" =
    "Minor winner is NKT cells; module mixes CD8A with cytotoxic genes",

  "pDC_identity_module" =
    "Compare pDC-specific subset winner with broad-lineage winner",

  "pDC_IFN_producer_module" =
    "Compare pDC-specific subset winner with broad-lineage winner",

  "TCR_NFkB_activation_module" =
    "Only 3/9 votes in minor annotation; no majority winner"
)

result$Priority_review_flag <- ifelse(
  result$Module %in% names(review_flags),
  unname(review_flags[result$Module]),
  ""
)

# ============================================================
# 9. Calculate pairwise module gene overlap
# ============================================================
#
# Jaccard similarity:
#
# Number of shared genes / Number of unique genes in both modules
#
# 0 = No overlap
# 1 = Identical gene sets
#
# Only pairs sharing at least one gene are retained.
# ============================================================

cat("\nCalculating module gene overlap...\n")

overlap_rows <- list()

k <- 0L

for (i in seq_len(length(modules) - 1L)) {

  for (j in seq.int(i + 1L, length(modules))) {

    genes_i <- unique(modules[[i]])

    genes_j <- unique(modules[[j]])

    common <- intersect(genes_i, genes_j)

    if (!length(common)) next

    union_size <- length(
      union(genes_i, genes_j)
    )

    k <- k + 1L

    overlap_rows[[k]] <- data.frame(

      Module_1 = names(modules)[i],

      Module_2 = names(modules)[j],

      Shared_genes_n = length(common),

      Jaccard = length(common) / union_size,

      Shared_genes = paste(
        common,
        collapse = "; "
      )
    )
  }
}

overlap <- do.call(rbind, overlap_rows)

overlap <- overlap[
  order(
    -overlap$Jaccard,
    -overlap$Shared_genes_n
  ),
]

rownames(overlap) <- NULL

# ============================================================
# 10. Compare biological categories and minor-level agreement
# ============================================================
#
# This is a preliminary descriptive comparison.
# No statistical significance test is performed.
# ============================================================

minor_summary <- as.data.frame(
  table(
    Proposed_category =
      result$Proposed_primary_category,

    Minor_agreement_category = factor(
      result$Minor_agreement_category,
      levels = c(
        "High",
        "Intermediate",
        "Lower"
      )
    )
  )
)

names(minor_summary)[3] <- "Number_of_modules"

cat("\nBIOLOGICAL CATEGORY VS MINOR AGREEMENT\n")

print(minor_summary)

# ============================================================
# 11. Save results
# ============================================================

cat("\nSaving results...\n")

# Complete biological review table

write.csv(
  result,
  file.path(
    output_dir,
    "WuImmune_62_module_biological_review.csv"
  ),
  row.names = FALSE
)

# Provisional biological category versus agreement

write.csv(
  minor_summary,
  file.path(
    output_dir,
    "WuImmune_provisional_category_vs_minor_agreement.csv"
  ),
  row.names = FALSE
)

# All module pairs sharing genes

write.csv(
  overlap,
  file.path(
    output_dir,
    "WuImmune_module_gene_overlap_pairs.csv"
  ),
  row.names = FALSE
)

# Module pairs with Jaccard similarity >= 0.25
# This is an exploratory screening threshold.

write.csv(
  overlap[overlap$Jaccard >= 0.25, ],
  file.path(
    output_dir,
    "WuImmune_high_overlap_module_pairs.csv"
  ),
  row.names = FALSE
)

# Modules requiring priority biological review

write.csv(
  result[nzchar(result$Priority_review_flag), ],
  file.path(
    output_dir,
    "WuImmune_priority_modules_for_biological_review.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 12. Final summary
# ============================================================

end_time <- Sys.time()

runtime <- as.numeric(
  difftime(
    end_time,
    start_time,
    units = "secs"
  )
)

cat("\n")
cat("====================================================\n")
cat("SCRIPT 32: FINAL SUMMARY\n")
cat("====================================================\n")

cat("Total modules:", nrow(result), "\n")

cat(
  "Cell identity/subtype:",
  length(identity),
  "\n"
)

cat(
  "Functional cell state:",
  length(state),
  "\n"
)

cat(
  "Shared biological program:",
  length(shared),
  "\n"
)

cat(
  "Module gene entries:",
  sum(result$Module_size),
  "\n"
)

cat(
  "Unique genes:",
  length(unique(unlist(modules, use.names = FALSE))),
  "\n"
)

cat(
  "Overlapping module pairs:",
  nrow(overlap),
  "\n"
)

cat(
  "High-overlap pairs (Jaccard >= 0.25):",
  sum(overlap$Jaccard >= 0.25),
  "\n"
)

cat(
  "Flagged modules:",
  sum(nzchar(result$Priority_review_flag)),
  "\n"
)

cat("Output CSV files: 5\n")

cat("Results saved in:", output_dir, "\n")

cat("Runtime:", round(runtime, 2), "seconds\n")

cat("\nAll biological categories are PROVISIONAL.\n")

cat("Manual gene and literature review is required.\n")

cat("No original data or module scores were modified.\n")

cat("\nScript 32 completed successfully.\n")
