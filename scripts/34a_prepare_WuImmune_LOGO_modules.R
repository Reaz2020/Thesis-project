
# ============================================================
# Script 34a: Prepare WuImmune leave-one-gene-out modules
# ============================================================

start_time <- Sys.time()

# 1. Input and output paths

input_file <- "data/WuImmune_62_modules_available.rds"

output_dir <- "results/LOGO"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# 2. Load original modules

stopifnot(file.exists(input_file))

modules <- readRDS(input_file)

stopifnot(
  is.list(modules),
  length(modules) == 62,
  !is.null(names(modules)),
  !anyDuplicated(names(modules))
)

cat("Original modules loaded:", length(modules), "\n")

# 3. Select priority modules and biological reference

selected_modules <- c(
  "Cytotoxic_module",
  "Plasma_cell_differentiation_module",
  "Memory_B_cell_module",
  "Class_switch_module",
  "IFN_high_DC_module",
  "IFN_responsive_B_module",
  "IFN_stimulated_lymphocyte_module",
  "IFN_stimulated_module",
  "B_cell_identity_module"
)

# Verify that all selected modules exist

missing_modules <- setdiff(
  selected_modules,
  names(modules)
)

if (length(missing_modules) > 0) {
  stop(
    "Missing modules: ",
    paste(missing_modules, collapse = ", ")
  )
}

original_selected <- modules[selected_modules]

# Validate selected gene lists

for (module_name in selected_modules) {

  genes <- original_selected[[module_name]]

  stopifnot(
    is.character(genes),
    length(genes) >= 2,
    !anyNA(genes),
    all(nzchar(trimws(genes))),
    !anyDuplicated(genes)
  )
}

# 4. Display original gene composition

cat("\n===== SELECTED ORIGINAL MODULES =====\n")

for (module_name in selected_modules) {

  genes <- original_selected[[module_name]]

  cat(
    "\n", module_name,
    "\nNumber of genes:", length(genes),
    "\nGenes:", paste(genes, collapse = ", "),
    "\n"
  )
}

# 5. Generate leave-one-gene-out modules

logo_modules <- list()

manifest_rows <- list()

counter <- 1

for (module_name in selected_modules) {

  original_genes <- original_selected[[module_name]]

  for (removed_gene in original_genes) {

    remaining_genes <- setdiff(
      original_genes,
      removed_gene
    )

    logo_name <- paste0(
      module_name,
      "__LOGO__",
      removed_gene
    )

    # Verify that exactly one gene was removed

    stopifnot(
      length(remaining_genes) ==
        length(original_genes) - 1,
      !removed_gene %in% remaining_genes,
      all(remaining_genes %in% original_genes)
    )

    logo_modules[[logo_name]] <- remaining_genes

    manifest_rows[[counter]] <- data.frame(
      Original_module = module_name,
      LOGO_module = logo_name,
      Removed_gene = removed_gene,
      Original_size = length(original_genes),
      LOGO_size = length(remaining_genes),
      Original_genes = paste(
        original_genes,
        collapse = ";"
      ),
      Remaining_genes = paste(
        remaining_genes,
        collapse = ";"
      ),
      Module_role = ifelse(
        module_name == "B_cell_identity_module",
        "Biological reference",
        "Priority investigation"
      ),
      stringsAsFactors = FALSE
    )

    counter <- counter + 1
  }
}

logo_manifest <- do.call(
  rbind,
  manifest_rows
)

# 6. Verify all generated modules

expected_logo_count <- sum(
  lengths(original_selected)
)

stopifnot(
  length(logo_modules) == expected_logo_count,
  nrow(logo_manifest) == expected_logo_count,
  !anyDuplicated(names(logo_modules)),
  identical(
    names(logo_modules),
    logo_manifest$LOGO_module
  ),
  all(
    logo_manifest$Original_size -
      logo_manifest$LOGO_size == 1
  )
)

# 7. Prepare Cytotoxic pilot

pilot_original <- original_selected[
  "Cytotoxic_module"
]

pilot_names <- logo_manifest$LOGO_module[
  logo_manifest$Original_module ==
    "Cytotoxic_module"
]

pilot_logo <- logo_modules[pilot_names]

pilot_signatures <- c(
  pilot_original,
  pilot_logo
)

# 8. Prepare complete signature collection

all_signatures <- c(
  original_selected,
  logo_modules
)

stopifnot(
  !anyDuplicated(names(all_signatures))
)

# 9. Summarize computational requirements

number_of_methods <- 9
number_of_cells <- 50063

summary_table <- data.frame(
  Module = selected_modules,
  Original_size = as.integer(
    lengths(original_selected)
  ),
  LOGO_variants = as.integer(
    lengths(original_selected)
  ),
  stringsAsFactors = FALSE
)

summary_table$New_score_vectors <-
  summary_table$LOGO_variants *
  number_of_methods

summary_table$New_cell_scores <-
  summary_table$New_score_vectors *
  number_of_cells

# 10. Save original and LOGO definitions

saveRDS(
  original_selected,
  file.path(
    output_dir,
    "WuImmune_LOGO_original_selected_modules.rds"
  )
)

saveRDS(
  logo_modules,
  file.path(
    output_dir,
    "WuImmune_LOGO_modified_modules.rds"
  )
)

saveRDS(
  all_signatures,
  file.path(
    output_dir,
    "WuImmune_LOGO_all_signatures.rds"
  )
)

saveRDS(
  pilot_signatures,
  file.path(
    output_dir,
    "WuImmune_LOGO_Cytotoxic_pilot.rds"
  )
)

write.csv(
  logo_manifest,
  file.path(
    output_dir,
    "WuImmune_LOGO_module_manifest.csv"
  ),
  row.names = FALSE
)

write.csv(
  summary_table,
  file.path(
    output_dir,
    "WuImmune_LOGO_preparation_summary.csv"
  ),
  row.names = FALSE
)

# 11. Print final results

cat("\n===== LOGO PREPARATION SUMMARY =====\n")

print(summary_table, row.names = FALSE)

cat(
  "\nSelected original modules:",
  length(original_selected),
  "\n"
)

cat(
  "Generated LOGO modules:",
  length(logo_modules),
  "\n"
)

cat(
  "Total signatures including originals:",
  length(all_signatures),
  "\n"
)

cat(
  "Cytotoxic pilot LOGO variants:",
  length(pilot_logo),
  "\n"
)

cat(
  "Cytotoxic pilot signatures including original:",
  length(pilot_signatures),
  "\n"
)

cat(
  "Total new LOGO score vectors for nine methods:",
  sum(summary_table$New_score_vectors),
  "\n"
)

cat(
  "Total new individual cell scores:",
  format(
    sum(summary_table$New_cell_scores),
    scientific = FALSE,
    big.mark = ","
  ),
  "\n"
)

cat("\nAll LOGO definition checks: PASS\n")

cat("Original module file unchanged.\n")
cat("Original scoring results unchanged.\n")
cat("No module scores recalculated.\n")

cat("\nOutput directory:", output_dir, "\n")

cat(
  "\nRuntime:",
  round(
    as.numeric(
      difftime(
        Sys.time(),
        start_time,
        units = "secs"
      )
    ),
    2
  ),
  "seconds\n"
)

cat("\nScript 34a completed successfully.\n")
