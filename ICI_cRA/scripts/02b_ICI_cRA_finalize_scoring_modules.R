# ============================================================
# Script 02b: Finalize common scoring modules
# ============================================================

input_file <- "ICI_cRA/data/ICI_cRA_scoring_input.rds"

rdir <- "ICI_cRA/results/expression_preparation"
ddir <- "ICI_cRA/data"

input <- readRDS(input_file)

modules <- input$Modules

stopifnot(
  length(modules) == 62,
  !anyDuplicated(names(modules))
)

# Minimum three detected genes per module
minimum_genes <- 3

module_sizes <- lengths(modules)

keep <- module_sizes >= minimum_genes

final_modules <- modules[keep]

excluded_modules <- modules[!keep]

# Validate expected results
stopifnot(
  length(final_modules) == 61,
  identical(names(excluded_modules), "Th2_module"),
  all(lengths(final_modules) >= minimum_genes)
)

# Module selection summary
summary_table <- data.frame(
  Module = names(modules),
  Detected_genes = as.integer(module_sizes),
  Included = keep,
  Reason = ifelse(
    keep,
    "Sufficient detected genes",
    "Fewer than three detected genes"
  )
)

write.csv(
  summary_table,
  file.path(rdir, "Final_scoring_module_selection.csv"),
  row.names = FALSE
)

# Save final modules
saveRDS(
  final_modules,
  file.path(ddir, "ICI_cRA_final_61_modules.rds")
)

# Preserve excluded module for documentation
saveRDS(
  excluded_modules,
  file.path(ddir, "ICI_cRA_excluded_modules.rds")
)

# Update scoring input without overwriting original
input$Modules <- final_modules
input$Minimum_module_size <- min(lengths(final_modules))

input$Excluded_modules <- names(excluded_modules)

saveRDS(
  input,
  file.path(ddir, "ICI_cRA_final_scoring_input.rds")
)

# Document methodological decision
writeLines(
  c(
    "Original module library: 62 modules.",
    "Primary scoring library: 61 modules.",
    "Minimum requirement: three detected genes.",
    "Th2 excluded because only one of four genes was detected.",
    "The same 61 modules will be used across all four methods.",
    "Original module definitions remain unchanged.",
    "Existing SCT data layer retained as scoring input.",
    "No additional normalization performed."
  ),
  file.path(rdir, "Module_selection_notes.txt")
)

# Final summary
cat("\n===== FINAL SCORING MODULES =====\n")

cat("Original modules:", length(modules), "\n")
cat("Included modules:", length(final_modules), "\n")
cat("Excluded modules:", length(excluded_modules), "\n")

cat("\nExcluded module:\n")
print(excluded_modules)

cat("\nMinimum module size:",
    min(lengths(final_modules)), "\n")

cat("Maximum module size:",
    max(lengths(final_modules)), "\n")

cat("Cells:", input$Cells, "\n")
cat("Gene background:", input$Features, "\n")
cat("Methods:", length(input$Methods), "\n")

cat(
  "Expected total scores:",
  input$Cells *
    length(final_modules) *
    length(input$Methods),
  "\n"
)

cat("\nModule validation: PASS\n")
cat("\nFINAL SCORING MODULES PREPARED\n")