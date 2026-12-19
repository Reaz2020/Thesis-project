
# ============================================================
# Script 03: PBMCpedia cell selection
#
# Purpose:
# - Select populations comparable to WuImmune
# - Exclude high mitochondrial flagged cells
# - Perform balanced stratified random sampling
# - Select 10,000 cells
# - Preserve original cell IDs and annotations
# - No expression matrix extraction yet
# ============================================================

suppressPackageStartupMessages({
  library(rhdf5)
})

# 1. File paths

data_file <- paste0(
  "PBMCpedia/data/",
  "pbmcpedia-v20250925-complete.h5ad"
)

results_dir <- "PBMCpedia/results/cell_selection"

dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(file.exists(data_file))

cat("\n===== PBMCPEDIA CELL SELECTION =====\n")

# 2. Reproducible random seed

set.seed(42)

cells_per_population <- 1250

# 3. Read categorical annotations

read_annotation <- function(level) {

  path <- paste0("/obs/", level)

  categories <- h5read(
    data_file,
    paste0(path, "/categories")
  )

  codes <- h5read(
    data_file,
    paste0(path, "/codes")
  )

  labels <- rep(NA_character_, length(codes))

  valid <- !is.na(codes) &
    codes >= 0 &
    codes < length(categories)

  labels[valid] <- categories[codes[valid] + 1]

  labels
}

level0 <- read_annotation("AIFI_L0")
level2 <- read_annotation("AIFI_L2_name")

stopifnot(
  length(level0) == 4293193,
  length(level2) == 4293193
)

cat("Original cells:", length(level2), "\n")

# 4. Define comparable immune populations

populations <- list(

  CD4_T_cells = c(
    "Naive CD4 T cell",
    "Memory CD4 T cell",
    "Treg"
  ),

  CD8_T_cells = c(
    "Naive CD8 T cell",
    "Memory CD8 T cell"
  ),

  Memory_B_cells = "Memory B cell",

  Naive_B_cells = "Naive B cell",

  Monocytes = c(
    "CD14 monocyte",
    "CD16 monocyte",
    "Intermediate monocyte"
  ),

  NK_cells = c(
    "CD56dim NK cell",
    "CD56bright NK cell",
    "Proliferating NK cell"
  ),

  Cycling_T_cells = "Proliferating T cell",

  Dendritic_cells = c(
    "cDC1",
    "cDC2",
    "pDC"
  )
)

stopifnot(
  !anyDuplicated(unlist(populations)),
  all(unlist(populations) %in% unique(level2))
)

# 5. Exclude high mitochondrial flagged cells
# Dataset spelling: "High Hitochondrial"

quality_keep <- !is.na(level0) &
  level0 != "High Hitochondrial"

cat(
  "Excluded high mitochondrial cells:",
  sum(level0 == "High Hitochondrial", na.rm = TRUE),
  "\n"
)

# 6. Stratified random sampling

selected_list <- list()
summary_list <- list()

for (population in names(populations)) {

  eligible <- which(
    level2 %in% populations[[population]] &
      quality_keep
  )

  if (length(eligible) < cells_per_population) {

    stop(
      paste("Insufficient cells for", population)
    )
  }

  selected <- sample(
    eligible,
    size = cells_per_population,
    replace = FALSE
  )

  selected_list[[population]] <- data.frame(
    Cell_index = selected,
    Population = population,
    AIFI_L2_name = level2[selected]
  )

  summary_list[[population]] <- data.frame(
    Population = population,
    Eligible_cells = length(eligible),
    Selected_cells = length(selected)
  )

  cat(
    population,
    "| Eligible:", length(eligible),
    "| Selected:", length(selected),
    "\n"
  )
}

# 7. Combine selected cells

selected_cells <- do.call(
  rbind,
  selected_list
)

selected_cells <- selected_cells[
  order(selected_cells$Cell_index),
]

rownames(selected_cells) <- NULL

# 8. Retrieve original cell identifiers using Python

writeLines(
  as.character(selected_cells$Cell_index),
  file.path(results_dir, "selected_cell_indices.txt")
)

status <- system2(
  path.expand("~/.venvs/pbmcpedia/bin/python3"),
  "PBMCpedia/scripts/03_read_cell_ids.py"
)

stopifnot(status == 0L)

selected_cells$Cell_ID <- readLines(
  file.path(results_dir, "selected_cell_ids.txt")
)

cat("Cell identifiers retrieved successfully\n")

# 9. Validate selection

stopifnot(
  nrow(selected_cells) == 10000,
  !anyDuplicated(selected_cells$Cell_index),
  !anyDuplicated(selected_cells$Cell_ID),
  !anyNA(selected_cells$Cell_ID),
  all(nzchar(selected_cells$Cell_ID)),
  all(table(selected_cells$Population) == 1250)
)

# 10. Population summaries

selection_summary <- do.call(
  rbind,
  summary_list
)

rownames(selection_summary) <- NULL

cat("\n===== POPULATION SELECTION SUMMARY =====\n")

print(selection_summary, row.names = FALSE)

cat("\n===== DETAILED CELL ANNOTATIONS =====\n")

print(
  table(selected_cells$AIFI_L2_name)
)

cat(
  "\nTotal eligible cells:",
  sum(selection_summary$Eligible_cells),
  "\n"
)

cat(
  "Total selected cells:",
  nrow(selected_cells),
  "\n"
)

# 11. Save results

write.csv(
  selected_cells,
  file.path(
    results_dir,
    "PBMCpedia_selected_cells.csv"
  ),
  row.names = FALSE
)

write.csv(
  selection_summary,
  file.path(
    results_dir,
    "PBMCpedia_selection_summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  as.data.frame(
    table(selected_cells$AIFI_L2_name)
  ),
  file.path(
    results_dir,
    "PBMCpedia_selected_subtypes.csv"
  ),
  row.names = FALSE
)

saveRDS(
  selected_cells,
  "PBMCpedia/data/PBMCpedia_selected_10000_cells.rds"
)

# 12. Save methodological information

writeLines(
  c(
    "Balanced stratified random sampling",
    "Random seed: 42",
    "Eight comparable immune populations",
    "1250 cells per population",
    "Total selected cells: 10000",
    "Sampling without replacement",
    "High mitochondrial flagged cells excluded",
    "Original cell identifiers preserved",
    "Cell indices use R 1-based indexing",
    "No expression features removed",
    "No donor-level analysis performed",
    "No expression matrix loaded"
  ),
  file.path(
    results_dir,
    "methodological_notes.txt"
  )
)

h5closeAll()

cat("\n============================================\n")
cat("CELL SELECTION COMPLETED\n")
cat("============================================\n")
