
# ============================================================
# Script 34b_01: Cytotoxic LOGO pilot using MeanExpr
# Dataset: WuImmune
# ============================================================

library(Seurat)
library(Matrix)

start_time <- Sys.time()

# 1. Input and output paths

output_dir <- "results/LOGO/pilot"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# 2. Load original dataset

obj <- readRDS(
  "data/WuImmune_reclustered.rds"
)

expr <- GetAssayData(
  obj,
  assay = "RNA",
  layer = "data"
)

# 3. Load Cytotoxic pilot signatures

modules <- readRDS(
  "results/LOGO/WuImmune_LOGO_Cytotoxic_pilot.rds"
)

# Load original module definitions

original_modules <- readRDS(
  "data/WuImmune_62_modules_available.rds"
)

original_name <- "Cytotoxic_module"

# 4. Validate inputs

stopifnot(
  ncol(expr) == 50063,
  nrow(expr) == 29733,
  length(modules) == 9,
  !anyDuplicated(colnames(expr)),
  !anyDuplicated(names(modules)),
  original_name %in% names(modules),
  identical(
    modules[[original_name]],
    original_modules[[original_name]]
  ),
  length(modules[[original_name]]) == 8
)

missing_genes <- setdiff(
  unique(unlist(modules, use.names = FALSE)),
  rownames(expr)
)

stopifnot(length(missing_genes) == 0)

logo_names <- setdiff(
  names(modules),
  original_name
)

stopifnot(
  length(logo_names) == 8,
  all(lengths(modules[logo_names]) == 7)
)

# Verify each LOGO variant

removed_genes <- vapply(
  logo_names,
  function(module_name) {

    remaining <- modules[[module_name]]

    removed <- setdiff(
      modules[[original_name]],
      remaining
    )

    stopifnot(
      length(removed) == 1,
      !anyDuplicated(remaining),
      all(remaining %in% modules[[original_name]]),
      identical(
        module_name,
        paste0(original_name, "__LOGO__", removed)
      )
    )

    removed
  },
  character(1)
)

stopifnot(
  setequal(
    removed_genes,
    modules[[original_name]]
  )
)

cat("Input checks: PASS\n")
cat("Cells:", ncol(expr), "\n")
cat("Genes:", nrow(expr), "\n")
cat("Pilot signatures:", length(modules), "\n")

# 5. Calculate MeanExpr scores
# Same calculation as original Script 25

scores <- matrix(
  NA_real_,
  nrow = ncol(expr),
  ncol = length(modules),
  dimnames = list(
    colnames(expr),
    names(modules)
  )
)

scoring_start <- Sys.time()

for (m in seq_along(modules)) {

  genes <- intersect(
    modules[[m]],
    rownames(expr)
  )

  scores[, m] <- Matrix::colMeans(
    expr[genes, , drop = FALSE]
  )

  cat(
    "Scored", m, "of", length(modules),
    "-", names(modules)[m], "\n"
  )
}

scoring_time <- as.numeric(
  difftime(
    Sys.time(),
    scoring_start,
    units = "secs"
  )
)

stopifnot(all(is.finite(scores)))

# 6. Load previously saved MeanExpr scores

original_scores <- readRDS(
  "results/WuImmune_MeanExpr_scores.rds"
)

original_column <- paste0(
  "MeanExpr__",
  original_name
)

stopifnot(
  "cell_id" %in% names(original_scores),
  original_column %in% names(original_scores),
  !anyDuplicated(original_scores$cell_id),
  nrow(original_scores) == ncol(expr),
  setequal(
    original_scores$cell_id,
    colnames(expr)
  )
)

# Align cells before comparison

cell_index <- match(
  rownames(scores),
  original_scores$cell_id
)

stopifnot(!anyNA(cell_index))

# Corrected syntax

saved_original <- original_scores[[original_column]][cell_index]

recalculated_original <- scores[, original_name]

stopifnot(
  all(is.finite(saved_original)),
  sd(saved_original) > 0
)

# 7. Check original score reproducibility

max_difference <- max(
  abs(
    saved_original -
      recalculated_original
  )
)

original_spearman <- cor(
  saved_original,
  recalculated_original,
  method = "spearman"
)

original_pearson <- cor(
  saved_original,
  recalculated_original,
  method = "pearson"
)

tolerance <- 1e-10

reproducibility_pass <-
  max_difference <= tolerance

cat("\n===== ORIGINAL SCORE VERIFICATION =====\n")

cat(
  "Maximum absolute difference:",
  max_difference, "\n"
)

cat("Spearman:", original_spearman, "\n")
cat("Pearson:", original_pearson, "\n")

cat(
  "Reproducibility:",
  ifelse(reproducibility_pass, "PASS", "FAIL"),
  "\n"
)

verification <- data.frame(
  Method = "MeanExpr",
  Module = original_name,
  Cells = nrow(scores),
  Maximum_absolute_difference = max_difference,
  Spearman = original_spearman,
  Pearson = original_pearson,
  Tolerance = tolerance,
  Reproducibility = ifelse(
    reproducibility_pass,
    "PASS",
    "FAIL"
  )
)

write.csv(
  verification,
  file.path(
    output_dir,
    "WuImmune_LOGO_MeanExpr_verification.csv"
  ),
  row.names = FALSE
)

if (!reproducibility_pass) {
  stop(
    "Original score verification failed. ",
    "Investigate before continuing."
  )
}

# 8. Preliminary LOGO comparison

comparison_rows <- lapply(
  logo_names,
  function(module_name) {

    modified <- scores[, module_name]

    difference <- modified -
      recalculated_original

    data.frame(
      Method = "MeanExpr",
      Original_module = original_name,
      LOGO_module = module_name,
      Removed_gene = unname(
        removed_genes[module_name]
      ),
      Spearman = cor(
        recalculated_original,
        modified,
        method = "spearman"
      ),
      Pearson = cor(
        recalculated_original,
        modified,
        method = "pearson"
      ),
      Mean_signed_change = mean(difference),
      Mean_absolute_change = mean(
        abs(difference)
      ),
      RMSE = sqrt(mean(difference^2)),
      stringsAsFactors = FALSE
    )
  }
)

comparison <- do.call(
  rbind,
  comparison_rows
)

# Sort by lowest Spearman correlation

comparison <- comparison[
  order(comparison$Spearman),
]

# 9. Save scores

colnames(scores) <- paste0(
  "MeanExpr__",
  colnames(scores)
)

output <- data.frame(
  cell_id = rownames(scores),
  scores,
  check.names = FALSE
)

saveRDS(
  output,
  file.path(
    output_dir,
    "WuImmune_LOGO_MeanExpr_scores.rds"
  )
)

write.csv(
  output,
  file.path(
    output_dir,
    "WuImmune_LOGO_MeanExpr_scores.csv"
  ),
  row.names = FALSE
)

write.csv(
  comparison,
  file.path(
    output_dir,
    "WuImmune_LOGO_MeanExpr_comparison.csv"
  ),
  row.names = FALSE
)

# 10. Print preliminary results

cat("\n===== LOGO COMPARISON =====\n")

print(
  comparison[
    , c(
      "Removed_gene",
      "Spearman",
      "Pearson",
      "Mean_signed_change",
      "Mean_absolute_change",
      "RMSE"
    )
  ],
  row.names = FALSE
)

# 11. Runtime and final summary

total_time <- as.numeric(
  difftime(
    Sys.time(),
    start_time,
    units = "secs"
  )
)

runtime <- data.frame(
  Method = "MeanExpr",
  Cells = nrow(output),
  Original_signatures = 1,
  LOGO_signatures = 8,
  Scoring_seconds = scoring_time,
  Total_seconds = total_time
)

write.csv(
  runtime,
  file.path(
    output_dir,
    "WuImmune_LOGO_MeanExpr_runtime.csv"
  ),
  row.names = FALSE
)

cat("\n===== FINAL SUMMARY =====\n")
cat("Method: MeanExpr\n")
cat("Cells:", nrow(output), "\n")
cat("Original signatures: 1\n")
cat("LOGO signatures: 8\n")
cat("Total score vectors: 9\n")
cat("New LOGO scores:", nrow(output) * 8, "\n")
cat("Scoring runtime:", scoring_time, "seconds\n")
cat("Total runtime:", total_time, "seconds\n")
cat("Original score files unchanged.\n")
cat("Output directory:", output_dir, "\n")

cat("\nScript 34b_01 completed successfully.\n")
