# ============================================================
# Script 05: ICI_cRA singscore
# 7,788 cells x 61 gene modules
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(singscore)
})

start <- Sys.time()

set.seed(123)

rdir <- "ICI_cRA/results"

# ============================================================
# 1. Load finalized scoring input
# ============================================================

input <- readRDS(
  "ICI_cRA/data/ICI_cRA_final_scoring_input.rds"
)

modules <- input$Modules

stopifnot(
  length(modules) == 61,
  all(lengths(modules) >= 3),
  !"Th2_module" %in% names(modules)
)

# ============================================================
# 2. Load joint dataset
# ============================================================

env <- new.env()

load(input$Source_file, envir = env)

obj <- get(input$Object_name, envir = env)

expr <- LayerData(
  obj,
  assay = input$Assay,
  layer = input$Layer
)

stopifnot(
  nrow(expr) == 14559,
  ncol(expr) == 7788,
  identical(rownames(expr), input$Gene_background),
  !anyDuplicated(colnames(expr)),
  all(is.finite(expr@x)),
  all(expr@x >= 0),
  all(unlist(modules) %in% rownames(expr))
)

cell_ids <- colnames(expr)

rm(obj, env)
invisible(gc())

cat("\n===== ICI_cRA SINGSCORE =====\n")

cat("Cells:", ncol(expr), "\n")
cat("Gene features:", nrow(expr), "\n")
cat("Modules:", length(modules), "\n")

cat(
  "singscore version:",
  as.character(packageVersion("singscore")),
  "\n"
)

cat("Random seed: 123\n")

# ============================================================
# 3. Rank genes within each cell
# ============================================================

scoring_start <- Sys.time()

cat("\nRanking genes within each cell...\n")

rank_data <- singscore::rankGenes(
  as.matrix(expr),
  tiesMethod = "average"
)

stopifnot(
  identical(dim(rank_data), dim(expr)),
  identical(rownames(rank_data), rownames(expr)),
  identical(colnames(rank_data), cell_ids),
  all(is.finite(rank_data))
)

cat("Gene ranking validation: PASS\n")

# ============================================================
# 4. Initialize score matrix
# ============================================================

scores <- matrix(
  NA_real_,
  nrow = length(cell_ids),
  ncol = length(modules),
  dimnames = list(
    cell_ids,
    names(modules)
  )
)

# ============================================================
# 5. Calculate module scores
# ============================================================

cat("\nStarting singscore calculations...\n")

for (i in seq_along(modules)) {

  mod <- names(modules)[i]

  result <- singscore::simpleScore(
    rankData = rank_data,
    upSet = modules[[mod]],
    centerScore = TRUE,
    knownDirection = TRUE
  )

  stopifnot(
    "TotalScore" %in% colnames(result),
    nrow(result) == length(cell_ids),
    !anyDuplicated(rownames(result)),
    setequal(rownames(result), cell_ids)
  )

  scores[, mod] <- result[
    cell_ids,
    "TotalScore"
  ]

  cat(
    "Completed:",
    i, "/", length(modules),
    "|", mod, "\n"
  )
}

scoring_runtime <- as.numeric(
  difftime(
    Sys.time(),
    scoring_start,
    units = "secs"
  )
)

rm(rank_data)
invisible(gc())

# ============================================================
# 6. Validate scores
# ============================================================

stopifnot(
  nrow(scores) == 7788,
  ncol(scores) == 61,
  identical(rownames(scores), cell_ids),
  identical(colnames(scores), names(modules)),
  all(is.finite(scores))
)

module_sd <- apply(scores, 2, sd)

constant_modules <- sum(module_sd == 0)

quality <- data.frame(
  Module = colnames(scores),
  Genes = lengths(modules),
  Minimum = apply(scores, 2, min),
  Maximum = apply(scores, 2, max),
  Mean = colMeans(scores),
  SD = module_sd,
  Missing = colSums(is.na(scores)),
  Infinite = colSums(is.infinite(scores))
)

write.csv(
  quality,
  file.path(
    rdir,
    "ICI_cRA_singscore_quality_report.csv"
  ),
  row.names = FALSE
)

stopifnot(constant_modules == 0)

cat("\nScore quality validation: PASS\n")

# ============================================================
# 7. Save scores
# ============================================================

colnames(scores) <- paste0(
  "singscore__",
  colnames(scores)
)

output <- data.frame(
  cell_id = cell_ids,
  scores,
  check.names = FALSE,
  row.names = NULL
)

saveRDS(
  output,
  file.path(
    rdir,
    "ICI_cRA_singscore_scores.rds"
  )
)

write.csv(
  output,
  file.path(
    rdir,
    "ICI_cRA_singscore_scores.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 8. Save parameters
# ============================================================

parameters <- data.frame(
  Method = "singscore",
  Version = as.character(packageVersion("singscore")),
  Assay = input$Assay,
  Layer = input$Layer,
  Cells = nrow(scores),
  Gene_background = nrow(expr),
  Modules = ncol(scores),
  Seed = 123,
  Ties_method = "average",
  Center_score = TRUE,
  Known_direction = TRUE,
  Scoring_runtime_seconds = scoring_runtime
)

write.csv(
  parameters,
  file.path(
    rdir,
    "ICI_cRA_singscore_parameters.csv"
  ),
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = file.path(
    rdir,
    "ICI_cRA_singscore_sessionInfo.txt"
  )
)

# ============================================================
# 9. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat("Cells:", nrow(scores), "\n")
cat("Modules:", ncol(scores), "\n")
cat("Total scores:", length(scores), "\n")
cat("Missing scores:", sum(is.na(scores)), "\n")
cat("Infinite scores:", sum(is.infinite(scores)), "\n")
cat("Constant modules:", constant_modules, "\n")
cat("Minimum score:", min(scores), "\n")
cat("Maximum score:", max(scores), "\n")

cat(
  "Scoring runtime:",
  scoring_runtime,
  "seconds\n"
)

cat(
  "Total runtime:",
  as.numeric(
    difftime(Sys.time(), start, units = "secs")
  ),
  "seconds\n"
)

cat("\nSINGSCORE SCORING COMPLETED\n")