library(Seurat)
library(Matrix)
library(singscore)

set.seed(123)
start_time <- Sys.time()

# Load dataset and modules

obj <- readRDS("cRA_full/data/cRA_all_324genes.rds")

modules <- readRDS(
  "cRA_full/data/cRA_modules_final.rds"
)

expr <- LayerData(
  obj,
  assay = "RNA",
  layer = "data"
)

cat("\n===== cRA SINGSCORE SCORING =====\n")

cat("Cells:", ncol(expr), "\n")
cat("Genes:", nrow(expr), "\n")
cat("Modules:", length(modules), "\n")

cat("singscore version:",
    as.character(packageVersion("singscore")), "\n")

# Validate input

stopifnot(
  ncol(expr) == 96857,
  nrow(expr) == 324,
  length(modules) == 62,
  all(unlist(modules) %in% rownames(expr)),
  all(lengths(modules) >= 3)
)

cat("Input validation: PASS\n")

rm(obj)
gc()

# Scoring parameters

cat("\n===== SCORING PARAMETERS =====\n")

cat("Assay: RNA\n")
cat("Layer: data\n")
cat("Gene background:", nrow(expr), "\n")
cat("Ranking ties method: average\n")
cat("centerScore: TRUE\n")
cat("knownDirection: TRUE\n")
cat("Random seed: 123\n")

# Rank genes

score_start <- Sys.time()

cat("\nRanking genes within each cell...\n")

ranked <- singscore::rankGenes(
  as.matrix(expr),
  tiesMethod = "average"
)

stopifnot(
  identical(dim(ranked), dim(expr)),
  identical(dimnames(ranked), dimnames(expr))
)

cat("Gene ranking validation: PASS\n")

# Initialize score matrix

scores <- matrix(
  NA_real_,
  nrow = ncol(expr),
  ncol = length(modules),
  dimnames = list(
    colnames(expr),
    names(modules)
  )
)

# Score each module

cat("\nStarting singscore scoring...\n")

for (i in seq_along(modules)) {

  nm <- names(modules)[i]

  result <- singscore::simpleScore(
    rankData = ranked,
    upSet = modules[[nm]],
    centerScore = TRUE,
    knownDirection = TRUE
  )

  stopifnot(
    "TotalScore" %in% colnames(result),
    setequal(rownames(result), colnames(expr))
  )

  scores[, nm] <- result[
    colnames(expr),
    "TotalScore"
  ]

  cat(
    "Completed", i, "/", length(modules),
    ":", nm, "\n"
  )
}

score_runtime <- as.numeric(
  difftime(Sys.time(), score_start, units = "secs")
)

# Validate score matrix

missing <- sum(is.na(scores))
infinite <- sum(is.infinite(scores))
constant <- sum(apply(scores, 2, sd) == 0)

stopifnot(
  nrow(scores) == 96857,
  ncol(scores) == 62,
  identical(rownames(scores), colnames(expr)),
  identical(colnames(scores), names(modules)),
  missing == 0,
  infinite == 0,
  constant == 0
)

cat("Score quality validation: PASS\n")

# Save results

dir.create(
  "cRA_full/results/module_scores",
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  scores,
  "cRA_full/results/module_scores/cRA_singscore_scores.rds"
)

# Save scoring parameters

parameters <- data.frame(
  Method = "singscore",
  Assay = "RNA",
  Layer = "data",
  Cells = nrow(scores),
  Modules = ncol(scores),
  Background_genes = nrow(expr),
  Ties_method = "average",
  Center_score = TRUE,
  Known_direction = TRUE,
  Seed = 123,
  Scoring_runtime_seconds = score_runtime,
  Package_version = as.character(
    packageVersion("singscore")
  )
)

write.csv(
  parameters,
  "cRA_full/results/module_scores/cRA_singscore_parameters.csv",
  row.names = FALSE
)

# Final summary

cat("\n===== FINAL SUMMARY =====\n")

cat("Cells:", nrow(scores), "\n")
cat("Modules:", ncol(scores), "\n")
cat("Total scores:", length(scores), "\n")
cat("Missing scores:", missing, "\n")
cat("Infinite scores:", infinite, "\n")
cat("Constant modules:", constant, "\n")
cat("Minimum score:", min(scores), "\n")
cat("Maximum score:", max(scores), "\n")

cat("Scoring runtime:",
    score_runtime, "seconds\n")

cat("Total runtime:",
    as.numeric(
      difftime(Sys.time(), start_time, units = "secs")
    ), "seconds\n")

cat("\nSINGSCORE SCORING COMPLETED\n")