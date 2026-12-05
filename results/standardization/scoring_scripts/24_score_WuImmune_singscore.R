
library(Seurat)
library(Matrix)
library(singscore)

dir.create("results", showWarnings = FALSE)

cat("Loading WuImmune dataset...\n")

obj <- readRDS("data/WuImmune_reclustered.rds")

modules <- readRDS(
  "data/WuImmune_62_modules_available.rds"
)

expr <- GetAssayData(
  obj,
  assay = "RNA",
  layer = "data"
)

stopifnot(length(modules) == 62)
stopifnot(!anyDuplicated(colnames(expr)))
stopifnot(!anyDuplicated(names(modules)))

modules <- lapply(
  modules,
  function(g) intersect(g, rownames(expr))
)

stopifnot(all(lengths(modules) > 0))

cat("Genes:", nrow(expr), "\n")
cat("Cells:", ncol(expr), "\n")
cat("Modules:", length(modules), "\n")

scores <- matrix(
  NA_real_,
  nrow = ncol(expr),
  ncol = length(modules),
  dimnames = list(
    colnames(expr),
    names(modules)
  )
)

batch_size <- 128L

batches <- split(
  seq_len(ncol(expr)),
  ceiling(seq_len(ncol(expr)) / batch_size)
)

start_time <- Sys.time()

for (b in seq_along(batches)) {

  idx <- batches[[b]]

  batch_expr <- as.matrix(
    expr[, idx, drop = FALSE]
  )

  ranked <- singscore::rankGenes(
    batch_expr,
    tiesMethod = "average"
  )

  for (m in seq_along(modules)) {

    result <- singscore::simpleScore(
      rankData = ranked,
      upSet = modules[[m]],
      centerScore = TRUE
    )

    scores[idx, m] <- result$TotalScore
  }

  cat(
    "Batch", b, "of", length(batches),
    "| Cells completed:", max(idx), "\n"
  )
}

elapsed <- as.numeric(
  difftime(Sys.time(), start_time, units = "secs")
)

stopifnot(all(is.finite(scores)))

colnames(scores) <- paste0(
  "singscore__", colnames(scores)
)

output <- data.frame(
  cell_id = rownames(scores),
  scores,
  check.names = FALSE
)

saveRDS(
  output,
  "results/WuImmune_singscore_scores.rds"
)

write.csv(
  output,
  "results/WuImmune_singscore_scores.csv",
  row.names = FALSE
)

cat("\nScoring completed.\n")
cat("Cells:", nrow(output), "\n")
cat("Modules:", ncol(output) - 1, "\n")
cat("Runtime in seconds:", elapsed, "\n")
