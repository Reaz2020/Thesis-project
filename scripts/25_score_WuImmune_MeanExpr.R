
library(Seurat)
library(Matrix)

dir.create("results", showWarnings = FALSE)

obj <- readRDS(
  "data/WuImmune_reclustered.rds"
)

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

scores <- matrix(
  NA_real_,
  nrow = ncol(expr),
  ncol = length(modules),
  dimnames = list(
    colnames(expr),
    names(modules)
  )
)

start_time <- Sys.time()

for (m in seq_along(modules)) {

  genes <- intersect(
    modules[[m]],
    rownames(expr)
  )

  if (length(genes) == 0) {
    stop("No available genes: ", names(modules)[m])
  }

  scores[, m] <- Matrix::colMeans(
    expr[genes, , drop = FALSE]
  )

  cat(
    "Module", m, "of", length(modules),
    "-", names(modules)[m], "\n"
  )
}

elapsed <- as.numeric(
  difftime(Sys.time(), start_time, units = "secs")
)

stopifnot(all(is.finite(scores)))

colnames(scores) <- paste0(
  "MeanExpr__", colnames(scores)
)

output <- data.frame(
  cell_id = rownames(scores),
  scores,
  check.names = FALSE
)

saveRDS(
  output,
  "results/WuImmune_MeanExpr_scores.rds"
)

write.csv(
  output,
  "results/WuImmune_MeanExpr_scores.csv",
  row.names = FALSE
)

cat("\nScoring completed.\n")
cat("Cells:", nrow(output), "\n")
cat("Modules:", ncol(output) - 1, "\n")
cat("Runtime in seconds:", elapsed, "\n")
