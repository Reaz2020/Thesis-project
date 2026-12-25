
library(Seurat)
library(Matrix)

obj <- readRDS("cRA_full/data/cRA_all_324genes.rds")
modules <- readRDS("cRA_full/data/cRA_modules_final.rds")

counts <- LayerData(obj, assay = "RNA", layer = "counts")
expr <- LayerData(obj, assay = "RNA", layer = "data")

cat("\n===== INPUT VALIDATION =====\n")

stopifnot(
  identical(dimnames(counts), dimnames(expr)),
  all(unlist(modules) %in% rownames(expr)),
  length(modules) == 62
)

cat("Cells:", ncol(expr), "\n")
cat("Genes:", nrow(expr), "\n")
cat("Modules:", length(modules), "\n")

cat("\n===== EXPRESSION QUALITY =====\n")

cat("Non-finite values:", sum(!is.finite(expr)), "\n")
cat("Negative values:", sum(expr < 0), "\n")
cat("Zero-expression cells:",
    sum(Matrix::colSums(expr > 0) == 0), "\n")

cat("\n===== NORMALIZATION CHECK =====\n")

set.seed(123)
idx <- sample(seq_len(ncol(expr)), 1000)

raw <- as.matrix(counts[, idx])
observed <- as.matrix(expr[, idx])

compare <- function(label, predicted) {
  difference <- abs(observed - predicted)
  cat(label, "\n")
  cat("Mean absolute difference:", mean(difference), "\n")
  cat("Maximum absolute difference:", max(difference), "\n\n")
}

compare("Log1p raw counts",
        log1p(raw))

sf <- obj$sizeFactor[idx]

if (all(is.finite(sf) & sf > 0)) {
  compare("Size-factor normalization",
          log1p(sweep(raw, 2, sf, "/")))
}

total <- obj$nCount_RNA[idx]

if (all(is.finite(total) & total > 0)) {
  compare("Stored RNA library-size normalization",
          log1p(sweep(raw, 2, total, "/") * 10000))
}

cat("\nEXPRESSION VALIDATION COMPLETE\n")

