
library(Seurat)
library(Matrix)

obj <- readRDS("cRA_full/data/cRA_all_324genes.rds")
modules <- readRDS("data/module_list_clean.rds")

counts <- LayerData(obj, assay = "RNA", layer = "counts")
expr <- LayerData(obj, assay = "RNA", layer = "data")

stopifnot(
  length(modules) == 62,
  identical(dimnames(counts), dimnames(expr))
)

available <- rownames(counts)
detected <- available[Matrix::rowSums(counts > 0) > 0]

coverage <- data.frame(
  Module = names(modules),
  Input_genes = lengths(modules),
  Available_genes = sapply(modules, function(g)
    sum(g %in% available)),
  Detected_genes = sapply(modules, function(g)
    sum(g %in% detected))
)

coverage$Eligible <- coverage$Detected_genes >= 3

cat("\n===== MODULE COVERAGE =====\n")
print(coverage, row.names = FALSE)

cat("\n===== SUMMARY =====\n")
cat("Total modules:", length(modules), "\n")
cat("Unique input genes:", length(unique(unlist(modules))), "\n")
cat("Eligible modules:", sum(coverage$Eligible), "\n")
cat("Excluded modules:", sum(!coverage$Eligible), "\n")

cat("\n===== MISSING GENES =====\n")
print(setdiff(unique(unlist(modules)), available))

cat("\n===== MODULE SIZE SUMMARY =====\n")
print(summary(coverage$Detected_genes))

final_modules <- lapply(modules, intersect, y = detected)
final_modules <- final_modules[lengths(final_modules) >= 3]

write.csv(
  coverage,
  "cRA_full/results/module_gene_coverage.csv",
  row.names = FALSE
)

saveRDS(
  final_modules,
  "cRA_full/data/cRA_modules_final.rds"
)

cat("\nMODULE COVERAGE VALIDATION COMPLETE\n")

