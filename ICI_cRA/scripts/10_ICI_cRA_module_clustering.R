# ============================================================
# Script 10: VISION module-based clustering and UMAP
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

start <- Sys.time()
set.seed(123)

# ============================================================
# 1. Directories and parameters
# ============================================================

rdir <- "ICI_cRA/results/module_clustering"
fdir <- "ICI_cRA/figures/module_clustering"

dir.create(rdir, recursive = TRUE, showWarnings = FALSE)
dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

n_pcs <- 24
k_neighbors <- 20
resolution <- 0.5
seed <- 123

# ============================================================
# 2. Load PCA results
# ============================================================

pca <- readRDS(
  "ICI_cRA/results/module_PCA/VISION_PCA_model.rds"
)

variance <- read.csv(
  "ICI_cRA/results/module_PCA/VISION_PCA_explained_variance.csv"
)

embeddings <- pca$x

stopifnot(
  nrow(embeddings) == 7788,
  ncol(embeddings) == 61,
  all(is.finite(embeddings)),
  !anyDuplicated(rownames(embeddings))
)

cat("\n===== MODULE-BASED CLUSTERING =====\n")

cat("Method: VISION\n")
cat("Cells:", nrow(embeddings), "\n")
cat("Selected PCs:", n_pcs, "\n")

cat(
  "Retained variance:",
  variance$Cumulative_percent[n_pcs],
  "%\n"
)

# ============================================================
# 3. Load original dataset and metadata
# ============================================================

input <- readRDS(
  "ICI_cRA/data/ICI_cRA_final_scoring_input.rds"
)

env <- new.env()

load(input$Source_file, envir = env)

obj <- get(input$Object_name, envir = env)

rm(env)

stopifnot(
  setequal(colnames(obj), rownames(embeddings))
)

embeddings <- embeddings[
  colnames(obj),
  ,
  drop = FALSE
]

stopifnot(
  identical(rownames(embeddings), colnames(obj))
)

original_cluster_column <-
  "integrated.rpca_snn_res.0.8"

required_metadata <- c(
  original_cluster_column,
  "ACPA_group",
  "cohort",
  "orig.ident"
)

stopifnot(
  all(required_metadata %in% colnames(obj[[]]))
)

obj$Original_cluster <- as.character(
  obj[[]][[original_cluster_column]]
)

obj$Disease <- ifelse(
  obj$cohort == "cRA",
  "RA",
  ifelse(
    obj$cohort == "ICI",
    "ICI_arthritis",
    NA_character_
  )
)

stopifnot(
  !anyNA(obj$Disease),
  !anyNA(obj$Original_cluster),
  !anyNA(obj$ACPA_group),
  sum(obj$Disease == "RA") == 4084,
  sum(obj$Disease == "ICI_arthritis") == 3704
)

cat("Metadata alignment: PASS\n")

# ============================================================
# 4. Add module-based PCA to Seurat object
# ============================================================

colnames(embeddings) <- paste0(
  "MPCA_",
  seq_len(ncol(embeddings))
)

obj[["modulepca"]] <- CreateDimReducObject(
  embeddings = embeddings,
  stdev = pca$sdev,
  key = "MPCA_",
  assay = "SCT"
)

cat("Module PCA reduction added.\n")

# ============================================================
# 5. Find nearest neighbors
# ============================================================

cat("\nFinding module-based neighbors...\n")

obj <- FindNeighbors(
  object = obj,
  reduction = "modulepca",
  dims = seq_len(n_pcs),
  k.param = k_neighbors,
  nn.method = "rann",
  graph.name = c(
    "vision_module_nn",
    "vision_module_snn"
  ),
  verbose = TRUE
)

# ============================================================
# 6. Louvain clustering
# ============================================================

cat("\nStarting module-based clustering...\n")

obj <- FindClusters(
  object = obj,
  graph.name = "vision_module_snn",
  resolution = resolution,
  algorithm = 1,
  random.seed = seed,
  verbose = TRUE
)

obj$VISION_module_cluster <- as.character(
  Idents(obj)
)

cluster_sizes <- table(
  obj$VISION_module_cluster
)

n_clusters <- length(cluster_sizes)

stopifnot(
  sum(cluster_sizes) == 7788,
  !anyNA(obj$VISION_module_cluster)
)

cat("\n===== NEW MODULE-BASED CLUSTERS =====\n")

print(cluster_sizes)

cat("Number of new clusters:", n_clusters, "\n")

# ============================================================
# 7. Module-based UMAP
# ============================================================

cat("\nStarting module-based UMAP...\n")

obj <- RunUMAP(
  object = obj,
  reduction = "modulepca",
  dims = seq_len(n_pcs),
  n.neighbors = 20,
  min.dist = 0.3,
  metric = "euclidean",
  umap.method = "uwot",
  seed.use = seed,
  reduction.name = "moduleumap",
  reduction.key = "MUMAP_",
  verbose = TRUE
)

umap <- Embeddings(
  obj,
  reduction = "moduleumap"
)

stopifnot(
  nrow(umap) == 7788,
  ncol(umap) == 2,
  all(is.finite(umap)),
  identical(rownames(umap), colnames(obj))
)

cat("UMAP validation: PASS\n")

# ============================================================
# 8. Cluster summary
# ============================================================

cluster_summary <- data.frame(
  Cluster = names(cluster_sizes),
  Cells = as.integer(cluster_sizes),
  Percentage = as.numeric(
    cluster_sizes / sum(cluster_sizes) * 100
  )
)

write.csv(
  cluster_summary,
  file.path(
    rdir,
    "VISION_module_cluster_summary.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 9. Disease and ACPA composition
# ============================================================

cluster_disease <- table(
  Cluster = obj$VISION_module_cluster,
  Disease = obj$Disease
)

cluster_acpa <- table(
  Cluster = obj$VISION_module_cluster,
  ACPA_group = obj$ACPA_group
)

cluster_original <- table(
  Module_cluster = obj$VISION_module_cluster,
  Original_cluster = obj$Original_cluster
)

cat("\n===== CLUSTER BY DISEASE =====\n")

print(cluster_disease)

cat("\n===== CLUSTER BY ACPA GROUP =====\n")

print(cluster_acpa)

write.csv(
  as.data.frame.matrix(cluster_disease),
  file.path(rdir, "VISION_cluster_by_disease.csv")
)

write.csv(
  as.data.frame.matrix(cluster_acpa),
  file.path(rdir, "VISION_cluster_by_ACPA.csv")
)

write.csv(
  as.data.frame.matrix(cluster_original),
  file.path(
    rdir,
    "VISION_new_vs_original_clusters.csv"
  )
)

# ============================================================
# 10. Plot-saving function
# ============================================================

save_plot <- function(plot, filename,
                      width = 8, height = 7) {

  ggsave(
    file.path(fdir, paste0(filename, ".png")),
    plot = plot,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(fdir, paste0(filename, ".pdf")),
    plot = plot,
    width = width,
    height = height,
    bg = "white"
  )

  cat("Plot saved:", filename, "\n")
}

# ============================================================
# 11. New module-based clusters
# ============================================================

p_clusters <- DimPlot(
  obj,
  reduction = "moduleumap",
  group.by = "VISION_module_cluster",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.5
) +
  ggtitle("VISION module-based clusters") +
  theme(plot.title = element_text(face = "bold"))

save_plot(
  p_clusters,
  "VISION_module_UMAP_clusters"
)

# ============================================================
# 12. Module-based UMAP colored by disease
# ============================================================

p_disease <- DimPlot(
  obj,
  reduction = "moduleumap",
  group.by = "Disease",
  cols = c(
    "RA" = "#3978B5",
    "ICI_arthritis" = "#D18B43"
  ),
  pt.size = 0.5,
  shuffle = TRUE,
  seed = seed
) +
  ggtitle("VISION module-based UMAP: Disease")

save_plot(
  p_disease,
  "VISION_module_UMAP_disease"
)

# ============================================================
# 13. Module-based UMAP colored by ACPA group
# ============================================================

p_acpa <- DimPlot(
  obj,
  reduction = "moduleumap",
  group.by = "ACPA_group",
  pt.size = 0.5,
  shuffle = TRUE,
  seed = seed
) +
  ggtitle("VISION module-based UMAP: ACPA groups")

save_plot(
  p_acpa,
  "VISION_module_UMAP_ACPA"
)

# ============================================================
# 14. Module-based UMAP colored by original clusters
# ============================================================

p_original <- DimPlot(
  obj,
  reduction = "moduleumap",
  group.by = "Original_cluster",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.5
) +
  ggtitle("Module-based UMAP: Original clusters")

save_plot(
  p_original,
  "VISION_module_UMAP_original_clusters"
)

# ============================================================
# 15. Original UMAP colored by new module clusters
# ============================================================

p_comparison <- DimPlot(
  obj,
  reduction = "umap",
  group.by = "VISION_module_cluster",
  label = TRUE,
  repel = TRUE,
  pt.size = 0.5
) +
  ggtitle("Original UMAP: New module-based clusters")

save_plot(
  p_comparison,
  "Original_UMAP_new_module_clusters"
)

# ============================================================
# 16. Save clustering parameters
# ============================================================

parameters <- data.frame(
  Parameter = c(
    "Method",
    "Cells",
    "Modules",
    "Selected_PCs",
    "Retained_variance_percent",
    "Neighbors",
    "Neighbor_method",
    "Resolution",
    "Algorithm",
    "UMAP_neighbors",
    "UMAP_min_dist",
    "UMAP_metric",
    "Seed",
    "New_clusters"
  ),
  Value = c(
    "VISION",
    7788,
    61,
    n_pcs,
    variance$Cumulative_percent[n_pcs],
    k_neighbors,
    "rann",
    resolution,
    "Louvain",
    20,
    0.3,
    "Euclidean",
    seed,
    n_clusters
  )
)

write.csv(
  parameters,
  file.path(
    rdir,
    "VISION_clustering_parameters.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 17. Save results
# ============================================================

metadata <- obj[[]]

cell_results <- data.frame(
  cell_id = colnames(obj),
  Module_cluster = obj$VISION_module_cluster,
  Original_cluster = obj$Original_cluster,
  Disease = obj$Disease,
  ACPA_group = obj$ACPA_group,
  UMAP_1 = umap[, 1],
  UMAP_2 = umap[, 2]
)

saveRDS(
  cell_results,
  file.path(
    rdir,
    "VISION_module_cluster_assignments.rds"
  )
)

saveRDS(
  list(
    Method = "VISION",
    Selected_PCs = n_pcs,
    Metadata = metadata,
    PCA = embeddings[, seq_len(n_pcs)],
    UMAP = umap,
    Parameters = parameters
  ),
  file.path(
    rdir,
    "VISION_module_clustering_results.rds"
  )
)

# Save a new object; never overwrite the original.

saveRDS(
  obj,
  file.path(
    rdir,
    "ICI_cRA_VISION_module_clustered.rds"
  )
)

# ============================================================
# 18. Methodological documentation
# ============================================================

writeLines(
  c(
    "Module-based clustering using VISION scores.",
    "All 61 modules contributed to the PCA.",
    "The first 24 PCs were selected.",
    "Approximately 90.03% of variance retained.",
    "Neighbors and clusters calculated using module PCA.",
    "Disease and ACPA labels not used for clustering.",
    "Original gene-expression UMAP preserved.",
    "Original cluster annotations preserved.",
    "No new gene-expression normalization.",
    "No additional batch correction.",
    "Clustering parameters are initial exploratory choices.",
    "Clusters require independent biological interpretation.",
    "Dataset appears to have been subsampled by original cluster.",
    "Disease proportions are descriptive, not abundance estimates.",
    "Disease and cohort effects cannot currently be separated."
  ),
  file.path(
    rdir,
    "methodological_notes.txt"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(rdir, "sessionInfo.txt")
)

# ============================================================
# 19. Final validation
# ============================================================

stopifnot(
  nrow(cell_results) == 7788,
  !anyDuplicated(cell_results$cell_id),
  !anyNA(cell_results),
  all(is.finite(umap)),
  sum(cluster_sizes) == 7788
)

cat("\n===== FINAL CLUSTERING SUMMARY =====\n")

cat("Method: VISION\n")
cat("Cells:", ncol(obj), "\n")
cat("Modules:", 61, "\n")
cat("Selected PCs:", n_pcs, "\n")

cat(
  "Retained variance:",
  variance$Cumulative_percent[n_pcs],
  "%\n"
)

cat("Original clusters:", 29, "\n")
cat("New module-based clusters:", n_clusters, "\n")
cat("Clustering resolution:", resolution, "\n")
cat("Smallest cluster:", min(cluster_sizes), "\n")
cat("Largest cluster:", max(cluster_sizes), "\n")
cat("Missing cluster assignments: 0\n")
cat("Missing UMAP values: 0\n")
cat("Validation: PASS\n")

cat("\nResults directory:", rdir, "\n")
cat("Figures directory:", fdir, "\n")

cat(
  "Runtime:",
  as.numeric(
    difftime(Sys.time(), start, units = "secs")
  ),
  "seconds\n"
)

cat("\nMODULE-BASED CLUSTERING COMPLETED\n")