# ============================================================
# Script 01: ICI and cRA joint dataset exploration
#
# Purpose:
# Explore dataset structure, metadata, disease groups,
# samples, clusters, expression layers and gene availability.
#
# No normalization, integration or scoring is performed.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
})

start <- Sys.time()

# ============================================================
# 1. File paths
# ============================================================

input_file <- paste0(
  "data/",
  "ICI_cRA_joint_small_for_module_pipeline.RData"
)

module_file <- paste0(
  "PBMCpedia/data/",
  "PBMCpedia_original_62_modules.rds"
)

rdir <- "ICI_cRA/results/dataset_exploration"
fdir <- "ICI_cRA/figures/dataset_exploration"

dir.create(
  rdir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  fdir,
  recursive = TRUE,
  showWarnings = FALSE
)

stopifnot(
  file.exists(input_file),
  file.exists(module_file)
)

# ============================================================
# 2. Load joint dataset
# ============================================================

cat("\n===== LOADING JOINT DATASET =====\n")

env <- new.env()

load(
  input_file,
  envir = env
)

cat("Available objects:\n")
print(ls(env))

stopifnot("obj_small" %in% ls(env))

obj <- get("obj_small", envir = env)

stopifnot(inherits(obj, "Seurat"))

cat("\n===== DATASET OVERVIEW =====\n")

cat("Features:", nrow(obj), "\n")
cat("Cells:", ncol(obj), "\n")
cat("Assays:", Assays(obj), "\n")
cat("Default assay:", DefaultAssay(obj), "\n")
cat("Reductions:", Reductions(obj), "\n")

overview <- data.frame(
  Dataset = "ICI_cRA_joint",
  Features = nrow(obj),
  Cells = ncol(obj),
  Default_assay = DefaultAssay(obj),
  File_size_MB = file.info(input_file)$size / 1024^2
)

write.csv(
  overview,
  file.path(rdir, "Dataset_overview.csv"),
  row.names = FALSE
)

# ============================================================
# 3. Explore metadata
# ============================================================

meta <- obj[[]]

cat("\n===== METADATA COLUMNS =====\n")

print(colnames(meta))

stopifnot(
  nrow(meta) == ncol(obj),
  identical(rownames(meta), colnames(obj))
)

metadata_summary <- data.frame(
  Column = colnames(meta),

  Unique_values = sapply(
    meta,
    function(x) length(unique(x[!is.na(x)]))
  ),

  Missing_values = sapply(
    meta,
    function(x) sum(is.na(x))
  )
)

print(metadata_summary)

write.csv(
  metadata_summary,
  file.path(rdir, "Metadata_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 4. Disease and ACPA groups
# ============================================================

stopifnot("ACPA_group" %in% colnames(meta))

cat("\n===== DISEASE AND ACPA GROUPS =====\n")

print(table(
  meta$ACPA_group,
  useNA = "ifany"
))

meta$Disease <- ifelse(
  grepl("^ICI_", meta$ACPA_group),
  "ICI_arthritis",
  ifelse(
    grepl("^RA_", meta$ACPA_group),
    "RA",
    NA_character_
  )
)

meta$ACPA_status <- ifelse(
  grepl("ACPAneg$", meta$ACPA_group),
  "Negative",
  ifelse(
    grepl("ACPApos$", meta$ACPA_group),
    "Positive",
    NA_character_
  )
)

stopifnot(
  !anyNA(meta$Disease),
  !anyNA(meta$ACPA_status)
)

cat("\n===== DISEASE SUMMARY =====\n")

print(table(meta$Disease))

cat("\n===== DISEASE BY ACPA STATUS =====\n")

print(table(
  meta$Disease,
  meta$ACPA_status
))

group_summary <- as.data.frame(
  table(
    Disease = meta$Disease,
    ACPA_status = meta$ACPA_status
  )
)

names(group_summary)[3] <- "Cells"

group_summary$Percentage <- round(
  100 * group_summary$Cells / nrow(meta),
  2
)

write.csv(
  group_summary,
  file.path(rdir, "Disease_ACPA_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 5. Sample types
# ============================================================

cat("\n===== SAMPLE TYPES =====\n")

print(table(
  meta$SampleType,
  useNA = "ifany"
))

cat("\n===== SAMPLE TYPE BY DISEASE =====\n")

sample_type_table <- table(
  meta$Disease,
  meta$SampleType,
  useNA = "ifany"
)

print(sample_type_table)

write.csv(
  as.data.frame(sample_type_table),
  file.path(rdir, "Disease_by_sample_type.csv"),
  row.names = FALSE
)

cat("\n===== SAMPLE TYPE BY ACPA GROUP =====\n")

print(table(
  meta$ACPA_group,
  meta$SampleType,
  useNA = "ifany"
))

# ============================================================
# 6. Cohort information
# ============================================================

cat("\n===== COHORT INFORMATION =====\n")

print(table(
  meta$cohort,
  useNA = "ifany"
))

cohort_table <- table(
  meta$Disease,
  meta$cohort,
  useNA = "ifany"
)

print(cohort_table)

write.csv(
  as.data.frame(cohort_table),
  file.path(rdir, "Disease_by_cohort.csv"),
  row.names = FALSE
)

# ============================================================
# 7. Original sample identifiers
# ============================================================

cat("\n===== SAMPLE COMPOSITION =====\n")

sample_summary <- do.call(
  rbind,

  lapply(
    unique(meta$ACPA_group),

    function(group) {

      d <- meta[
        meta$ACPA_group == group,
      ]

      counts <- table(d$orig.ident)

      data.frame(
        ACPA_group = group,
        Cells = nrow(d),
        Unique_sample_identifiers =
          sum(counts > 0),
        Minimum_cells_per_sample =
          min(counts[counts > 0]),
        Median_cells_per_sample =
          median(counts[counts > 0]),
        Maximum_cells_per_sample =
          max(counts[counts > 0])
      )
    }
  )
)

print(sample_summary)

cat(
  "\nTotal unique original sample identifiers:",
  length(unique(meta$orig.ident)),
  "\n"
)

write.csv(
  sample_summary,
  file.path(rdir, "Sample_composition_summary.csv"),
  row.names = FALSE
)

# Note:
# orig.ident is treated as a sample identifier.
# It is not assumed to be a unique patient identifier.

# ============================================================
# 8. Cluster exploration
# ============================================================

cluster_col <- "integrated.rpca_snn_res.0.8"

stopifnot(cluster_col %in% colnames(meta))

cat("\n===== CELL CLUSTERS =====\n")

cluster_counts <- table(meta[[cluster_col]])

print(cluster_counts)

cat(
  "Number of clusters:",
  length(cluster_counts),
  "\n"
)

cluster_table <- table(
  Cluster = meta[[cluster_col]],
  Disease = meta$Disease
)

cat("\n===== CLUSTER BY DISEASE =====\n")

print(cluster_table)

write.csv(
  as.data.frame(cluster_table),
  file.path(rdir, "Cluster_by_disease.csv"),
  row.names = FALSE
)

cluster_acpa <- table(
  Cluster = meta[[cluster_col]],
  ACPA_group = meta$ACPA_group
)

write.csv(
  as.data.frame(cluster_acpa),
  file.path(rdir, "Cluster_by_ACPA_group.csv"),
  row.names = FALSE
)

# ============================================================
# 9. Expression assay and layers
# ============================================================

cat("\n===== EXPRESSION LAYERS =====\n")

assay_name <- DefaultAssay(obj)

layer_names <- Layers(obj[[assay_name]])

print(layer_names)

layer_summary <- do.call(
  rbind,

  lapply(layer_names, function(layer) {

    mat <- LayerData(
      obj,
      assay = assay_name,
      layer = layer
    )

    data.frame(
      Assay = assay_name,
      Layer = layer,
      Features = nrow(mat),
      Cells = ncol(mat),
      Matrix_class = class(mat)[1]
    )
  })
)

print(layer_summary)

write.csv(
  layer_summary,
  file.path(rdir, "Expression_layer_summary.csv"),
  row.names = FALSE
)

cat("\n===== EXAMPLE GENE NAMES =====\n")

print(head(rownames(obj), 20))

cat("\n===== VARIABLE FEATURES =====\n")

cat(
  "Number of variable features:",
  length(VariableFeatures(obj)),
  "\n"
)

print(head(VariableFeatures(obj), 20))

# ============================================================
# 10. Original 62 gene modules
# ============================================================

modules <- readRDS(module_file)

stopifnot(
  is.list(modules),
  length(modules) == 62,
  !is.null(names(modules))
)

original_genes <- unique(
  unlist(modules, use.names = FALSE)
)

stopifnot(length(original_genes) == 327)

cat("\n===== ORIGINAL MODULE LIBRARY =====\n")

cat("Modules:", length(modules), "\n")
cat("Unique module genes:", length(original_genes), "\n")

# ============================================================
# 11. Gene availability
# ============================================================

stopifnot("data" %in% layer_names)

expr <- LayerData(
  obj,
  assay = assay_name,
  layer = "data"
)

dataset_genes <- rownames(expr)

available_genes <- intersect(
  original_genes,
  dataset_genes
)

missing_genes <- setdiff(
  original_genes,
  dataset_genes
)

cat("\n===== GENE AVAILABILITY =====\n")

cat("Original module genes:", length(original_genes), "\n")
cat("Available genes:", length(available_genes), "\n")
cat("Missing genes:", length(missing_genes), "\n")

cat(
  "Gene coverage:",
  round(
    100 * length(available_genes) /
      length(original_genes),
    2
  ),
  "%\n"
)

cat("\nMissing genes:\n")

print(missing_genes)

gene_summary <- data.frame(
  Gene = original_genes,
  Available = original_genes %in% dataset_genes
)

write.csv(
  gene_summary,
  file.path(rdir, "Module_gene_availability.csv"),
  row.names = FALSE
)

# ============================================================
# 12. Gene detection in the SCT data layer
# ============================================================

detected_genes <- character(0)

if (length(available_genes) > 0) {

  module_expression <- expr[
    available_genes,
    ,
    drop = FALSE
  ]

  detection_counts <- Matrix::rowSums(
    module_expression > 0
  )

  detected_genes <- names(detection_counts)[
    detection_counts > 0
  ]

  detection_summary <- data.frame(
    Gene = available_genes,

    Positive_expression_cells =
      as.numeric(detection_counts),

    Positive_expression_percentage =
      100 * as.numeric(detection_counts) /
      ncol(expr)
  )

  write.csv(
    detection_summary,
    file.path(rdir, "Module_gene_detection.csv"),
    row.names = FALSE
  )
}

cat("\n===== GENE DETECTION =====\n")

cat(
  "Available genes with positive expression:",
  length(detected_genes),
  "\n"
)

cat(
  "Available but not detected:",
  length(setdiff(available_genes, detected_genes)),
  "\n"
)

# ============================================================
# 13. Module-level gene coverage
# ============================================================

module_coverage <- do.call(
  rbind,

  lapply(names(modules), function(mod) {

    genes <- unique(modules[[mod]])

    available <- intersect(genes, dataset_genes)
    detected <- intersect(genes, detected_genes)
    missing <- setdiff(genes, dataset_genes)

    data.frame(
      Module = mod,
      Original_genes = length(genes),
      Available_genes = length(available),
      Detected_genes = length(detected),

      Coverage_percentage =
        100 * length(available) / length(genes),

      Missing_genes =
        paste(missing, collapse = "; ")
    )
  })
)

write.csv(
  module_coverage,
  file.path(rdir, "Module_coverage.csv"),
  row.names = FALSE
)

cat("\n===== MODULE COVERAGE =====\n")

cat(
  "Fully available modules:",
  sum(
    module_coverage$Available_genes ==
      module_coverage$Original_genes
  ),
  "\n"
)

cat(
  "Partially available modules:",
  sum(
    module_coverage$Available_genes > 0 &
      module_coverage$Available_genes <
      module_coverage$Original_genes
  ),
  "\n"
)

cat(
  "Empty modules:",
  sum(module_coverage$Available_genes == 0),
  "\n"
)

print(
  module_coverage[
    module_coverage$Coverage_percentage < 100,
  ]
)

# ============================================================
# 14. Disease composition plot
# ============================================================

p_disease <- ggplot(
  group_summary,
  aes(
    x = Disease,
    y = Cells,
    fill = ACPA_status
  )
) +

  geom_col(width = 0.65) +

  geom_text(
    aes(label = Cells),
    position = position_stack(vjust = 0.5),
    size = 5
  ) +

  labs(
    title = "ICI arthritis and RA cell composition",
    x = NULL,
    y = "Number of cells",
    fill = "ACPA status"
  ) +

  theme_minimal(base_size = 13)

# ============================================================
# 15. Module coverage plot
# ============================================================

p_coverage <- ggplot(
  module_coverage,

  aes(
    x = reorder(Module, Coverage_percentage),
    y = Coverage_percentage
  )
) +

  geom_col(fill = "#3979B6") +

  coord_flip() +

  labs(
    title = "Gene availability across 62 modules",
    x = NULL,
    y = "Gene coverage (%)"
  ) +

  theme_minimal(base_size = 10)

# ============================================================
# 16. Existing UMAP visualizations
# ============================================================

plots <- list(
  Disease_composition = p_disease,
  Module_gene_coverage = p_coverage
)

if ("umap" %in% Reductions(obj)) {

  # Modify the in-memory object only.
  # Original dataset remains unchanged.

  obj$Disease <- meta$Disease
  obj$ACPA_status <- meta$ACPA_status

  plots$UMAP_disease <- DimPlot(
    obj,
    reduction = "umap",
    group.by = "Disease",
    pt.size = 0.5
  ) + ggtitle("UMAP by disease")

  plots$UMAP_ACPA_group <- DimPlot(
    obj,
    reduction = "umap",
    group.by = "ACPA_group",
    pt.size = 0.5
  ) + ggtitle("UMAP by disease and ACPA group")

  plots$UMAP_clusters <- DimPlot(
    obj,
    reduction = "umap",
    group.by = cluster_col,
    label = TRUE,
    repel = TRUE,
    pt.size = 0.5
  ) + ggtitle("Existing integrated cell clusters")

  plots$UMAP_sample_type <- DimPlot(
    obj,
    reduction = "umap",
    group.by = "SampleType",
    pt.size = 0.5
  ) + ggtitle("UMAP by sample type")

} else {

  cat("\nNo existing UMAP reduction found.\n")

}

# ============================================================
# 17. Save figures
# ============================================================

for (name in names(plots)) {

  for (ext in c("png", "pdf")) {

    ggsave(
      filename = file.path(
        fdir,
        paste0(name, ".", ext)
      ),

      plot = plots[[name]],

      width = 10,

      height = ifelse(
        name == "Module_gene_coverage",
        15,
        7
      ),

      dpi = 300,
      bg = "white"
    )
  }

  cat("Saved plot:", name, "\n")
}

# ============================================================
# 18. Save methodological notes
# ============================================================

writeLines(
  c(
    "Joint ICI and cRA dataset exploration.",
    "Original dataset was not overwritten.",
    "No new normalization or integration performed.",
    "Existing SCT expression layers were inspected.",
    "SCT expression is not assumed to be raw RNA counts.",
    "Gene availability evaluated against original 62 modules.",
    "Gene detection defined as positive SCT data-layer expression.",
    "Existing clusters are not treated as verified cell identities.",
    "Original sample identifiers are not confirmed patient IDs.",
    "No module scores calculated."
  ),
  file.path(rdir, "methodological_notes.txt")
)

capture.output(
  sessionInfo(),
  file = file.path(rdir, "sessionInfo.txt")
)

# ============================================================
# 19. Final summary
# ============================================================

cat("\n===== FINAL DATASET SUMMARY =====\n")

cat("Cells:", ncol(obj), "\n")
cat("Features:", nrow(obj), "\n")
cat("Disease groups:", length(unique(meta$Disease)), "\n")
cat("ACPA groups:", length(unique(meta$ACPA_group)), "\n")
cat("Clusters:", length(cluster_counts), "\n")
cat("Original modules:", length(modules), "\n")
cat("Original module genes:", length(original_genes), "\n")
cat("Available module genes:", length(available_genes), "\n")
cat("Detected module genes:", length(detected_genes), "\n")

cat("\nResults directory:", rdir, "\n")
cat("Figures directory:", fdir, "\n")

cat(
  "Runtime:",
  as.numeric(
    difftime(Sys.time(), start, units = "secs")
  ),
  "seconds\n"
)

cat("\nICI_cRA DATASET EXPLORATION COMPLETED\n")