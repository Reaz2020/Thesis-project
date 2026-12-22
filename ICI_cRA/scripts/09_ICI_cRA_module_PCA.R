# ============================================================
# Script 09: ICI_cRA module-based scaling and PCA
# Selected scoring method: VISION
# 7788 cells x 61 modules
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

start <- Sys.time()

# ============================================================
# 1. Directories
# ============================================================

rdir <- "ICI_cRA/results/module_PCA"
fdir <- "ICI_cRA/figures/module_PCA"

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

# ============================================================
# 2. Load validated module scores
# ============================================================

validated_scores <- readRDS(
  "ICI_cRA/results/score_validation/ICI_cRA_validated_4_methods.rds"
)

method <- "VISION"

scores <- validated_scores[[method]]

stopifnot(
  is.matrix(scores),
  nrow(scores) == 7788,
  ncol(scores) == 61,
  !anyDuplicated(rownames(scores)),
  !anyDuplicated(colnames(scores)),
  all(is.finite(scores)),
  all(apply(scores, 2, sd) > 0)
)

cell_ids <- rownames(scores)
modules <- colnames(scores)

cat("\n===== MODULE-BASED PCA =====\n")

cat("Scoring method:", method, "\n")
cat("Cells:", nrow(scores), "\n")
cat("Modules:", ncol(scores), "\n")
cat("Input validation: PASS\n")

# ============================================================
# 3. Record original module score distributions
# ============================================================

original_mean <- colMeans(scores)

original_sd <- apply(
  scores,
  2,
  sd
)

# ============================================================
# 4. Module-based scaling
# ============================================================

cat("\nScaling module scores...\n")

scaled_scores <- scale(
  scores,
  center = TRUE,
  scale = TRUE
)

scaled_mean <- colMeans(scaled_scores)

scaled_sd <- apply(
  scaled_scores,
  2,
  sd
)

stopifnot(
  identical(dim(scaled_scores), dim(scores)),
  identical(rownames(scaled_scores), cell_ids),
  identical(colnames(scaled_scores), modules),
  all(is.finite(scaled_scores)),
  all(abs(scaled_mean) < 1e-8),
  all(abs(scaled_sd - 1) < 1e-8)
)

scaling_summary <- data.frame(
  Module = modules,
  Original_mean = original_mean,
  Original_SD = original_sd,
  Scaled_mean = scaled_mean,
  Scaled_SD = scaled_sd
)

write.csv(
  scaling_summary,
  file.path(
    rdir,
    "VISION_module_scaling_summary.csv"
  ),
  row.names = FALSE
)

saveRDS(
  scaled_scores,
  file.path(
    rdir,
    "VISION_scaled_module_scores.rds"
  )
)

cat("\n===== SCALING VALIDATION =====\n")

cat("Cells:", nrow(scaled_scores), "\n")
cat("Modules:", ncol(scaled_scores), "\n")

cat(
  "Maximum absolute scaled mean:",
  max(abs(scaled_mean)),
  "\n"
)

cat(
  "Maximum deviation from SD = 1:",
  max(abs(scaled_sd - 1)),
  "\n"
)

cat("Scaling validation: PASS\n")

# ============================================================
# 5. Principal component analysis
# ============================================================

cat("\nStarting PCA...\n")

# Scores are already centered and scaled.
# Do not standardize them a second time.

pca <- prcomp(
  scaled_scores,
  center = FALSE,
  scale. = FALSE
)

pca_scores <- pca$x

pca_loadings <- pca$rotation

stopifnot(
  nrow(pca_scores) == 7788,
  ncol(pca_scores) == 61,
  nrow(pca_loadings) == 61,
  identical(rownames(pca_scores), cell_ids),
  identical(rownames(pca_loadings), modules),
  all(is.finite(pca_scores)),
  all(is.finite(pca_loadings))
)

cat("PCA validation: PASS\n")

# ============================================================
# 6. Explained variance
# ============================================================

eigenvalues <- pca$sdev^2

explained_variance <- eigenvalues /
  sum(eigenvalues)

cumulative_variance <- cumsum(
  explained_variance
)

stopifnot(
  abs(sum(explained_variance) - 1) < 1e-8,
  abs(sum(eigenvalues) - 61) < 1e-8
)

variance_table <- data.frame(
  PC = seq_along(eigenvalues),

  Eigenvalue = eigenvalues,

  Explained_variance = explained_variance,

  Explained_percent = explained_variance * 100,

  Cumulative_percent = cumulative_variance * 100
)

write.csv(
  variance_table,
  file.path(
    rdir,
    "VISION_PCA_explained_variance.csv"
  ),
  row.names = FALSE
)

cat("\n===== EXPLAINED VARIANCE =====\n")

print(head(variance_table, 30))

# ============================================================
# 7. Determine candidate numbers of PCs
# ============================================================

thresholds <- c(
  0.50,
  0.60,
  0.70,
  0.80,
  0.90,
  0.95
)

pc_thresholds <- data.frame(
  Variance_threshold_percent = thresholds * 100,

  Required_PCs = vapply(
    thresholds,
    function(x) {
      which(cumulative_variance >= x)[1]
    },
    integer(1)
  )
)

write.csv(
  pc_thresholds,
  file.path(
    rdir,
    "VISION_PCA_variance_thresholds.csv"
  ),
  row.names = FALSE
)

cat("\n===== CANDIDATE PC NUMBERS =====\n")

print(pc_thresholds)

# ============================================================
# 8. Save PCA results
# ============================================================

saveRDS(
  pca,
  file.path(
    rdir,
    "VISION_PCA_model.rds"
  )
)

saveRDS(
  pca_scores,
  file.path(
    rdir,
    "VISION_PCA_cell_embeddings.rds"
  )
)

saveRDS(
  pca_loadings,
  file.path(
    rdir,
    "VISION_PCA_module_loadings.rds"
  )
)

write.csv(
  pca_loadings,
  file.path(
    rdir,
    "VISION_PCA_module_loadings.csv"
  )
)

# ============================================================
# 9. Plot-saving function
# ============================================================

save_plot <- function(plot, filename) {

  ggsave(
    file.path(fdir, paste0(filename, ".png")),
    plot = plot,
    width = 9,
    height = 5.5,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(fdir, paste0(filename, ".pdf")),
    plot = plot,
    width = 9,
    height = 5.5,
    bg = "white"
  )

  cat("Plot saved:", filename, "\n")
}

# ============================================================
# 10. PCA scree plot
# ============================================================

p_scree <- ggplot(
  variance_table,

  aes(
    x = PC,
    y = Explained_percent
  )
) +

  geom_line(
    color = "#3978B5",
    linewidth = 0.8
  ) +

  geom_point(
    color = "#3978B5",
    size = 2
  ) +

  scale_x_continuous(
    breaks = c(1, seq(5, 60, 5))
  ) +

  labs(
    title = "VISION module-based PCA",

    subtitle = "7,788 cells | 61 modules",

    x = "Principal component",

    y = "Explained variance (%)"
  ) +

  theme_minimal(base_size = 13) +

  theme(
    plot.title = element_text(face = "bold")
  )

save_plot(
  p_scree,
  "VISION_PCA_scree_plot"
)

# ============================================================
# 11. Cumulative explained variance
# ============================================================

p_cumulative <- ggplot(
  variance_table,

  aes(
    x = PC,
    y = Cumulative_percent
  )
) +

  geom_line(
    color = "#3978B5",
    linewidth = 1
  ) +

  geom_point(
    color = "#3978B5",
    size = 1.8
  ) +

  geom_hline(
    yintercept = c(70, 80, 90),
    linetype = "dashed",
    color = "grey50"
  ) +

  scale_y_continuous(
    breaks = seq(0, 100, 10),
    limits = c(0, 101)
  ) +

  scale_x_continuous(
    breaks = c(1, seq(5, 60, 5))
  ) +

  labs(
    title = "VISION cumulative explained variance",

    subtitle = "Module-based PCA",

    x = "Number of principal components",

    y = "Cumulative explained variance (%)"
  ) +

  theme_minimal(base_size = 13) +

  theme(
    plot.title = element_text(face = "bold")
  )

save_plot(
  p_cumulative,
  "VISION_PCA_cumulative_variance"
)

# ============================================================
# 12. Identify influential modules in each PC
# ============================================================

top_loadings <- do.call(
  rbind,

  lapply(
    seq_len(10),

    function(pc) {

      values <- pca_loadings[, pc]

      selected <- head(
        order(abs(values), decreasing = TRUE),
        10
      )

      data.frame(
        PC = paste0("PC", pc),

        Module = names(values)[selected],

        Loading = unname(values[selected]),

        Absolute_loading = abs(
          unname(values[selected])
        )
      )
    }
  )
)

write.csv(
  top_loadings,
  file.path(
    rdir,
    "VISION_PCA_top_module_loadings.csv"
  ),
  row.names = FALSE
)

cat("\n===== TOP CONTRIBUTING MODULES: PC1 =====\n")

print(
  top_loadings[top_loadings$PC == "PC1", ]
)

cat("\n===== TOP CONTRIBUTING MODULES: PC2 =====\n")

print(
  top_loadings[top_loadings$PC == "PC2", ]
)

# ============================================================
# 13. Methodological documentation
# ============================================================

writeLines(
  c(
    "Scoring method: VISION.",
    "All 7788 cells and 61 selected modules retained.",
    "Each module standardized across the joint dataset.",
    "Z-score scaling: mean zero and sample SD one.",
    "Original module scores preserved.",
    "No additional gene-expression normalization.",
    "PCA calculated using scaled module scores.",
    "All 61 principal components initially retained.",
    "PC selection will follow explained variance inspection.",
    "Disease labels were not used as PCA input features.",
    "No clustering performed in this script.",
    "No batch correction applied to module scores.",
    "PCA loadings describe association with components, not causality."
  ),
  file.path(
    rdir,
    "methodological_notes.txt"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    rdir,
    "sessionInfo.txt"
  )
)

# ============================================================
# 14. Final summary
# ============================================================

cat("\n===== FINAL PCA VALIDATION =====\n")

cat("Method:", method, "\n")
cat("Cells:", nrow(scores), "\n")
cat("Modules:", ncol(scores), "\n")
cat("Principal components:", ncol(pca_scores), "\n")

cat(
  "PC1 explained variance:",
  variance_table$Explained_percent[1],
  "%\n"
)

cat(
  "First 10 PCs cumulative variance:",
  variance_table$Cumulative_percent[10],
  "%\n"
)

cat(
  "First 20 PCs cumulative variance:",
  variance_table$Cumulative_percent[20],
  "%\n"
)

cat(
  "First 30 PCs cumulative variance:",
  variance_table$Cumulative_percent[30],
  "%\n"
)

cat("Missing PCA values:", sum(is.na(pca_scores)), "\n")

cat(
  "Infinite PCA values:",
  sum(is.infinite(pca_scores)),
  "\n"
)

cat("Scaling validation: PASS\n")
cat("PCA validation: PASS\n")

cat("\nResults directory:", rdir, "\n")
cat("Figures directory:", fdir, "\n")

cat(
  "Runtime:",
  as.numeric(
    difftime(Sys.time(), start, units = "secs")
  ),
  "seconds\n"
)

cat("\nMODULE-BASED PCA COMPLETED\n")