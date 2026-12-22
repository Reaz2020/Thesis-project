# ============================================================
# Script 08: ICI_cRA inter-method agreement
# Spearman and Pearson correlations
# 7788 cells x 61 modules x 4 methods
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

start <- Sys.time()

# ============================================================
# 1. Directories
# ============================================================

rdir <- "ICI_cRA/results/inter_method_agreement"
fdir <- "ICI_cRA/figures/inter_method_agreement"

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
# 2. Load validated scores
# ============================================================

validated_scores <- readRDS(
  "ICI_cRA/results/score_validation/ICI_cRA_validated_4_methods.rds"
)

methods <- c(
  "VISION",
  "AddModuleScore",
  "singscore",
  "GSVA"
)

stopifnot(
  setequal(names(validated_scores), methods)
)

validated_scores <- validated_scores[methods]

cell_ids <- rownames(validated_scores[[1]])
modules <- colnames(validated_scores[[1]])

stopifnot(
  length(cell_ids) == 7788,
  length(modules) == 61,
  !anyDuplicated(cell_ids),
  !anyDuplicated(modules)
)

for (method in methods) {

  x <- validated_scores[[method]]

  stopifnot(
    identical(rownames(x), cell_ids),
    identical(colnames(x), modules),
    all(is.finite(x)),
    all(apply(x, 2, sd) > 0)
  )
}

cat("\n===== INTER-METHOD AGREEMENT =====\n")

cat("Cells:", length(cell_ids), "\n")
cat("Modules:", length(modules), "\n")
cat("Methods:", length(methods), "\n")
cat("Input validation: PASS\n")

# ============================================================
# 3. Generate unique method pairs
# ============================================================

method_pairs <- combn(
  methods,
  2,
  simplify = FALSE
)

stopifnot(length(method_pairs) == 6)

cat("Unique method pairs:", length(method_pairs), "\n")

# ============================================================
# 4. Calculate correlations for each module
# ============================================================

results <- vector(
  "list",
  length(modules) * length(method_pairs)
)

module_matrices <- setNames(
  vector("list", length(modules)),
  modules
)

counter <- 1

for (i in seq_along(modules)) {

  mod <- modules[i]

  module_scores <- do.call(
    cbind,
    lapply(
      methods,
      function(m) {
        validated_scores[[m]][, mod]
      }
    )
  )

  colnames(module_scores) <- methods
  rownames(module_scores) <- cell_ids

  spearman_matrix <- cor(
    module_scores,
    method = "spearman"
  )

  pearson_matrix <- cor(
    module_scores,
    method = "pearson"
  )

  stopifnot(
    all(is.finite(spearman_matrix)),
    all(is.finite(pearson_matrix)),
    isSymmetric(spearman_matrix),
    isSymmetric(pearson_matrix)
  )

  module_matrices[[mod]] <- list(
    Spearman = spearman_matrix,
    Pearson = pearson_matrix
  )

  for (pair in method_pairs) {

    m1 <- pair[1]
    m2 <- pair[2]

    results[[counter]] <- data.frame(
      Module = mod,
      Method1 = m1,
      Method2 = m2,
      Cells = length(cell_ids),
      Spearman = spearman_matrix[m1, m2],
      Pearson = pearson_matrix[m1, m2]
    )

    counter <- counter + 1
  }

  cat(
    "Completed:",
    i, "/", length(modules),
    "|", mod, "\n"
  )
}

all_correlations <- do.call(
  rbind,
  results
)

all_correlations$Combined_agreement <- (
  all_correlations$Spearman +
  all_correlations$Pearson
) / 2

stopifnot(
  nrow(all_correlations) == 366,
  all(is.finite(all_correlations$Spearman)),
  all(is.finite(all_correlations$Pearson)),
  all(all_correlations$Method1 !=
      all_correlations$Method2),
  !anyDuplicated(
    all_correlations[, c(
      "Module", "Method1", "Method2"
    )]
  )
)

write.csv(
  all_correlations,
  file.path(
    rdir,
    "ICI_cRA_all_module_correlations.csv"
  ),
  row.names = FALSE
)

saveRDS(
  module_matrices,
  file.path(
    rdir,
    "ICI_cRA_module_correlation_matrices.rds"
  )
)

# ============================================================
# 5. Calculate mean correlation matrices
# ============================================================

mean_spearman <- Reduce(
  "+",
  lapply(module_matrices, function(x) x$Spearman)
) / length(modules)

mean_pearson <- Reduce(
  "+",
  lapply(module_matrices, function(x) x$Pearson)
) / length(modules)

stopifnot(
  isSymmetric(mean_spearman),
  isSymmetric(mean_pearson)
)

write.csv(
  mean_spearman,
  file.path(
    rdir,
    "ICI_cRA_All_cells_Mean_Spearman_matrix.csv"
  )
)

write.csv(
  mean_pearson,
  file.path(
    rdir,
    "ICI_cRA_All_cells_Mean_Pearson_matrix.csv"
  )
)

cat("\n===== MEAN SPEARMAN MATRIX =====\n")
print(round(mean_spearman, 4))

cat("\n===== MEAN PEARSON MATRIX =====\n")
print(round(mean_pearson, 4))

# ============================================================
# 6. Method-pair agreement summary
# ============================================================

pair_summary <- do.call(
  rbind,
  lapply(
    method_pairs,

    function(pair) {

      x <- all_correlations[
        all_correlations$Method1 == pair[1] &
        all_correlations$Method2 == pair[2],
      ]

      stopifnot(nrow(x) == 61)

      data.frame(
        Method1 = pair[1],
        Method2 = pair[2],
        Modules = nrow(x),
        Mean_Spearman = mean(x$Spearman),
        Mean_Pearson = mean(x$Pearson),
        Combined_agreement = mean(
          x$Combined_agreement
        )
      )
    }
  )
)

write.csv(
  pair_summary,
  file.path(
    rdir,
    "ICI_cRA_method_pair_summary.csv"
  ),
  row.names = FALSE
)

cat("\n===== STRONGEST SPEARMAN PAIR =====\n")

print(
  pair_summary[
    which.max(pair_summary$Mean_Spearman),
  ]
)

cat("\n===== WEAKEST SPEARMAN PAIR =====\n")

print(
  pair_summary[
    which.min(pair_summary$Mean_Spearman),
  ]
)

cat("\n===== STRONGEST PEARSON PAIR =====\n")

print(
  pair_summary[
    which.max(pair_summary$Mean_Pearson),
  ]
)

cat("\n===== WEAKEST PEARSON PAIR =====\n")

print(
  pair_summary[
    which.min(pair_summary$Mean_Pearson),
  ]
)

# ============================================================
# 7. Rank methods by agreement
# Exclude self-correlations
# ============================================================

method_ranking <- do.call(
  rbind,
  lapply(
    methods,

    function(method) {

      other_methods <- setdiff(
        methods,
        method
      )

      sp <- mean(
        mean_spearman[method, other_methods]
      )

      pe <- mean(
        mean_pearson[method, other_methods]
      )

      data.frame(
        Method = method,
        Mean_Spearman = sp,
        Mean_Pearson = pe,
        Compared_methods = length(other_methods),
        Combined_agreement = (sp + pe) / 2
      )
    }
  )
)

method_ranking$Spearman_rank <- rank(
  -method_ranking$Mean_Spearman,
  ties.method = "min"
)

method_ranking$Pearson_rank <- rank(
  -method_ranking$Mean_Pearson,
  ties.method = "min"
)

method_ranking$Agreement_rank <- rank(
  -method_ranking$Combined_agreement,
  ties.method = "min"
)

method_ranking <- method_ranking[
  order(method_ranking$Agreement_rank),
]

rownames(method_ranking) <- NULL

write.csv(
  method_ranking,
  file.path(
    rdir,
    "ICI_cRA_combined_agreement_ranking.csv"
  ),
  row.names = FALSE
)

cat("\n===== COMBINED AGREEMENT RANKING =====\n")

print(method_ranking)

# ============================================================
# 8. Identify strongest and weakest modules
# ============================================================

module_summary <- do.call(
  rbind,
  lapply(
    modules,

    function(mod) {

      x <- all_correlations[
        all_correlations$Module == mod,
      ]

      stopifnot(nrow(x) == 6)

      data.frame(
        Module = mod,
        Method_pairs = nrow(x),
        Mean_Spearman = mean(x$Spearman),
        Mean_Pearson = mean(x$Pearson),
        Combined_agreement = mean(
          x$Combined_agreement
        )
      )
    }
  )
)

module_summary$Rank <- rank(
  -module_summary$Combined_agreement,
  ties.method = "min"
)

module_summary <- module_summary[
  order(module_summary$Rank),
]

rownames(module_summary) <- NULL

write.csv(
  module_summary,
  file.path(
    rdir,
    "ICI_cRA_module_agreement_ranking.csv"
  ),
  row.names = FALSE
)

cat("\n===== TOP 10 AGREEMENT MODULES =====\n")
print(head(module_summary, 10))

cat("\n===== BOTTOM 10 AGREEMENT MODULES =====\n")
print(tail(module_summary, 10))

# ============================================================
# 9. Plot-saving function
# ============================================================

save_plot <- function(plot, filename, width, height) {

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
# 10. Mean correlation heatmaps
# ============================================================

plot_matrix <- function(mat, title_text) {

  d <- as.data.frame(as.table(mat))

  colnames(d) <- c(
    "Method1",
    "Method2",
    "Correlation"
  )

  d$Method1 <- factor(
    d$Method1,
    levels = rev(methods)
  )

  d$Method2 <- factor(
    d$Method2,
    levels = methods
  )

  ggplot(
    d,
    aes(
      x = Method2,
      y = Method1,
      fill = Correlation
    )
  ) +

    geom_tile(
      color = "white",
      linewidth = 0.8
    ) +

    geom_text(
      aes(
        label = sprintf("%.3f", Correlation),
        color = abs(Correlation) > 0.65
      ),
      size = 5
    ) +

    scale_color_manual(
      values = c(
        "FALSE" = "black",
        "TRUE" = "white"
      ),
      guide = "none"
    ) +

    scale_fill_gradient2(
      low = "#B2182B",
      mid = "white",
      high = "#2166AC",
      midpoint = 0,
      limits = c(-1, 1)
    ) +

    coord_fixed() +

    labs(
      title = title_text,
      subtitle = "7,788 cells | 61 modules",
      x = NULL,
      y = NULL
    ) +

    theme_minimal(base_size = 12) +

    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      ),
      plot.title = element_text(
        face = "bold"
      )
    )
}

p_spearman <- plot_matrix(
  mean_spearman,
  "ICI_cRA: Mean Spearman correlation"
)

p_pearson <- plot_matrix(
  mean_pearson,
  "ICI_cRA: Mean Pearson correlation"
)

save_plot(
  p_spearman,
  "ICI_cRA_Mean_Spearman_heatmap",
  7,
  6
)

save_plot(
  p_pearson,
  "ICI_cRA_Mean_Pearson_heatmap",
  7,
  6
)

# ============================================================
# 11. Combined method agreement ranking
# ============================================================

p_ranking <- ggplot(
  method_ranking,

  aes(
    x = reorder(Method, Combined_agreement),
    y = Combined_agreement
  )
) +

  geom_col(
    fill = "#3978B5",
    width = 0.65
  ) +

  geom_text(
    aes(label = sprintf("%.4f", Combined_agreement)),
    hjust = -0.15,
    size = 4
  ) +

  coord_flip(
    ylim = c(
      min(0, method_ranking$Combined_agreement),
      1.10
    )
  ) +

  labs(
    title = "ICI_cRA: Inter-method agreement ranking",
    subtitle = "Equal weighting of Spearman and Pearson",
    x = NULL,
    y = "Combined agreement"
  ) +

  theme_minimal(base_size = 13) +

  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.major.y = element_blank()
  )

save_plot(
  p_ranking,
  "ICI_cRA_agreement_ranking",
  8,
  5
)

# ============================================================
# 12. Module-specific agreement heatmap
# ============================================================

module_plot_data <- all_correlations

module_plot_data$Pair <- paste(
  module_plot_data$Method1,
  module_plot_data$Method2,
  sep = " vs "
)

module_plot_data$Module <- factor(
  module_plot_data$Module,
  levels = rev(module_summary$Module)
)

pair_labels <- vapply(
  method_pairs,
  function(x) paste(x, collapse = " vs "),
  character(1)
)

module_plot_data$Pair <- factor(
  module_plot_data$Pair,
  levels = pair_labels
)

p_module <- ggplot(
  module_plot_data,
  aes(
    x = Pair,
    y = Module,
    fill = Combined_agreement
  )
) +

  geom_tile(
    color = "white",
    linewidth = 0.25
  ) +

  scale_fill_gradient2(
    low = "#B2182B",
    mid = "white",
    high = "#2166AC",
    midpoint = 0,
    limits = c(-1, 1)
  ) +

  labs(
    title = "ICI_cRA: Module-specific agreement",
    subtitle = "61 modules across six method pairs",
    x = NULL,
    y = NULL,
    fill = "Agreement"
  ) +

  theme_minimal(base_size = 11) +

  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    axis.text.y = element_text(size = 8),
    plot.title = element_text(face = "bold")
  )

save_plot(
  p_module,
  "ICI_cRA_module_agreement_heatmap",
  11,
  16
)

# ============================================================
# 13. Methodological documentation
# ============================================================

writeLines(
  c(
    "Inter-method agreement analysis.",
    "All 7788 cells from the joint RA and ICI dataset.",
    "Four scoring methods and 61 modules.",
    "Six unique method pairs.",
    "Correlations calculated across individual cells.",
    "Module-level correlations averaged equally.",
    "Spearman and Pearson weighted equally.",
    "Self-correlations excluded from method ranking.",
    "Th2_module excluded before scoring.",
    "GSVA internally removed CR2 from Naive_B_cell_module.",
    "Naive B cell module agreement therefore compares slightly different gene sets.",
    "No additional score normalization performed.",
    "Agreement does not establish biological accuracy.",
    "Pooled agreement does not establish agreement within each disease separately."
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
# 14. Final validation
# ============================================================

stopifnot(
  nrow(all_correlations) == 366,
  nrow(pair_summary) == 6,
  nrow(module_summary) == 61,
  nrow(method_ranking) == 4,
  all(method_ranking$Compared_methods == 3)
)

cat("\n===== FINAL VALIDATION =====\n")

cat("Cells:", length(cell_ids), "\n")
cat("Modules:", length(modules), "\n")
cat("Methods:", length(methods), "\n")
cat("Unique method pairs:", length(method_pairs), "\n")

cat(
  "Spearman correlations:",
  length(all_correlations$Spearman),
  "\n"
)

cat(
  "Pearson correlations:",
  length(all_correlations$Pearson),
  "\n"
)

cat(
  "Total correlations:",
  2 * nrow(all_correlations),
  "\n"
)

cat(
  "Missing correlations:",
  sum(is.na(all_correlations$Spearman)) +
  sum(is.na(all_correlations$Pearson)),
  "\n"
)

cat("Self-correlations excluded: PASS\n")
cat("Symmetric matrices: PASS\n")

cat("\n===== HIGHEST AGREEMENT METHOD =====\n")

print(
  method_ranking[
    method_ranking$Agreement_rank == 1,
  ]
)

cat("\nResults directory:", rdir, "\n")
cat("Figures directory:", fdir, "\n")

cat(
  "Runtime:",
  as.numeric(
    difftime(Sys.time(), start, units = "secs")
  ),
  "seconds\n"
)

cat("\nINTER-METHOD AGREEMENT COMPLETED\n")