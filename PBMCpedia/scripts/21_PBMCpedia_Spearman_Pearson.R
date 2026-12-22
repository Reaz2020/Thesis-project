# ============================================================
# Script 21: PBMCpedia inter-method agreement
# Spearman and Pearson correlations
# 10,000 cells | 62 modules | 9 scoring methods
# ============================================================

suppressPackageStartupMessages(library(ggplot2))

start <- Sys.time()

root <- "PBMCpedia"

rdir <- file.path(root, "results/inter_method_agreement")
fdir <- file.path(root, "figures/inter_method_agreement")

dir.create(rdir, recursive = TRUE, showWarnings = FALSE)
dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 1. Load validated module scores
# ============================================================

S <- readRDS(file.path(
  root,
  "results/score_validation/PBMCpedia_validated_9_methods.rds"
))

# Same method ordering as original WuImmune heatmaps

methods <- c(
  "AddModuleScore",
  "UCell",
  "AUCell",
  "JASMINE",
  "VISION",
  "GSVA",
  "singscore",
  "MeanExpr",
  "ssGSEA"
)

ids <- rownames(S[[methods[1]]])
modules <- colnames(S[[methods[1]]])

# ============================================================
# 2. Input validation
# ============================================================

stopifnot(
  length(S) == 9,
  setequal(names(S), methods),
  length(ids) == 10000,
  length(modules) == 62,
  !anyDuplicated(ids),
  !anyDuplicated(modules)
)

for (m in methods) {

  stopifnot(
    identical(rownames(S[[m]]), ids),
    setequal(colnames(S[[m]]), modules),
    all(is.finite(S[[m]])),
    all(apply(S[[m]], 2, sd) > 0)
  )

  S[[m]] <- S[[m]][
    ids, modules, drop = FALSE
  ]
}

cat("\n===== INTER-METHOD AGREEMENT =====\n")
cat("Cells:", length(ids), "\n")
cat("Modules:", length(modules), "\n")
cat("Methods:", length(methods), "\n")
cat("Input validation: PASS\n")

# ============================================================
# 3. Prepare correlation matrices
# ============================================================

n_methods <- length(methods)
n_modules <- length(modules)

spearman_array <- array(
  NA_real_,
  dim = c(n_methods, n_methods, n_modules),
  dimnames = list(methods, methods, modules)
)

pearson_array <- spearman_array

pair_indices <- which(
  upper.tri(matrix(0, n_methods, n_methods)),
  arr.ind = TRUE
)

stopifnot(nrow(pair_indices) == 36)

results <- vector("list", n_modules)

# ============================================================
# 4. Calculate correlations for each module
# ============================================================

for (i in seq_along(modules)) {

  mod <- modules[i]

  # Same cells, same module, nine method score vectors

  score_matrix <- sapply(
    methods,
    function(m) S[[m]][, mod]
  )

  stopifnot(
    nrow(score_matrix) == 10000,
    ncol(score_matrix) == 9,
    all(is.finite(score_matrix))
  )

  spearman_matrix <- cor(
    score_matrix,
    method = "spearman",
    use = "everything"
  )

  pearson_matrix <- cor(
    score_matrix,
    method = "pearson",
    use = "everything"
  )

  stopifnot(
    all(is.finite(spearman_matrix)),
    all(is.finite(pearson_matrix)),
    isSymmetric(spearman_matrix),
    isSymmetric(pearson_matrix)
  )

  spearman_array[, , i] <- spearman_matrix
  pearson_array[, , i] <- pearson_matrix

  results[[i]] <- data.frame(
    Module = mod,
    Method1 = methods[pair_indices[, 1]],
    Method2 = methods[pair_indices[, 2]],
    Cells = length(ids),
    Spearman = spearman_matrix[pair_indices],
    Pearson = pearson_matrix[pair_indices],
    stringsAsFactors = FALSE
  )

  cat(
    "Completed:", i, "/", n_modules,
    "|", mod, "\n"
  )
}

all_correlations <- do.call(rbind, results)

stopifnot(
  nrow(all_correlations) == 2232,
  all(is.finite(all_correlations$Spearman)),
  all(is.finite(all_correlations$Pearson)),
  all(abs(all_correlations$Spearman) <= 1 + 1e-12),
  all(abs(all_correlations$Pearson) <= 1 + 1e-12)
)

# ============================================================
# 5. Save module-level correlations
# ============================================================

write.csv(
  all_correlations,
  file.path(
    rdir,
    "PBMCpedia_all_module_correlations.csv"
  ),
  row.names = FALSE
)

saveRDS(
  list(
    Spearman = spearman_array,
    Pearson = pearson_array
  ),
  file.path(
    rdir,
    "PBMCpedia_module_correlation_matrices.rds"
  )
)

# ============================================================
# 6. Average correlations across all 62 modules
# ============================================================

mean_spearman <- apply(
  spearman_array,
  c(1, 2),
  mean
)

mean_pearson <- apply(
  pearson_array,
  c(1, 2),
  mean
)

stopifnot(
  isSymmetric(mean_spearman),
  isSymmetric(mean_pearson),
  all(abs(diag(mean_spearman) - 1) < 1e-12),
  all(abs(diag(mean_pearson) - 1) < 1e-12)
)

write.csv(
  mean_spearman,
  file.path(
    rdir,
    "PBMCpedia_All_cells_Mean_Spearman_matrix.csv"
  )
)

write.csv(
  mean_pearson,
  file.path(
    rdir,
    "PBMCpedia_All_cells_Mean_Pearson_matrix.csv"
  )
)

cat("\n===== MEAN SPEARMAN MATRIX =====\n")
print(round(mean_spearman, 4))

cat("\n===== MEAN PEARSON MATRIX =====\n")
print(round(mean_pearson, 4))

# ============================================================
# 7. Mean agreement for every unique method pair
# ============================================================

pair_summary <- data.frame(
  Method1 = methods[pair_indices[, 1]],
  Method2 = methods[pair_indices[, 2]],
  Modules = n_modules,
  Mean_Spearman = mean_spearman[pair_indices],
  Mean_Pearson = mean_pearson[pair_indices]
)

pair_summary$Combined_agreement <- (
  pair_summary$Mean_Spearman +
  pair_summary$Mean_Pearson
) / 2

write.csv(
  pair_summary,
  file.path(rdir, "PBMCpedia_method_pair_summary.csv"),
  row.names = FALSE
)

cat("\n===== STRONGEST SPEARMAN PAIR =====\n")

print(
  pair_summary[
    which.max(pair_summary$Mean_Spearman), ],
  row.names = FALSE
)

cat("\n===== WEAKEST SPEARMAN PAIR =====\n")

print(
  pair_summary[
    which.min(pair_summary$Mean_Spearman), ],
  row.names = FALSE
)

cat("\n===== STRONGEST PEARSON PAIR =====\n")

print(
  pair_summary[
    which.max(pair_summary$Mean_Pearson), ],
  row.names = FALSE
)

cat("\n===== WEAKEST PEARSON PAIR =====\n")

print(
  pair_summary[
    which.min(pair_summary$Mean_Pearson), ],
  row.names = FALSE
)

# ============================================================
# 8. Method agreement ranking
# Exclude diagonal self-correlations
# ============================================================

sp_off <- mean_spearman
pe_off <- mean_pearson

diag(sp_off) <- NA_real_
diag(pe_off) <- NA_real_

ranking <- data.frame(
  Method = methods,

  Mean_Spearman = rowMeans(
    sp_off, na.rm = TRUE
  ),

  Mean_Pearson = rowMeans(
    pe_off, na.rm = TRUE
  ),

  Compared_methods = 8,

  row.names = NULL
)

ranking$Combined_agreement <- (
  ranking$Mean_Spearman +
  ranking$Mean_Pearson
) / 2

ranking$Spearman_rank <- rank(
  -ranking$Mean_Spearman,
  ties.method = "min"
)

ranking$Pearson_rank <- rank(
  -ranking$Mean_Pearson,
  ties.method = "min"
)

ranking$Agreement_rank <- rank(
  -ranking$Combined_agreement,
  ties.method = "min"
)

ranking <- ranking[
  order(ranking$Agreement_rank), ]

rownames(ranking) <- NULL

write.csv(
  ranking,
  file.path(
    rdir,
    "PBMCpedia_combined_agreement_ranking.csv"
  ),
  row.names = FALSE
)

cat("\n===== COMBINED AGREEMENT RANKING =====\n")

print(ranking, row.names = FALSE)

# ============================================================
# 9. Heatmap function
# Match original WuImmune visual style
# ============================================================

make_heatmap <- function(mat, metric) {

  d <- as.data.frame(as.table(mat))

  colnames(d) <- c(
    "Method1", "Method2", "Correlation"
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
      colour = "white",
      linewidth = 0.8
    ) +

    geom_text(
      aes(label = sprintf("%.3f", Correlation)),
      colour = "black",
      size = 4.5
    ) +

    scale_fill_gradient2(
      low = "#67A9CF",
      mid = "#FFFFFF",
      high = "#EF8A62",
      midpoint = 0,
      limits = c(-1, 1),
      breaks = c(-1, -0.5, 0, 0.5, 1),
      name = paste("Mean", metric)
    ) +

    coord_fixed() +

    labs(
      title = paste(
        "Mean", metric, "- All cells"
      ),

      subtitle =
        "10,000 cells | 62 modules | 9 methods",

      x = NULL,
      y = NULL
    ) +

    theme_minimal(base_size = 13) +

    theme(
      panel.grid = element_blank(),

      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        colour = "black"
      ),

      axis.text.y = element_text(
        colour = "black"
      ),

      plot.title = element_text(
        face = "bold",
        size = 19
      ),

      plot.subtitle = element_text(
        size = 13
      ),

      legend.position = "right"
    )
}

p_spearman <- make_heatmap(
  mean_spearman,
  "Spearman"
)

p_pearson <- make_heatmap(
  mean_pearson,
  "Pearson"
)

# ============================================================
# 10. Save Spearman and Pearson heatmaps
# ============================================================

for (ext in c("png", "pdf")) {

  ggsave(
    file.path(
      fdir,
      paste0(
        "PBMCpedia_Mean_Spearman_heatmap.", ext
      )
    ),
    plot = p_spearman,
    width = 12,
    height = 10,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(
      fdir,
      paste0(
        "PBMCpedia_Mean_Pearson_heatmap.", ext
      )
    ),
    plot = p_pearson,
    width = 12,
    height = 10,
    dpi = 300,
    bg = "white"
  )
}

# ============================================================
# 11. Combined agreement ranking plot
# ============================================================

rank_plot <- ranking

rank_plot$Method <- factor(
  rank_plot$Method,
  levels = rev(ranking$Method)
)

rank_plot$Colour <- ifelse(
  rank_plot$Agreement_rank <= 4,
  "#245B85",
  "#8AA9BF"
)

p_ranking <- ggplot(
  rank_plot,
  aes(
    x = Method,
    y = Combined_agreement,
    fill = Colour
  )
) +

  geom_col(width = 0.65) +

  geom_text(
    aes(label = sprintf("%.4f", Combined_agreement)),
    hjust = -0.15,
    size = 4.5
  ) +

  scale_fill_identity() +

  coord_flip() +

  scale_y_continuous(
    limits = c(
      min(0, min(rank_plot$Combined_agreement) - 0.05),
      1.12
    ),
    breaks = seq(-1, 1, 0.2)
  ) +

  labs(
    title = "PBMCpedia combined method agreement",

    subtitle =
      "Equal weighting of Spearman and Pearson",

    x = NULL,

    y = "Mean agreement with the other eight methods"
  ) +

  theme_minimal(base_size = 13) +

  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),

    axis.text.y = element_text(
      colour = "black"
    ),

    plot.title = element_text(
      face = "bold"
    )
  )

for (ext in c("png", "pdf")) {

  ggsave(
    file.path(
      fdir,
      paste0(
        "PBMCpedia_agreement_ranking.", ext
      )
    ),
    plot = p_ranking,
    width = 13,
    height = 6,
    dpi = 300,
    bg = "white"
  )
}

# ============================================================
# 12. Methodological documentation
# ============================================================

writeLines(
  c(
    "Inter-method agreement using validated original scores.",
    "All 10000 selected cells included.",
    "All 62 modules included.",
    "Nine scoring methods and 36 unique method pairs.",
    "Spearman compares cell rankings.",
    "Pearson measures linear association.",
    "Correlations calculated independently for each module.",
    "Pairwise means calculated across all 62 modules.",
    "Self-correlations excluded from method ranking.",
    "Spearman and Pearson receive equal weighting.",
    "No biological target annotations required.",
    "Agreement does not establish biological accuracy.",
    "No module scores recalculated."
  ),
  file.path(rdir, "methodological_notes.txt")
)

capture.output(
  sessionInfo(),
  file = file.path(rdir, "sessionInfo.txt")
)

# ============================================================
# 13. Final validation summary
# ============================================================

cat("\n===== FINAL VALIDATION =====\n")

cat("Cells:", length(ids), "\n")
cat("Modules:", length(modules), "\n")
cat("Methods:", length(methods), "\n")
cat("Unique method pairs:", nrow(pair_indices), "\n")

cat(
  "Spearman correlations:",
  nrow(all_correlations), "\n"
)

cat(
  "Pearson correlations:",
  nrow(all_correlations), "\n"
)

cat(
  "Total correlations:",
  nrow(all_correlations) * 2, "\n"
)

cat(
  "Missing correlations:",
  sum(is.na(all_correlations$Spearman)) +
  sum(is.na(all_correlations$Pearson)),
  "\n"
)

cat("Self-correlations excluded: PASS\n")
cat("Symmetric matrices: PASS\n")
cat("Figure files: 6\n")

cat("\n===== HIGHEST AGREEMENT METHOD =====\n")

print(ranking[1, ], row.names = FALSE)

cat("\nResults directory:", rdir, "\n")
cat("Figures directory:", fdir, "\n")

cat(
  "Runtime:",
  as.numeric(difftime(
    Sys.time(), start, units = "secs"
  )),
  "seconds\n"
)

cat("\nINTER-METHOD AGREEMENT COMPLETED\n")