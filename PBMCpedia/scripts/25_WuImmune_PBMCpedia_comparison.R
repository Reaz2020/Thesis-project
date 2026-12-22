# ============================================================
# Script 25: WuImmune vs PBMCpedia cross-dataset comparison
# Matched AUROC, agreement and method ranking
# No rescoring required
# ============================================================

suppressPackageStartupMessages(library(ggplot2))

start <- Sys.time()

rdir <- "PBMCpedia/results/cross_dataset_comparison"
fdir <- "PBMCpedia/figures/cross_dataset_comparison"

dir.create(rdir, recursive = TRUE, showWarnings = FALSE)
dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

methods <- c(
  "AddModuleScore", "UCell", "AUCell",
  "JASMINE", "VISION", "GSVA",
  "singscore", "MeanExpr", "ssGSEA"
)

# ============================================================
# 1. Load original AUROC results
# ============================================================

wu <- read.csv(
  "results/original_AUROC_15_modules/all.csv",
  stringsAsFactors = FALSE
)

pb <- read.csv(
  "PBMCpedia/results/AUROC/PBMCpedia_AUROC_all.csv",
  stringsAsFactors = FALSE
)

stopifnot(
  nrow(wu) == 135,
  nrow(pb) == 126,
  setequal(wu$Method, methods),
  setequal(pb$Method, methods),
  !anyDuplicated(wu[, c("Module", "Method")]),
  !anyDuplicated(pb[, c("Module", "Method")])
)

# ============================================================
# 2. Define comparable modules
# ============================================================

matched_modules <- c(
  "B_cell_identity_module",
  "Naive_B_cell_module",
  "Memory_B_cell_module",
  "CD4_identity_module",
  "CD8_identity_module",
  "Treg_module",
  "cDC1_identity_module",
  "cDC2_identity_module",
  "pDC_identity_module",
  "Proliferating_module"
)

stopifnot(
  setequal(
    intersect(unique(wu$Module), unique(pb$Module)),
    matched_modules
  )
)

wu_matched <- wu[
  wu$Module %in% matched_modules, ]

pb_matched <- pb[
  pb$Module %in% matched_modules, ]

stopifnot(
  nrow(wu_matched) == 90,
  nrow(pb_matched) == 90,
  all(wu_matched$Total_cells == 50063),
  all(pb_matched$Total_cells == 10000)
)

cat("\n===== MATCHED MODULE VALIDATION =====\n")
cat("Comparable modules: 10\n")
cat("Identity modules: 9\n")
cat("Functional modules: 1\n")
cat("WuImmune AUROC values: 90\n")
cat("PBMCpedia AUROC values: 90\n")
cat("Validation: PASS\n")

# ============================================================
# 3. Merge matched AUROC results
# ============================================================

matched <- merge(

  wu_matched[, c(
    "Module", "Method", "AUROC",
    "Target_population", "Target_cells"
  )],

  pb_matched[, c(
    "Module", "Method", "AUROC",
    "Target_population", "Target_cells"
  )],

  by = c("Module", "Method"),
  suffixes = c("_WuImmune", "_PBMCpedia")
)

matched$Group <- ifelse(
  matched$Module == "Proliferating_module",
  "State_shared",
  "Identity"
)

matched$AUROC_difference <-
  matched$AUROC_PBMCpedia -
  matched$AUROC_WuImmune

stopifnot(
  nrow(matched) == 90,
  all(is.finite(matched$AUROC_WuImmune)),
  all(is.finite(matched$AUROC_PBMCpedia))
)

write.csv(
  matched,
  file.path(rdir, "Matched_AUROC_comparison.csv"),
  row.names = FALSE
)

# ============================================================
# 4. Matched AUROC comparison by method
# ============================================================

auc_summary <- do.call(
  rbind,

  lapply(methods, function(m) {

    d <- matched[matched$Method == m, ]

    id <- d$Group == "Identity"
    st <- d$Group == "State_shared"

    w_id <- mean(d$AUROC_WuImmune[id])
    p_id <- mean(d$AUROC_PBMCpedia[id])

    w_st <- mean(d$AUROC_WuImmune[st])
    p_st <- mean(d$AUROC_PBMCpedia[st])

    data.frame(
      Method = m,

      WuImmune_identity = w_id,
      PBMCpedia_identity = p_id,

      WuImmune_functional = w_st,
      PBMCpedia_functional = p_st,

      WuImmune_equal_group = (w_id + w_st) / 2,
      PBMCpedia_equal_group = (p_id + p_st) / 2,

      WuImmune_equal_module =
        mean(d$AUROC_WuImmune),

      PBMCpedia_equal_module =
        mean(d$AUROC_PBMCpedia)
    )
  })
)

auc_summary$AUROC_difference <-
  auc_summary$PBMCpedia_equal_module -
  auc_summary$WuImmune_equal_module

auc_summary$WuImmune_rank <- rank(
  -auc_summary$WuImmune_equal_module,
  ties.method = "min"
)

auc_summary$PBMCpedia_rank <- rank(
  -auc_summary$PBMCpedia_equal_module,
  ties.method = "min"
)

write.csv(
  auc_summary,
  file.path(rdir, "Matched_AUROC_method_summary.csv"),
  row.names = FALSE
)

cat("\n===== MATCHED AUROC SUMMARY =====\n")

print(auc_summary, row.names = FALSE)

# ============================================================
# 5. AUROC comparison by module
# ============================================================

module_summary <- do.call(
  rbind,

  lapply(matched_modules, function(mod) {

    d <- matched[matched$Module == mod, ]

    data.frame(
      Module = mod,

      WuImmune_mean =
        mean(d$AUROC_WuImmune),

      PBMCpedia_mean =
        mean(d$AUROC_PBMCpedia),

      Difference =
        mean(d$AUROC_difference)
    )
  })
)

write.csv(
  module_summary,
  file.path(rdir, "Matched_AUROC_module_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 6. Load original agreement matrices
# ============================================================

read_matrix <- function(path) {

  x <- as.matrix(
    read.csv(
      path,
      row.names = 1,
      check.names = FALSE
    )
  )

  stopifnot(
    is.numeric(x),
    setequal(rownames(x), methods),
    setequal(colnames(x), methods)
  )

  x <- x[methods, methods, drop = FALSE]

  stopifnot(
    all(is.finite(x)),
    max(abs(x - t(x))) < 1e-10,
    all(abs(diag(x) - 1) < 1e-10)
  )

  x
}

wu_sp <- read_matrix(
  "results/nine_methods/WuImmune_All_cells_Mean_Spearman_matrix.csv"
)

wu_pe <- read_matrix(
  "results/nine_methods/WuImmune_All_cells_Mean_Pearson_matrix.csv"
)

pb_sp <- read_matrix(
  "PBMCpedia/results/inter_method_agreement/PBMCpedia_All_cells_Mean_Spearman_matrix.csv"
)

pb_pe <- read_matrix(
  "PBMCpedia/results/inter_method_agreement/PBMCpedia_All_cells_Mean_Pearson_matrix.csv"
)

# ============================================================
# 7. Compare all 36 unique method pairs
# ============================================================

pairs <- which(
  upper.tri(wu_sp),
  arr.ind = TRUE
)

agreement_pairs <- data.frame(
  Method1 = methods[pairs[, 1]],
  Method2 = methods[pairs[, 2]],

  WuImmune_Spearman = wu_sp[pairs],
  PBMCpedia_Spearman = pb_sp[pairs],

  WuImmune_Pearson = wu_pe[pairs],
  PBMCpedia_Pearson = pb_pe[pairs]
)

agreement_pairs$Spearman_difference <-
  agreement_pairs$PBMCpedia_Spearman -
  agreement_pairs$WuImmune_Spearman

agreement_pairs$Pearson_difference <-
  agreement_pairs$PBMCpedia_Pearson -
  agreement_pairs$WuImmune_Pearson

stopifnot(nrow(agreement_pairs) == 36)

write.csv(
  agreement_pairs,
  file.path(rdir, "Agreement_pair_comparison.csv"),
  row.names = FALSE
)

# ============================================================
# 8. Compare method agreement rankings
# ============================================================

off_diagonal_mean <- function(x) {

  diag(x) <- NA_real_

  rowMeans(x, na.rm = TRUE)
}

agreement_summary <- data.frame(
  Method = methods,

  WuImmune_Spearman = off_diagonal_mean(wu_sp),
  PBMCpedia_Spearman = off_diagonal_mean(pb_sp),

  WuImmune_Pearson = off_diagonal_mean(wu_pe),
  PBMCpedia_Pearson = off_diagonal_mean(pb_pe),

  row.names = NULL
)

agreement_summary$WuImmune_agreement <- (
  agreement_summary$WuImmune_Spearman +
  agreement_summary$WuImmune_Pearson
) / 2

agreement_summary$PBMCpedia_agreement <- (
  agreement_summary$PBMCpedia_Spearman +
  agreement_summary$PBMCpedia_Pearson
) / 2

agreement_summary$Difference <-
  agreement_summary$PBMCpedia_agreement -
  agreement_summary$WuImmune_agreement

agreement_summary$WuImmune_rank <- rank(
  -agreement_summary$WuImmune_agreement,
  ties.method = "min"
)

agreement_summary$PBMCpedia_rank <- rank(
  -agreement_summary$PBMCpedia_agreement,
  ties.method = "min"
)

write.csv(
  agreement_summary,
  file.path(rdir, "Agreement_method_comparison.csv"),
  row.names = FALSE
)

cat("\n===== AGREEMENT COMPARISON =====\n")

print(agreement_summary, row.names = FALSE)

# ============================================================
# 9. Cross-dataset agreement pattern consistency
# ============================================================

pattern_summary <- data.frame(

  Metric = c(
    "Spearman agreement pattern",
    "Pearson agreement pattern"
  ),

  Pearson_between_datasets = c(
    cor(wu_sp[pairs], pb_sp[pairs],
        method = "pearson"),

    cor(wu_pe[pairs], pb_pe[pairs],
        method = "pearson")
  ),

  Spearman_between_datasets = c(
    cor(wu_sp[pairs], pb_sp[pairs],
        method = "spearman"),

    cor(wu_pe[pairs], pb_pe[pairs],
        method = "spearman")
  )
)

write.csv(
  pattern_summary,
  file.path(rdir, "Agreement_pattern_consistency.csv"),
  row.names = FALSE
)

cat("\n===== AGREEMENT PATTERN CONSISTENCY =====\n")

print(pattern_summary, row.names = FALSE)

# ============================================================
# 10. Compare original dataset-specific final rankings
# ============================================================

# Original WuImmune ranks transcribed from
# the approved two-stage ranking presentation.
# These are descriptive dataset-specific ranks.

wu_final <- data.frame(

  Method = c(
    "VISION", "AddModuleScore", "UCell",
    "MeanExpr", "GSVA", "singscore",
    "AUCell", "ssGSEA", "JASMINE"
  ),

  WuImmune_final_rank = c(
    1, 2, 3, 3, 5, 5, 7, 8, 9
  )
)

pb_final <- read.csv(
  "PBMCpedia/results/final_ranking/PBMCpedia_final_two_stage_ranking.csv",
  stringsAsFactors = FALSE
)

rank_comparison <- merge(

  wu_final,

  pb_final[, c(
    "Method", "Overall_rank",
    "Biological_rank", "Agreement_rank",
    "AUROC_rank"
  )],

  by = "Method"
)

names(rank_comparison)[
  names(rank_comparison) == "Overall_rank"
] <- "PBMCpedia_final_rank"

rank_comparison$Rank_change <-
  rank_comparison$PBMCpedia_final_rank -
  rank_comparison$WuImmune_final_rank

original_shortlist <- c(
  "VISION", "AddModuleScore",
  "UCell", "MeanExpr"
)

rank_comparison$Original_shortlist <-
  rank_comparison$Method %in% original_shortlist

rank_comparison <- rank_comparison[
  order(rank_comparison$WuImmune_final_rank), ]

stopifnot(nrow(rank_comparison) == 9)

write.csv(
  rank_comparison,
  file.path(rdir, "Final_rank_comparison.csv"),
  row.names = FALSE
)

# ============================================================
# 11. Matched AUROC heatmaps
# ============================================================

clean_name <- function(x) {
  gsub("_", " ", sub("_module$", "", x))
}

auc_plot_data <- rbind(

  data.frame(
    Module = matched$Module,
    Method = matched$Method,
    AUROC = matched$AUROC_WuImmune,
    Dataset = "WuImmune"
  ),

  data.frame(
    Module = matched$Module,
    Method = matched$Method,
    AUROC = matched$AUROC_PBMCpedia,
    Dataset = "PBMCpedia"
  )
)

auc_plot_data$Dataset <- factor(
  auc_plot_data$Dataset,
  levels = c("WuImmune", "PBMCpedia")
)

auc_plot_data$Module <- factor(
  clean_name(auc_plot_data$Module),
  levels = rev(clean_name(matched_modules))
)

auc_plot_data$Method <- factor(
  auc_plot_data$Method,
  levels = methods
)

p_auc <- ggplot(
  auc_plot_data,
  aes(Method, Module, fill = AUROC)
) +

  geom_tile(colour = "white") +

  geom_text(
    aes(label = sprintf("%.3f", AUROC)),
    size = 3
  ) +

  facet_wrap(~ Dataset, nrow = 1) +

  scale_fill_gradient2(
    low = "#EF8A62",
    mid = "#FFFFFF",
    high = "#238B8D",
    midpoint = 0.5,
    limits = c(0, 1)
  ) +

  labs(
    title = "Matched biological AUROC comparison",
    subtitle = "10 comparable modules | 9 methods",
    x = NULL,
    y = NULL
  ) +

  theme_minimal(base_size = 12) +

  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 45, hjust = 1
    ),
    strip.text = element_text(
      face = "bold", size = 14
    ),
    plot.title = element_text(face = "bold")
  )

# ============================================================
# 12. Matched AUROC difference heatmap
# ============================================================

delta <- matched

delta$Module <- factor(
  clean_name(delta$Module),
  levels = rev(clean_name(matched_modules))
)

delta$Method <- factor(
  delta$Method,
  levels = methods
)

limit <- max(
  abs(delta$AUROC_difference),
  0.01
)

p_delta <- ggplot(
  delta,
  aes(Method, Module, fill = AUROC_difference)
) +

  geom_tile(colour = "white") +

  geom_text(
    aes(label = sprintf("%+.3f", AUROC_difference)),
    size = 3.5
  ) +

  scale_fill_gradient2(
    low = "#EF8A62",
    mid = "#FFFFFF",
    high = "#2166AC",
    midpoint = 0,
    limits = c(-limit, limit),
    name = "Difference"
  ) +

  labs(
    title = "Change in matched AUROC",
    subtitle = "PBMCpedia minus WuImmune",
    x = NULL,
    y = NULL
  ) +

  theme_minimal(base_size = 12) +

  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 45, hjust = 1
    ),
    plot.title = element_text(face = "bold")
  )

# ============================================================
# 13. Agreement comparison plot
# ============================================================

agreement_plot <- rbind(

  data.frame(
    Method = agreement_summary$Method,
    Agreement = agreement_summary$WuImmune_agreement,
    Dataset = "WuImmune"
  ),

  data.frame(
    Method = agreement_summary$Method,
    Agreement = agreement_summary$PBMCpedia_agreement,
    Dataset = "PBMCpedia"
  )
)

agreement_plot$Method <- factor(
  agreement_plot$Method,

  levels = agreement_summary$Method[
    order(agreement_summary$WuImmune_agreement)
  ]
)

p_agreement <- ggplot(
  agreement_plot,
  aes(Method, Agreement, fill = Dataset)
) +

  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.7
  ) +

  geom_text(
    aes(label = sprintf("%.3f", Agreement)),
    position = position_dodge(width = 0.75),
    hjust = -0.15,
    size = 3.5
  ) +

  scale_fill_manual(
    values = c(
      WuImmune = "#245B85",
      PBMCpedia = "#8AA9BF"
    )
  ) +

  coord_flip() +

  scale_y_continuous(
    limits = c(0, 1.12)
  ) +

  labs(
    title = "Cross-dataset inter-method agreement",
    subtitle = "62 modules | Equal Spearman and Pearson weighting",
    x = NULL,
    y = "Combined mean agreement"
  ) +

  theme_minimal(base_size = 13) +

  theme(
    legend.position = "bottom",
    panel.grid.major.y = element_blank(),
    plot.title = element_text(face = "bold")
  )

# ============================================================
# 14. Pairwise agreement reproducibility
# ============================================================

pair_plot <- rbind(

  data.frame(
    WuImmune = wu_sp[pairs],
    PBMCpedia = pb_sp[pairs],
    Metric = "Spearman"
  ),

  data.frame(
    WuImmune = wu_pe[pairs],
    PBMCpedia = pb_pe[pairs],
    Metric = "Pearson"
  )
)

p_pairs <- ggplot(
  pair_plot,
  aes(WuImmune, PBMCpedia)
) +

  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +

  geom_point(
    colour = "#245B85",
    size = 3,
    alpha = 0.85
  ) +

  facet_wrap(~ Metric) +

  coord_equal(
    xlim = c(-1, 1),
    ylim = c(-1, 1)
  ) +

  labs(
    title = "Reproducibility of method agreement patterns",
    subtitle = "36 unique method pairs per metric"
  ) +

  theme_bw(base_size = 12) +

  theme(
    plot.title = element_text(face = "bold")
  )

# ============================================================
# 15. Final ranking comparison plot
# ============================================================

p_rank <- ggplot(rank_comparison) +

  geom_segment(
    aes(
      x = 1,
      xend = 2,
      y = WuImmune_final_rank,
      yend = PBMCpedia_final_rank,
      colour = Original_shortlist
    ),
    linewidth = 1.1,
    alpha = 0.8
  ) +

  geom_point(
    aes(x = 1, y = WuImmune_final_rank),
    size = 3
  ) +

  geom_point(
    aes(x = 2, y = PBMCpedia_final_rank),
    size = 3
  ) +

  geom_text(
    aes(
      x = 0.98,
      y = WuImmune_final_rank,
      label = Method
    ),
    hjust = 1,
    position = position_jitter(
      width = 0,
      height = 0.15,
      seed = 42
    ),
    size = 3.5
  ) +

  geom_text(
    aes(
      x = 2.02,
      y = PBMCpedia_final_rank,
      label = Method
    ),
    hjust = 0,
    position = position_jitter(
      width = 0,
      height = 0.18,
      seed = 42
    ),
    size = 3.5
  ) +

  scale_colour_manual(
    values = c(
      "TRUE" = "#245B85",
      "FALSE" = "#B0B0B0"
    ),
    name = "Original shortlist"
  ) +

  scale_x_continuous(
    breaks = c(1, 2),
    labels = c("WuImmune", "PBMCpedia"),
    limits = c(0.35, 2.65)
  ) +

  scale_y_reverse(
    breaks = 1:9
  ) +

  labs(
    title = "Dataset-specific final method rankings",
    subtitle = "Descriptive comparison: biological target sets differ",
    x = NULL,
    y = "Overall rank"
  ) +

  theme_minimal(base_size = 13) +

  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold")
  )

# ============================================================
# 16. Save figures
# ============================================================

plots <- list(
  Matched_AUROC_heatmaps = p_auc,
  Matched_AUROC_difference = p_delta,
  Agreement_comparison = p_agreement,
  Agreement_pair_reproducibility = p_pairs,
  Final_rank_comparison = p_rank
)

for (name in names(plots)) {

  for (ext in c("png", "pdf")) {

    ggsave(
      file.path(
        fdir,
        paste0(name, ".", ext)
      ),

      plot = plots[[name]],

      width = if (
        name == "Matched_AUROC_heatmaps"
      ) 20 else 13,

      height = 8,
      dpi = 300,
      bg = "white"
    )
  }

  cat("Plot saved:", name, "\n")
}

# ============================================================
# 17. Methodological documentation
# ============================================================

writeLines(
  c(
    "Cross-dataset comparison uses saved original scores and results.",
    "Matched AUROC: nine identity modules and one functional module.",
    "Target versus all remaining cells in each dataset.",
    "Target labels are comparable proxies, not identical populations.",
    "Equal-module weighting is the primary matched AUROC summary.",
    "Equal-group weighting also reported for sensitivity analysis.",
    "Equal-group weighting assigns proliferation 50 percent weight.",
    "Agreement comparison includes all 62 modules.",
    "Agreement pattern correlation uses 36 unique method pairs.",
    "Method pairs are not independent biological replicates.",
    "Original final rankings are compared descriptively.",
    "Biological target sets and population composition differ.",
    "Gene coverage and expression backgrounds also differ.",
    "AUROC remains outside the original two-stage composite.",
    "No statistical superiority is established.",
    "No original scores were recalculated."
  ),
  file.path(rdir, "methodological_notes.txt")
)

capture.output(
  sessionInfo(),
  file = file.path(rdir, "sessionInfo.txt")
)

# ============================================================
# 18. Final summary
# ============================================================

cat("\n===== FINAL CROSS-DATASET COMPARISON =====\n")

cat("WuImmune cells: 50063\n")
cat("PBMCpedia cells: 10000\n")
cat("Matched biological modules: 10\n")
cat("Matched AUROC comparisons: 90\n")
cat("Agreement modules: 62\n")
cat("Agreement method pairs: 36\n")
cat("Methods compared: 9\n")
cat("Figure files: 10\n")

cat("\n===== FINAL RANK COMPARISON =====\n")

print(rank_comparison, row.names = FALSE)

cat("\nResults directory:", rdir, "\n")
cat("Figures directory:", fdir, "\n")

cat(
  "Runtime:",
  as.numeric(difftime(
    Sys.time(), start, units = "secs"
  )),
  "seconds\n"
)

cat("\nCROSS-DATASET COMPARISON COMPLETED\n")