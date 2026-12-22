# ============================================================
# Script 20: PBMCpedia cell-level AUROC evaluation
# 9 identity modules + 5 functional/shared modules
# 9 scoring methods, 10,000 cells
# Uses original scores without rescoring
# ============================================================

suppressPackageStartupMessages(library(ggplot2))

start <- Sys.time()

root <- "PBMCpedia"
rdir <- file.path(root, "results/AUROC")
fdir <- file.path(root, "figures/AUROC")

dir.create(rdir, recursive = TRUE, showWarnings = FALSE)
dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 1. Load validated scores and biological targets
# ============================================================

S <- readRDS(file.path(
  root,
  "results/score_validation/PBMCpedia_validated_9_methods.rds"
))

T <- read.csv(file.path(
  root,
  "results/biological_targets/PBMCpedia_biological_targets.csv"
), stringsAsFactors = FALSE)

Y <- readRDS(file.path(
  root,
  "results/biological_targets/PBMCpedia_target_membership.rds"
))

methods <- c(
  "AddModuleScore", "UCell", "AUCell",
  "JASMINE", "VISION", "GSVA",
  "singscore", "MeanExpr", "ssGSEA"
)

ids <- rownames(S[[methods[1]]])

# ============================================================
# 2. Input validation and cell alignment
# ============================================================

stopifnot(
  length(ids) == 10000,
  !anyDuplicated(ids),
  !anyDuplicated(rownames(Y)),
  !anyDuplicated(T$Module),
  length(S) == 9,
  nrow(T) == 14,
  sum(T$Group == "Identity") == 9,
  sum(T$Group == "State_shared") == 5,
  setequal(names(S), methods),
  setequal(ids, rownames(Y)),
  all(T$Module %in% colnames(Y))
)

Y <- Y[ids, T$Module, drop = FALSE]

stopifnot(
  is.logical(Y),
  !anyNA(Y),
  all(colSums(Y) == T$Target_cells)
)

for (m in methods) {

  stopifnot(
    identical(rownames(S[[m]]), ids),
    all(T$Module %in% colnames(S[[m]])),
    all(is.finite(S[[m]]))
  )
}

cat("\n===== PBMCPEDIA AUROC EVALUATION =====\n")
cat("Cells:", length(ids), "\n")
cat("Identity modules: 9\n")
cat("Functional/shared modules: 5\n")
cat("Scoring methods:", length(methods), "\n")
cat("Expected evaluations: 126\n")
cat("Input validation: PASS\n")

# ============================================================
# 3. Rank-based Mann-Whitney AUROC
# Same approach as WuImmune Script 36
# ============================================================

calculate_auroc <- function(scores, target) {

  stopifnot(
    length(scores) == length(target),
    all(is.finite(scores)),
    !anyNA(target)
  )

  n_positive <- sum(target)
  n_negative <- sum(!target)

  stopifnot(n_positive > 0, n_negative > 0)

  ranks <- rank(
    scores,
    ties.method = "average"
  )

  U <- sum(ranks[target]) -
    n_positive * (n_positive + 1) / 2

  auc <- U / (n_positive * n_negative)

  return(auc)
}

# ============================================================
# 4. Generate ROC curve with correct tie handling
# ============================================================

calculate_roc <- function(scores, target) {

  ord <- order(scores, decreasing = TRUE)

  sorted_scores <- scores[ord]
  sorted_target <- target[ord]

  n_positive <- sum(target)
  n_negative <- sum(!target)

  cumulative_tp <- cumsum(sorted_target)
  cumulative_fp <- cumsum(!sorted_target)

  # Evaluate thresholds at the end of each tied-score group

  tie_ends <- cumsum(rle(sorted_scores)$lengths)

  tpr <- c(
    0,
    cumulative_tp[tie_ends] / n_positive
  )

  fpr <- c(
    0,
    cumulative_fp[tie_ends] / n_negative
  )

  data.frame(
    FPR = fpr,
    TPR = tpr,
    Threshold = c(
      Inf,
      sorted_scores[tie_ends]
    )
  )
}

# ============================================================
# 5. Calculate AUROC for all 14 modules and nine methods
# ============================================================

results <- list()
roc_results <- list()

k <- 0L

for (i in seq_len(nrow(T))) {

  mod <- T$Module[i]

  target <- Y[, mod]

  n_positive <- sum(target)
  n_negative <- sum(!target)

  for (m in methods) {

    scores <- S[[m]][, mod]

    auc <- calculate_auroc(
      scores,
      target
    )

    roc <- calculate_roc(
      scores,
      target
    )

    # Independently verify AUROC using trapezoidal integration

    auc_roc <- sum(
      diff(roc$FPR) *
        (
          head(roc$TPR, -1) +
          tail(roc$TPR, -1)
        ) / 2
    )

    difference <- abs(auc - auc_roc)

    stopifnot(
      auc >= 0,
      auc <= 1,
      difference < 1e-10
    )

    k <- k + 1L

    results[[k]] <- data.frame(
      Module = mod,
      Group = T$Group[i],
      Method = m,
      Target_population = T$Target_population[i],
      Comparison = "Target versus all other cells",
      Target_cells = n_positive,
      Other_cells = n_negative,
      Total_cells = length(scores),
      Module_size = T$Available_genes[i],
      Cross_dataset_matched = T$Cross_dataset_matched[i],
      AUROC = auc,
      ROC_integrated_AUROC = auc_roc,
      Verification_difference = difference,
      stringsAsFactors = FALSE
    )

    roc$Module <- mod
    roc$Method <- m
    roc$Group <- T$Group[i]

    roc_results[[k]] <- roc

    cat(
      "[PASS]",
      mod, "|",
      m, "| AUROC:",
      sprintf("%.6f", auc),
      "\n"
    )
  }
}

all_results <- do.call(rbind, results)
roc_data <- do.call(rbind, roc_results)

# ============================================================
# 6. Final numerical validation
# ============================================================

stopifnot(
  nrow(all_results) == 126,
  !anyNA(all_results$AUROC),
  all(is.finite(all_results$AUROC)),
  all(all_results$Total_cells == 10000),
  all(all_results$Verification_difference < 1e-10),
  !anyDuplicated(all_results[, c("Module", "Method")]),
  sum(all_results$Cross_dataset_matched) == 90
)

write.csv(
  all_results,
  file.path(rdir, "PBMCpedia_AUROC_all.csv"),
  row.names = FALSE
)

saveRDS(
  roc_data,
  file.path(rdir, "PBMCpedia_ROC_curves.rds")
)

cat("\nAUROC verification: PASS\n")

# ============================================================
# 7. Calculate method ranking
# Equal identity and functional group weighting
# ============================================================

rank_methods <- function(d) {

  out <- do.call(
    rbind,
    lapply(methods, function(m) {

      a <- d[d$Method == m, , drop = FALSE]

      identity_mean <- mean(
        a$AUROC[a$Group == "Identity"]
      )

      state_mean <- mean(
        a$AUROC[a$Group == "State_shared"]
      )

      data.frame(
        Method = m,
        Identity_modules = sum(a$Group == "Identity"),
        State_modules = sum(a$Group == "State_shared"),
        Identity_mean = identity_mean,
        State_shared_mean = state_mean,
        Combined_mean = (
          identity_mean + state_mean
        ) / 2,
        Overall_module_mean = mean(a$AUROC),
        Minimum_AUROC = min(a$AUROC),
        Maximum_AUROC = max(a$AUROC)
      )
    })
  )

  out$Rank <- rank(
    -out$Combined_mean,
    ties.method = "min"
  )

  out <- out[order(out$Rank), ]

  rownames(out) <- NULL

  return(out)
}

ranking <- rank_methods(all_results)

write.csv(
  ranking,
  file.path(rdir, "PBMCpedia_AUROC_ranking.csv"),
  row.names = FALSE
)

cat("\n===== AUROC METHOD RANKING =====\n")

print(
  ranking[, c(
    "Rank",
    "Method",
    "Identity_mean",
    "State_shared_mean",
    "Combined_mean"
  )],
  row.names = FALSE
)

# ============================================================
# 8. Separate matched cross-dataset evaluation
# Nine identity modules + one functional module
# ============================================================

matched_results <- all_results[
  all_results$Cross_dataset_matched,
  ,
  drop = FALSE
]

stopifnot(nrow(matched_results) == 90)

matched_ranking <- rank_methods(matched_results)

write.csv(
  matched_results,
  file.path(rdir, "PBMCpedia_AUROC_matched_modules.csv"),
  row.names = FALSE
)

write.csv(
  matched_ranking,
  file.path(rdir, "PBMCpedia_AUROC_matched_ranking.csv"),
  row.names = FALSE
)

# ============================================================
# 9. Prepare plot labels
# ============================================================

clean_name <- function(x) {

  gsub(
    "_",
    " ",
    sub("_module$", "", x)
  )
}

plot_data <- all_results

plot_data$Module_label <- factor(
  clean_name(plot_data$Module),
  levels = rev(clean_name(T$Module))
)

plot_data$Method <- factor(
  plot_data$Method,
  levels = ranking$Method
)

plot_data$Text_colour <- ifelse(
  plot_data$AUROC >= 0.85,
  "white",
  "black"
)

# Preserve the original WuImmune 0.5-1 scale
# unless a below-chance AUROC must be displayed.

lower_limit <- if (
  any(plot_data$AUROC < 0.5)
) 0 else 0.5

# ============================================================
# 10. AUROC heatmap
# ============================================================

p_heatmap <- ggplot(
  plot_data,
  aes(
    x = Method,
    y = Module_label,
    fill = AUROC
  )
) +

  geom_tile(
    colour = "white",
    linewidth = 0.8
  ) +

  geom_text(
    aes(
      label = sprintf("%.3f", AUROC),
      colour = Text_colour
    ),
    size = 4
  ) +

  scale_colour_identity() +

  scale_fill_gradient(
    low = "#F7FBFF",
    high = "#08306B",
    limits = c(lower_limit, 1),
    name = "AUROC"
  ) +

  geom_hline(
    yintercept = 5.5,
    colour = "black",
    linewidth = 0.8
  ) +

  scale_x_discrete(position = "top") +

  labs(
    title = "PBMCpedia AUROC - All cells",
    subtitle = paste(
      "10,000 cells | 14 modules | 9 methods",
      "\nTarget versus all other cells"
    ),
    x = NULL,
    y = NULL
  ) +

  theme_minimal(base_size = 13) +

  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 0,
      colour = "black"
    ),
    axis.text.y = element_text(
      colour = "black"
    ),
    plot.title = element_text(
      face = "bold",
      size = 17
    )
  )

ggsave(
  file.path(fdir, "PBMCpedia_AUROC_heatmap.png"),
  plot = p_heatmap,
  width = 14,
  height = 9,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(fdir, "PBMCpedia_AUROC_heatmap.pdf"),
  plot = p_heatmap,
  width = 14,
  height = 9
)

# ============================================================
# 11. AUROC method ranking plot
# ============================================================

ranking$Method_plot <- factor(
  ranking$Method,
  levels = rev(ranking$Method)
)

ranking$Bar_colour <- ifelse(
  ranking$Rank <= 4,
  "#245B85",
  "#8AA9BF"
)

p_ranking <- ggplot(
  ranking,
  aes(
    x = Method_plot,
    y = Combined_mean,
    fill = Bar_colour
  )
) +

  geom_col(width = 0.65) +

  geom_text(
    aes(label = sprintf("%.6f", Combined_mean)),
    hjust = -0.15,
    size = 4,
    fontface = "bold"
  ) +

  scale_fill_identity() +

  coord_flip() +

  scale_y_continuous(
    limits = c(0, 1.12),
    breaks = seq(0, 1, 0.2)
  ) +

  labs(
    title = "PBMCpedia AUROC method ranking",
    subtitle = "Equal weighting of identity and functional groups",
    x = NULL,
    y = "Combined mean AUROC (higher is better)"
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

ggsave(
  file.path(fdir, "PBMCpedia_AUROC_ranking.png"),
  plot = p_ranking,
  width = 13,
  height = 6,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(fdir, "PBMCpedia_AUROC_ranking.pdf"),
  plot = p_ranking,
  width = 13,
  height = 6
)

# ============================================================
# 12. ROC curve plots
# ============================================================

roc_data$Module_label <- factor(
  clean_name(roc_data$Module),
  levels = clean_name(T$Module)
)

roc_data$Method <- factor(
  roc_data$Method,
  levels = methods
)

method_colours <- c(
  AddModuleScore = "#2166AC",
  UCell = "#009E73",
  AUCell = "#56B4E9",
  JASMINE = "#CC79A7",
  VISION = "#0072B2",
  GSVA = "#D55E00",
  singscore = "#6A3D9A",
  MeanExpr = "#555555",
  ssGSEA = "#E69F00"
)

make_roc_plot <- function(d, plot_title) {

  ggplot(
    d,
    aes(
      x = FPR,
      y = TPR,
      colour = Method,
      group = Method
    )
  ) +

    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dashed",
      colour = "grey50"
    ) +

    geom_path(
      linewidth = 0.75,
      alpha = 0.9
    ) +

    facet_wrap(
      ~ Module_label,
      ncol = 3
    ) +

    scale_colour_manual(
      values = method_colours
    ) +

    coord_equal(
      xlim = c(0, 1),
      ylim = c(0, 1)
    ) +

    labs(
      title = plot_title,
      subtitle = "Target cells versus all remaining cells",
      x = "False positive rate",
      y = "True positive rate",
      colour = "Method"
    ) +

    theme_bw(base_size = 11) +

    theme(
      legend.position = "bottom",
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold")
    )
}

p_identity <- make_roc_plot(
  roc_data[roc_data$Group == "Identity", ],
  "PBMCpedia ROC curves - Identity modules"
)

p_functional <- make_roc_plot(
  roc_data[roc_data$Group == "State_shared", ],
  "PBMCpedia ROC curves - Functional/shared modules"
)

for (ext in c("png", "pdf")) {

  ggsave(
    file.path(
      fdir,
      paste0("PBMCpedia_ROC_identity.", ext)
    ),
    plot = p_identity,
    width = 14,
    height = 13,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(
      fdir,
      paste0("PBMCpedia_ROC_functional.", ext)
    ),
    plot = p_functional,
    width = 14,
    height = 9,
    dpi = 300,
    bg = "white"
  )
}

# ============================================================
# 13. Methodological documentation
# ============================================================

writeLines(
  c(
    "Cell-level AUROC using original validated scores.",
    "All 10000 selected cells included in each evaluation.",
    "Positive class: predefined Script 16 target population.",
    "Negative class: all remaining cells.",
    "Higher module score predicts target membership.",
    "Mann-Whitney rank-based AUROC with average ties.",
    "Every AUROC verified by ROC trapezoidal integration.",
    "No threshold-based classification accuracy calculated.",
    "Functional annotations are biological proxies.",
    "Marker overlap may inflate apparent discrimination.",
    "Identity and functional groups receive equal weights.",
    "Matched ranking contains nine identity and one state module.",
    "Matched ranking gives the single state module 50% weight.",
    "Overall module mean also saved for sensitivity analysis.",
    "AUROC is supplementary to the original two-stage ranking.",
    "No original scores or module definitions modified."
  ),
  file.path(rdir, "methodological_notes.txt")
)

capture.output(
  sessionInfo(),
  file = file.path(rdir, "sessionInfo.txt")
)

# ============================================================
# 14. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat("Cells:", length(ids), "\n")
cat("Identity modules: 9\n")
cat("Functional/shared modules: 5\n")
cat("Methods:", length(methods), "\n")
cat("Total AUROC calculations:", nrow(all_results), "\n")
cat("Matched calculations:", nrow(matched_results), "\n")
cat("Missing AUROC values:", sum(is.na(all_results$AUROC)), "\n")

cat(
  "Maximum verification difference:",
  max(all_results$Verification_difference),
  "\n"
)

cat("AUROC verification: PASS\n")
cat("ROC curves: 126\n")
cat("Figure files: 8\n")

cat("\n===== BEST METHOD =====\n")

print(
  ranking[1, c(
    "Method",
    "Identity_mean",
    "State_shared_mean",
    "Combined_mean"
  )],
  row.names = FALSE
)

cat("\nResults directory:", rdir, "\n")
cat("Figures directory:", fdir, "\n")

cat(
  "Runtime:",
  as.numeric(difftime(
    Sys.time(), start, units = "secs"
  )),
  "seconds\n"
)

cat("\nPBMCPEDIA AUROC EVALUATION COMPLETED\n")