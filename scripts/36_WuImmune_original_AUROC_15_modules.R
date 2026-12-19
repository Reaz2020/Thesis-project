
# ============================================================
# Script 36: WuImmune Original AUROC Evaluation
# 15 selected modules x 9 scoring methods
#
# Existing AUROC results: 27
# New AUROC results:      108
# Total AUROC results:    135
#
# No module rescoring
# No gene removal
# No fixed thresholds
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

# ============================================================
# 1. Define nine scoring methods
# ============================================================

methods <- c(
  "MeanExpr",
  "AddModuleScore",
  "UCell",
  "AUCell",
  "singscore",
  "VISION",
  "ssGSEA",
  "JASMINE",
  "GSVA"
)

# ============================================================
# 2. Define 15 modules and biological reference populations
# ============================================================

tasks <- data.frame(
  module = c(
    "B_cell_identity_module",
    "Naive_B_cell_module",
    "Memory_B_cell_module",
    "CD4_identity_module",
    "CD8_identity_module",
    "Treg_module",
    "cDC1_identity_module",
    "cDC2_identity_module",
    "pDC_identity_module",
    "LAMP3_DC_module",
    "Activated_migratory_DC_module",
    "Terminal_exhaustion_module",
    "Plasma_cell_differentiation_module",
    "Proliferating_module",
    "IFN_stimulated_lymphocyte_module"
  ),

  group = c(
    rep("Identity", 10),
    rep("State/shared", 5)
  ),

  annotation = c(
    "celltype_major",
    "celltype_minor",
    "celltype_minor",
    "celltype_minor",
    "celltype_minor",
    "celltype_subset",
    "celltype_subset",
    "celltype_subset",
    "celltype_subset",
    "celltype_subset",
    "celltype_subset",
    "celltype_subset",
    "celltype_major",
    "celltype_subset",
    "celltype_subset"
  ),

  target = c(
    "B-cells",
    "B cells Naive",
    "B cells Memory",
    "T cells CD4+",
    "T cells CD8+",
    "T_cells_c2_CD4+_T-regs_FOXP3",
    "Myeloid_c3_cDC1_CLEC9A",
    "Myeloid_c11_cDC2_CD1C",
    "Myeloid_c4_DCs_pDC_IRF7",
    "Myeloid_c0_DC_LAMP3",
    "Myeloid_c0_DC_LAMP3",
    "T_cells_c8_CD8+_LAG3",
    "Plasmablasts",
    "T_cells_c11_MKI67",
    "T_cells_c6_IFIT1"
  ),

  expected_target = c(
    3128,
    625,
    2503,
    18956,
    11357,
    4202,
    155,
    333,
    329,
    123,
    123,
    1944,
    3044,
    1501,
    1010
  ),

  stringsAsFactors = FALSE
)

# ============================================================
# 3. Identify the three previously evaluated modules
# ============================================================

old_modules <- c(
  "B_cell_identity_module",
  "Memory_B_cell_module",
  "Plasma_cell_differentiation_module"
)

old_paths <- c(
  "results/LOGO/B_cell_identity_specificity/WuImmune_B_cell_identity_LOGO_specificity_original_AUROC.csv",

  "results/LOGO/Memory_B_cell_specificity/WuImmune_Memory_B_cell_LOGO_specificity_original_AUROC.csv",

  "results/LOGO/Plasma_cell_differentiation_specificity/WuImmune_Plasma_LOGO_specificity_original_AUROC.csv"
)

# Existing module score files

score_paths <- setNames(
  file.path(
    "results",
    paste0("WuImmune_", methods, "_scores.rds")
  ),
  methods
)

# Required input files

inputs <- c(
  "data/WuImmune_reclustered.rds",
  "data/WuImmune_62_modules_available.rds",
  score_paths,
  old_paths
)

# Verify that all input files exist

if (!all(file.exists(inputs))) {
  stop(
    "Missing files:\n",
    paste(
      inputs[!file.exists(inputs)],
      collapse = "\n"
    )
  )
}

cat("All required input files found.\n")

# ============================================================
# 4. AUROC calculation
# Same rank-based Mann-Whitney calculation as Script 34e_11
# ============================================================

calculate_auroc <- function(scores, labels) {

  stopifnot(
    is.numeric(scores),
    is.logical(labels),
    length(scores) == length(labels),
    all(is.finite(scores)),
    !anyNA(labels)
  )

  n_positive <- sum(labels)
  n_negative <- sum(!labels)

  stopifnot(
    n_positive > 0,
    n_negative > 0
  )

  score_ranks <- rank(
    scores,
    ties.method = "average"
  )

  rank_sum_positive <- sum(
    score_ranks[labels]
  )

  u_statistic <- rank_sum_positive -
    n_positive * (n_positive + 1) / 2

  auroc <- u_statistic /
    (n_positive * n_negative)

  stopifnot(
    is.finite(auroc),
    auroc >= 0,
    auroc <= 1
  )

  return(auroc)
}

# Verify the AUROC function

stopifnot(
  calculate_auroc(
    1:4,
    c(FALSE, FALSE, TRUE, TRUE)
  ) == 1,

  calculate_auroc(
    4:1,
    c(FALSE, FALSE, TRUE, TRUE)
  ) == 0,

  calculate_auroc(
    rep(1, 4),
    c(FALSE, FALSE, TRUE, TRUE)
  ) == 0.5
)

cat("AUROC function validation passed.\n")

# ============================================================
# 5. Load WuImmune metadata
# ============================================================

cat("\nLoading WuImmune dataset...\n")

wu <- readRDS(
  "data/WuImmune_reclustered.rds"
)

metadata <- wu[[]]

ids <- rownames(metadata)

rm(wu)
invisible(gc())

stopifnot(
  length(ids) == 50063,
  !anyNA(ids),
  !anyDuplicated(ids)
)

cat("Total cells:", length(ids), "\n")

# Load original module definitions

modules <- readRDS(
  "data/WuImmune_62_modules_available.rds"
)

stopifnot(
  length(modules) == 62,
  all(tasks$module %in% names(modules))
)

cat("Total original modules:", length(modules), "\n")

# ============================================================
# 6. Construct positive and negative cell populations
#
# Positive: target annotation
# Negative: all other annotated cells
# ============================================================

labels <- lapply(
  seq_len(nrow(tasks)),
  function(i) {

    t <- tasks[i, ]

    stopifnot(
      t$annotation %in% names(metadata)
    )

    a <- as.character(
      metadata[[t$annotation]]
    )

    stopifnot(
      !anyNA(a),
      all(nzchar(a))
    )

    y <- a == t$target

    if (sum(y) != t$expected_target) {
      stop(
        "Unexpected target count for ",
        t$module,
        ": ",
        sum(y),
        ". Expected: ",
        t$expected_target
      )
    }

    return(y)
  }
)

names(labels) <- tasks$module

cat("\nTarget population validation passed.\n")

for (i in seq_len(nrow(tasks))) {

  cat(
    tasks$module[i],
    "| Positive:",
    sum(labels[[tasks$module[i]]]),
    "| Negative:",
    sum(!labels[[tasks$module[i]]]),
    "\n"
  )
}

# ============================================================
# 7. Standard result structure
# ============================================================

make_row <- function(t, method, auc, source) {

  data.frame(
    Module = t$module,
    Group = t$group,
    Method = method,
    Annotation = t$annotation,
    Target_population = t$target,
    Comparison = "All other annotated cells",
    Target_cells = t$expected_target,
    Other_cells = length(ids) - t$expected_target,
    Total_cells = length(ids),
    Module_size = length(modules[[t$module]]),
    AUROC = auc,
    Source = source,
    stringsAsFactors = FALSE
  )
}

# ============================================================
# 8. Import the 27 previously calculated AUROC values
# ============================================================

cat("\nImporting previous original AUROC results...\n")

old <- do.call(
  rbind,

  lapply(seq_along(old_modules), function(i) {

    d <- read.csv(
      old_paths[i],
      stringsAsFactors = FALSE
    )

    t <- tasks[
      tasks$module == old_modules[i],
    ]

    ann <- if ("Annotation_column" %in% names(d)) {
      d$Annotation_column
    } else {
      d$Annotation
    }

    stopifnot(
      nrow(d) == 9,
      !anyDuplicated(d$Method),
      setequal(d$Method, methods),
      all(d$Module == t$module),
      all(ann == t$annotation),
      all(d$Target_population == t$target),
      all(d$Target_cells == t$expected_target),
      all(
        d$Other_cells ==
          length(ids) - t$expected_target
      ),
      all(is.finite(d$AUROC)),
      all(d$AUROC >= 0 & d$AUROC <= 1)
    )

    if ("Variant" %in% names(d)) {
      stopifnot(
        all(d$Variant == "Original")
      )
    }

    do.call(
      rbind,

      lapply(seq_len(nrow(d)), function(j) {

        make_row(
          t,
          d$Method[j],
          d$AUROC[j],
          "Existing original AUROC"
        )
      })
    )
  })
)

stopifnot(nrow(old) == 27)

cat("Imported existing AUROC values:", nrow(old), "\n")

# ============================================================
# 9. Calculate 108 new original AUROC values
#
# Also verify the 27 previous values against original scores
# ============================================================

new <- list()
checks <- list()

for (method in methods) {

  cat("\n============================================\n")
  cat("Processing method:", method, "\n")
  cat("============================================\n")

  s <- readRDS(score_paths[[method]])

  stopifnot(
    is.data.frame(s),
    "cell_id" %in% names(s),
    nrow(s) == length(ids),
    !anyNA(s$cell_id),
    !anyDuplicated(s$cell_id),
    setequal(s$cell_id, ids)
  )

  # Match score rows to WuImmune metadata

  idx <- match(ids, s$cell_id)

  stopifnot(!anyNA(idx))

  for (i in seq_len(nrow(tasks))) {

    t <- tasks[i, ]

    col <- paste0(
      method,
      "__",
      t$module
    )

    if (!col %in% names(s)) {
      stop("Missing score column: ", col)
    }

    scores <- s[[col]][idx]

    auc <- calculate_auroc(
      scores,
      labels[[t$module]]
    )

    # Verify existing AUROC values

    if (t$module %in% old_modules) {

      previous <- old$AUROC[
        old$Module == t$module &
        old$Method == method
      ]

      stopifnot(length(previous) == 1)

      if (abs(previous - auc) > 1e-8) {

        stop(
          "Baseline differs: ",
          method,
          " / ",
          t$module,
          " | Saved: ",
          previous,
          " | Current: ",
          auc
        )
      }

      checks[[length(checks) + 1]] <- data.frame(
        Module = t$module,
        Method = method,
        Saved = previous,
        Verified = auc,
        Difference = auc - previous
      )

      cat(
        "[VERIFIED]",
        t$module,
        "| AUROC:",
        sprintf("%.6f", auc),
        "\n"
      )

    } else {

      # Store new AUROC values

      new[[length(new) + 1]] <- make_row(
        t,
        method,
        auc,
        "New original AUROC"
      )

      cat(
        "[NEW]",
        t$module,
        "| AUROC:",
        sprintf("%.6f", auc),
        "\n"
      )
    }
  }

  rm(s)
  invisible(gc())
}

# ============================================================
# 10. Combine old and new results
# ============================================================

new <- do.call(rbind, new)

checks <- do.call(rbind, checks)

all <- rbind(old, new)

stopifnot(
  nrow(old) == 27,
  nrow(new) == 108,
  nrow(all) == 135,
  nrow(checks) == 27,
  !anyDuplicated(all[c("Module", "Method")]),
  all(table(all$Module, all$Method) == 1)
)

cat("\n============================================\n")
cat("AUROC calculation completed successfully\n")
cat("============================================\n")

cat("Existing AUROC values:", nrow(old), "\n")
cat("Verified AUROC values:", nrow(checks), "\n")
cat("New AUROC values:", nrow(new), "\n")
cat("Total AUROC values:", nrow(all), "\n")

# ============================================================
# 11. Summarize performance across nine scoring methods
# ============================================================

summary <- do.call(

  rbind,

  lapply(methods, function(m) {

    d <- all[all$Method == m, ]

    identity_mean <- mean(
      d$AUROC[d$Group == "Identity"]
    )

    state_mean <- mean(
      d$AUROC[d$Group == "State/shared"]
    )

    data.frame(
      Method = m,
      Identity_mean = identity_mean,
      State_mean = state_mean,
      Equal_group_mean = (
        identity_mean + state_mean
      ) / 2,
      Overall_module_mean = mean(d$AUROC)
    )
  })
)

summary$Rank <- rank(
  -summary$Equal_group_mean,
  ties.method = "average"
)

summary <- summary[
  order(summary$Rank),
]

print(summary)

# ============================================================
# 12. Create output directories
# ============================================================

out <- "results/original_AUROC_15_modules"

fig <- "figures/original_AUROC_15_modules"

dir.create(
  out,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  fig,
  recursive = TRUE,
  showWarnings = FALSE
)

# ============================================================
# 13. Save CSV results
# ============================================================

for (n in c(
  "tasks",
  "old",
  "new",
  "checks",
  "all",
  "summary"
)) {

  write.csv(
    get(n),
    file.path(out, paste0(n, ".csv")),
    row.names = FALSE
  )
}

# ============================================================
# 14. Generate AUROC heatmap
# ============================================================

plot_data <- all

plot_data$Module <- factor(
  plot_data$Module,
  levels = rev(tasks$module)
)

plot_data$Method <- factor(
  plot_data$Method,
  levels = summary$Method
)

p <- ggplot(
  plot_data,
  aes(
    x = Method,
    y = Module,
    fill = AUROC
  )
) +

  geom_tile(colour = "white") +

  geom_text(
    aes(label = sprintf("%.3f", AUROC)),
    size = 3
  ) +

  scale_fill_gradient2(
    low = "#B2182B",
    mid = "white",
    high = "#2166AC",
    midpoint = 0.5,
    limits = c(0, 1)
  ) +

  theme_minimal() +

  theme(
    axis.text.x = element_text(
      angle = 40,
      hjust = 1
    )
  ) +

  labs(
    title = "Original Module AUROC",
    subtitle = paste(
      "15 modules | 9 methods |",
      "Target versus all other cells"
    ),
    x = NULL,
    y = NULL
  )

# ============================================================
# 15. Generate AUROC method ranking
# ============================================================

q <- ggplot(
  summary,
  aes(
    x = Equal_group_mean,
    y = reorder(Method, Equal_group_mean)
  )
) +

  geom_col(fill = "#326B9D") +

  geom_vline(
    xintercept = 0.5,
    linetype = 2
  ) +

  geom_text(
    aes(
      label = sprintf("%.4f", Equal_group_mean)
    ),
    hjust = -0.1
  ) +

  coord_cartesian(
    xlim = c(0, 1.08)
  ) +

  theme_minimal() +

  labs(
    title = "Descriptive AUROC Method Ranking",
    subtitle = "Equal weight for identity and state/shared groups",
    x = "Mean AUROC",
    y = NULL
  )

# ============================================================
# 16. Save figures
# ============================================================

for (ext in c("png", "pdf")) {

  ggsave(
    file.path(
      fig,
      paste0("AUROC_heatmap.", ext)
    ),
    p,
    width = 12,
    height = 8,
    dpi = 300
  )

  ggsave(
    file.path(
      fig,
      paste0("AUROC_ranking.", ext)
    ),
    q,
    width = 9,
    height = 5,
    dpi = 300
  )
}

# ============================================================
# 17. Save methodological notes and session information
# ============================================================

writeLines(
  c(
    "Original AUROC evaluation",
    "15 modules and 9 scoring methods.",
    "Target versus all other annotated cells.",
    "Fixed AUROC direction and average ties.",
    "Original module scores only.",
    "No gene removal or module rescoring.",
    "Functional-state labels are provisional biological proxies.",
    "Broad comparisons differ from earlier lineage-restricted comparisons.",
    "Equal group weights are used for descriptive AUROC ranking only.",
    "Existing combined benchmark ranking is not changed.",
    "",
    capture.output(sessionInfo())
  ),

  file.path(out, "method_notes.txt")
)

# ============================================================
# 18. Final summary
# ============================================================

cat("\n============================================\n")
cat("SCRIPT 36 COMPLETED SUCCESSFULLY\n")
cat("============================================\n")

cat("Total cells:          ", length(ids), "\n")
cat("Selected modules:     ", nrow(tasks), "\n")
cat("Scoring methods:      ", length(methods), "\n")
cat("Existing AUROCs:      ", nrow(old), "\n")
cat("Verified AUROCs:      ", nrow(checks), "\n")
cat("New AUROCs:           ", nrow(new), "\n")
cat("Total AUROCs:         ", nrow(all), "\n")

cat("\nResults saved in:", out, "\n")
cat("Figures saved in:", fig, "\n\n")

print(summary)
