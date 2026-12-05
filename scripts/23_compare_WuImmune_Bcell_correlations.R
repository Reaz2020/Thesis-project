
# ============================================================
# Script 23: Correlation analysis within B cells
# Dataset: WuImmune
# Methods: AddModuleScore, UCell, AUCell, JASMINE, VISION, GSVA
# ============================================================

library(Seurat)
library(ggplot2)

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

# ------------------------------------------------------------
# 1. Load dataset and gene modules
# ------------------------------------------------------------

obj <- readRDS("data/WuImmune_reclustered.rds")

modules <- readRDS(
  "data/WuImmune_62_modules_available.rds"
)

module_names <- names(modules)

methods <- c(
  "AddModuleScore",
  "UCell",
  "AUCell",
  "JASMINE",
  "VISION",
  "GSVA"
)

cat("Total cells:", ncol(obj), "\n")
cat("Total modules:", length(module_names), "\n")

stopifnot(length(module_names) == 62)

# ------------------------------------------------------------
# 2. Select B cells using existing annotations
# ------------------------------------------------------------

metadata <- obj@meta.data

cat("\nAvailable major cell populations:\n")
print(table(metadata$celltype_major))

bcell_ids <- rownames(metadata)[
  which(metadata$celltype_major == "B-cells")
]

cat("\nSelected B cells:", length(bcell_ids), "\n")

stopifnot(length(bcell_ids) > 1)

# ------------------------------------------------------------
# 3. Load existing scores and extract B cells
# ------------------------------------------------------------

scores <- list()

for (method in methods) {

  file <- paste0(
    "results/WuImmune_",
    method,
    "_scores.rds"
  )

  df <- as.data.frame(readRDS(file))

  stopifnot("cell_id" %in% colnames(df))
  stopifnot(!anyDuplicated(df$cell_id))

  # Match the same B cells in the same order
  idx <- match(bcell_ids, df$cell_id)

  if (anyNA(idx)) {
    stop("Missing B cells in method: ", method)
  }

  # Identify module score columns
  score_columns <- paste0(
    method, "__", module_names
  )

  if (!all(score_columns %in% colnames(df))) {
    stop("Missing module columns in: ", method)
  }

  mat <- as.matrix(
    df[idx, score_columns, drop = FALSE]
  )

  rownames(mat) <- bcell_ids
  colnames(mat) <- module_names

  stopifnot(is.numeric(mat))
  stopifnot(all(is.finite(mat)))

  scores[[method]] <- mat

  cat(
    method, ":",
    nrow(mat), "cells x",
    ncol(mat), "modules\n"
  )
}

# ------------------------------------------------------------
# 4. Calculate correlations for each module
# ------------------------------------------------------------

method_pairs <- combn(
  methods, 2, simplify = FALSE
)

results_list <- list()
counter <- 1

for (module in module_names) {

  for (pair in method_pairs) {

    method1 <- pair[1]
    method2 <- pair[2]

    x <- scores[[method1]][, module]
    y <- scores[[method2]][, module]

    # Constant scores cannot produce valid correlations
    if (sd(x) == 0 || sd(y) == 0) {

      spearman <- NA_real_
      pearson <- NA_real_

    } else {

      spearman <- cor(
        x, y,
        method = "spearman"
      )

      pearson <- cor(
        x, y,
        method = "pearson"
      )
    }

    results_list[[counter]] <- data.frame(
      Population = "B-cells",
      Module = module,
      Method1 = method1,
      Method2 = method2,
      Number_of_cells = length(bcell_ids),
      Spearman = spearman,
      Pearson = pearson
    )

    counter <- counter + 1
  }

  cat("Completed module:", module, "\n")
}

correlation_results <- do.call(
  rbind, results_list
)

write.csv(
  correlation_results,
  "results/WuImmune_Bcell_module_correlations.csv",
  row.names = FALSE
)

cat(
  "\nTotal module-method pair comparisons:",
  nrow(correlation_results), "\n"
)

# ------------------------------------------------------------
# 5. Calculate mean and SD across modules
# ------------------------------------------------------------

safe_mean <- function(x) {
  if (sum(!is.na(x)) == 0) {
    return(NA_real_)
  }
  mean(x, na.rm = TRUE)
}

safe_sd <- function(x) {
  if (sum(!is.na(x)) < 2) {
    return(NA_real_)
  }
  sd(x, na.rm = TRUE)
}

summary_list <- lapply(
  method_pairs,
  function(pair) {

    d <- correlation_results[
      correlation_results$Method1 == pair[1] &
      correlation_results$Method2 == pair[2],
    ]

    data.frame(
      Method1 = pair[1],
      Method2 = pair[2],

      Mean_Spearman = safe_mean(d$Spearman),
      SD_Spearman = safe_sd(d$Spearman),

      Mean_Pearson = safe_mean(d$Pearson),
      SD_Pearson = safe_sd(d$Pearson),

      Valid_Spearman_Modules =
        sum(!is.na(d$Spearman)),

      Valid_Pearson_Modules =
        sum(!is.na(d$Pearson)),

      Total_Modules = nrow(d)
    )
  }
)

summary_results <- do.call(
  rbind, summary_list
)

summary_results <- summary_results[
  order(
    summary_results$Mean_Spearman,
    decreasing = TRUE
  ),
]

write.csv(
  summary_results,
  "results/WuImmune_Bcell_correlation_summary.csv",
  row.names = FALSE
)

cat("\nCorrelation summary:\n")
print(summary_results, row.names = FALSE)

# ------------------------------------------------------------
# 6. Create correlation summary matrices
# ------------------------------------------------------------

create_matrix <- function(metric) {

  mat <- matrix(
    NA_real_,
    nrow = length(methods),
    ncol = length(methods),
    dimnames = list(methods, methods)
  )

  for (i in seq_len(nrow(summary_results))) {

    m1 <- summary_results$Method1[i]
    m2 <- summary_results$Method2[i]

    value <- summary_results[[metric]][i]

    mat[m1, m2] <- value
    mat[m2, m1] <- value
  }

  # Self-correlations for nonconstant modules
  for (method in methods) {

    valid <- sum(
      apply(scores[[method]], 2, sd) > 0
    )

    if (grepl("^Mean", metric)) {
      mat[method, method] <-
        if (valid >= 1) 1 else NA_real_
    } else {
      mat[method, method] <-
        if (valid >= 2) 0 else NA_real_
    }
  }

  return(mat)
}

metrics <- c(
  "Mean_Spearman",
  "SD_Spearman",
  "Mean_Pearson",
  "SD_Pearson"
)

matrices <- list()

for (metric in metrics) {

  matrices[[metric]] <- create_matrix(metric)

  write.csv(
    matrices[[metric]],
    paste0(
      "results/WuImmune_Bcell_",
      metric,
      "_matrix.csv"
    )
  )
}

# ------------------------------------------------------------
# 7. Generate the four heatmaps
# ------------------------------------------------------------

plot_heatmap <- function(mat, metric) {

  plot_data <- as.data.frame(
    as.table(mat)
  )

  colnames(plot_data) <- c(
    "Method1", "Method2", "Value"
  )

  plot_data$Method1 <- factor(
    plot_data$Method1,
    levels = methods
  )

  plot_data$Method2 <- factor(
    plot_data$Method2,
    levels = rev(methods)
  )

  plot_data$Label <- ifelse(
    is.na(plot_data$Value),
    "NA",
    sprintf("%.3f", plot_data$Value)
  )

  p <- ggplot(
    plot_data,
    aes(
      x = Method1,
      y = Method2,
      fill = Value
    )
  ) +
    geom_tile(
      color = "white",
      linewidth = 0.8
    ) +
    geom_text(
      aes(label = Label),
      size = 3.8
    ) +
    coord_fixed() +
    labs(
      title = paste(
        gsub("_", " ", metric),
        "- B cells"
      ),
      subtitle = paste(
        length(bcell_ids), "cells |",
        length(module_names), "modules |",
        length(methods), "methods"
      ),
      x = NULL,
      y = NULL,
      fill = gsub("_", " ", metric)
    ) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      ),
      panel.grid = element_blank(),
      plot.title = element_text(
        face = "bold"
      )
    )

  if (grepl("^Mean", metric)) {

    p <- p +
      scale_fill_gradient2(
        low = "#4575B4",
        mid = "white",
        high = "#D73027",
        midpoint = 0,
        limits = c(-1, 1),
        na.value = "grey80"
      )

  } else {

    p <- p +
      scale_fill_gradient(
        low = "white",
        high = "#E6550D",
        limits = c(0, 1.5),
        na.value = "grey80"
      )
  }

  ggsave(
    filename = paste0(
      "figures/WuImmune_Bcell_",
      metric,
      "_heatmap.png"
    ),
    plot = p,
    width = 9,
    height = 7,
    dpi = 300,
    bg = "white"
  )

  return(p)
}

for (metric in metrics) {

  plot_heatmap(
    matrices[[metric]],
    metric
  )
}

# ------------------------------------------------------------
# 8. Final report
# ------------------------------------------------------------

cat("\n====================================\n")
cat("B-cell correlation analysis complete\n")
cat("====================================\n")

cat("B cells:", length(bcell_ids), "\n")
cat("Modules:", length(module_names), "\n")
cat("Methods:", length(methods), "\n")
cat("Method pairs:", length(method_pairs), "\n")

cat(
  "Spearman correlations:",
  sum(!is.na(correlation_results$Spearman)),
  "\n"
)

cat(
  "Pearson correlations:",
  sum(!is.na(correlation_results$Pearson)),
  "\n"
)

cat(
  "Undefined Spearman correlations:",
  sum(is.na(correlation_results$Spearman)),
  "\n"
)

cat(
  "Undefined Pearson correlations:",
  sum(is.na(correlation_results$Pearson)),
  "\n"
)

cat("Four heatmaps saved in figures/\n")
cat("Correlation tables saved in results/\n")

cat("\nAnalysis completed successfully.\n")
