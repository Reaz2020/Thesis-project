
# ============================================================
# Script 33
# WuImmune module characteristics and method agreement
# ============================================================

start_time <- Sys.time()

library(ggplot2)

options(stringsAsFactors = FALSE)
set.seed(123)

# ------------------------------------------------------------
# 1. Define input and output paths
# ------------------------------------------------------------

standard_dir <- "results/standardization"
agreement_dir <- "results/module_agreement"
biology_dir <- "results/biological_classification"

output_dir <- "results/module_characteristics"
figure_dir <- "figures/module_characteristics"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

cat("\n============================================\n")
cat("WuImmune module characteristics analysis\n")
cat("============================================\n")

# ------------------------------------------------------------
# 2. Load existing results
# ------------------------------------------------------------

coverage <- read.csv(
  file.path(
    standard_dir,
    "WuImmune_module_coverage_summary.csv"
  )
)

agreement <- read.csv(
  file.path(
    agreement_dir,
    "WuImmune_module_agreement_all_levels.csv"
  )
)

biology <- read.csv(
  file.path(
    biology_dir,
    "WuImmune_62_module_biological_review.csv"
  )
)

overlap <- read.csv(
  file.path(
    biology_dir,
    "WuImmune_module_gene_overlap_pairs.csv"
  )
)

# ------------------------------------------------------------
# 3. Validate input files
# ------------------------------------------------------------

check_columns <- function(data, required, label) {

  missing_columns <- setdiff(required, names(data))

  if (length(missing_columns) > 0) {
    stop(
      label, ": missing columns: ",
      paste(missing_columns, collapse = ", ")
    )
  }
}

check_columns(
  coverage,
  c(
    "Module",
    "Module_size",
    "Coverage_percentage",
    "Mean_gene_detection_percentage",
    "Median_gene_detection_percentage"
  ),
  "Coverage"
)

check_columns(
  agreement,
  c(
    "Annotation_level",
    "Module",
    "Methods_agreeing",
    "Agreement_category"
  ),
  "Agreement"
)

check_columns(
  biology,
  c("Module", "Proposed_primary_category"),
  "Biology"
)

check_columns(
  overlap,
  c("Module_1", "Module_2", "Jaccard"),
  "Overlap"
)

stopifnot(
  nrow(coverage) == 62,
  nrow(biology) == 62,
  nrow(agreement) == 186,
  !anyDuplicated(coverage$Module),
  !anyDuplicated(biology$Module),
  !anyDuplicated(
    agreement[, c("Annotation_level", "Module")]
  ),
  setequal(coverage$Module, biology$Module),
  setequal(coverage$Module, agreement$Module)
)

annotation_levels <- c(
  "celltype_major",
  "celltype_minor",
  "celltype_subset"
)

stopifnot(
  setequal(
    unique(agreement$Annotation_level),
    annotation_levels
  )
)

for (level in annotation_levels) {

  level_modules <- agreement$Module[
    agreement$Annotation_level == level
  ]

  stopifnot(
    length(level_modules) == 62,
    setequal(level_modules, coverage$Module)
  )
}

cat("\nInput validation: PASS\n")

# ------------------------------------------------------------
# 4. Calculate module-level overlap characteristics
# ------------------------------------------------------------

cat("\nCalculating module-level overlap...\n")

module_names <- coverage$Module

stopifnot(
  all(overlap$Module_1 %in% module_names),
  all(overlap$Module_2 %in% module_names),
  all(overlap$Module_1 != overlap$Module_2),
  all(is.finite(overlap$Jaccard)),
  all(overlap$Jaccard >= 0),
  all(overlap$Jaccard <= 1)
)

overlap_matrix <- matrix(
  0,
  nrow = 62,
  ncol = 62,
  dimnames = list(module_names, module_names)
)

for (i in seq_len(nrow(overlap))) {

  m1 <- overlap$Module_1[i]
  m2 <- overlap$Module_2[i]
  j <- overlap$Jaccard[i]

  overlap_matrix[m1, m2] <- j
  overlap_matrix[m2, m1] <- j
}

diag(overlap_matrix) <- 0

stopifnot(
  sum(overlap_matrix > 0) / 2 == nrow(overlap)
)

overlap_summary <- data.frame(
  Module = module_names,

  Number_of_overlapping_modules =
    rowSums(overlap_matrix > 0),

  Number_of_high_overlap_modules =
    rowSums(overlap_matrix >= 0.25),

  Maximum_Jaccard =
    apply(overlap_matrix, 1, max),

  Mean_Jaccard =
    rowSums(overlap_matrix) / 61
)

# ------------------------------------------------------------
# 5. Combine module characteristics
# ------------------------------------------------------------

characteristics <- coverage[, c(
  "Module",
  "Module_size",
  "Coverage_percentage",
  "Mean_gene_detection_percentage",
  "Median_gene_detection_percentage"
)]

characteristics <- merge(
  characteristics,
  biology[, c(
    "Module",
    "Proposed_primary_category"
  )],
  by = "Module"
)

characteristics <- merge(
  characteristics,
  overlap_summary,
  by = "Module"
)

combined <- merge(
  agreement,
  characteristics,
  by = "Module"
)

category_levels <- c(
  "Cell identity/subtype",
  "Functional cell state",
  "Shared biological program"
)

agreement_levels <- c(
  "High",
  "Intermediate",
  "Lower"
)

combined$Proposed_primary_category <- factor(
  combined$Proposed_primary_category,
  levels = category_levels
)

combined$Agreement_category <- factor(
  combined$Agreement_category,
  levels = agreement_levels
)

combined$Complete_agreement <- as.integer(
  combined$Methods_agreeing == 9
)

stopifnot(
  nrow(characteristics) == 62,
  nrow(combined) == 186,
  !anyNA(combined$Proposed_primary_category),
  !anyNA(combined$Agreement_category),
  all(combined$Methods_agreeing %in% 0:9)
)

expected_category <- ifelse(
  combined$Methods_agreeing == 9,
  "High",
  ifelse(
    combined$Methods_agreeing >= 7,
    "Intermediate",
    "Lower"
  )
)

stopifnot(
  all(
    as.character(combined$Agreement_category) ==
      expected_category
  )
)

numeric_variables <- c(
  "Module_size",
  "Coverage_percentage",
  "Mean_gene_detection_percentage",
  "Median_gene_detection_percentage",
  "Number_of_overlapping_modules",
  "Number_of_high_overlap_modules",
  "Maximum_Jaccard",
  "Mean_Jaccard"
)

for (variable in numeric_variables) {
  stopifnot(
    is.numeric(combined[[variable]]),
    all(is.finite(combined[[variable]]))
  )
}

minor <- combined[
  combined$Annotation_level == "celltype_minor",
]

stopifnot(nrow(minor) == 62)

write.csv(
  characteristics,
  file.path(
    output_dir,
    "WuImmune_module_characteristics.csv"
  ),
  row.names = FALSE
)

write.csv(
  combined,
  file.path(
    output_dir,
    "WuImmune_characteristics_all_levels.csv"
  ),
  row.names = FALSE
)

write.csv(
  minor,
  file.path(
    output_dir,
    "WuImmune_characteristics_minor.csv"
  ),
  row.names = FALSE
)

cat("\nCombined dataset:\n")
cat("Modules:", nrow(characteristics), "\n")
cat("All-level records:", nrow(combined), "\n")
cat("Primary minor records:", nrow(minor), "\n")

# ------------------------------------------------------------
# 6. Descriptive statistics
# ------------------------------------------------------------

descriptive_results <- list()

for (level in annotation_levels) {

  level_data <- combined[
    combined$Annotation_level == level,
  ]

  for (category in agreement_levels) {

    group_data <- level_data[
      level_data$Agreement_category == category,
    ]

    for (variable in numeric_variables) {

      values <- group_data[[variable]]

      descriptive_results[[
        length(descriptive_results) + 1
      ]] <- data.frame(
        Annotation_level = level,
        Agreement_category = category,
        Characteristic = variable,
        Number_of_modules = length(values),
        Mean = mean(values),
        SD = sd(values),
        Median = median(values),
        Q1 = unname(quantile(values, 0.25)),
        Q3 = unname(quantile(values, 0.75)),
        Minimum = min(values),
        Maximum = max(values)
      )
    }
  }
}

descriptive_results <- do.call(
  rbind,
  descriptive_results
)

write.csv(
  descriptive_results,
  file.path(
    output_dir,
    "WuImmune_characteristics_descriptive_summary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 7. Spearman correlation
# ------------------------------------------------------------

cat("\nCalculating Spearman correlations...\n")

correlation_results <- list()

for (level in annotation_levels) {

  level_data <- combined[
    combined$Annotation_level == level,
  ]

  for (variable in numeric_variables) {

    x <- level_data[[variable]]
    y <- level_data$Methods_agreeing

    if (
      length(unique(x)) < 2 ||
      length(unique(y)) < 2
    ) {

      rho <- NA_real_
      p_value <- NA_real_
      status <- "Not tested: constant variable"

    } else {

      test <- cor.test(
        x,
        y,
        method = "spearman",
        exact = FALSE
      )

      rho <- unname(test$estimate)
      p_value <- test$p.value
      status <- "Tested"
    }

    correlation_results[[
      length(correlation_results) + 1
    ]] <- data.frame(
      Annotation_level = level,
      Characteristic = variable,
      Number_of_modules = nrow(level_data),
      Spearman_rho = rho,
      P_value = p_value,
      Status = status
    )
  }
}

correlation_results <- do.call(
  rbind,
  correlation_results
)

correlation_results$Adjusted_P_value <- NA_real_

for (level in annotation_levels) {

  idx <- correlation_results$Annotation_level == level

  correlation_results$Adjusted_P_value[idx] <-
    p.adjust(
      correlation_results$P_value[idx],
      method = "BH"
    )
}

write.csv(
  correlation_results,
  file.path(
    output_dir,
    "WuImmune_characteristics_Spearman.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 8. Kruskal-Wallis tests
# ------------------------------------------------------------

cat("\nRunning Kruskal-Wallis tests...\n")

kw_results <- list()

for (level in annotation_levels) {

  level_data <- combined[
    combined$Annotation_level == level,
  ]

  for (variable in numeric_variables) {

    x <- level_data[[variable]]

    if (length(unique(x)) < 2) {

      statistic <- NA_real_
      p_value <- NA_real_
      status <- "Not tested: constant variable"

    } else {

      test <- kruskal.test(
        x,
        level_data$Agreement_category
      )

      statistic <- unname(test$statistic)
      p_value <- test$p.value
      status <- "Tested"
    }

    kw_results[[length(kw_results) + 1]] <-
      data.frame(
        Annotation_level = level,
        Characteristic = variable,
        Statistic = statistic,
        P_value = p_value,
        Status = status
      )
  }
}

kw_results <- do.call(rbind, kw_results)

kw_results$Adjusted_P_value <- NA_real_

for (level in annotation_levels) {

  idx <- kw_results$Annotation_level == level

  kw_results$Adjusted_P_value[idx] <- p.adjust(
    kw_results$P_value[idx],
    method = "BH"
  )
}

write.csv(
  kw_results,
  file.path(
    output_dir,
    "WuImmune_characteristics_Kruskal_Wallis.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 9. Biological category versus agreement
# ------------------------------------------------------------

cat("\nRunning Fisher's exact tests...\n")

fisher_results <- list()
contingency_results <- list()

for (level in annotation_levels) {

  level_data <- combined[
    combined$Annotation_level == level,
  ]

  contingency <- table(
    level_data$Proposed_primary_category,
    level_data$Agreement_category
  )

  test <- fisher.test(contingency)

  fisher_results[[level]] <- data.frame(
    Annotation_level = level,
    P_value = test$p.value
  )

  temp <- as.data.frame(contingency)

  names(temp) <- c(
    "Biological_category",
    "Agreement_category",
    "Number_of_modules"
  )

  temp$Annotation_level <- level

  contingency_results[[level]] <- temp
}

fisher_results <- do.call(
  rbind,
  fisher_results
)

fisher_results$Adjusted_P_value <- p.adjust(
  fisher_results$P_value,
  method = "BH"
)

contingency_results <- do.call(
  rbind,
  contingency_results
)

write.csv(
  fisher_results,
  file.path(
    output_dir,
    "WuImmune_biological_category_Fisher_test.csv"
  ),
  row.names = FALSE
)

write.csv(
  contingency_results,
  file.path(
    output_dir,
    "WuImmune_biological_category_contingency.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 10. Exploratory logistic regression
# Primary minor annotation level only
# ------------------------------------------------------------

cat("\nRunning exploratory logistic regression...\n")

minor$Module_size_z <- as.numeric(
  scale(minor$Module_size)
)

minor$Detection_z <- as.numeric(
  scale(minor$Mean_gene_detection_percentage)
)

minor$Maximum_Jaccard_z <- as.numeric(
  scale(minor$Maximum_Jaccard)
)

model_formulas <- list(

  Size_only =
    Complete_agreement ~ Module_size_z,

  Biology_only =
    Complete_agreement ~ Proposed_primary_category,

  Size_and_biology =
    Complete_agreement ~
    Module_size_z +
    Proposed_primary_category,

  Size_biology_detection =
    Complete_agreement ~
    Module_size_z +
    Proposed_primary_category +
    Detection_z,

  Size_biology_overlap =
    Complete_agreement ~
    Module_size_z +
    Proposed_primary_category +
    Maximum_Jaccard_z
)

regression_results <- list()
model_diagnostics <- list()

for (model_name in names(model_formulas)) {

  model_warnings <- character(0)

  fit <- withCallingHandlers(

    glm(
      model_formulas[[model_name]],
      data = minor,
      family = binomial()
    ),

    warning = function(w) {

      model_warnings <<- c(
        model_warnings,
        conditionMessage(w)
      )

      invokeRestart("muffleWarning")
    }
  )

  coefficients <- summary(fit)$coefficients

  estimate <- coefficients[, 1]
  se <- coefficients[, 2]

  regression_results[[model_name]] <- data.frame(
    Model = model_name,
    Term = rownames(coefficients),
    Estimate = estimate,
    Standard_error = se,
    Odds_ratio = exp(estimate),
    CI_lower = exp(estimate - 1.96 * se),
    CI_upper = exp(estimate + 1.96 * se),
    P_value = coefficients[, 4],
    Converged = fit$converged,
    row.names = NULL
  )

  extreme_probabilities <- sum(
    fitted(fit) < 1e-6 |
      fitted(fit) > 1 - 1e-6
  )

  model_diagnostics[[model_name]] <- data.frame(
    Model = model_name,
    Number_of_modules = nobs(fit),
    Complete_agreement = sum(
      minor$Complete_agreement
    ),
    Incomplete_agreement = sum(
      minor$Complete_agreement == 0
    ),
    AIC = AIC(fit),
    Converged = fit$converged,
    Extreme_fitted_probabilities =
      extreme_probabilities,
    Large_standard_errors = any(se > 10),
    Warnings = paste(
      unique(model_warnings),
      collapse = "; "
    )
  )
}

regression_results <- do.call(
  rbind,
  regression_results
)

model_diagnostics <- do.call(
  rbind,
  model_diagnostics
)

write.csv(
  regression_results,
  file.path(
    output_dir,
    "WuImmune_exploratory_logistic_regression.csv"
  ),
  row.names = FALSE
)

write.csv(
  model_diagnostics,
  file.path(
    output_dir,
    "WuImmune_regression_diagnostics.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 11. Visualisation settings
# ------------------------------------------------------------

agreement_colors <- c(
  High = "#31805A",
  Intermediate = "#D4A13D",
  Lower = "#BA6060"
)

biology_colors <- c(
  "Cell identity/subtype" = "#5485B7",
  "Functional cell state" = "#41977C",
  "Shared biological program" = "#C49A49"
)

plot_theme <- theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

save_figure <- function(plot, filename,
                        width = 10, height = 7) {

  ggsave(
    file.path(figure_dir, paste0(filename, ".png")),
    plot = plot,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(figure_dir, paste0(filename, ".pdf")),
    plot = plot,
    width = width,
    height = height,
    bg = "white"
  )

  cat("Saved:", filename, "\n")
}

# ------------------------------------------------------------
# 12. Figure 1: Module size versus agreement votes
# ------------------------------------------------------------

p1 <- ggplot(
  minor,
  aes(
    x = Module_size,
    y = Methods_agreeing,
    color = Proposed_primary_category
  )
) +
  geom_point(
    position = position_jitter(
      width = 0.15,
      height = 0.10,
      seed = 123
    ),
    size = 3,
    alpha = 0.8
  ) +
  scale_color_manual(values = biology_colors) +
  scale_y_continuous(breaks = 0:9) +
  labs(
    title = "Module size and method agreement",
    subtitle = "Minor annotation level; 62 modules",
    x = "Number of genes per module",
    y = "Number of agreeing methods",
    color = "Proposed biological category"
  ) +
  plot_theme

save_figure(
  p1,
  "WuImmune_module_size_vs_agreement_votes"
)

# ------------------------------------------------------------
# 13. Figure 2: Detection frequency by agreement
# ------------------------------------------------------------

p2 <- ggplot(
  minor,
  aes(
    x = Agreement_category,
    y = Mean_gene_detection_percentage,
    fill = Agreement_category
  )
) +
  geom_boxplot(
    alpha = 0.6,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.15,
    height = 0,
    size = 2.5,
    alpha = 0.8
  ) +
  scale_fill_manual(values = agreement_colors) +
  labs(
    title = "Gene detection frequency by agreement",
    subtitle = "Minor annotation level; 62 modules",
    x = "Agreement category",
    y = "Mean gene detection across cells (%)"
  ) +
  plot_theme +
  theme(legend.position = "none")

save_figure(
  p2,
  "WuImmune_gene_detection_by_agreement"
)

# ------------------------------------------------------------
# 14. Figure 3: Detection frequency versus agreement votes
# ------------------------------------------------------------

p3 <- ggplot(
  minor,
  aes(
    x = Mean_gene_detection_percentage,
    y = Methods_agreeing,
    color = Proposed_primary_category
  )
) +
  geom_point(
    position = position_jitter(
      width = 0,
      height = 0.10,
      seed = 123
    ),
    size = 3,
    alpha = 0.8
  ) +
  scale_color_manual(values = biology_colors) +
  scale_y_continuous(breaks = 0:9) +
  labs(
    title = "Gene detection and method agreement",
    subtitle = "Minor annotation level; 62 modules",
    x = "Mean gene detection across cells (%)",
    y = "Number of agreeing methods",
    color = "Proposed biological category"
  ) +
  plot_theme

save_figure(
  p3,
  "WuImmune_gene_detection_vs_agreement_votes"
)

# ------------------------------------------------------------
# 15. Figure 4: Maximum overlap by agreement
# ------------------------------------------------------------

p4 <- ggplot(
  minor,
  aes(
    x = Agreement_category,
    y = Maximum_Jaccard,
    fill = Agreement_category
  )
) +
  geom_boxplot(
    alpha = 0.6,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.15,
    height = 0,
    size = 2.5,
    alpha = 0.8
  ) +
  scale_fill_manual(values = agreement_colors) +
  labs(
    title = "Maximum gene overlap by agreement",
    subtitle = "Minor annotation level; 62 modules",
    x = "Agreement category",
    y = "Maximum Jaccard similarity to another module"
  ) +
  plot_theme +
  theme(legend.position = "none")

save_figure(
  p4,
  "WuImmune_maximum_overlap_by_agreement"
)

# ------------------------------------------------------------
# 16. Figure 5: Number of overlapping modules
# ------------------------------------------------------------

p5 <- ggplot(
  minor,
  aes(
    x = Agreement_category,
    y = Number_of_overlapping_modules,
    fill = Agreement_category
  )
) +
  geom_boxplot(
    alpha = 0.6,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.15,
    height = 0,
    size = 2.5,
    alpha = 0.8
  ) +
  scale_fill_manual(values = agreement_colors) +
  labs(
    title = "Number of overlapping modules by agreement",
    subtitle = "Minor annotation level; 62 modules",
    x = "Agreement category",
    y = "Number of other modules sharing genes"
  ) +
  plot_theme +
  theme(legend.position = "none")

save_figure(
  p5,
  "WuImmune_overlap_count_by_agreement"
)

# ------------------------------------------------------------
# 17. Figure 6: Spearman correlation heatmap
# ------------------------------------------------------------

heatmap_data <- correlation_results

characteristic_labels <- c(
  Module_size = "Module size",
  Coverage_percentage = "Gene coverage",
  Mean_gene_detection_percentage = "Mean gene detection",
  Median_gene_detection_percentage = "Median gene detection",
  Number_of_overlapping_modules = "Overlapping modules",
  Number_of_high_overlap_modules = "High-overlap modules",
  Maximum_Jaccard = "Maximum Jaccard",
  Mean_Jaccard = "Mean Jaccard"
)

heatmap_data$Characteristic_label <- factor(
  unname(
    characteristic_labels[
      heatmap_data$Characteristic
    ]
  ),
  levels = rev(unname(characteristic_labels))
)

heatmap_data$Annotation_label <- factor(
  heatmap_data$Annotation_level,
  levels = annotation_levels,
  labels = c("Major", "Minor", "Subset")
)

heatmap_data$Label <- ifelse(
  is.na(heatmap_data$Spearman_rho),
  "NA",
  sprintf("%.2f", heatmap_data$Spearman_rho)
)

p6 <- ggplot(
  heatmap_data,
  aes(
    x = Annotation_label,
    y = Characteristic_label,
    fill = Spearman_rho
  )
) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(
    aes(label = Label),
    size = 4
  ) +
  scale_fill_gradient2(
    low = "#B2182B",
    mid = "white",
    high = "#2166AC",
    midpoint = 0,
    limits = c(-1, 1),
    na.value = "grey80"
  ) +
  labs(
    title = "Module characteristics and agreement",
    subtitle = paste(
      "Spearman correlation with agreement votes;",
      "NA indicates a constant variable"
    ),
    x = "Annotation level",
    y = NULL,
    fill = "Spearman rho"
  ) +
  plot_theme

save_figure(
  p6,
  "WuImmune_characteristics_agreement_heatmap",
  width = 10,
  height = 8
)

# ------------------------------------------------------------
# 18. Figure 7: Module size within biological categories
# ------------------------------------------------------------

p7 <- ggplot(
  minor,
  aes(
    x = Agreement_category,
    y = Module_size,
    fill = Agreement_category
  )
) +
  geom_boxplot(
    alpha = 0.6,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.15,
    height = 0,
    size = 2.5,
    alpha = 0.8
  ) +
  facet_wrap(
    ~ Proposed_primary_category,
    nrow = 1
  ) +
  scale_fill_manual(values = agreement_colors) +
  labs(
    title = "Module size and agreement within biological categories",
    subtitle = "Minor annotation level; provisional biological categories",
    x = "Agreement category",
    y = "Number of genes per module"
  ) +
  plot_theme +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 25,
      hjust = 1
    )
  )

save_figure(
  p7,
  "WuImmune_size_agreement_by_biological_category",
  width = 13,
  height = 7
)

# ------------------------------------------------------------
# 19. Print primary results
# ------------------------------------------------------------

cat("\n============================================\n")
cat("PRIMARY RESULTS: MINOR ANNOTATION LEVEL\n")
cat("============================================\n")

cat("\nAgreement category counts:\n")
print(table(minor$Agreement_category))

cat("\nGene coverage:\n")
print(summary(minor$Coverage_percentage))

cat("\nDescriptive statistics:\n")

print(
  descriptive_results[
    descriptive_results$Annotation_level ==
      "celltype_minor",
    c(
      "Agreement_category",
      "Characteristic",
      "Mean",
      "Median",
      "Minimum",
      "Maximum"
    )
  ],
  row.names = FALSE
)

cat("\nSpearman correlation results:\n")

print(
  correlation_results[
    correlation_results$Annotation_level ==
      "celltype_minor",
  ],
  row.names = FALSE
)

cat("\nKruskal-Wallis results:\n")

print(
  kw_results[
    kw_results$Annotation_level ==
      "celltype_minor",
  ],
  row.names = FALSE
)

cat("\nFisher's exact test results:\n")
print(fisher_results, row.names = FALSE)

cat("\nExploratory logistic regression:\n")
print(regression_results, row.names = FALSE)

cat("\nRegression diagnostics:\n")
print(model_diagnostics, row.names = FALSE)

# ------------------------------------------------------------
# 20. Save analysis notes
# ------------------------------------------------------------

analysis_notes <- c(
  "WuImmune module characteristics analysis",
  "",
  "Primary annotation level: celltype_minor",
  "Supplementary levels: major and subset",
  "Number of modules: 62",
  "",
  "Agreement is the maximum number of methods",
  "selecting the same highest-scoring cell population.",
  "",
  "Gene detection was calculated across all cells.",
  "Detection frequency may reflect cell population abundance.",
  "",
  "Mean Jaccard includes zero-overlap comparisons",
  "with all 61 other modules.",
  "",
  "The Jaccard threshold of 0.25 is exploratory.",
  "Biological categories are provisional.",
  "",
  "Constant variables are not statistically tested.",
  "",
  "BH correction is applied separately within each",
  "annotation level and numerical test family.",
  "Fisher tests are adjusted across annotation levels.",
  "",
  "Logistic regression compares complete agreement",
  "against incomplete agreement at the minor level.",
  "Numerical regression predictors are standardized.",
  "Regression p-values and Wald intervals are exploratory.",
  "",
  "Overlapping gene modules may not be independent.",
  "Statistical inference assumes independent observations.",
  "Results should therefore be interpreted cautiously.",
  "",
  "No causal relationships are established.",
  "No original data, scores or gene lists were modified."
)

writeLines(
  analysis_notes,
  file.path(
    output_dir,
    "WuImmune_characteristics_analysis_notes.txt"
  )
)

# ------------------------------------------------------------
# 21. Verify generated outputs
# ------------------------------------------------------------

expected_figures <- c(
  "WuImmune_module_size_vs_agreement_votes",
  "WuImmune_gene_detection_by_agreement",
  "WuImmune_gene_detection_vs_agreement_votes",
  "WuImmune_maximum_overlap_by_agreement",
  "WuImmune_overlap_count_by_agreement",
  "WuImmune_characteristics_agreement_heatmap",
  "WuImmune_size_agreement_by_biological_category"
)

expected_figure_files <- file.path(
  figure_dir,
  c(
    paste0(expected_figures, ".png"),
    paste0(expected_figures, ".pdf")
  )
)

expected_results <- file.path(
  output_dir,
  c(
    "WuImmune_module_characteristics.csv",
    "WuImmune_characteristics_all_levels.csv",
    "WuImmune_characteristics_minor.csv",
    "WuImmune_characteristics_descriptive_summary.csv",
    "WuImmune_characteristics_Spearman.csv",
    "WuImmune_characteristics_Kruskal_Wallis.csv",
    "WuImmune_biological_category_Fisher_test.csv",
    "WuImmune_biological_category_contingency.csv",
    "WuImmune_exploratory_logistic_regression.csv",
    "WuImmune_regression_diagnostics.csv",
    "WuImmune_characteristics_analysis_notes.txt"
  )
)

expected_files <- c(
  expected_figure_files,
  expected_results
)

stopifnot(
  all(file.exists(expected_files)),
  all(file.info(expected_files)$size > 0)
)

runtime <- as.numeric(
  difftime(
    Sys.time(),
    start_time,
    units = "secs"
  )
)

cat("\n============================================\n")
cat("SCRIPT 33: FINAL SUMMARY\n")
cat("============================================\n")

cat("Total modules: 62\n")
cat("Annotation levels: 3\n")
cat("Primary annotation: Minor\n")
cat("Spearman records:", nrow(correlation_results), "\n")
cat("Kruskal-Wallis records:", nrow(kw_results), "\n")
cat("Fisher tests:", nrow(fisher_results), "\n")
cat("Exploratory regression models:", length(model_formulas), "\n")
cat("Result files verified:", length(expected_results), "\n")
cat("Visualizations generated: 7\n")
cat("Figure files verified:", length(expected_figure_files), "\n")
cat("Results directory:", output_dir, "\n")
cat("Figures directory:", figure_dir, "\n")
cat("Runtime:", round(runtime, 2), "seconds\n")

cat("\nBiological classifications remain provisional.\n")
cat("Statistical findings are exploratory.\n")
cat("No original module scores were recalculated.\n")
cat("No original data or gene lists were modified.\n")

cat("\nScript 33 completed successfully.\n")
