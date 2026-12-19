
# ============================================================
# Script 35a
# Identify WuImmune module refinement candidates
#
# Dataset: WuImmune
# Modules: Four selected biological modules
# Methods: Nine scoring methods
#
# Purpose:
# Identify potential single-gene module refinements using
# existing LOGO ranking and biological specificity results.
#
# No module score recalculation.
# No modification of original modules.
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

start_time <- Sys.time()

# ============================================================
# 1. Configuration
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

modules <- c(
  "Cytotoxic",
  "Plasma_cell_differentiation",
  "Memory_B_cell",
  "B_cell_identity"
)

module_labels <- c(
  Cytotoxic = "Cytotoxic",
  Plasma_cell_differentiation = "Plasma cell differentiation",
  Memory_B_cell = "Memory B cell",
  B_cell_identity = "B cell identity"
)

expected_genes <- c(
  Cytotoxic = 8,
  Plasma_cell_differentiation = 4,
  Memory_B_cell = 6,
  B_cell_identity = 7
)

expected_total_genes <- 25
expected_total_experiments <- 225
expected_methods <- 9
expected_cells <- 50063

tolerance <- 1e-10
majority_threshold <- 5

input_dir <- "results/LOGO"

output_dir <- "results/Module_refinement"

figure_dir <- "figures/Module_refinement"

prefix <- "WuImmune_module_refinement"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

cat("\n===== MODULE REFINEMENT CANDIDATE ANALYSIS =====\n")

cat("Modules:", length(modules), "\n")
cat("Methods:", length(methods), "\n")
cat("Expected gene removals:", expected_total_genes, "\n")
cat("Expected experiments:", expected_total_experiments, "\n")
cat("Score recalculation: NO\n")
cat("Original module modification: NO\n")
cat("Start time:", format(start_time), "\n")

# ============================================================
# 2. Input file configuration
# ============================================================

specificity_prefixes <- c(
  Cytotoxic =
    "WuImmune_Cytotoxic_LOGO_specificity",

  Plasma_cell_differentiation =
    "WuImmune_Plasma_LOGO_specificity",

  Memory_B_cell =
    "WuImmune_Memory_B_cell_LOGO_specificity",

  B_cell_identity =
    "WuImmune_B_cell_identity_LOGO_specificity"
)

input_files <- setNames(
  file.path(
    input_dir,
    paste0(modules, "_specificity"),
    paste0(
      specificity_prefixes[modules],
      "_ranking_specificity_comparison.csv"
    )
  ),
  modules
)

verification_files <- setNames(
  file.path(
    input_dir,
    paste0(modules, "_specificity"),
    paste0(
      specificity_prefixes[modules],
      "_verification.csv"
    )
  ),
  modules
)

required_files <- c(
  input_files,
  verification_files
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0) {

  print(missing_files)

  stop("Required input files are missing.")
}

cat("\nInput files: PASS\n")

print(input_files)

input_checksums <- tools::md5sum(
  unname(required_files)
)

# ============================================================
# 3. Verify original score reproducibility
# ============================================================

verification_list <- list()

for (module in modules) {

  verification <- read.csv(
    verification_files[[module]],
    stringsAsFactors = FALSE
  )

  required_columns <- c(
    "Method",
    "Module",
    "Cells",
    "Maximum_absolute_difference",
    "Reproducibility"
  )

  if (!all(
    required_columns %in% names(verification)
  )) {
    stop(
      "Missing verification columns: ",
      module
    )
  }

  if (
    nrow(verification) != expected_methods ||
    !setequal(verification$Method, methods) ||
    anyDuplicated(verification$Method) ||
    any(verification$Cells != expected_cells) ||
    any(verification$Module !=
          paste0(module, "_module")) ||
    any(!is.finite(
      verification$Maximum_absolute_difference
    )) ||
    any(verification$Maximum_absolute_difference < 0) ||
    any(verification$Maximum_absolute_difference >
          tolerance) ||
    !all(verification$Reproducibility == "PASS")
  ) {
    stop(
      "Original score verification failed: ",
      module
    )
  }

  verification_list[[module]] <-
    verification[, required_columns]

  cat(
    module,
    "| Original score verification: PASS\n"
  )
}

verification_summary <- do.call(
  rbind,
  verification_list
)

rownames(verification_summary) <- NULL

stopifnot(
  nrow(verification_summary) == 36
)

write.csv(
  verification_summary,
  file.path(
    output_dir,
    paste0(prefix, "_verification.csv")
  ),
  row.names = FALSE
)

cat("\nAll 36 original score checks: PASS\n")

# ============================================================
# 4. Load existing LOGO comparison results
# ============================================================

required_columns <- c(
  "Method",
  "Module",
  "Removed_gene",
  "Target_population",
  "Spearman",
  "Pearson",
  "Ranking_disruption",
  "Original_AUROC",
  "AUROC",
  "Delta_AUROC"
)

numeric_columns <- c(
  "Spearman",
  "Pearson",
  "Ranking_disruption",
  "Original_AUROC",
  "AUROC",
  "Delta_AUROC"
)

all_results_list <- list()

for (module in modules) {

  current_data <- read.csv(
    input_files[[module]],
    stringsAsFactors = FALSE
  )

  if (!all(
    required_columns %in% names(current_data)
  )) {

    stop(
      "Missing comparison columns: ",
      module
    )
  }

  current_data <- current_data[
    , required_columns
  ]

  expected_rows <-
    expected_genes[[module]] * expected_methods

  if (nrow(current_data) != expected_rows) {

    stop(
      "Unexpected experiment count: ",
      module
    )
  }

  if (anyNA(current_data)) {

    stop("Missing values detected: ", module)
  }

  if (!all(
    current_data$Module ==
      paste0(module, "_module")
  )) {

    stop("Incorrect module identity: ", module)
  }

  if (!setequal(
    unique(current_data$Method),
    methods
  )) {

    stop("Method mismatch: ", module)
  }

  if (
    length(unique(current_data$Removed_gene)) !=
    expected_genes[[module]]
  ) {

    stop("Gene count mismatch: ", module)
  }

  experiment_counts <- table(
    current_data$Method,
    current_data$Removed_gene
  )

  if (!all(experiment_counts == 1)) {

    stop(
      "Missing or duplicated experiments: ",
      module
    )
  }

  for (column in numeric_columns) {

    if (
      !is.numeric(current_data[[column]]) ||
      any(!is.finite(current_data[[column]]))
    ) {

      stop(
        "Invalid numerical values: ",
        module,
        " / ",
        column
      )
    }
  }

  # Validate correlation ranges.

  if (
    any(abs(current_data$Spearman) > 1 + tolerance) ||
    any(abs(current_data$Pearson) > 1 + tolerance)
  ) {
    stop("Invalid correlation range: ", module)
  }

  # Validate AUROC ranges.

  if (
    any(current_data$Original_AUROC < 0) ||
    any(current_data$Original_AUROC > 1) ||
    any(current_data$AUROC < 0) ||
    any(current_data$AUROC > 1)
  ) {

    stop("Invalid AUROC values: ", module)
  }

  # Validate Delta AUROC.

  calculated_delta <-
    current_data$AUROC -
    current_data$Original_AUROC

  if (
    any(
      abs(
        calculated_delta -
          current_data$Delta_AUROC
      ) > tolerance
    )
  ) {

    stop("Delta AUROC validation failed: ", module)
  }

  # Validate ranking disruption.

  calculated_disruption <-
    1 - current_data$Spearman

  if (
    any(
      abs(
        calculated_disruption -
          current_data$Ranking_disruption
      ) > tolerance
    )
  ) {

    stop(
      "Ranking disruption validation failed: ",
      module
    )
  }

  # Confirm original AUROC is constant across variants
  # within each scoring method.

  for (method in methods) {

    original_values <- current_data$Original_AUROC[
      current_data$Method == method
    ]

    if (
      max(original_values) -
        min(original_values) > tolerance
    ) {

      stop(
        "Inconsistent baseline AUROC: ",
        module,
        " / ",
        method
      )
    }
  }

  current_data$Module_key <- module

  current_data$Absolute_delta_AUROC <-
    abs(current_data$Delta_AUROC)

  current_data$Direction <- ifelse(
    current_data$Delta_AUROC > tolerance,
    "Improved",
    ifelse(
      current_data$Delta_AUROC < -tolerance,
      "Reduced",
      "Unchanged"
    )
  )

  all_results_list[[module]] <- current_data

  cat(
    module,
    "| Experiments:",
    nrow(current_data),
    "| Validation: PASS\n"
  )
}

all_results <- do.call(
  rbind,
  all_results_list
)

rownames(all_results) <- NULL

stopifnot(
  nrow(all_results) == expected_total_experiments
)

cat("\nCombined experiment validation: PASS\n")

write.csv(
  all_results,
  file.path(
    output_dir,
    paste0(prefix, "_all225_experiments.csv")
  ),
  row.names = FALSE
)

# ============================================================
# 5. Summarize gene removal effects
# ============================================================

gene_summary_list <- list()

summary_index <- 1

for (module in modules) {

  module_data <- all_results[
    all_results$Module_key == module,
  ]

  genes <- unique(
    module_data$Removed_gene
  )

  for (gene in genes) {

    gene_data <- module_data[
      module_data$Removed_gene == gene,
    ]

    stopifnot(
      nrow(gene_data) == expected_methods
    )

    gene_summary_list[[summary_index]] <-
      data.frame(

        Module = module,

        Removed_gene = gene,

        Target_population =
          paste(
            unique(gene_data$Target_population),
            collapse = "; "
          ),

        Number_of_methods =
          nrow(gene_data),

        Original_module_size =
          expected_genes[[module]],

        Candidate_module_size =
          expected_genes[[module]] - 1,

        Mean_original_AUROC =
          mean(gene_data$Original_AUROC),

        Mean_LOGO_AUROC =
          mean(gene_data$AUROC),

        Mean_delta_AUROC =
          mean(gene_data$Delta_AUROC),

        SD_delta_AUROC =
          sd(gene_data$Delta_AUROC),

        Minimum_delta_AUROC =
          min(gene_data$Delta_AUROC),

        Maximum_delta_AUROC =
          max(gene_data$Delta_AUROC),

        Mean_absolute_delta_AUROC =
          mean(gene_data$Absolute_delta_AUROC),

        Methods_improved =
          sum(gene_data$Direction == "Improved"),

        Methods_reduced =
          sum(gene_data$Direction == "Reduced"),

        Methods_unchanged =
          sum(gene_data$Direction == "Unchanged"),

        Mean_Spearman =
          mean(gene_data$Spearman),

        SD_Spearman =
          sd(gene_data$Spearman),

        Mean_Pearson =
          mean(gene_data$Pearson),

        Mean_ranking_disruption =
          mean(gene_data$Ranking_disruption),

        stringsAsFactors = FALSE
      )

    summary_index <- summary_index + 1
  }
}

gene_summary <- do.call(
  rbind,
  gene_summary_list
)

rownames(gene_summary) <- NULL

stopifnot(
  nrow(gene_summary) == expected_total_genes,
  all(
    gene_summary$Methods_improved +
      gene_summary$Methods_reduced +
      gene_summary$Methods_unchanged ==
      expected_methods
  )
)

gene_summary$Improvement_percentage <-
  100 * gene_summary$Methods_improved /
  expected_methods

cat("\nGene summary validation: PASS\n")

# ============================================================
# 6. Exploratory candidate classification
# ============================================================

gene_summary$Candidate_category <- ifelse(

  gene_summary$Mean_delta_AUROC <= tolerance,

  "No mean improvement",

  ifelse(

    gene_summary$Methods_improved ==
      expected_methods,

    "Unanimous improvement",

    ifelse(

      gene_summary$Methods_improved >=
        majority_threshold,

      "Majority improvement",

      "Limited evidence"
    )
  )
)

gene_summary$Candidate_for_investigation <-
  gene_summary$Mean_delta_AUROC > tolerance &
  gene_summary$Methods_improved >= majority_threshold

gene_summary$Biological_justification <-
  "Pending"

gene_summary$Independent_validation <-
  "Pending"

gene_summary$Permanent_gene_removal <-
  "NO"

gene_summary$Candidate_status <- ifelse(

  gene_summary$Candidate_for_investigation,

  "Exploratory candidate",

  "Not shortlisted"
)

# ============================================================
# 7. Rank candidate removals within each module
# ============================================================

gene_summary$Within_module_AUROC_rank <-
  NA_integer_

for (module in modules) {

  index <- which(
    gene_summary$Module == module
  )

  gene_summary$Within_module_AUROC_rank[index] <-
    rank(
      -gene_summary$Mean_delta_AUROC[index],
      ties.method = "min"
    )
}

gene_summary <- gene_summary[
  order(
    match(gene_summary$Module, modules),
    gene_summary$Within_module_AUROC_rank
  ),
]

rownames(gene_summary) <- NULL

write.csv(
  gene_summary,
  file.path(
    output_dir,
    paste0(prefix, "_all25_gene_summary.csv")
  ),
  row.names = FALSE
)

cat("\n===== ALL GENE REMOVAL RESULTS =====\n")

print(
  gene_summary[, c(
    "Module",
    "Removed_gene",
    "Mean_delta_AUROC",
    "Methods_improved",
    "Mean_ranking_disruption",
    "Candidate_category"
  )],
  row.names = FALSE
)

# ============================================================
# 8. Extract shortlisted candidates
# ============================================================

candidates <- gene_summary[
  gene_summary$Candidate_for_investigation,
]

candidates <- candidates[
  order(
    -candidates$Mean_delta_AUROC,
    -candidates$Methods_improved
  ),
]

rownames(candidates) <- NULL

candidates$Review_order <-
  seq_len(nrow(candidates))

write.csv(
  candidates,
  file.path(
    output_dir,
    paste0(prefix, "_shortlisted_candidates.csv")
  ),
  row.names = FALSE
)

cat("\n===== SHORTLISTED REFINEMENT CANDIDATES =====\n")

print(
  candidates[, c(
    "Module",
    "Removed_gene",
    "Mean_original_AUROC",
    "Mean_LOGO_AUROC",
    "Mean_delta_AUROC",
    "Methods_improved",
    "Mean_Spearman",
    "Mean_ranking_disruption",
    "Candidate_category"
  )],
  row.names = FALSE
)

# ============================================================
# 9. Construct candidate gene definitions
# ============================================================
#
# Candidate definitions are created from the verified
# LOGO gene names.
#
# Each candidate is a separate single-gene removal.
# No combined removal is performed.
#
# Original module files remain unchanged.
# ============================================================

candidate_definition_list <- list()

if (nrow(candidates) > 0) {

  for (i in seq_len(nrow(candidates))) {

    module <- candidates$Module[i]

    removed_gene <- candidates$Removed_gene[i]

    original_genes <- unique(
      all_results$Removed_gene[
        all_results$Module_key == module
      ]
    )

    candidate_genes <- setdiff(
      original_genes,
      removed_gene
    )

    stopifnot(
      length(original_genes) ==
        expected_genes[[module]],

      length(candidate_genes) ==
        expected_genes[[module]] - 1
    )

    candidate_definition_list[[i]] <-
      data.frame(

        Module = module,

        Original_module =
          paste0(module, "_module"),

        Candidate_module =
          paste0(
            module,
            "_module__LOGO__",
            removed_gene
          ),

        Removed_gene = removed_gene,

        Original_genes =
          paste(
            sort(original_genes),
            collapse = "; "
          ),

        Candidate_genes =
          paste(
            sort(candidate_genes),
            collapse = "; "
          ),

        Original_size =
          length(original_genes),

        Candidate_size =
          length(candidate_genes),

        Biological_justification =
          "Pending",

        Independent_validation =
          "Pending",

        Approved_for_replacement =
          "NO",

        stringsAsFactors = FALSE
      )
  }

  candidate_definitions <- do.call(
    rbind,
    candidate_definition_list
  )

} else {

  candidate_definitions <- data.frame(
    Module = character(),
    Original_module = character(),
    Candidate_module = character(),
    Removed_gene = character(),
    Original_genes = character(),
    Candidate_genes = character(),
    Original_size = integer(),
    Candidate_size = integer(),
    Biological_justification = character(),
    Independent_validation = character(),
    Approved_for_replacement = character()
  )
}

write.csv(
  candidate_definitions,
  file.path(
    output_dir,
    paste0(prefix, "_candidate_definitions.csv")
  ),
  row.names = FALSE
)

cat("\n===== CANDIDATE MODULE DEFINITIONS =====\n")

print(
  candidate_definitions,
  row.names = FALSE
)

# ============================================================
# 10. Candidate-level method results
# ============================================================

candidate_method_results <- merge(

  all_results,

  candidates[, c(
    "Module",
    "Removed_gene",
    "Candidate_category"
  )],

  by.x = c(
    "Module_key",
    "Removed_gene"
  ),

  by.y = c(
    "Module",
    "Removed_gene"
  ),

  all = FALSE
)

stopifnot(
  nrow(candidate_method_results) ==
    nrow(candidates) * expected_methods
)

write.csv(
  candidate_method_results,
  file.path(
    output_dir,
    paste0(prefix, "_candidate_method_results.csv")
  ),
  row.names = FALSE
)

# ============================================================
# 11. Module-level summary
# ============================================================

module_summary_list <- lapply(
  modules,
  function(module) {

    current <- gene_summary[
      gene_summary$Module == module,
    ]

    best <- current[
      which.max(current$Mean_delta_AUROC),
    ]

    data.frame(

      Module = module,

      Genes_evaluated = nrow(current),

      LOGO_experiments =
        nrow(current) * expected_methods,

      Positive_mean_improvement =
        sum(
          current$Mean_delta_AUROC > tolerance
        ),

      Shortlisted_candidates =
        sum(current$Candidate_for_investigation),

      Unanimous_candidates =
        sum(
          current$Candidate_category ==
            "Unanimous improvement"
        ),

      Largest_mean_delta_gene =
        best$Removed_gene,

      Largest_mean_delta_AUROC =
        best$Mean_delta_AUROC,

      stringsAsFactors = FALSE
    )
  }
)

module_summary <- do.call(
  rbind,
  module_summary_list
)

rownames(module_summary) <- NULL

write.csv(
  module_summary,
  file.path(
    output_dir,
    paste0(prefix, "_module_summary.csv")
  ),
  row.names = FALSE
)

cat("\n===== MODULE SUMMARY =====\n")

print(module_summary, row.names = FALSE)

# ============================================================
# 12. Plot configuration
# ============================================================

gene_summary$Module_label <- factor(
  unname(
    module_labels[gene_summary$Module]
  ),
  levels = unname(module_labels[modules])
)

gene_summary$Gene_label <- paste(
  gene_summary$Module,
  gene_summary$Removed_gene,
  sep = ": "
)

gene_summary$Gene_label <- factor(
  gene_summary$Gene_label,
  levels = rev(
    gene_summary$Gene_label
  )
)

category_colors <- c(

  "Unanimous improvement" = "#2166AC",

  "Majority improvement" = "#67A9CF",

  "Limited evidence" = "#F4A582",

  "No mean improvement" = "#B2182B"
)

base_theme <- theme_bw(base_size = 12) +

  theme(
    plot.title = element_text(
      face = "bold",
      size = 14
    ),

    plot.subtitle = element_text(
      size = 10
    ),

    strip.text = element_text(
      face = "bold"
    ),

    legend.position = "bottom",

    panel.grid.minor = element_blank()
  )

saved_figures <- character()

save_figure <- function(
    plot,
    name,
    width = 12,
    height = 8
) {

  png_file <- file.path(
    figure_dir,
    paste0(prefix, "_", name, ".png")
  )

  pdf_file <- file.path(
    figure_dir,
    paste0(prefix, "_", name, ".pdf")
  )

  ggsave(
    filename = png_file,
    plot = plot,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    filename = pdf_file,
    plot = plot,
    width = width,
    height = height,
    bg = "white"
  )

  saved_figures <<- c(
    saved_figures,
    png_file,
    pdf_file
  )

  cat("Saved figure:", name, "\n")
}

# ============================================================
# 13. Figure 1: Mean AUROC change
# ============================================================

p1 <- ggplot(
  gene_summary,
  aes(
    x = Gene_label,
    y = Mean_delta_AUROC,
    fill = Candidate_category
  )
) +

  geom_col(width = 0.75) +

  geom_errorbar(
    aes(
      ymin = Mean_delta_AUROC - SD_delta_AUROC,
      ymax = Mean_delta_AUROC + SD_delta_AUROC
    ),
    width = 0.2
  ) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +

  facet_wrap(
    ~ Module_label,
    scales = "free_x",
    ncol = 2
  ) +

  coord_flip() +

  scale_x_discrete(
    labels = function(x) {
      sub("^.*: ", "", x)
    }
  ) +

  scale_fill_manual(
    values = category_colors
  ) +

  labs(
    title = "Gene removal and biological specificity",
    subtitle =
      "Mean and descriptive SD across nine scoring methods",
    x = "Removed gene",
    y = "Mean Delta AUROC",
    fill = "Screening category"
  ) +

  base_theme

save_figure(
  p1,
  "gene_removal_AUROC",
  width = 14,
  height = 10
)

# ============================================================
# 14. Figure 2: Consistency across scoring methods
# ============================================================

p2 <- ggplot(
  gene_summary,
  aes(
    x = Gene_label,
    y = Methods_improved,
    fill = Candidate_category
  )
) +

  geom_col(width = 0.75) +

  geom_hline(
    yintercept = majority_threshold,
    linetype = "dashed"
  ) +

  facet_wrap(
    ~ Module_label,
    scales = "free_x",
    ncol = 2
  ) +

  coord_flip() +

  scale_x_discrete(
    labels = function(x) {
      sub("^.*: ", "", x)
    }
  ) +

  scale_y_continuous(
    breaks = 0:9,
    limits = c(0, 9.5)
  ) +

  scale_fill_manual(
    values = category_colors
  ) +

  labs(
    title = "Consistency of specificity improvement",
    subtitle =
      "Dashed line: exploratory majority threshold",
    x = "Removed gene",
    y = "Number of methods with improved AUROC",
    fill = "Screening category"
  ) +

  base_theme

save_figure(
  p2,
  "improvement_consistency",
  width = 14,
  height = 10
)

# ============================================================
# 15. Figure 3: Ranking disruption versus AUROC improvement
# ============================================================

p3 <- ggplot(
  gene_summary,
  aes(
    x = Mean_ranking_disruption,
    y = Mean_delta_AUROC,
    color = Candidate_category
  )
) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +

  geom_point(size = 3.5) +

  geom_text(
    aes(label = Removed_gene),
    vjust = -0.8,
    size = 3,
    check_overlap = TRUE
  ) +

  facet_wrap(
    ~ Module_label,
    ncol = 2
  ) +

  scale_color_manual(
    values = category_colors
  ) +

  labs(
    title = "Ranking disruption versus specificity improvement",
    subtitle =
      "Each point represents one gene removal across nine methods",
    x = "Mean ranking disruption (1 - Spearman)",
    y = "Mean Delta AUROC",
    color = "Screening category"
  ) +

  base_theme

save_figure(
  p3,
  "ranking_vs_specificity",
  width = 14,
  height = 9
)

# ============================================================
# 16. Candidate-specific figures
# ============================================================

if (nrow(candidates) > 0) {

  candidates$Candidate_label <- paste(
    unname(
      module_labels[candidates$Module]
    ),
    candidates$Removed_gene,
    sep = ": "
  )

  candidates$Candidate_label <- factor(
    candidates$Candidate_label,
    levels = rev(
      candidates$Candidate_label
    )
  )

  # ----------------------------------------------------------
  # Figure 4: Shortlisted candidates
  # ----------------------------------------------------------

  p4 <- ggplot(
    candidates,
    aes(
      x = Candidate_label,
      y = Mean_delta_AUROC,
      fill = Candidate_category
    )
  ) +

    geom_col(width = 0.7) +

    geom_text(
      aes(
        label = sprintf(
          "%+.5f (%d/9)",
          Mean_delta_AUROC,
          Methods_improved
        )
      ),
      hjust = -0.05,
      size = 3.5
    ) +

    coord_flip(clip = "off") +

    scale_y_continuous(
      expand = expansion(
        mult = c(0, 0.4)
      )
    ) +

    scale_fill_manual(
      values = category_colors
    ) +

    labs(
      title = "Candidate module refinements",
      subtitle =
        "Exploratory shortlist, not approved module modifications",
      x = NULL,
      y = "Mean Delta AUROC",
      fill = "Screening category"
    ) +

    base_theme

  save_figure(
    p4,
    "shortlisted_candidates",
    width = 13,
    height = 7
  )

  # ----------------------------------------------------------
  # Figure 5: Candidate improvement heatmap
  # ----------------------------------------------------------

  candidate_method_results$Candidate_label <- paste(
    unname(
      module_labels[
        candidate_method_results$Module_key
      ]
    ),

    candidate_method_results$Removed_gene,

    sep = ": "
  )

  candidate_method_results$Candidate_label <- factor(
    candidate_method_results$Candidate_label,

    levels = levels(
      candidates$Candidate_label
    )
  )

  candidate_method_results$Method <- factor(
    candidate_method_results$Method,
    levels = methods
  )

  p5 <- ggplot(
    candidate_method_results,
    aes(
      x = Method,
      y = Candidate_label,
      fill = Delta_AUROC
    )
  ) +

    geom_tile(color = "white") +

    geom_text(
      aes(
        label = sprintf(
          "%+.4f",
          Delta_AUROC
        )
      ),
      size = 3
    ) +

    scale_fill_gradient2(
      low = "#B2182B",
      mid = "white",
      high = "#2166AC",
      midpoint = 0
    ) +

    labs(
      title =
        "Candidate refinements across nine scoring methods",
      subtitle =
        "Positive Delta AUROC indicates improved discrimination",
      x = "Scoring method",
      y = NULL,
      fill = "Delta AUROC"
    ) +

    base_theme +

    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      )
    )

  save_figure(
    p5,
    "candidate_method_heatmap",
    width = 15,
    height = 7
  )

  # ----------------------------------------------------------
  # Figure 6: Original versus candidate AUROC
  # ----------------------------------------------------------

  comparison_plot_data <- rbind(

    data.frame(

      Candidate =
        candidates$Candidate_label,

      Version = "Original",

      Mean_AUROC =
        candidates$Mean_original_AUROC
    ),

    data.frame(

      Candidate =
        candidates$Candidate_label,

      Version = "Candidate",

      Mean_AUROC =
        candidates$Mean_LOGO_AUROC
    )
  )

  comparison_plot_data$Version <- factor(
    comparison_plot_data$Version,
    levels = c(
      "Original",
      "Candidate"
    )
  )

  p6 <- ggplot(
    comparison_plot_data,
    aes(
      x = Candidate,
      y = Mean_AUROC,
      fill = Version
    )
  ) +

    geom_col(
      position = position_dodge(
        width = 0.8
      ),
      width = 0.7
    ) +

    geom_hline(
      yintercept = 0.5,
      linetype = "dashed"
    ) +

    coord_flip() +

    scale_y_continuous(
      limits = c(0, 1)
    ) +

    scale_fill_manual(
      values = c(
        Original = "#999999",
        Candidate = "#2166AC"
      )
    ) +

    labs(
      title = "Original versus candidate module specificity",
      subtitle =
        "Mean AUROC across nine scoring methods",
      x = NULL,
      y = "Mean AUROC",
      fill = "Module version"
    ) +

    base_theme

  save_figure(
    p6,
    "original_vs_candidate_AUROC",
    width = 13,
    height = 7
  )
}

# ============================================================
# 17. Figure 7: Candidate counts across modules
# ============================================================

module_summary$Module_label <- factor(
  unname(
    module_labels[module_summary$Module]
  ),
  levels = unname(module_labels[modules])
)

p7 <- ggplot(
  module_summary,
  aes(
    x = Module_label,
    y = Shortlisted_candidates
  )
) +

  geom_col(
    fill = "#2166AC",
    width = 0.65
  ) +

  geom_text(
    aes(label = Shortlisted_candidates),
    vjust = -0.5,
    size = 4
  ) +

  scale_y_continuous(
    breaks = seq(
      0,
      max(module_summary$Genes_evaluated)
    ),

    expand = expansion(
      mult = c(0, 0.15)
    )
  ) +

  labs(
    title = "Refinement candidates across selected modules",
    subtitle =
      "Positive mean AUROC change and majority improvement",
    x = "Biological module",
    y = "Number of shortlisted genes"
  ) +

  base_theme +

  theme(
    axis.text.x = element_text(
      angle = 25,
      hjust = 1
    )
  )

save_figure(
  p7,
  "candidate_counts",
  width = 11,
  height = 6
)

# ============================================================
# 18. Methodological notes
# ============================================================

methodological_notes <- c(

  "WuImmune module refinement candidate analysis",

  "",

  "Purpose:",

  paste(
    "Identify potential single-gene refinements",
    "from existing LOGO results."
  ),

  "",

  "Input:",

  "Four selected modules.",

  "Nine scoring methods.",

  "25 module-specific gene removals.",

  "225 LOGO experiments.",

  "",

  "Screening criteria:",

  paste(
    "Positive mean Delta AUROC greater than",
    tolerance
  ),

  paste(
    "Improvement in at least",
    majority_threshold,
    "of nine methods for shortlisting."
  ),

  "Unanimous improvement requires all nine methods.",

  "",

  "Interpretation:",

  paste(
    "The magnitude of improvement and ranking",
    "disruption are retained for interpretation."
  ),

  paste(
    "No minimum biologically meaningful effect",
    "size has been established."
  ),

  paste(
    "Small positive changes may have limited",
    "biological relevance."
  ),

  paste(
    "The scoring methods use the same dataset",
    "and are not independent biological replicates."
  ),

  paste(
    "Standard deviations across methods are",
    "descriptive, not confidence intervals."
  ),

  paste(
    "AUROC evaluates discrimination against",
    "the selected WuImmune annotation labels."
  ),

  paste(
    "Ranking disruption does not independently",
    "establish biological correctness."
  ),

  "",

  "Limitations:",

  paste(
    "Candidate selection and evaluation use the",
    "same WuImmune dataset."
  ),

  paste(
    "Observed AUROC improvements may therefore",
    "be optimistic."
  ),

  paste(
    "Each candidate represents one individual",
    "gene removal."
  ),

  paste(
    "Effects of multiple simultaneous gene",
    "removals have not been evaluated."
  ),

  paste(
    "Candidate gene lists are reconstructed from",
    "the verified LOGO removals and stored as",
    "separate exploratory definitions."
  ),

  paste(
    "Biological justification and independent",
    "validation remain necessary."
  ),

  paste(
    "For downstream machine learning,",
    "data-driven refinement must be restricted",
    "to training data."
  ),

  "",

  "Original modules remain unchanged.",

  "No module scores were recalculated.",

  "No candidate is approved for permanent replacement."
)

writeLines(
  methodological_notes,
  file.path(
    output_dir,
    paste0(prefix, "_methodological_notes.txt")
  )
)

# ============================================================
# 19. Verify output files and input preservation
# ============================================================

expected_figures <- if (
  nrow(candidates) > 0
) {
  7
} else {
  4
}

stopifnot(
  length(saved_figures) ==
    expected_figures * 2,

  all(file.exists(saved_figures)),

  all(file.info(saved_figures)$size > 0)
)

cat("\nFigure verification: PASS\n")

final_checksums <- tools::md5sum(
  unname(required_files)
)

if (!identical(
  input_checksums,
  final_checksums
)) {

  stop("Input files were modified.")
}

cat("Original input preservation: PASS\n")

runtime_seconds <- as.numeric(
  difftime(
    Sys.time(),
    start_time,
    units = "secs"
  )
)

runtime_summary <- data.frame(

  Script = "35a",

  Modules = length(modules),

  Methods = length(methods),

  Genes_evaluated = nrow(gene_summary),

  LOGO_experiments = nrow(all_results),

  Shortlisted_candidates = nrow(candidates),

  Score_recalculation = "NO",

  Runtime_seconds = runtime_seconds
)

write.csv(
  runtime_summary,
  file.path(
    output_dir,
    paste0(prefix, "_runtime.csv")
  ),
  row.names = FALSE
)

expected_output_files <- file.path(

  output_dir,

  paste0(
    prefix,

    c(
      "_verification.csv",
      "_all225_experiments.csv",
      "_all25_gene_summary.csv",
      "_shortlisted_candidates.csv",
      "_candidate_definitions.csv",
      "_candidate_method_results.csv",
      "_module_summary.csv",
      "_methodological_notes.txt",
      "_runtime.csv"
    )
  )
)

stopifnot(

  all(file.exists(expected_output_files)),

  all(file.info(expected_output_files)$size > 0)
)

cat("Output file verification: PASS\n")

# ============================================================
# 20. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat("Modules evaluated:", length(modules), "\n")

cat("Scoring methods:", length(methods), "\n")

cat(
  "Original score checks:",
  nrow(verification_summary),
  "/ 36 PASS\n"
)

cat(
  "LOGO experiments evaluated:",
  nrow(all_results),
  "\n"
)

cat(
  "Individual gene removals evaluated:",
  nrow(gene_summary),
  "\n"
)

cat(
  "Shortlisted candidates:",
  nrow(candidates),
  "\n"
)

cat(
  "Unanimous candidates:",
  sum(
    gene_summary$Candidate_category ==
      "Unanimous improvement"
  ),
  "\n"
)

cat(
  "Majority candidates:",
  sum(
    gene_summary$Candidate_category ==
      "Majority improvement"
  ),
  "\n"
)

if (nrow(candidates) > 0) {

  cat(
    "Largest mean AUROC improvement:",
    candidates$Removed_gene[1],
    "\n"
  )

  cat(
    "Associated module:",
    candidates$Module[1],
    "\n"
  )

  cat(
    "Mean Delta AUROC:",
    candidates$Mean_delta_AUROC[1],
    "\n"
  )
}

cat("Biological justification: PENDING\n")

cat("Independent validation: PENDING\n")

cat("Permanent gene removal: NO\n")

cat("Score recalculation: NO\n")

cat(
  "Figures generated:",
  expected_figures,
  "\n"
)

cat(
  "PNG files:",
  expected_figures,
  "\n"
)

cat(
  "PDF files:",
  expected_figures,
  "\n"
)

cat("Figure verification: PASS\n")

cat("Output file verification: PASS\n")

cat("Original input files unchanged.\n")

cat("Original modules unchanged.\n")

cat(
  "Total runtime:",
  runtime_seconds,
  "seconds\n"
)

cat(
  "Results directory:",
  output_dir,
  "\n"
)

cat(
  "Figures directory:",
  figure_dir,
  "\n"
)

cat("\nScript 35a completed successfully.\n")
