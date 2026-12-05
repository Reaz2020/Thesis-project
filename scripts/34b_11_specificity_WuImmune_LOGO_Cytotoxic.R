# ============================================================
# Script 34b_11
# Biological cell population specificity
# Cytotoxic LOGO analysis
# Branch B: Biological robustness
# Dataset: WuImmune
#
# Target: annotated NK and CD8 T cells
# Primary metric: AUROC
# No module score recalculation
#
# Updated:
# Correct verification filenames for JASMINE and GSVA.
# Existing input files remain unchanged.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

start_time <- Sys.time()

set.seed(123)

# ============================================================
# 1. Configuration
# ============================================================

module_name <- "Cytotoxic_module"

prefix <- "WuImmune_Cytotoxic_LOGO_specificity"

input_dir <- "results/LOGO/pilot"

output_dir <- "results/LOGO/Cytotoxic_specificity"

figure_dir <- file.path(
  "figures",
  "Leave_out_genes",
  "Cytotoxic",
  "Biological_specificity"
)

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

genes <- c(
  "NKG7",
  "GNLY",
  "PRF1",
  "GZMB",
  "GZMH",
  "CTSW",
  "KLRD1",
  "FGFBP2"
)

variants <- c(
  "Original",
  genes
)

expected_cells <- 50063

tolerance <- 1e-10

manual_annotation_column <- NULL

manual_NK_labels <- NULL

manual_CD8_labels <- NULL

cat("\n===== BIOLOGICAL SPECIFICITY ANALYSIS =====\n")

cat("Module:", module_name, "\n")
cat("Methods:", length(methods), "\n")
cat("LOGO variants:", length(genes), "\n")

# ============================================================
# 2. Load reference cell annotations
# ============================================================

wu <- readRDS(
  "data/WuImmune_reclustered.rds"
)

metadata <- wu[[]]

cell_ids <- rownames(metadata)

stopifnot(
  nrow(metadata) == expected_cells,
  !anyNA(cell_ids),
  !anyDuplicated(cell_ids)
)

annotation_candidates <- intersect(
  c(
    "celltype_major",
    "celltype_minor",
    "celltype_subset"
  ),
  names(metadata)
)

stopifnot(
  length(annotation_candidates) > 0
)

cat("\n===== AVAILABLE REFERENCE ANNOTATIONS =====\n")

for (column in annotation_candidates) {

  cat("\nAnnotation column:", column, "\n")

  print(
    table(
      metadata[[column]],
      useNA = "ifany"
    )
  )
}

# ============================================================
# 3. Identify NK and CD8 T-cell populations
# ============================================================

normalize_label <- function(x) {

  gsub(
    "[^a-z0-9]",
    "",
    tolower(as.character(x))
  )
}

NK_aliases <- c(
  "nk",
  "nkcell",
  "nkcells",
  "naturalkiller",
  "naturalkillercell",
  "naturalkillercells"
)

CD8_aliases <- c(
  "cd8",
  "cd8t",
  "cd8ts",
  "cd8tcell",
  "cd8tcells",
  "tcellcd8",
  "tcellscd8",
  "cd8positivetcell",
  "cd8positivetcells"
)

annotation_column <- NULL

NK_labels <- character()

CD8_labels <- character()

if (!is.null(manual_annotation_column)) {

  stopifnot(
    manual_annotation_column %in%
      names(metadata),
    length(manual_NK_labels) > 0,
    length(manual_CD8_labels) > 0
  )

  annotation_column <- manual_annotation_column

  NK_labels <- manual_NK_labels

  CD8_labels <- manual_CD8_labels

} else {

  for (column in annotation_candidates) {

    labels <- sort(
      unique(
        as.character(metadata[[column]])
      )
    )

    labels <- labels[
      !is.na(labels)
    ]

    normalized <- normalize_label(labels)

    current_NK <- labels[
      normalized %in% NK_aliases
    ]

    current_CD8 <- labels[
      normalized %in% CD8_aliases
    ]

    if (
      length(current_NK) > 0 &&
      length(current_CD8) > 0
    ) {

      annotation_column <- column

      NK_labels <- current_NK

      CD8_labels <- current_CD8

      break
    }
  }
}

if (is.null(annotation_column)) {

  stop(
    paste(
      "Could not identify both NK and CD8 T-cell",
      "populations using exact recognized labels.",
      "Inspect the annotation tables printed above."
    )
  )
}

target_populations <- unique(
  c(
    NK_labels,
    CD8_labels
  )
)

stopifnot(
  all(
    target_populations %in%
      as.character(
        metadata[[annotation_column]]
      )
  ),
  length(
    intersect(
      NK_labels,
      CD8_labels
    )
  ) == 0
)

cat("\n===== SELECTED TARGET POPULATIONS =====\n")

cat(
  "Annotation column:",
  annotation_column,
  "\n"
)

cat(
  "NK populations:",
  paste(NK_labels, collapse = "; "),
  "\n"
)

cat(
  "CD8 populations:",
  paste(CD8_labels, collapse = "; "),
  "\n"
)

annotations <- data.frame(
  cell_id = cell_ids,
  Population = as.character(
    metadata[[annotation_column]]
  ),
  stringsAsFactors = FALSE
)

rm(wu, metadata)
gc()

valid_annotation <- (
  !is.na(annotations$Population) &
    nzchar(
      trimws(annotations$Population)
    )
)

annotations_valid <- annotations[
  valid_annotation,
  ,
  drop = FALSE
]

annotations_valid$Target <- (
  annotations_valid$Population %in%
    target_populations
)

number_target <- sum(
  annotations_valid$Target
)

number_other <- sum(
  !annotations_valid$Target
)

number_NK <- sum(
  annotations_valid$Population %in%
    NK_labels
)

number_CD8 <- sum(
  annotations_valid$Population %in%
    CD8_labels
)

stopifnot(
  number_target > 0,
  number_other > 0,
  number_NK > 0,
  number_CD8 > 0,
  number_target == number_NK + number_CD8
)

cat("\nAnnotation validation: PASS\n")

cat("Total cells:", nrow(annotations), "\n")

cat(
  "Cells with valid annotations:",
  nrow(annotations_valid),
  "\n"
)

cat(
  "Excluded cells:",
  sum(!valid_annotation),
  "\n"
)

cat("NK cells:", number_NK, "\n")
cat("CD8 T cells:", number_CD8, "\n")
cat("Target cells:", number_target, "\n")
cat("Other cells:", number_other, "\n")

population_counts <- as.data.frame(
  table(annotations_valid$Population)
)

names(population_counts) <- c(
  "Population",
  "Number_of_cells"
)

population_counts$Target <- (
  population_counts$Population %in%
    target_populations
)

write.csv(
  population_counts,
  file.path(
    output_dir,
    paste0(
      prefix,
      "_population_counts.csv"
    )
  ),
  row.names = FALSE
)

# ============================================================
# 4. AUROC calculation
# Mann-Whitney rank statistic
# ============================================================

calculate_auroc <- function(
    score,
    target
) {

  stopifnot(
    length(score) == length(target),
    all(is.finite(score)),
    !anyNA(target)
  )

  n_positive <- as.numeric(
    sum(target)
  )

  n_negative <- as.numeric(
    sum(!target)
  )

  stopifnot(
    n_positive > 0,
    n_negative > 0
  )

  score_ranks <- rank(
    score,
    ties.method = "average"
  )

  rank_sum <- sum(
    score_ranks[target]
  )

  u_statistic <- rank_sum -
    (
      n_positive *
        (n_positive + 1)
    ) / 2

  auroc <- u_statistic /
    (n_positive * n_negative)

  stopifnot(
    is.finite(auroc),
    auroc >= -tolerance,
    auroc <= 1 + tolerance
  )

  auroc
}

# ============================================================
# 5. Validate AUROC calculation
# ============================================================

test_labels <- c(
  FALSE,
  FALSE,
  TRUE,
  TRUE
)

stopifnot(
  abs(
    calculate_auroc(
      c(1, 2, 3, 4),
      test_labels
    ) - 1
  ) <= tolerance,

  abs(
    calculate_auroc(
      c(4, 3, 2, 1),
      test_labels
    )
  ) <= tolerance,

  abs(
    calculate_auroc(
      c(1, 1, 1, 1),
      test_labels
    ) - 0.5
  ) <= tolerance
)

cat("AUROC function validation: PASS\n")

# ============================================================
# 6. Prepare result containers
# ============================================================

specificity_results <- list()

population_results <- list()

verification_results <- list()

result_index <- 0

population_index <- 0

verification_index <- 0

population_levels <- sort(
  unique(
    annotations_valid$Population
  )
)

target_population_name <- paste(
  target_populations,
  collapse = "; "
)

# ============================================================
# 7. Process all nine scoring methods
# ============================================================

for (method in methods) {

  cat(
    "\nProcessing method:",
    method,
    "\n"
  )

  score_file <- file.path(
    input_dir,
    paste0(
      "WuImmune_LOGO_",
      method,
      "_scores.rds"
    )
  )

  # ----------------------------------------------------------
  # UPDATED SECTION:
  # JASMINE and GSVA use their original saved filenames.
  #
  # No existing files are renamed, copied or modified.
  # ----------------------------------------------------------

  verification_suffix <- if (
    method %in% c("JASMINE", "GSVA")
  ) {

    "_original_verification.csv"

  } else {

    "_verification.csv"
  }

  verification_file <- file.path(
    input_dir,
    paste0(
      "WuImmune_LOGO_",
      method,
      verification_suffix
    )
  )

  original_file <- file.path(
    "results",
    paste0(
      "WuImmune_",
      method,
      "_scores.rds"
    )
  )

  required_files <- c(
    score_file,
    verification_file,
    original_file
  )

  if (!all(file.exists(required_files))) {

    stop(
      "Missing input file(s): ",
      paste(
        required_files[
          !file.exists(required_files)
        ],
        collapse = "; "
      )
    )
  }

  cat(
    "Verification file:",
    basename(verification_file),
    "\n"
  )

  # ----------------------------------------------------------
  # 7A. Verify previous reproducibility results
  # ----------------------------------------------------------

  verification <- read.csv(
    verification_file,
    stringsAsFactors = FALSE
  )

  stopifnot(
    nrow(verification) > 0,
    "Reproducibility" %in%
      names(verification),
    all(
      verification$Reproducibility ==
        "PASS"
    )
  )

  # ----------------------------------------------------------
  # 7B. Load saved original and LOGO scores
  # ----------------------------------------------------------

  scores <- readRDS(
    score_file
  )

  original_scores <- readRDS(
    original_file
  )

  original_column <- paste0(
    method,
    "__",
    module_name
  )

  logo_columns <- paste0(
    method,
    "__",
    module_name,
    "__LOGO__",
    genes
  )

  expected_columns <- c(
    original_column,
    logo_columns
  )

  missing_columns <- setdiff(
    expected_columns,
    names(scores)
  )

  if (length(missing_columns) > 0) {

    stop(
      method,
      " missing score columns: ",
      paste(
        missing_columns,
        collapse = "; "
      )
    )
  }

  stopifnot(
    "cell_id" %in% names(scores),
    "cell_id" %in% names(original_scores),
    original_column %in%
      names(original_scores),
    nrow(scores) == expected_cells,
    nrow(original_scores) == expected_cells,
    !anyNA(scores$cell_id),
    !anyNA(original_scores$cell_id),
    !anyDuplicated(scores$cell_id),
    !anyDuplicated(original_scores$cell_id),
    setequal(scores$cell_id, cell_ids),
    setequal(original_scores$cell_id, cell_ids)
  )

  score_index <- match(
    cell_ids,
    scores$cell_id
  )

  original_index <- match(
    cell_ids,
    original_scores$cell_id
  )

  stopifnot(
    !anyNA(score_index),
    !anyNA(original_index)
  )

  original_reference <- original_scores[[original_column]][original_index]

  original_logo <- scores[[original_column]][score_index]

  stopifnot(
    all(is.finite(original_reference)),
    all(is.finite(original_logo))
  )

  maximum_difference <- max(
    abs(
      original_reference -
        original_logo
    )
  )

  spearman_verification <- cor(
    original_reference,
    original_logo,
    method = "spearman"
  )

  pearson_verification <- cor(
    original_reference,
    original_logo,
    method = "pearson"
  )

  stopifnot(
    maximum_difference <= tolerance,
    abs(
      spearman_verification - 1
    ) <= tolerance,
    abs(
      pearson_verification - 1
    ) <= tolerance
  )

  verification_index <-
    verification_index + 1

  verification_results[[verification_index]] <- data.frame(
    Method = method,
    Module = module_name,
    Cells = expected_cells,
    Maximum_absolute_difference =
      maximum_difference,
    Spearman =
      spearman_verification,
    Pearson =
      pearson_verification,
    Tolerance = tolerance,
    Reproducibility = "PASS"
  )

  cat(
    method,
    "| Original score verification: PASS\n"
  )

  # ----------------------------------------------------------
  # 7C. Evaluate original and eight LOGO variants
  # ----------------------------------------------------------

  for (i in seq_along(expected_columns)) {

    column <- expected_columns[i]

    variant <- variants[i]

    score <- scores[[column]][score_index]

    stopifnot(
      length(score) == expected_cells,
      all(is.finite(score))
    )

    score <- score[
      valid_annotation
    ]

    target <- annotations_valid$Target

    target_scores <- score[
      target
    ]

    other_scores <- score[
      !target
    ]

    auroc <- calculate_auroc(
      score,
      target
    )

    rank_biserial <- 2 * auroc - 1

    result_index <-
      result_index + 1

    specificity_results[[result_index]] <- data.frame(
      Method = method,

      Module = module_name,

      Variant = variant,

      Removed_gene = ifelse(
        variant == "Original",
        NA_character_,
        variant
      ),

      Annotation = annotation_column,

      Target_population =
        target_population_name,

      Total_cells = length(score),

      Target_cells =
        length(target_scores),

      Other_cells =
        length(other_scores),

      Module_size = ifelse(
        variant == "Original",
        8,
        7
      ),

      AUROC = auroc,

      Rank_biserial =
        rank_biserial,

      Target_mean =
        mean(target_scores),

      Other_mean =
        mean(other_scores),

      Target_median =
        median(target_scores),

      Other_median =
        median(other_scores),

      Mean_difference =
        mean(target_scores) -
        mean(other_scores),

      Median_difference =
        median(target_scores) -
        median(other_scores)
    )

    # --------------------------------------------------------
    # 7D. Population-level score summaries
    # --------------------------------------------------------

    for (population in population_levels) {

      population_score <- score[
        annotations_valid$Population ==
          population
      ]

      population_index <-
        population_index + 1

      population_results[[population_index]] <- data.frame(
        Method = method,

        Module = module_name,

        Variant = variant,

        Population = population,

        Number_of_cells =
          length(population_score),

        Mean_score =
          mean(population_score),

        Median_score =
          median(population_score),

        SD_score = if (
          length(population_score) > 1
        ) {

          sd(population_score)

        } else {

          NA_real_
        }
      )
    }

    cat(
      method,
      "|", variant,
      "| AUROC:",
      sprintf("%.6f", auroc),
      "\n"
    )
  }

  rm(
    scores,
    original_scores
  )

  gc()
}

# ============================================================
# 8. Combine specificity results
# ============================================================

specificity <- do.call(
  rbind,
  specificity_results
)

population_summary <- do.call(
  rbind,
  population_results
)

verification_summary <- do.call(
  rbind,
  verification_results
)

rownames(specificity) <- NULL

rownames(population_summary) <- NULL

rownames(verification_summary) <- NULL

stopifnot(
  nrow(specificity) == 81,
  nrow(verification_summary) == 9,
  !anyDuplicated(
    specificity[, c(
      "Method",
      "Variant"
    )]
  ),
  all(
    table(
      specificity$Method,
      specificity$Variant
    ) == 1
  ),
  all(is.finite(specificity$AUROC))
)

cat("\nCombined specificity validation: PASS\n")

# ============================================================
# 9. Calculate change relative to original module
# ============================================================

baseline <- specificity[
  specificity$Variant == "Original",
  ,
  drop = FALSE
]

stopifnot(
  nrow(baseline) == 9,
  !anyDuplicated(baseline$Method)
)

specificity$Original_AUROC <-
  baseline$AUROC[
    match(
      specificity$Method,
      baseline$Method
    )
  ]

specificity$Delta_AUROC <-
  specificity$AUROC -
  specificity$Original_AUROC

specificity$Direction <- ifelse(
  specificity$Delta_AUROC > tolerance,
  "Improved",
  ifelse(
    specificity$Delta_AUROC < -tolerance,
    "Reduced",
    "Unchanged"
  )
)

logo_comparison <- specificity[
  specificity$Variant != "Original",
  ,
  drop = FALSE
]

stopifnot(
  nrow(logo_comparison) == 72,
  all(
    is.finite(
      logo_comparison$Delta_AUROC
    )
  ),
  all(
    abs(
      specificity$Delta_AUROC[
        specificity$Variant == "Original"
      ]
    ) <= tolerance
  )
)

cat("\n===== ORIGINAL MODULE AUROC =====\n")

print(
  baseline[, c(
    "Method",
    "AUROC",
    "Rank_biserial",
    "Target_cells",
    "Other_cells"
  )],
  row.names = FALSE
)

cat("\n===== LOGO SPECIFICITY COMPARISON =====\n")

print(
  logo_comparison[, c(
    "Method",
    "Removed_gene",
    "Original_AUROC",
    "AUROC",
    "Delta_AUROC",
    "Direction"
  )],
  row.names = FALSE
)

# ============================================================
# 10. Gene-level biological specificity summary
# ============================================================

gene_summary <- do.call(
  rbind,
  lapply(
    genes,
    function(gene) {

      d <- logo_comparison[
        logo_comparison$Removed_gene == gene,
        ,
        drop = FALSE
      ]

      data.frame(
        Gene = gene,

        Number_of_methods = nrow(d),

        Mean_original_AUROC =
          mean(d$Original_AUROC),

        Mean_LOGO_AUROC =
          mean(d$AUROC),

        Mean_delta_AUROC =
          mean(d$Delta_AUROC),

        SD_delta_AUROC =
          sd(d$Delta_AUROC),

        Minimum_delta_AUROC =
          min(d$Delta_AUROC),

        Maximum_delta_AUROC =
          max(d$Delta_AUROC),

        Mean_absolute_delta_AUROC =
          mean(abs(d$Delta_AUROC)),

        Methods_improved = sum(
          d$Delta_AUROC > tolerance
        ),

        Methods_reduced = sum(
          d$Delta_AUROC < -tolerance
        ),

        Methods_unchanged = sum(
          abs(d$Delta_AUROC) <= tolerance
        )
      )
    }
  )
)

gene_summary <- gene_summary[
  order(
    gene_summary$Mean_delta_AUROC
  ),
  ,
  drop = FALSE
]

rownames(gene_summary) <- NULL

cat("\n===== GENE SPECIFICITY SUMMARY =====\n")

print(
  gene_summary,
  row.names = FALSE
)

# ============================================================
# 11. Method-level biological specificity summary
# ============================================================

method_summary <- do.call(
  rbind,
  lapply(
    methods,
    function(method) {

      d <- logo_comparison[
        logo_comparison$Method == method,
        ,
        drop = FALSE
      ]

      data.frame(
        Method = method,

        Original_AUROC =
          unique(d$Original_AUROC),

        Mean_LOGO_AUROC =
          mean(d$AUROC),

        Mean_delta_AUROC =
          mean(d$Delta_AUROC),

        SD_delta_AUROC =
          sd(d$Delta_AUROC),

        Mean_absolute_delta_AUROC =
          mean(abs(d$Delta_AUROC)),

        Minimum_LOGO_AUROC =
          min(d$AUROC),

        Maximum_LOGO_AUROC =
          max(d$AUROC),

        Methods_variants_improved = sum(
          d$Delta_AUROC > tolerance
        ),

        Methods_variants_reduced = sum(
          d$Delta_AUROC < -tolerance
        ),

        Most_damaging_removal = paste(
          d$Removed_gene[
            d$Delta_AUROC ==
              min(d$Delta_AUROC)
          ],
          collapse = "; "
        )
      )
    }
  )
)

method_summary <- method_summary[
  order(
    -method_summary$Original_AUROC
  ),
  ,
  drop = FALSE
]

rownames(method_summary) <- NULL

cat("\n===== METHOD SPECIFICITY SUMMARY =====\n")

print(
  method_summary,
  row.names = FALSE
)

# ============================================================
# 12. Integrate with Cytotoxic script 34b_10
# ============================================================

ranking_file <- file.path(
  "results",
  "LOGO",
  "Cytotoxic_comparison",
  "WuImmune_Cytotoxic_LOGO_all9_comparison.csv"
)

stopifnot(
  file.exists(ranking_file)
)

ranking_results <- read.csv(
  ranking_file,
  stringsAsFactors = FALSE
)

stopifnot(
  nrow(ranking_results) == 72,
  !anyDuplicated(
    ranking_results[, c(
      "Method",
      "Removed_gene"
    )]
  )
)

integrated_results <- merge(
  logo_comparison,

  ranking_results[, c(
    "Method",
    "Removed_gene",
    "Spearman",
    "Pearson",
    "Ranking_disruption",
    "Gene_influence_rank"
  )],

  by = c(
    "Method",
    "Removed_gene"
  ),

  all.x = TRUE,

  sort = FALSE
)

stopifnot(
  nrow(integrated_results) == 72,
  all(
    is.finite(
      integrated_results$Ranking_disruption
    )
  )
)

integrated_results$AUROC_loss <-
  -integrated_results$Delta_AUROC

cat("\nRanking and specificity integration: PASS\n")

# ============================================================
# 13. Save numerical results
# ============================================================

save_table <- function(
    data,
    suffix
) {

  path <- file.path(
    output_dir,
    paste0(
      prefix,
      "_",
      suffix,
      ".csv"
    )
  )

  write.csv(
    data,
    path,
    row.names = FALSE
  )

  cat(
    "Saved table:",
    basename(path),
    "\n"
  )
}

save_table(
  specificity,
  "all81_specificity"
)

save_table(
  baseline,
  "original_AUROC"
)

save_table(
  logo_comparison,
  "all72_LOGO_comparison"
)

save_table(
  population_summary,
  "population_score_summary"
)

save_table(
  gene_summary,
  "gene_summary"
)

save_table(
  method_summary,
  "method_summary"
)

save_table(
  integrated_results,
  "ranking_specificity_comparison"
)

save_table(
  verification_summary,
  "verification"
)

# ============================================================
# 14. Visualization settings
# ============================================================

plot_data <- specificity

plot_data$Method <- factor(
  plot_data$Method,
  levels = methods
)

plot_data$Variant <- factor(
  plot_data$Variant,
  levels = rev(variants)
)

logo_plot <- logo_comparison

logo_plot$Method <- factor(
  logo_plot$Method,
  levels = methods
)

logo_plot$Removed_gene <- factor(
  logo_plot$Removed_gene,
  levels = genes
)

subtitle_text <- paste0(
  "Cytotoxic | 9 methods | ",
  number_target,
  " target cells | ",
  number_other,
  " other cells"
)

thesis_theme <- theme_minimal(
  base_size = 13
) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 17
    ),
    plot.subtitle = element_text(
      size = 11
    ),
    axis.title = element_text(
      face = "bold"
    ),
    panel.grid.minor = element_blank(),
    plot.caption = element_text(
      size = 10
    ),
    plot.margin = margin(
      15, 20, 15, 15
    )
  )

saved_files <- character()

save_figure <- function(
    plot,
    suffix,
    width = 12,
    height = 7
) {

  filename <- paste0(
    prefix,
    "_",
    suffix
  )

  png_path <- file.path(
    figure_dir,
    paste0(filename, ".png")
  )

  pdf_path <- file.path(
    figure_dir,
    paste0(filename, ".pdf")
  )

  ggsave(
    filename = png_path,
    plot = plot,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    filename = pdf_path,
    plot = plot,
    width = width,
    height = height,
    bg = "white"
  )

  saved_files <<- c(
    saved_files,
    png_path,
    pdf_path
  )

  cat(
    "Saved figure:",
    filename,
    "\n"
  )
}

# ============================================================
# 15. Figure 1: Original module biological specificity
# ============================================================

p1 <- ggplot(
  baseline,
  aes(
    x = AUROC,
    y = reorder(
      Method,
      AUROC
    )
  )
) +
  geom_col(
    fill = "#326B9D",
    width = 0.65
  ) +
  geom_text(
    aes(
      label = sprintf("%.4f", AUROC)
    ),
    hjust = -0.15,
    size = 4
  ) +
  geom_vline(
    xintercept = 0.5,
    linetype = "dashed",
    colour = "grey40"
  ) +
  coord_cartesian(
    xlim = c(0, 1.1)
  ) +
  labs(
    title = "Original Cytotoxic module specificity",
    subtitle = subtitle_text,
    x = "AUROC",
    y = "Scoring method",
    caption = paste(
      "Target: annotated NK and CD8 T cells.",
      "Dashed line represents chance-level AUROC."
    )
  ) +
  thesis_theme

save_figure(
  p1,
  "original_AUROC"
)

# ============================================================
# 16. Figure 2: AUROC heatmap
# ============================================================

p2 <- ggplot(
  plot_data,
  aes(
    x = Method,
    y = Variant,
    fill = AUROC
  )
) +
  geom_tile(
    colour = "white",
    linewidth = 0.8
  ) +
  geom_text(
    aes(
      label = sprintf("%.4f", AUROC),
      colour = abs(AUROC - 0.5) > 0.25
    ),
    size = 3.7
  ) +
  scale_colour_manual(
    values = c(
      "TRUE" = "white",
      "FALSE" = "black"
    ),
    guide = "none"
  ) +
  scale_fill_gradient2(
    low = "#B2182B",
    mid = "white",
    high = "#2166AC",
    midpoint = 0.5,
    limits = c(0, 1),
    name = "AUROC"
  ) +
  labs(
    title = "Biological specificity before and after gene removal",
    subtitle = subtitle_text,
    x = "Scoring method",
    y = "Original or removed gene",
    caption = paste(
      "Higher AUROC indicates better discrimination",
      "of annotated NK and CD8 T cells."
    )
  ) +
  thesis_theme +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 40,
      hjust = 1
    )
  )

save_figure(
  p2,
  "AUROC_heatmap",
  width = 12,
  height = 9
)

# ============================================================
# 17. Figure 3: Change in AUROC heatmap
# ============================================================

delta_limit <- max(
  abs(logo_plot$Delta_AUROC)
)

if (delta_limit == 0) {

  delta_limit <- 0.001
}

p3 <- ggplot(
  logo_plot,
  aes(
    x = Method,
    y = Removed_gene,
    fill = Delta_AUROC
  )
) +
  geom_tile(
    colour = "white",
    linewidth = 0.8
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%+.4f",
        Delta_AUROC
      ),
      colour =
        abs(Delta_AUROC) >
        0.65 * delta_limit
    ),
    size = 3.6
  ) +
  scale_colour_manual(
    values = c(
      "TRUE" = "white",
      "FALSE" = "black"
    ),
    guide = "none"
  ) +
  scale_fill_gradient2(
    low = "#B2182B",
    mid = "white",
    high = "#2166AC",
    midpoint = 0,
    limits = c(
      -delta_limit,
      delta_limit
    ),
    name = "Delta AUROC"
  ) +
  labs(
    title = "Change in biological specificity after gene removal",
    subtitle = subtitle_text,
    x = "Scoring method",
    y = "Removed gene",
    caption = paste(
      "Positive values indicate improved discrimination;",
      "negative values indicate reduced discrimination."
    )
  ) +
  thesis_theme +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 40,
      hjust = 1
    )
  )

save_figure(
  p3,
  "delta_AUROC_heatmap",
  width = 12,
  height = 9
)

# ============================================================
# 18. Figure 4: Overall gene influence on specificity
# ============================================================

gene_summary$Direction <- ifelse(
  gene_summary$Mean_delta_AUROC > tolerance,
  "Improved",
  ifelse(
    gene_summary$Mean_delta_AUROC < -tolerance,
    "Reduced",
    "Unchanged"
  )
)

p4 <- ggplot(
  gene_summary,
  aes(
    x = Mean_delta_AUROC,
    y = reorder(
      Gene,
      Mean_delta_AUROC
    ),
    fill = Direction
  )
) +
  geom_col(
    width = 0.65
  ) +
  geom_errorbar(
    aes(
      xmin = Mean_delta_AUROC -
        SD_delta_AUROC,

      xmax = Mean_delta_AUROC +
        SD_delta_AUROC
    ),
    orientation = "y",
    width = 0.2
  ) +
  geom_vline(
    xintercept = 0,
    colour = "grey40"
  ) +
  scale_fill_manual(
    values = c(
      Improved = "#326B9D",
      Reduced = "#C65D57",
      Unchanged = "#999999"
    )
  ) +
  labs(
    title = "Overall influence of Cytotoxic genes on specificity",
    subtitle = subtitle_text,
    x = "Mean change in AUROC",
    y = "Removed gene",
    caption = paste(
      "Mean across nine methods.",
      "Error bars represent +/- 1 SD."
    )
  ) +
  thesis_theme

save_figure(
  p4,
  "overall_gene_specificity"
)

# ============================================================
# 19. Figure 5: Stability of biological specificity
# ============================================================

p5 <- ggplot(
  method_summary,
  aes(
    x = Mean_absolute_delta_AUROC,
    y = reorder(
      Method,
      -Mean_absolute_delta_AUROC
    )
  )
) +
  geom_col(
    fill = "#26835B",
    width = 0.65
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.4f",
        Mean_absolute_delta_AUROC
      )
    ),
    hjust = -0.15,
    size = 4
  ) +
  scale_x_continuous(
    expand = expansion(
      mult = c(0, 0.25)
    )
  ) +
  labs(
    title = "Stability of biological specificity",
    subtitle = subtitle_text,
    x = "Mean absolute change in AUROC",
    y = "Scoring method",
    caption = paste(
      "Lower values indicate more stable discrimination.",
      "Stability does not imply high original AUROC."
    )
  ) +
  thesis_theme

save_figure(
  p5,
  "method_specificity_stability"
)

# ============================================================
# 20. Figure 6: Original versus modified AUROC
# ============================================================

p6 <- ggplot(
  logo_plot,
  aes(
    x = Original_AUROC,
    y = AUROC,
    colour = Removed_gene
  )
) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_point(
    size = 3.5,
    alpha = 0.85
  ) +
  facet_wrap(
    ~ Method,
    ncol = 3
  ) +
  coord_fixed(
    xlim = c(0, 1),
    ylim = c(0, 1)
  ) +
  labs(
    title = "Original versus modified module discrimination",
    subtitle = subtitle_text,
    x = "Original AUROC",
    y = "LOGO AUROC",
    colour = "Removed gene",
    caption = paste(
      "Above diagonal: improved discrimination.",
      "Below diagonal: reduced discrimination."
    )
  ) +
  thesis_theme

save_figure(
  p6,
  "original_vs_LOGO_AUROC",
  width = 12,
  height = 11
)

# ============================================================
# 21. Figure 7: Ranking disruption versus AUROC loss
# ============================================================

integrated_results$Method <- factor(
  integrated_results$Method,
  levels = methods
)

p7 <- ggplot(
  integrated_results,
  aes(
    x = Ranking_disruption,
    y = AUROC_loss,
    colour = Removed_gene
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_point(
    size = 3.2,
    alpha = 0.85
  ) +
  facet_wrap(
    ~ Method,
    ncol = 3
  ) +
  labs(
    title = "Ranking disruption versus biological specificity loss",
    subtitle = subtitle_text,
    x = "Ranking disruption (1 - Spearman)",
    y = "AUROC loss (original - modified)",
    colour = "Removed gene",
    caption = paste(
      "Ranking instability and biological discrimination",
      "measure different properties."
    )
  ) +
  thesis_theme

save_figure(
  p7,
  "ranking_vs_specificity",
  width = 13,
  height = 10
)

# ============================================================
# 22. Figure 8: Population-level score profiles
# ============================================================

population_plot <- population_summary

population_plot$Standardized_median <-
  NA_real_

for (method in methods) {

  for (variant in variants) {

    index <- which(
      population_plot$Method == method &
        population_plot$Variant == variant
    )

    values <- population_plot$Median_score[
      index
    ]

    value_sd <- sd(values)

    population_plot$Standardized_median[
      index
    ] <- if (
      is.finite(value_sd) &&
        value_sd > 0
    ) {

      (
        values - mean(values)
      ) / value_sd

    } else {

      rep(
        0,
        length(values)
      )
    }
  }
}

population_plot$Method <- factor(
  population_plot$Method,
  levels = methods
)

population_plot$Variant <- factor(
  population_plot$Variant,
  levels = variants
)

p8 <- ggplot(
  population_plot,
  aes(
    x = Variant,
    y = Population,
    fill = Standardized_median
  )
) +
  geom_tile(
    colour = "white",
    linewidth = 0.5
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.2f",
        Standardized_median
      )
    ),
    size = 2.7
  ) +
  scale_fill_gradient2(
    low = "#B2182B",
    mid = "white",
    high = "#2166AC",
    midpoint = 0,
    name = "Standardized\nmedian"
  ) +
  facet_wrap(
    ~ Method,
    ncol = 3
  ) +
  labs(
    title = "Biological population score profiles",
    subtitle = subtitle_text,
    x = "Original or removed gene",
    y = "Reference population",
    caption = paste(
      "Population median scores standardized separately",
      "within each method and variant."
    )
  ) +
  thesis_theme +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

save_figure(
  p8,
  "population_score_heatmap",
  width = 19,
  height = 13
)

# ============================================================
# 23. Figure 9: Gene specificity changes across methods
# ============================================================

p9 <- ggplot(
  logo_plot,
  aes(
    x = Removed_gene,
    y = Delta_AUROC
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_boxplot(
    fill = "#B8CFE5",
    outlier.shape = NA
  ) +
  geom_jitter(
    aes(
      colour = Method
    ),
    width = 0.12,
    height = 0,
    size = 3,
    alpha = 0.85
  ) +
  coord_flip() +
  labs(
    title = "Consistency of biological effects across methods",
    subtitle = subtitle_text,
    x = "Removed gene",
    y = "Change in AUROC",
    colour = "Scoring method",
    caption = paste(
      "Each dot represents one scoring method.",
      "Positive values indicate improved discrimination."
    )
  ) +
  thesis_theme

save_figure(
  p9,
  "gene_specificity_boxplot"
)

# ============================================================
# 24. Verify generated figures
# ============================================================

stopifnot(
  length(saved_files) == 18,
  all(file.exists(saved_files)),
  all(
    file.info(saved_files)$size > 0
  )
)

cat("\nFigure verification: PASS\n")

# ============================================================
# 25. Save methodological notes
# ============================================================

notes <- c(

  "Branch B: Biological robustness.",

  "Dataset: WuImmune.",

  "Module: Cytotoxic_module.",

  paste(
    "Reference annotation:",
    annotation_column
  ),

  paste(
    "NK populations:",
    paste(
      NK_labels,
      collapse = "; "
    )
  ),

  paste(
    "CD8 populations:",
    paste(
      CD8_labels,
      collapse = "; "
    )
  ),

  paste(
    "Comparator:",
    "all other cells with valid annotations."
  ),

  "Nine scoring methods.",

  "Eight LOGO variants per method.",

  "Nine original module evaluations.",

  "72 modified module evaluations.",

  "81 total specificity evaluations.",

  "No module scores recalculated.",

  paste(
    "Original module scores verified against",
    "previously saved reference scores."
  ),

  paste(
    "AUROC calculated using the Mann-Whitney",
    "rank statistic with average ranks for ties."
  ),

  paste(
    "Higher scores are expected in target cells.",
    "AUROC direction is not automatically reversed."
  ),

  paste(
    "Delta AUROC = modified AUROC",
    "minus original AUROC."
  ),

  "Positive delta indicates improved discrimination.",

  "Negative delta indicates reduced discrimination.",

  paste(
    "Mean absolute delta AUROC measures",
    "stability of biological discrimination."
  ),

  paste(
    "High specificity stability does not",
    "necessarily indicate high original AUROC."
  ),

  "Rank-biserial correlation = 2 * AUROC - 1.",

  paste(
    "Standard deviations are descriptive",
    "and are not confidence intervals."
  ),

  paste(
    "Raw scores from different methods",
    "are not directly comparable."
  ),

  paste(
    "Population median standardization",
    "is used only for visualization."
  ),

  paste(
    "NK and CD8 T-cell annotations are broad",
    "proxies for cytotoxic cell identity."
  ),

  paste(
    "Not all CD8 T cells are cytotoxic,",
    "and other populations can exhibit cytotoxicity."
  ),

  paste(
    "Pooled AUROC can be affected by the",
    "relative abundance of NK and CD8 cells."
  ),

  paste(
    "This analysis does not independently",
    "validate functional cytotoxicity."
  ),

  paste(
    "Results are descriptive within WuImmune.",
    "No patient-level independent validation",
    "or statistical significance testing performed."
  ),

  paste(
    "Gene removal should not be recommended",
    "solely on the basis of AUROC."
  )
)

writeLines(
  notes,
  file.path(
    output_dir,
    paste0(
      prefix,
      "_methodological_notes.txt"
    )
  )
)

# ============================================================
# 26. Save runtime information
# ============================================================

runtime <- as.numeric(
  difftime(
    Sys.time(),
    start_time,
    units = "secs"
  )
)

runtime_table <- data.frame(
  Module = module_name,

  Annotation = annotation_column,

  Total_cells = expected_cells,

  Evaluated_cells =
    nrow(annotations_valid),

  NK_cells = number_NK,

  CD8_cells = number_CD8,

  Target_cells = number_target,

  Other_cells = number_other,

  Methods = length(methods),

  Original_evaluations = 9,

  LOGO_evaluations = 72,

  Total_evaluations = 81,

  Runtime_seconds = runtime
)

save_table(
  runtime_table,
  "runtime"
)

# ============================================================
# 27. Final summary
# ============================================================

cat("\n===== FINAL SUMMARY =====\n")

cat("Branch: Biological robustness\n")

cat("Module:", module_name, "\n")

cat(
  "Annotation:",
  annotation_column,
  "\n"
)

cat(
  "Target populations:",
  target_population_name,
  "\n"
)

cat("NK cells:", number_NK, "\n")

cat("CD8 T cells:", number_CD8, "\n")

cat("Target cells:", number_target, "\n")

cat("Other cells:", number_other, "\n")

cat("Scoring methods: 9\n")

cat("Original evaluations: 9\n")

cat("LOGO evaluations: 72\n")

cat("Total specificity evaluations: 81\n")

cat("Original score verification: PASS\n")

cat(
  "Highest original AUROC method(s):",
  paste(
    method_summary$Method[
      method_summary$Original_AUROC ==
        max(method_summary$Original_AUROC)
    ],
    collapse = "; "
  ),
  "\n"
)

cat(
  "Gene with lowest mean delta AUROC:",
  paste(
    gene_summary$Gene[
      gene_summary$Mean_delta_AUROC ==
        min(gene_summary$Mean_delta_AUROC)
    ],
    collapse = "; "
  ),
  "\n"
)

cat(
  "Gene with highest mean delta AUROC:",
  paste(
    gene_summary$Gene[
      gene_summary$Mean_delta_AUROC ==
        max(gene_summary$Mean_delta_AUROC)
    ],
    collapse = "; "
  ),
  "\n"
)

cat("Figures generated: 9\n")

cat("PNG files: 9\n")

cat("PDF files: 9\n")

cat("Figure verification: PASS\n")

cat("No module scores recalculated.\n")

cat("Original results unchanged.\n")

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

cat(
  "Runtime:",
  runtime,
  "seconds\n"
)

cat(
  "\nScript 34b_11 completed successfully.\n"
)