# ============================================================
# Script 34d_03
# UCell leave-one-gene-out scoring
# Module: Memory_B_cell
# Dataset: WuImmune
# Branch B: Biological robustness
#
# Original module size: 6
# LOGO module size: 5
# LOGO variants: 6
#
# UCell configuration:
# Assay: RNA
# Slot: data
# Chunk size: 500
# CPU cores: 1
# Seed: 123
#
# Original scores verified before LOGO comparison.
# Original data and previous results remain unchanged.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(UCell)
  library(ggplot2)
})

start_time <- Sys.time()

set.seed(123)

# ============================================================
# 1. Configuration
# ============================================================

method <- "UCell"

module_name <- "Memory_B_cell_module"

prefix <- "WuImmune_LOGO_Memory_B_cell_UCell"

expected_genes <- c(
  "CD27",
  "TNFRSF13B",
  "BANK1",
  "CD80",
  "IGHG1",
  "IGHA1"
)

expected_cells <- 50063

expected_expression_genes <- 29733

expected_original_modules <- 62

expected_LOGO_variants <- 6

chunk_size <- 500

number_of_cores <- 1

seed <- 123

tolerance <- 1e-10

expression_file <- "data/WuImmune_reclustered.rds"

module_file <- "data/WuImmune_62_modules_available.rds"

original_score_file <- "results/WuImmune_UCell_scores.rds"

output_dir <- "results/LOGO/Memory_B_cell"

figure_dir <- file.path(
  "figures",
  "Leave_out_genes",
  "Memory_B_cell",
  "UCell"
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

package_version <- as.character(
  packageVersion("UCell")
)

cat("\n===== MEMORY B CELL UCELL LOGO =====\n")

cat("Method:", method, "\n")
cat("Module:", module_name, "\n")
cat("UCell version:", package_version, "\n")
cat("Chunk size:", chunk_size, "\n")
cat("CPU cores:", number_of_cores, "\n")
cat("Random seed:", seed, "\n")
cat("Start time:", format(start_time), "\n")

# ============================================================
# 2. Check input files
# ============================================================

required_files <- c(
  expression_file,
  module_file,
  original_score_file
)

if (!all(file.exists(required_files))) {

  stop(
    "Missing input files: ",
    paste(
      required_files[
        !file.exists(required_files)
      ],
      collapse = "; "
    )
  )
}

cat("Input files: PASS\n")

# ============================================================
# 3. Load WuImmune dataset
# ============================================================

cat("\nLoading WuImmune dataset...\n")

wu <- readRDS(
  expression_file
)

DefaultAssay(wu) <- "RNA"

expr <- GetAssayData(
  object = wu,
  assay = "RNA",
  layer = "data"
)

cell_ids <- colnames(expr)

expression_gene_ids <- rownames(expr)

stopifnot(
  ncol(expr) == expected_cells,

  nrow(expr) == expected_expression_genes,

  !is.null(cell_ids),

  !is.null(expression_gene_ids),

  !anyNA(cell_ids),

  !anyNA(expression_gene_ids),

  !anyDuplicated(cell_ids),

  !anyDuplicated(expression_gene_ids),

  inherits(expr, "sparseMatrix"),

  identical(
    colnames(wu),
    cell_ids
  )
)

stopifnot(
  all(is.finite(expr@x))
)

rm(expr)

gc()

cat("\nExpression input validation: PASS\n")

cat("Cells:", expected_cells, "\n")

cat("Genes:", expected_expression_genes, "\n")

# ============================================================
# 4. Load original gene modules
# ============================================================

modules <- readRDS(
  module_file
)

stopifnot(
  is.list(modules),

  length(modules) ==
    expected_original_modules,

  !is.null(names(modules)),

  !anyNA(names(modules)),

  !anyDuplicated(names(modules)),

  module_name %in%
    names(modules)
)

original_genes <- modules[[module_name]]

stopifnot(
  length(original_genes) == 6,

  !anyNA(original_genes),

  !anyDuplicated(original_genes),

  setequal(
    original_genes,
    expected_genes
  ),

  all(
    original_genes %in%
      expression_gene_ids
  )
)

cat("\nOriginal module genes:\n")

print(original_genes)

cat("\nOriginal module validation: PASS\n")

# ============================================================
# 5. Generate six LOGO variants
# ============================================================

logo_modules <- lapply(
  original_genes,
  function(gene) {

    setdiff(
      original_genes,
      gene
    )
  }
)

names(logo_modules) <- paste0(
  module_name,
  "__LOGO__",
  original_genes
)

stopifnot(
  length(logo_modules) ==
    expected_LOGO_variants,

  all(
    lengths(logo_modules) == 5
  ),

  !anyDuplicated(
    names(logo_modules)
  )
)

for (i in seq_along(original_genes)) {

  removed_gene <- original_genes[i]

  remaining_genes <- logo_modules[[i]]

  stopifnot(
    !removed_gene %in%
      remaining_genes,

    setequal(
      remaining_genes,
      setdiff(
        original_genes,
        removed_gene
      )
    )
  )
}

# UCell calculates signature scores independently.
# Only the selected original module and its six
# LOGO variants need to be scored.

selected_modules <- c(
  setNames(
    list(original_genes),
    module_name
  ),

  logo_modules
)

stopifnot(
  length(selected_modules) == 7,

  !anyDuplicated(
    names(selected_modules)
  )
)

cat("\n===== LOGO MODULES =====\n")

print(logo_modules)

cat("\nInput checks: PASS\n")

cat("Cells:", expected_cells, "\n")

cat("Expression genes:", expected_expression_genes, "\n")

cat("Original modules available:", length(modules), "\n")

cat("Selected module:", module_name, "\n")

cat("Original module size:", length(original_genes), "\n")

cat("LOGO variants:", length(logo_modules), "\n")

cat("Relevant scoring signatures:", length(selected_modules), "\n")

# ============================================================
# 6. Load previously saved original UCell scores
# ============================================================

original_scores <- readRDS(
  original_score_file
)

original_column <- paste0(
  method,
  "__",
  module_name
)

stopifnot(
  is.data.frame(original_scores),

  "cell_id" %in%
    names(original_scores),

  original_column %in%
    names(original_scores),

  nrow(original_scores) ==
    expected_cells,

  !anyNA(original_scores$cell_id),

  !anyDuplicated(
    original_scores$cell_id
  ),

  setequal(
    original_scores$cell_id,
    cell_ids
  )
)

original_index <- match(
  cell_ids,
  original_scores$cell_id
)

stopifnot(
  !anyNA(original_index)
)

reference_vector <-
  original_scores[[original_column]][original_index]

stopifnot(
  is.numeric(reference_vector),

  length(reference_vector) ==
    expected_cells,

  all(is.finite(reference_vector))
)

rm(
  original_scores,
  original_index
)

gc()

cat("\nOriginal UCell reference input: PASS\n")

# ============================================================
# 7. Prepare UCell scoring
#
# Same UCell configuration as previous LOGO experiments.
#
# The package's existing default ranking parameters
# are retained.
# ============================================================

metadata_columns <- paste0(
  names(selected_modules),
  "_UCell"
)

# Remove conflicting score columns only from
# the in-memory Seurat object.
#
# No original RDS file is modified.

existing_columns <- intersect(
  metadata_columns,
  colnames(wu[[]])
)

if (length(existing_columns) > 0) {

  cat(
    "\nRemoving existing temporary UCell columns",
    "from in-memory object:",
    length(existing_columns),
    "\n"
  )

  for (column in existing_columns) {

    wu[[column]] <- NULL
  }
}

set.seed(seed)

# ============================================================
# 8. Run UCell scoring
# ============================================================

cat("\nStarting UCell scoring...\n")

cat("Cells:", expected_cells, "\n")

cat("Signatures:", length(selected_modules), "\n")

cat("Chunk size:", chunk_size, "\n")

cat("CPU cores:", number_of_cores, "\n")

scoring_start <- Sys.time()

wu <- UCell::AddModuleScore_UCell(
  obj = wu,

  features = selected_modules,

  assay = "RNA",

  slot = "data",

  name = "_UCell",

  chunk.size = chunk_size,

  ncores = number_of_cores
)

scoring_end <- Sys.time()

scoring_seconds <- as.numeric(
  difftime(
    scoring_end,

    scoring_start,

    units = "secs"
  )
)

cat("\nUCell scoring completed.\n")

cat(
  "Scoring runtime:",
  scoring_seconds,
  "seconds\n"
)

# ============================================================
# 9. Extract and standardize scoring results
# ============================================================

metadata <- wu[[]]

missing_columns <- setdiff(
  metadata_columns,
  names(metadata)
)

if (length(missing_columns) > 0) {

  stop(
    "Missing UCell score columns: ",
    paste(
      missing_columns,
      collapse = "; "
    )
  )
}

stopifnot(
  !anyDuplicated(
    rownames(metadata)
  ),

  setequal(
    rownames(metadata),
    cell_ids
  )
)

score_matrix <- as.matrix(
  metadata[
    cell_ids,

    metadata_columns,

    drop = FALSE
  ]
)

colnames(score_matrix) <- names(
  selected_modules
)

stopifnot(
  nrow(score_matrix) ==
    expected_cells,

  ncol(score_matrix) == 7,

  identical(
    rownames(score_matrix),
    cell_ids
  ),

  identical(
    colnames(score_matrix),
    names(selected_modules)
  ),

  all(
    is.finite(score_matrix)
  ),

  all(
    score_matrix >= -tolerance
  ),

  all(
    score_matrix <= 1 + tolerance
  )
)

cat(
  "Score dimensions:",
  dim(score_matrix),
  "\n"
)

cat("Score quality: PASS\n")

rm(
  wu,
  metadata
)

gc()

# ============================================================
# 10. Verify original UCell score reproducibility
# ============================================================

recalculated_original <- score_matrix[, module_name]

maximum_difference <- max(
  abs(
    reference_vector -
      recalculated_original
  )
)

spearman_verification <- cor(
  reference_vector,

  recalculated_original,

  method = "spearman"
)

pearson_verification <- cor(
  reference_vector,

  recalculated_original,

  method = "pearson"
)

verification_passed <- (
  maximum_difference <= tolerance &&

    is.finite(spearman_verification) &&

    is.finite(pearson_verification) &&

    abs(
      spearman_verification - 1
    ) <= tolerance &&

    abs(
      pearson_verification - 1
    ) <= tolerance
)

verification <- data.frame(
  Method = method,

  Module = module_name,

  Cells = expected_cells,

  Maximum_absolute_difference =
    maximum_difference,

  Spearman =
    spearman_verification,

  Pearson =
    pearson_verification,

  Tolerance =
    tolerance,

  Reproducibility = ifelse(
    verification_passed,

    "PASS",

    "FAIL"
  )
)

write.csv(
  verification,

  file.path(
    output_dir,

    paste0(
      prefix,

      "_verification.csv"
    )
  ),

  row.names = FALSE
)

cat("\n===== ORIGINAL SCORE VERIFICATION =====\n")

print(
  verification,

  row.names = FALSE
)

if (!verification_passed) {

  stop(
    paste(
      "Original UCell score verification failed.",
      "Do not interpret the LOGO results."
    )
  )
}

cat("\nOriginal score verification: PASS\n")

# ============================================================
# 11. Standardize and save scoring results
# ============================================================

score_data <- data.frame(
  cell_id = cell_ids,

  score_matrix,

  check.names = FALSE,

  stringsAsFactors = FALSE
)

names(score_data) <- c(
  "cell_id",

  paste0(
    method,

    "__",

    names(selected_modules)
  )
)

stopifnot(
  nrow(score_data) ==
    expected_cells,

  ncol(score_data) == 8,

  !anyDuplicated(
    score_data$cell_id
  ),

  identical(
    score_data$cell_id,

    cell_ids
  )
)

saveRDS(
  score_data,

  file.path(
    output_dir,

    paste0(
      prefix,

      "_scores.rds"
    )
  )
)

write.csv(
  score_data,

  file.path(
    output_dir,

    paste0(
      prefix,

      "_scores.csv"
    )
  ),

  row.names = FALSE
)

cat("\nRelevant UCell score vectors saved: 7\n")

cat(
  "New LOGO scores:",

  expected_cells *
    length(logo_modules),

  "\n"
)

rm(score_matrix)

gc()

# ============================================================
# 12. Compare original and LOGO scores
# ============================================================

original_vector <- score_data[[original_column]]

comparison_list <- lapply(
  original_genes,

  function(removed_gene) {

    logo_module_name <- paste0(
      module_name,

      "__LOGO__",

      removed_gene
    )

    logo_column <- paste0(
      method,

      "__",

      logo_module_name
    )

    modified_vector <- score_data[[logo_column]]

    stopifnot(
      length(modified_vector) ==
        expected_cells,

      all(is.finite(modified_vector))
    )

    differences <- modified_vector -
      original_vector

    spearman_value <- cor(
      original_vector,

      modified_vector,

      method = "spearman"
    )

    pearson_value <- cor(
      original_vector,

      modified_vector,

      method = "pearson"
    )

    data.frame(
      Method = method,

      Module = module_name,

      LOGO_module =
        logo_module_name,

      Removed_gene =
        removed_gene,

      Original_module_size =
        length(original_genes),

      LOGO_module_size =
        length(
          logo_modules[[logo_module_name]]
        ),

      Spearman =
        spearman_value,

      Pearson =
        pearson_value,

      Ranking_disruption =
        1 - spearman_value,

      Mean_signed_change =
        mean(differences),

      Mean_absolute_change =
        mean(abs(differences)),

      RMSE =
        sqrt(
          mean(differences^2)
        )
    )
  }
)

comparison <- do.call(
  rbind,

  comparison_list
)

comparison <- comparison[
  order(comparison$Spearman),

  ,

  drop = FALSE
]

rownames(comparison) <- NULL

metric_columns <- c(
  "Spearman",

  "Pearson",

  "Ranking_disruption",

  "Mean_signed_change",

  "Mean_absolute_change",

  "RMSE"
)

# ============================================================
# 13. Validate comparison metrics
# ============================================================

stopifnot(
  nrow(comparison) == 6,

  !anyDuplicated(
    comparison$Removed_gene
  ),

  setequal(
    comparison$Removed_gene,

    expected_genes
  ),

  all(
    comparison$Original_module_size == 6
  ),

  all(
    comparison$LOGO_module_size == 5
  ),

  all(
    is.finite(
      as.matrix(
        comparison[, metric_columns]
      )
    )
  ),

  all(
    abs(comparison$Spearman) <=
      1 + tolerance
  ),

  all(
    abs(comparison$Pearson) <=
      1 + tolerance
  ),

  all(
    comparison$Mean_absolute_change >= 0
  ),

  all(
    comparison$RMSE >= 0
  ),

  all(
    abs(comparison$Mean_signed_change) <=
      comparison$Mean_absolute_change +
      tolerance
  ),

  all(
    comparison$Mean_absolute_change <=
      comparison$RMSE +
      tolerance
  ),

  max(
    abs(
      comparison$Ranking_disruption -
        (1 - comparison$Spearman)
    )
  ) <= tolerance
)

write.csv(
  comparison,

  file.path(
    output_dir,

    paste0(
      prefix,

      "_comparison.csv"
    )
  ),

  row.names = FALSE
)

cat("\n===== LOGO COMPARISON =====\n")

print(
  comparison[, c(
    "Removed_gene",

    "Spearman",

    "Pearson",

    "Ranking_disruption",

    "Mean_signed_change",

    "Mean_absolute_change",

    "RMSE"
  )],

  row.names = FALSE
)

cat("\nLOGO comparison validation: PASS\n")

# ============================================================
# 14. Visualization settings
# ============================================================

plot_data <- comparison

plot_data$Removed_gene <- factor(
  plot_data$Removed_gene,

  levels = rev(
    comparison$Removed_gene
  )
)

subtitle_text <- paste(
  "UCell | Memory B cell module |",

  "6 individual gene removals |",

  "50,063 cells"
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

    panel.grid.minor =
      element_blank(),

    plot.caption = element_text(
      size = 10
    ),

    plot.margin = margin(
      15,

      25,

      15,

      15
    )
  )

saved_files <- character()

# ============================================================
# 15. Save PNG and PDF figures
# ============================================================

save_figure <- function(
    plot,

    suffix,

    width = 10,

    height = 6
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
# 16. Correlation lollipop plotting function
# ============================================================

make_correlation_plot <- function(
    metric,

    plot_title,

    x_title,

    point_colour
) {

  d <- plot_data

  d$Value <- d[[metric]]

  lower <- max(
    -1,

    floor(
      (
        min(d$Value) - 0.02
      ) * 20
    ) / 20
  )

  lower <- min(
    lower,

    0.95
  )

  d$Axis_start <- lower

  ggplot(d) +

    geom_segment(
      aes(
        x = Axis_start,

        xend = Value,

        y = Removed_gene,

        yend = Removed_gene
      ),

      colour = "grey75",

      linewidth = 1.2
    ) +

    geom_point(
      aes(
        x = Value,

        y = Removed_gene
      ),

      colour = point_colour,

      size = 4
    ) +

    geom_text(
      aes(
        x = Value,

        y = Removed_gene,

        label = sprintf(
          "%.4f",

          Value
        )
      ),

      hjust = -0.2,

      size = 4
    ) +

    scale_x_continuous(
      breaks = function(limits) {

        pretty(
          c(lower, 1),

          n = 5
        )
      }
    ) +

    coord_cartesian(
      xlim = c(
        lower,

        1.06
      ),

      clip = "off"
    ) +

    labs(
      title = plot_title,

      subtitle = subtitle_text,

      x = x_title,

      y = "Removed gene",

      caption = paste0(
        "Higher correlation indicates greater stability. ",

        "Zoomed x-axis starts at ",

        sprintf("%.2f", lower),

        "; 1.0 is the maximum possible correlation."
      )
    ) +

    thesis_theme
}

# ============================================================
# 17. Figure 1: Spearman correlation
# ============================================================

p1 <- make_correlation_plot(
  metric = "Spearman",

  plot_title =
    "Cell ranking stability after gene removal",

  x_title =
    "Spearman correlation",

  point_colour =
    "#326B9D"
)

save_figure(
  p1,

  "Spearman"
)

# ============================================================
# 18. Figure 2: Pearson correlation
# ============================================================

p2 <- make_correlation_plot(
  metric = "Pearson",

  plot_title =
    "Linear score stability after gene removal",

  x_title =
    "Pearson correlation",

  point_colour =
    "#26835B"
)

save_figure(
  p2,

  "Pearson"
)

# ============================================================
# 19. General impact bar plotting function
# ============================================================

make_impact_plot <- function(
    metric,

    plot_title,

    x_title,

    fill_colour,

    caption_text
) {

  d <- plot_data

  d$Value <- d[[metric]]

  ggplot(
    d,

    aes(
      x = Value,

      y = reorder(
        Removed_gene,

        Value
      )
    )
  ) +

    geom_col(
      fill = fill_colour,

      width = 0.65
    ) +

    geom_text(
      aes(
        label = sprintf(
          "%.4f",

          Value
        )
      ),

      hjust = -0.15,

      size = 4
    ) +

    scale_x_continuous(
      expand = expansion(
        mult = c(
          0,

          0.25
        )
      )
    ) +

    labs(
      title = plot_title,

      subtitle = subtitle_text,

      x = x_title,

      y = "Removed gene",

      caption = caption_text
    ) +

    thesis_theme
}

# ============================================================
# 20. Figure 3: Ranking disruption
# ============================================================

p3 <- make_impact_plot(
  metric = "Ranking_disruption",

  plot_title =
    "Individual gene influence on cell ranking",

  x_title =
    "Ranking disruption (1 - Spearman)",

  fill_colour =
    "#C65D57",

  caption_text = paste(
    "Higher values indicate greater disruption",

    "of the original cell rankings."
  )
)

save_figure(
  p3,

  "ranking_disruption"
)

# ============================================================
# 21. Figure 4: Mean signed score change
# ============================================================

signed_data <- plot_data

signed_data$Direction <- ifelse(
  signed_data$Mean_signed_change >
    tolerance,

  "Increase",

  ifelse(
    signed_data$Mean_signed_change <
      -tolerance,

    "Decrease",

    "Unchanged"
  )
)

signed_data$Label_position <- ifelse(
  signed_data$Mean_signed_change >= 0,

  -0.15,

  1.15
)

p4 <- ggplot(
  signed_data,

  aes(
    x = Mean_signed_change,

    y = reorder(
      Removed_gene,

      Mean_signed_change
    ),

    fill = Direction
  )
) +

  geom_col(
    width = 0.65
  ) +

  geom_vline(
    xintercept = 0,

    colour = "grey40"
  ) +

  geom_text(
    aes(
      label = sprintf(
        "%+.4f",

        Mean_signed_change
      ),

      hjust = Label_position
    ),

    size = 4
  ) +

  scale_fill_manual(
    values = c(
      Increase = "#326B9D",

      Decrease = "#C65D57",

      Unchanged = "#999999"
    )
  ) +

  scale_x_continuous(
    expand = expansion(
      mult = c(
        0.25,

        0.25
      )
    )
  ) +

  labs(
    title = "Direction of module score change",

    subtitle = subtitle_text,

    x = "Mean signed change",

    y = "Removed gene",

    caption = paste(
      "Modified score minus original score.",

      "Positive values indicate an average increase."
    )
  ) +

  thesis_theme

save_figure(
  p4,

  "signed_change"
)

# ============================================================
# 22. Figure 5: Mean absolute score change
# ============================================================

p5 <- make_impact_plot(
  metric = "Mean_absolute_change",

  plot_title =
    "Magnitude of module score change",

  x_title =
    "Mean absolute change",

  fill_colour =
    "#7666A8",

  caption_text = paste(
    "Higher values indicate larger absolute",

    "changes in UCell scores."
  )
)

save_figure(
  p5,

  "absolute_change"
)

# ============================================================
# 23. Figure 6: RMSE
# ============================================================

p6 <- make_impact_plot(
  metric = "RMSE",

  plot_title =
    "Root mean squared score difference",

  x_title =
    "RMSE",

  fill_colour =
    "#B5813B",

  caption_text = paste(
    "Higher RMSE indicates larger score deviations.",

    "RMSE is expressed on the UCell score scale."
  )
)

save_figure(
  p6,

  "RMSE"
)

# ============================================================
# 24. Figure 7: Summary heatmap
#
# Colours:
# Independent min-max scaling within each impact metric.
#
# Numerical labels:
# Original metric values.
#
# Correlation impact = 1 - correlation.
# Signed change impact = absolute signed change.
# Other metrics = raw nonnegative impact values.
# ============================================================

metric_labels <- c(
  Spearman = "Spearman",

  Pearson = "Pearson",

  Ranking_disruption =
    "Ranking disruption",

  Mean_signed_change =
    "Signed change",

  Mean_absolute_change =
    "Absolute change",

  RMSE = "RMSE"
)

heatmap_list <- lapply(
  metric_columns,

  function(metric) {

    raw_values <- comparison[[metric]]

    impact_values <- if (
      metric %in%
        c("Spearman", "Pearson")
    ) {

      1 - raw_values

    } else if (
      metric == "Mean_signed_change"
    ) {

      abs(raw_values)

    } else {

      raw_values
    }

    impact_range <- range(
      impact_values
    )

    range_difference <- diff(
      impact_range
    )

    scaled_values <- if (
      range_difference > 0
    ) {

      (
        impact_values -
          impact_range[1]
      ) / range_difference

    } else {

      rep(
        0,

        length(impact_values)
      )
    }

    data.frame(
      Removed_gene =
        comparison$Removed_gene,

      Metric =
        metric_labels[[metric]],

      Raw_value =
        raw_values,

      Scaled_impact =
        scaled_values
    )
  }
)

heatmap_data <- do.call(
  rbind,

  heatmap_list
)

stopifnot(
  nrow(heatmap_data) == 36,

  all(
    is.finite(
      heatmap_data$Scaled_impact
    )
  )
)

heatmap_data$Metric <- factor(
  heatmap_data$Metric,

  levels = unname(
    metric_labels
  )
)

heatmap_data$Removed_gene <- factor(
  heatmap_data$Removed_gene,

  levels = rev(
    comparison$Removed_gene
  )
)

p7 <- ggplot(
  heatmap_data,

  aes(
    x = Metric,

    y = Removed_gene,

    fill = Scaled_impact
  )
) +

  geom_tile(
    colour = "white",

    linewidth = 0.8
  ) +

  geom_text(
    aes(
      label = sprintf(
        "%.4f",

        Raw_value
      ),

      colour =
        Scaled_impact > 0.6
    ),

    size = 4
  ) +

  scale_colour_manual(
    values = c(
      "TRUE" = "white",

      "FALSE" = "black"
    ),

    guide = "none"
  ) +

  scale_fill_gradient(
    low = "#FFF5F0",

    high = "#A50F15",

    limits = c(0, 1),

    name = "Relative\nimpact"
  ) +

  labs(
    title = "UCell LOGO gene influence summary",

    subtitle = subtitle_text,

    x = "Comparison metric",

    y = "Removed gene",

    caption = paste(
      "Tile labels show raw metric values.",

      "Colours represent impact scaled independently",

      "within each metric."
    )
  ) +

  thesis_theme +

  theme(
    panel.grid = element_blank(),

    axis.text.x = element_text(
      angle = 35,

      hjust = 1
    )
  )

save_figure(
  p7,

  "summary_heatmap",

  width = 12,

  height = 7
)

# ============================================================
# 25. Verify generated figures
# ============================================================

stopifnot(
  length(saved_files) == 14,

  sum(
    grepl(
      "\\.png$",

      saved_files
    )
  ) == 7,

  sum(
    grepl(
      "\\.pdf$",

      saved_files
    )
  ) == 7,

  all(
    file.exists(saved_files)
  ),

  all(
    file.info(saved_files)$size > 0
  )
)

cat("\nFigure verification: PASS\n")

# ============================================================
# 26. Save methodological notes
# ============================================================

notes <- c(

  "Branch B: Biological robustness.",

  "Dataset: WuImmune.",

  "Method: UCell.",

  paste(
    "UCell version:",

    package_version
  ),

  paste(
    "Selected module:",

    module_name
  ),

  paste(
    "Original genes:",

    paste(
      original_genes,

      collapse = ", "
    )
  ),

  "Original module size: 6.",

  "LOGO module size: 5.",

  "Six individual gene removal experiments.",

  "50,063 cells and 29,733 expression genes.",

  paste(
    "Normalized RNA expression from",

    "assay RNA, layer data."
  ),

  "UCell::AddModuleScore_UCell used.",

  "Assay: RNA.",

  "Slot: data.",

  "Chunk size: 500.",

  "CPU cores: 1.",

  "Random seed: 123.",

  "Default UCell ranking parameters retained.",

  paste(
    "UCell uses within-cell gene rankings",

    "and a Mann-Whitney U-based score."
  ),

  paste(
    "Only the selected original module",

    "and six LOGO variants are scored."
  ),

  paste(
    "Original module scores verified against",

    "previously saved UCell reference scores."
  ),

  paste(
    "Original score reproducibility tolerance:",

    tolerance
  ),

  "Original score verification: PASS.",

  paste(
    "Gene removal changes signature size",

    "and the composition of the ranked gene set."
  ),

  paste(
    "Observed score changes reflect",

    "the complete UCell scoring procedure",

    "after individual gene removal."
  ),

  "Primary robustness metric: Spearman correlation.",

  "Ranking disruption = 1 - Spearman.",

  "Pearson measures linear score similarity.",

  "Signed change = modified score minus original score.",

  "Absolute change and RMSE measure score deviation.",

  paste(
    "Raw score magnitudes should not be directly",

    "compared across scoring methods."
  ),

  paste(
    "Summary heatmap colours use independent",

    "min-max scaling within each impact metric."
  ),

  "Raw numerical metrics remain unchanged.",

  paste(
    "Ranking robustness alone does not establish",

    "biological discrimination or functional importance."
  ),

  paste(
    "Biological specificity will be evaluated",

    "in script 34d_11."
  ),

  "Original score files remain unchanged.",

  "Previous Cytotoxic and Plasma results remain unchanged.",

  "Other Memory B cell scoring results remain unchanged."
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
# 27. Save runtime information
# ============================================================

total_seconds <- as.numeric(
  difftime(
    Sys.time(),

    start_time,

    units = "secs"
  )
)

runtime_table <- data.frame(

  Method = method,

  Module = module_name,

  UCell_version =
    package_version,

  Cells = expected_cells,

  Expression_genes =
    expected_expression_genes,

  Original_modules_available =
    length(modules),

  Original_module_size =
    length(original_genes),

  LOGO_module_size =
    length(original_genes) - 1,

  LOGO_variants =
    length(logo_modules),

  Total_scoring_signatures =
    length(selected_modules),

  New_LOGO_scores =
    expected_cells *
    length(logo_modules),

  Chunk_size =
    chunk_size,

  CPU_cores =
    number_of_cores,

  Seed = seed,

  Original_score_verification =
    "PASS",

  Scoring_runtime_seconds =
    scoring_seconds,

  Total_runtime_seconds =
    total_seconds
)

write.csv(
  runtime_table,

  file.path(
    output_dir,

    paste0(
      prefix,

      "_runtime.csv"
    )
  ),

  row.names = FALSE
)

# ============================================================
# 28. Verify numerical output files
# ============================================================

required_outputs <- file.path(
  output_dir,

  paste0(
    prefix,

    c(
      "_scores.rds",

      "_scores.csv",

      "_comparison.csv",

      "_verification.csv",

      "_runtime.csv",

      "_methodological_notes.txt"
    )
  )
)

stopifnot(
  all(
    file.exists(required_outputs)
  ),

  all(
    file.info(required_outputs)$size > 0
  )
)

cat("\nOutput file verification: PASS\n")

# ============================================================
# 29. Final summary
# ============================================================

most_influential_genes <- comparison$Removed_gene[
  comparison$Spearman ==
    min(comparison$Spearman)
]

least_influential_genes <- comparison$Removed_gene[
  comparison$Spearman ==
    max(comparison$Spearman)
]

cat("\n===== FINAL SUMMARY =====\n")

cat("Method:", method, "\n")

cat("Module:", module_name, "\n")

cat("Cells:", expected_cells, "\n")

cat("Original score verification: PASS\n")

cat(
  "Maximum absolute original score difference:",

  maximum_difference,

  "\n"
)

cat(
  "Original module genes:",

  length(original_genes),

  "\n"
)

cat(
  "LOGO variants:",

  length(logo_modules),

  "\n"
)

cat(
  "Total score vectors:",

  length(selected_modules),

  "\n"
)

cat(
  "New LOGO scores:",

  expected_cells *
    length(logo_modules),

  "\n"
)

cat(
  "Most influential gene(s) by Spearman:",

  paste(
    most_influential_genes,

    collapse = "; "
  ),

  "\n"
)

cat(
  "Least influential gene(s) by Spearman:",

  paste(
    least_influential_genes,

    collapse = "; "
  ),

  "\n"
)

cat("Figures generated: 7\n")

cat("PNG files: 7\n")

cat("PDF files: 7\n")

cat("Figure verification: PASS\n")

cat("Output file verification: PASS\n")

cat(
  "Scoring runtime:",

  scoring_seconds,

  "seconds\n"
)

cat(
  "Total runtime:",

  total_seconds,

  "seconds\n"
)

cat("Original score files unchanged.\n")

cat("Previous module results unchanged.\n")

cat("Other Memory B cell scoring results unchanged.\n")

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
  "\nScript 34d_03 completed successfully.\n"
)