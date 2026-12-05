
# ============================================================
# Script 32b: Visualize WuImmune biological analysis
# ============================================================
#
# Input: Results from Script 32
#
# Objectives:
# 1. Visualize biological category distribution.
# 2. Compare biological categories and method agreement.
# 3. Visualize agreement across annotation levels.
# 4. Compare module sizes across biological categories.
# 5. Compare module sizes across agreement categories.
# 6. Visualize pairwise module gene overlap.
# 7. Identify the strongest overlapping module pairs.
#
# All biological classifications remain provisional.
# No original module scores or gene lists are modified.
# ============================================================

options(stringsAsFactors = FALSE)

start_time <- Sys.time()

library(ggplot2)

# ============================================================
# 1. Input and output directories
# ============================================================

input_dir <- "results/biological_classification"

output_dir <- "figures/biological_classification"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

review_path <- file.path(
  input_dir,
  "WuImmune_62_module_biological_review.csv"
)

overlap_path <- file.path(
  input_dir,
  "WuImmune_module_gene_overlap_pairs.csv"
)

required_files <- c(
  review_path,
  overlap_path
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0) {
  stop(
    "Missing input files: ",
    paste(missing_files, collapse = ", ")
  )
}

# ============================================================
# 2. Load biological analysis results
# ============================================================

cat("\nLoading Script 32 results...\n")

review <- read.csv(
  review_path,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

overlap <- read.csv(
  overlap_path,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_review_columns <- c(
  "Module",
  "Module_size",
  "Proposed_primary_category",
  "Major_methods_agreeing",
  "Minor_methods_agreeing",
  "Subset_methods_agreeing",
  "Major_agreement_category",
  "Minor_agreement_category",
  "Subset_agreement_category"
)

required_overlap_columns <- c(
  "Module_1",
  "Module_2",
  "Shared_genes_n",
  "Jaccard"
)

stopifnot(
  all(required_review_columns %in% names(review)),
  all(required_overlap_columns %in% names(overlap)),
  nrow(review) == 62L,
  !anyDuplicated(review$Module),
  all(is.finite(review$Module_size)),
  all(review$Module_size > 0),
  all(is.finite(overlap$Jaccard)),
  all(overlap$Jaccard >= 0),
  all(overlap$Jaccard <= 1),
  all(overlap$Module_1 %in% review$Module),
  all(overlap$Module_2 %in% review$Module)
)

cat("Modules loaded:", nrow(review), "\n")
cat("Overlapping pairs loaded:", nrow(overlap), "\n")

# ============================================================
# 3. Define categories and consistent colors
# ============================================================

bio_levels <- c(
  "Cell identity/subtype",
  "Functional cell state",
  "Shared biological program"
)

agreement_levels <- c(
  "High",
  "Intermediate",
  "Lower"
)

bio_colors <- c(
  "Cell identity/subtype" = "#5485B7",
  "Functional cell state" = "#41977C",
  "Shared biological program" = "#C49A49"
)

agreement_colors <- c(
  "High" = "#31805A",
  "Intermediate" = "#D4A13D",
  "Lower" = "#BA6060"
)

stopifnot(
  all(review$Proposed_primary_category %in% bio_levels),
  all(review$Minor_agreement_category %in% agreement_levels)
)

review$Proposed_primary_category <- factor(
  review$Proposed_primary_category,
  levels = bio_levels
)

review$Minor_agreement_category <- factor(
  review$Minor_agreement_category,
  levels = agreement_levels
)

# Make module names easier to read in figures

clean_name <- function(x) {

  x <- sub("_module$", "", x)

  gsub("_", " ", x)
}

review$Module_label <- clean_name(review$Module)

# ============================================================
# 4. Define common plotting theme
# ============================================================

common_theme <- theme_minimal(
  base_size = 13
) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 17
    ),
    plot.subtitle = element_text(
      size = 11,
      color = "grey35"
    ),
    plot.caption = element_text(
      size = 9,
      color = "grey35",
      hjust = 0
    ),
    axis.title = element_text(
      face = "bold"
    ),
    panel.grid.minor = element_blank(),
    legend.title = element_text(
      face = "bold"
    ),
    legend.position = "bottom",
    plot.margin = margin(
      15, 20, 15, 20
    )
  )

# ============================================================
# 5. Helper function to save PNG and PDF
# ============================================================

save_plot <- function(plot, filename, width, height) {

  ggsave(
    filename = file.path(
      output_dir,
      paste0(filename, ".png")
    ),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = 300,
    bg = "white"
  )

  ggsave(
    filename = file.path(
      output_dir,
      paste0(filename, ".pdf")
    ),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    bg = "white"
  )

  cat("Saved:", filename, "(PNG and PDF)\n")
}

# ============================================================
# FIGURE 1: Biological category distribution
# ============================================================

cat("\nCreating Figure 1...\n")

bio_summary <- as.data.frame(
  table(review$Proposed_primary_category)
)

names(bio_summary) <- c(
  "Biological_category",
  "Number_of_modules"
)

bio_summary$Percentage <-
  100 * bio_summary$Number_of_modules /
  sum(bio_summary$Number_of_modules)

bio_summary$Label <- sprintf(
  "%d (%.1f%%)",
  bio_summary$Number_of_modules,
  bio_summary$Percentage
)

p1 <- ggplot(
  bio_summary,
  aes(
    x = Biological_category,
    y = Number_of_modules,
    fill = Biological_category
  )
) +
  geom_col(
    width = 0.65
  ) +
  geom_text(
    aes(label = Label),
    vjust = -0.5,
    size = 4.5,
    fontface = "bold"
  ) +
  scale_fill_manual(
    values = bio_colors
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.18)
    )
  ) +
  labs(
    title = "Biological classification of immune gene modules",
    subtitle = "Provisional classification of 62 WuImmune modules",
    x = NULL,
    y = "Number of modules",
    caption = paste(
      "Categories represent proposed primary biological functions.",
      "Final classification requires biological and literature review."
    )
  ) +
  common_theme +
  theme(
    legend.position = "none",
    panel.grid.major.x = element_blank()
  )

save_plot(
  p1,
  "WuImmune_biological_category_distribution",
  width = 10,
  height = 6
)

# ============================================================
# FIGURE 2: Biological category versus agreement
# ============================================================
#
# Percentages are calculated within each biological category.
# This accounts for unequal numbers of modules per category.
# ============================================================

cat("\nCreating Figure 2...\n")

bio_agreement <- as.data.frame(
  table(
    Biological_category =
      review$Proposed_primary_category,

    Agreement_category =
      review$Minor_agreement_category
  )
)

names(bio_agreement)[3] <- "Number_of_modules"

bio_agreement$Category_total <- ave(
  bio_agreement$Number_of_modules,
  bio_agreement$Biological_category,
  FUN = sum
)

bio_agreement$Percentage <-
  100 * bio_agreement$Number_of_modules /
  bio_agreement$Category_total

bio_agreement$Label <- ifelse(
  bio_agreement$Number_of_modules > 0,
  sprintf(
    "%.1f%%\n(n=%d)",
    bio_agreement$Percentage,
    bio_agreement$Number_of_modules
  ),
  ""
)

p2 <- ggplot(
  bio_agreement,
  aes(
    x = Biological_category,
    y = Percentage,
    fill = Agreement_category
  )
) +
  geom_col(
    width = 0.7,
    position = position_stack(
      reverse = TRUE
    )
  ) +
  geom_text(
    aes(label = Label),
    position = position_stack(
      vjust = 0.5,
      reverse = TRUE
    ),
    color = "white",
    fontface = "bold",
    size = 4
  ) +
  scale_fill_manual(
    values = agreement_colors,
    drop = FALSE
  ) +
  scale_y_continuous(
    breaks = seq(0, 100, 20),
    labels = function(x) paste0(x, "%"),
    expand = expansion(
      mult = c(0, 0.02)
    )
  ) +
  labs(
    title = "Method agreement by biological category",
    subtitle = "Minor cell-type annotations | 62 modules | 9 methods",
    x = NULL,
    y = "Percentage within biological category",
    fill = "Agreement",
    caption = paste(
      "High: 9/9 methods; Intermediate: 7-8/9;",
      "Lower: 6/9 or fewer.\n",
      "Biological classifications are provisional."
    )
  ) +
  common_theme +
  theme(
    panel.grid.major.x = element_blank()
  )

save_plot(
  p2,
  "WuImmune_biological_category_vs_agreement",
  width = 11,
  height = 7
)

# ============================================================
# FIGURE 3: Agreement across annotation levels
# ============================================================
#
# Rows: Gene modules grouped by biological category.
# Columns: Major, Minor and Subset annotation levels.
# Tiles: Agreement categories.
# Labels: Number of agreeing methods out of nine.
# ============================================================

cat("\nCreating Figure 3...\n")

annotation_levels <- c(
  "Major",
  "Minor",
  "Subset"
)

agreement_long <- do.call(
  rbind,
  lapply(annotation_levels, function(level) {

    data.frame(

      Module = review$Module,

      Module_label = review$Module_label,

      Biological_category =
        review$Proposed_primary_category,

      Annotation_level = level,

      Methods_agreeing =
        review[[
          paste0(level, "_methods_agreeing")
        ]],

      Agreement_category =
        review[[
          paste0(level, "_agreement_category")
        ]],

      stringsAsFactors = FALSE
    )
  })
)

stopifnot(
  nrow(agreement_long) == 186L,
  all(is.finite(agreement_long$Methods_agreeing)),
  all(agreement_long$Methods_agreeing >= 0),
  all(agreement_long$Methods_agreeing <= 9),
  all(
    agreement_long$Agreement_category %in%
      agreement_levels
  )
)

agreement_long$Annotation_level <- factor(
  agreement_long$Annotation_level,
  levels = annotation_levels
)

agreement_long$Biological_category <- factor(
  agreement_long$Biological_category,
  levels = bio_levels
)

agreement_long$Agreement_category <- factor(
  agreement_long$Agreement_category,
  levels = agreement_levels
)

# Sort modules within biological categories
# using minor-level agreement.

ordered_review <- review[
  order(
    review$Proposed_primary_category,
    -review$Minor_methods_agreeing,
    review$Module_label
  ),
]

agreement_long$Module_label <- factor(
  agreement_long$Module_label,
  levels = rev(ordered_review$Module_label)
)

agreement_long$Vote_label <- paste0(
  agreement_long$Methods_agreeing,
  "/9"
)

p3 <- ggplot(
  agreement_long,
  aes(
    x = Annotation_level,
    y = Module_label,
    fill = Agreement_category
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.6
  ) +
  geom_text(
    aes(label = Vote_label),
    color = "white",
    fontface = "bold",
    size = 3.4
  ) +
  facet_grid(
    Biological_category ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  scale_fill_manual(
    values = agreement_colors,
    drop = FALSE
  ) +
  scale_x_discrete(
    position = "top"
  ) +
  labs(
    title = "Biological module agreement across annotation levels",
    subtitle = "62 modules grouped by proposed biological function",
    x = NULL,
    y = NULL,
    fill = "Agreement",
    caption = paste(
      "Each tile shows the number of methods agreeing",
      "on the highest-scoring cell population."
    )
  ) +
  common_theme +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_text(
      size = 9
    ),
    axis.text.x = element_text(
      face = "bold",
      size = 12
    ),
    strip.placement = "outside",
    strip.text.y.left = element_text(
      angle = 90,
      face = "bold",
      size = 11
    ),
    strip.background = element_rect(
      fill = "grey92",
      color = NA
    ),
    panel.spacing.y = grid::unit(
      0.6, "lines"
    )
  )

save_plot(
  p3,
  "WuImmune_biological_annotation_agreement_heatmap",
  width = 11,
  height = 19
)

# ============================================================
# FIGURE 4: Module size by biological category
# ============================================================
#
# Each point represents one gene module.
# Boxplots summarize the module size distribution.
# ============================================================

cat("\nCreating Figure 4...\n")

p4 <- ggplot(
  review,
  aes(
    x = Proposed_primary_category,
    y = Module_size,
    fill = Proposed_primary_category
  )
) +
  geom_boxplot(
    width = 0.5,
    alpha = 0.55,
    outlier.shape = NA
  ) +
  geom_point(
    aes(color = Proposed_primary_category),
    position = position_jitter(
      width = 0.13,
      height = 0,
      seed = 123
    ),
    size = 2.7,
    alpha = 0.8
  ) +
  scale_fill_manual(
    values = bio_colors
  ) +
  scale_color_manual(
    values = bio_colors
  ) +
  scale_y_continuous(
    breaks = seq(
      0,
      ceiling(max(review$Module_size) / 5) * 5,
      5
    )
  ) +
  labs(
    title = "Module size by biological category",
    subtitle = "Gene composition of 62 immune modules",
    x = NULL,
    y = "Number of genes per module",
    caption = paste(
      "Each point represents one module.",
      "Categories are provisional."
    )
  ) +
  common_theme +
  theme(
    legend.position = "none",
    panel.grid.major.x = element_blank()
  )

save_plot(
  p4,
  "WuImmune_module_size_by_biological_category",
  width = 10,
  height = 6
)

# ============================================================
# FIGURE 5: Module size by agreement category
# ============================================================
#
# Uses minor-level agreement as the primary comparison.
# This is descriptive; no significance test is performed.
# ============================================================

cat("\nCreating Figure 5...\n")

p5 <- ggplot(
  review,
  aes(
    x = Minor_agreement_category,
    y = Module_size,
    fill = Minor_agreement_category
  )
) +
  geom_boxplot(
    width = 0.5,
    alpha = 0.55,
    outlier.shape = NA
  ) +
  geom_point(
    aes(color = Minor_agreement_category),
    position = position_jitter(
      width = 0.13,
      height = 0,
      seed = 123
    ),
    size = 2.7,
    alpha = 0.8
  ) +
  scale_fill_manual(
    values = agreement_colors
  ) +
  scale_color_manual(
    values = agreement_colors
  ) +
  scale_x_discrete(
    labels = c(
      "High" = "High\n(9/9)",
      "Intermediate" = "Intermediate\n(7-8/9)",
      "Lower" = "Lower\n(0-6/9)"
    )
  ) +
  scale_y_continuous(
    breaks = seq(
      0,
      ceiling(max(review$Module_size) / 5) * 5,
      5
    )
  ) +
  labs(
    title = "Module size versus method agreement",
    subtitle = "Minor cell-type annotation level",
    x = "Agreement category",
    y = "Number of genes per module",
    caption = paste(
      "Each point represents one module.",
      "Descriptive comparison without significance testing."
    )
  ) +
  common_theme +
  theme(
    legend.position = "none",
    panel.grid.major.x = element_blank()
  )

save_plot(
  p5,
  "WuImmune_module_size_by_agreement_category",
  width = 9,
  height = 6
)

# ============================================================
# FIGURE 6: Full module gene overlap heatmap
# ============================================================
#
# Jaccard similarity:
# Shared genes / Total unique genes in both modules
#
# 0 = No overlap
# 1 = Identical gene sets
#
# Module pairs absent from the overlap table have zero overlap.
# ============================================================

cat("\nCreating Figure 6...\n")

module_names <- review$Module

n_modules <- length(module_names)

jaccard_matrix <- matrix(
  0,
  nrow = n_modules,
  ncol = n_modules,
  dimnames = list(
    module_names,
    module_names
  )
)

# Each module has complete overlap with itself.

diag(jaccard_matrix) <- 1

# Populate both sides of the symmetric matrix.

for (i in seq_len(nrow(overlap))) {

  m1 <- overlap$Module_1[i]

  m2 <- overlap$Module_2[i]

  value <- overlap$Jaccard[i]

  jaccard_matrix[m1, m2] <- value

  jaccard_matrix[m2, m1] <- value
}

stopifnot(
  all(dim(jaccard_matrix) == c(62L, 62L)),
  isSymmetric(jaccard_matrix),
  all(diag(jaccard_matrix) == 1),
  all(jaccard_matrix >= 0),
  all(jaccard_matrix <= 1)
)

# Hierarchical clustering based on Jaccard distance.

jaccard_distance <- as.dist(
  1 - jaccard_matrix
)

module_clustering <- hclust(
  jaccard_distance,
  method = "average"
)

clustered_modules <- module_names[
  module_clustering$order
]

# Convert matrix into long format for ggplot2.

heatmap_data <- as.data.frame(
  as.table(jaccard_matrix),
  stringsAsFactors = FALSE
)

names(heatmap_data) <- c(
  "Module_1",
  "Module_2",
  "Jaccard"
)

heatmap_data$Module_1 <- factor(
  heatmap_data$Module_1,
  levels = clustered_modules
)

heatmap_data$Module_2 <- factor(
  heatmap_data$Module_2,
  levels = rev(clustered_modules)
)

# Biological category annotations on the module axis.

category_lookup <- setNames(
  as.character(review$Proposed_primary_category),
  review$Module
)

category_short <- c(
  "Cell identity/subtype" = "I",
  "Functional cell state" = "F",
  "Shared biological program" = "S"
)

annotated_labels <- setNames(
  paste0(
    clean_name(module_names),
    " [",
    unname(
      category_short[
        category_lookup[module_names]
      ]
    ),
    "]"
  ),
  module_names
)

p6 <- ggplot(
  heatmap_data,
  aes(
    x = Module_1,
    y = Module_2,
    fill = Jaccard
  )
) +
  geom_tile(
    color = "grey90",
    linewidth = 0.12
  ) +
  scale_fill_gradientn(
    colors = c(
      "#FFFFFF",
      "#DCEAF5",
      "#91B9DA",
      "#3979B5",
      "#123B66"
    ),
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  scale_x_discrete(
    labels = annotated_labels
  ) +
  scale_y_discrete(
    labels = annotated_labels
  ) +
  coord_fixed() +
  labs(
    title = "Gene overlap between immune modules",
    subtitle = "62 x 62 Jaccard similarity matrix | Average-linkage clustering",
    x = NULL,
    y = NULL,
    fill = "Jaccard similarity",
    caption = paste(
      "0 = No shared genes; 1 = Identical gene sets.",
      "Diagonal values represent self-overlap.\n",
      "I = Cell identity/subtype;",
      "F = Functional cell state;",
      "S = Shared biological program."
    )
  ) +
  common_theme +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5,
      size = 7.5
    ),
    axis.text.y = element_text(
      size = 7.5
    ),
    legend.position = "right"
  )

save_plot(
  p6,
  "WuImmune_module_gene_overlap_Jaccard_heatmap",
  width = 19,
  height = 19
)

# ============================================================
# FIGURE 7: Strongest overlapping module pairs
# ============================================================
#
# Display the 20 strongest pairs with Jaccard >= 0.25.
# If fewer than 20 qualify, display all qualifying pairs.
# ============================================================

cat("\nCreating Figure 7...\n")

strong_overlap <- overlap[
  overlap$Jaccard >= 0.25,
]

strong_overlap <- strong_overlap[
  order(
    -strong_overlap$Jaccard,
    -strong_overlap$Shared_genes_n,
    strong_overlap$Module_1,
    strong_overlap$Module_2
  ),
]

top_overlap <- head(
  strong_overlap,
  20
)

if (nrow(top_overlap) == 0L) {
  stop("No module pairs meet the overlap threshold.")
}

top_overlap$Pair <- paste(
  clean_name(top_overlap$Module_1),
  clean_name(top_overlap$Module_2),
  sep = " / "
)

top_overlap$Pair <- factor(
  top_overlap$Pair,
  levels = rev(top_overlap$Pair)
)

top_overlap$Label <- sprintf(
  "%.3f (%d genes)",
  top_overlap$Jaccard,
  top_overlap$Shared_genes_n
)

p7 <- ggplot(
  top_overlap,
  aes(
    x = Pair,
    y = Jaccard
  )
) +
  geom_col(
    fill = "#5485B7",
    width = 0.7
  ) +
  geom_text(
    aes(label = Label),
    hjust = -0.08,
    size = 3.5
  ) +
  geom_hline(
    yintercept = 0.25,
    linetype = "dashed",
    color = "grey40"
  ) +
  coord_flip(
    clip = "off"
  ) +
  scale_y_continuous(
    breaks = seq(0, 1, 0.2),
    expand = expansion(
      mult = c(0, 0.25)
    )
  ) +
  labs(
    title = "Strongest overlapping immune gene modules",
    subtitle = paste(
      "Top",
      nrow(top_overlap),
      "module pairs ranked by Jaccard similarity"
    ),
    x = NULL,
    y = "Jaccard similarity",
    caption = paste(
      "Dashed line: exploratory Jaccard threshold of 0.25.",
      "\nGene overlap does not establish functional redundancy."
    )
  ) +
  common_theme +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(
      size = 10
    ),
    plot.margin = margin(
      15, 45, 15, 20
    )
  )

save_plot(
  p7,
  "WuImmune_top_overlapping_module_pairs",
  width = 14,
  height = 10
)

# ============================================================
# 6. Print descriptive results
# ============================================================

cat("\nBIOLOGICAL CATEGORY DISTRIBUTION\n")

print(
  bio_summary,
  row.names = FALSE
)

cat("\nBIOLOGICAL CATEGORY VS MINOR AGREEMENT\n")

print(
  bio_agreement[
    ,
    c(
      "Biological_category",
      "Agreement_category",
      "Number_of_modules",
      "Percentage"
    )
  ],
  row.names = FALSE
)

cat("\nMODULE SIZE BY BIOLOGICAL CATEGORY\n")

print(
  aggregate(
    Module_size ~ Proposed_primary_category,
    data = review,
    FUN = function(x) c(
      n = length(x),
      mean = mean(x),
      median = median(x),
      min = min(x),
      max = max(x)
    )
  )
)

cat("\nMODULE SIZE BY AGREEMENT CATEGORY\n")

print(
  aggregate(
    Module_size ~ Minor_agreement_category,
    data = review,
    FUN = function(x) c(
      n = length(x),
      mean = mean(x),
      median = median(x),
      min = min(x),
      max = max(x)
    )
  )
)

cat("\nTOP OVERLAPPING MODULE PAIRS\n")

print(
  head(
    strong_overlap[
      ,
      c(
        "Module_1",
        "Module_2",
        "Shared_genes_n",
        "Jaccard"
      )
    ],
    10
  ),
  row.names = FALSE
)

# ============================================================
# 7. Verify expected figure files
# ============================================================

expected_figures <- c(
  "WuImmune_biological_category_distribution",
  "WuImmune_biological_category_vs_agreement",
  "WuImmune_biological_annotation_agreement_heatmap",
  "WuImmune_module_size_by_biological_category",
  "WuImmune_module_size_by_agreement_category",
  "WuImmune_module_gene_overlap_Jaccard_heatmap",
  "WuImmune_top_overlapping_module_pairs"
)

expected_files <- c(
  file.path(
    output_dir,
    paste0(expected_figures, ".png")
  ),
  file.path(
    output_dir,
    paste0(expected_figures, ".pdf")
  )
)

stopifnot(
  all(file.exists(expected_files)),
  all(file.info(expected_files)$size > 0)
)

# ============================================================
# 8. Final summary
# ============================================================

runtime <- as.numeric(
  difftime(
    Sys.time(),
    start_time,
    units = "secs"
  )
)

cat("\n")
cat("====================================================\n")
cat("SCRIPT 32b: FINAL VISUALIZATION SUMMARY\n")
cat("====================================================\n")

cat("Total modules:", nrow(review), "\n")

cat(
  "Biological categories:",
  length(bio_levels),
  "\n"
)

cat("Annotation levels: 3\n")

cat("Scoring methods: 9\n")

cat(
  "Possible module pairs:",
  choose(n_modules, 2),
  "\n"
)

cat(
  "Overlapping module pairs:",
  nrow(overlap),
  "\n"
)

cat(
  "High-overlap pairs (Jaccard >= 0.25):",
  nrow(strong_overlap),
  "\n"
)

cat(
  "Heatmap dimensions:",
  nrow(jaccard_matrix),
  "x",
  ncol(jaccard_matrix),
  "\n"
)

cat(
  "Visualizations generated:",
  length(expected_figures),
  "\n"
)

cat(
  "Figure files verified:",
  sum(file.exists(expected_files)),
  "\n"
)

cat("Output directory:", output_dir, "\n")

cat(
  "Runtime:",
  round(runtime, 2),
  "seconds\n"
)

cat("\nBiological classifications remain provisional.\n")

cat("No original module scores were recalculated.\n")

cat("No original data or gene lists were modified.\n")

cat("\nScript 32b completed successfully.\n")
