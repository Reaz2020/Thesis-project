
# ============================================================
# Script 31b: Cell-type agreement heatmaps
#
# Rows: 62 gene modules
# Columns: 9 scoring methods
# Colors: Highest-scoring cell types
#
# Uses existing results from Script 31.
# No module rescoring.
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

start_time <- Sys.time()

# ------------------------------------------------------------
# 1. Input and output directories
# ------------------------------------------------------------

input_dir <- "results/module_agreement"

output_dir <- "figures/module_agreement"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 2. Define methods and annotation levels
# ------------------------------------------------------------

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

annotation_levels <- c(
  "celltype_major",
  "celltype_minor",
  "celltype_subset"
)

level_titles <- c(
  celltype_major = "Major cell types",
  celltype_minor = "Minor cell types",
  celltype_subset = "Detailed cell subsets"
)

# ------------------------------------------------------------
# 3. Load population counts
# ------------------------------------------------------------

population_counts <- read.csv(
  file.path(
    input_dir,
    "WuImmune_agreement_population_counts.csv"
  ),
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------
# 4. Generate heatmaps
# ------------------------------------------------------------

for (level in annotation_levels) {

  cat("\nProcessing:", level, "\n")

  input_file <- file.path(
    input_dir,
    paste0(
      "WuImmune_module_agreement_",
      level,
      ".csv"
    )
  )

  if (!file.exists(input_file)) {
    stop("Missing input file: ", input_file)
  }

  results <- read.csv(
    input_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  stopifnot(
    nrow(results) == 62,
    !anyDuplicated(results$Module),
    all(methods %in% colnames(results)),
    all(results$Methods_agreeing %in% 0:9)
  )

  # Order modules by agreement

  results <- results[
    order(
      -results$Methods_agreeing,
      results$Module
    ),
    ,
    drop = FALSE
  ]

  # Include agreement count in row labels

  results$Module_label <- paste0(
    results$Module,
    " [",
    results$Methods_agreeing,
    "/9]"
  )

  # Convert to long format for ggplot

  plot_data <- do.call(
    rbind,
    lapply(methods, function(method) {

      data.frame(
        Module = results$Module,
        Module_label = results$Module_label,
        Method = method,
        Highest_cell_type = results[[method]],
        Methods_agreeing = results$Methods_agreeing
      )
    })
  )

  stopifnot(nrow(plot_data) == 558)

  # Handle ties explicitly

  plot_data$Highest_cell_type[
    is.na(plot_data$Highest_cell_type) |
    grepl("^TIE:", plot_data$Highest_cell_type)
  ] <- "Tied highest scores"

  # Retrieve all cell types at this annotation level

  cell_types <- sort(unique(
    population_counts$Cell_type[
      population_counts$Annotation_level == level
    ]
  ))

  stopifnot(
    all(
      plot_data$Highest_cell_type %in%
        c(cell_types, "Tied highest scores")
    )
  )

  # Preserve method and module ordering

  plot_data$Method <- factor(
    plot_data$Method,
    levels = methods
  )

  plot_data$Module_label <- factor(
    plot_data$Module_label,
    levels = rev(results$Module_label)
  )

  # Create categorical colors

  cell_colors <- setNames(
    grDevices::hcl.colors(
      length(cell_types),
      palette = "Dynamic"
    ),
    cell_types
  )

  cell_colors <- c(
    cell_colors,
    "Tied highest scores" = "#BDBDBD"
  )

  # ----------------------------------------------------------
  # 5. Create heatmap
  # ----------------------------------------------------------

  p <- ggplot(
    plot_data,
    aes(
      x = Method,
      y = Module_label,
      fill = Highest_cell_type
    )
  ) +

    geom_tile(
      color = "white",
      linewidth = 0.3
    ) +

    scale_fill_manual(
      values = cell_colors,
      name = "Highest-scoring cell type"
    ) +

    scale_x_discrete(
      position = "top"
    ) +

    labs(
      title = paste(
        "WuImmune module agreement:",
        level_titles[[level]]
      ),
      subtitle = paste(
        "62 modules | 9 methods |",
        length(cell_types),
        "cell types"
      ),
      x = NULL,
      y = NULL,
      caption = paste(
        "Each tile represents the cell type with",
        "the highest mean module score.",
        "\nNumbers in brackets indicate",
        "the number of agreeing methods."
      )
    ) +

    theme_minimal(base_size = 12) +

    theme(
      panel.grid = element_blank(),

      axis.text.x = element_text(
        angle = 45,
        hjust = 0,
        vjust = 0.5,
        size = 10
      ),

      axis.text.y = element_text(
        size = 8,
        color = "black"
      ),

      plot.title = element_text(
        face = "bold",
        size = 16
      ),

      plot.subtitle = element_text(
        size = 11
      ),

      legend.position = "right",

      legend.title = element_text(
        face = "bold",
        size = 10
      ),

      legend.text = element_text(
        size = 9
      ),

      plot.caption = element_text(
        hjust = 0,
        size = 9
      ),

      plot.background = element_rect(
        fill = "white",
        color = NA
      )
    )

  # ----------------------------------------------------------
  # 6. Save PNG and PDF
  # ----------------------------------------------------------

  filename <- paste0(
    "WuImmune_",
    level,
    "_agreement_heatmap"
  )

  ggsave(
    filename = file.path(
      output_dir,
      paste0(filename, ".png")
    ),
    plot = p,
    width = 15,
    height = 19,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    filename = file.path(
      output_dir,
      paste0(filename, ".pdf")
    ),
    plot = p,
    width = 15,
    height = 19,
    bg = "white"
  )

  cat("Modules:", nrow(results), "\n")
  cat("Methods:", length(methods), "\n")
  cat("Cell types:", length(cell_types), "\n")
  cat("Heatmap tiles:", nrow(plot_data), "\n")
  cat("Heatmap saved successfully.\n")
}

# ------------------------------------------------------------
# 7. Final summary
# ------------------------------------------------------------

elapsed_time <- as.numeric(
  difftime(
    Sys.time(),
    start_time,
    units = "secs"
  )
)

cat("\n========================================\n")
cat("CELL-TYPE AGREEMENT HEATMAP SUMMARY\n")
cat("========================================\n")

cat("\nAnnotation levels: 3")
cat("\nHeatmaps generated: 3")
cat("\nFigure files generated: 6")
cat("\nModules per heatmap: 62")
cat("\nMethods per heatmap: 9")
cat("\nOutput directory:", output_dir)
cat("\nRuntime:", round(elapsed_time, 2), "seconds")
cat("\nNo original scores were modified.")
cat("\nScript 31b completed successfully.\n")
