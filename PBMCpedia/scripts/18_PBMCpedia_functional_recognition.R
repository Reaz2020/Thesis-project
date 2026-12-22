# ============================================================
# Script 18: PBMCpedia functional/shared module recognition
# Uses existing validated scores. No rescoring.
# ============================================================

suppressPackageStartupMessages(library(ggplot2))

start <- Sys.time()

root <- "PBMCpedia"

rdir <- file.path(
  root, "results/functional_recognition"
)

fdir <- file.path(
  root, "figures/functional_recognition"
)

dir.create(rdir, recursive = TRUE, showWarnings = FALSE)
dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

# 1. Load validated inputs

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

comparisons <- readRDS(file.path(
  root,
  "results/biological_targets/PBMCpedia_functional_comparisons.rds"
))

meta <- read.csv(file.path(
  root,
  "results/cell_selection/PBMCpedia_selected_cells.csv"
), stringsAsFactors = FALSE)

methods <- c(
  "MeanExpr", "AddModuleScore", "UCell",
  "VISION", "singscore", "GSVA",
  "AUCell", "ssGSEA", "JASMINE"
)

T <- T[T$Group == "State_shared", , drop = FALSE]

# 2. Validate and align cells

ids <- rownames(S[[methods[1]]])

stopifnot(
  length(ids) == 10000,
  !anyDuplicated(ids),
  !anyDuplicated(meta$Cell_ID),
  !anyDuplicated(rownames(Y)),
  setequal(ids, meta$Cell_ID),
  setequal(ids, rownames(Y)),
  setequal(names(S), methods),
  nrow(T) == 5,
  all(T$Module %in% colnames(Y))
)

meta <- meta[match(ids, meta$Cell_ID), , drop = FALSE]
Y <- Y[ids, T$Module, drop = FALSE]

stopifnot(
  identical(meta$Cell_ID, ids),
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

fine <- as.character(meta$AIFI_L2_name)

# Include monocytes in MHCII comparisons because they
# can also function as antigen-presenting cells.

comparisons[["MHCII_antigen_presentation_module"]] <-
  unique(c(
    comparisons[["MHCII_antigen_presentation_module"]],
    "CD14 monocyte",
    "CD16 monocyte",
    "Intermediate monocyte"
  ))

target_names <- c(
  Proliferating_module = "Proliferating T cell",
  Cytotoxic_module = "CD56dim NK cell",
  Cycling_centrosome_module = "Proliferating T cell",
  Antigen_cross_presentation_module = "cDC1",
  MHCII_antigen_presentation_module = "B cells + DCs"
)

# 3. Calculate functional population means

rows <- list()
summaries <- list()

k <- 0L
j <- 0L

cat("\n===== FUNCTIONAL MODULE RECOGNITION =====\n")

for (i in seq_len(nrow(T))) {

  mod <- T$Module[i]

  target <- Y[, mod]

  target_label <- unname(target_names[mod])

  eligible <- fine %in% comparisons[[mod]]

  stopifnot(
    all(eligible[target]),
    !is.na(target_label)
  )

  labels <- fine

  # Combine multiple expected target populations
  # into one reference group where required.

  labels[target] <- target_label

  labels <- labels[eligible]

  populations <- c(
    target_label,
    sort(setdiff(unique(labels), target_label))
  )

  counts <- as.integer(table(
    factor(labels, levels = populations)
  ))

  stopifnot(
    length(populations) >= 2,
    counts[1] == T$Target_cells[i],
    all(counts > 0),
    sum(counts) == sum(eligible)
  )

  for (m in methods) {

    values <- S[[m]][eligible, mod]

    means <- vapply(
      populations,
      function(p) mean(values[labels == p]),
      numeric(1)
    )

    spread <- diff(range(means))

    relative <- if (spread > 0) {
      (means - min(means)) / spread
    } else {
      rep(NA_real_, length(means))
    }

    margin <- if (spread > 0) {
      (means[1] - max(means[-1])) / spread
    } else {
      NA_real_
    }

    winners <- means == max(means)

    k <- k + 1L

    rows[[k]] <- data.frame(
      Module = mod,
      Method = m,
      Population = populations,
      Position = seq_along(populations),
      Cells = counts,
      Mean_score = unname(means),
      Relative_mean = unname(relative),
      Target = seq_along(populations) == 1L,
      Highest = unname(winners),
      row.names = NULL
    )

    j <- j + 1L

    summaries[[j]] <- data.frame(
      Module = mod,
      Method = m,
      Target_population = target_label,
      Target_cells = counts[1],
      Compared_cells = sum(counts),
      Target_mean = means[1],

      Highest_alternative_population = paste(
        populations[-1][means[-1] == max(means[-1])],
        collapse = "; "
      ),

      Highest_alternative_mean = max(means[-1]),

      Highest_population = paste(
        populations[winners],
        collapse = "; "
      ),

      Population_range = spread,
      Relative_margin = margin,
      Target_highest = winners[1],

      Target_strict_highest =
        means[1] > max(means[-1]),

      row.names = NULL
    )
  }

  cat("Completed module:", mod, "\n")
}

# 4. Combine and validate results

population_means <- do.call(rbind, rows)

recognition_summary <- do.call(rbind, summaries)

stopifnot(
  nrow(recognition_summary) == 45,
  length(unique(recognition_summary$Module)) == 5,
  length(unique(recognition_summary$Method)) == 9,
  all(is.finite(population_means$Mean_score))
)

cat("\n===== VALIDATION =====\n")
cat("Biological comparisons: 45\n")
cat("Validation: PASS\n")

# 5. Save numerical results

write.csv(
  population_means,
  file.path(rdir, "PBMCpedia_functional_population_means.csv"),
  row.names = FALSE
)

write.csv(
  recognition_summary,
  file.path(rdir, "PBMCpedia_functional_recognition_summary.csv"),
  row.names = FALSE
)

saveRDS(
  list(
    population_means = population_means,
    recognition_summary = recognition_summary
  ),
  file.path(rdir, "PBMCpedia_functional_recognition.rds")
)

saveRDS(
  comparisons,
  file.path(rdir, "Comparison_populations_used.rds")
)

# 6. Prepare heatmap data

plot_data <- population_means

plot_data$Row <- match(
  plot_data$Module, T$Module
)

plot_data$Method <- factor(
  plot_data$Method,
  levels = methods
)

plot_data$Label <- vapply(
  plot_data$Population,
  function(x) paste(
    strwrap(x, width = 14),
    collapse = "\n"
  ),
  character(1)
)

plot_data$Text_colour <- ifelse(
  !is.na(plot_data$Relative_mean) &
    plot_data$Relative_mean > 0.65,
  "white",
  "black"
)

module_labels <- gsub(
  "_", " ",
  sub("_module$", "", T$Module)
)

max_columns <- max(plot_data$Position)

# 7. Original WuImmune-style heatmap

make_heatmap <- function(d, plot_title, text_size = 3) {

  ggplot(
    d,
    aes(
      x = Position,
      y = Row,
      fill = Relative_mean
    )
  ) +

    geom_tile(
      colour = "white",
      linewidth = 0.4,
      width = 0.98,
      height = 0.98
    ) +

    # Orange outline: expected population

    geom_tile(
      data = d[d$Target, , drop = FALSE],
      fill = NA,
      colour = "#F59E0B",
      linewidth = 1.3,
      width = 0.98,
      height = 0.98
    ) +

    geom_text(
      aes(
        label = Label,
        colour = Text_colour
      ),
      size = text_size,
      lineheight = 0.9
    ) +

    # Black dot: highest-scoring population

    geom_point(
      data = d[d$Highest, , drop = FALSE],
      aes(
        x = Position + 0.34,
        y = Row - 0.34
      ),
      shape = 21,
      fill = "black",
      colour = "white",
      stroke = 0.3,
      size = 2,
      inherit.aes = FALSE
    ) +

    scale_colour_identity() +

    scale_fill_gradient(
      low = "#F7FBFF",
      high = "#08306B",
      limits = c(0, 1),
      na.value = "grey85",
      name = "Relative mean"
    ) +

    scale_y_reverse(
      breaks = seq_len(nrow(T)),
      labels = module_labels,
      expand = expansion(add = 0.55)
    ) +

    scale_x_continuous(
      breaks = seq_len(max_columns),
      limits = c(0.5, max_columns + 0.5),
      expand = c(0, 0)
    ) +

    labs(
      title = plot_title,

      subtitle = paste(
        "Orange: expected target |",
        "Black dot: highest population mean"
      ),

      x = "Reference populations (target first)",
      y = NULL
    ) +

    theme_minimal(base_size = 12) +

    theme(
      panel.grid = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = element_text(
        colour = "black",
        size = 10
      ),
      plot.title = element_text(
        face = "bold",
        size = 16
      )
    )
}

# 8. Individual method heatmaps

for (m in methods) {

  d <- plot_data[
    plot_data$Method == m,
    ,
    drop = FALSE
  ]

  p <- make_heatmap(
    d,
    paste("PBMCpedia functional recognition:", m)
  )

  ggsave(
    file.path(
      fdir,
      paste0("Functional_recognition_", m, ".png")
    ),
    plot = p,
    width = 22,
    height = 5,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(
      fdir,
      paste0("Functional_recognition_", m, ".pdf")
    ),
    plot = p,
    width = 22,
    height = 5
  )

  cat("Heatmap saved:", m, "\n")
}

# 9. Combined heatmap

combined_plot <- make_heatmap(
  plot_data,
  "PBMCpedia: functional recognition across nine methods",
  text_size = 2.2
) +

  facet_wrap(~ Method, ncol = 3) +

  theme(
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    panel.spacing = grid::unit(1.2, "lines"),
    legend.position = "bottom"
  )

ggsave(
  file.path(
    fdir,
    "PBMCpedia_functional_recognition_combined.png"
  ),
  plot = combined_plot,
  width = 45,
  height = 16,
  dpi = 200,
  bg = "white"
)

ggsave(
  file.path(
    fdir,
    "PBMCpedia_functional_recognition_combined.pdf"
  ),
  plot = combined_plot,
  width = 45,
  height = 16
)

# 10. Method recognition summary

method_summary <- do.call(
  rbind,

  lapply(methods, function(m) {

    d <- recognition_summary[
      recognition_summary$Method == m, ,
      drop = FALSE
    ]

    valid <- is.finite(d$Relative_margin)

    data.frame(
      Method = m,
      Modules = nrow(d),
      Target_highest = sum(d$Target_highest),
      Target_strict_highest = sum(d$Target_strict_highest),
      Valid_margins = sum(valid),

      Mean_relative_margin = if (any(valid)) {
        mean(d$Relative_margin[valid])
      } else {
        NA_real_
      }
    )
  })
)

write.csv(
  method_summary,
  file.path(rdir, "PBMCpedia_functional_method_summary.csv"),
  row.names = FALSE
)

cat("\n===== METHOD RECOGNITION SUMMARY =====\n")

print(method_summary, row.names = FALSE)

# 11. Module-level summary

module_summary <- do.call(
  rbind,

  lapply(T$Module, function(mod) {

    d <- recognition_summary[
      recognition_summary$Module == mod, ,
      drop = FALSE
    ]

    data.frame(
      Module = mod,
      Methods = nrow(d),
      Target_highest = sum(d$Target_highest),
      Target_strict_highest = sum(d$Target_strict_highest)
    )
  })
)

write.csv(
  module_summary,
  file.path(rdir, "PBMCpedia_functional_module_summary.csv"),
  row.names = FALSE
)

cat("\n===== MODULE RECOGNITION SUMMARY =====\n")

print(module_summary, row.names = FALSE)

# 12. Methodological documentation

writeLines(
  c(
    "Functional targets defined in Script 16.",
    "Population-level comparisons use selected relevant lineages.",
    "Monocytes included as MHCII comparison populations.",
    "MHCII target combines B cells and dendritic cells.",
    "Functional capacity proxies are not measured activities.",
    "Proliferation and centrosome programs are related.",
    "AUROC target-versus-rest evaluation is a separate analysis.",
    "Original module scores remain unchanged."
  ),
  file.path(rdir, "methodological_notes.txt")
)

capture.output(
  sessionInfo(),
  file = file.path(rdir, "sessionInfo.txt")
)

# 13. Final summary

cat("\n===== FINAL SUMMARY =====\n")

cat("Available cells:", length(ids), "\n")
cat("Functional/shared modules:", nrow(T), "\n")
cat("Scoring methods:", length(methods), "\n")
cat("Biological comparisons:", nrow(recognition_summary), "\n")
cat("Undefined margins:",
    sum(is.na(recognition_summary$Relative_margin)), "\n")
cat("Individual heatmaps: 9\n")
cat("Combined heatmaps: 1\n")
cat("Total figure files: 20\n")
cat("Results directory:", rdir, "\n")
cat("Figures directory:", fdir, "\n")

cat(
  "Runtime:",
  as.numeric(difftime(
    Sys.time(), start, units = "secs"
  )),
  "seconds\n"
)

cat("\nFUNCTIONAL RECOGNITION COMPLETED\n")