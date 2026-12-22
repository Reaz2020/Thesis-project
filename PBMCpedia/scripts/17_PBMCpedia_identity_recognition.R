# Script 17: PBMCpedia identity recognition (population-level)
# Uses validated scores; no rescoring. Target definitions from Script 16.
suppressPackageStartupMessages(library(ggplot2))
start <- Sys.time()
root <- "PBMCpedia"
rdir <- file.path(root, "results", "identity_recognition")
fdir <- file.path(root, "figures", "identity_recognition")
dir.create(rdir, recursive=TRUE, showWarnings=FALSE)
dir.create(fdir, recursive=TRUE, showWarnings=FALSE)
S <- readRDS(file.path(root,"results/score_validation/PBMCpedia_validated_9_methods.rds"))
T <- read.csv(file.path(root,"results/biological_targets/PBMCpedia_biological_targets.csv"), stringsAsFactors=FALSE)
Y <- readRDS(file.path(root,"results/biological_targets/PBMCpedia_target_membership.rds"))
meta <- read.csv(file.path(root,"results/cell_selection/PBMCpedia_selected_cells.csv"), stringsAsFactors=FALSE)
methods <- c("MeanExpr","AddModuleScore","UCell","VISION","singscore","GSVA","AUCell","ssGSEA","JASMINE")
T <- T[T$Group == "Identity", , drop=FALSE]
stopifnot(length(S)==9, setequal(names(S),methods), nrow(T)==9,
          !anyDuplicated(T$Module), !anyDuplicated(meta$Cell_ID),
          !anyDuplicated(rownames(Y)), nrow(Y)==10000, nrow(meta)==10000)
ids <- rownames(S[[methods[1]]])
stopifnot(length(ids)==10000, !anyDuplicated(ids),
          setequal(ids,meta$Cell_ID),setequal(ids,rownames(Y)),
          all(T$Module %in% colnames(Y)))
meta <- meta[match(ids,meta$Cell_ID), , drop=FALSE]
Y <- Y[ids,T$Module,drop=FALSE]
stopifnot(identical(meta$Cell_ID,ids),!anyNA(Y),
          all(colSums(Y)==T$Target_cells))
for(m in methods) stopifnot(identical(rownames(S[[m]]),ids),
  all(T$Module %in% colnames(S[[m]])), all(is.finite(S[[m]])))

# Three levels analogous to WuImmune, not identical taxonomies.
# Broad B, T, NK, myeloid; harmonized eight populations; AIFI L2 subtypes.
major_map <- c(CD4_T_cells="T cells",CD8_T_cells="T cells",Cycling_T_cells="T cells",
               Memory_B_cells="B cells",Naive_B_cells="B cells",Monocytes="Myeloid",
               Dendritic_cells="Myeloid",NK_cells="NK cells")
major <- unname(major_map[meta$Population])
minor <- as.character(meta$Population)
fine <- as.character(meta$AIFI_L2_name)
stopifnot(!anyNA(major),!anyNA(minor),!anyNA(fine))
level_by_module <- c(B_cell_identity_module="Broad",Naive_B_cell_module="Harmonized",
 Memory_B_cell_module="Harmonized",CD4_identity_module="Harmonized",
 CD8_identity_module="Harmonized",Treg_module="AIFI_L2",cDC1_identity_module="AIFI_L2",
 cDC2_identity_module="AIFI_L2",pDC_identity_module="AIFI_L2")
levels_list <- list(Broad=major,Harmonized=minor,AIFI_L2=fine)

# Each row has target first, then all other populations at its level.
# Population means are weighted by cells within each population.
# Relative mean = (mean - min(mean))/(max(mean)-min(mean)).
# Undefined margins (zero population range) are retained as NA.
rows <- list(); summaries <- list(); k <- 0L; j <- 0L
for(i in seq_len(nrow(T))) {
  mod <- T$Module[i]; lev <- unname(level_by_module[mod]); labels <- levels_list[[lev]]
  target <- Y[,mod]
  target_label <- unique(labels[target])
  stopifnot(length(target_label)==1L, identical(as.logical(labels==target_label),as.logical(target)))
  populations <- c(target_label,sort(setdiff(unique(labels),target_label)))
  counts <- as.integer(table(factor(labels,levels=populations)))
  stopifnot(all(counts>0),sum(counts)==10000,counts[1]==T$Target_cells[i])
  for(m in methods) {
    values <- S[[m]][,mod]
    means <- vapply(populations,function(p) mean(values[labels==p]),numeric(1))
    spread <- diff(range(means))
    relative <- if(spread>0) (means-min(means))/spread else rep(NA_real_,length(means))
    margin <- if(spread>0) (means[1]-max(means[-1]))/spread else NA_real_
    winners <- means==max(means)
    k <- k+1L
    rows[[k]] <- data.frame(Module=mod,Method=m,Level=lev,Population=populations,
      Position=seq_along(populations),Cells=counts,Mean_score=unname(means),
      Relative_mean=unname(relative),Target=seq_along(populations)==1L,
      Highest=winners,stringsAsFactors=FALSE,row.names=NULL)
          # Save recognition summary

    j <- j + 1L

    summaries[[j]] <- data.frame(
      Module = mod,
      Method = m,
      Level = lev,
      Target_population = target_label,
      Target_cells = counts[1],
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
      Target_strict_highest = means[1] > max(means[-1]),
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  }

  cat("Completed module:", mod, "\n")
}

# ============================================================
# Combine and validate results
# ============================================================

population_means <- do.call(rbind, rows)

recognition_summary <- do.call(
  rbind,
  summaries
)

stopifnot(
  nrow(recognition_summary) == 81,
  length(unique(recognition_summary$Module)) == 9,
  length(unique(recognition_summary$Method)) == 9,
  all(is.finite(population_means$Mean_score))
)

cat("\n===== RECOGNITION VALIDATION =====\n")
cat("Biological comparisons:", nrow(recognition_summary), "\n")
cat("Validation: PASS\n")

# ============================================================
# Save numerical results
# ============================================================

write.csv(
  population_means,
  file.path(
    rdir,
    "PBMCpedia_identity_population_means.csv"
  ),
  row.names = FALSE
)

write.csv(
  recognition_summary,
  file.path(
    rdir,
    "PBMCpedia_identity_recognition_summary.csv"
  ),
  row.names = FALSE
)

saveRDS(
  list(
    population_means = population_means,
    recognition_summary = recognition_summary
  ),
  file.path(
    rdir,
    "PBMCpedia_identity_recognition.rds"
  )
)

# ============================================================
# Prepare heatmap labels
# ============================================================

plot_data <- population_means

plot_data$Row <- match(
  plot_data$Module,
  T$Module
)

plot_data$Method <- factor(
  plot_data$Method,
  levels = methods
)

plot_data$Label <- vapply(
  gsub("_", " ", plot_data$Population),
  function(x) {
    paste(strwrap(x, width = 14), collapse = "\n")
  },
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

# ============================================================
# Heatmap function
# ============================================================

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

    # Expected biological target: orange outline

    geom_tile(
      data = d[d$Target, , drop = FALSE],
      fill = NA,
      colour = "#F59E0B",
      linewidth = 1.3,
      width = 0.98,
      height = 0.98
    ) +

    # Population labels

    geom_text(
      aes(
        label = Label,
        colour = Text_colour
      ),
      size = text_size,
      lineheight = 0.9
    ) +

    # Highest-scoring populations: black dots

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
        "Orange outline: expected target |",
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
      ),
      legend.position = "right"
    )
}

# ============================================================
# Save individual method heatmaps
# ============================================================

for (m in methods) {

  d <- plot_data[
    plot_data$Method == m,
    ,
    drop = FALSE
  ]

  p <- make_heatmap(
    d,
    paste("PBMCpedia identity recognition:", m)
  )

  ggsave(
    file.path(
      fdir,
      paste0("Identity_recognition_", m, ".png")
    ),
    plot = p,
    width = 22,
    height = 7,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(
      fdir,
      paste0("Identity_recognition_", m, ".pdf")
    ),
    plot = p,
    width = 22,
    height = 7
  )

  cat("Heatmap saved:", m, "\n")
}

# ============================================================
# Combined heatmap for all nine methods
# ============================================================

combined_plot <- make_heatmap(
  plot_data,
  "PBMCpedia: identity recognition across nine methods",
  text_size = 2.2
) +

  facet_wrap(
    ~ Method,
    ncol = 3
  ) +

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
    "PBMCpedia_identity_recognition_combined.png"
  ),
  plot = combined_plot,
  width = 45,
  height = 22,
  dpi = 200,
  bg = "white"
)

ggsave(
  file.path(
    fdir,
    "PBMCpedia_identity_recognition_combined.pdf"
  ),
  plot = combined_plot,
  width = 45,
  height = 22
)

# ============================================================
# Method-level recognition summary
# ============================================================

method_summary <- do.call(
  rbind,
  lapply(methods, function(m) {

    d <- recognition_summary[
      recognition_summary$Method == m,
      ,
      drop = FALSE
    ]

    valid <- is.finite(d$Relative_margin)

    data.frame(
      Method = m,
      Modules = nrow(d),
      Target_highest = sum(d$Target_highest),
      Target_strict_highest = sum(
        d$Target_strict_highest
      ),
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
  file.path(
    rdir,
    "PBMCpedia_identity_method_summary.csv"
  ),
  row.names = FALSE
)

cat("\n===== METHOD RECOGNITION SUMMARY =====\n")

print(
  method_summary,
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = file.path(rdir, "sessionInfo.txt")
)

cat("\n===== FINAL SUMMARY =====\n")
cat("Cells:", length(ids), "\n")
cat("Identity modules:", nrow(T), "\n")
cat("Scoring methods:", length(methods), "\n")
cat("Biological comparisons:", nrow(recognition_summary), "\n")
cat("Undefined margins:", sum(is.na(recognition_summary$Relative_margin)), "\n")
cat("Individual heatmaps: 9\n")
cat("Combined heatmaps: 1\n")
cat("Total figure files: 20\n")
cat("Results directory:", rdir, "\n")
cat("Figures directory:", fdir, "\n")

cat(
  "Runtime:",
  as.numeric(
    difftime(Sys.time(), start, units = "secs")
  ),
  "seconds\n"
)

cat("\nIDENTITY RECOGNITION COMPLETED\n")



