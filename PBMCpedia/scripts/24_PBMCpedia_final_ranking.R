# ============================================================
# Script 24: PBMCpedia final two-stage ranking
# Same ranking methodology as WuImmune
# AUROC retained as supplementary evidence
# ============================================================

start <- Sys.time()

root <- "PBMCpedia"

rdir <- file.path(
  root, "results/final_ranking"
)

dir.create(
  rdir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ============================================================
# 1. Load completed analysis results
# ============================================================

identity <- read.csv(
  file.path(
    root,
    "results/identity_recognition/PBMCpedia_identity_method_summary.csv"
  ),
  stringsAsFactors = FALSE
)

functional <- read.csv(
  file.path(
    root,
    "results/functional_recognition/PBMCpedia_functional_method_summary.csv"
  ),
  stringsAsFactors = FALSE
)

agreement <- read.csv(
  file.path(
    root,
    "results/inter_method_agreement/PBMCpedia_combined_agreement_ranking.csv"
  ),
  stringsAsFactors = FALSE
)

auroc <- read.csv(
  file.path(
    root,
    "results/AUROC/PBMCpedia_AUROC_ranking.csv"
  ),
  stringsAsFactors = FALSE
)

methods <- c(
  "AddModuleScore", "UCell", "AUCell",
  "JASMINE", "VISION", "GSVA",
  "singscore", "MeanExpr", "ssGSEA"
)

# ============================================================
# 2. Validate and align methods
# ============================================================

for (d in list(identity, functional, agreement, auroc)) {

  stopifnot(
    nrow(d) == 9,
    !anyDuplicated(d$Method),
    setequal(d$Method, methods)
  )
}

identity <- identity[match(methods, identity$Method), ]
functional <- functional[match(methods, functional$Method), ]
agreement <- agreement[match(methods, agreement$Method), ]
auroc <- auroc[match(methods, auroc$Method), ]

stopifnot(
  identical(identity$Method, methods),
  identical(functional$Method, methods),
  identical(agreement$Method, methods),
  identical(auroc$Method, methods),
  all(identity$Modules == 9),
  all(functional$Modules == 5),
  all(identity$Valid_margins == 9),
  all(functional$Valid_margins == 5)
)

cat("\n===== FINAL TWO-STAGE RANKING =====\n")
cat("Input validation: PASS\n")

# ============================================================
# 3. Stage 1: Combined biological performance
# ============================================================

biological_margin <- (
  identity$Mean_relative_margin +
  functional$Mean_relative_margin
) / 2

biological_rank <- rank(
  -biological_margin,
  ties.method = "min"
)

# ============================================================
# 4. Stage 2: Combined inter-method agreement
# ============================================================

agreement_score <- (
  agreement$Mean_Spearman +
  agreement$Mean_Pearson
) / 2

stopifnot(
  all(
    abs(
      agreement_score -
      agreement$Combined_agreement
    ) < 1e-10
  )
)

agreement_rank <- rank(
  -agreement_score,
  ties.method = "min"
)

# ============================================================
# 5. Final combined ranking
# ============================================================

mean_rank <- (
  biological_rank +
  agreement_rank
) / 2

overall_rank <- rank(
  mean_rank,
  ties.method = "min"
)

final <- data.frame(
  Overall_rank = overall_rank,
  Method = methods,

  Identity_margin =
    identity$Mean_relative_margin,

  Functional_margin =
    functional$Mean_relative_margin,

  Biological_margin = biological_margin,
  Biological_rank = biological_rank,

  Mean_Spearman = agreement$Mean_Spearman,
  Mean_Pearson = agreement$Mean_Pearson,

  Combined_agreement = agreement_score,
  Agreement_rank = agreement_rank,

  Mean_rank = mean_rank,

  Identity_targets_recognized =
    identity$Target_strict_highest,

  Functional_targets_recognized =
    functional$Target_strict_highest,

  AUROC = auroc$Combined_mean,

  AUROC_rank = rank(
    -auroc$Combined_mean,
    ties.method = "min"
  ),

  stringsAsFactors = FALSE
)

# Sort by final rank, retaining ties

final <- final[
  order(final$Overall_rank, final$Method),
]

rownames(final) <- NULL

stopifnot(
  nrow(final) == 9,
  all(is.finite(final$Mean_rank)),
  all(is.finite(final$Biological_margin)),
  all(is.finite(final$Combined_agreement))
)

# ============================================================
# 6. Save complete ranking
# ============================================================

write.csv(
  final,
  file.path(
    rdir,
    "PBMCpedia_final_two_stage_ranking.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 7. Original WuImmune shortlist comparison
# ============================================================

original_shortlist <- c(
  "VISION",
  "AddModuleScore",
  "UCell",
  "MeanExpr"
)

# Include all methods tied at the fourth-place cutoff

cutoff <- sort(final$Mean_rank)[4]

pbmc_shortlist <- final$Method[
  final$Mean_rank <= cutoff
]

final$WuImmune_shortlisted <-
  final$Method %in% original_shortlist

final$PBMCpedia_shortlisted <-
  final$Method %in% pbmc_shortlist

write.csv(
  final,
  file.path(
    rdir,
    "PBMCpedia_shortlist_comparison.csv"
  ),
  row.names = FALSE
)

shared_shortlist <- intersect(
  original_shortlist,
  pbmc_shortlist
)

# ============================================================
# 8. Presentation-ready ranking table
# ============================================================

slide_table <- final[, c(
  "Overall_rank",
  "Method",
  "Biological_margin",
  "Biological_rank",
  "Combined_agreement",
  "Agreement_rank",
  "Mean_rank"
)]

write.csv(
  slide_table,
  file.path(
    rdir,
    "PBMCpedia_final_ranking_slide_table.csv"
  ),
  row.names = FALSE
)

cat("\n===== FINAL RANKING =====\n")

print(
  slide_table,
  row.names = FALSE,
  digits = 6
)

# ============================================================
# 9. Additional AUROC evidence
# ============================================================

auroc_evidence <- final[, c(
  "Method",
  "Overall_rank",
  "AUROC",
  "AUROC_rank",
  "WuImmune_shortlisted",
  "PBMCpedia_shortlisted"
)]

write.csv(
  auroc_evidence,
  file.path(
    rdir,
    "PBMCpedia_supplementary_AUROC_evidence.csv"
  ),
  row.names = FALSE
)

cat("\n===== SUPPLEMENTARY AUROC =====\n")

print(
  auroc_evidence,
  row.names = FALSE
)

# ============================================================
# 10. Shortlist comparison summary
# ============================================================

cat("\n===== ORIGINAL WUIMMUNE SHORTLIST =====\n")

print(original_shortlist)

cat("\n===== PBMCPEDIA SHORTLIST =====\n")

print(pbmc_shortlist)

cat("\n===== SHARED SHORTLIST =====\n")

print(shared_shortlist)

cat(
  "Original methods retained:",
  length(shared_shortlist),
  "out of 4\n"
)

cat(
  "PBMCpedia shortlist size including ties:",
  length(pbmc_shortlist),
  "\n"
)

# ============================================================
# 11. Methodological documentation
# ============================================================

writeLines(
  c(
    "Final two-stage ranking follows WuImmune.",
    "Biological score: equal identity and functional weights.",
    "Agreement score: equal Spearman and Pearson weights.",
    "Agreement excludes self-correlations.",
    "Final mean rank gives both stages equal weight.",
    "Tied methods retain the same rank.",
    "All ties at the shortlist cutoff are retained.",
    "AUROC remains supplementary.",
    "LOGO is not included in the ranking.",
    "Full-precision saved results are used.",
    "Dataset-specific biological targets differ.",
    "Matched-module comparison is required separately.",
    "Agreement does not establish biological accuracy.",
    "No original scores were recalculated."
  ),
  file.path(rdir, "methodological_notes.txt")
)

capture.output(
  sessionInfo(),
  file = file.path(rdir, "sessionInfo.txt")
)

cat("\n===== FINAL SUMMARY =====\n")

cat("Methods:", nrow(final), "\n")
cat("Biological modules: 14\n")
cat("Agreement modules: 62\n")
cat("Ranking stages: 2\n")
cat("AUROC included in final ranking: NO\n")
cat("Ranking validation: PASS\n")

cat("Results directory:", rdir, "\n")

cat(
  "Runtime:",
  as.numeric(
    difftime(Sys.time(), start, units = "secs")
  ),
  "seconds\n"
)

cat("\nFINAL TWO-STAGE RANKING COMPLETED\n")