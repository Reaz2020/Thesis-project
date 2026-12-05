# AI-Driven Gene Module Scoring for Single-Cell Immune Profiling

## 1. Project Overview
This repository contains the R scripts and analysis workflow for a Master's thesis in Bioinformatics at the University of Skövde.

**Thesis title:** Development and Evaluation of an Explainable Gene Module-Based Framework for Single-Cell Immune Profiling

**Students:** Md Reaz Morshed and Mahnoor Tariq  

**Supervisor:** Dr. Salim Ghannoum

The project investigates whether a curated library of **62 immune gene modules** can provide interpretable information about immune cell identity and functional state in single-cell RNA sequencing (scRNA-seq) datasets.

The project includes:

- Evaluation of gene module scoring methods.

- Development of an explainable machine learning framework.

- Comparison with established cell annotation methods.

- Validation across independent immune datasets.

## 2. Main Research Objectives

### Objective 1 — Gene Module Scoring
**Primary responsibility: Reaz**

Evaluate how well different scoring methods measure the activity of the 62 immune gene modules.

Methods specified in the project plan:

1. Seurat AddModuleScore

2. UCell

3. AUCell

4. singscore

5. GSVA

Evaluation will consider AUROC, biological specificity, and stability under changes in cell-type composition.

### Objective 2 — Explainable Machine Learning
**Primary responsibility: Mahnoor**

Use module scores as input features for machine learning models that predict immune cell identity and functional state.

Planned methods include random forest, XGBoost, regularized logistic regression, and SHAP.

### Objective 3 — Cross-Dataset Validation
**Shared responsibility**

Evaluate the framework on independent datasets and compare it with established annotation approaches.

## 3. Datasets and Files

### Main Development Dataset: WuImmune
WuImmune is an immune-cell subset of the Wu et al. (2021) breast cancer atlas.

- 50,063 immune cells

- 29,733 genes

- 26 patients

- 4 major annotated immune populations

- 12 minor annotated immune populations

**Original dataset:**

`data/WuImmune.RData`

**Reclustered working dataset:**

`data/WuImmune_reclustered.rds`

The original dataset was provided by the supervisor. It already contained immune cells, cell-type annotations, and PCA/UMAP reductions.

Reaz performed new PCA, clustering, and UMAP on the immune-cell subset and saved the updated object separately.

### Initial Exploratory Dataset
`data/ICI_cRA_joint_small_for_module_pipeline.RData`

This dataset was used for early exploration of Seurat objects and the gene module library.

**Important:** Gene availability results from this initial dataset must not be assumed to apply to WuImmune.

### Original Gene Module Library
`data/ICI_62_modules_annotation_references.xlsx`

This is the original curated library of 62 immune gene modules, including module names, genes, descriptions, and references.

**This is the main module library for the thesis scoring benchmark.**

## 4. Project Structure
```text

Thesis-project/

│

├── data/

│   ├── WuImmune.RData

│   ├── WuImmune_reclustered.rds

│   ├── ICI_cRA_joint_small_for_module_pipeline.RData

│   ├── ICI_62_modules_annotation_references.xlsx

│   ├── module_list_clean.rds

│   └── individual_overlap_modules.rds

│

├── scripts/

│   ├── 01_explore_obj_small.R

│   ├── 02_explore_62_modules.R

│   ├── 03_check_missing_module_genes.R

│   ├── 04_check_module_overlap.R

│   ├── 05_create_individual_overlap_modules.R

│   ├── 06_explore_WuImmune.R

│   └── 07_recluster_WuImmune.R

│

├── figures/

│   ├── WuImmune_elbow_plot.png

│   ├── WuImmune_umap_major.png

│   ├── WuImmune_umap_minor.png

│   └── WuImmune_umap_clusters.png

│

└── README.md

```

## 5. Completed Work — Initial Dataset and Module Exploration
These scripts document the work performed before starting the main WuImmune scoring benchmark.

### Script 01 — Explore Initial Seurat Object
**File:** `scripts/01_explore_obj_small.R`

**What I did:**

- Loaded the initial ICI/cRA Seurat object.

- Explored its dimensions and structure.

- Inspected gene-expression data and cell metadata.

- Became familiar with Seurat objects.

**Why this work matters:**

It helped establish the data-analysis workflow and understand the structure of single-cell datasets.

**When to use it again:**

When revisiting the initial dataset or documenting preliminary data exploration.

**Status:** COMPLETED — Keep for documentation.

**---**

### Script 02 — Explore the Original 62 Gene Modules
**File:** `scripts/02_explore_62_modules.R`

**What I did:**

- Loaded the original module library from Excel.

- Examined the 62 module names.

- Explored the genes included in each module.

- Reviewed the structure of the curated library.

**Why this work matters:**

This establishes which biological programs are represented by the module library.

**When to use it again:**

- When describing the original module library in the thesis.

- When reviewing module sizes and gene composition.

- When preparing tables of module names, descriptions, and references.

- When selecting modules for detailed evaluation.

**Status:** COMPLETED — Relevant throughout the project.

**---**

### Script 03 — Check Missing Module Genes in the Initial Dataset
**File:** `scripts/03_check_missing_module_genes.R`

**What I did:**

- Compared module gene names against genes available in the initial ICI/cRA Seurat object.

- Identified three missing genes:

  - ITGAE

  - CASP1

  - TRAV1-2

- Prepared a dataset-compatible module list.

**Output:**

`data/module_list_clean.rds`

**Important limitation:**

This cleaned module list was prepared for the initial ICI/cRA dataset.

It should **not automatically be used for WuImmune**, because gene availability may differ between datasets.

**When to use it again:**

- When analyzing the initial ICI/cRA dataset.

- When comparing missing-gene patterns across datasets.

- When documenting how module gene coverage changes between datasets.

- As a reference for developing the WuImmune missing-gene checking script.

**Status:** COMPLETED FOR INITIAL DATASET — Repeat the check separately for WuImmune.

**---**

### Script 04 — Investigate Overlapping Genes Between Modules
**File:** `scripts/04_check_module_overlap.R`

**What I did:**

- Compared the genes in all 62 original modules.

- Identified genes shared between different modules.

- Investigated redundancy within the module library.

**Results:**

- 116 module pairs share at least one gene.

- 102 unique genes occur in multiple modules.

**Why this work matters:**

Overlapping genes can make module scores correlated because the same genes contribute to multiple biological programs.

However, overlap is not automatically an error. A gene can legitimately participate in multiple immune functions.

**When to use it again:**

1. **During module library quality assessment:** Report the extent of redundancy in the original library.

2. **During scoring-method evaluation:** Investigate whether strongly correlated module scores are partly explained by shared genes.

3. **During machine learning interpretation:** Consider overlap when interpreting feature importance or SHAP values.

4. **During thesis writing:** Describe the limitations of overlapping gene modules.

**Important:** The project plan explicitly requires assessment of redundancy between modules.

**Status:** COMPLETED — Important supporting analysis for the main thesis.

**---**

### Script 05 — Experimental Non-Overlapping Module Analysis
**File:** `scripts/05_create_individual_overlap_modules.R`

**What I did:**

Investigated an alternative representation of the original module library.

The experiment involved:

1. Identifying the 102 genes shared between modules.

2. Removing shared genes from the original modules.

3. Keeping the remaining module-specific genes.

4. Creating separate one-gene modules for the shared genes.

**Results:**

- 62 original modules were examined.

- 102 overlapping genes were identified.

- 12 original modules became empty after shared-gene removal.

- 50 original modules remained nonempty.

- 102 separate one-gene modules were created.

**Saved output:**

`data/individual_overlap_modules.rds`

**Important distinction:**

This was an experimental modification of the module library, not the original 62-module scoring framework.

A potential alternative library could contain 50 nonempty modules plus 102 one-gene modules, giving 152 features. However, this combined library has not yet been established as the main analysis library.

**When could I use this work again?**

**Possible future use A — Sensitivity analysis**

After evaluating the original 62 modules, compare the results with a non-overlapping representation.

Research question:

"Do shared genes significantly influence module scoring results?"

**Possible future use B — Redundancy investigation**

Examine whether removing shared genes changes correlations between module scores.

Research question:

"Are highly correlated module scores driven by overlapping genes?"

**Possible future use C — Machine learning comparison**

If scientifically justified, compare model performance using original modules and a modified representation.

Research question:

"Does removing shared genes improve model interpretability or prediction performance?"

**Possible future use D — Limitations and future work**

Discuss the effect of module overlap even if the experimental library is not used for final benchmarking.

**Important limitations:**

- Single-gene features are not equivalent to multi-gene module scores.

- Removing overlapping genes can remove biologically important information.

- Some original modules become empty.

- Any comparison requires careful interpretation.

- The experimental representation is not part of the required main scoring benchmark in the current project plan.

**Decision:**

Keep this script and its outputs, but **do not use the modified modules for the main benchmark at this stage**.

First evaluate the original 62 modules. Revisit this experiment later only if needed and agreed with the supervisor.

**Status:** EXPLORATORY WORK COMPLETED — OPTIONAL FUTURE ANALYSIS.

## 6. Completed Work — WuImmune Dataset

### Script 06 — Explore WuImmune
**File:** `scripts/06_explore_WuImmune.R`

**What I did:**

- Loaded the WuImmune dataset provided by the supervisor.

- Checked the number of cells and genes.

- Examined major and minor immune cell annotations.

- Identified existing PCA and UMAP reductions.

**Results:**

- 50,063 cells

- 29,733 genes

- 4 major annotated cell populations

- 12 minor annotated cell populations

**Status:** COMPLETED.

**---**

### Script 07 — Recluster WuImmune
**File:** `scripts/07_recluster_WuImmune.R`

**What I did:**

- Normalized the RNA data.

- Selected 3,000 highly variable genes.

- Scaled the selected features.

- Recalculated PCA.

- Constructed a nearest-neighbor graph using 30 PCs.

- Performed clustering at resolution 0.5.

- Recalculated UMAP using 30 PCs.

- Preserved the original cell annotations.

**Results:**

- 27 computational clusters.

- Updated PCA and UMAP.

- All 50,063 cells retained.

- Original major and minor annotations preserved.

**Saved output:**

`data/WuImmune_reclustered.rds`

**Figures:**

- `figures/WuImmune_elbow_plot.png`

- `figures/WuImmune_umap_major.png`

- `figures/WuImmune_umap_minor.png`

- `figures/WuImmune_umap_clusters.png`

**Important distinction:**

The 27 clusters are computational groups, not 27 confirmed biological cell types.

The original cell-type annotations will be used as reference labels for evaluating module scores.

**Status:** COMPLETED — Main working Seurat object ready.

## 7. Which Module Library Should Be Used?
\| Module representation | Purpose | When to use |

\|---|---|---|

\| Original 62 modules from Excel | Main thesis scoring benchmark | NOW |

\| Dataset-compatible original modules | Same original definitions, with unavailable genes excluded for a specific dataset | During scoring |

\| Previously cleaned ICI/cRA module list | Initial dataset analysis | Only for the matching dataset |

\| Original overlap analysis | Redundancy assessment | During interpretation and thesis writing |

\| Modified non-overlapping modules | Optional sensitivity experiment | Later, if justified |

\| Individual shared-gene modules | Experimental investigation of shared genes | Later, if justified |

### Main decision
**Use the original 62 gene modules for the main scoring analysis.**

Do not replace them with the experimental non-overlapping representation without a clear scientific reason.

## 8. WuImmune module preparation and scoring design

### Original library and dataset-specific availability

The authoritative source is `data/ICI_62_modules_annotation_references.xlsx`. The **actual gene-set input for the WuImmune benchmark** is `data/WuImmune_62_modules_available.rds`, a named list containing all **62 original modules**, with only genes absent from WuImmune excluded. Three unavailable gene entries were removed across two modules; module names and biologically meaningful overlap between modules were retained. The resulting module sizes range from **3 to 28 genes** (median **6.5**). The earlier `data/module_list_clean.rds` belongs to the initial ICI/cRA dataset and **must not be substituted** for the WuImmune scoring library.

The common working object is `data/WuImmune_reclustered.rds` (**50,063 cells × 29,733 genes**). Where applicable, scoring uses the **Seurat RNA `data` layer (normalized, log-transformed expression)**. Methods differ internally in ranking, filtering, weighting, normalization, and input expectations; therefore, the same input library does not imply identical mathematical assumptions.

The intended full score matrix per successful method has **50,063 × 62 = 3,103,906 scores**. All 62 modules must be retained, and cell IDs and module names must match the source. Missing, infinite, and constant scores are assessed before accepting an output. Method-specific limitations and exceptions must be documented rather than hidden.

### Scoring-first workflow

1. Check installation and interface; run a small compatibility test when needed.
2. Score all cells and all 62 original WuImmune-compatible modules without altering module definitions.
3. Validate score dimensions, cell/module identity, missing/non-finite values, and module variability.
4. Save method-specific scores and quality reports only after successful validation.
5. Record measured scoring time, process time, and macOS memory statistics. Installation time remains `NA` unless actually timed.
6. Evaluate biological specificity, AUROC, stability, and interpretability **after** completing the scoring phase.

**Benchmark terminology:** `scoring_seconds` measures the scoring operation inside R; `total_execution_seconds` measures the script's elapsed time; external `/usr/bin/time -l` elapsed time includes process startup/shutdown and may differ. On macOS, `maximum resident set size` and `peak memory footprint` are different metrics. Convert bytes to GiB using `bytes / 1024^3`. Never substitute a tool's estimated intermediate allocation for observed peak memory.

## 9. Scoring methods: actual progress as of 21 October 2026

| Method | Version / implementation | Status | Valid full scores | Measured scoring time | Practical note |
|---|---|---|---|---|---|
| Seurat AddModuleScore | Seurat built-in | **Completed** | 62 × 50,063 | Not separately timed | Simple integration with existing Seurat object; benchmark timing pending |
| UCell | 2.16.0 | **Completed** | 62 × 50,063 | **196.95 s** | Single-cell rank-based scoring |
| AUCell | 1.34.0 | **Completed** | 62 × 50,063 | **97.27 s** | 101 batches of 500 cells; 5% ranking threshold |
| JASMINE | Authors' R source, 11 Oct 2021 | **Completed, implementation validation pending** | 62 × 50,063 | **3,195.19 s (~53 min 15 s)** | Manual source preparation; optimized computation needs reference cross-check |
| VAM | 1.1.0 | **Paused / skipped** | No | — | `vamForSeurat` produced all-NA results; direct `vam` worked on one test module |
| SCSE (Single-Cell Signature Explorer) | Standalone implementation | **Skipped** | No | — | Additional standalone Go workflow and input/UMI requirements did not fit the current common pipeline |
| VISION | 3.0.2 | **Completed** | 62 × 50,063 | **10.09 s** | Lowered signature detection threshold to retain `Th2_module` |
| GSVA | 2.6.12 | **Full run in progress** | Not yet confirmed | Not yet measured | Gaussian sparse GSVA on all cells; prolonged ECDF computation |
| ANS | Not established | **Deferred** | No | — | Implementation and requirements to review later |
| singscore | Not established | **Not yet run** | No | — | In original project plan; no verified full benchmark |

**Interpretation:** JASMINE's approximately 58-minute recollection should be corrected using the measured log: **3,195.19 seconds for scoring (53.25 minutes)** and **3,266.37 seconds for the complete R process (54.44 minutes)**. Neither measurement is exactly 58 minutes. The reason VAM was paused was **invalid scoring output**, not merely warning messages; its installation/build warnings and the observed NA failure should be documented separately. SCSE was skipped because of its additional implementation/input requirements.

### 9.1 AddModuleScore — Script 11

- Script: `scripts/11_score_WuImmune_AddModuleScore.R`
- Uses Seurat's built-in `AddModuleScore()`; no separate scoring package.
- Successful output: `results/WuImmune_AddModuleScore_scores.csv`, `results/WuImmune_AddModuleScore_scores.rds`, `data/WuImmune_AddModuleScore_scored.rds`.
- Full scoring completed; **a directly comparable timed runtime and peak-memory benchmark have not been established**. Do not invent these measurements.

### 9.2 UCell — Script 12

- Script: `scripts/12_score_WuImmune_UCell.R`
- Install: `BiocManager::install("UCell", ask = FALSE, update = FALSE)`.
- Version: **2.16.0**. Scored all **62 × 50,063** combinations with **zero NA**.
- Measured scoring: **196.95 s**; complete R process: **269.18 s**.
- macOS maximum resident set size: **1,990,639,616 bytes** (~1.85 GiB); peak footprint: **6,882,411,968 bytes** (~6.41 GiB).
- Dedicated single-cell rank-based method; note the method's ranking and implementation settings in the scoring script.

### 9.3 AUCell — Script 13

- Script: `scripts/13_score_WuImmune_AUCell.R`
- Install: `BiocManager::install("AUCell", ask = FALSE, update = FALSE)`.
- Version: **1.34.0**. All **62 × 50,063** scores produced, **zero NA**.
- **101 batches** of up to **500 cells**, `auc_max_rank = 1487` (~5% of 29,733 genes).
- Ranking: **29.19 s**; AUC calculation: **60.69 s**; measured scoring operation: **97.27 s**; total execution: **170.73 s**.
- Maximum resident set size: **2,051,719,168 bytes** (~1.911 GiB); peak footprint: **5,427,327,168 bytes** (~5.055 GiB).
- Benchmark: `results/benchmark_AUCell.csv`. Installation time was not measured.

### 9.4 JASMINE — Script 14

- Script: `scripts/14_score_WuImmune_JASMINE.R`; compatibility test: `scripts/14a_test_WuImmune_JASMINE.R`.
- Authors' source: `https://github.com/NNoureen/JASMINE`.
- Source file stored at `external/JASMINE/JASMINE_V1_11October2021.r`.
- Download example:

  ```bash
  mkdir -p external/JASMINE
  curl -L https://raw.githubusercontent.com/NNoureen/JASMINE/main/JASMINE_V1_11October2021.r -o external/JASMINE/JASMINE_V1_11October2021.r
  ```

- Source-loading issue: an unguarded example call on line 25 (`Result = JASMINE(data,genes,method =c('oddsratio','likelihood'))`) was commented out so sourcing did not execute an example. This does **not** itself change the scoring formula.
- Required manual source loading and dependencies (including `stringr` and `GSA`). Compared with package-manager installations, setup was more demanding.
- An optimized rank/odds-ratio batch workflow with a safeguard for constant-value normalization completed **62 × 50,063** scores with **zero NA**. **Numerical agreement with the original authors' function on a controlled subset still requires verification** before using the optimized scores as fully validated reference-method results.
- Measured scoring: **3,195.19 s = 53 min 15.19 s**. Total process: **3,266.37 s = 54 min 26.37 s**.
- Maximum resident set size: **2,001,649,664 bytes** (~1.86 GiB); peak footprint: **5,025,691,072 bytes** (~4.68 GiB).
- Avoid independently normalizing batches if the intended method's normalization depends on the whole population of cells.

### 9.5 VAM — Script 15 (paused)

- Version **1.1.0**; attempted using `vamForSeurat` on the WuImmune object.
- The Seurat wrapper produced **3,103,906 NA scores** (all 62 modules × 50,063 cells), including when `gamma = FALSE`.
- A direct `VAM::vam` call for one module produced finite scores, suggesting a wrapper or workflow issue, but the cause has **not been confirmed**.
- Diagnostic output: `results/WuImmune_VAM_diagnostics.csv` and the run log.
- **Decision:** skip/hold VAM for the current scoring comparison; do not report it as a successful benchmark and do not interpret its all-NA matrix as biological results. Installation or runtime warnings are distinct from the confirmed score-validation failure.

### 9.6 SCSE — skipped because of requirements

Single-Cell Signature Explorer (SCSE) was reviewed but **not executed** in the common R/Seurat scoring benchmark. Its standalone Go implementation and different UMI/input workflow would require additional preparation and reduce direct workflow comparability. This is a **practical exclusion**, not evidence that SCSE performs poorly. No runtime, memory, or biological result was measured.

### 9.7 VISION — Script 16

- Script: `scripts/16_score_WuImmune_VISION.R`.
- Installed version **3.0.2** using:

  ```r
  remotes::install_github("YosefLab/VISION", dependencies = NA, upgrade = "never")
  ```

- GitHub/source compilation produced warnings during installation, but the package installed and the 100-cell/one-module test succeeded with finite scores.
- Built **62 weighted signatures** with unit gene weights; `min_signature_genes = 3`, `sig_norm_method = NULL`, `sig_gene_importance = TRUE`.
- Initially `sig_gene_threshold = 0.01` retained only **61** modules, excluding `Th2_module` (`IL4`, `IL5`, `IL13`, `GATA3`). The full successful run used **`sig_gene_threshold = 0`**, retaining all **62** modules. The initial VISION object reported its own 0.1% gene-detection filter, so this change should **not** be described as disabling every internal filter.
- Full results: **50,063 cells × 62 modules**, **zero missing**, **zero non-finite**, **zero constant-score modules**; range **−0.4310203 to 10.2924**. Negative values are valid.
- Scoring: **10.09 s**; R script elapsed: **19 s**; external wall time: **21.38 s**.
- Maximum resident set size: **2,362,179,584 bytes** (~2.20 GiB); peak footprint: **7,466,237,312 bytes** (~6.95 GiB).
- Outputs: `results/WuImmune_VISION_scores.csv`, `.rds`, `results/WuImmune_VISION_quality_report.csv`, `results/benchmark_VISION.csv`, `results/WuImmune_VISION_run_log.txt`.
- **Reproducibility correction:** both Script 16's benchmark-writing code and the saved benchmark CSV must show **`sig_gene_threshold = 0`**, not the older `0.01`. The benchmark was initially printed with the stale `0.01` value even after the successful full run; verify the correction has actually been saved.
- The common Seurat log-normalized RNA layer was used, while VISION's internal processing has its own conventions. This input choice should be noted in the methods section and, if necessary, revisited in a sensitivity analysis.

### 9.8 GSVA — Script 17 (running, not completed)

- Version **2.6.12**, installed from Bioconductor with:

  ```r
  BiocManager::install("GSVA", ask = FALSE, update = FALSE)
  ```

- `GSVA::gsvaParam()` is available. The test on **100 cells** using `kcdf = "Gaussian"`, `sparse = TRUE`, `minSize = 1` produced **58 modules × 100 cells**, zero missing and zero non-finite scores, in **0.62 s**. Four signatures were filtered in the small test.
- A detection-based diagnostic found at least two variably detected genes for **all 62 modules across the full dataset**. This was encouraging but did not guarantee full GSVA retention.
- Full script: `scripts/17_score_WuImmune_GSVA.R`.
- Full-run settings: normalized RNA `data` layer; **29,733 genes, 50,063 cells, 62 modules**; `kcdf = "Gaussian"`, `sparse = TRUE`, `minSize = 1`, `maxSize = Inf`.
- At the last observed output, GSVA had reached **row-wise Gaussian-kernel ECDF estimation** and reported splitting a large intermediate calculation into two chunks, including a **7.200 GiB** estimate. It reported filtering **4,026 constant rows** and **1,731 constant-nonzero rows**.
- A process check at **1 h 36 min 28 s** showed the actual R process (PID 8000) using approximately **98.4% CPU**, consistent with ongoing computation rather than a confirmed freeze. This PID is historical and will change on reruns.
- **Status: still running at last observation.** No final GSVA scores, elapsed benchmark, memory peak, or completed status should be claimed until the script finishes and all **62 × 50,063** scores pass validation.
- Do not assume the full run will be as fast as the 100-cell test; GSVA's ECDF calculations depend on the full cell collection. Do not split the full analysis into independent scoring batches without assessing the effect on the GSVA estimates.

### 9.9 Deferred methods

- **ANS:** implementation and special requirements to be reviewed later; not installed, scored, or benchmarked in the confirmed record.
- **singscore:** listed in the original project plan; no confirmed full WuImmune run yet.
- **Other proposed methods:** assess scientific relevance, compatibility, installation difficulty, and resource requirements before adding them to the comparison.

## 10. Benchmark summary and interpretation

The values below are **measured results from completed scoring runs**, not estimates. The methods differ algorithmically, and runtime comparisons do not establish biological accuracy.

| Method | Scoring seconds | R total seconds | Max resident (GiB) | Peak footprint (GiB) | Notes |
|---|---:|---:|---:|---:|---|
| AddModuleScore | — | — | — | — | Scores completed; timed benchmark pending |
| UCell | 196.95 | 269.18 | 1.85 | 6.41 | Completed |
| AUCell | 97.27 | 170.73 | 1.911 | 5.055 | Completed |
| JASMINE | 3,195.19 | 3,266.37 | 1.86 | 4.68 | Optimized implementation; original-function validation pending |
| VISION | 10.09 | 19.00 | 2.20 | 6.95 | Completed; `sig_gene_threshold = 0` |
| VAM | — | — | — | — | Invalid all-NA wrapper output; skipped |
| SCSE | — | — | — | — | Not run; requirements incompatible with current workflow |
| GSVA | — | — | — | — | Full run in progress at last check |

For complete provenance, consult each `results/benchmark_<METHOD>.csv` and its matching execution log. **Installation seconds are not known** for these methods unless separately measured. Installation difficulty is a qualitative assessment of this project's experience, not a measured performance outcome.

Example macOS execution command:

```bash
/usr/bin/time -l Rscript scripts/17_score_WuImmune_GSVA.R 2>&1 | tee results/WuImmune_GSVA_run_log.txt
```

**Important:** `tee` saves the displayed output but can mask a failing pipeline's exit code in some shells unless `pipefail` is enabled. Verify the final summary and expected output files before marking a method completed.

## 11. Updated project structure (selected files)

```text
Thesis-project/
├── data/
│   ├── WuImmune.RData
│   ├── WuImmune_reclustered.rds
│   ├── ICI_62_modules_annotation_references.xlsx
│   ├── WuImmune_62_modules_available.rds
│   ├── module_list_clean.rds                 # Initial dataset only
│   └── individual_overlap_modules.rds       # Experimental; not benchmark input
├── scripts/
│   ├── 01_explore_obj_small.R
│   ├── 02_explore_62_modules.R
│   ├── 03_check_missing_module_genes.R
│   ├── 04_check_module_overlap.R
│   ├── 05_create_individual_overlap_modules.R
│   ├── 06_explore_WuImmune.R
│   ├── 07_recluster_WuImmune.R
│   ├── 11_score_WuImmune_AddModuleScore.R
│   ├── 12_score_WuImmune_UCell.R
│   ├── 13_score_WuImmune_AUCell.R
│   ├── 14_score_WuImmune_JASMINE.R
│   ├── 14a_test_WuImmune_JASMINE.R
│   ├── 15_score_WuImmune_VAM.R              # Attempted; paused
│   ├── 16_score_WuImmune_VISION.R
│   └── 17_score_WuImmune_GSVA.R            # Full run in progress
├── external/
│   └── JASMINE/
│       └── JASMINE_V1_11October2021.r
├── results/
│   ├── WuImmune_AddModuleScore_scores.csv
│   ├── WuImmune_UCell_scores.csv
│   ├── WuImmune_AUCell_scores.csv
│   ├── WuImmune_JASMINE_scores.csv
│   ├── WuImmune_VISION_scores.csv
│   ├── WuImmune_VISION_quality_report.csv
│   ├── WuImmune_VAM_diagnostics.csv
│   ├── benchmark_AUCell.csv
│   ├── benchmark_VISION.csv
│   └── WuImmune_GSVA_run_log.txt            # In progress
├── figures/
│   ├── WuImmune_elbow_plot.png
│   ├── WuImmune_umap_major.png
│   ├── WuImmune_umap_minor.png
│   └── WuImmune_umap_clusters.png
└── README.md
```

The tree is a **selected inventory**, not an assertion that every optional filename exists. In particular, GSVA score and benchmark files are created only if full validation succeeds. Other preliminary scripts, figures, and reports may also be present.

## 12. Work progress and next actions

| Task | Status |
|---|---|
| Explore initial Seurat object and module library | Completed |
| Check missing genes in initial dataset | Completed |
| Assess gene overlap and experimental non-overlapping representation | Completed exploratory work |
| Explore and recluster WuImmune | Completed |
| Prepare original 62 modules for WuImmune | Completed |
| Score AddModuleScore, UCell, AUCell | Completed |
| Score JASMINE | Completed; optimized-vs-original validation pending |
| Score VISION | Completed; verify benchmark threshold correction |
| Diagnose VAM | Attempted; paused because of invalid scores |
| Assess SCSE | Skipped because of implementation/input requirements |
| Score GSVA | Full run in progress at last observation |
| Evaluate singscore and ANS | Pending / deferred |
| Review marker coverage and module redundancy | Overlap assessed; marker coverage review pending |
| Evaluate biological specificity, AUROC, stability | Pending until scoring comparisons are ready |
| Build module-score reference atlas | Planned |
| Explainable ML (random forest, XGBoost, regularized logistic regression, SHAP) | Planned; primarily Mahnoor |
| Cross-dataset validation (PBMCpedia, RA, ICI-induced arthritis) | Planned; shared |

**Immediate next action:** wait for the current GSVA process to finish or report an error; review the final log and memory data. If GSVA cannot complete with available resources, document that as a computational limitation rather than recording an invented benchmark. Separately verify JASMINE's optimized scores against the original function and confirm VISION's saved threshold field is `0`.

## 13. Software, reproducibility, and limitations

- Environment: **macOS on Apple Silicon**, **R 4.6.1**, **Seurat v5**, Visual Studio Code, Bioconductor packages as documented above.
- Run all commands from the repository root (`Thesis-project`), using **relative paths**.
- Preserve the original 62 module definitions and record dataset-specific gene availability.
- Preserve the original cell annotations separately from computational clustering. WuImmune reclustering produced **27 clusters**, not 27 experimentally confirmed cell types.
- Do not treat a method as biologically validated merely because its scores are finite. Biological specificity, AUROC, and stability remain separate analyses.
- Document potential circularity when gene markers used in a module overlap with markers used to define reference labels.
- Treat overlapping module genes as a possible source of correlated scores and reduced feature independence, not automatically an error.
- Preserve method-specific score scales; do not assume all methods produce scores on [0, 1].
- Record installation and usability limitations separately from runtime and memory results.
- Keep sensitive datasets, raw expression objects, and derived results within the authorized research environment; do not publish restricted data or patient information.

## 14. Reference

Wu, S. Z., et al. (2021). A single-cell and spatially resolved atlas of human breast cancers. *Nature Genetics*, 53, 1334–1347. https://doi.org/10.1038/s41588-021-00911-1

Additional biological and module-specific references are recorded in `data/ICI_62_modules_annotation_references.xlsx` and the thesis project plan.

---

**README status:** Updated **21 October 2026** using the completed method logs and the most recent GSVA progress reported. Update the GSVA section and benchmark table after a validated final run; do not change its status merely because the process is consuming CPU.

## Gene Module Scoring and Method Comparison

Six gene-module scoring methods were evaluated on the WuImmune single-cell RNA-seq dataset (**50,063 cells and 62 immune gene modules**):

- **AddModuleScore**
- **UCell**
- **AUCell**
- **JASMINE** (custom optimized implementation)
- **VISION**
- **GSVA**

### Evaluation Approach

The methods were compared using three criteria:

1. **Computational performance:** Scoring runtime, peak memory usage, and practical installation considerations were evaluated.
2. **Biological performance:** AUROC was calculated for 10 selected immune identity modules against existing WuImmune cell-type annotations to assess how well each method distinguished relevant immune-cell populations.
3. **Method agreement:** Spearman rank correlations were calculated across all 62 modules and 50,063 cells for all 15 method pairs (930 correlations), assessing similarity in cell rankings without requiring cell-type labels.

### Key Findings

| Method | Mean AUROC (10 modules) | Scoring time |
|---|---:|---:|
| VISION | **0.8926** | **10.09 s** |
| AddModuleScore | 0.8918 | 18.30 s |
| UCell | 0.8831 | 196.95 s |
| AUCell | 0.8824 | 97.27 s |
| GSVA | 0.8764 | 9,965.57 s |
| JASMINE | 0.8059 | 3,195.19 s |

The highest method agreement was observed between **AddModuleScore and VISION** (mean Spearman ρ = 0.9628), followed by **UCell and AUCell** (ρ = 0.9369).

### Preliminary Method Selection

**VISION and AddModuleScore** emerged as the strongest candidates based on biological discrimination and computational efficiency. **UCell** was retained as a complementary rank-based method for further evaluation.

These findings support method shortlisting rather than establishing a universally best scoring algorithm. AUROC measures agreement with existing annotations, and high inter-method correlation does not necessarily indicate biological accuracy. The custom JASMINE implementation requires further validation.

The selected methods and their saved module scores can be forwarded for downstream analysis and validation.



## Analysis Workflow and Findings

Last updated: 2 December 2026

### 1. Research Objective

The objective of this analysis is to develop and evaluate an explainable gene module-based framework for single-cell immune profiling.

The analysis investigates whether curated immune gene modules can capture:

- Immune cell identity.
- Functional cell states.
- Shared biological programs.
- Consistent biological signals across different gene module scoring methods.
- Interpretable features for downstream machine learning applications.

The workflow progressively evaluates dataset quality, scoring performance, methodological agreement, biological specificity, module composition, and gene-level contributions.

---

### 2. Initial Dataset and Gene Module Exploration

**Scripts:** 01–06

#### Analysis performed

- Explored the initial single-cell datasets.
- Examined the structure of the 62 curated immune gene modules.
- Checked the availability of module genes in the expression dataset.
- Investigated gene overlap between modules.
- Examined available cell annotations and dataset metadata.

#### Findings

- The gene modules represent different aspects of immune cell identity and function.
- Several modules share genes, indicating potential biological relationships and redundancy.
- Overlapping genes were retained because the same gene can participate in multiple biological programs.

#### Outcome

The WuImmune dataset was selected for subsequent module scoring and methodological evaluation.

---

### 3. WuImmune Dataset Preparation and Reclustering

**Script:** 07

#### Analysis performed

The WuImmune dataset was prepared using Seurat.

The preprocessing workflow included:

1. Loading the original dataset.
2. Log-normalization of gene expression.
3. Identification of 3,000 highly variable genes.
4. Scaling of variable genes.
5. Principal component analysis (PCA).
6. Nearest-neighbor graph construction.
7. Cell clustering.
8. UMAP visualization.

The original cell annotations and patient identifiers were preserved.

#### Dataset characteristics

| Characteristic | Value |
|---|---:|
| Total cells | 50,063 |
| Total genes | 29,733 |
| Patients | 26 |
| Major cell types | 4 |
| Minor cell types | 12 |
| Detailed cell subsets | 28 |
| Gene modules | 62 |

The 3,000 highly variable genes were used for dimensionality reduction, not as the complete gene universe for module scoring.

#### Outcome

A common preprocessed dataset was established for evaluating the gene module scoring methods.

**Main output:**

`data/WuImmune_reclustered.rds`

---

### 4. Gene Module Preparation and Coverage

**Scripts:** 08–10

#### Analysis performed

- Examined the original module structure.
- Checked module gene availability in WuImmune.
- Removed unavailable genes.
- Prepared individual gene lists for all 62 modules.
- Retained biologically meaningful gene overlap between modules.

#### Findings

- All 62 modules were retained.
- Three unavailable genes were removed during module preparation.
- The resulting module library contains 474 gene entries.
- These entries represent 324 unique genes.

#### Outcome

A common gene module library was established for all scoring methods.

**Main output:**

`data/WuImmune_62_modules_available.rds`

---

### 5. Gene Module Scoring

**Scripts:** 11–17 and 24–26

#### Analysis performed

Nine gene module scoring methods were successfully implemented and evaluated.

| Method | Primary methodological group |
|---|---|
| AddModuleScore | Expression-based |
| UCell | Rank-based |
| AUCell | Rank-based |
| JASMINE | Hybrid |
| VISION | Expression-based |
| GSVA | Enrichment-based |
| singscore | Rank-based |
| MeanExpr | Expression-based |
| ssGSEA | Enrichment-based |

All nine methods used the same log-normalized expression dataset as their common starting input.

Method-specific ranking, enrichment, background correction, and other transformations were applied according to the implemented scoring procedures.

The methodological groups represent the primary scoring principles used in this study. They are not necessarily mutually exclusive descriptions of the algorithms.

#### Findings

Each method generated:

- 50,063 cell-level observations.
- 62 module scores per cell.
- 3,103,906 module scores per method.

Across all nine methods, a total of 27,935,154 module scores were generated.

VAM was attempted but was not included in the final nine-method comparison because its implementation was unsuccessful in the current workflow.

#### Outcome

Nine comparable cell-by-module score matrices were established.

**Main output pattern:**

`results/WuImmune_<METHOD>_scores.rds`

`results/WuImmune_<METHOD>_scores.csv`

---

### 6. Computational Performance Evaluation

**Script:** 19 and individual scoring scripts

#### Analysis performed

The computational runtime of the scoring methods was recorded during their implementation.

#### Recorded runtimes

| Method | Runtime (seconds) |
|---|---:|
| MeanExpr | 5.86 |
| VISION | 10.09 |
| AddModuleScore | 18.30 |
| AUCell | 97.27 |
| singscore | 165.52 |
| ssGSEA | 179.80 |
| UCell | 196.95 |
| JASMINE | 3,195.19 |
| GSVA | 9,965.57 |

#### Findings

- MeanExpr, VISION, and AddModuleScore had relatively short recorded runtimes.
- JASMINE and GSVA required substantially longer computation.
- Computational efficiency varied considerably between methods.

These runtimes describe the implemented workflows and are not necessarily universal performance characteristics of the algorithms.

#### Outcome

Computational efficiency was identified as an additional criterion for selecting methods for downstream applications.

---

### 7. Initial Biological Performance Evaluation

**Scripts:** 20–21

#### Analysis performed

An initial biological evaluation was conducted using six scoring methods and ten selected immune identity modules.

The area under the receiver operating characteristic curve (AUROC) was used to evaluate how well module scores distinguished corresponding annotated cell populations from other cells.

#### Findings

| Method | Mean AUROC |
|---|---:|
| VISION | 0.8926 |
| AddModuleScore | 0.8918 |
| UCell | 0.8831 |
| AUCell | 0.8824 |
| GSVA | 0.8764 |
| JASMINE | 0.8059 |

- VISION and AddModuleScore showed the highest mean AUROC values in this initial evaluation.
- Most evaluated methods demonstrated good discrimination for the selected identity modules.
- JASMINE showed comparatively lower mean AUROC.

#### Interpretation

The results suggest that curated immune identity modules can capture information relevant to annotated immune cell populations.

However, this evaluation used selected modules and six methods rather than all 62 modules and nine methods.

The existing cell annotations were used as reference labels, so this does not constitute independent biological validation.

#### Outcome

The initial AUROC evaluation motivated a broader investigation of agreement between scoring methods.

---

### 8. Initial Method Agreement Analysis

**Scripts:** 22–23

#### Analysis performed

Initial correlation analyses were conducted to investigate whether different scoring methods produced similar module activity patterns.

The analyses included:

- Spearman correlation across the full dataset.
- Spearman and Pearson correlation within selected cell populations.
- Investigation of module-specific differences between methods.

#### Findings

The initial analysis indicated that several scoring methods produced similar module activity patterns.

However, agreement was not uniform across all modules and cell populations.

#### Outcome

The analysis was expanded from six methods to nine methods to provide a more comprehensive methodological comparison.

---

### 9. Validation of the Nine Scoring Matrices

**Script:** 27

#### Analysis performed

All nine scoring matrices were checked for:

- Correct number of cells.
- Correct number of modules.
- Consistent cell identifiers.
- Consistent module identifiers.
- Missing values.
- Non-finite values.
- Constant module scores.

#### Findings

All nine scoring matrices passed the structural validation checks.

Each method contained scores for the same 50,063 cells and 62 modules.

#### Outcome

The nine scoring matrices were considered structurally suitable for comparative analysis.

Structural validation does not establish biological accuracy or independently validate every scoring algorithm.

---

### 10. Comprehensive Nine-Method Correlation Analysis

**Script:** 28

#### Research question

How consistently do different gene module scoring methods describe module activity across individual cells?

#### Analysis performed

For each of the 62 modules:

1. Extracted the cell-level scores from all nine methods.
2. Calculated pairwise Spearman correlations.
3. Calculated pairwise Pearson correlations.
4. Calculated the mean correlation across the 62 modules.
5. Calculated the standard deviation of correlations across modules.

Spearman correlation measures similarity in the ranking of cells according to their module scores.

Pearson correlation measures linear association between the numerical module scores.

The standard deviation measures how much the correlation between two methods varies across the 62 modules.

#### Cell populations evaluated

| Population | Number of cells |
|---|---:|
| All cells | 50,063 |
| B cells | 3,128 |
| T-cell annotation group | 34,749 |
| CD4 T cells | 18,956 |
| Myeloid cells | 9,142 |
| NK cells | 1,835 |

The broad T-cell annotation group follows the original dataset annotations and includes NK and NKT populations.

Existing module scores were subsetted for population-specific analyses. Module scoring was not repeated separately within each population.

#### Analysis scale

- Nine scoring methods.
- 36 unique method pairs.
- 62 gene modules.
- Six cell populations.
- Two correlation metrics.
- 26,784 individual correlation calculations.

No undefined correlations were observed.

#### Overall findings

| Population | Mean Spearman | Mean Pearson |
|---|---:|---:|
| All cells | 0.8518 | 0.8790 |
| B cells | 0.8095 | 0.8589 |
| T-cell annotation group | 0.8160 | 0.8568 |
| CD4 T cells | 0.8013 | 0.8536 |
| Myeloid cells | 0.7782 | 0.8099 |
| NK cells | 0.8158 | 0.8532 |

#### Highest and lowest agreement across all cells

| Metric | Method pair | Mean correlation |
|---|---|---:|
| Highest Spearman | VISION and singscore | 0.9889 |
| Highest Pearson | VISION and MeanExpr | 0.9895 |
| Lowest Spearman | JASMINE and GSVA | 0.6084 |
| Lowest Pearson | JASMINE and GSVA | 0.6188 |

#### Module-level variability

| Population | Average Spearman SD | Average Pearson SD |
|---|---:|---:|
| All cells | 0.1099 | 0.0788 |
| B cells | 0.1606 | 0.1134 |
| T-cell annotation group | 0.1511 | 0.1047 |
| CD4 T cells | 0.1595 | 0.1064 |
| Myeloid cells | 0.1470 | 0.0974 |
| NK cells | 0.1463 | 0.1045 |

#### Main findings

- Overall agreement between scoring methods was relatively high.
- Pearson agreement was higher than Spearman agreement in all evaluated populations.
- Agreement decreased when analyses were restricted to individual cell populations.
- Myeloid cells showed the lowest overall mean agreement.
- B cells showed the highest average variability in agreement across modules.
- JASMINE showed comparatively variable agreement with several other methods.

#### Interpretation

Different scoring methods frequently capture similar biological patterns, but their agreement depends on the module and cell population being evaluated.

Reduced variation within individual cell populations and differences in scoring principles may contribute to the observed patterns.

These are possible explanations rather than experimentally established causes.

#### Outcome

The results motivated an investigation of whether methods with similar scoring principles agree more strongly.

**Output directories:**

- `results/nine_methods/`
- `figures/nine_methods/`

---

### 11. Methodological Group Comparison

**Script:** 29

#### Research question

Do scoring methods belonging to the same methodological group show stronger agreement than methods belonging to different groups?

#### Analysis performed

The nine methods were divided into four study-specific methodological groups:

- Expression-based: AddModuleScore, VISION, MeanExpr.
- Rank-based: UCell, AUCell, singscore.
- Hybrid: JASMINE.
- Enrichment-based: GSVA, ssGSEA.

The 36 unique method pairs were divided into:

- Seven same-group pairs.
- 29 different-group pairs.

Mean correlations and standard deviations were compared between these groups.

Hierarchical clustering was also performed using correlation-based distances and average linkage.

#### Findings across all cells

| Comparison | Mean Spearman | Mean Pearson |
|---|---:|---:|
| Same methodological group | 0.8958 | 0.9440 |
| Different methodological groups | 0.8412 | 0.8633 |

#### Population-specific findings

| Population | Same-group Spearman | Different-group Spearman | Same-group Pearson | Different-group Pearson |
|---|---:|---:|---:|---:|
| All cells | 0.8958 | 0.8412 | 0.9440 | 0.8633 |
| B cells | 0.8533 | 0.7989 | 0.9264 | 0.8426 |
| T-cell annotation group | 0.8661 | 0.8040 | 0.9269 | 0.8399 |
| CD4 T cells | 0.8512 | 0.7893 | 0.9234 | 0.8368 |
| Myeloid cells | 0.8403 | 0.7632 | 0.8778 | 0.7935 |
| NK cells | 0.8770 | 0.8010 | 0.9284 | 0.8351 |

#### Main findings

- Same-group method pairs showed higher average agreement in all six populations.
- Same-group pairs also showed lower average variability across modules.
- Hierarchical clustering partially reflected the predefined methodological groups.
- Some methods belonging to different groups nevertheless showed very strong agreement.
- JASMINE remained comparatively distinct from several other methods.

#### Interpretation

The scoring principle appears to be associated with method agreement, but methodological grouping alone does not explain all observed similarities.

The groups are study-specific, and JASMINE is the only member of its group. The comparison is therefore descriptive and should not be interpreted as a balanced statistical comparison of algorithm classes.

#### Outcome

The analysis established a methodological explanation for some agreement patterns and motivated further investigation of individual biological modules.

**Output directories:**

- `results/methodological_groups/`
- `figures/methodological_groups/`

---

### 12. Dataset and Scoring Workflow Standardization

**Script:** 30

#### Analysis performed

A standardized verification workflow was implemented to ensure consistency before further biological and machine learning analyses.

The following were checked:

- Dataset dimensions.
- Normalized gene expression.
- Cell identifiers.
- Patient identifiers.
- Cell annotations.
- Module gene coverage.
- Gene detection frequencies.
- Nine scoring matrices.
- Scoring script availability.
- Current R package versions.

Patient-specific cell counts and cell-type distributions were also recorded.

#### Findings

| Verification | Status |
|---|---|
| Dataset dimensions | PASS |
| Normalized expression | PASS |
| Patient identifiers and annotations | PASS |
| Saved module gene coverage | PASS |
| Nine scoring matrices | PASS |
| Scoring script availability | PASS |
| Cross-collaborator comparison | PENDING |
| Shared workflow standardization | PENDING |

All nine scoring methods passed the local verification procedure.

All 26 patients and the three annotation levels were retained.

#### Outcome

A locally standardized dataset and scoring workflow were established for subsequent analyses.

Gene detection and coverage results were saved for future investigation of module characteristics.

The coverage check applies to the saved, filtered module library. It does not imply that every gene in the original unfiltered library was available.

**Output directory:**

`results/standardization/`

---

### 13. Quantitative Module Agreement Across Cell Types

**Script:** 31

#### Research question

Do different scoring methods identify the same cell population as having the highest activity for a particular gene module?

This analysis differs from the previous correlation analysis.

The correlation analysis examined agreement in individual cell-level score patterns.

The current analysis examines agreement in the highest-scoring cell population for each module.

#### Analysis performed

For each module, scoring method, and annotation level:

1. Grouped cells according to their annotations.
2. Calculated the mean module score within each cell population.
3. Identified the cell population with the highest mean score.
4. Compared the highest-scoring population across all nine methods.
5. Counted how many methods agreed on the same population.

The analysis was conducted independently at three annotation levels:

- Major: 4 cell populations.
- Minor: 12 cell populations.
- Subset: 28 detailed cell populations.

All three levels represent the same underlying dataset.

#### Agreement categories

| Category | Definition |
|---|---|
| High | All nine methods agree |
| Intermediate | Seven or eight methods agree |
| Lower | Six or fewer methods agree |

#### Analysis scale

- 24,552 cell-population mean module scores.
- 1,674 method-specific highest-scoring population records.
- 186 module-level agreement records across three annotation levels.

#### Findings

| Agreement category | Major | Minor | Subset |
|---|---:|---:|---:|
| High | 43 | 38 | 34 |
| Intermediate | 10 | 13 | 17 |
| Lower | 9 | 11 | 11 |
| Total | 62 | 62 | 62 |

#### Percentage of modules with complete agreement

| Annotation level | Percentage |
|---|---:|
| Major | 69.35% |
| Minor | 61.29% |
| Subset | 54.84% |

#### Percentage of modules with at least seven agreeing methods

| Annotation level | Modules | Percentage |
|---|---:|---:|
| Major | 53/62 | 85.48% |
| Minor | 51/62 | 82.26% |
| Subset | 51/62 | 82.26% |

#### Main findings

- Complete agreement was highest at the major annotation level.
- Complete agreement decreased as annotations became more detailed.
- Most modules showed agreement among at least seven methods at all three annotation levels.
- The minor annotation level was selected as the primary level for subsequent module characterization.

#### Interpretation

Distinguishing detailed cell subsets may be more challenging than distinguishing broad immune populations.

However, the number of possible cell populations also increases with annotation resolution.

Therefore, higher agreement at the major level does not necessarily indicate greater biological accuracy.

The analysis uses cell-weighted population means rather than patient-balanced means.

#### Outcome

All 62 modules were classified into high, intermediate, and lower agreement categories.

**Output directories:**

- `results/module_agreement/`
- `figures/module_agreement/`

---

### 14. Visualization of Cell-Type Agreement

**Script:** 31b

#### Analysis performed

Three categorical heatmaps were generated using the existing Script 31 results.

Each heatmap contains:

- 62 rows representing gene modules.
- Nine columns representing scoring methods.
- Colors representing the highest-scoring cell population.
- Agreement counts indicating how many methods selected the same population.

Separate heatmaps were generated for major, minor, and subset annotations.

No new module scoring or agreement calculations were required.

#### Biologically consistent observations

| Module | Highest-scoring minor population | Agreement |
|---|---|---:|
| CD4 identity | CD4 T cells | 9/9 |
| Naive B cell | Naive B cells | 9/9 |
| C1Q | Macrophages | 9/9 |
| Tissue-resident macrophage | Macrophages | 9/9 |
| Inflammatory monocyte core | Monocytes | 9/9 |
| Proliferating | Cycling T cells | 9/9 |
| Plasma-cell differentiation | Plasmablasts | 9/9 |
| cDC1 identity | DCs | 9/9 |

#### Observations requiring further investigation

| Module | Highest-scoring minor population | Agreement |
|---|---|---:|
| Memory B cell | Plasmablasts | 9/9 |
| Class switch | Plasmablasts | 9/9 |
| Activated B cell | NK cells | 9/9 |
| CD8 identity | NKT cells | 9/9 |
| Cytotoxic | NKT cells | 9/9 |
| Treg | Cycling T cells | 9/9 |
| GC light zone | DCs | 7/9 |
| IFN-responsive B | DCs | 4/9 |

At the detailed subset level, all nine methods identified the FOXP3 Treg population as highest scoring for the Treg module.

This illustrates how annotation resolution can influence biological interpretation.

#### Main finding

High agreement between scoring methods does not necessarily indicate cell-type specificity.

Multiple methods may consistently identify the same unexpected population because of:

- Shared biological programs.
- Expression of individual highly influential genes.
- Gene overlap between modules.
- Differences in annotation resolution.
- Method-specific scoring characteristics.

These possible explanations require further investigation.

#### Outcome

The heatmaps identified specific modules for biological characterization and future gene-level contribution analysis.

---

### 15. Provisional Biological Classification of Gene Modules

**Script:** 32

#### Research question

Does agreement between scoring methods depend on the biological function represented by a gene module?

#### Analysis performed

All 62 modules were provisionally assigned to one of three primary biological categories:

1. Cell identity/subtype.
2. Functional cell state.
3. Shared biological program.

The classification was combined with agreement results from all three annotation levels.

#### Classification results

| Biological category | Modules | Percentage |
|---|---:|---:|
| Cell identity/subtype | 17 | 27.42% |
| Functional cell state | 24 | 38.71% |
| Shared biological program | 21 | 33.87% |
| Total | 62 | 100% |

#### Minor-level agreement by biological category

| Biological category | High | Intermediate | Lower | Total |
|---|---:|---:|---:|---:|
| Cell identity/subtype | 12 | 3 | 2 | 17 |
| Functional cell state | 11 | 7 | 6 | 24 |
| Shared biological program | 15 | 3 | 3 | 21 |
| Total | 38 | 13 | 11 | 62 |

#### Percentage agreement within each biological category

| Biological category | High | Intermediate | Lower |
|---|---:|---:|---:|
| Cell identity/subtype | 70.59% | 17.65% | 11.76% |
| Functional cell state | 45.83% | 29.17% | 25.00% |
| Shared biological program | 71.43% | 14.29% | 14.29% |

#### Main findings

- Shared biological programs showed the highest proportion of complete agreement.
- Cell-identity modules showed a very similar proportion of complete agreement.
- Functional-state modules showed a lower proportion of complete agreement.
- Twelve modules were flagged for priority biological investigation.

#### Interpretation

Functional-state modules may capture more heterogeneous or context-dependent biological activity than identity modules.

However, the current classification is provisional, and no statistical significance testing has been performed.

Some modules may represent both cell identity and functional state.

The final biological classification requires manual gene-level assessment and literature support.

#### Outcome

An initial biological framework was established for investigating differences in module agreement.

**Output directory:**

`results/biological_classification/`

---

### 16. Module Size and Gene Composition

**Script:** 32

#### Analysis performed

The number of genes in each module was calculated to investigate differences in module composition.

#### Findings

| Characteristic | Value |
|---|---:|
| Total modules | 62 |
| Total gene entries | 474 |
| Unique genes | 324 |
| Minimum module size | 3 |
| Maximum module size | 28 |
| Mean module size | 7.65 |
| Median module size | 6.5 |

#### Interpretation

The modules vary considerably in size.

Smaller modules may be particularly sensitive to individual gene contributions because removing one gene represents a larger proportion of their composition.

For example:

- Removing one gene from a three-gene module removes 33.33% of its genes.
- Removing one gene from a 28-gene module removes 3.57% of its genes.

Whether smaller modules actually show lower agreement or greater score sensitivity remains to be evaluated.

#### Outcome

Module size was identified as an important characteristic for the upcoming robustness and leave-one-gene-out analyses.

---

### 17. Gene Overlap and Potential Module Redundancy

**Script:** 32

#### Research question

Do different modules share genes that may contribute to similar or unexpected biological activity patterns?

#### Analysis performed

All unique module pairs were compared.

Jaccard similarity was calculated as:

Jaccard similarity = Number of shared genes / Number of unique genes in both modules

A value of zero indicates no shared genes.

A value of one indicates identical gene sets.

An exploratory Jaccard threshold of 0.25 was used to identify module pairs for further review.

#### Findings

| Characteristic | Value |
|---|---:|
| Possible module pairs | 1,891 |
| Pairs sharing at least one gene | 116 |
| Pairs with Jaccard similarity >= 0.25 | 23 |

#### Strongest module overlaps

| Module 1 | Module 2 | Shared genes | Jaccard similarity |
|---|---|---:|---:|
| IFN high DC | IFN responsive B | 5 | 0.8333 |
| pDC identity | pDC IFN producer | 5 | 0.8333 |
| IFN high DC | IFN stimulated lymphocyte | 5 | 0.7143 |
| Antigen cross-presentation | cDC1 identity | 4 | 0.5714 |
| IFN responsive B | IFN stimulated lymphocyte | 4 | 0.5714 |
| Activated migratory DC | LAMP3 DC | 5 | 0.5556 |

#### Example: Interferon-related module overlap

The IFN-high DC and IFN-responsive B modules share:

- IFIT3
- ISG15
- MX1
- IRF7
- STAT1

All five genes in the IFN-responsive B module are also present in the IFN-high DC module.

This suggests that these modules may capture a shared interferon response rather than exclusively cell-type-specific activity.

#### Example: pDC module overlap

The pDC identity and pDC IFN producer modules share:

- IL3RA
- CLEC4C
- TCF4
- IRF7
- GZMB

This substantial overlap may contribute to similar activity patterns between the two modules.

#### Interpretation

Gene overlap provides a possible biological explanation for similarities between certain modules.

However, gene overlap alone does not establish functional redundancy.

The relationship between gene overlap, score correlation, cell-type specificity, and agreement requires further evaluation.

#### Outcome

Potentially redundant modules and shared biological programs were identified for subsequent analysis.

---

### 18. Overall Findings to Date

The completed analyses provide the following preliminary findings:

1. All nine scoring methods were successfully applied to a common dataset containing 50,063 cells and 62 immune gene modules.

2. Most scoring methods showed relatively strong agreement in cell-level module activity patterns.

3. VISION, singscore, MeanExpr, and AddModuleScore demonstrated strong agreement in several comparisons.

4. JASMINE and GSVA showed comparatively lower agreement with each other.

5. Methods belonging to the same methodological group generally showed stronger agreement than methods belonging to different groups.

6. Method agreement varied between cell populations, with myeloid cells showing the lowest overall mean correlation.

7. At the minor annotation level, 38 of the 62 modules showed complete agreement across all nine methods.

8. At least seven methods agreed for 51 of the 62 modules at the minor annotation level.

9. Complete agreement decreased as cell annotations became more detailed.

10. High agreement did not always correspond to the expected biological cell population.

11. Cell-identity modules and shared biological programs showed higher proportions of complete agreement than functional-state modules under the provisional classification.

12. Several modules showed substantial gene overlap, particularly interferon-related and dendritic-cell-related modules.

13. Individual gene contributions, gene detection frequency, and module composition may help explain unexpected module activity patterns.

The final point remains a hypothesis requiring further analysis.

---

### 19. Current Analysis Status

| Analysis | Script | Status |
|---|---|---|
| Dataset exploration | 01–06 | Completed |
| Dataset preprocessing | 07 | Completed |
| Module preparation | 08–10 | Completed |
| Module scoring | 11–17, 24–26 | Nine methods completed |
| Computational comparison | 19 | Initial analysis completed |
| Biological AUROC evaluation | 20–21 | Initial six-method evaluation completed |
| Initial correlation analysis | 22–23 | Completed |
| Scoring matrix validation | 27 | Completed |
| Nine-method correlation analysis | 28 | Completed |
| Methodological group comparison | 29 | Completed |
| Local workflow standardization | 30 | Completed |
| Quantitative module agreement | 31 | Completed |
| Cell-type agreement heatmaps | 31b | Completed |
| Biological module classification | 32 | Provisional classification completed |
| Module size characterization | 32 | Initial analysis completed |
| Gene overlap analysis | 32 | Initial analysis completed |
| Module characteristics versus agreement | 33 | Planned |
| Leave-one-gene-out analysis | 34 | Planned |
| Original versus refined modules | 35 | Planned |
| Module-based PCA and UMAP comparison | Future | Planned |
| Unsupervised clustering evaluation | Future | Planned |
| Supervised machine learning | Future | Planned |
| Explainable AI and feature importance | Future | Planned |
| Independent dataset validation | Future | Planned |

---

### 20. Next Analysis Steps

#### Script 33: Module Characteristics and Agreement

Investigate whether agreement categories differ according to:

- Module size.
- Gene coverage.
- Gene detection frequency.
- Gene overlap.
- Biological category.

Previously calculated gene detection and coverage information will be reused.

#### Script 34: Leave-One-Gene-Out Analysis

Investigate whether individual genes disproportionately influence module scores.

The planned procedure is:

1. Retain the original module score as a reference.
2. Remove one gene from a module.
3. Recalculate the module score.
4. Compare the original and modified scores.
5. Evaluate changes in cell-type specificity and method agreement.
6. Repeat for each gene in the selected modules.

Initial priority modules include:

- Cytotoxic.
- Plasma-cell differentiation.
- Memory B cell.
- Class switch.
- Interferon-related modules.

Gene removal will not automatically be interpreted as an improvement. Biological justification and validation will be required.

#### Script 35: Original Versus Refined Modules

Evaluate whether biologically justified module refinements improve:

- Cell-type specificity.
- Robustness.
- Agreement across methods.
- Biological interpretability.
- Downstream predictive performance.

Original module definitions will be preserved for comparison.

#### Downstream Analysis

Subsequent work will investigate:

- Module-based PCA and UMAP.
- Unsupervised clustering.
- Comparison against gene-expression representations.
- Supervised cell-type classification.
- Patient-independent training and testing.
- Feature importance and explainable AI.
- Independent biological validation using an external dataset.

Feature selection and module refinement for predictive models should be performed within the training workflow to prevent information leakage.

---

### 21. Current Limitations

- Biological module classifications remain provisional.
- High agreement between scoring methods does not establish biological accuracy.
- Existing cell annotations are reference labels rather than independent experimental validation.
- Correlation and agreement comparisons are primarily descriptive.
- Cell-population mean scores are not currently patient-balanced.
- Methodological groups contain unequal numbers of methods.
- Gene overlap does not necessarily imply functional redundancy.
- The relationship between gene detection frequency and agreement has not yet been evaluated.
- Individual gene contributions have not yet been experimentally assessed through leave-one-gene-out analysis.
- Cross-collaborator workflow standardization remains pending.
- Independent dataset validation and downstream machine learning evaluations remain pending.

The current findings provide a foundation for developing and evaluating an explainable immune gene module-based framework, but further biological and computational validation is required.
