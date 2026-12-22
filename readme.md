# Development and Evaluation of an Explainable Gene Module-Based Framework for Single-Cell Immune Profiling

## Stage 1: WuImmune Benchmarking

Status: Completed main benchmarking.

### Dataset
- 50,063 immune cells from 26 patients.
- 29,733 genes.
- 62 immune gene modules.
- 324 of 327 module genes available.

### Preprocessing
- RNA expression normalization.
- Selection of 3,000 highly variable genes.
- PCA, clustering and UMAP.
- Gene availability and module overlap analysis.
- Retention of the full expression matrix for scoring.

### Analysis and Benchmarking
Nine scoring methods:
- MeanExpr
- AddModuleScore
- VISION
- UCell
- AUCell
- singscore
- GSVA
- ssGSEA
- JASMINE

Evaluation:
- Biological recognition of 10 identity modules.
- Biological recognition of 5 functional/shared modules.
- Cell-level AUROC.
- Spearman and Pearson correlations.
- Module agreement and biological characteristics.
- Combined scoring-method ranking.
- Supplementary LOGO and module refinement analysis.

### Main Findings
- VISION ranked first overall.
- VISION showed the highest inter-method agreement.
- AddModuleScore achieved the highest biological
  recognition margin and mean AUROC (0.9336).

### Suggested Methods
1. VISION
2. AddModuleScore
3. UCell
4. MeanExpr

### Next Stage
Independent benchmarking using PBMCpedia.

# Development and Evaluation of an Explainable Gene Module-Based Framework for Single-Cell Immune Profiling

## Stage 2: PBMCpedia Benchmarking

Status: Completed main benchmarking.

### Dataset
- Original dataset: 4,293,193 cells.
- Selected subset: 10,000 cells.
- Eight immune-cell populations.
- 1,250 cells per population.
- 33,861 gene features.
- 62 immune gene modules.
- 326 of 327 module genes detected.

### Preprocessing
- Balanced cell selection.
- Extraction of the full expression matrix.
- Gene identifier mapping.
- RNA expression normalization.
- Module gene availability and detection analysis.

### Analysis and Benchmarking
- Application of all nine scoring methods.
- Biological evaluation of 9 identity modules.
- Biological evaluation of 5 functional/shared modules.
- Cell-level AUROC.
- Spearman and Pearson correlations.
- Combined scoring-method ranking.
- Comparison with WuImmune using 10 matched modules.
- Cross-dataset agreement and ranking comparison.

### Main Findings
- VISION ranked first overall in both datasets.
- AddModuleScore achieved the highest combined
  mean AUROC in both full-panel evaluations.
- singscore and GSVA showed competitive performance.
- Agreement patterns were consistent across datasets.

### Final Suggested Methods
Based on the combined evidence from both datasets:

1. VISION
2. AddModuleScore
3. singscore
4. GSVA

### Next Stage
Apply the four selected methods to the joint
RA and ICI-induced arthritis dataset.

# Development and Evaluation of an Explainable Gene Module-Based Framework for Single-Cell Immune Profiling

## Stage 3: RA and ICI-Induced Arthritis

Status: In progress.

### Dataset
- 7,788 immune cells.
- 4,084 RA cells.
- 3,704 ICI-induced arthritis cells.
- 14,559 gene features.
- 61 eligible immune gene modules.
- Disease and ACPA status information.

### Preprocessing
- Exploration of the supplied Seurat object.
- Assessment of SCT expression data.
- Gene availability and detection analysis.
- Preparation of the final 61 modules.

### Selected Scoring Methods
- VISION
- AddModuleScore
- singscore
- GSVA

### Completed Analysis
- Module scoring using all four methods.
- Score matrix validation.
- Spearman and Pearson agreement.
- VISION module-score standardization.
- Module-based PCA.
- Module-based clustering and UMAP.

### Preliminary Findings
- VISION achieved the highest inter-method agreement.
- 24 principal components explained 90.03% of variance.
- 13 module-based clusters were identified.

### Suggested Method
VISION was selected for initial module-based
clustering based on its inter-method agreement.

### Planned Work
- Biological characterization of clusters.
- Validation using independent marker genes.
- Comparison with original clusters.
- Identification of shared and disease-associated
  immune-cell states.
- Comparison of ACPA-positive and negative groups.
- Biological interpretation and discussion.

### Data Privacy
Unpublished clinical data must not be uploaded
to the public GitHub repository.