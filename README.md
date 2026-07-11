# Final-Project

**Machine Learning in Computational Biology —  2026**
### Algorithmic Feature Selection Reveals a Minimal Gene Signature Distinguishing Activated from Quiescent Stellate Cells in PDAC

This project builds a machine learning pipeline to classify pancreatic stellate cells as **Activated** or **Quiescent** from single-cell RNA-seq data, and to identify a minimal set of genes sufficient to make that distinction.

## Data

- Source: single-cell RNA-seq data from GEO accession [GSE212966](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE212966) — 6 PDAC (pancreatic ductal adenocarcinoma) tissues and 6 adjacent normal tissues.
- After clustering in RStudio, clusters 2 and 9 were annotated as **Activated** and **Quiescent** Stellate cells, respectively, using 2 methods : Azimuth('pancreasref') and marker genes.
- 9,018 cells × 2,000 highly variable genes (HVGs), with a binary target (0 = Quiescent, 1 = Activated). Classes are imbalanced (~83.5% / 16.5%).

## Pipeline

0. **Clustering & annotation in RStudio** (`R/scripts/scAnalysis.R`, `R/scripts/functions_utils.R`) — QC, integration, clustering, and annotation of Activated/Quiescent stellate cells (Seurat, Azimuth). Figures and summary tables in `R/output/`. Raw data and intermediate Seurat objects are not included here (too large for GitHub); the resulting `fibroblasts_ml_input.csv` feeds into step 1.
1. **Split & EDA** (`notebooks/data_exploration.ipynb`) — patient-grouped, stratified train/test split (no cell leakage across patients), exploratory analysis, PCA, preprocessing (`StandardScaler`).
2. **Baseline modeling** (`notebooks/Training_models.ipynb`) — Logistic Regression, Random Forest, and XGBoost evaluated with Leave-One-Patient-Out cross-validation.
3. **Feature selection** — four complementary methods (L1/Lasso coefficients, Random Forest importance, XGBoost gain importance, SHAP values) are intersected into a consensus gene signature.

## Repository structure

- `R/` — Stage 1 clustering & annotation in RStudio: `scripts/` (Seurat pipeline), `output/` (figures, sample report)
- `notebooks/` — analysis notebooks (`data_exploration.ipynb`, `Training_models.ipynb`)
- `src/functions.py` — reusable helper functions for data loading, EDA, modeling, and feature selection
- `data/` — input dataset
- `figures/` — plots created in the notebooks 
