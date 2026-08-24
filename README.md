# IBD Drug Response Classifier

Multi-cohort machine learning study: drug-specific baseline mucosal transcriptomic signatures for first-line biologic selection between anti-TNF therapy and ustekinumab in inflammatory bowel disease.

## Overview

This repository contains all analysis scripts for preprocessing, modeling, validation, and figure generation used in the study. The pipeline:

1. **Data download** — retrieve GEO datasets (GSE16879, GSE206285, GSE92415, GSE73661, GSE212849, GSE12251, GSE162335)
2. **Preprocessing** — log2 transformation, probe-to-gene mapping, ComBat batch correction
3. **Differential expression** — limma for drug-specific response signatures
4. **Machine learning** — LASSO logistic regression classifiers with nested 5x5-fold cross-validated evaluation
5. **External validation** — independent cohorts for anti-TNF model
6. **Cross-drug tests** — specificity verification
7. **Perturbation & CMap** — in silico hub-gene perturbation and LINCS L1000 connectivity
8. **Single-cell localization** — Seurat pipeline on pouch immune atlas
9. **Shiny app** — interactive prediction tool

## Requirements

- R 4.5+ with Bioconductor packages: `limma`, `sva`, `glmnet`, `pROC`, `PRROC`, `foreach`, `clusterProfiler`, `GSVA`, `ggplot2`, `pheatmap`, `UpSetR`, `rmda`
- Python 3.11+ with `scikit-learn`, `matplotlib`, `pandas`, `numpy`
- All R packages are listed in `requirements.txt`

## Directory Structure

```
├── *.R                    # R analysis scripts (preprocessing, modeling, figures)
├── *.sh                   # Shell scripts (data download, launch)
├── verify_deg.R           # DEG count verification
├── verify_results.R       # Key manuscript number verification
├── requirements.txt       # R package dependencies
├── shiny_app/             # Interactive Shiny prediction tool
│   ├── app.R
│   └── README.md
```

## Running the Pipeline

The pipeline expects a specific working directory structure:

```
project/
├── results/
│   ├── merged_combat.rds       # batch-corrected expression + metadata
│   ├── degs/                   # DEG results (CSV + RDS)
│   ├── ml/                     # model objects (RDS)
│   ├── enrichment/             # GO/GSEA results
│   ├── infiltration/           # immune signature scores
│   └── cmap/                   # CMap connectivity results
├── figures/                    # output figures
├── tables/                     # output tables
└── scripts/                    # analysis scripts
```

Run scripts in order:
1. `download_geo_data.R` — download raw datasets
2. `preprocess_merge_v2.R` — merge and batch-correct
3. `run_drug_degs.R` — differential expression
4. `run_nested_cv.R` — LASSO modeling
5. `calibrate_il23_v2.R` — UST calibration
6. `clinical_model.R` — Mayo + transcriptomic comparison
7. `perturb.R` — in silico perturbation
8. `generate_figures.R` — main figures
9. `figure_supp.R` — supplementary figures
10. `verify_deg.R` and `verify_results.R` — reproducibility check

## License

This code is provided for reproducibility and research purposes.
