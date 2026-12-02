# Nanoplastic responses of freshwater and marine microalgae: analysis code

This repository reproduces every quantitative result, Supplementary Table and Extended Data figure input of the manuscript from the frozen analytical dataset.

## Quick start

```
Rscript code/run_all.R                 # uses cached models when the data fingerprint matches
NP_FRESH=1 Rscript code/run_all.R      # full recomputation from the frozen dataset
NP_FIGURES=1 Rscript code/run_all.R    # also draw the figures (figures/make_figures.py)

# exact command used for the archived outputs (version 1.1, 4 November 2026)
LANG=C.UTF-8 LC_ALL=C.UTF-8 NP_FRESH=1 NP_FIGURES=1 Rscript code/run_all.R
```

Run from the project root, the folder that contains `code/`, `data/` and `outputs/`. A full recomputation takes about 1–2 h on one core. Most of that time goes to the leave-one-study-out analysis, the moderator models and the small-study simulation.

Table numbers follow the Supplementary Information (numbered in order of first citation in the main text). StudyIDs S1–S40 in the dataset identify studies, not tables. The scripts switch to a UTF-8 locale if needed.

## Structure

| File | Content | Output |
|---|---|---|
| `code/00_setup.R` | Packages, paths, data fingerprint, cache, shared model and contrast functions. Contrasts are matched by coefficient name. Finite-sample CR2 tests use clubSandwich with HTZ degrees of freedom. | – |
| `code/01_build_dataset.R` | Rebuilds `effect_data` from the raw extraction workbook (`data/data_cleaned.xlsx`, optional) by applying the audit decisions, then verifies identity with the frozen file. | `outputs/rebuilt/` |
| `code/02_core_models.R` | Descriptive tables; overall and habitat-specific three-level models; Habitat × Endpoint model; moderator meta-regressions; extreme-effect exclusion; leave-one-study-out; heterogeneity; influence diagnostics. | S1–S3, S7–S10, S17–S19, S22, S27–S29 |
| `code/03_dependence_robustness.R` | Interaction tests; conventional and CR2 contrasts; weighting sensitivity; inverse-variance aggregation; cell support and prediction intervals; heterogeneity decomposition; lnRR; S7 dispersion sensitivity. | S6, S8b, S11–S14 |
| `code/04_exposure_moderators.R` | Moderator overlap; two- and three-way moderator models with CR2 omnibus tests and slope differences; nonlinearity tests; evidence-base composition; adjusted models M0–M4. | S15, S16, S20, S21 |
| `code/05_small_study.R` | Design facts showing that SE(g) is a function of g; Egger-type test on observed data (transparency only); null simulation of its false-positive rate. | S30, Extended Data Fig. 7 data |
| `code/06_prediction.R` | Study-grouped cross-validation (baseline, Elastic Net with study-grouped inner tuning, Random Forest, XGBoost) and exploratory SHAP. | S23–S26 |
| `code/07_tables_export.R` | Audit tables S4–S5; collects all components into Excel workbooks; writes a manifest. | `outputs/*.xlsx` |
| `code/run_all.R` | Runs 01–07 in order, then optionally the figure scripts; writes timing and session information. | `outputs/logs/` |
| `figures/make_figures.py` | Main Figs 3–4 and Extended Data Figs 1–7, drawn only from `outputs/` and `data/` (Python 3, pandas, matplotlib, Pillow). | `outputs/figures/` |

## Data

- `data/effect_data.rds` (and `.csv`): frozen analytical dataset (version 1.1) with 1,287 effect sizes from 40 studies (25 freshwater, 15 marine). Its md5 fingerprint is hard-coded in `code/00_setup.R` (`FROZEN_MD5 = 33900704f719813cb1bc471e408502ee`); the pipeline stops if the file differs.
- `data/curation_log.csv`: every field-level correction made to the frozen dataset (old value, new value, date, reason). `code/curation/` contains the scripts that applied these changes to the RDS and CSV files; they are not part of the analysis run.
- `data/data_dictionary.csv`: column definitions.
- Each record carries the source-level audit decision (`audit_action`, `audit_note`) and pre-correction values for the five studies whose dispersion was converted from SE to SD.

Every comparison in the dataset has n = 3 per group. Consequently, the sampling variance of Hedges' g is \(v = 2/3 + g^2/12\). This fact motivates the weighting sensitivity analysis (S12), the inverse-variance aggregation (S13) and the treatment of small-study tests (S30).

## Cache

Fitted models are stored in `outputs/cache/<data md5>/`. They are reused only when the md5 fingerprint of the frozen dataset matches. Delete `outputs/cache/` or set `NP_FRESH=1` to recompute everything.

## Software

Developed with R 4.5.2, metafor 4.8-0, clubSandwich 0.5.11, glmnet, randomForest, xgboost 3.2 and caret. Exact versions are written to `outputs/logs/sessionInfo.txt`.

## CR2 degrees of freedom below 4

Finite-sample CR2 tests use Satterthwaite/HTZ degrees of freedom. When a contrast or slope difference rests on two or three studies, these degrees of freedom are numerically ill-conditioned: they change with the optimizer, the platform or the BLAS library, whereas the estimate and the CR2 standard error do not (see `outputs/verification/optimizer_sensitivity.csv`). Following Tipton & Pustejovsky (2015), every CR2 table therefore carries a logical column `cr2_df_below_4`. Results flagged TRUE are reported as approximate.

## Dataset provenance

`data/curation_log.csv` lists every field-level correction applied to the frozen dataset. Source record S16 originally combined the bibliographic metadata of Mišić Radić et al. (2022, Water 14, 2163; marine diatom) with effect sizes extracted from Sun, Z. et al. (2024, Heliyon 10, e29814; https://doi.org/10.1016/j.heliyon.2024.e29814; Chlorella vulgaris, freshwater). Study, Author, Year, Habitat, Species and Phylum of S16 were set to the source of the extracted values; effect sizes, variances and exposure values are unchanged. All tables, figures and workbooks were generated by a single fresh run without cached models; `outputs/logs/sessionInfo.txt` documents that run and `outputs/verification/` documents the reproducibility checks.

Repository and Zenodo identifiers are added on deposition.
