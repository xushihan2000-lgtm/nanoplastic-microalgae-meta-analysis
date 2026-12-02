# Reproducibility status

## 1. What these outputs are

All files in `outputs/` (tables, workbooks, diagnostics, figures) come from one fresh run on the corrected dataset, without cached models:

```
LANG=C.UTF-8 LC_ALL=C.UTF-8 NP_FRESH=1 NP_FIGURES=1 Rscript code/run_all.R
```

- Dataset md5: `33900704f719813cb1bc471e408502ee`. The value is hard-coded in `code/00_setup.R`; the run stops on mismatch.
- Environment: Ubuntu Linux x86_64, R 4.5.2, metafor 4.8-0, clubSandwich 0.5.11, Matrix 1.7-4, xgboost 3.2.1.1, reference BLAS/LAPACK 3.12. Full details are in `outputs/logs/sessionInfo.txt` (run finished 2026-11-04 00:46).
- No output from an earlier run or a different platform was kept or mixed in.

## 2. Source record S16

Record S16 combined the bibliographic metadata of Mišić Radić et al. 2022 (Water 14, 2163; marine diatom Cylindrotheca closterium) with effect sizes extracted from Sun, Z. et al. 2024 (Heliyon 10, e29814, https://doi.org/10.1016/j.heliyon.2024.e29814). The extracted values match Sun et al.:

- Chlorella vulgaris, freshwater;
- pristine and UV-aged 100 nm PS;
- 0.1, 1 and 10 mg/L;
- 4 d at 22 °C.

The record's own data fields already listed China and 22 °C.

Study, Author, Year, Habitat, Species and Phylum were corrected. Effect sizes, variances and exposure values are unchanged. The field-level log is in `curation_log.csv`.

## 3. Checks performed

1. **CR2 degrees-of-freedom sensitivity.** The same pipeline was rerun with one change, using the `nlminb` optimizer instead of `optim`/BFGS (`optimizer_sensitivity.csv`).
   - Point estimates and CR2 standard errors were identical to six digits in all rows.
   - Only the HTZ degrees of freedom of contrasts and slope differences resting on two or three studies moved, and with them the CIs and P values.
   - Reruns on Windows with R 4.4.3 showed differences of the same type in S12b, S21b and S21c.
   - All CR2 tables now carry `cr2_df_below_4`; flagged results are reported as approximate and are not used for inference.
   - Flagged rows:

     | Table | Flagged rows |
     |---|---|
     | S11c (the CR2 omnibus, df = 3.14) | 1 |
     | S12b | 1 |
     | S13a | 4 |
     | S21b | 1 |
     | S21c | 10 |
     | S30b | 1 |
2. **Figures.** All figures in `outputs/figures/` were drawn by the figure scripts from the archived outputs.

## 4. Remaining limitations

- HTZ degrees of freedom below 4 are not bit-stable across platforms, BLAS libraries or optimizer settings. Bit-identical values for flagged rows are expected only in the environment above (for example, a `rocker/r-ver:4.5.2` container).
- The Web of Science Core Collection indexes selected for the original search (July 2025) could not be retrospectively verified. The Boolean string, database and search period are reported in the Supplementary Methods.
