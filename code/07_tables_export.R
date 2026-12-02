# ============================================================================
# 07_tables_export.R
# Collects every Supplementary Table component written by 02-06, adds the data-audit
# tables S4 and S5 (derived from the frozen dataset), and writes (tables numbered in order of first
# citation in the main text)
#   outputs/Supplementary_Tables_all.xlsx   one sheet per table component (S1-S30)
#   outputs/Supplementary_Tables.xlsx       the machine-readable tables distributed with the paper
#   outputs/table_manifest.csv              table component -> file -> producing script
# ============================================================================
if (!exists(".np_setup")) source(file.path("code", "00_setup.R"))
log_msg("07_tables_export")

# ---------------------------------------------------------------------------
# S4 and S5: data audit (from the frozen dataset)
# ---------------------------------------------------------------------------
ed <- effect_data
s19 <- ed %>% filter(flag_extreme_3 | flag_tiny_cv) %>% arrange(desc(abs_yi)) %>%
  transmute(EffectID, StudyID, Study, Author, Year, Endpoint, Variable_clean, Habitat, Concentration, Time, Size,
            n_c, mean_c, sd_c, n_e, mean_e, sd_e, hedges_g = round(yi, 3), vi = signif(vi, 4),
            flag_extreme_5, flag_tiny_cv, audit_action, audit_note)
s20 <- ed %>% filter(audit_action == "corrected_SE_to_SD") %>%
  transmute(StudyID, Study, Author, Year, Endpoint, Variable_clean, Habitat, Concentration, Time, Size,
            n_c, mean_c, sd_c_SE_recorded = round(sd_c_original, 6), sd_c_SD_corrected = round(sd_c, 6),
            n_e, mean_e, sd_e_SE_recorded = round(sd_e_original, 6), sd_e_SD_corrected = round(sd_e, 6),
            yi_before = round(yi_original, 3), yi_after = round(yi, 3), correction = "SE x sqrt(n) -> SD", audit_note)
save_table(s19, "S4_extreme_effect_audit")
save_table(s20, "S5_correction_log")

# ---------------------------------------------------------------------------
# Collect and order
# ---------------------------------------------------------------------------
files <- list.files(TAB_DIR, pattern = "^S[0-9]+[a-z]?_.*\\.csv$", full.names = TRUE)
manifest <- tibble(file = basename(files)) %>%
  mutate(component = sub("\\.csv$", "", file),
         table = as.integer(sub("^S([0-9]+).*", "\\1", file)),
         part = sub("^S[0-9]+([a-z]?)_.*", "\\1", file)) %>%
  arrange(table, part) %>%
  mutate(script = case_when(
    table %in% c(1:3, 7, 9, 10, 17:19, 22, 27:29) & component != "S8b_heterogeneity_decomposition" ~ "02_core_models.R",
    table == 8 & part == "" ~ "02_core_models.R",
    component == "S8b_heterogeneity_decomposition" ~ "03_dependence_robustness.R",
    table %in% c(6, 11:14) ~ "03_dependence_robustness.R",
    table %in% c(15, 16, 20, 21) ~ "04_exposure_moderators.R",
    table == 30 ~ "05_small_study.R",
    table %in% 23:26 ~ "06_prediction.R",
    table %in% c(4, 5) ~ "07_tables_export.R"))
missing <- setdiff(1:30, manifest$table)
if (length(missing)) warning("Supplementary Tables without output: S", paste(missing, collapse = ", S"))
write_csv(manifest, file.path(OUT_DIR, "table_manifest.csv"))

sheets <- set_names(map(file.path(TAB_DIR, manifest$file), ~ read_csv(.x, show_col_types = FALSE)),
                    substr(manifest$component, 1, 31))
writexl::write_xlsx(sheets, file.path(OUT_DIR, "Supplementary_Tables_all.xlsx"))

distributed <- c("S2_study_characteristics", "S4_extreme_effect_audit", "S5_correction_log",
                 "S22_additional_moderators", "S24_heldout_predictions", "S27_sensitivity_extreme_effects",
                 "S28_leave_one_study_out", "S29_influence_diagnostics")
writexl::write_xlsx(sheets[substr(distributed, 1, 31)], file.path(OUT_DIR, "Supplementary_Tables.xlsx"))
log_msg("07_tables_export complete |", nrow(manifest), "table components")
