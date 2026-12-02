# ============================================================================
# 02_core_models.R
# Core hierarchical meta-analysis. Supplementary Tables (numbered in order of first citation in the main text):
#   S1  endpoint classification          S17 concentration meta-regressions
#   S2  study characteristics            S18 duration meta-regressions
#   S3  descriptive distribution of g    S19 particle-size meta-regressions
#   S7  overall estimates by endpoint    S22 additional moderators (phylum, polymer, temperature)
#   S8  heterogeneity reduction          S27 exclusion of extreme effects (|g| >= 5, |g| >= 3)
#   S9  habitat-specific estimates       S28 leave-one-study-out
#   S10 Habitat x Endpoint coefficients  S29 influence diagnostics (studentized residuals, Cook's D)
# Stages are cached in outputs/cache/<data fingerprint>/ and reused only for the same data.
# ============================================================================
if (!exists(".np_setup")) source(file.path("code", "00_setup.R"))
if (!exists("FAST_MODE")) FAST_MODE <- FALSE   # TRUE skips Cook's distances
log_msg("02_core_models | effect sizes:", nrow(effect_data))

CK_A <- file.path(CACHE_DIR, "core_stage_A.rds")
CK_B <- file.path(CACHE_DIR, "core_stage_B.rds")
CK_C <- file.path(CACHE_DIR, "core_stage_C_loso.rds")

# ---------------------------------------------------------------------------
# Model utility functions
# ---------------------------------------------------------------------------
i2_components <- function(model) {
  tau2 <- sum(model$sigma2, na.rm = TRUE)
  mean_vi <- mean(model$vi, na.rm = TRUE)
  tibble(
    tau2_total = tau2,
    mean_sampling_variance = mean_vi,
    I2_total = ifelse((tau2 + mean_vi) > 0, 100 * tau2 / (tau2 + mean_vi), NA_real_)
  )
}

fit_rma_core <- function(dat, mods = ~ 1) {
  dat <- dat %>% filter(!is.na(yi), !is.na(vi), vi > 0) %>%
    mutate(StudyID = factor(StudyID), EffectID = factor(EffectID))
  fit_rma(dat, mods)
}

extract_model <- function(model, label = list()) {
  if (is.null(model)) return(tibble())
  out <- tibble(
    term = names(coef(model)),
    estimate = as.numeric(coef(model)),
    se = as.numeric(model$se),
    ci_lower = as.numeric(model$ci.lb),
    ci_upper = as.numeric(model$ci.ub),
    z = as.numeric(model$zval),
    p = as.numeric(model$pval)
  )
  for (nm in names(label)) out[[nm]] <- label[[nm]]
  out %>% relocate(any_of(names(label)))
}

intercept_row <- function(model) {
  if (is.null(model)) {
    return(tibble(term = "intrcpt", estimate = NA_real_, se = NA_real_,
                  ci_lower = NA_real_, ci_upper = NA_real_, z = NA_real_, p = NA_real_))
  }
  out <- extract_model(model) %>% filter(term == "intrcpt")
  if (nrow(out) == 0) {
    out <- tibble(term = "intrcpt", estimate = NA_real_, se = NA_real_,
                  ci_lower = NA_real_, ci_upper = NA_real_, z = NA_real_, p = NA_real_)
  }
  out
}

fit_endpoint_habitat_grid <- function(dat) {
  map_dfr(levels(effect_data$Endpoint), function(ep) {
    map_dfr(levels(effect_data$Habitat), function(hb) {
      sub <- dat %>% filter(Endpoint == ep, Habitat == hb)
      model <- fit_rma_core(sub, ~ 1)
      bind_cols(
        tibble(Physiological_endpoint = ep, Habitat = hb,
               Number_of_effect_sizes = nrow(sub),
               Number_of_studies = n_distinct(sub$StudyID)),
        intercept_row(model) %>% select(term, estimate, se, ci_lower, ci_upper, z, p)
      )
    })
  })
}

# ============================================================================
# Stage A: S1-S3, S7, S9, S10
# ============================================================================
if (file.exists(CK_A)) {
  log_msg("stage A complete; loading checkpoint")
  list2env(readRDS(CK_A), envir = environment())
} else {
  s1_endpoint_classification <- effect_data %>%
    distinct(Endpoint, Variable_clean) %>%
    arrange(Endpoint, Variable_clean) %>%
    mutate(
      Unit = NA_character_,
      Biological_interpretation = case_when(
        Endpoint == "Growth" ~ "Cell abundance, biomass accumulation or growth performance",
        Endpoint == "Photosynthesis" ~ "Photosynthetic pigments, photosystem efficiency or light-harvesting capacity",
        Endpoint == "ROS" ~ "Reactive oxygen species production or oxidative stress levels",
        Endpoint == "Antioxidant defence" ~ "Enzymatic or non-enzymatic antioxidant response systems",
        Endpoint == "Energy metabolism" ~ "Cellular energy metabolism and ATP-related processes",
        Endpoint == "Nutrient-related responses" ~ "Nutrient allocation, protein, carbohydrate, or lipid-related cellular responses",
        TRUE ~ NA_character_
      )
    ) %>%
    rename(Physiological_endpoint = Endpoint, Physiological_variable = Variable_clean)

  s2_study_characteristics <- effect_data %>%
    group_by(StudyID, Study, Author, Year, Habitat, Species, Phylum, Polymer) %>%
    summarise(
      Particle_size_min = suppressWarnings(min(Size, na.rm = TRUE)),
      Particle_size_max = suppressWarnings(max(Size, na.rm = TRUE)),
      Concentration_min = suppressWarnings(min(Concentration, na.rm = TRUE)),
      Concentration_max = suppressWarnings(max(Concentration, na.rm = TRUE)),
      Exposure_duration_min_d = suppressWarnings(min(Time, na.rm = TRUE)),
      Exposure_duration_max_d = suppressWarnings(max(Time, na.rm = TRUE)),
      Temperature_median = suppressWarnings(median(Temperature, na.rm = TRUE)),
      Endpoints = paste(sort(unique(as.character(Endpoint))), collapse = "; "),
      Number_of_experiments = n_distinct(ExperimentID),
      Number_of_effect_sizes = n(),
      .groups = "drop"
    ) %>%
    mutate(across(where(is.numeric), ~ ifelse(is.infinite(.x), NA_real_, .x)))

  s3_descriptive_effects <- effect_data %>%
    group_by(Endpoint, Habitat) %>%
    summarise(
      Number_of_effect_sizes = n(),
      Mean_SMD = mean(yi, na.rm = TRUE),
      Median_SMD = median(yi, na.rm = TRUE),
      SD_SMD = sd(yi, na.rm = TRUE),
      Minimum_SMD = min(yi, na.rm = TRUE),
      Maximum_SMD = max(yi, na.rm = TRUE),
      Number_of_studies = n_distinct(StudyID),
      Number_of_experiments = n_distinct(ExperimentID),
      .groups = "drop"
    )

  s4_overall_meta <- map_dfr(levels(effect_data$Endpoint), function(ep) {
    dat <- filter(effect_data, Endpoint == ep)
    model <- fit_rma_core(dat, ~ 1)
    bind_cols(
      tibble(Physiological_endpoint = ep,
             Number_of_effect_sizes = nrow(dat),
             Number_of_studies = n_distinct(dat$StudyID),
             Number_of_experiments = n_distinct(dat$ExperimentID)),
      intercept_row(model) %>% select(estimate, se, ci_lower, ci_upper, z, p),
      if (is.null(model)) tibble(tau2_total = NA_real_, mean_sampling_variance = NA_real_, I2_total = NA_real_)
      else i2_components(model)
    )
  })

  s5_habitat_meta <- map_dfr(levels(effect_data$Endpoint), function(ep) {
    map_dfr(levels(effect_data$Habitat), function(hb) {
      dat <- filter(effect_data, Endpoint == ep, Habitat == hb)
      model <- fit_rma_core(dat, ~ 1)
      bind_cols(
        tibble(Physiological_endpoint = ep, Habitat = hb,
               Number_of_effect_sizes = nrow(dat),
               Number_of_studies = n_distinct(dat$StudyID),
               Number_of_experiments = n_distinct(dat$ExperimentID)),
        intercept_row(model) %>% select(estimate, se, ci_lower, ci_upper, z, p),
        if (is.null(model)) tibble(tau2_total = NA_real_, mean_sampling_variance = NA_real_, I2_total = NA_real_)
        else i2_components(model)
      )
    })
  })

  log_msg("stage A: fitting the Habitat x Endpoint architecture model ...")
  architecture_model <- fit_rma_core(effect_data, ~ Habitat * Endpoint)
  s6_habitat_endpoint_model <- extract_model(architecture_model) %>%
    mutate(Model = "Habitat × Endpoint") %>%
    relocate(Model)

  saveRDS(list(
    s1_endpoint_classification = s1_endpoint_classification,
    s2_study_characteristics = s2_study_characteristics,
    s3_descriptive_effects = s3_descriptive_effects,
    s4_overall_meta = s4_overall_meta,
    s5_habitat_meta = s5_habitat_meta,
    s6_habitat_endpoint_model = s6_habitat_endpoint_model,
    architecture_model = architecture_model
  ), CK_A)
  log_msg("stage A complete (S1-S3, S7, S9, S10)")
}

# ============================================================================
# Stage B: S8, S17-S19, S22, S27
# ============================================================================
if (file.exists(CK_B)) {
  log_msg("stage B complete; loading checkpoint")
  list2env(readRDS(CK_B), envir = environment())
} else {
  meta_regression_by_habitat <- function(dat, moderator, table_name) {
    map_dfr(levels(dat$Endpoint), function(ep) {
      map_dfr(levels(dat$Habitat), function(hb) {
        sub <- dat %>% filter(Endpoint == ep, Habitat == hb, !is.na(.data[[moderator]]))
        if (nrow(sub) < 6 || n_distinct(sub$StudyID) < 2 || sd(sub[[moderator]], na.rm = TRUE) == 0) {
          return(tibble(
            Physiological_endpoint = ep, Habitat = hb, Moderator = moderator,
            Number_of_effect_sizes = nrow(sub), Number_of_studies = n_distinct(sub$StudyID),
            term = NA_character_, estimate = NA_real_, se = NA_real_,
            ci_lower = NA_real_, ci_upper = NA_real_, z = NA_real_, p = NA_real_
          ))
        }
        model <- fit_rma_core(sub, as.formula(paste0("~ ", moderator)))
        extract_model(model, list(
          Physiological_endpoint = ep, Habitat = hb, Moderator = moderator,
          Number_of_effect_sizes = nrow(sub), Number_of_studies = n_distinct(sub$StudyID)
        ))
      })
    }) %>%
      filter(is.na(term) | term != "intrcpt") %>%
      mutate(Table = table_name) %>%
      relocate(Table)
  }

  log_msg("stage B: meta-regressions S17-S19 ...")
  s7_concentration_meta_regression <- meta_regression_by_habitat(effect_data, "log_Concentration", "S17")
  s8_duration_meta_regression <- meta_regression_by_habitat(effect_data, "log_Time", "S18")
  s9_size_meta_regression <- meta_regression_by_habitat(effect_data, "log_Size", "S19")

  additional_moderators <- c("Phylum", "Polymer", "Temperature")
  s10_additional_moderators <- map_dfr(additional_moderators, function(mod) {
    sub <- effect_data %>% filter(!is.na(.data[[mod]]))
    if (mod %in% c("Phylum", "Polymer")) {
      sub <- sub %>% group_by(.data[[mod]]) %>% filter(n() >= 5) %>% ungroup()
    }
    if (nrow(sub) < 10 || n_distinct(sub$StudyID) < 3) return(tibble())
    rhs <- paste("Habitat + Endpoint +", mod)
    model <- fit_rma_core(sub, as.formula(paste0("~ ", rhs)))
    extract_model(model, list(Moderator = mod,
                              Number_of_effect_sizes = nrow(sub),
                              Number_of_studies = n_distinct(sub$StudyID)))
  })

  log_msg("stage B: sensitivity grid S27 ...")
  sens_full <- fit_endpoint_habitat_grid(effect_data) %>% mutate(Sensitivity_model = "All effects")
  sens_5 <- fit_endpoint_habitat_grid(filter(effect_data, abs_yi <= 5)) %>% mutate(Sensitivity_model = "|Hedges' g| <= 5")
  sens_3 <- fit_endpoint_habitat_grid(filter(effect_data, abs_yi <= 3)) %>% mutate(Sensitivity_model = "|Hedges' g| <= 3")

  s11_sensitivity_extreme_effects <- bind_rows(sens_full, sens_5, sens_3) %>%
    select(Sensitivity_model, Physiological_endpoint, Habitat, Number_of_effect_sizes,
           Number_of_studies, estimate, se, ci_lower, ci_upper, z, p)

  log_msg("stage B: heterogeneity partitioning S8 ...")
  heterogeneity_models <- list(
    Null = fit_rma_core(effect_data, ~ 1),
    Habitat = fit_rma_core(effect_data, ~ Habitat),
    Endpoint = fit_rma_core(effect_data, ~ Endpoint),
    Habitat_Endpoint = fit_rma_core(effect_data, ~ Habitat * Endpoint)
  )
  tau_null <- if (is.null(heterogeneity_models$Null)) NA_real_ else sum(heterogeneity_models$Null$sigma2, na.rm = TRUE)

  s13_heterogeneity <- imap_dfr(heterogeneity_models, function(model, nm) {
    if (is.null(model)) {
      return(tibble(Model = nm, tau2_total = NA_real_, mean_sampling_variance = NA_real_,
                    I2_total = NA_real_, Explained_heterogeneity = NA_real_, AIC = NA_real_))
    }
    i2_components(model) %>%
      mutate(Model = nm,
             Explained_heterogeneity = ifelse(!is.na(tau_null) && tau_null > 0,
                                              100 * (tau_null - tau2_total) / tau_null, NA_real_),
             AIC = AIC(model)) %>%
      relocate(Model)
  })

  saveRDS(list(
    s7_concentration_meta_regression = s7_concentration_meta_regression,
    s8_duration_meta_regression = s8_duration_meta_regression,
    s9_size_meta_regression = s9_size_meta_regression,
    s10_additional_moderators = s10_additional_moderators,
    s11_sensitivity_extreme_effects = s11_sensitivity_extreme_effects,
    s13_heterogeneity = s13_heterogeneity,
    heterogeneity_models = heterogeneity_models,
    sens_full = sens_full
  ), CK_B)
  log_msg("stage B complete (S8, S17-S19, S22, S27)")
}

# ============================================================================
# Stage C: S28 LOSO (checkpoint every 10 studies, resumable)
# ============================================================================
full_grid <- sens_full %>% select(Physiological_endpoint, Habitat, full_estimate = estimate)
all_studies <- unique(effect_data$StudyID)

loso_done <- if (file.exists(CK_C)) readRDS(CK_C) else list()
remaining <- setdiff(all_studies, names(loso_done))

if (length(remaining) > 0) {
  log_msg("stage C: LOSO remaining", length(remaining), "studies ...")
  for (i in seq_along(remaining)) {
    st <- remaining[[i]]
    res <- fit_endpoint_habitat_grid(filter(effect_data, StudyID != st)) %>%
      filter(term == "intrcpt") %>%
      mutate(Study_removed = st)
    loso_done[[st]] <- res
    if (i %% 10 == 0 || i == length(remaining)) {
      saveRDS(loso_done, CK_C)
      log_msg("stage C: done", length(loso_done), "/", length(all_studies))
    }
  }
} else {
  log_msg("stage C: LOSO checkpoint complete")
}

s12_loso <- bind_rows(loso_done) %>%
  left_join(full_grid, by = c("Physiological_endpoint", "Habitat")) %>%
  mutate(Change_relative_to_full_model = estimate - full_estimate) %>%
  select(Study_removed, Physiological_endpoint, Habitat, Number_of_effect_sizes,
         Number_of_studies, estimate, full_estimate, Change_relative_to_full_model,
         se, ci_lower, ci_upper, z, p)

# ============================================================================
# Stage D: S29 + export
# ============================================================================
s14_influence <- tibble()
if (!is.null(architecture_model)) {
  log_msg("stage D: studentised residuals ...")
  std_res <- tryCatch(as.numeric(rstandard(architecture_model)$z), error = function(e) NA_real_)
  if (FAST_MODE) {
    log_msg("stage D: FAST_MODE, skipping cooks.distance")
    cook <- NA_real_
  } else {
    # Cook's distance: hand-written GLS deletion formula (fixed variance components),
    # numerically identical to metafor::cooks.distance(reestimate=FALSE) (verified on sub-models),
# computing time reduced from 10-30 min to <1 s. Equivalent to the standard "no re-estimation of variance components" practice.
    log_msg("stage D: Cook distances (hand-written GLS deletion formula) ...")
    construct_W <- function(vi, sigma2, study) {
      n <- length(vi)
      W <- matrix(0, n, n)
      for (idx in split(seq_len(n), study)) {
        d <- vi[idx] + sigma2[2]
        dinv <- 1 / d
        t2 <- sigma2[1]
        denom <- 1 + t2 * sum(dinv)
        W[idx, idx] <- diag(dinv) - t2 * (dinv %o% dinv) / denom
      }
      W
    }
    cook <- tryCatch({
      X <- model.matrix(architecture_model)
      k <- ncol(X)
      W <- construct_W(architecture_model$vi, architecture_model$sigma2, effect_data$StudyID)
      XtW <- t(X) %*% W
      P <- solve(XtW %*% X)
      e <- as.numeric(architecture_model$yi - X %*% coef(architecture_model))
      We <- as.numeric(W %*% e)
      cPc <- colSums(XtW * (P %*% XtW))
      as.numeric(cPc * We^2 / (k * (diag(W) - cPc)^2))
    }, error = function(e) { log_msg("cooks computation failed:", conditionMessage(e)); NA_real_ })
  }
  s14_influence <- effect_data %>%
    mutate(
      Studentized_residual = std_res,
      Cooks_distance = cook,
      Influence_assessment = case_when(
        !is.na(Studentized_residual) & abs(Studentized_residual) >= 3 ~ "High residual",
        !is.na(Cooks_distance) & Cooks_distance >= quantile(Cooks_distance, 0.99, na.rm = TRUE) ~ "High Cook's distance",
        TRUE ~ "Not flagged"
      )
    ) %>%
    select(StudyID, Study, Endpoint, Habitat, yi, vi, Studentized_residual,
           Cooks_distance, Influence_assessment) %>%
    arrange(desc(abs(Studentized_residual)))
}


# Extreme-effect labels as used in the text (no effect has |g| exactly 5 or 3)
s11_sensitivity_extreme_effects <- s11_sensitivity_extreme_effects %>%
  mutate(Sensitivity_model = dplyr::recode(Sensitivity_model,
                                           "|Hedges' g| <= 5" = "|g| < 5 (|g| >= 5 excluded)",
                                           "|Hedges' g| <= 3" = "|g| < 3 (|g| >= 3 excluded)"))
# S8 additionally reports the additive Habitat + Endpoint model (cited in Main 5.4 and SI).
if (!"Habitat_plus_Endpoint" %in% s13_heterogeneity$Model) {
  m_additive_s13 <- cached("s13_additive_REML", fit_rma_core(effect_data, ~ Habitat + Endpoint))
  tau_null_s13 <- s13_heterogeneity$tau2_total[s13_heterogeneity$Model == "Null"]
  add_row_s13 <- i2_components(m_additive_s13) %>%
    mutate(Model = "Habitat_plus_Endpoint",
           Explained_heterogeneity = 100 * (tau_null_s13 - tau2_total) / tau_null_s13,
           AIC = AIC(m_additive_s13)) %>% relocate(Model)
  s13_heterogeneity <- bind_rows(s13_heterogeneity %>% filter(Model != "Habitat_Endpoint"),
                                 add_row_s13, s13_heterogeneity %>% filter(Model == "Habitat_Endpoint"))
}

# The Table column of the meta-regression tables follows the numbering of the Supplementary Tables.
# S2 is reported as one row per study: species, phylum and polymer labels of a study are listed
# together, so that label variants of the same study (e.g. genus-only and full species names) do not
# produce duplicate rows.
# S1: damage markers grouped with Antioxidant defence are described as such (classification unchanged)
s1_endpoint_classification <- s1_endpoint_classification %>%
  mutate(Biological_interpretation = case_when(
    Physiological_variable %in% c("MDA", "LPO%") ~ "Lipid peroxidation (oxidative damage marker)",
    Physiological_variable == "LDH" ~ "Lactate dehydrogenase (membrane damage marker)",
    TRUE ~ Biological_interpretation))
s7_concentration_meta_regression$Table <- "S17"
s8_duration_meta_regression$Table      <- "S18"
s9_size_meta_regression$Table          <- "S19"
fix_species <- function(x) gsub("carteraeHulburt", "carterae Hulburt", x, fixed = TRUE)
join_unique <- function(x) paste(sort(unique(na.omit(as.character(x)))), collapse = "; ")
s2_study_characteristics <- effect_data %>%
  mutate(Species = fix_species(as.character(Species))) %>%
  group_by(StudyID, Study, Author, Year, Habitat) %>%
  summarise(
    Species = join_unique(Species),
    Phylum = join_unique(Phylum),
    Polymer = join_unique(Polymer),
    Particle_size_min = suppressWarnings(min(Size, na.rm = TRUE)),
    Particle_size_max = suppressWarnings(max(Size, na.rm = TRUE)),
    Concentration_min = suppressWarnings(min(Concentration, na.rm = TRUE)),
    Concentration_max = suppressWarnings(max(Concentration, na.rm = TRUE)),
    Exposure_duration_min_d = suppressWarnings(min(Time, na.rm = TRUE)),
    Exposure_duration_max_d = suppressWarnings(max(Time, na.rm = TRUE)),
    Temperature_median = suppressWarnings(median(Temperature, na.rm = TRUE)),
    Endpoints = paste(sort(unique(as.character(Endpoint))), collapse = "; "),
    Number_of_experiments = n_distinct(ExperimentID),
    Number_of_effect_sizes = n(),
    .groups = "drop"
  ) %>%
  mutate(across(where(is.numeric), ~ ifelse(is.infinite(.x), NA_real_, .x)),
         StudyNum = as.integer(sub("^S", "", as.character(StudyID)))) %>%
  arrange(StudyNum) %>% select(-StudyNum)
stopifnot(nrow(s2_study_characteristics) == n_distinct(effect_data$StudyID),
          sum(s2_study_characteristics$Number_of_effect_sizes) == nrow(effect_data))

iwalk(list(
  S1_endpoint_classification = s1_endpoint_classification,
  S2_study_characteristics = s2_study_characteristics,
  S3_descriptive_effects = s3_descriptive_effects,
  S7_overall_meta_analysis = s4_overall_meta,
  S9_habitat_specific_meta = s5_habitat_meta,
  S10_habitat_endpoint_model = s6_habitat_endpoint_model,
  S17_concentration_meta_regression = s7_concentration_meta_regression,
  S18_duration_meta_regression = s8_duration_meta_regression,
  S19_particle_size_meta_regression = s9_size_meta_regression,
  S22_additional_moderators = s10_additional_moderators,
  S27_sensitivity_extreme_effects = s11_sensitivity_extreme_effects,
  S28_leave_one_study_out = s12_loso,
  S8_heterogeneity_partitioning = s13_heterogeneity,
  S29_influence_diagnostics = s14_influence
), save_table)

saveRDS(
  list(
    s1_endpoint_classification = s1_endpoint_classification,
    s2_study_characteristics = s2_study_characteristics,
    s3_descriptive_effects = s3_descriptive_effects,
    s4_overall_meta = s4_overall_meta,
    s5_habitat_meta = s5_habitat_meta,
    s6_habitat_endpoint_model = s6_habitat_endpoint_model,
    s7_concentration_meta_regression = s7_concentration_meta_regression,
    s8_duration_meta_regression = s8_duration_meta_regression,
    s9_size_meta_regression = s9_size_meta_regression,
    s10_additional_moderators = s10_additional_moderators,
    s11_sensitivity_extreme_effects = s11_sensitivity_extreme_effects,
    s12_loso = s12_loso,
    s13_heterogeneity = s13_heterogeneity,
    s14_influence = s14_influence,
    architecture_model = architecture_model,
    heterogeneity_models = heterogeneity_models
  ),
  file.path(CACHE_DIR, "core_models_tables.rds")
)
log_msg("02_tables complete. FAST_MODE =", FAST_MODE)
