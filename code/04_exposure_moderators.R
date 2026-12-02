# ============================================================================
# 04_exposure_moderators.R
# Exposure gradients and evidence-base composition
#   Part 1 (moderators): concentration, duration and nominal particle size (log10)
#     A  habitat-specific ranges and marginal overlap                                -> S20
#     B  two-way models: Endpoint + Habitat x M (habitat slopes, slope difference)
#     C  three-way models: Habitat x M x Endpoint; omnibus tests (conventional and
#        CR2/HTZ) and per-endpoint slope differences (CR2, finite-sample df)       -> ED Fig. 3a
#     D  linear vs quadratic vs natural-spline (ML, LRT)                             -> S21
#   Part 2 (composition): habitat distributions of covariates, habitat-exclusive levels,
#     adjusted and restricted models M0-M4                                           -> S15, S16
# ============================================================================
if (!exists(".np_setup")) source(file.path("code", "00_setup.R"))
log_msg("04_exposure_moderators")
MOD_DIR <- file.path(DIAG_DIR, "moderators"); dir.create(MOD_DIR, showWarnings = FALSE)
`%||%` <- function(a, b) if (is.null(a)) b else a
save_part <- function(x, name) { readr::write_csv(x, file.path(MOD_DIR, paste0(name, ".csv")), na = ""); invisible(x) }
effect_data_all <- effect_data

# Moderator configuration: log column + raw column + label
moderators <- list(
  list(log = "log_Concentration", raw = "Concentration", label = "Concentration", unit = "mg/L"),
  list(log = "log_Time",          raw = "Time",          label = "Duration",      unit = "d"),
  list(log = "log_Size",          raw = "Size",          label = "Particle size", unit = "nm")
)

get_model <- function(key, dat, mods, method = "REML") cached(paste0("mod_", key), fit_rma(dat, mods, method = method))

# Locate terms in the coefficient vector by name (handles both a:b and b:a orders)
find_col <- function(cnames, term1, term2 = NULL, term3 = NULL) {
  terms <- c(term1, term2, term3)
  idx <- which(vapply(strsplit(cnames, ":"),
                      function(parts) setequal(parts, terms), logical(1)))
  if (length(idx) == 0) return(NA_integer_)
  idx[1]
}

ep_levels <- levels(effect_data$Endpoint)

# ============================================================================
# A. Descriptive comparison (common support)
# ============================================================================
log_msg("A. Descriptive comparison of moderator distributions ...")
desc <- map_dfr(moderators, function(md) {
  map_dfr(c("freshwater", "marine"), function(hb) {
    d <- effect_data %>% filter(Habitat == hb, !is.na(.data[[md$log]]))
    tibble(
      Moderator = md$label, Unit = md$unit, Habitat = hb,
      n_effects = nrow(d), n_studies = n_distinct(d$StudyID),
      raw_min = min(d[[md$raw]], na.rm = TRUE),
      raw_median = median(d[[md$raw]], na.rm = TRUE),
      raw_max = max(d[[md$raw]], na.rm = TRUE)
    )
  })
})

# Common support: overlap of the two habitats' ranges, and the share of each habitat's observations inside it
support <- map_dfr(moderators, function(md) {
  fw <- effect_data %>% filter(Habitat == "freshwater", !is.na(.data[[md$log]])) %>% pull(md$raw)
  ma <- effect_data %>% filter(Habitat == "marine",    !is.na(.data[[md$log]])) %>% pull(md$raw)
  lo <- max(min(fw), min(ma)); hi <- min(max(fw), max(ma))
  tibble(
    Moderator = md$label, Unit = md$unit,
    overlap_lower = lo, overlap_upper = hi,
    overlap_exists = lo < hi,
    pct_freshwater_in_overlap = round(100 * mean(fw >= lo & fw <= hi), 1),
    pct_marine_in_overlap     = round(100 * mean(ma >= lo & ma <= hi), 1)
  )
})

save_part(desc, "moderators_A_moderator_ranges_by_habitat")
save_part(support, "moderators_A_common_support")
print(desc); print(support)

# ============================================================================
# B + C. Two-way / three-way interaction models per moderator
# ============================================================================
slopes_2way_all <- list()
slopes_3way_all <- list()
omnibus_all <- list()
cr2_all <- list()

for (md in moderators) {
  M <- md$log
  log_msg("====== Moderator:", md$label, "(", M, ") ======")
  dat <- effect_data %>% filter(!is.na(.data[[M]])) %>%
    mutate(StudyID = droplevels(StudyID))
  log_msg("available data:", nrow(dat), "effect sizes /", n_distinct(dat$StudyID), "studies")

  # Per-habitat study counts (for exploratory flagging)
  cell_n <- dat %>% group_by(Habitat, Endpoint) %>%
    summarise(n_studies = n_distinct(StudyID), n_effects = n(), .groups = "drop")
  save_part(cell_n, paste0("moderators_C_cell_counts_", md$label))

  f2 <- as.formula(paste("~ Endpoint + Habitat *", M))
  f3 <- as.formula(paste("~ Habitat *", M, "* Endpoint"))

  # ---------- B. Two-way interaction ----------
  m2 <- get_model(paste0("twoway_", md$label), dat, f2)
  if (!is.null(m2)) {
    cf <- coef(m2); Vb <- vcov(m2); cn <- names(cf)
    col_M  <- find_col(cn, M)
    col_hM <- find_col(cn, "Habitatmarine", M)

    slope_rows <- map_dfr(c("freshwater", "marine"), function(hb) {
      x <- numeric(length(cf)); names(x) <- cn; x[col_M] <- 1
      if (hb == "marine" && !is.na(col_hM)) x[col_hM] <- 1
      est <- sum(x * cf); se <- sqrt(as.numeric(t(x) %*% Vb %*% x))
      tibble(Moderator = md$label, Model = "Two-way (Endpoint additive)", Habitat = hb,
             slope = est, se = se, ci_lower = est - 1.96 * se, ci_upper = est + 1.96 * se,
             z = est / se, p_exact = 2 * pnorm(-abs(est / se)))
    })
    # Slope difference = the Habitatmarine:M coefficient itself
    if (!is.na(col_hM)) {
      est <- cf[col_hM]; se <- sqrt(Vb[col_hM, col_hM])
      slope_rows <- bind_rows(slope_rows, tibble(
        Moderator = md$label, Model = "Two-way (Endpoint additive)",
        Habitat = "marine − freshwater (slope difference)",
        slope = est, se = se, ci_lower = est - 1.96 * se, ci_upper = est + 1.96 * se,
        z = est / se, p_exact = 2 * pnorm(-abs(est / se))))
    }
    slopes_2way_all[[md$label]] <- slope_rows
    save_part(slope_rows, paste0("moderators_B_slopes_twoway_", md$label))
    print(slope_rows)

    # Two-way interaction test = the single Habitatmarine:M term (df=1), identical to the slope-difference test
    if (!is.na(col_hM)) {
      z_int <- cf[col_hM] / sqrt(Vb[col_hM, col_hM])
      omnibus_all[[paste0(md$label, " | two-way")]] <- tibble(
        Moderator = md$label, Model = "Two-way",
        Test = "Habitat × M interaction (single term, df=1; identical to slope-difference test)",
        QM = z_int^2, df = 1, p_value = 2 * pnorm(-abs(z_int)))
    }
  }

  # ---------- C. Three-way interaction ----------
  m3 <- get_model(paste0("threeway_", md$label), dat, f3)
  if (!is.null(m3)) {
    cf <- coef(m3); Vb <- vcov(m3); cn <- names(cf)
    col_M  <- find_col(cn, M)
    col_hM <- find_col(cn, "Habitatmarine", M)

    # Row indices of three-way terms (for the omnibus test)
    threeway_rows <- which(vapply(strsplit(cn, ":"), function(p)
      length(p) == 3 && "Habitatmarine" %in% p && M %in% p, logical(1)))

    omnibus_all[[paste0(md$label, " | three-way")]] <- tibble(
      Moderator = md$label, Model = "Three-way",
      Test = "Habitat × M × Endpoint (omnibus QM on three-way terms)",
      QM = as.numeric(m3$QM), df = length(threeway_rows),
      p_value = if (length(threeway_rows) > 0)
        pchisq(qchisq(1 - as.numeric(m3$QMp), as.numeric(m3$QMdf[1])),
               df = length(threeway_rows), lower.tail = FALSE) * NA_real_ else NA_real_)
    # Note: m3$QMp tests the full model; the three-way omnibus needs a separate constraint test (below)

    # Three-way omnibus: constrain all three-way terms to 0
    if (length(threeway_rows) > 0) {
      L0 <- matrix(0, nrow = length(threeway_rows), ncol = length(cf))
      for (i in seq_along(threeway_rows)) L0[i, threeway_rows[i]] <- 1
      b0 <- as.numeric(L0 %*% cf)
      V0 <- L0 %*% Vb %*% t(L0)
      qm3 <- as.numeric(t(b0) %*% solve(V0) %*% b0)
      omnibus_all[[paste0(md$label, " | three-way")]] <- tibble(
        Moderator = md$label, Model = "Three-way",
        Test = "Habitat × M × Endpoint (omnibus, all three-way terms = 0)",
        QM = qm3, df = length(threeway_rows),
        p_value = pchisq(qm3, df = length(threeway_rows), lower.tail = FALSE))
    }

    # Habitat x endpoint slopes + per-endpoint slope differences
    slope_cells <- map_dfr(ep_levels, function(ep) {
      # Endpoint<level>:M or M:Endpoint<level>; find_col handles both orders
      col_eM  <- if (ep == ep_levels[1]) NA_integer_ else find_col(cn, paste0("Endpoint", ep), M)
      col_hMep <- if (ep == ep_levels[1]) NA_integer_ else find_col(cn, "Habitatmarine", M, paste0("Endpoint", ep))

      map_dfr(c("freshwater", "marine"), function(hb) {
        x <- numeric(length(cf)); names(x) <- cn; x[col_M] <- 1
        if (hb == "marine" && !is.na(col_hM)) x[col_hM] <- x[col_hM] + 1
        if (!is.na(col_eM)) x[col_eM] <- x[col_eM] + 1
        if (hb == "marine" && !is.na(col_hMep)) x[col_hMep] <- x[col_hMep] + 1
        est <- sum(x * cf); se <- sqrt(as.numeric(t(x) %*% Vb %*% x))
        tibble(Moderator = md$label, Endpoint = ep, Habitat = hb,
               slope = est, se = se, ci_lower = est - 1.96 * se, ci_upper = est + 1.96 * se,
               z = est / se, p_exact = 2 * pnorm(-abs(est / se)))
      })
    })

    # Per-endpoint slope differences (marine - freshwater)
    diffs <- map_dfr(ep_levels, function(ep) {
      col_hMep <- if (ep == ep_levels[1]) NA_integer_ else find_col(cn, "Habitatmarine", M, paste0("Endpoint", ep))
      x <- numeric(length(cf)); names(x) <- cn
      if (!is.na(col_hM)) x[col_hM] <- 1
      if (!is.na(col_hMep)) x[col_hMep] <- x[col_hMep] + 1
      est <- sum(x * cf); se <- sqrt(as.numeric(t(x) %*% Vb %*% x))
      tibble(Moderator = md$label, Endpoint = ep,
             slope_diff_marine_minus_freshwater = est, se = se,
             ci_lower = est - 1.96 * se, ci_upper = est + 1.96 * se,
             z = est / se, p_exact = 2 * pnorm(-abs(est / se)))
    }) %>% mutate(p_holm = p.adjust(p_exact, method = "holm"))

    # Merge study counts and flag exploratory cells
    slope_cells <- slope_cells %>%
      left_join(cell_n, by = c("Habitat", "Endpoint")) %>%
      mutate(Exploratory = n_studies < 4)
    diffs <- diffs %>%
      left_join(cell_n %>% group_by(Endpoint) %>%
                  summarise(min_cell_studies = min(n_studies), .groups = "drop"),
                by = "Endpoint") %>%
      mutate(Exploratory = min_cell_studies < 4)

    slopes_3way_all[[md$label]] <- list(cells = slope_cells, diffs = diffs)
    save_part(slope_cells, paste0("moderators_C_slopes_by_habitat_endpoint_", md$label))
    save_part(diffs, paste0("moderators_C_slope_differences_", md$label))
    print(diffs)

    # ---------- C2. CR2 cluster-robust ----------
    log_msg("CR2 cluster-robust inference (", md$label, "three-way model) ...")
    V_cr2 <- vcovCR(m3, cluster = dat$StudyID, type = "CR2")

    if (length(threeway_rows) > 0) {
      wald3 <- Wald_test(m3, constraints = constrain_zero(threeway_rows),
                         vcov = V_cr2, test = "HTZ")
      cr2_all[[paste0(md$label, " | omnibus")]] <- tibble(
        Moderator = md$label,
        Test = "Omnibus Wald of three-way interaction (CR2, HTZ)",
        F_stat = as.numeric(wald3$Fstat), df_num = as.numeric(wald3$df_num),
        df_den = as.numeric(wald3$df_denom), p_value = as.numeric(wald3$p_val))
    }

    # Per-endpoint slope differences with finite-sample CR2 (HTZ df); not the normal approximation
    Ld <- t(sapply(ep_levels, function(ep) {
      col_hMep <- if (ep == ep_levels[1]) NA_integer_ else find_col(cn, "Habitatmarine", M, paste0("Endpoint", ep))
      x <- numeric(length(cf)); names(x) <- cn
      if (!is.na(col_hM)) x[col_hM] <- 1
      if (!is.na(col_hMep)) x[col_hMep] <- x[col_hMep] + 1
      if (ep != ep_levels[1] && is.na(col_hMep)) x[] <- NA   # three-way term not estimable
      x }))
    rownames(Ld) <- ep_levels
    diffs_cr2 <- cr2_linear_tests(m3, Ld, dat$StudyID) %>%
      transmute(Moderator = md$label, Endpoint = row, slope_diff_marine_minus_freshwater = estimate,
                se_cr2, df, ci_lower, ci_upper, t, p_exact = p) %>%
      mutate(p_holm = p.adjust(p_exact, method = "holm"))
    cr2_all[[paste0(md$label, " | diffs")]] <- diffs_cr2
    save_part(diffs_cr2, paste0("moderators_C_slope_differences_CR2_", md$label))
    print(diffs_cr2)
  }
}

omnibus_tbl <- bind_rows(omnibus_all)
save_part(omnibus_tbl, "moderators_BC_omnibus_tests")
print(omnibus_tbl)

cr2_omnibus_tbl <- bind_rows(cr2_all[grepl("omnibus", names(cr2_all))])
save_part(cr2_omnibus_tbl, "moderators_C_omnibus_CR2")
print(cr2_omnibus_tbl)

# ============================================================================
# D. Formal nonlinearity comparison (per moderator x habitat: linear vs quadratic vs spline, ML + LRT)
# ============================================================================
log_msg("D. Formal nonlinearity comparison (ML refits) ...")
nonlin_all <- list()

for (md in moderators) {
  M <- md$log
  for (hb in c("freshwater", "marine")) {
    dat <- effect_data %>% filter(Habitat == hb, !is.na(.data[[M]])) %>%
      mutate(StudyID = droplevels(StudyID))
    if (nrow(dat) < 30) { log_msg(md$label, hb, ": insufficient data, skipped"); next }
    key <- paste0("nonlin_", md$label, "_", hb)

    m_lin  <- get_model(paste0(key, "_linear"), dat,
                        as.formula(paste("~ Endpoint +", M)), method = "ML")
    m_quad <- get_model(paste0(key, "_quad"), dat,
                        as.formula(paste("~ Endpoint +", M, "+ I(", M, "^2)")), method = "ML")
    m_spl  <- get_model(paste0(key, "_spline"), dat,
                        as.formula(paste("~ Endpoint + ns(", M, ", df = 3)")), method = "ML")
    if (is.null(m_lin) || is.null(m_quad) || is.null(m_spl)) next

    lrt_quad <- anova(m_lin, m_quad)
    lrt_spl  <- anova(m_lin, m_spl)
    nonlin_all[[paste(md$label, hb)]] <- tibble(
      Moderator = md$label, Habitat = hb,
      n_effects = nrow(dat), n_studies = n_distinct(dat$StudyID),
      AIC_linear = AIC(m_lin), AIC_quad = AIC(m_quad), AIC_spline = AIC(m_spl),
      LRT_linear_vs_quad_chisq = as.numeric(lrt_quad$LRT),
      LRT_linear_vs_quad_p = as.numeric(lrt_quad$pval),
      LRT_linear_vs_spline_chisq = as.numeric(lrt_spl$LRT),
      LRT_linear_vs_spline_p = as.numeric(lrt_spl$pval),
      nonlinear_supported = (as.numeric(lrt_quad$pval) < 0.05) | (as.numeric(lrt_spl$pval) < 0.05)
    )
  }
}

# Fitted curves for Extended Data Fig. 4b: marine concentration, Growth reference endpoint
local({
  M <- "log_Concentration"
  dat <- effect_data %>% filter(Habitat == "marine", !is.na(.data[[M]])) %>% mutate(StudyID = droplevels(StudyID))
  key <- "nonlin_Concentration_marine"
  m_lin <- get_model(paste0(key, "_linear"), dat, as.formula(paste("~ Endpoint +", M)), method = "ML")
  m_spl <- get_model(paste0(key, "_spline"), dat, as.formula(paste("~ Endpoint + ns(", M, ", df = 3)")), method = "ML")
  if (is.null(m_lin) || is.null(m_spl)) return(invisible())
  grid <- seq(min(dat[[M]]), max(dat[[M]]), length.out = 200)
  n_ep <- sum(grepl("^Endpoint", rownames(coef(summary(m_lin)))))
  basis <- predict(splines::ns(dat[[M]], df = 3), grid)
  p_lin <- predict(m_lin, newmods = cbind(matrix(0, length(grid), n_ep), grid))
  p_spl <- predict(m_spl, newmods = cbind(matrix(0, length(grid), n_ep), basis))
  curve <- bind_rows(
    tibble(model = "Linear", log10_concentration = grid, pred = p_lin$pred, ci_lower = p_lin$ci.lb, ci_upper = p_lin$ci.ub),
    tibble(model = "Natural spline (df = 3)", log10_concentration = grid, pred = p_spl$pred, ci_lower = p_spl$ci.lb, ci_upper = p_spl$ci.ub))
  save_diag(curve, "ED4b_marine_concentration_curves")
  save_diag(dat %>% filter(Endpoint == "Growth") %>% transmute(StudyID, log10_concentration = .data[[M]], g = yi),
            "ED4b_marine_growth_points")
})
nonlin_tbl <- bind_rows(nonlin_all)
save_part(nonlin_tbl, "moderators_D_nonlinearity_tests")
print(nonlin_tbl)


# ============================================================================
# Part 2. Evidence-base composition and structural confounding
# ============================================================================
effect_data <- effect_data_all
effect_data <- effect_data %>%
  mutate(
         Year_c = Year - median(Year, na.rm = TRUE),
         Temperature_c = Temperature - mean(Temperature, na.rm = TRUE))

get_model <- function(key, dat, mods) cached(paste0("conf_", key), fit_rma(dat, mods))

ep_levels <- levels(effect_data$Endpoint)

# ============================================================================
# A. Descriptive comparison table
# ============================================================================
log_msg("A. Freshwater vs marine covariate distributions ...")

# Categorical variables: per-level share of effect sizes and study counts within each habitat
cat_vars <- c("Phylum", "Polymer", "ConcentrationGroup", "TimeGroup", "SizeGroup")
desc_cat <- map_dfr(cat_vars, function(v) {
  effect_data %>%
    group_by(Habitat, level = .data[[v]]) %>%
    summarise(n_effects = n(), n_studies = n_distinct(StudyID), .groups = "drop") %>%
    group_by(Habitat) %>%
    mutate(pct_effects = round(100 * n_effects / sum(n_effects), 1)) %>%
    ungroup() %>%
    mutate(Variable = v, .before = 1)
})
save_part(desc_cat, "composition_A_categorical_distributions")

# Continuous variables: median/range/study counts
cont_vars <- c("Concentration", "Time", "Size", "Temperature", "Year")
desc_cont <- map_dfr(cont_vars, function(v) {
  effect_data %>%
    filter(!is.na(.data[[v]])) %>%
    group_by(Habitat) %>%
    summarise(n_effects = n(), n_studies = n_distinct(StudyID),
              median = median(.data[[v]]), min = min(.data[[v]]), max = max(.data[[v]]),
              n_NA = sum(is.na(effect_data[[v]][effect_data$Habitat == first(Habitat)])),
              .groups = "drop") %>%
    mutate(Variable = v, .before = 1)
})
save_part(desc_cont, "composition_A_continuous_distributions")
print(desc_cont)

# ============================================================================
# B. Structural-confounding diagnostic: habitat-exclusive levels
# ============================================================================
log_msg("B. Structural-confounding diagnostic ...")
excl <- map_dfr(c("Phylum", "Polymer"), function(v) {
  tab <- table(effect_data[[v]], effect_data$Habitat)
  map_dfr(rownames(tab), function(lv) {
    fw <- tab[lv, "freshwater"]; ma <- tab[lv, "marine"]
    tibble(Variable = v, Level = lv, n_freshwater = fw, n_marine = ma,
           exclusive_to = case_when(fw == 0 & ma > 0 ~ "marine",
                                    ma == 0 & fw > 0 ~ "freshwater",
                                    TRUE ~ "shared"))
  })
})
save_part(excl, "composition_B_structural_confounding")
cat("Exclusive-level counts:\n")
print(excl %>% count(Variable, exclusive_to))

shared_phyla   <- excl %>% filter(Variable == "Phylum",  exclusive_to == "shared") %>% pull(Level)
shared_polymer <- excl %>% filter(Variable == "Polymer", exclusive_to == "shared") %>% pull(Level)
log_msg("Phyla shared across habitats:", paste(shared_phyla, collapse = ", "))
log_msg("Polymers shared across habitats:", paste(shared_polymer, collapse = ", "))

# ============================================================================
# C. Adjusted-model series
# ============================================================================
log_msg("C. Fitting the adjusted-model series ...")

m0 <- cached("m_interaction", fit_rma(effect_data, ~ Habitat * Endpoint))

m1 <- get_model("M1_continuous", effect_data,
                ~ Habitat * Endpoint + log_Concentration + log_Time + log_Size + Year_c)

dat_t <- effect_data %>% filter(!is.na(Temperature)) %>% mutate(StudyID = droplevels(StudyID))
log_msg("temperature subset:", nrow(dat_t), "effect sizes /", n_distinct(dat_t$StudyID), "studies")
m2 <- get_model("M2_continuous_temperature", dat_t,
                ~ Habitat * Endpoint + log_Concentration + log_Time + log_Size + Year_c + Temperature_c)

dat_phy <- effect_data %>% filter(Phylum %in% shared_phyla) %>% mutate(StudyID = droplevels(StudyID))
log_msg("shared-taxon subset (Chlorophyta):", nrow(dat_phy), "effect sizes /", n_distinct(dat_phy$StudyID), "studies")
m3 <- get_model("M3_shared_phylum", dat_phy,
                ~ Habitat * Endpoint + log_Concentration + log_Time + log_Size + Year_c)

dat_pol <- effect_data %>% filter(Polymer %in% shared_polymer) %>%
  mutate(StudyID = droplevels(StudyID), Polymer = droplevels(factor(Polymer)))
log_msg("shared-polymer subset:", nrow(dat_pol), "effect sizes /", n_distinct(dat_pol$StudyID), "studies")
m4 <- get_model("M4_shared_polymer", dat_pol,
                ~ Habitat * Endpoint + Polymer + log_Concentration + log_Time + log_Size + Year_c)

# ============================================================================
# D. Per-endpoint freshwater-marine contrasts: M0 vs M1-M4
# ============================================================================
log_msg("D. Comparing freshwater-marine contrasts across models ...")

# Generic contrast builder: marine - freshwater, matched by name, missing coefficients skipped
contrasts_for <- function(m, label, dat) {
  if (is.null(m)) return(NULL)
  cf <- coef(m); Vb <- vcov(m); cn <- names(cf)
  hab_row <- which(cn == "Habitatmarine")
  if (length(hab_row) == 0) return(NULL)
  map_dfr(ep_levels, function(ep) {
    x <- numeric(length(cf)); names(x) <- cn
    x[hab_row] <- 1
    if (ep != ep_levels[1]) {
      nm <- paste0("Habitatmarine:Endpoint", ep)
      alt <- paste0("Endpoint", ep, ":Habitatmarine")
      if (nm %in% cn) x[nm] <- 1 else if (alt %in% cn) x[alt] <- 1
      else return(tibble(Model = label, Endpoint = ep, estimable = FALSE,
                         contrast_marine_minus_freshwater = NA_real_, se = NA_real_,
                         ci_lower = NA_real_, ci_upper = NA_real_,
                         z = NA_real_, p_exact = NA_real_,
                         n_effects = sum(dat$Endpoint == ep),
                         n_studies = n_distinct(dat$StudyID[dat$Endpoint == ep])))
    }
    est <- sum(x * cf); se <- sqrt(as.numeric(t(x) %*% Vb %*% x))
    tibble(Model = label, Endpoint = ep, estimable = TRUE,
           contrast_marine_minus_freshwater = est, se = se,
           ci_lower = est - 1.96 * se, ci_upper = est + 1.96 * se,
           z = est / se, p_exact = 2 * pnorm(-abs(est / se)),
           n_effects = sum(dat$Endpoint == ep),
           n_studies = n_distinct(dat$StudyID[dat$Endpoint == ep]))
  })
}

ct_all <- bind_rows(
  contrasts_for(m0, "M0 unadjusted", effect_data),
  contrasts_for(m1, "M1 + continuous design covariates", effect_data),
  contrasts_for(m2, "M2 + temperature (n=1103)", dat_t),
  contrasts_for(m3, "M3 Chlorophyta only", dat_phy),
  contrasts_for(m4, "M4 shared polymers", dat_pol)
)
save_part(ct_all, "composition_D_contrasts_all_models")

# Attenuation comparison: percent change relative to M0
wide <- ct_all %>%
  filter(estimable) %>%
  dplyr::select(Model, Endpoint, contrast_marine_minus_freshwater) %>%
  pivot_wider(names_from = Model, values_from = contrast_marine_minus_freshwater)
save_part(wide, "composition_D_contrasts_wide")

atten <- ct_all %>%
  filter(estimable, Model != "M0 unadjusted") %>%
  left_join(ct_all %>% filter(Model == "M0 unadjusted") %>%
              dplyr::select(Endpoint, m0_est = contrast_marine_minus_freshwater),
            by = "Endpoint") %>%
  mutate(attenuation_pct = round(100 * (abs(m0_est) - abs(contrast_marine_minus_freshwater)) /
                                   abs(m0_est), 1),
         sign_flip = sign(m0_est) != sign(contrast_marine_minus_freshwater))
save_part(atten, "composition_D_attenuation_vs_M0")

print(wide)

# ---------------------------------------------------------------------------
# Supplementary Table components
# ---------------------------------------------------------------------------
save_table(support %>% left_join(desc %>% select(Moderator, Habitat, n_effects, n_studies, raw_min, raw_median, raw_max) %>%
                                   pivot_wider(names_from = Habitat, values_from = c(n_effects, n_studies, raw_min, raw_median, raw_max)),
                                 by = "Moderator"), "S20_moderator_overlap")
save_table(nonlin_tbl, "S21_nonlinearity_tests")
save_table(bind_rows(omnibus_tbl %>% filter(Model == "Three-way") %>% transmute(Moderator, Inference = "Conventional (QM)", statistic = QM, df_num = df, df_den = NA_real_, p = p_value),
                     cr2_omnibus_tbl %>% transmute(Moderator, Inference = "CR2 study-clustered (HTZ)", statistic = F_stat, df_num, df_den, p = p_value)),
           "S21b_threeway_omnibus_tests")
save_table(bind_rows(cr2_all[grepl("diffs", names(cr2_all))]), "S21c_slope_differences_CR2")
save_table(desc_cat, "S15a_categorical_composition")
save_table(desc_cont, "S15b_continuous_distributions")
save_table(excl, "S15c_structural_overlap")
save_table(wide, "S16a_contrasts_M0_M4")
save_table(atten, "S16b_contrasts_M1_M4_full")
effect_data <- effect_data_all
log_msg("04_exposure_moderators complete")
