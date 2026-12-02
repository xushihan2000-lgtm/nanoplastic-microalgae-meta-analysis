# ============================================================================
# 03_dependence_robustness.R
# Habitat x Endpoint interaction, finite-sample study-clustered inference and robustness
# of the endpoint-specific Marine - Freshwater contrasts.
#   A  additive vs interaction model (REML and ML likelihood-ratio tests)
#   B  omnibus interaction test, conventional contrasts, marginal means
#   C  CR2 (clubSandwich, StudyID clusters, HTZ df) omnibus test and contrasts      -> S11
#   D  weighting sensitivity: g-dependent vs g-independent sampling variances       -> S12
#   E  aggregation to Study x reconstructed series x Endpoint (inverse-variance)    -> S13
#   F  cell support and prediction intervals                                        -> S6
#   G  heterogeneity decomposition                                                  -> S8 (part b)
#   H  lnRR as alternative effect-size metric                                       -> S14
#   I  S7 dispersion interpreted as SE (sensitivity)                                -> S14 note
# Design fact used in D and E: every comparison has n = 3 per group, so the sampling
# variance of Hedges' g is v = 2/3 + g^2/12, i.e. a function of g alone.
# ============================================================================
if (!exists(".np_setup")) source(file.path("code", "00_setup.R"))
log_msg("03_dependence_robustness")
ed <- effect_data
CK_A <- file.path(CACHE_DIR, "core_stage_A.rds")
CK_B <- file.path(CACHE_DIR, "core_stage_B.rds")

m_int <- cached("m_interaction",
  if (file.exists(CK_A)) readRDS(CK_A)$architecture_model else fit_rma(ed, ~ Habitat * Endpoint))
m_add <- cached("m_additive", fit_rma(ed, ~ Habitat + Endpoint))
stopifnot(!is.null(m_int), !is.null(m_add))

# ---------------------------------------------------------------------------
# A. Model comparison
# ---------------------------------------------------------------------------
m_add_ml <- cached("m_additive_ML",    fit_rma(ed, ~ Habitat + Endpoint, method = "ML"))
m_int_ml <- cached("m_interaction_ML", fit_rma(ed, ~ Habitat * Endpoint, method = "ML"))
lrt_reml <- anova(m_add, m_int); lrt_ml <- anova(m_add_ml, m_int_ml)
model_comparison <- tibble(
  Model = c("Additive (Habitat + Endpoint)", "Interaction (Habitat x Endpoint)"),
  n_coefficients = c(length(coef(m_add)), length(coef(m_int))),
  logLik_REML = c(logLik(m_add), logLik(m_int)), AIC = c(AIC(m_add), AIC(m_int)),
  AICc = c(AIC(m_add, correct = TRUE), AIC(m_int, correct = TRUE)), BIC = c(BIC(m_add), BIC(m_int)),
  sigma2_study = c(m_add$sigma2[1], m_int$sigma2[1]), sigma2_effect = c(m_add$sigma2[2], m_int$sigma2[2]))
lrt_tbl <- tibble(Test = c("Likelihood-ratio test, REML fits (indicative)", "Likelihood-ratio test, ML refits"),
                  chisq = c(lrt_reml$LRT, lrt_ml$LRT), df = c(lrt_reml$parms.f - lrt_reml$parms.r, lrt_ml$parms.f - lrt_ml$parms.r),
                  p = c(lrt_reml$pval, lrt_ml$pval))
save_diag(model_comparison, "interaction_model_comparison")
save_diag(lrt_tbl, "interaction_LRT")
# ML fit statistics cited in SI Results 2 (log-likelihood, AIC, AICc, BIC of the ML refits)
ml_fitstats <- tibble(
  Model = c("Additive (Habitat + Endpoint)", "Interaction (Habitat x Endpoint)"),
  logLik_ML = c(logLik(m_add_ml), logLik(m_int_ml)),
  AIC_ML = c(AIC(m_add_ml), AIC(m_int_ml)),
  AICc_ML = c(AIC(m_add_ml, correct = TRUE), AIC(m_int_ml, correct = TRUE)),
  BIC_ML = c(BIC(m_add_ml), BIC(m_int_ml)))
save_diag(ml_fitstats, "interaction_ML_fitstats")

# ---------------------------------------------------------------------------
# B + C. Omnibus tests and contrasts (S11)
# ---------------------------------------------------------------------------
int_rows <- grep("^Habitatmarine:", names(coef(m_int)))
om_conv <- anova(m_int, btt = int_rows)
Vc_int <- vcovCR(m_int, cluster = ed$StudyID, type = "CR2")
om_cr2 <- Wald_test(m_int, constraints = constrain_zero(int_rows), vcov = Vc_int, test = "HTZ")
s22_omnibus <- tibble(
  Inference = c("Conventional (QM)", "CR2 study-clustered (HTZ)"),
  statistic = c(om_conv$QM, om_cr2$Fstat), df_num = c(om_conv$QMdf[1], om_cr2$df_num),
  df_den = c(NA, om_cr2$df_denom), p = c(om_conv$QMp, om_cr2$p_val))
ct_conv <- contrasts_conventional(m_int, "Conventional")
ct_cr2  <- contrasts_cr2(m_int, ed$StudyID, "CR2 study-clustered (HTZ df)")
save_table(ct_conv, "S11a_contrasts_conventional")
save_table(ct_cr2,  "S11b_contrasts_CR2")
save_table(s22_omnibus, "S11c_interaction_omnibus")

emm <- map_dfr(EP_LEVELS, function(ep) map_dfr(c("freshwater", "marine"), function(hb) {
  cf <- coef(m_int); x <- setNames(numeric(length(cf)), names(cf)); x["intrcpt"] <- 1
  if (hb == "marine") x["Habitatmarine"] <- 1
  if (ep != EP_LEVELS[1]) { x[paste0("Endpoint", ep)] <- 1
    if (hb == "marine") x[paste0("Habitatmarine:Endpoint", ep)] <- 1 }
  est <- sum(x * cf); se <- sqrt(as.numeric(t(x) %*% vcov(m_int) %*% x))
  tibble(Endpoint = ep, Habitat = hb, estimate = est, se = se,
         ci_lower = est - 1.96 * se, ci_upper = est + 1.96 * se, pi_se = sqrt(se^2 + sum(m_int$sigma2)))
}))

# ---------------------------------------------------------------------------
# D. Weighting sensitivity (S12)
# With n = 3 + 3 everywhere, v_i = 2/3 + g_i^2/12: large |g| receive small weights only
# because they are large. The g-independent alternative assigns every effect the same
# sampling variance (identical design), i.e. 2/3 + mean(g^2)/12.
# ---------------------------------------------------------------------------
design <- tibble(
  k = nrow(ed), studies = n_distinct(ed$StudyID), series = n_distinct(ed$ExperimentID),
  n_control = paste(sort(unique(ed$n_c)), collapse = ","), n_treatment = paste(sort(unique(ed$n_e)), collapse = ","),
  max_abs_diff_v_minus_formula = max(abs(ed$vi - (2/3 + ed$yi^2 / 12))),
  cor_sqrt_v_abs_g = cor(sqrt(ed$vi), abs(ed$yi)))
save_table(design, "S12a_design_facts")

ed$vi_const <- 2/3 + mean(ed$yi^2) / 12
fit_variant <- function(V, key) cached(key, fit_rma(ed, ~ Habitat * Endpoint, V = V))
variants <- list(
  list(key = "w_main",        label = "g-dependent v (primary model)",        V = ed$vi),
  list(key = "w_const_rho0",  label = "g-independent v, rho = 0",             V = ed$vi_const),
  list(key = "w_const_rho05", label = "g-independent v, working rho = 0.5",
       V = vcalc(vi = vi_const, cluster = StudyID, obs = EffectID, rho = 0.5, data = ed)),
  list(key = "w_const_rho09", label = "g-independent v, working rho = 0.9",
       V = vcalc(vi = vi_const, cluster = StudyID, obs = EffectID, rho = 0.9, data = ed)))
s23 <- map_dfr(variants, function(v) {
  m <- if (v$key == "w_main") m_int else fit_variant(v$V, v$key)
  left_join(contrasts_conventional(m, v$label) %>% select(Analysis, Endpoint, contrast, se, ci_lower, ci_upper, p),
            contrasts_cr2(m, ed$StudyID, v$label) %>%
              select(Analysis, Endpoint, se_cr2, df_cr2 = df, ci_lower_cr2 = ci_lower, ci_upper_cr2 = ci_upper,
                     p_cr2 = p, p_holm_cr2 = p_holm),
            by = c("Analysis", "Endpoint"))
})
save_table(s23 %>% filter(!grepl("working rho", Analysis)), "S12b_weighting_sensitivity_contrasts")
# With g-independent v, the working correlation is absorbed by the study-level variance component:
# point estimates are identical for rho = 0, 0.5 and 0.9 (shown in diagnostics).
save_diag(s23 %>% filter(grepl("g-independent", Analysis)), "weighting_g_independent_rho_invariance")

# Diagnostic only: working-rho models with the g-dependent v (former analysis).
# Combined with v = f(g), compound-symmetric correlation produces negative implicit weights.
implicit_weights <- function(m, dat, label) {
  M <- as.matrix(vcov(m, type = "obs")); X <- model.matrix(m); Mi <- solve(M)
  W <- solve(t(X) %*% Mi %*% X, t(X) %*% Mi); LW <- habitat_contrast_matrix(m) %*% W
  map_dfr(EP_LEVELS, function(ep) {
    w <- LW[ep, ]; om <- dat$Endpoint == ep & dat$Habitat == "marine"; of <- dat$Endpoint == ep & dat$Habitat == "freshwater"
    tibble(Variant = label, Endpoint = ep,
           pct_wrong_sign_weights = 100 * (sum(w[om] < 0) + sum(w[of] > 0)) / (sum(om) + sum(of)))
  })
}
rho_sensitivity <- map_dfr(c(0.3, 0.5, 0.7, 0.9), function(r) {
  m <- cached(paste0("w_vi_rho", r), fit_rma(ed, ~ Habitat * Endpoint,
              V = vcalc(vi = vi, cluster = StudyID, obs = EffectID, rho = r, data = ed)))
  left_join(contrasts_conventional(m, paste0("g-dependent v, working rho = ", r)) %>% select(Analysis, Endpoint, contrast),
            implicit_weights(m, ed, paste0("g-dependent v, working rho = ", r)) %>% rename(Analysis = Variant),
            by = c("Analysis", "Endpoint"))
})
save_diag(bind_rows(left_join(ct_conv %>% select(Analysis, Endpoint, contrast),
                              implicit_weights(m_int, ed, "Conventional") %>% rename(Analysis = Variant),
                              by = c("Analysis", "Endpoint")), rho_sensitivity),
          "working_rho_with_g_dependent_v")

# ---------------------------------------------------------------------------
# E. Aggregation (S13): one summary per Study x reconstructed series x Endpoint.
# Point estimate: inverse-variance weighted mean (weights always positive).
# Sampling variance: computed with an assumed within-cluster correlation (rho = 0.5; rho = 0 shown too).
# ---------------------------------------------------------------------------
ed$cluster <- interaction(ed$StudyID, ed$ExperimentID, ed$Endpoint, drop = TRUE)
aggregate_iv <- function(rho_var) {
  ed %>% group_by(cluster) %>% group_modify(function(d, k) {
    w <- (1 / d$vi) / sum(1 / d$vi); s <- sqrt(d$vi); V <- rho_var * outer(s, s); diag(V) <- d$vi
    tibble(StudyID = d$StudyID[1], ExperimentID = d$ExperimentID[1], Habitat = d$Habitat[1],
           Endpoint = d$Endpoint[1], n_effects = nrow(d), yi = sum(w * d$yi), vi = as.numeric(t(w) %*% V %*% w))
  }) %>% ungroup() %>%
    mutate(Endpoint = factor(Endpoint, levels = EP_LEVELS), Habitat = factor(Habitat, levels = c("freshwater", "marine")),
           StudyID = droplevels(StudyID), EffectID = factor(row_number()))
}
s24 <- map_dfr(c(0.5, 0), function(r) {
  agg <- aggregate_iv(r)
  m <- cached(paste0("m_aggregated_iv_rho", r), fit_rma(agg, ~ Habitat * Endpoint))
  lab <- paste0("Aggregated (inverse-variance; variance at rho = ", r, "; k = ", nrow(agg), ")")
  left_join(contrasts_conventional(m, lab) %>% select(Analysis, Endpoint, contrast, se, ci_lower, ci_upper, p),
            contrasts_cr2(m, agg$StudyID, lab) %>%
              select(Analysis, Endpoint, se_cr2, df_cr2 = df, ci_lower_cr2 = ci_lower, ci_upper_cr2 = ci_upper,
                     p_cr2 = p, p_holm_cr2 = p_holm), by = c("Analysis", "Endpoint"))
})
save_table(s24, "S13a_aggregated_contrasts")

# Why compound-symmetric GLS aggregation was not used: weights under rho = 0.5
cs_weights <- function(v, rho) { s <- sqrt(v); V <- rho * outer(s, s); diag(V) <- v; w <- solve(V, rep(1, length(v))); w / sum(w) }
agg_audit <- ed %>% group_by(cluster) %>% filter(n() >= 2) %>% group_modify(function(d, k) {
  w <- cs_weights(d$vi, 0.5); g_cs <- sum(w * d$yi); g_iv <- sum(d$yi / d$vi) / sum(1 / d$vi)
  tibble(n = nrow(d), any_negative_weight = any(w < -1e-12),
         outside_own_range = g_cs < min(d$yi) - 1e-9 | g_cs > max(d$yi) + 1e-9,
         sign_differs_from_iv = sign(g_cs) != sign(g_iv))
}) %>% ungroup()
save_diag(agg_audit, "aggregation_compound_symmetry_weight_audit")
save_table(tibble(clusters = n_distinct(ed$cluster), clusters_with_2plus_effects = nrow(agg_audit),
                  cs_rho05_negative_weights = sum(agg_audit$any_negative_weight),
                  cs_rho05_outside_own_range = sum(agg_audit$outside_own_range),
                  cs_rho05_sign_differs_from_iv = sum(agg_audit$sign_differs_from_iv)),
           "S13b_aggregation_weight_check")

# Stability summary across specifications (estimates only)
stab <- bind_rows(ct_conv %>% transmute(Specification = "Primary model", Endpoint, contrast),
                  s23 %>% filter(Analysis != "g-dependent v (primary model)") %>% transmute(Specification = Analysis, Endpoint, contrast),
                  s24 %>% transmute(Specification = Analysis, Endpoint, contrast)) %>%
  group_by(Endpoint) %>%
  mutate(same_sign_as_primary = sign(contrast) == sign(contrast[Specification == "Primary model"])) %>% ungroup()
save_table(stab, "S13c_contrast_stability_summary")

# ---------------------------------------------------------------------------
# F. Cell support and prediction intervals (S6)
# ---------------------------------------------------------------------------
cells <- ed %>% group_by(Habitat, Endpoint) %>%
  summarise(n_effects = n(), n_studies = n_distinct(StudyID),
            studies = paste(sort(unique(as.character(StudyID))), collapse = "; "), .groups = "drop") %>%
  mutate(Interpretation = ifelse(n_studies <= 3, "Exploratory", "Main analysis"))
s21 <- cells %>% left_join(emm %>% mutate(pi_lower = estimate - 1.96 * pi_se, pi_upper = estimate + 1.96 * pi_se) %>%
                             select(-pi_se), by = c("Habitat", "Endpoint"))
save_table(s21, "S6_cell_support_prediction_intervals")
m_overall <- cached("m_overall", fit_rma(ed, ~ 1))
save_diag(tibble(estimate = m_overall$b[1], ci_lower = m_overall$ci.lb, ci_upper = m_overall$ci.ub,
                 pi_lower = m_overall$b[1] - 1.96 * sqrt(m_overall$se^2 + sum(m_overall$sigma2)),
                 pi_upper = m_overall$b[1] + 1.96 * sqrt(m_overall$se^2 + sum(m_overall$sigma2))),
          "overall_effect_prediction_interval")

# ---------------------------------------------------------------------------
# G. Heterogeneity decomposition (S8 part b)
# ---------------------------------------------------------------------------
het <- if (file.exists(CK_B)) readRDS(CK_B)$heterogeneity_models else
  list(Null = cached("m_null", fit_rma(ed, ~ 1)), Habitat = fit_rma(ed, ~ Habitat), Endpoint = fit_rma(ed, ~ Endpoint))
w <- 1 / ed$vi; v0 <- (nrow(ed) - 1) / (sum(w) - sum(w^2) / sum(w))
decomp <- tibble(Model = c("Null", "Habitat only", "Endpoint only", "Additive", "Interaction"),
                 m = list(het$Null, het$Habitat, het$Endpoint, m_add, m_int)) %>%
  mutate(sigma2_between_study = map_dbl(m, ~ .x$sigma2[1]), sigma2_within_study = map_dbl(m, ~ .x$sigma2[2]),
         typical_sampling_variance = v0,
         total = sigma2_between_study + sigma2_within_study + typical_sampling_variance,
         pct_sampling = 100 * typical_sampling_variance / total, pct_within = 100 * sigma2_within_study / total,
         pct_between = 100 * sigma2_between_study / total,
         reduction_vs_null_pct = 100 * (sum(het$Null$sigma2) - (sigma2_between_study + sigma2_within_study)) / sum(het$Null$sigma2)) %>%
  select(-m)
save_table(decomp, "S8b_heterogeneity_decomposition")

# ---------------------------------------------------------------------------
# H. lnRR (S14)
# ---------------------------------------------------------------------------
d_pos <- ed %>% filter(mean_c > 0, mean_e > 0) %>% mutate(StudyID = droplevels(StudyID))
lr <- escalc(measure = "ROM", m1i = mean_e, sd1i = sd_e, n1i = n_e, m2i = mean_c, sd2i = sd_c, n2i = n_c, data = d_pos)
d_lnrr <- d_pos %>% mutate(yi = as.numeric(lr$yi), vi = as.numeric(lr$vi))
m_lnrr       <- cached("m_lnrr_interaction", fit_rma(d_lnrr, ~ Habitat * Endpoint))
m_lnrr_noext <- cached("m_lnrr_interaction_no_extreme",
                       fit_rma(d_lnrr %>% filter(!flag_extreme_5) %>% mutate(StudyID = droplevels(StudyID)), ~ Habitat * Endpoint))
m_g_noext    <- cached("m_g_interaction_no_extreme",
                       fit_rma(ed %>% filter(!flag_extreme_5) %>% mutate(StudyID = droplevels(StudyID)), ~ Habitat * Endpoint))
pool_cells <- function(dat, metric) map_dfr(EP_LEVELS, function(ep) map_dfr(c("freshwater", "marine"), function(hb) {
  d <- dat %>% filter(Endpoint == ep, Habitat == hb)
  m <- if (nrow(d) >= 3) fit_rma(d, ~ 1, min_k = 3, min_studies = 1) else NULL
  tibble(Metric = metric, Endpoint = ep, Habitat = hb,
         estimate = if (is.null(m)) NA_real_ else m$b[1], ci_lower = if (is.null(m)) NA_real_ else m$ci.lb,
         ci_upper = if (is.null(m)) NA_real_ else m$ci.ub, n_effects = nrow(d), n_studies = n_distinct(d$StudyID))
}))
s27a <- cached("lnrr_cells", bind_rows(pool_cells(ed, "Hedges' g"), pool_cells(d_lnrr, "lnRR")))
s27b <- bind_rows(contrasts_conventional(m_int, "Hedges' g (all effects)"),
                  contrasts_conventional(m_g_noext, "Hedges' g (|g| >= 5 excluded)"),
                  contrasts_conventional(m_lnrr, "lnRR (all effects)"),
                  contrasts_conventional(m_lnrr_noext, "lnRR (|g| >= 5 excluded)"))
s27c <- s27b %>% select(Analysis, Endpoint, contrast) %>% pivot_wider(names_from = Analysis, values_from = contrast) %>%
  mutate(same_sign_g_lnRR = sign(`Hedges' g (all effects)`) == sign(`lnRR (all effects)`),
         same_sign_g_after_exclusion = sign(`Hedges' g (all effects)`) == sign(`Hedges' g (|g| >= 5 excluded)`),
         same_sign_lnRR_after_exclusion = sign(`lnRR (all effects)`) == sign(`lnRR (|g| >= 5 excluded)`))
s27d <- s27a %>% select(Metric, Endpoint, Habitat, estimate) %>% pivot_wider(names_from = Metric, values_from = estimate) %>%
  mutate(same_direction = sign(`Hedges' g`) == sign(lnRR))
save_table(s27a, "S14a_cell_estimates_g_lnRR"); save_table(s27b, "S14b_contrasts_g_lnRR")
save_table(s27c, "S14c_contrast_direction_summary"); save_table(s27d, "S14d_cell_direction_agreement")

# ---------------------------------------------------------------------------
# I. S7 dispersion as SE (sensitivity)
# ---------------------------------------------------------------------------
d_se <- ed; i7 <- which(d_se$StudyID == "S7")
d_se$sd_c[i7] <- d_se$sd_c[i7] * sqrt(d_se$n_c[i7]); d_se$sd_e[i7] <- d_se$sd_e[i7] * sqrt(d_se$n_e[i7])
es7 <- escalc("SMD", m1i = mean_e, sd1i = sd_e, n1i = n_e, m2i = mean_c, sd2i = sd_c, n2i = n_c, data = d_se[i7, ])
d_se$yi[i7] <- as.numeric(es7$yi); d_se$vi[i7] <- as.numeric(es7$vi)
m_se <- cached("m_interaction_S7_as_SE", fit_rma(d_se, ~ Habitat * Endpoint))
save_table(bind_rows(contrasts_conventional(m_int, "Primary (S7 dispersion as SD)"),
                     contrasts_conventional(m_se, "Sensitivity (S7 dispersion as SE)")), "S14e_S7_dispersion_sensitivity")

log_msg("03_dependence_robustness complete")
