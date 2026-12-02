# ============================================================================
# 05_small_study.R
# Why formal small-study (Egger-type) tests are not informative in this evidence base.
#   A  design facts: every comparison has n = 3 per group, so SE(g) = sqrt(2/3 + g^2/12)
#      is a deterministic function of |g| and carries no information on study size  -> S30a
#   B  the Egger-type test on the observed data (slope on sqrt(v), three-level model,
#      conventional and CR2/Satterthwaite), reported for transparency only            -> S30b
#   C  parametric simulation under NO small-study effect and NO selection: effects are
#      generated from the fitted Habitat x Endpoint model with n = 3 per group; the
#      same Egger-type test is applied to each simulated data set                     -> S30c
#   D  data for Extended Data Fig. 7                                                   -> diagnostics
# ============================================================================
if (!exists(".np_setup")) source(file.path("code", "00_setup.R"))
log_msg("05_small_study")
ed <- effect_data
N_SIM <- if (exists("N_SIM_SMALL_STUDY")) N_SIM_SMALL_STUDY else 200

# ---------------------------------------------------------------------------
# A. Design facts
# ---------------------------------------------------------------------------
s28a <- tibble(
  k = nrow(ed), studies = n_distinct(ed$StudyID),
  n_per_group_values = paste(sort(unique(c(ed$n_c, ed$n_e))), collapse = ","),
  v_equals_2over3_plus_g2over12 = isTRUE(all.equal(ed$vi, 2/3 + ed$yi^2 / 12)),
  cor_SE_abs_g = cor(sqrt(ed$vi), abs(ed$yi)),
  distinct_g_independent_precisions = length(unique((ed$n_c + ed$n_e) / (ed$n_c * ed$n_e))))
save_table(s28a, "S30a_design_facts")

# ---------------------------------------------------------------------------
# B. Egger-type test on the observed data
# ---------------------------------------------------------------------------
egger <- function(dat) {
  m <- rma.mv(yi, vi, mods = ~ sqrt(vi), random = ~ 1 | StudyID / EffectID, data = dat,
              method = "REML", sparse = TRUE)
  ct <- as.data.frame(coef_test(m, vcov = vcovCR(m, cluster = dat$StudyID, type = "CR2"), test = "Satterthwaite"))
  j <- which(names(coef(m)) == "sqrt(vi)")
  tibble(slope = coef(m)[j], p_conventional = m$pval[j], df_cr2 = ct$df_Satt[j], p_cr2 = ct$p_Satt[j])
}
subsets <- list("All effects" = ed,
                "Freshwater" = filter(ed, Habitat == "freshwater"),
                "Marine" = filter(ed, Habitat == "marine"))
# Habitat x Endpoint subsets with at least 10 independent studies (same gate as before)
for (hb in c("freshwater", "marine")) for (ep in levels(factor(ed$Endpoint))) {
  d <- filter(ed, Habitat == hb, Endpoint == ep)
  if (n_distinct(d$StudyID) >= 10) subsets[[paste0(tools::toTitleCase(hb), " x ", ep)]] <- d
}
s28b <- cached("egger_observed_v2", imap_dfr(subsets, function(d, nm) {
  d <- d %>% mutate(StudyID = droplevels(StudyID))
  bind_cols(tibble(Subset = nm, k = nrow(d), studies = n_distinct(d$StudyID)), egger(d))
}))
save_table(s28b, "S30b_egger_observed_not_interpretable")

# ---------------------------------------------------------------------------
# C. Null simulation (no small-study effect, no selection; n = 3 per group)
# ---------------------------------------------------------------------------
m_int <- cached("m_interaction", fit_rma(ed, ~ Habitat * Endpoint))
X <- model.matrix(m_int); b <- coef(m_int); s2 <- m_int$sigma2
sim_one <- function(r) {
  set.seed(SEED + r)
  st <- as.integer(ed$StudyID)
  theta <- as.numeric(X %*% b) + rnorm(nlevels(ed$StudyID), 0, sqrt(s2[1]))[st] + rnorm(nrow(ed), 0, sqrt(s2[2]))
  yc <- matrix(rnorm(3 * nrow(ed)), ncol = 3); ye <- matrix(rnorm(3 * nrow(ed)), ncol = 3) + theta
  es <- escalc("SMD", m1i = rowMeans(ye), sd1i = apply(ye, 1, sd), n1i = rep(3, nrow(ed)),
               m2i = rowMeans(yc), sd2i = apply(yc, 1, sd), n2i = rep(3, nrow(ed)))
  d <- ed %>% select(StudyID, EffectID) %>% mutate(yi = as.numeric(es$yi), vi = as.numeric(es$vi))
  out <- tryCatch(egger(d), error = function(e) NULL)
  if (is.null(out)) return(tibble()) else mutate(out, rep = r, .before = 1)
}
sim <- cached(paste0("egger_null_simulation_", N_SIM), map_dfr(seq_len(N_SIM), function(r) {
  if (r %% 25 == 0) log_msg("  simulation", r, "/", N_SIM)
  sim_one(r)
}))
save_diag(sim, "small_study_null_simulation_replicates")
s28c <- tibble(replicates = nrow(sim),
               false_positive_rate_conventional = mean(sim$p_conventional < 0.05),
               false_positive_rate_cr2 = mean(sim$p_cr2 < 0.05),
               median_slope = median(sim$slope), nominal_rate = 0.05)
save_table(s28c, "S30c_null_simulation_summary")

# ---------------------------------------------------------------------------
# D. Data for Extended Data Fig. 7
# ---------------------------------------------------------------------------
save_diag(ed %>% transmute(StudyID, Habitat, Endpoint, g = yi, SE = sqrt(vi)), "ED7_points")
save_diag(tibble(g = seq(-ceiling(max(abs(ed$yi))), ceiling(max(abs(ed$yi))), by = 0.25)) %>% mutate(SE = sqrt(2/3 + g^2 / 12)), "ED7_curve")

log_msg("05_small_study complete")
