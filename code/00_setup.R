# ============================================================================
# 00_setup.R
# Shared configuration and helper functions for every analysis script.
# All scripts are run from the project root (the folder that contains code/, data/, outputs/).
# ============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(stringr); library(forcats)
  library(readr); library(metafor); library(clubSandwich); library(splines)
})
options(dplyr.summarise.inform = FALSE, width = 160)

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
ROOT        <- normalizePath(getwd())
DATA_FILE   <- file.path(ROOT, "data", "effect_data.rds")   # frozen analytical dataset
RAW_FILE    <- file.path(ROOT, "data", "data_cleaned.xlsx")       # optional: raw extraction workbook
OUT_DIR     <- file.path(ROOT, "outputs")
TAB_DIR     <- file.path(OUT_DIR, "tables")        # one CSV per Supplementary Table component
DIAG_DIR    <- file.path(OUT_DIR, "diagnostics")   # checks that are not reported as tables
for (d in c(OUT_DIR, TAB_DIR, DIAG_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# Fingerprint of the frozen analytical dataset (S16 source record corrected 2026-11-04; see data/curation_log.csv)
FROZEN_MD5 <- "33900704f719813cb1bc471e408502ee"
DATA_MD5   <- unname(tools::md5sum(DATA_FILE))
if (!identical(DATA_MD5, FROZEN_MD5))
  stop("data/effect_data.rds differs from the frozen version (md5 ", DATA_MD5, ")")

# Run in a UTF-8 locale so that non-ASCII labels (e.g. "×") are written correctly
if (!grepl("UTF-8|utf8", Sys.getlocale("LC_CTYPE"), ignore.case = TRUE))
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "C.UTF-8")))
# Cache of fitted models, keyed by the data fingerprint
CACHE_DIR <- file.path(OUT_DIR, "cache", substr(DATA_MD5, 1, 12))
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)

SEED <- 20260708
set.seed(SEED)

# ---------------------------------------------------------------------------
# Logging and output
# ---------------------------------------------------------------------------
log_msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "|", paste(..., collapse = " "), "\n")

# Label cleaning applied to every exported table (text labels only; no values change):
# soft hyphens inherited from source labels, "Hight" -> "High", "Ps-NPs" -> "PS-NPs",
# and the truncated title of study S1.
clean_labels <- function(x) {
  fix <- function(v) {
    v <- gsub("\u00ad", "", v, fixed = TRUE, useBytes = TRUE)
    v <- gsub("<U+00AD>", "", v, fixed = TRUE, useBytes = TRUE)
    v <- gsub("^Hight$", "High", v)
    v <- gsub("Ps-NPs", "PS-NPs", v, fixed = TRUE, useBytes = TRUE)
    v <- gsub("carteraeHulburt", "carterae Hulburt", v, fixed = TRUE, useBytes = TRUE)
    v <- gsub("through humic acid interaction Long-term toxicity using$",
              "through humic acid interaction: Long-term toxicity using environmentally relevant concentrations", v)
    v
  }
  dplyr::mutate(x, dplyr::across(where(is.character), fix),
                   dplyr::across(where(is.factor), ~ factor(fix(as.character(.x)))))
}
# CR2/HTZ results with fewer than 4 denominator degrees of freedom are numerically unstable
# (they vary with optimizer settings while estimates and CR2 SEs do not) and are not interpreted.
CR2_DF_MIN <- 4
CR2_DF_COLS <- c(S11b_contrasts_CR2 = "df", S11c_interaction_omnibus = "df_den",
                 S12b_weighting_sensitivity_contrasts = "df_cr2", S13a_aggregated_contrasts = "df_cr2",
                 S21b_threeway_omnibus_tests = "df_den", S21c_slope_differences_CR2 = "df",
                 S30b_egger_observed_not_interpretable = "df_cr2")
save_table <- function(x, name) {           # Supplementary Table components
  x <- clean_labels(x)
  if (name %in% names(CR2_DF_COLS) && CR2_DF_COLS[[name]] %in% names(x))
    x$cr2_df_below_4 <- x[[CR2_DF_COLS[[name]]]] < CR2_DF_MIN
  readr::write_csv(x, file.path(TAB_DIR, paste0(name, ".csv")), na = "")
  invisible(x)
}
save_diag <- function(x, name) {            # diagnostics (not reported as tables)
  readr::write_csv(x, file.path(DIAG_DIR, paste0(name, ".csv")), na = "")
  invisible(x)
}

# cached("key", expression): evaluates the expression once per data fingerprint
cached <- function(key, expr) {
  path <- file.path(CACHE_DIR, paste0(gsub("[^A-Za-z0-9_.-]+", "_", key), ".rds"))
  if (file.exists(path)) return(readRDS(path))
  val <- force(expr)
  saveRDS(val, path)
  val
}

# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
load_effect_data <- function() {
  readRDS(DATA_FILE) %>%
    mutate(StudyID = factor(StudyID), EffectID = factor(EffectID),
           Habitat = factor(Habitat, levels = c("freshwater", "marine")))
}
effect_data <- load_effect_data()
EP_LEVELS <- levels(effect_data$Endpoint)
stopifnot(nrow(effect_data) == 1287, n_distinct(effect_data$StudyID) == 40,
          identical(EP_LEVELS, c("Growth", "Photosynthesis", "ROS", "Antioxidant defence",
                                 "Energy metabolism", "Nutrient-related responses")))

# ---------------------------------------------------------------------------
# Model fitting
# ---------------------------------------------------------------------------
# Three-level random-effects model: effect sizes nested within studies.
# V may be a vector of sampling variances or a variance-covariance matrix.
fit_rma <- function(dat, mods = ~ 1, V = NULL, method = "REML",
                    random = ~ 1 | StudyID / EffectID, min_k = 4, min_studies = 2) {
  dat <- as.data.frame(dat)
  if (is.null(V)) V <- dat$vi
  if (nrow(dat) < min_k || n_distinct(dat$StudyID) < min_studies) return(NULL)
  tryCatch(
    rma.mv(yi = yi, V = V, mods = mods, random = random, data = dat,
           method = method, sparse = TRUE,
           control = list(optimizer = "optim", optmethod = "BFGS")),
    error = function(e) { log_msg("model failed:", conditionMessage(e)); NULL })
}

# ---------------------------------------------------------------------------
# Marine - Freshwater contrasts, matched BY COEFFICIENT NAME (never by position)
# ---------------------------------------------------------------------------
habitat_contrast_matrix <- function(model, endpoints = EP_LEVELS) {
  cn <- names(coef(model))
  ref <- setdiff(endpoints, sub("^Endpoint", "", grep("^Endpoint[^:]*$", cn, value = TRUE)))
  L <- matrix(0, length(endpoints), length(cn), dimnames = list(endpoints, cn))
  for (ep in endpoints) {
    L[ep, "Habitatmarine"] <- 1
    if (!(ep %in% ref)) {
      nm <- intersect(c(paste0("Habitatmarine:Endpoint", ep), paste0("Endpoint", ep, ":Habitatmarine")), cn)
      if (length(nm) != 1) { L[ep, ] <- NA; next }
      L[ep, nm] <- 1
    }
  }
  L
}

contrasts_conventional <- function(model, label = NA_character_) {
  L <- habitat_contrast_matrix(model)
  est <- as.numeric(L %*% coef(model)); se <- sqrt(diag(L %*% vcov(model) %*% t(L)))
  tibble(Analysis = label, Endpoint = rownames(L), contrast = est, se = se,
         ci_lower = est - qnorm(0.975) * se, ci_upper = est + qnorm(0.975) * se,
         z = est / se, p = 2 * pnorm(-abs(est / se))) %>%
    mutate(p_holm = p.adjust(p, "holm"))
}

# Finite-sample CR2 inference (clubSandwich, clustered by study, HTZ df) for each row of L
cr2_linear_tests <- function(model, L, cluster) {
  Vc <- vcovCR(model, cluster = cluster, type = "CR2")
  b <- coef(model)
  map_dfr(seq_len(nrow(L)), function(j) {
    Lj <- L[j, , drop = FALSE]
    if (anyNA(Lj)) return(tibble(row = rownames(L)[j], estimate = NA_real_, se_cr2 = NA_real_,
                                  df = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
                                  t = NA_real_, p = NA_real_))
    est <- as.numeric(Lj %*% b); se <- sqrt(as.numeric(Lj %*% as.matrix(Vc) %*% t(Lj)))
    wt <- Wald_test(model, constraints = Lj, vcov = Vc, test = "HTZ")
    df <- as.numeric(wt$df_denom)
    tibble(row = rownames(L)[j], estimate = est, se_cr2 = se, df = df,
           ci_lower = est - qt(0.975, df) * se, ci_upper = est + qt(0.975, df) * se,
           t = sign(est) * sqrt(as.numeric(wt$Fstat)), p = as.numeric(wt$p_val))
  })
}

contrasts_cr2 <- function(model, cluster, label = NA_character_) {
  L <- habitat_contrast_matrix(model)
  cr2_linear_tests(model, L, cluster) %>%
    transmute(Analysis = label, Endpoint = row, contrast = estimate, se_cr2, df,
              ci_lower, ci_upper, t, p) %>%
    mutate(p_holm = p.adjust(p, "holm"))
}

# Cell counts used for exploratory flags
cell_counts <- function(dat) {
  dat %>% group_by(Habitat, Endpoint) %>%
    summarise(n_effects = n(), n_studies = n_distinct(StudyID), .groups = "drop")
}

.np_setup <- TRUE
log_msg("setup | data md5", substr(DATA_MD5, 1, 12), "| cache", basename(CACHE_DIR))
