# ============================================================================
# 06_prediction.R
# Out-of-study prediction under study-grouped cross-validation              -> S23, S24
# Exploratory SHAP summaries of full-sample XGBoost models                  -> S25, S26
# ----------------------------------------------------------------------------
# Outer loop: endpoint-specific k-fold CV with whole studies held out (k = min(5, studies)).
#   Fold assignments are generated once with a fixed seed and written to
#   outputs/diagnostics/prediction_outer_folds.csv.
# Within each training fold only: median imputation, rare-level lumping (< 5 effects),
#   and Elastic Net tuning by an inner CV that is also grouped by study.
# Learners: training-fold mean (baseline), Elastic Net (alpha = 0.5), Random Forest (500 trees),
#   XGBoost (300 rounds, eta 0.03, depth 3). Model failures are recorded, not silenced.
# ============================================================================
if (!exists(".np_setup")) source(file.path("code", "00_setup.R"))
for (p in c("caret", "glmnet", "randomForest", "xgboost", "writexl"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Package '", p, "' is required for 06_prediction.R")
log_msg("06_prediction")

PREDICTORS_NUM <- c("log_Concentration", "log_Time", "log_Size", "Temperature")
XGB_PARAMS <- list(objective = "reg:squarederror", eta = 0.03, max_depth = 3, subsample = 0.8,
                   colsample_bytree = 0.8, min_child_weight = 3, nthread = 1)

ml_data <- effect_data %>%
  transmute(EffectID, yi, Endpoint, StudyID = droplevels(StudyID), Habitat,
            Phylum = fct_na_value_to_level(factor(Phylum), "Unknown"),
            Polymer = fct_na_value_to_level(factor(Polymer), "Unknown"),
            log_Concentration, log_Time, log_Size, Temperature)

fold_preprocess <- function(train, test) {
  for (nm in PREDICTORS_NUM) {
    med <- median(train[[nm]], na.rm = TRUE); if (!is.finite(med)) med <- 0
    train[[nm]][is.na(train[[nm]])] <- med; test[[nm]][is.na(test[[nm]])] <- med
  }
  for (nm in c("Phylum", "Polymer")) {
    tr <- fct_lump_min(droplevels(train[[nm]]), min = 5); lv <- levels(tr)
    te <- as.character(test[[nm]]); te[!(te %in% lv)] <- if ("Other" %in% lv) "Other" else lv[1]
    train[[nm]] <- tr; test[[nm]] <- factor(te, levels = lv)
  }
  list(train = train, test = test)
}
make_x <- function(df, cols = NULL) {
  facs <- c("Habitat", "Phylum", "Polymer")
  facs <- facs[vapply(facs, function(f) nlevels(droplevels(factor(df[[f]]))) > 1, logical(1))]
  f <- as.formula(paste("~", paste(c(facs, PREDICTORS_NUM), collapse = " + ")))
  x <- model.matrix(f, data = df); x <- x[, colnames(x) != "(Intercept)", drop = FALSE]
  if (!is.null(cols)) {
    miss <- setdiff(cols, colnames(x))
    if (length(miss)) x <- cbind(x, matrix(0, nrow(x), length(miss), dimnames = list(NULL, miss)))
    x <- x[, cols, drop = FALSE]
  }
  x
}
grouped_foldid <- function(study, k) {
  s <- unique(as.character(study)); s <- s[sample.int(length(s))]
  as.integer(((match(as.character(study), s) - 1) %% k) + 1)
}

# ---------------------------------------------------------------------------
# Outer folds (fixed, saved)
# ---------------------------------------------------------------------------
folds_all <- cached("prediction_outer_folds", {
  set.seed(SEED)
  map_dfr(EP_LEVELS, function(ep) {
    d <- ml_data %>% filter(Endpoint == ep)
    st <- unique(as.character(d$StudyID))
    if (length(st) < 3 || nrow(d) < 15) return(tibble())
    k <- min(5, length(st))
    tibble(Endpoint = ep, StudyID = st, Fold = grouped_foldid(st, k))
  })
})
save_diag(folds_all, "prediction_outer_folds")

# ---------------------------------------------------------------------------
# Cross-validation
# ---------------------------------------------------------------------------
run_fold <- function(ep, f) {
  d <- ml_data %>% filter(Endpoint == ep) %>% left_join(folds_all %>% filter(Endpoint == ep) %>% select(StudyID, Fold) %>%
                                                         mutate(StudyID = factor(StudyID, levels = levels(ml_data$StudyID))),
                                                       by = "StudyID")
  train <- d %>% filter(Fold != f); test <- d %>% filter(Fold == f)
  pp <- fold_preprocess(train, test); train <- pp$train; test <- pp$test
  x_tr <- make_x(train); x_te <- make_x(test, cols = colnames(x_tr)); y <- train$yi
  n_tr_st <- n_distinct(train$StudyID)
  note <- character()
  set.seed(SEED + 100 * match(ep, EP_LEVELS) + f)
  # Elastic Net with study-grouped inner CV (needs >= 3 training studies)
  p_en <- if (n_tr_st >= 3) {
    fid <- grouped_foldid(train$StudyID, min(5, n_tr_st))
    g <- glmnet::cv.glmnet(x_tr, y, alpha = 0.5, foldid = fid)
    as.numeric(predict(g, newx = x_te, s = "lambda.min"))
  } else { note <- c(note, "Elastic Net not tuned: < 3 training studies"); rep(NA_real_, nrow(test)) }
  rf <- randomForest::randomForest(x = x_tr, y = y, ntree = 500)
  p_rf <- as.numeric(predict(rf, newdata = x_te))
  xg <- xgboost::xgb.train(params = XGB_PARAMS, data = xgboost::xgb.DMatrix(x_tr, label = y), nrounds = 300, verbose = 0)
  p_xg <- as.numeric(predict(xg, xgboost::xgb.DMatrix(x_te)))
  tibble(Endpoint = ep, Fold = f, EffectID = test$EffectID, StudyID = as.character(test$StudyID), Observed = test$yi,
         MeanBaseline = mean(y), ElasticNet = p_en, RandomForest = p_rf, XGBoost = p_xg,
         training_studies = n_tr_st, note = paste(note, collapse = "; "))
}
pred_wide <- cached("prediction_cv", map_dfr(EP_LEVELS, function(ep) {
  fl <- folds_all %>% filter(Endpoint == ep)
  if (!nrow(fl)) return(tibble())
  log_msg("  CV:", ep)
  map_dfr(sort(unique(fl$Fold)), function(f) run_fold(ep, f))
}))

metrics <- function(o, p) {
  ok <- is.finite(o) & is.finite(p); o <- o[ok]; p <- p[ok]
  if (length(o) < 3) return(tibble(R2 = NA_real_, RMSE = NA_real_, MAE = NA_real_))
  tibble(R2 = 1 - sum((o - p)^2) / sum((o - mean(o))^2), RMSE = sqrt(mean((o - p)^2)), MAE = mean(abs(o - p)))
}
pred_long <- pred_wide %>%
  pivot_longer(c(MeanBaseline, ElasticNet, RandomForest, XGBoost), names_to = "Algorithm", values_to = "Predicted")
fold_perf <- pred_long %>% group_by(Endpoint, Algorithm, Fold) %>% summarise(metrics(Observed, Predicted), .groups = "drop")
s15 <- fold_perf %>% group_by(Endpoint, Algorithm) %>%
  summarise(R2_mean = mean(R2, na.rm = TRUE), R2_sd = sd(R2, na.rm = TRUE),
            RMSE_mean = mean(RMSE, na.rm = TRUE), MAE_mean = mean(MAE, na.rm = TRUE),
            n_folds = sum(is.finite(R2)), .groups = "drop") %>%
  left_join(pred_long %>% group_by(Endpoint, Algorithm) %>%
              summarise(metrics(Observed, Predicted) %>% rename_with(~ paste0(.x, "_pooled")),
                        n_predictions = sum(is.finite(Predicted)), .groups = "drop"),
            by = c("Endpoint", "Algorithm")) %>%
  arrange(Endpoint, desc(R2_pooled))
save_table(s15, "S23a_prediction_performance")
save_table(fold_perf, "S23b_prediction_fold_performance")
save_table(pred_long %>% select(Endpoint, Fold, EffectID, StudyID, Observed, Algorithm, Predicted, note),
           "S24_heldout_predictions")

# ---------------------------------------------------------------------------
# Exploratory SHAP (full-sample XGBoost; not validated for interpretation)
# ---------------------------------------------------------------------------
best <- s15 %>% filter(Algorithm != "MeanBaseline") %>% group_by(Endpoint) %>%
  summarise(best_pooled_R2 = max(R2_pooled, na.rm = TRUE), .groups = "drop") %>%
  mutate(SHAP_status = ifelse(best_pooled_R2 > 0.1, "exploratory diagnostic only (mean fold-level out-of-study R2 < 0)",
                              "exploratory diagnostic only (out-of-study R2 <= 0.1)"))
shap <- cached("prediction_shap", map_dfr(EP_LEVELS, function(ep) {
  d <- ml_data %>% filter(Endpoint == ep)
  if (nrow(d) < 15 || n_distinct(d$StudyID) < 3) return(tibble())
  d <- fold_preprocess(d, d)$train; x <- make_x(d)
  set.seed(SEED)
  xg <- xgboost::xgb.train(params = XGB_PARAMS, data = xgboost::xgb.DMatrix(x, label = d$yi), nrounds = 300, verbose = 0)
  sv <- as.data.frame(predict(xg, xgboost::xgb.DMatrix(x), predcontrib = TRUE)); sv$BIAS <- NULL; sv$`(Intercept)` <- NULL
  tibble(Endpoint = ep, Predictor = names(sv), Mean_absolute_SHAP = vapply(sv, function(z) mean(abs(z)), numeric(1))) %>%
    arrange(desc(Mean_absolute_SHAP)) %>% mutate(Rank = row_number())
}))
s18 <- shap %>% left_join(best, by = "Endpoint")
s17 <- shap %>% group_by(Predictor) %>% summarise(Mean_absolute_SHAP = mean(Mean_absolute_SHAP), .groups = "drop") %>%
  arrange(desc(Mean_absolute_SHAP)) %>%
  mutate(Relative_importance = Mean_absolute_SHAP / max(Mean_absolute_SHAP), Rank = row_number())
save_table(s17, "S25_global_SHAP")
save_table(s18, "S26_endpoint_SHAP")
log_msg("06_prediction complete")
