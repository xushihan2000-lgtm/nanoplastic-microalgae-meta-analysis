# ============================================================================
# run_all.R  -  reproduces every analysis and Supplementary Table with one command
#   Rscript code/run_all.R            (run from the project root)
# Options (environment variables):
#   NP_FRESH=1       delete the model cache first (full recomputation, ~1-2 h)
#   NP_FIGURES=1     also run the Python figure scripts in figures/ (Python 3, matplotlib, pandas)
# ============================================================================
t0 <- Sys.time()
if (!dir.exists("code") || !file.exists(file.path("data", "effect_data.rds")))
  stop("Run from the project root (folder containing code/ and data/).")
if (Sys.getenv("NP_FRESH") == "1") unlink(file.path("outputs", "cache"), recursive = TRUE)

source(file.path("code", "00_setup.R"))
dir.create(file.path(OUT_DIR, "logs"), showWarnings = FALSE)

steps <- c("01_build_dataset.R", "02_core_models.R", "03_dependence_robustness.R",
           "04_exposure_moderators.R", "05_small_study.R", "06_prediction.R", "07_tables_export.R")
timing <- list()
for (s in steps) {
  log_msg("==========", s, "==========")
  t1 <- Sys.time()
  sys.source(file.path("code", s), envir = new.env(parent = globalenv()))
  timing[[s]] <- data.frame(script = s, minutes = round(as.numeric(difftime(Sys.time(), t1, units = "mins")), 2))
}

if (Sys.getenv("NP_FIGURES") == "1") {
  for (py in sort(list.files("figures", pattern = "\\.py$", full.names = TRUE))) {
    log_msg("figure script:", py)
    if (system2("python3", py) != 0) warning("figure script failed: ", py)
  }
}

write.csv(do.call(rbind, timing), file.path(OUT_DIR, "logs", "timing.csv"), row.names = FALSE)
writeLines(c(paste("Data md5:", DATA_MD5),
             paste("Finished:", format(Sys.time())), "", capture.output(sessionInfo())),
           file.path(OUT_DIR, "logs", "sessionInfo.txt"))
log_msg("run_all complete in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min")
