# ============================================================================
# code/curation/correct_S16_source_record.R      (one-off curation; NOT part of run_all.R)
# ----------------------------------------------------------------------------
# StudyID S16 (Sheet_row 91; 24 Photosynthesis effect sizes) combined the title of
#   Misic Radic, T. et al. (2022) Water 14, 2163 (marine diatom Cylindrotheca closterium)
# with numerical data that were extracted from
#   Sun, Z. et al. (2024) Heliyon 10, e29814, doi:10.1016/j.heliyon.2024.e29814
#   "Nanoplastics inhibit carbon fixation in algae: The effect of aging"
#   (Chlorella vulgaris, freshwater; pristine vs UV-aged 100 nm PS; 0.1/1/10 mg/L; 4 d; 22 C).
# Evidence: the extracted control/treatment means reproduce the reported chlorophyll a
#   reductions (62-66% pristine, 7-31% aged) and chlorophyll b reductions (49-55%, 19-30%).
# Effect sizes, variances, exposure variables and IDs are unchanged; the bibliographic
#   record and the organism classification are corrected. Species follows the
#   genus-level convention used for the other Chlorella records ("Chlorella").
# Run once from the project root; it rewrites data/effect_data.rds and appends
#   data/curation_log.csv. The CSV mirror is updated by correct_S16_csv_mirror.py.
#   Afterwards update FROZEN_MD5 in code/00_setup.R. (Applied 2026-11-04.)
# ============================================================================
suppressMessages({library(dplyr); library(readr)})
rds <- file.path("data", "effect_data.rds")
d <- readRDS(rds); idx <- d$StudyID == "S16"
stopifnot(sum(idx) == 24, all(d$Endpoint[idx] == "Photosynthesis"))
new <- list(Study   = "Nanoplastics inhibit carbon fixation in algae: The effect of aging",
            Author  = "Ziyi Sun", Year = 2024, Country = "China",
            Habitat = "freshwater", Species = "Chlorella", Phylum = "Chlorophyta")
new$Study_key <- tolower(new$Study)
log <- list()
for (col in names(new)) {
  old <- unique(as.character(d[[col]][idx]))
  if (is.factor(d[[col]])) {
    x <- as.character(d[[col]]); x[idx] <- new[[col]]
    lv <- levels(d[[col]]); if (!new[[col]] %in% lv) lv <- sort(c(lv, new[[col]]))
    d[[col]] <- droplevels(factor(x, levels = lv))
  } else d[[col]][idx] <- new[[col]]
  log[[col]] <- tibble(StudyID = "S16", field = col, old_value = paste(old, collapse = "; "),
                       new_value = as.character(new[[col]]))
}
log <- bind_rows(log) %>% filter(old_value != new_value) %>%
  mutate(date = as.character(Sys.Date()),
         reason = "Record combined the title of Misic Radic et al. 2022 (Water) with data extracted from Sun et al. 2024 (Heliyon 10, e29814); data match Sun et al. (Chlorella vulgaris, freshwater).")
saveRDS(d, rds)
lf <- file.path("data", "curation_log.csv")
write_csv(log, lf, append = file.exists(lf), col_names = !file.exists(lf))
print(log, width = 200)
cat("new md5:", unname(tools::md5sum(rds)), "\n")
