# ============================================================================
# 01_build_dataset.R
# Rebuilds the frozen analytical dataset (effect_data) from the raw extraction workbook
# and verifies that the rebuilt dataset is identical to data/effect_data.rds.
# ----------------------------------------------------------------------------
# Step 1  read the six endpoint sheets of data/data_cleaned.xlsx, harmonise column names,
#         compute Hedges' g (metafor::escalc, SMD), assign global StudyID / EffectID,
#         reconstructed experimental series (ExperimentID) and shared-control IDs.
# Step 2  apply the source-level audit decisions (confirmed 2026-08-27):
#         SE -> SD (x sqrt(n)) for S3, S23, S31, S32, S34; S7 and S39 retained and flagged;
#         metadata corrections for S6, S9 and S27; no exclusions.
# The raw workbook is optional. Without it the script only verifies the frozen file fingerprint.
# ============================================================================
if (!exists(".np_setup")) source(file.path("code", "00_setup.R"))
suppressPackageStartupMessages(library(readxl))

if (!file.exists(RAW_FILE)) {
  log_msg("01_build_dataset: raw workbook not found; using frozen dataset (md5", DATA_MD5, ")")
} else local({
DATA_FILE_RAW <- RAW_FILE
safe_num <- function(x) {
  x <- as.character(x)
  x <- stringr::str_replace_all(x, ",", ".")
  x[x %in% c("/", "", "NA", "NaN", "NULL", "null", "-", "—")] <- NA_character_
  suppressWarnings(as.numeric(x))
}

standardize_sheet <- function(df, endpoint_name) {
  expected_names <- c(
    "Study", "Author", "Country", "Year", "Polymer", "Time", "TimeGroup",
    "Habitat", "Species", "Phylum", "Concentration", "ConcentrationGroup",
    "Variable", "n_c", "mean_c", "sd_c", "n_e", "mean_e", "sd_e",
    "Temperature", "Size", "SizeGroup"
  )
  normalize_header <- function(x) {
    x <- stringr::str_to_lower(stringr::str_squish(as.character(x)))
    x <- stringr::str_replace_all(x, '[./-]+', ' ')
    x <- stringr::str_replace_all(x, '_', ' ')
    x
  }
  first_row <- unlist(df[1, , drop = TRUE], use.names = FALSE)
  first_norm <- normalize_header(first_row)
  header_like <- sum(first_norm %in% c('study', 'author', 'year', 'species', 'phylum', 'concentration'))
  if (header_like) {
    candidate_names <- first_norm
    df <- df[-1, , drop = FALSE]
  } else {
    candidate_names <- rep('', ncol(df))
  }
  synonym_map <- c(
    'study' = 'Study', 'author' = 'Author', 'city' = 'Country', 'country' = 'Country', 'year' = 'Year',
    'kind' = 'Polymer', 'polymer' = 'Polymer',
    'time' = 'Time', 'timegroup' = 'TimeGroup', 'time group' = 'TimeGroup',
    'habitat' = 'Habitat', 'aquatic plant' = 'Habitat', 'aquatic plant ' = 'Habitat',
    'species' = 'Species', 'phylum' = 'Phylum',
    'concentration' = 'Concentration', 'concentrationgroup' = 'ConcentrationGroup',
    'variable' = 'Variable', '\u5bf9\u7167\u7ec4\u6570\u636e' = 'Variable',   # Chinese header "control-group data" in the source sheets
    'n c' = 'n_c', 'nc' = 'n_c', 'm c' = 'mean_c', 'mean c' = 'mean_c',
    'sd c' = 'sd_c', 'n e' = 'n_e', 'ne' = 'n_e', 'm e' = 'mean_e', 'mean e' = 'mean_e',
    'sd e' = 'sd_e', 'temp' = 'Temperature', 'temperature' = 'Temperature',
    'size' = 'Size', 'sizegroup' = 'SizeGroup', 'size group' = 'SizeGroup'
  )
  mapped <- unname(synonym_map[candidate_names])
  mapped[is.na(mapped)] <- ''
  if (sum(mapped != '') >= 10) {
    keep <- mapped != ''
    df <- df[, keep, drop = FALSE]
    names(df) <- mapped[keep]
  } else {
    if (ncol(df) < length(expected_names)) df <- df[, seq_along(expected_names)]
    names(df) <- expected_names
  }
  for (nm in expected_names) if (!nm %in% names(df)) df[[nm]] <- NA
  df <- df[, expected_names, drop = FALSE]
  df %>%
    dplyr::filter(!stringr::str_to_lower(stringr::str_squish(as.character(Study))) %in% c("na", "", "study")) %>%
    dplyr::mutate(
      Endpoint_raw = endpoint_name,
      Endpoint = dplyr::recode(
        endpoint_name,
        'grow' = 'Growth', 'ATP' = 'Energy metabolism', 'ROS' = 'ROS',
        'Antioxidant' = 'Antioxidant defence', 'Nutrients' = 'Nutrient-related responses',
        'Photosynthesis' = 'Photosynthesis', .default = endpoint_name
      ),
      Study = stringr::str_squish(as.character(Study)),
      Author = stringr::str_squish(as.character(Author)),
      Country = stringr::str_squish(as.character(Country)),
      Year = safe_num(Year),
      Polymer = stringr::str_squish(as.character(Polymer)),
      Time = safe_num(Time),
      TimeGroup = stringr::str_squish(as.character(TimeGroup)),
      Habitat = stringr::str_to_lower(stringr::str_squish(as.character(Habitat))),
      Habitat = dplyr::case_when(
        stringr::str_detect(Habitat, 'fresh') ~ 'freshwater',
        stringr::str_detect(Habitat, 'marine|sea salt') ~ 'marine',
        TRUE ~ Habitat
      ),
      Species = stringr::str_squish(as.character(Species)),
      Phylum = stringr::str_squish(as.character(Phylum)),
      Concentration = safe_num(Concentration),
      ConcentrationGroup = stringr::str_squish(as.character(ConcentrationGroup)),
      Variable = stringr::str_squish(as.character(Variable)),
      n_c = safe_num(n_c), mean_c = safe_num(mean_c), sd_c = safe_num(sd_c),
      n_e = safe_num(n_e), mean_e = safe_num(mean_e), sd_e = safe_num(sd_e),
      Temperature = safe_num(Temperature),
      Size = safe_num(Size),
      SizeGroup = stringr::str_squish(as.character(SizeGroup)),
      Study_key = stringr::str_to_lower(stringr::str_squish(Study)),
      Sheet_row = dplyr::row_number()
    )
}

endpoint_sheets <- intersect(
  c("Antioxidant", "ROS", "ATP", "grow", "Nutrients", "Photosynthesis"),
  readxl::excel_sheets(DATA_FILE_RAW)
)

raw_data <- map_dfr(endpoint_sheets, function(s) {
  standardize_sheet(readxl::read_excel(DATA_FILE_RAW, sheet = s, col_names = FALSE,
                                       .name_repair = "minimal"), s)
}) %>%
  mutate(
    StudyID = paste0('S', dense_rank(Study_key))    # global study identifier
  )

# Inclusion filters: complete means, SDs and n; SD > 0; n > 1; habitat assigned
analysis_data <- raw_data %>%
  filter(
    !is.na(mean_c), !is.na(sd_c), !is.na(n_c),
    !is.na(mean_e), !is.na(sd_e), !is.na(n_e),
    sd_c > 0, sd_e > 0, n_c > 1, n_e > 1,
    Habitat %in% c("freshwater", "marine")
  ) %>%
  mutate(
    Endpoint = factor(Endpoint, levels = c(
      "Growth", "Photosynthesis", "ROS",
      "Antioxidant defence", "Energy metabolism", "Nutrient-related responses")),
    Habitat = factor(Habitat, levels = c("freshwater", "marine")),
    Phylum = forcats::fct_explicit_na(factor(Phylum), na_level = "Unknown"),
    Polymer = forcats::fct_explicit_na(factor(Polymer), na_level = "Unknown"),
    Species = forcats::fct_explicit_na(factor(Species), na_level = "Unknown")
  )

# Variable normalisation (case and known spelling variants)
variable_clean_map <- c(
  "antioxidant ability" = "Antioxidant ability",
  "GSh" = "GSH",
  "Soluble proein" = "Soluble protein",
  "protein" = "Protein content",
  "protein content" = "Protein content",
  "ROS%" = "ROS",
  "total ROS produced" = "ROS",
  "chla" = "Chlorophyll a",
  "Chlorophyll content" = "Chlorophyll a",
  "Cell growth" = "Growth",
  "Growth%" = "Growth",
  "Viable cell concentration" = "Cell density",
  "Cell Viability%" = "Cell viability"
)

# Direction-interpretation drafts (for the audit; values unchanged)
direction_draft <- tibble::tribble(
  ~Variable_clean,          ~Direction_class,
  "SOD",                    "higher = defence up",
  "CAT",                    "higher = defence up",
  "POD",                    "higher = defence up",
  "POX",                    "higher = defence up",
  "GPx",                    "higher = defence up",
  "GR",                     "higher = defence up",
  "GST",                    "higher = defence up",
  "GSH",                    "higher = defence up",
  "Antioxidant ability",    "higher = defence up",
  "MDA",                    "higher = damage",
  "LPO%",                   "higher = damage",
  "LDH",                    "higher = damage",
  "GSSG",                   "higher = damage",
  "ROS",                    "higher = damage",
  "TMRM",                   "higher = better (mito. potential)",
  "Na+/K+ATPase",           "higher = better",
  "Ca2+/Mg2+ATPase",        "higher = better",
  "relative content of Ca", "ambiguous",
  "Chlorophyll a",          "higher = better",
  "Photosynthesis",         "higher = better",
  "Photosynthetic efficiency", "higher = better",
  "Growth",                 "higher = better",
  "Cell density",           "higher = better",
  "Cell viability",         "higher = better",
  "Relative growth rate",   "higher = better",
  "EPS",                    "ambiguous (stress response)",
  "Soluble polysaccharide", "ambiguous",
  "Soluble protein",        "ambiguous",
  "Protein content",        "ambiguous",
  "TP",                     "ambiguous",
  "proline content",        "higher = stress response"
)

effect_data <- metafor::escalc(
  measure = "SMD",
  m1i = mean_e, sd1i = sd_e, n1i = n_e,
  m2i = mean_c, sd2i = sd_c, n2i = n_c,
  data = analysis_data
) %>%
  as_tibble() %>%
  mutate(
    yi = as.numeric(yi), vi = as.numeric(vi), abs_yi = abs(yi),
    EffectID = row_number(),                                   # global effect-size identifier
    log_Concentration = ifelse(!is.na(Concentration) & Concentration > 0, log10(Concentration), NA_real_),
    log_Time = ifelse(!is.na(Time) & Time > 0, log10(Time), NA_real_),
    log_Size = ifelse(!is.na(Size) & Size > 0, log10(Size), NA_real_),
    Variable_raw = Variable,
    Variable_clean = dplyr::recode(Variable, !!!variable_clean_map, .default = Variable)
  ) %>%
  filter(!is.na(yi), !is.na(vi), vi > 0) %>%
  # Candidate ExperimentID: within a study, differing species x polymer x size x temperature = different experiments
  group_by(StudyID, Species, Polymer, Size, Temperature) %>%
  mutate(ExperimentID = paste0(StudyID, "_E", dplyr::cur_group_id())) %>%
  ungroup() %>%
  mutate(ExperimentID = paste0("E", dense_rank(ExperimentID))) %>%
  # ControlGroupID: identical control triple within a study = shared control group
  group_by(StudyID, Endpoint, n_c, mean_c, sd_c) %>%
  mutate(ControlGroupID = paste0("CG", dplyr::cur_group_id())) %>%
  ungroup() %>%
  # Red flags
  mutate(
    cv_c = sd_c / abs(mean_c),
    cv_e = sd_e / abs(mean_e),
    flag_extreme_5 = abs_yi >= 5,
    flag_extreme_3 = abs_yi >= 3,
    flag_tiny_cv = cv_c < 0.02 | cv_e < 0.02,
    flag_small_n = n_c <= 3 | n_e <= 3
  ) %>%
  left_join(direction_draft, by = "Variable_clean")

stopifnot(nrow(effect_data) == 1287, n_distinct(effect_data$StudyID) == 40)


stopifnot(nrow(effect_data) == 1287, n_distinct(effect_data$StudyID) == 40)

se_studies <- c("S3", "S23", "S31", "S32", "S34")

# ---------------------------------------------------------------------------
# 1. Metadata corrections
# ---------------------------------------------------------------------------
ed <- effect_data %>%
  mutate(
    Year = ifelse(StudyID == "S27", 2020, Year),
    Author = case_when(
      StudyID == "S6" ~ "Yingying Zhang",
      StudyID == "S9" ~ "Fanmeng Meng",
      TRUE ~ Author
    )
  )

# ---------------------------------------------------------------------------
# 2. Audit-decision columns
# ---------------------------------------------------------------------------
ed <- ed %>%
  mutate(
    audit_action = case_when(
      StudyID %in% se_studies ~ "corrected_SE_to_SD",
      StudyID == "S7" ~ "retained_SD_ambiguous_flagged",
      StudyID == "S39" ~ "retained_SD_unspecified_flagged",
      TRUE ~ "retained"
    ),
    audit_note = case_when(
      StudyID == "S3" ~ "Figure legends: mean +/- SEM (2 independent studies pooled); fold-induction data",
      StudyID == "S23" ~ "Text reports standard error only",
      StudyID == "S31" ~ "Methods say SD but figure legends: error bars were standard error (n=3); legends take precedence",
      StudyID == "S32" ~ "Text reports standard error only",
      StudyID == "S34" ~ "Methods say SD but all figure legends: mean + standard error (n=3); legends take precedence",
      StudyID == "S7" ~ "Methods say SE but figure legends say SD; retained as SD, SE-variant used in sensitivity analysis",
      StudyID == "S39" ~ "Dispersion type not stated in paper; retained as SD and flagged",
      TRUE ~ ""
    ),
    flag_se_ambiguous = StudyID == "S7",
    flag_dispersion_unspecified = StudyID == "S39"
  )

# ---------------------------------------------------------------------------
# 3. SE->SD corrections (before/after values retained)
# ---------------------------------------------------------------------------
ed <- ed %>%
  mutate(
    sd_c_original = ifelse(StudyID %in% se_studies, sd_c, NA_real_),
    sd_e_original = ifelse(StudyID %in% se_studies, sd_e, NA_real_),
    yi_original = ifelse(StudyID %in% se_studies, yi, NA_real_)
  )

idx <- which(ed$StudyID %in% se_studies)
recalc <- escalc(
  measure = "SMD",
  m1i = ed$mean_e[idx], sd1i = ed$sd_e[idx] * sqrt(ed$n_e[idx]), n1i = ed$n_e[idx],
  m2i = ed$mean_c[idx], sd2i = ed$sd_c[idx] * sqrt(ed$n_c[idx]), n2i = ed$n_c[idx]
)
ed$sd_c[idx] <- ed$sd_c[idx] * sqrt(ed$n_c[idx])
ed$sd_e[idx] <- ed$sd_e[idx] * sqrt(ed$n_e[idx])
ed$yi[idx] <- as.numeric(recalc$yi)
ed$vi[idx] <- as.numeric(recalc$vi)

# Recompute dependent columns
ed <- ed %>%
  mutate(
    abs_yi = abs(yi),
    cv_c = sd_c / abs(mean_c),
    cv_e = sd_e / abs(mean_e),
    flag_extreme_5 = abs_yi >= 5,
    flag_extreme_3 = abs_yi >= 3,
    flag_tiny_cv = cv_c < 0.02 | cv_e < 0.02,
    flag_small_n = n_c <= 3 | n_e <= 3
  )


# ---------------------------------------------------------------------------
# Verification against the frozen dataset
# ---------------------------------------------------------------------------
frozen <- readRDS(DATA_FILE)
key_cols <- c("StudyID", "EffectID", "ExperimentID", "Endpoint", "Habitat", "yi", "vi",
              "n_c", "n_e", "mean_c", "mean_e", "sd_c", "sd_e", "Concentration", "Time", "Size", "Temperature")
cmp <- all.equal(as.data.frame(ed[, key_cols]), as.data.frame(frozen[, key_cols]), check.attributes = FALSE)
if (!isTRUE(cmp)) stop("Rebuilt dataset differs from data/effect_data.rds: ", paste(cmp, collapse = "; "))
dir.create(file.path(OUT_DIR, "rebuilt"), showWarnings = FALSE)
saveRDS(ed, file.path(OUT_DIR, "rebuilt", "effect_data_rebuilt.rds"))
log_msg("01_build_dataset: rebuilt dataset identical to the frozen file (", nrow(ed), "effect sizes )")
})
