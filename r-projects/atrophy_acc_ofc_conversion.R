# ===============================================================================================
# OASIS-3 (lean): rostral ACC and medial OFC atrophy, medial temporal atrophy, and conversion
# to cognitive impairment
#
# No data are included. Put your data folders in config.R (copy config_example.R): OASIS3_DIR.
# In RStudio: Session > Set Working Directory > To Source File Location, then run top to bottom
# (Ctrl+Shift+Enter = Source with Echo, which also prints the tables).
# ===============================================================================================

get_data_dir <- function(var) {
  # Looks for config.R in the working folder or up to two folders above it, then for an environment variable of the same name.
  d <- ""
  for (cfg in c("config.R", "../config.R", "../../config.R")) if (file.exists(cfg)) {
    e <- new.env(); source(cfg, local = e)
    if (exists(var, envir = e, inherits = FALSE)) d <- get(var, envir = e)
    break
  }
  if (!nzchar(d)) d <- Sys.getenv(var)
  if (!nzchar(d)) stop("Data folder not set. Create config.R (copy config_example.R) with a line like  ", var, " <- \"C:/path/to/folder\"  and run it again.", call. = FALSE)
  if (!dir.exists(d)) stop(var, " points to a folder that does not exist: ", d, call. = FALSE)
  d
}
# Defaults for the on/off switches used below. Later lines overwrite them with the real values.
for (.v in c("HAVE_GLOBALS", "scanner_ok")) if (!exists(.v)) assign(.v, FALSE)
if (!exists("cap")) cap <- list()

# Overview --------

# Question. In cognitively normal older adults (OASIS-3), does the rate of atrophy of the rostral
# anterior cingulate (rostral ACC) and medial orbitofrontal cortex (medial OFC), the two cortical
# regions with the strongest thinning in adult depression (ENIGMA; Schmaal et al., 2017), predict
# conversion to a CDR of 0.5 or higher, beyond baseline volume and beyond medial temporal atrophy?

# Design. Landmark analysis with Cox models. Atrophy rate is the annual percent volume loss from the
# scans within `ATROPHY_WINDOW_YEARS` of the baseline scan; follow-up starts at the last scan in that
# window (the landmark). `loss_` is percent loss, positive = atrophy, z-scored, so a hazard ratio
# above 1 per +1 SD means faster atrophy goes with higher hazard. Baseline volume is the residual on
# eTIV, z-scored.

# Regions. Primary (the Bonferroni family of two): rostral ACC and medial OFC. Reference, no correction:
# hippocampus, entorhinal cortex, amygdala and their sum (MTL). Comparators from the earlier six-
# region analysis: ACC, OFC, middle frontal gyri (DLPFC proxy), their sum, and the rest of that set
# (caudal ACC + middle frontal + lateral OFC).

# Caution. The two regions were chosen from an external study, but after earlier analyses of these
# participants had shown them to be strong predictors, so the estimates are probably optimistic and
# are not an independent test. Section 11C uses region sets defined only from the ENIGMA study, and
# 11D compares the pair with the rest of the earlier set.

# Hypotheses. H1: each primary region's rate predicts conversion beyond its baseline volume (Bonferroni
# across two). H2: the pair's rate carries information beyond the MTL rate, and the reverse. H3
# (exploratory): the pair's hazard ratio is larger than that of the rest of the earlier set. H4
# (exploratory): baseline MTL volume predicts later pair atrophy more than the reverse. D1, D2:
# depressive symptoms add to or modify the rate effect.

# This lean version keeps the main analysis (Sections 3 to 5), lead-lag (7), depressive symptoms (8),
# robustness (11), and the region-set, reliability, global-atrophy, random-parcel and head-to-head
# checks (11C, 11D). The full file, `OASIS3_mpfc_atrophy.Rmd`, also has the baseline-volume
# reconciliation (6), persistent symptoms and Bayesian, Firth and imputation analyses (8A, 8B),
# cognitive slopes (9), the 42-region screen (10), baseline cognition (11.1), shrunken rates (11.5),
# change-to-change lead-lag (11.6), thickness (11.8), replication (11.9), absolute risk (11.10), scan
# interval (11.11), supplementary figures (11A), the joint model (11B) and longer windows (11C.5).

# 0. Packages and configuration --------

options(repos = c(CRAN = "https://cloud.r-project.org"))
core_pkgs <- c("dplyr", "tidyr", "readr", "stringr", "purrr", "tibble", "survival", "broom", "ggplot2", "knitr")
to_install <- core_pkgs[!core_pkgs %in% rownames(installed.packages())]
for (p in to_install) tryCatch(install.packages(p, dependencies = TRUE), error = function(e) message("Could not install ", p, ": ", conditionMessage(e)))
invisible(lapply(core_pkgs, library, character.only = TRUE))

# TWO colour themes, used consistently in every figure:
#   depression (anything about depressive symptoms): lavender, purple and brick
#   brain regions (anything about regions, atrophy, volume): navy, blue and orange (plus grey)
# There is no green anywhere. Medial prefrontal-cingulate regions are orange and medial temporal regions (hippocampus, MTL sum) are blue wherever a figure separates them.
PAL <- list(depression = c(None = "#C9BEDB", Intermittent = "#7A4EA3", Persistent = "#A8382A"),
            frontal = "#D97706", mtl = "#2B7BBA", neutral = "#1F2A44", grey = "#7A8594", light = "#8CC4EA")

# ---- Paths and sample (same definitions as the other analyses) ----
data_dir <- get_data_dir("OASIS3_DIR")
MRI_WINDOW_DAYS   <- 730
CONVERSION_CUTOFF <- 0.5
FS_QC_EXCLUDE     <- character(0)
GDS_WINDOW_DAYS   <- 365
BILATERAL         <- TRUE
EXCLUDE_REGIONS   <- "Ventricle|Inf-Lat-Vent|choroid|vessel|hypointens|Optic|Lesion|unknown|corpuscallosum|frontalpole|temporalpole|UnsegmentedWhiteMatter|CSF"
COVARS <- c("age_c", "sex_factor", "race_factor", "educ_years", "apoe_e4_carrier")
MIN_TESTS         <- 4        # composite construction (same rules as the decline analyses)
MIN_DOMAIN_TESTS  <- 2
MIN_TEST_N        <- 100

# ---- Atrophy and landmark design ----
ATROPHY_WINDOW_YEARS <- 4     # scans up to this many years after the baseline scan are used for the atrophy rate
MIN_SPAN_YEARS       <- 0.5   # the last scan in the window must be at least this long after the baseline scan
PRIMARY_NORM         <- "baseline_etiv"   # every scan divided by the baseline-scan eTIV
MIN_MMSE_VISITS <- 3; MIN_MMSE_SPAN <- 1; MIN_COMP_VISITS <- 3; MIN_COMP_SPAN <- 1
PRIMARY_REGIONS <- c("racc", "mofc")                               # the Bonferroni family: rostral ACC and medial OFC
MTL_REGIONS     <- c("hippocampus", "entorhinal", "amygdala")      # reference regions (benchmark), reported without correction
REF_REGIONS     <- c(PRIMARY_REGIONS, MTL_REGIONS)
COMPOSITES      <- c(MTL_REGIONS, "mtl", "mpfc", "pfc", "acc", "ofc", "dlpfc", "cacc", "lofc", "pfc_rest")   # everything reported without correction next to the two primary regions: the MTL reference regions and sum, the pair (mpfc), and the comparators from the earlier six-region analysis
BOOT_B <- 200                 # bootstrap resamples for the cross-lagged intervals
CV_B   <- 100                 # bootstrap resamples for the optimism-corrected C-index
HEALTH_WINDOW_DAYS <- 730     # window around the baseline cognitive assessment for health history and BMI
# How baseline volumes are adjusted for head size in the main analyses ("regression" is the residual method):
#   "residual": residuals of a regression of volume on eTIV (optionally also on sex), z-scored    [primary]
#   "ratio":    volume / eTIV, z-scored (the earlier approach)
#   "raw":      raw volume, with eTIV (z-scored) added as a covariate in every model
PRIMARY_VOL <- "residual"
HEAD_RESID_BY_SEX <- FALSE    # TRUE: regress volume on eTIV and sex together
RUN_EXTENSIONS  <- TRUE       # Section 11 (robustness and extensions for a standalone paper); FALSE skips all of it
PERM_B <- 200                 # random parcel sets for the specificity test in Section 11C.4
LAG_YEARS       <- c(1, 2)    # reverse-causation check: drop the first 1 and 2 years of follow-up after the landmark
set.seed(2026)
safe <- function(expr, what = "") tryCatch(expr, error = function(e) { cat("Skipped", what, ":", conditionMessage(e), "\n"); NULL })

# first non-missing value of each variable from the assessment closest to baseline (within a window)
nearest_to_baseline <- function(df, base_days, vars, window = Inf) {
  df %>%
    inner_join(base_days, by = "OASISID") %>%
    mutate(gap = abs(day - base_day)) %>%
    filter(gap <= window) %>%
    arrange(OASISID, gap, day) %>%
    group_by(OASISID) %>%
    summarise(across(all_of(vars), ~ .x[which(!is.na(.x))[1]]), .groups = "drop")
}

# 1. Load data --------

rd <- function(f) read_csv(file.path(data_dir, f), show_col_types = FALSE)

df_brain        <- rd("OASIS3_Freesurfer_output.csv")
df_demographics <- rd("OASIS3_demographics.csv")
df_cdr          <- rd("OASIS3_UDSb4_cdr.csv")
df_gds          <- rd("OASIS3_UDSb6_gds.csv")
df_cog          <- rd("OASIS3_UDSc1_cognitive_assessments.csv")
df_health       <- rd("OASIS3_UDSa5_health_history.csv")
df_physical     <- rd("OASIS3_UDSb1_physical_eval.csv")

table(df_demographics$race, useNA = "ifany")

# 2. Data preparation --------
# The cohort, covariates and outcomes are defined as in the other analyses: cognitively normal at the
# earliest valid CDR, a valid FreeSurfer MRI within 730 days, and at least one follow-up CDR and MMSE.

## 2.1 Cognitive data and baseline --------

cdr <- df_cdr %>%
  transmute(OASISID = as.character(OASISID),
            day = as.numeric(days_to_visit), age = `age at visit`,
            MMSE, CDRSUM, CDRTOT) %>%
  arrange(OASISID, day)

# Earliest VALID assessment (non-missing CDRSUM) defines baseline
cog_base <- cdr %>%
  filter(!is.na(CDRSUM)) %>%
  group_by(OASISID) %>% slice(1) %>% ungroup() %>%
  rename(base_day = day, baseline_age = age, baseline_MMSE = MMSE,
         baseline_CDRSUM = CDRSUM, baseline_CDRTOT = CDRTOT)

ids_cn    <- cog_base %>% filter(baseline_CDRTOT == 0) %>% pull(OASISID)
base_days <- cog_base %>% filter(OASISID %in% ids_cn) %>% select(OASISID, base_day)

fu_counts <- cdr %>%
  filter(!is.na(CDRSUM)) %>%
  inner_join(base_days, by = "OASISID") %>%
  filter(day > base_day) %>%
  count(OASISID, name = "n_followup")

## 2.2 Regional features and the baseline scan --------

reg_map <- tibble(col = names(df_brain)) %>%
  filter(str_detect(col, "^(lh_|rh_|Left-|Right-).+_volume$")) %>%
  mutate(hemi   = if_else(str_detect(col, "^(lh_|Left-)"), "L", "R"),
         region = col %>% str_remove("^(lh_|rh_|Left-|Right-)") %>% str_remove("_volume$"),
         system = if_else(str_detect(col, "^(lh_|rh_)"), "cortical", "subcortical")) %>%
  filter(!str_detect(region, EXCLUDE_REGIONS))

# keep only regions measured in both hemispheres
both <- reg_map %>% count(region) %>% filter(n == 2) %>% pull(region)
reg_map <- reg_map %>% filter(region %in% both)

feat <- if (BILATERAL) {
  reg_map %>% group_by(region, system) %>% summarise(cols = list(col), .groups = "drop") %>% mutate(feature = region)
} else {
  reg_map %>% mutate(cols = as.list(col), feature = paste0(region, "_", hemi)) %>% select(feature, region, system, cols)
}

feat_mat <- sapply(feat$cols, function(cc) rowMeans(as.matrix(df_brain[, cc, drop = FALSE])))
colnames(feat_mat) <- feat$feature

scans <- bind_cols(
  df_brain %>% transmute(OASISID = str_extract(MR_session, "OAS\\d+"),
                         mri_day = as.numeric(str_extract(MR_session, "(?<=_d)\\d+")),
                         fs_qc   = `FS QC Status`,
                         etiv    = IntraCranialVol),
  as_tibble(feat_mat))

scans_valid <- scans %>%
  filter(!is.na(OASISID), !is.na(mri_day), !is.na(etiv), etiv > 0,
         !(fs_qc %in% FS_QC_EXCLUDE),
         if_all(all_of(feat$feature), ~ !is.na(.x)))

# scan closest in time to baseline cognition (ties -> earlier scan), then the 2-year window
mri_best <- base_days %>%
  inner_join(scans_valid, by = "OASISID") %>%
  mutate(mri_gap_days = abs(mri_day - base_day)) %>%
  arrange(OASISID, mri_gap_days, mri_day) %>%
  group_by(OASISID) %>% slice(1) %>% ungroup()

ids_mri_2y  <- mri_best %>% filter(mri_gap_days <= MRI_WINDOW_DAYS) %>% pull(OASISID)
ids_cdr_fu  <- intersect(ids_mri_2y, fu_counts$OASISID)
ids_mmse_fu <- cdr %>%
  filter(!is.na(MMSE)) %>% inner_join(base_days, by = "OASISID") %>%
  filter(day > base_day) %>% distinct(OASISID) %>% pull(OASISID)
ids_final <- intersect(ids_cdr_fu, ids_mmse_fu)

## 2.3 Covariates --------

if (!"AgeatDeath" %in% names(df_demographics)) df_demographics$AgeatDeath <- NA_real_
demo <- df_demographics %>%
  transmute(
    OASISID = as.character(OASISID),
    sex_factor  = factor(GENDER, levels = c(1, 2), labels = c("Male", "Female")),
    race_factor = factor(case_when(
      race == "White" ~ "White",
      race %in% c("Black", "ASIAN", "AIAN", "more than one") ~ "Non-white",
      TRUE ~ NA_character_), levels = c("White", "Non-white")),
    educ_years  = if_else(EDUC %in% c(88, 99), NA_real_, as.numeric(EDUC)),
    death_age   = suppressWarnings(as.numeric(AgeatDeath)),            # used to classify last visits (terminal event vs dropout)
    apoe_e4_carrier = factor(case_when(
      as.character(APOE) %in% c("22", "23", "32", "33") ~ "Non-carrier",
      as.character(APOE) %in% c("24", "42", "34", "43", "44") ~ "Carrier",
      TRUE ~ NA_character_), levels = c("Non-carrier", "Carrier")))

base <- cog_base %>%
  filter(OASISID %in% ids_final) %>%
  left_join(mri_best %>% select(OASISID, mri_day, mri_gap_days, etiv, all_of(feat$feature)), by = "OASISID") %>%
  left_join(demo, by = "OASISID") %>%
  mutate(age_c = baseline_age - mean(baseline_age, na.rm = TRUE))
stopifnot(!anyDuplicated(base$OASISID))

base_cc <- base %>% filter(if_all(all_of(c(COVARS, "baseline_MMSE")), ~ !is.na(.x)))

## 2.4 Conversion and MMSE data --------

join_base <- function(d) {
  d %>%
    inner_join(base_cc %>% select(OASISID, base_day, all_of(COVARS), baseline_MMSE), by = "OASISID") %>%
    filter(day >= base_day) %>%
    mutate(time_years = (day - base_day) / 365.25) %>%
    arrange(OASISID, day) %>%
    group_by(OASISID) %>% mutate(wave = row_number()) %>% ungroup()
}

df_cdr_long <- join_base(filter(cdr, !is.na(CDRSUM)))
surv_dat <- df_cdr_long %>%
  filter(time_years > 0, !is.na(CDRTOT)) %>%
  mutate(ev = CDRTOT >= CONVERSION_CUTOFF) %>%
  group_by(OASISID) %>%
  summarise(event = as.integer(any(ev)),
            time  = if (any(ev)) min(time_years[ev]) else max(time_years),
            .groups = "drop")

df_gee <- join_base(filter(cdr, !is.na(MMSE))) %>%
  group_by(OASISID) %>% filter(any(day > base_day)) %>% ungroup() %>%
  as.data.frame()

## 2.5 Depressive symptoms (GDS) --------

gds <- df_gds %>%
  transmute(OASISID = as.character(OASISID),
            day = as.numeric(days_to_visit),
            gds_total = if_else(GDS %in% 0:15, as.numeric(GDS), NA_real_))   # 88 etc. -> NA

bd <- base_days
gds_base <- nearest_to_baseline(gds, bd, "gds_total", GDS_WINDOW_DAYS) %>%
  mutate(gds_any = factor(if_else(gds_total == 0, "None", "Any"), levels = c("None", "Any")))
cat("Participants with a baseline GDS (within", GDS_WINDOW_DAYS, "days):", nrow(gds_base), "\n")

## 2.6 Cognitive composite scores --------
# Built as in the decline analyses (see that file). Composite slopes include practice effects, so read
# them as relative differences between people.
names(df_cog) <- toupper(names(df_cog))

# test specification: valid range, direction, transformation and domain
tests <- tribble(
  ~code,      ~label,                                 ~lo, ~hi,  ~higher_better, ~use_log, ~domain,
  "LOGIMEM",  "Logical memory, immediate (UDS)",        0,   25,  TRUE,  FALSE, "memory",
  "MEMUNITS", "Logical memory, delayed (UDS)",          0,   25,  TRUE,  FALSE, "memory",
  "LOGMEM",   "Logical memory, immediate (legacy)",     0,   50,  TRUE,  FALSE, "memory",
  "LMDELAY",  "Logical memory, delayed (legacy)",       0,   50,  TRUE,  FALSE, "memory",
  "SRTFREE",  "Selective reminding, free recall",       0,   80,  TRUE,  FALSE, "memory",
  "SRTTOTAL", "Selective reminding, total",             0,   80,  TRUE,  FALSE, "memory",
  "DIGIF",    "Digit span forward (UDS)",               0,   20,  TRUE,  FALSE, "attention",
  "DIGFOR",   "Digit span forward (legacy)",            0,   20,  TRUE,  FALSE, "attention",
  "DIGSYM",   "Digit symbol",                           0,  135,  TRUE,  FALSE, "attention",
  "TRAILA",   "Trail Making A, seconds (UDS)",          5,  150,  FALSE, TRUE,  "attention",
  "TMA",      "Trail Making A, seconds (legacy)",       5,  150,  FALSE, TRUE,  "attention",
  "DIGIB",    "Digit span backward (UDS)",              0,   20,  TRUE,  FALSE, "executive",
  "DIGBACK",  "Digit span backward (legacy)",           0,   20,  TRUE,  FALSE, "executive",
  "TRAILB",   "Trail Making B, seconds (UDS)",         10,  300,  FALSE, TRUE,  "executive",
  "TMB",      "Trail Making B, seconds (legacy)",      10,  300,  FALSE, TRUE,  "executive",
  "LETTNUM",  "Letter-number sequencing",               0,   30,  TRUE,  FALSE, "executive",
  "ANIMALS",  "Animal fluency",                         0,   77,  TRUE,  FALSE, "language",
  "VEG",      "Vegetable fluency",                      0,   77,  TRUE,  FALSE, "language",
  "BNT",      "Boston naming",                          0,   60,  TRUE,  FALSE, "language")

# This file holds both UDS-style names and legacy names for similar tests (different scoring in different eras).
# Each column is z-scored on its own, so a visit's composite averages whichever of its tests were given.
tests <- tests %>% filter(code %in% names(df_cog))
cat("Tests found in the file:", paste(tests$code, collapse = ", "), "\n")
stopifnot(nrow(tests) >= 3)

cog <- df_cog %>%
  transmute(OASISID = as.character(OASISID), day = as.numeric(DAYS_TO_VISIT),
            across(all_of(tests$code), as.numeric))
for (i in seq_len(nrow(tests))) {
  x <- cog[[tests$code[i]]]
  ok <- !is.na(x) & x >= tests$lo[i] & x <= tests$hi[i]
  x[!ok] <- NA_real_
  if (tests$use_log[i]) x <- log(x)
  cog[[tests$code[i]]] <- x
}

# first post-baseline value of each test, in the analytic sample, defines the z-score scale
diag_tab <- tibble(Code = tests$code,
                   `non-missing` = map_int(tests$code, ~ sum(!is.na(cog[[.x]]))),
                   min = map_dbl(tests$code, ~ suppressWarnings(min(cog[[.x]], na.rm = TRUE))),
                   median = map_dbl(tests$code, ~ median(cog[[.x]], na.rm = TRUE)),
                   max = map_dbl(tests$code, ~ suppressWarnings(max(cog[[.x]], na.rm = TRUE))))
diag_tab <- diag_tab %>% mutate(across(c(min, median, max), ~ round(.x, 2)))
kable(diag_tab, caption = "Candidate test columns after cleaning to the valid ranges (log seconds for timed tests).")

first_vals <- cog %>%
  inner_join(base_days, by = "OASISID") %>% filter(OASISID %in% base_cc$OASISID, day >= base_day) %>%
  arrange(OASISID, day) %>% group_by(OASISID) %>%
  summarise(across(all_of(tests$code), ~ .x[which(!is.na(.x))[1]]), .groups = "drop")
scale_tab <- tibble(code = tests$code,
                    n_base = map_int(tests$code, ~ sum(!is.na(first_vals[[.x]]))),
                    mean = map_dbl(tests$code, ~ mean(first_vals[[.x]], na.rm = TRUE)),
                    sd = map_dbl(tests$code, ~ sd(first_vals[[.x]], na.rm = TRUE)))
tests <- tests %>% left_join(scale_tab, by = "code") %>% filter(n_base >= MIN_TEST_N)
cat("Tests with at least", MIN_TEST_N, "baseline values (used in the composite):", paste(tests$code, collapse = ", "), "\n")

zcols <- paste0("z_", tests$code)
for (i in seq_len(nrow(tests))) {
  z <- (cog[[tests$code[i]]] - tests$mean[i]) / tests$sd[i]
  cog[[zcols[i]]] <- if (tests$higher_better[i]) z else -z
}
comp_mean <- function(cols, need) {
  cols <- intersect(cols, zcols)
  if (length(cols) == 0) return(rep(NA_real_, nrow(cog)))
  m <- as.matrix(cog[, cols, drop = FALSE])
  out <- rowMeans(m, na.rm = TRUE); out[rowSums(!is.na(m)) < min(need, length(cols))] <- NA_real_; out
}
cog$comp_global <- comp_mean(zcols, MIN_TESTS)
for (dm in unique(tests$domain)) cog[[paste0("comp_", dm)]] <- comp_mean(paste0("z_", tests$code[tests$domain == dm]), MIN_DOMAIN_TESTS)

# re-standardize every composite to the baseline distribution (1 unit = 1 baseline SD)
comp_cols <- c("comp_global", paste0("comp_", unique(tests$domain)))
first_comp <- cog %>%
  inner_join(base_days, by = "OASISID") %>% filter(OASISID %in% base_cc$OASISID, day >= base_day) %>%
  arrange(OASISID, day) %>% group_by(OASISID) %>%
  summarise(across(all_of(comp_cols), ~ .x[which(!is.na(.x))[1]]), .groups = "drop")
for (cc in comp_cols) {
  m <- mean(first_comp[[cc]], na.rm = TRUE); s <- sd(first_comp[[cc]], na.rm = TRUE)
  cog[[cc]] <- (cog[[cc]] - m) / s
}

tests %>% transmute(Test = label, Code = code, Domain = domain, `Baseline n` = n_base,
                    Direction = if_else(higher_better, "higher = better", "reversed (log seconds)")) %>%
  kable(caption = "Tests used in the composite.")

## 2.6b Global brain measures (comparators for regional atrophy) --------
# Whole-brain, lateral-ventricle and cortical gray-matter volumes come from the same FreeSurfer file.
# They are used to ask whether regional atrophy carries information beyond global atrophy.
pick_col <- function(cands) { hit <- cands[cands %in% names(df_brain)]; if (length(hit)) hit[1] else NA_character_ }
wb_col <- pick_col(c("BrainSegVol", "BrainSegVolNotVent", "SupraTentorialVol")); cx_col <- pick_col(c("CortexVol", "TotalGrayVol"))
ven_cols <- names(df_brain)[str_detect(names(df_brain), "Lateral-Ventricle") & str_detect(names(df_brain), "^(Left|Right|lh|rh)")]
glob_tbl <- tibble(OASISID = str_extract(df_brain$MR_session, "OAS\\d+"), mri_day = as.numeric(str_extract(df_brain$MR_session, "(?<=_d)\\d+")))
if (!is.na(wb_col))        glob_tbl[["Whole brain"]]          <- df_brain[[wb_col]]
if (!is.na(cx_col))        glob_tbl[["Cortical gray matter"]] <- df_brain[[cx_col]]
if (length(ven_cols) >= 1) glob_tbl[["Lateral ventricles"]]   <- rowSums(as.matrix(df_brain[, ven_cols, drop = FALSE]))
GLOBALS <- setdiff(names(glob_tbl), c("OASISID", "mri_day"))
glob_tbl <- glob_tbl %>% filter(!is.na(OASISID), !is.na(mri_day)) %>% distinct(OASISID, mri_day, .keep_all = TRUE)
GLOB_MAP  <- c(g_wb = "Whole brain", g_cx = "Cortical gray matter", g_vent = "Lateral ventricles")
GLOB_REGS <- as.list(GLOB_MAP[GLOB_MAP %in% GLOBALS])
HAVE_GLOBALS    <- length(GLOB_REGS) > 0
HAVE_CORTEXVOL  <- identical(cx_col, "CortexVol")      # needed for the "rest of cortex" measure
cat("Global measures found:", ifelse(HAVE_GLOBALS, paste(GLOBALS, collapse = ", "), "none (the global-adjustment section is skipped)"), "\n")
cat("Columns used -> whole brain:", wb_col, "| cortical gray matter:", cx_col, "| ventricles:", paste(ven_cols, collapse = " + "), "\n")

## 2.6c Cardiometabolic risk factors (sensitivity analysis only) --------
# Hypertension, high cholesterol, diabetes and smoking (>= 100 cigarettes in a lifetime) come from the
# UDS health history; BMI comes from the physical examination (height and weight, with implausible
# values removed). Each is the value nearest the baseline cognitive assessment within
# `HEALTH_WINDOW_DAYS`.
health <- df_health %>% transmute(OASISID = as.character(OASISID), day = as.numeric(days_to_visit),
  ht  = case_when(HYPERTEN %in% c(1, 2) ~ 1, HYPERTEN == 0 ~ 0, TRUE ~ NA_real_),        # 1 = recent/active, 2 = remote/inactive
  hc  = case_when(HYPERCHO %in% c(1, 2) ~ 1, HYPERCHO == 0 ~ 0, TRUE ~ NA_real_),
  dm  = case_when(DIABETES %in% c(1, 2) ~ 1, DIABETES == 0 ~ 0, TRUE ~ NA_real_),
  smk = case_when(TOBAC100 == 1 ~ 1, TOBAC100 == 0 ~ 0, TRUE ~ NA_real_))
phys <- df_physical %>% transmute(OASISID = as.character(OASISID), day = as.numeric(days_to_visit),
  height_in = if_else(HEIGHT >= 40 & HEIGHT <= 90,  as.numeric(HEIGHT), NA_real_), weight_lb = if_else(WEIGHT >= 70 & WEIGHT <= 500, as.numeric(WEIGHT), NA_real_),
  BMI = weight_lb / height_in^2 * 703) %>% mutate(BMI = if_else(BMI >= 12 & BMI <= 70, BMI, NA_real_)) %>% select(OASISID, day, BMI)
cm_tab <- nearest_to_baseline(health, base_days, c("ht", "hc", "dm", "smk"), HEALTH_WINDOW_DAYS) %>%
  full_join(nearest_to_baseline(phys, base_days, "BMI", HEALTH_WINDOW_DAYS), by = "OASISID")
cm_tab %>% filter(OASISID %in% base_cc$OASISID) %>%
  summarise(across(c(ht, hc, dm, smk), ~ sprintf("%d (%.0f%%)", sum(.x == 1, na.rm = TRUE), 100 * mean(.x == 1, na.rm = TRUE))), `BMI, mean` = round(mean(BMI, na.rm = TRUE), 1),
            across(c(ht, hc, dm, smk, BMI), ~ sum(is.na(.x)), .names = "missing_{.col}")) %>% kable(caption = "Cardiometabolic risk factors in the analytic baseline sample (n and %; missing counts at the right).")

## 2.7 Region definitions --------
# Primary cortical regions: rostral anterior cingulate (`racc`) and medial orbitofrontal cortex
# (`mofc`); `mpfc` is their sum. Comparators from the earlier six-region analysis: ACC = rostral +
# caudal anterior cingulate; OFC = medial + lateral orbitofrontal cortex; DLPFC is approximated by the
# rostral + caudal middle frontal gyri (the Desikan-Killiany atlas has no DLPFC label), which have
# essentially no thinning in adult depression in the ENIGMA analysis and are kept only as a lateral
# prefrontal comparator; `pfc` = ACC + DLPFC + OFC.
fname <- function(x) {
  m <- feat$feature[match(tolower(x), tolower(feat$feature))]
  if (anyNA(m)) stop("Region not found: ", paste(x[is.na(m)], collapse = ", "), "\nAvailable features include: ", paste(head(feat$feature, 60), collapse = ", "))
  m
}
REG <- list(entorhinal = fname("entorhinal"), amygdala = fname("amygdala"), hippocampus = fname("hippocampus"),
            racc = fname("rostralanteriorcingulate"), mofc = fname("medialorbitofrontal"), cacc = fname("caudalanteriorcingulate"), lofc = fname("lateralorbitofrontal"),
            acc = fname(c("rostralanteriorcingulate", "caudalanteriorcingulate")),
            dlpfc = fname(c("rostralmiddlefrontal", "caudalmiddlefrontal")),
            ofc = fname(c("medialorbitofrontal", "lateralorbitofrontal")))
REG$occ      <- fname(c("lateraloccipital", "cuneus", "pericalcarine", "lingual"))     # negative-control region (primary visual cortex and surround)
REG$mtl      <- unname(unlist(REG[c("entorhinal", "amygdala", "hippocampus")]))
REG$pfc      <- unname(unlist(REG[c("acc", "dlpfc", "ofc")]))
REG$mpfc     <- unname(unlist(REG[c("racc", "mofc")]))
REG$pfc_rest <- unname(unlist(REG[c("cacc", "dlpfc", "lofc")]))   # the rest of the earlier frontal-cingulate set: caudal ACC + middle frontal + lateral OFC (no overlap with mpfc)
REG_LABEL <- c(entorhinal = "Entorhinal", amygdala = "Amygdala", hippocampus = "Hippocampus", racc = "Rostral anterior cingulate", mofc = "Medial orbitofrontal",
               mpfc = "Medial prefrontal-cingulate (rostral ACC + medial OFC)", cacc = "Caudal anterior cingulate, comparator", lofc = "Lateral orbitofrontal, comparator",
               pfc_rest = "Rest of earlier set (caudal ACC + middle frontal + lateral OFC), comparator", acc = "Anterior cingulate (rostral + caudal), comparator", ofc = "Orbitofrontal (medial + lateral), comparator",
               dlpfc = "Lateral prefrontal (middle frontal), comparator", pfc = "Frontal-cingulate (ACC + DLPFC + OFC), earlier set",
               occ = "Occipital (negative control)", mtl = "Medial temporal (sum of 3)")
lab <- function(x) ifelse(x %in% names(REG_LABEL), unname(REG_LABEL[x]), x)
print(REG[c("racc", "mofc", "mpfc", "pfc_rest")])

## 2.8 Atrophy rates, landmark outcomes and covariates (one function, so it can be rerun under other settings) --------

make_atrophy_data <- function(regs = REG, norm = PRIMARY_NORM, vol = PRIMARY_VOL, win = ATROPHY_WINDOW_YEARS, min_span = MIN_SPAN_YEARS, globals = TRUE) {
  sc <- scans_valid %>%
    filter(OASISID %in% base_cc$OASISID) %>%
    inner_join(base_cc %>% select(OASISID, t0 = mri_day, etiv0 = etiv, sex_factor), by = "OASISID") %>%
    mutate(t = (mri_day - t0) / 365.25, denom = if (norm == "baseline_etiv") etiv0 else etiv)
  use_glob <- globals && HAVE_GLOBALS
  if (use_glob) { sc <- sc %>% left_join(glob_tbl, by = c("OASISID", "mri_day")); regs <- c(regs, GLOB_REGS) }
  for (nm in names(regs)) sc[[paste0("v_", nm)]] <- rowSums(as.matrix(sc[, regs[[nm]], drop = FALSE])) / sc$denom
  # "rest of cortex" = total cortex minus the region (both hemispheres), for cortical regions only
  cort <- intersect(c("entorhinal", "racc", "mofc", "mpfc", "acc", "dlpfc", "ofc", "pfc", "cacc", "lofc", "pfc_rest"), names(regs))
  rest_names <- character(0)
  if (use_glob && HAVE_CORTEXVOL && "g_cx" %in% names(regs)) {
    for (nm in cort) { sc[[paste0("v_rest_", nm)]] <- (sc[["Cortical gray matter"]] - 2 * rowSums(as.matrix(sc[, regs[[nm]], drop = FALSE]))) / sc$denom }
    rest_names <- paste0("rest_", cort)
  }
  base_v <- sc %>% filter(t == 0) %>% group_by(OASISID) %>% slice(1) %>% ungroup()
  for (nm in names(regs)) {
    raw <- rowSums(as.matrix(base_v[, regs[[nm]], drop = FALSE])); base_v[[paste0("raw_", nm)]] <- raw
    adj <- switch(vol,
      ratio    = raw / base_v$etiv0,
      residual = residuals(if (HEAD_RESID_BY_SEX) lm(raw ~ base_v$etiv0 + base_v$sex_factor, na.action = na.exclude) else lm(raw ~ base_v$etiv0, na.action = na.exclude)),
      raw      = raw)
    base_v[[paste0("z_", nm)]] <- as.numeric(scale(adj))
  }
  base_v$etiv_z <- as.numeric(scale(base_v$etiv0))
  base_z   <- base_v %>% select(OASISID, starts_with("z_"), etiv_z)
  base_raw <- base_v %>% select(OASISID, etiv0, starts_with("raw_"))
  rate_one <- function(d, v) {
    y <- 100 * d[[v]] / d[[v]][d$t == 0][1]; ok <- is.finite(y)
    if (sum(ok) < 2 || !any(d$t[ok] == 0)) return(NA_real_)
    unname(-coef(lm(y ~ t, data = data.frame(y = y[ok], t = d$t[ok])))[2])      # percent LOSS per year
  }
  rate_names <- c(names(regs), rest_names)
  win_d <- sc %>% filter(t >= 0, t <= win) %>% group_by(OASISID) %>% filter(n() >= 2, any(t == 0), max(t) >= min_span) %>% ungroup()
  med_tab <- map_dfr(split(win_d, win_d$OASISID), function(d) {
    d <- d[order(d$t), ]
    rates <- vapply(rate_names, function(nm) rate_one(d, paste0("v_", nm)), numeric(1))
    bind_cols(tibble(OASISID = d$OASISID[1], n_scans = nrow(d), span = max(d$t)), as_tibble(as.list(setNames(rates, paste0("loss_", rate_names)))))
  })
  lm_tab <- med_tab %>% select(OASISID, L = span)
  cdr_t <- cdr %>% filter(!is.na(CDRTOT)) %>% inner_join(base_cc %>% select(OASISID, t0 = mri_day), by = "OASISID") %>%
    mutate(t = (day - t0) / 365.25) %>% inner_join(lm_tab, by = "OASISID")
  conv <- cdr_t %>% group_by(OASISID) %>%
    summarise(prior_event = any(CDRTOT >= CONVERSION_CUTOFF & t <= L), n_post = sum(t > L), ev_after = any(CDRTOT >= CONVERSION_CUTOFF & t > L),
              time_lm = if (any(CDRTOT >= CONVERSION_CUTOFF & t > L)) min(t[CDRTOT >= CONVERSION_CUTOFF & t > L]) - first(L)
                        else if (any(t > L)) max(t[t > L]) - first(L) else NA_real_, .groups = "drop") %>%
    filter(!prior_event, n_post >= 1) %>% transmute(OASISID, time_lm, event = as.integer(ev_after))
  mm <- cdr %>% filter(!is.na(MMSE)) %>% inner_join(base_cc %>% select(OASISID, t0 = mri_day), by = "OASISID") %>%
    mutate(t = (day - t0) / 365.25) %>% inner_join(lm_tab, by = "OASISID") %>% filter(t > L)
  mmse_slope <- mm %>% group_by(OASISID) %>% filter(n() >= MIN_MMSE_VISITS, max(t) - min(t) >= MIN_MMSE_SPAN) %>%
    summarise(mmse_slope = unname(coef(lm(MMSE ~ t))[2]), .groups = "drop")
  comp_t <- cog %>% select(OASISID, day, all_of(COMP_USE)) %>% inner_join(base_cc %>% select(OASISID, t0 = mri_day), by = "OASISID") %>%
    mutate(t = (day - t0) / 365.25) %>% inner_join(lm_tab, by = "OASISID") %>% filter(t > L)
  comp_slopes <- map(COMP_USE, function(cc) {
    comp_t %>% mutate(y_ = .data[[cc]]) %>% filter(!is.na(y_)) %>% group_by(OASISID) %>%
      filter(n() >= MIN_COMP_VISITS, max(t) - min(t) >= MIN_COMP_SPAN) %>% summarise(slope = unname(coef(lm(y_ ~ t))[2]), .groups = "drop") %>%
      rename(!!paste0("slope_", sub("comp_", "", cc)) := slope)
  }) %>% reduce(full_join, by = "OASISID")
  cov_tab <- base_cc %>% transmute(OASISID, baseline_age, base_day, mri_day, age_c, female = as.numeric(sex_factor == "Female"),
                                   nonwhite = as.numeric(race_factor == "Non-white"), educ_c = educ_years - 16, apoe4 = as.numeric(apoe_e4_carrier == "Carrier"))
  ever_conv <- surv_dat %>% transmute(OASISID, ever_converted = event)
  md <- med_tab %>% inner_join(cov_tab, by = "OASISID") %>%
    left_join(base_z, by = "OASISID") %>% left_join(conv, by = "OASISID") %>% left_join(mmse_slope, by = "OASISID") %>% left_join(comp_slopes, by = "OASISID") %>%
    left_join(gds_base %>% select(OASISID, gds_total), by = "OASISID") %>% left_join(ever_conv, by = "OASISID") %>%
    left_join(cm_tab, by = "OASISID") %>%
    mutate(age_lm = baseline_age + (mri_day - base_day) / 365.25 + span, age_lm_c = age_lm - mean(age_lm), span_c = span - mean(span),
           tstart = (mri_day - base_day) / 365.25 + span, tstop = tstart + time_lm, BMI_c = BMI - mean(BMI, na.rm = TRUE))
  list(med_dat = md, base_z = base_z, base_raw = base_raw)
}
COMP_USE <- intersect(c("comp_global", "comp_executive", "comp_memory"), names(cog)); stopifnot(length(COMP_USE) > 0)

# four head-size handlings (normalisation of the scans for the rate x adjustment of the baseline volume)
SCEN <- list(`Regression (residual) volumes` = c("baseline_etiv", "residual"), `Ratio to eTIV` = c("baseline_etiv", "ratio"),
             `Raw volume, eTIV as covariate` = c("baseline_etiv", "raw"), `Ratio, each scan's own eTIV` = c("scan_etiv", "ratio"))
AD <- lapply(SCEN, function(x) make_atrophy_data(norm = x[1], vol = x[2]))
VOL_LABEL <- c(residual = "Regression (residual) volumes", ratio = "Ratio to eTIV", raw = "Raw volume, eTIV as covariate")
AD1  <- AD[[VOL_LABEL[[PRIMARY_VOL]]]]; dat1 <- AD1$med_dat                     # primary
dat2 <- AD[["Ratio, each scan's own eTIV"]]$med_dat                              # alternative: each scan's own eTIV
cov_base6 <- c("age_lm_c", "female", "nonwhite", "educ_c", "apoe4", "span_c")
cov_cox   <- c(cov_base6, if (PRIMARY_VOL == "raw") "etiv_z")                    # raw volumes need eTIV as a covariate
bt <- function(x) paste0("`", x, "`")
tibble(Step = c("Analytic baseline sample", "... with >= 2 scans in the window", "... conversion-free at the landmark with a later CDR", "... conversions after the landmark",
                "... with an MMSE slope", "... with a global composite slope"),
       n = c(nrow(base_cc), nrow(dat1), sum(!is.na(dat1$time_lm)), sum(dat1$event == 1, na.rm = TRUE), sum(!is.na(dat1$mmse_slope)), sum(!is.na(dat1$slope_global)))) %>%
  kable(caption = "Landmark sample.")

## 2.9 Characteristics of the landmark sample --------

chr <- dat1 %>% filter(!is.na(time_lm), time_lm > 0) %>%
  left_join(base_cc %>% select(OASISID, baseline_MMSE), by = "OASISID")
msd <- function(x) sprintf("%.1f (%.1f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
npc <- function(x) sprintf("%d (%.0f%%)", sum(x == 1, na.rm = TRUE), 100 * mean(x == 1, na.rm = TRUE))
one <- function(d) c(`n` = as.character(nrow(d)), `Age at the landmark, years, mean (SD)` = msd(d$age_lm), `Female, n (%)` = npc(d$female),
  `Non-White, n (%)` = npc(d$nonwhite), `Education, years, mean (SD)` = msd(d$educ_c + 16), `APOE e4 carrier, n (%)` = npc(d$apoe4),
  `Baseline MMSE, mean (SD)` = msd(d$baseline_MMSE),
  `Baseline GDS, median (IQR)` = sprintf("%.0f (%.0f-%.0f)", median(d$gds_total, na.rm = TRUE), quantile(d$gds_total, .25, na.rm = TRUE), quantile(d$gds_total, .75, na.rm = TRUE)),
  `Scans in the window, median` = sprintf("%.0f", median(d$n_scans)), `Scan span, years, mean (SD)` = msd(d$span),
  `Follow-up after the landmark, years, median` = sprintf("%.1f", median(d$time_lm)))
tab_char <- cbind(Characteristic = names(one(chr)), All = one(chr), `Did not convert` = one(filter(chr, event == 0)), Converted = one(filter(chr, event == 1)))
kable(tab_char, row.names = FALSE, caption = "Characteristics of the landmark sample with a defined conversion outcome, by conversion status.")

# Distribution of baseline GDS in the landmark sample (to check the characteristics table)
x <- dat1$gds_total
cat("Baseline GDS in the landmark sample: n =", sum(!is.na(x)), "| mean", round(mean(x, na.rm = TRUE), 2), "| SD", round(sd(x, na.rm = TRUE), 2),
    "| median", median(x, na.rm = TRUE), "| % zero", round(100 * mean(x == 0, na.rm = TRUE), 1), "| % >= 5", round(100 * mean(x >= 5, na.rm = TRUE), 1), "\n")
print(table(x, useNA = "ifany"))

# 3. Atrophy rates: how large, and how do converters differ? --------

d <- dat1 %>% filter(!is.na(time_lm))
map_dfr(c(PRIMARY_REGIONS, COMPOSITES), function(nm) {
  x <- d[[paste0("loss_", nm)]]; g <- d$ever_converted
  tt <- tryCatch(t.test(x[g == 1], x[g == 0]), error = function(e) NULL)
  tibble(Region = lab(nm), `Mean % loss per year, all` = round(mean(x, na.rm = TRUE), 2),
         `Never converted` = round(mean(x[g == 0], na.rm = TRUE), 2), `Converted (any time)` = round(mean(x[g == 1], na.rm = TRUE), 2),
         `Difference [95% CI]` = if (is.null(tt)) NA_character_ else sprintf("%.2f [%.2f, %.2f]", diff(rev(tt$estimate)), tt$conf.int[1], tt$conf.int[2]))
}) %>% kable(caption = "Annual percent volume loss (positive = atrophy) among people with a defined conversion outcome, by whether they ever converted.")

# 4. Does atrophy rate predict conversion, and does it add to baseline volume? --------
# For each region, four Cox models for time from the landmark to conversion, adjusted for age at the
# landmark, sex, race, education, APOE e4 and scan span: baseline volume alone, atrophy rate alone,
# both together, and the likelihood-ratio tests of whether the rate adds to the volume (and the volume
# to the rate). Hazard ratios are per +1 SD larger baseline volume (below 1 = protective) and per +1
# SD faster atrophy (above 1 = harmful).
fit_cox <- function(f, data) tryCatch(coxph(f, data = data), error = function(e) NULL)
cs <- function(fit, term) { s <- tryCatch(summary(fit)$conf.int, error = function(e) NULL); if (is.null(s) || !term %in% rownames(s)) return(c(NA, NA, NA)); unname(s[term, c(1, 3, 4)]) }
fmt3 <- function(v) if (anyNA(v)) NA_character_ else sprintf("%.2f [%.2f, %.2f]", v[1], v[2], v[3])
lrt_p <- function(f0, f1) tryCatch(anova(f0, f1)[2, ncol(anova(f0, f1))], error = function(e) NA_real_)
region_fit <- function(d, nm, covs = cov_cox) {
  dd <- d %>% mutate(rz = as.numeric(scale(.data[[paste0("loss_", nm)]])), bz = .data[[paste0("z_", nm)]]) %>%
    filter(!is.na(rz), !is.na(bz), !is.na(time_lm), time_lm > 0, !is.na(event)) %>% select(time_lm, event, rz, bz, all_of(covs), gds_total, OASISID)
  rhs <- paste(covs, collapse = " + ")
  S <- "Surv(time_lm, event)"
  fb  <- fit_cox(as.formula(paste(S, "~", rhs, "+ bz")), dd); fr <- fit_cox(as.formula(paste(S, "~", rhs, "+ rz")), dd)
  frb <- fit_cox(as.formula(paste(S, "~", rhs, "+ rz + bz")), dd)
  list(nm = nm, n = nrow(dd), events = sum(dd$event), base = cs(fb, "bz"), rate = cs(fr, "rz"), rate_adj = cs(frb, "rz"), base_adj = cs(frb, "bz"),
       p_rate_adds = lrt_p(fb, frb), p_base_adds = lrt_p(fr, frb))
}
region_results <- function(d, regs, covs = cov_cox) map(regs, function(nm) region_fit(d, nm, covs))
res1 <- region_results(dat1, c(PRIMARY_REGIONS, COMPOSITES), cov_cox); res2 <- region_results(dat2, c(PRIMARY_REGIONS, COMPOSITES), cov_base6)
to_tab <- function(res) {
  t <- map_dfr(res, function(r) tibble(Region = lab(r$nm), n = r$n, Events = r$events, `Baseline volume alone` = fmt3(r$base), `Atrophy rate alone` = fmt3(r$rate),
                                       `Atrophy rate, adjusted for volume` = fmt3(r$rate_adj), `Volume, adjusted for rate` = fmt3(r$base_adj),
                                       p_adds = r$p_rate_adds, p_base = r$p_base_adds, nm = r$nm))
  prim <- t$nm %in% PRIMARY_REGIONS
  t$`Bonferroni p (rate adds)` <- NA_real_; t$`Bonferroni p (rate adds)`[prim] <- p.adjust(t$p_adds[prim], method = "bonferroni")
  t %>% mutate(`p (rate adds to volume)` = ifelse(p_adds < 0.001, "<0.001", sprintf("%.3f", p_adds)), `p (volume adds to rate)` = ifelse(p_base < 0.001, "<0.001", sprintf("%.3f", p_base)),
               `Bonferroni p (rate adds)` = ifelse(is.na(`Bonferroni p (rate adds)`), "", ifelse(`Bonferroni p (rate adds)` < 0.001, "<0.001", sprintf("%.3f", `Bonferroni p (rate adds)`)))) %>%
    select(-p_adds, -p_base, -nm)
}
kable(to_tab(res1), caption = "Primary head-size handling (baseline volumes adjusted by regression on eTIV, atrophy rates from scans divided by the baseline eTIV).")
kable(to_tab(res2), caption = "Alternative handling (volume / eTIV, with each scan divided by its own eTIV).")

fr <- map_dfr(list(Primary = res1, Alternative = res2), function(res) map_dfr(res, function(r) tibble(Region = lab(r$nm), hr = r$rate_adj[1], lo = r$rate_adj[2], hi = r$rate_adj[3])), .id = "Head size")
ggplot(fr, aes(hr, factor(Region, levels = rev(unique(Region))), colour = `Head size`)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.5), size = 0.4) +
  scale_x_log10() + scale_colour_manual(values = c(PAL$neutral, PAL$frontal)) + labs(x = "Hazard ratio per +1 SD faster atrophy, adjusted for baseline volume (95% CI)", y = NULL) + theme_minimal(base_size = 10)

## 4.0 Proportional hazards check --------
# The Cox models assume that a hazard ratio is constant over follow-up. This is checked for each
# region with the scaled Schoenfeld residuals (`cox.zph`, Kaplan-Meier time transform) in the model
# with atrophy rate, baseline volume and the covariates.
zph_one <- function(d, nm, covs = cov_cox) {
  dd <- d %>% mutate(rz = as.numeric(scale(.data[[paste0("loss_", nm)]])), bz = .data[[paste0("z_", nm)]]) %>%
    filter(!is.na(rz), !is.na(bz), !is.na(time_lm), time_lm > 0, !is.na(event))
  # fitted here (not through fit_cox) with x and y stored, so cox.zph() can rebuild the model frame
  f <- tryCatch(coxph(as.formula(paste("Surv(time_lm, event) ~", paste(covs, collapse = " + "), "+ rz + bz")), data = dd, x = TRUE, y = TRUE),
                error = function(e) { message("coxph failed for ", nm, ": ", conditionMessage(e)); NULL })
  if (is.null(f)) return(NULL)
  z <- tryCatch(cox.zph(f, transform = "km"), error = function(e) { message("cox.zph failed for ", nm, ": ", conditionMessage(e)); NULL })
  if (is.null(z)) return(NULL)
  tb <- z$table
  list(tab = tibble(Region = lab(nm), `p, atrophy rate` = tb["rz", "p"], `p, baseline volume` = tb["bz", "p"], `p, global test` = tb["GLOBAL", "p"]), z = z, nm = nm)
}
ph_all <- compact(map(c(PRIMARY_REGIONS, COMPOSITES), function(nm) zph_one(dat1, nm)))
ph_tab <- map_dfr(ph_all, "tab")
stopifnot("cox.zph returned no results; see the messages above" = nrow(ph_tab) > 0)
ph_tab %>% mutate(across(where(is.numeric), ~ ifelse(.x < 0.001, "<0.001", sprintf("%.3f", .x)))) %>%
  kable(caption = "Proportional hazards check (scaled Schoenfeld residuals): p values for the atrophy-rate term, the baseline-volume term, and the whole model. p < .05 suggests that a hazard ratio changes over follow-up.")
cat("\nTerms with p < .05:", sum(ph_tab$`p, atrophy rate` < 0.05) + sum(ph_tab$`p, baseline volume` < 0.05), "of", 2 * nrow(ph_tab), "(atrophy-rate and baseline-volume terms combined);",
    "models with a significant global test:", sum(ph_tab$`p, global test` < 0.05), "of", nrow(ph_tab), "\n")

# how the atrophy-rate hazard ratio drifts over follow-up for the rostral ACC + medial OFC pair and the hippocampus
for (nm in intersect(c("mpfc", "hippocampus"), vapply(ph_all, function(x) x$nm, ""))) {
  z <- ph_all[[which(vapply(ph_all, function(x) x$nm, "") == nm)]]$z
  plot(z, var = which(rownames(z$table) == "rz"), main = paste0(lab(nm), ": atrophy-rate term over follow-up"), xlab = "Time since the landmark (years)", ylab = "Beta(t) for atrophy rate")
  abline(h = 0, lty = 2, col = "grey50")
}

# Lead–lag helper functions (used from Section 4.3 onward, so they are defined here)
cl_stat <- function(dd, x, y, covs = cov_cox) {
  f1 <- lm(reformulate(c(paste0("z_", x), paste0("z_", y), covs), response = "ly"), data = dd)
  f2 <- lm(reformulate(c(paste0("z_", y), paste0("z_", x), covs), response = "lx"), data = dd)
  b1 <- unname(coef(f1)[paste0("z_", x)]); b2 <- unname(coef(f2)[paste0("z_", y)]); c(b1, b2, b1 - b2)
}
cross_lag <- function(d, x, y, label, B = BOOT_B, covs = cov_cox) {
  need <- c(paste0("z_", c(x, y)), paste0("loss_", c(x, y)), covs); dd <- d[complete.cases(d[, need]), ]
  if (nrow(dd) < 60) return(NULL)
  dd$lx <- as.numeric(scale(dd[[paste0("loss_", x)]])); dd$ly <- as.numeric(scale(dd[[paste0("loss_", y)]]))
  est <- cl_stat(dd, x, y, covs)
  ci <- if (B > 0) { bt_ <- replicate(B, tryCatch(cl_stat(dd[sample.int(nrow(dd), replace = TRUE), ], x, y, covs), error = function(e) rep(NA_real_, 3))); apply(bt_, 1, quantile, probs = c(0.025, 0.975), na.rm = TRUE) } else matrix(NA_real_, 2, 3)
  tibble(Stratum = label, X = lab(x), Y = lab(y), n = nrow(dd), `X -> loss in Y [95% CI]` = sprintf("%.2f [%.2f, %.2f]", est[1], ci[1, 1], ci[2, 1]),
         `Y -> loss in X [95% CI]` = sprintf("%.2f [%.2f, %.2f]", est[2], ci[1, 2], ci[2, 2]), Difference = sprintf("%.2f [%.2f, %.2f]", est[3], ci[1, 3], ci[2, 3]))
}

## 4.1 Is the regional effect specific, or does it reflect global atrophy? --------
# Widespread cortical atrophy predicts conversion, so a regional rate could be a marker of general
# atrophy. Each regional rate is therefore re-tested after adjusting for (a) the global cortical gray-
# matter atrophy rate and its baseline volume; (b) the whole-brain, cortical and lateral-ventricle
# rates and baseline volumes together; and (c) for cortical regions, the atrophy rate of the *rest of
# the cortex* (total cortex minus the region), which avoids adjusting a region for part of itself.
# runs only if: HAVE_GLOBALS
if (HAVE_GLOBALS) {
  glob_fit <- function(d, nm, covs = cov_cox) {
    sz <- function(v) as.numeric(scale(v))
    rest_col <- paste0("loss_rest_", nm)
    dd <- d %>% mutate(rz = sz(.data[[paste0("loss_", nm)]]), bz = .data[[paste0("z_", nm)]], gcx = sz(loss_g_cx), gwb = sz(loss_g_wb), gven = sz(loss_g_vent),
                       bcx = z_g_cx, bwb = z_g_wb, bven = z_g_vent, restz = if (rest_col %in% names(d)) sz(.data[[rest_col]]) else NA_real_) %>%
      filter(!is.na(rz), !is.na(bz), !is.na(gcx), !is.na(gwb), !is.na(gven), !is.na(time_lm), time_lm > 0)
    rhs <- paste(covs, collapse = " + "); S <- "Surv(time_lm, event)"
    f_rb <- fit_cox(as.formula(paste(S, "~", rhs, "+ rz + bz")), dd)
    gA <- fit_cox(as.formula(paste(S, "~", rhs, "+ bz + gcx + bcx")), dd);                gA_r <- fit_cox(as.formula(paste(S, "~", rhs, "+ bz + gcx + bcx + rz")), dd)
    gB <- fit_cox(as.formula(paste(S, "~", rhs, "+ bz + gcx + gwb + gven + bcx + bwb + bven")), dd); gB_r <- fit_cox(as.formula(paste(S, "~", rhs, "+ bz + gcx + gwb + gven + bcx + bwb + bven + rz")), dd)
    has_rest <- !all(is.na(dd$restz)); dd2 <- if (has_rest) filter(dd, !is.na(restz)) else dd
    gC <- if (has_rest) fit_cox(as.formula(paste(S, "~", rhs, "+ bz + restz")), dd2) else NULL; gC_r <- if (has_rest) fit_cox(as.formula(paste(S, "~", rhs, "+ bz + restz + rz")), dd2) else NULL
    pf <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
    tibble(Region = lab(nm), n = nrow(dd), Events = sum(dd$event), `Rate, adjusted for volume` = fmt3(cs(f_rb, "rz")),
           `+ global cortical rate` = fmt3(cs(gA_r, "rz")), `p (adds beyond cortical)` = pf(lrt_p(gA, gA_r)),
           `+ whole-brain, cortical, ventricular rates` = fmt3(cs(gB_r, "rz")), `p (adds beyond all global)` = pf(lrt_p(gB, gB_r)),
           `+ rest-of-cortex rate` = if (has_rest) fmt3(cs(gC_r, "rz")) else "", `p (adds beyond rest of cortex)` = if (has_rest) pf(lrt_p(gC, gC_r)) else "",
           `r with global cortical rate` = round(cor(dd$rz, dd$gcx, use = "complete.obs"), 2))
  }
  map_dfr(c(PRIMARY_REGIONS, COMPOSITES), function(nm) glob_fit(dat1, nm)) %>%
    kable(caption = "Regional atrophy rate (HR per +1 SD faster atrophy) before and after adjustment for global atrophy.")
}

## 4.2 Does the effect differ by APOE e4 status? --------

apoe_fit <- function(d, nm, covs = cov_cox) {
  dd <- d %>% mutate(rz = as.numeric(scale(.data[[paste0("loss_", nm)]])), bz = .data[[paste0("z_", nm)]]) %>%
    filter(!is.na(rz), !is.na(bz), !is.na(time_lm), time_lm > 0, !is.na(apoe4))
  covs2 <- setdiff(covs, "apoe4"); rhs <- paste(covs, collapse = " + "); rhs2 <- paste(covs2, collapse = " + "); S <- "Surv(time_lm, event)"
  fm <- fit_cox(as.formula(paste(S, "~", rhs, "+ rz + bz")), dd); fi <- fit_cox(as.formula(paste(S, "~", rhs, "+ rz * apoe4 + bz")), dd)
  car <- dd[dd$apoe4 == 1, ]; non <- dd[dd$apoe4 == 0, ]
  fc <- fit_cox(as.formula(paste(S, "~", rhs2, "+ rz + bz")), car); fn <- fit_cox(as.formula(paste(S, "~", rhs2, "+ rz + bz")), non)
  p <- lrt_p(fm, fi)
  tibble(Region = lab(nm), `Carriers: n / events` = paste(nrow(car), sum(car$event), sep = " / "), `HR in carriers` = fmt3(cs(fc, "rz")),
         `Non-carriers: n / events` = paste(nrow(non), sum(non$event), sep = " / "), `HR in non-carriers` = fmt3(cs(fn, "rz")),
         `p (atrophy x APOE e4)` = ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))))
}
map_dfr(c(PRIMARY_REGIONS, COMPOSITES), function(nm) apoe_fit(dat1, nm)) %>%
  kable(caption = "Atrophy rate (HR per +1 SD faster atrophy, adjusted for baseline volume) in APOE e4 carriers and non-carriers, with a likelihood-ratio test of the interaction.")

## 4.3 Sensitivity: additionally adjusting for cardiometabolic risk factors --------
# Hypertension, high cholesterol, diabetes, smoking and BMI can affect both brain atrophy and
# conversion. In the people with all five measured, the main models are refitted with and without
# these covariates, so the two columns use the same sample.
cm_covs <- c("ht", "hc", "dm", "smk", "BMI_c")
dcm <- dat1[complete.cases(dat1[, cm_covs]), ]
cat("People with a complete cardiometabolic profile:", nrow(dcm), "of", nrow(dat1), "(", sum(dcm$event == 1, na.rm = TRUE), "conversions among those with an outcome )\n")
cm_one <- function(nm) {
  a <- region_fit(dcm, nm, cov_cox); b <- region_fit(dcm, nm, c(cov_cox, cm_covs))
  tibble(Region = lab(nm), n = a$n, Events = a$events, `Rate, usual covariates` = fmt3(a$rate_adj), `Rate, plus cardiometabolic covariates` = fmt3(b$rate_adj),
         `Change in log HR (%)` = round(100 * (log(b$rate_adj[1]) - log(a$rate_adj[1])) / log(a$rate_adj[1])),
         `Volume, usual covariates` = fmt3(a$base_adj), `Volume, plus cardiometabolic` = fmt3(b$base_adj))
}
map_dfr(c(PRIMARY_REGIONS, COMPOSITES), cm_one) %>%
  kable(caption = "Atrophy rate and baseline volume (each adjusted for the other) with and without hypertension, high cholesterol, diabetes, smoking and BMI, in the same participants.")
bind_rows(cross_lag(dcm, "mtl", "mpfc", "Usual covariates", covs = cov_cox), cross_lag(dcm, "mtl", "mpfc", "Plus cardiometabolic covariates", covs = c(cov_cox, cm_covs))) %>%
  kable(caption = "Lead–lag between the medial temporal and rostral ACC + medial OFC pair, with and without the cardiometabolic covariates (same participants).")

# 5. Head-size adjustment: ratio versus regression --------
# The issue. Dividing a volume by eTIV (the "proportion" or ratio method) assumes that regional
# volumes scale in direct proportion to head size. In two large cohorts, Voevodskaya et al.

# What this means here.

# * Atrophy rates need almost no head-size adjustment. A rate is a percent change within one person,
#   and head size does not change. When every scan of a person is divided by the same (baseline) eTIV,
#   head size cancels exactly and
#   the rate is the percent change in the raw volume. Dividing each scan by its *own* eTIV instead
# adds scan-to-scan noise in the eTIV estimate to the rate, which is why that version is only a
# sensitivity analysis.
# * Baseline volumes do need it. The primary analysis therefore uses the regression (residual) method
#   for baseline volumes; the ratio method and raw volume with eTIV as a covariate are compared below.

raw0 <- AD1$base_raw
expo <- map_dfr(REF_REGIONS, function(nm) {
  f <- lm(log(raw0[[paste0("raw_", nm)]]) ~ log(raw0$etiv0)); ci <- confint(f)[2, ]
  tibble(Region = lab(nm), `Scaling exponent on eTIV [95% CI]` = sprintf("%.2f [%.2f, %.2f]", coef(f)[2], ci[1], ci[2]))
})
cors <- map_dfr(names(AD), function(lbl) {
  bz <- AD[[lbl]]$base_z
  tibble(Method = lbl, !!!setNames(map(REF_REGIONS, function(nm) round(cor(bz[[paste0("z_", nm)]], bz$etiv_z, use = "complete.obs"), 2)), lab(REF_REGIONS)))
})
kable(expo, caption = "How baseline regional volume scales with eTIV (slope of log volume on log eTIV; 1 = direct proportionality).")
kable(cors, caption = "Correlation of each baseline volume measure with eTIV under each method.")

hs <- map_dfr(names(AD), function(lbl) {
  d <- AD[[lbl]]$med_dat; covs <- if (grepl("covariate", lbl)) c(cov_base6, "etiv_z") else cov_base6
  map_dfr(c(PRIMARY_REGIONS, COMPOSITES), function(nm) { r <- region_fit(d, nm, covs)
    tibble(Method = lbl, Region = lab(nm), `Baseline volume alone` = fmt3(r$base), `Volume, adjusted for rate` = fmt3(r$base_adj), `Rate, adjusted for volume` = fmt3(r$rate_adj),
           `p (rate adds)` = ifelse(r$p_rate_adds < 0.001, "<0.001", sprintf("%.3f", r$p_rate_adds))) })
})
kable(hs, caption = "The conversion models under four head-size handlings.")
hs_cl <- map_dfr(names(AD), function(lbl) { covs <- if (grepl("covariate", lbl)) c(cov_base6, "etiv_z") else cov_base6
  cross_lag(AD[[lbl]]$med_dat, "mtl", "mpfc", lbl, covs = covs) })
kable(hs_cl %>% rename(`Head-size handling` = Stratum), caption = "Lead–lag between the medial temporal and rostral ACC + medial OFC pair under the four handlings.")

# Recommendation. Report the regression (residual) volumes and the unadjusted percent-change atrophy
# rates as the primary analysis, and show the ratio method and the "own eTIV" version as sensitivity
# analyses. If a conclusion changes with the method, say so; the table above shows which ones do.

# 7. Does medial temporal atrophy lead rostral ACC and medial OFC atrophy, or the reverse? --------
# For regions X and Y, two regressions use the same people: baseline X → later loss in Y (adjusted for
# baseline Y), and baseline Y → later loss in X (adjusted for baseline X). Loss rates and volumes are
# standardized.
pairs_all <- bind_rows(tibble(x = "mtl", y = "mpfc"), tibble(x = "mtl", y = "pfc"), expand_grid(x = c("hippocampus", "entorhinal", "amygdala"), y = c("racc", "mofc")))
cl_all <- bind_rows(pmap_dfr(pairs_all, function(x, y) cross_lag(dat1, x, y, "Primary (regression volumes)")),
                    pmap_dfr(pairs_all, function(x, y) cross_lag(dat2, x, y, "Ratio, each scan's own eTIV", covs = cov_base6)))
kable(cl_all %>% rename(`Head-size handling` = Stratum), caption = "Cross-lagged comparisons for all pairs, under both head-size handlings.")

st <- list(`All` = dat1, `APOE e4 carriers` = filter(dat1, apoe4 == 1), `APOE e4 non-carriers` = filter(dat1, apoe4 == 0),
           `Later converted` = filter(dat1, ever_converted == 1), `Never converted` = filter(dat1, ever_converted == 0))
map_dfr(names(st), function(s) cross_lag(st[[s]], "mtl", "mpfc", s)) %>%
  kable(caption = "Medial temporal sum (X) and rostral ACC + medial OFC pair (Y), by stratum (primary head-size handling).")

# 8. Do depressive symptoms add information beyond atrophy rate? --------

dep_fit <- function(d, nm) {
  dd <- d %>% mutate(rz = as.numeric(scale(.data[[paste0("loss_", nm)]])), bz = .data[[paste0("z_", nm)]]) %>%
    filter(!is.na(rz), !is.na(bz), !is.na(time_lm), time_lm > 0, !is.na(gds_total))
  rhs <- paste(cov_cox, collapse = " + "); S <- "Surv(time_lm, event)"
  f_g  <- fit_cox(as.formula(paste(S, "~", rhs, "+ gds_total")), dd); f_rb <- fit_cox(as.formula(paste(S, "~", rhs, "+ rz + bz")), dd)
  f_all <- fit_cox(as.formula(paste(S, "~", rhs, "+ rz + bz + gds_total")), dd); f_int <- fit_cox(as.formula(paste(S, "~", rhs, "+ rz * gds_total + bz")), dd)
  tibble(Region = lab(nm), n = nrow(dd), Events = sum(dd$event), `GDS alone (per point)` = fmt3(cs(f_g, "gds_total")),
         `GDS, adjusted for rate and volume` = fmt3(cs(f_all, "gds_total")), `Rate, adjusted for volume and GDS` = fmt3(cs(f_all, "rz")),
         `p (GDS adds to rate + volume)` = { p <- lrt_p(f_rb, f_all); ifelse(is.na(p), NA, ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))) },
         `p (rate x GDS interaction)` = { p <- lrt_p(f_all, f_int); ifelse(is.na(p), NA, ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))) })
}
map_dfr(c(PRIMARY_REGIONS, COMPOSITES), function(nm) dep_fit(dat1, nm)) %>%
  kable(caption = "Baseline GDS (continuous) beside regional atrophy rate and baseline volume, per region (Cox, time from the landmark).")

boot_c <- function(forms, d, B = CV_B) {
  K <- length(forms); cidx <- function(lp, dd) unname(concordance(Surv(time_lm, event) ~ lp, data = data.frame(time_lm = dd$time_lm, event = dd$event, lp = lp), reverse = TRUE)$concordance)
  fits <- lapply(forms, fit_cox, data = d); app <- sapply(fits, function(f) cidx(predict(f, type = "lp"), d))
  bt_ <- replicate(B, tryCatch({ dd <- d[sample.int(nrow(d), replace = TRUE), ]; fb <- lapply(forms, fit_cox, data = dd)
    c(sapply(fb, function(f) cidx(predict(f, type = "lp"), dd)), sapply(fb, function(f) cidx(predict(f, newdata = d, type = "lp"), d))) }, error = function(e) rep(NA_real_, 2 * K)))
  opt <- rowMeans(bt_[1:K, , drop = FALSE] - bt_[(K + 1):(2 * K), , drop = FALSE], na.rm = TRUE)
  dlt <- sapply(2:K, function(j) { x <- bt_[j, ] - bt_[1, ]; c(app[j] - app[1], quantile(x, c(.025, .975), na.rm = TRUE)) })
  tibble(Model = names(forms), `Apparent C` = round(app, 3), `Optimism-corrected C` = round(app - opt, 3),
         `Change vs covariates only, apparent [95% CI]` = c("", sprintf("%.3f [%.3f, %.3f]", dlt[1, ], dlt[2, ], dlt[3, ])))
}
cidx_for <- function(nm) {
  dd <- dat1 %>% mutate(rz = as.numeric(scale(.data[[paste0("loss_", nm)]])), bz = .data[[paste0("z_", nm)]]) %>%
    filter(!is.na(rz), !is.na(bz), !is.na(time_lm), time_lm > 0, !is.na(gds_total))
  rhs <- paste(cov_cox, collapse = " + "); S <- "Surv(time_lm, event)"
  forms <- list(`Covariates only` = as.formula(paste(S, "~", rhs)), `+ baseline volume` = as.formula(paste(S, "~", rhs, "+ bz")),
                `+ atrophy rate` = as.formula(paste(S, "~", rhs, "+ rz")), `+ volume and rate` = as.formula(paste(S, "~", rhs, "+ bz + rz")),
                `+ volume, rate and GDS` = as.formula(paste(S, "~", rhs, "+ bz + rz + gds_total")))
  boot_c(forms, dd) %>% mutate(Region = lab(nm), .before = 1)
}
bind_rows(cidx_for("hippocampus"), cidx_for("mpfc")) %>%
  kable(caption = "Discrimination (Harrell C) with a bootstrap optimism correction, for the hippocampus and the rostral ACC + medial OFC pair.")

# 11. Robustness and extensions for a standalone paper --------
# These analyses answer the questions a reviewer is most likely to ask. They are all exploratory and
# unadjusted for multiplicity; look for whether the main hazard ratios (Section 4) and the lead–lag
# result (Section 7) survive, not for new significant findings.
have_pkg <- function(p) requireNamespace(p, quietly = TRUE)
for (p in c("lme4", "dcurves")) if (!have_pkg(p)) tryCatch(install.packages(p, dependencies = TRUE), error = function(e) message("Could not install ", p, ": ", conditionMessage(e)))
HAVE_LME4 <- have_pkg("lme4"); HAVE_DCURVES <- have_pkg("dcurves")
pf <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
ALL_REG <- c(PRIMARY_REGIONS, COMPOSITES)
# baseline cognition: baseline MMSE and the global composite at the visit nearest the baseline assessment
comp0 <- cog %>% inner_join(base_days, by = "OASISID") %>% filter(day >= base_day - 90, day <= base_day + 365, !is.na(comp_global)) %>%
  group_by(OASISID) %>% slice_min(abs(day - base_day), n = 1, with_ties = FALSE) %>% ungroup() %>% select(OASISID, comp0 = comp_global)
dat1x <- dat1 %>% left_join(comp0, by = "OASISID") %>% left_join(base_cc %>% select(OASISID, baseline_MMSE), by = "OASISID") %>%
  mutate(comp0z = as.numeric(scale(comp0)), mmse0z = as.numeric(scale(baseline_MMSE)))
# same participants, with and without extra covariates
sens_cov_table <- function(d, extra, regs = ALL_REG, covs = cov_cox) {
  extra <- extra[vapply(extra, function(v) dplyr::n_distinct(d[[v]], na.rm = TRUE) > 1, logical(1))]
  if (length(extra) == 0) return(tibble(Note = "None of the added covariates varies in this sample."))
  dcc <- d[complete.cases(d[, extra, drop = FALSE]), ]
  map_dfr(regs, function(nm) {
    a <- region_fit(dcc, nm, covs); b <- region_fit(dcc, nm, c(covs, extra))
    tibble(Region = lab(nm), n = a$n, Events = a$events, `Rate, usual covariates` = fmt3(a$rate_adj), `Rate, plus added covariates` = fmt3(b$rate_adj),
           `Change in log HR (%)` = round(100 * (log(b$rate_adj[1]) - log(a$rate_adj[1])) / log(a$rate_adj[1])),
           `p (rate adds), usual` = pf(a$p_rate_adds), `p (rate adds), plus` = pf(b$p_rate_adds))
  })
}

## 11.2 Scanner and field-strength changes --------
# A change of scanner between two scans can look like atrophy. Scanner model and field strength come
# from `OASIS3_MR_json.csv`.
mrj <- tryCatch(rd("OASIS3_MR_json.csv"), error = function(e) NULL)
scanner_ok <- FALSE
if (is.null(mrj)) {
  cat("OASIS3_MR_json.csv could not be read; the scanner analyses are skipped.\n")
} else {
  sess_col  <- names(mrj)[vapply(mrj, function(x) any(grepl("OAS3\\d{4}_MR_d\\d+", as.character(x))), logical(1))][1]
  fs_col    <- names(mrj)[str_detect(names(mrj), regex("field.?strength|tesla|magnetic", ignore_case = TRUE))][1]
  model_col <- names(mrj)[str_detect(names(mrj), regex("model|scanner|device|manufactur", ignore_case = TRUE))]
  cat("Session column:", sess_col, "| field-strength column:", fs_col, "| model columns:", paste(model_col, collapse = ", "), "\n")
  if (!is.na(sess_col)) {
    mj <- mrj %>% mutate(ms = str_extract(as.character(.data[[sess_col]]), "OAS3\\d{4}_MR_d\\d+"), OASISID = str_extract(ms, "OAS3\\d{4}"),
                         mri_day = as.numeric(str_extract(ms, "(?<=_d)\\d+")),
                         scanner_id = if (length(model_col)) apply(across(all_of(model_col)), 1, function(r) paste(r, collapse = "|")) else NA_character_,
                         field_t = if (!is.na(fs_col)) suppressWarnings(as.numeric(.data[[fs_col]])) else
                                   case_when(str_detect(scanner_id, regex("Vision|Sonata|Avanto", ignore_case = TRUE)) ~ 1.5,
                                             str_detect(scanner_id, regex("Trio|mMR|Biograph|Prisma|Vida", ignore_case = TRUE)) ~ 3, TRUE ~ NA_real_)) %>%
      filter(!is.na(OASISID), !is.na(mri_day)) %>% distinct(OASISID, mri_day, .keep_all = TRUE) %>% select(OASISID, mri_day, scanner_id, field_t)
    win <- scans_valid %>% filter(OASISID %in% dat1$OASISID) %>% select(OASISID, mri_day) %>%
      inner_join(dat1 %>% select(OASISID, mri_day0 = mri_day, span), by = "OASISID") %>%
      mutate(t = (mri_day - mri_day0) / 365.25) %>% filter(t >= 0, t <= span + 1e-6) %>% left_join(mj, by = c("OASISID", "mri_day"))
    sc_flags <- win %>% arrange(OASISID, t) %>% group_by(OASISID) %>%
      summarise(n_known = sum(!is.na(scanner_id)), scanner_n = dplyr::n_distinct(scanner_id, na.rm = TRUE), fs_n = dplyr::n_distinct(field_t, na.rm = TRUE), fs_base = first(field_t), .groups = "drop") %>%
      mutate(scanner_change = ifelse(n_known >= 2, as.numeric(scanner_n > 1), NA_real_), fs_change = ifelse(n_known >= 2, as.numeric(fs_n > 1), NA_real_), fs15 = as.numeric(fs_base < 2))
    scanner_ok <- sum(!is.na(sc_flags$scanner_change)) > 50
  }
  if (!scanner_ok) cat("No usable scanner information was found; the scanner analyses are skipped.\n")
}

# runs only if: scanner_ok
if (scanner_ok) {
  dat1s <- dat1x %>% left_join(sc_flags, by = "OASISID")
  tibble(Measure = c("Participants with scanner information on >= 2 scans", "... whose scans came from more than one scanner model", "... whose scans spanned more than one field strength", "Scanned at 1.5T at baseline"),
         n = c(sum(!is.na(dat1s$scanner_change)), sum(dat1s$scanner_change == 1, na.rm = TRUE), sum(dat1s$fs_change == 1, na.rm = TRUE), sum(dat1s$fs15 == 1, na.rm = TRUE))) %>%
    kable(caption = "How often the scanner changed between scans within the atrophy window.")
  sens_cov_table(dat1s, c("scanner_change", "fs15")) %>%
    kable(caption = "Atrophy rate with and without a scanner-change indicator and baseline field strength (same participants).")
  same <- filter(dat1s, scanner_change == 0)
  kable(to_tab(region_results(same, ALL_REG, cov_cox)), caption = paste0("Restricted to participants whose scans in the window all came from one scanner model (n = ", nrow(same), "). Bonferroni p is within the two primary regions."))
}

## 11.3 Reverse causation: dropping the first years of follow-up --------
# Atrophy measured before the landmark might already reflect disease that is about to cause symptoms.
# If so, the association should be strongest for conversions soon after the landmark and weaker once
# the first year or two are excluded.
lag_one <- function(L0) {
  dd <- dat1 %>% filter(!is.na(time_lm), time_lm > L0) %>% mutate(time_lm = time_lm - L0)
  map_dfr(ALL_REG, function(nm) { r <- region_fit(dd, nm, cov_cox)
    tibble(Analysis = if (L0 == 0) "All follow-up" else sprintf("Excluding the first %g year(s)", L0), Region = lab(nm), n = r$n, Events = r$events, `Rate, adjusted for volume` = fmt3(r$rate_adj), p = pf(r$p_rate_adds)) })
}
bind_rows(lag_one(0), map_dfr(LAG_YEARS, lag_one)) %>%
  kable(caption = "Atrophy rate and conversion after dropping the first years after the landmark (participants who converted or were censored earlier are removed and the clock restarts).")

## 11.4 Other outcomes: sustained conversion and clinician diagnosis --------
# A CDR of 0.5 can fluctuate. Sustained conversion (every later CDR also >= 0.5) is the stricter
# outcome.
cd <- cdr %>% filter(!is.na(CDRTOT)) %>% inner_join(dat1 %>% select(OASISID, mri_day, span), by = "OASISID") %>%
  mutate(t = (day - mri_day) / 365.25) %>% filter(t > span) %>% arrange(OASISID, t)
conv_status <- cd %>% group_by(OASISID) %>%
  summarise(status = { ix <- which(CDRTOT >= CONVERSION_CUTOFF)[1]
                       if (is.na(ix)) "none" else if (ix == n()) "unconfirmed" else if (all(CDRTOT[(ix + 1):n()] >= CONVERSION_CUTOFF)) "sustained" else "not sustained" }, .groups = "drop")
print(table(conv_status$status))
alt_sets <- list(`CDR >= 0.5 (primary)` = dat1,
                 `Sustained conversion` = dat1 %>% left_join(conv_status, by = "OASISID") %>% mutate(event = as.integer(status %in% "sustained")),
                 `Sustained or unconfirmed` = dat1 %>% left_join(conv_status, by = "OASISID") %>% mutate(event = as.integer(status %in% c("sustained", "unconfirmed"))))
df_dx <- tryCatch(rd("OASIS3_UDSd1_diagnoses.csv"), error = function(e) NULL)
if (!is.null(df_dx)) {
  names(df_dx) <- toupper(names(df_dx))
  dxv <- tibble(OASISID = as.character(df_dx$OASISID), day = as.numeric(df_dx$DAYS_TO_VISIT),
                impaired = if ("NORMCOG" %in% names(df_dx)) df_dx$NORMCOG == 0 else NA, dementia = if ("DEMENTED" %in% names(df_dx)) df_dx$DEMENTED == 1 else NA)
  dx_set <- function(flag) {
    a <- dxv %>% mutate(f = .data[[flag]] %in% TRUE) %>% inner_join(dat1 %>% select(OASISID, mri_day, span), by = "OASISID") %>% mutate(t = (day - mri_day) / 365.25)
    if (all(is.na(dxv[[flag]]))) return(NULL)
    prior <- a %>% filter(t <= span, f) %>% distinct(OASISID)
    out <- a %>% filter(t > span, !OASISID %in% prior$OASISID) %>% group_by(OASISID) %>% arrange(t, .by_group = TRUE) %>%
      summarise(ev = any(f), tt = if (any(f)) min(t[f]) else max(t), span = first(span), .groups = "drop") %>% transmute(OASISID, time_lm = tt - span, event = as.integer(ev))
    dat1 %>% select(-time_lm, -event) %>% inner_join(out, by = "OASISID")
  }
  alt_sets[["Clinician: not cognitively normal"]] <- dx_set("impaired"); alt_sets[["Clinician: dementia diagnosis"]] <- dx_set("dementia")
} else cat("OASIS3_UDSd1_diagnoses.csv could not be read; the clinician-diagnosis outcomes are skipped.\n")
alt_sets <- alt_sets[!vapply(alt_sets, is.null, logical(1))]
alt_tab <- map_dfr(names(alt_sets), function(o) map_dfr(ALL_REG, function(nm) { r <- region_fit(alt_sets[[o]], nm, cov_cox)
  tibble(Outcome = o, Region = lab(nm), n = r$n, Events = r$events, HR = fmt3(r$rate_adj), p = pf(r$p_rate_adds)) }))
alt_tab %>% kable(caption = "Atrophy rate (HR per +1 SD faster atrophy, adjusted for baseline volume) for five outcome definitions.")

## 11.7 Negative-control region --------
# If baseline medial temporal volume predicts later loss in occipital cortex as strongly as in rostral
# ACC and medial OFC, the "medial temporal leads rostral ACC + medial OFC" reading is not specific.
# Occipital cortex (lateral occipital, cuneus, pericalcarine, lingual) is used as the negative-control
# outcome; its atrophy rate is also used as a negative-control predictor of conversion.
nc_pairs <- tibble(x = c("mtl", "mtl", "hippocampus", "amygdala", "entorhinal"), y = c("mpfc", "occ", "occ", "occ", "occ"))
nc_tab <- pmap_dfr(nc_pairs, function(x, y) cross_lag(dat1, x, y, "Primary"))
kable(nc_tab %>% select(-Stratum), caption = "Baseline medial temporal volume and later loss in the rostral ACC + medial OFC pair (first row) versus the negative-control occipital cortex.")
nc_cox <- map_dfr(c("hippocampus", "mpfc", "occ"), function(nm) { r <- region_fit(dat1, nm, cov_cox)
  tibble(Region = lab(nm), n = r$n, Events = r$events, `Rate, adjusted for volume` = fmt3(r$rate_adj), p = pf(r$p_rate_adds)) })
kable(nc_cox, caption = "Atrophy rate and conversion for the hippocampus, the rostral ACC + medial OFC pair and the occipital negative control.")

# 11C. Specificity, measurement, and an externally defined region set --------

# Status. These analyses address the main limitation of this paper: the rostral ACC and medial OFC
# were chosen from an external study but after the earlier analyses of the same participants had shown
# that they predicted conversion, so their estimates are not an independent test.
# Section 11C.1 therefore repeats the analysis with region sets defined only from the ENIGMA cortical
# analysis of adult depression (Schmaal et al., 2017), without using any OASIS-3 result: set A is the
# five regions with significant thinning in both hemispheres
# (medial OFC, rostral ACC, insula, posterior cingulate, fusiform) and set B adds the three with
# unilateral effects (caudal ACC, inferior temporal, middle temporal). Note that the fusiform and
# temporal parcels are also AD-relevant, so these sets are not purely "depression" regions.
# 11C.2 to 11C.5 check how reliable the rates are, how much of each is shared with global cortical
# atrophy, whether the regions stand out from random sets of cortical parcels, and whether a longer
# atrophy window changes the result. All are exploratory and uncorrected, and every analysis that is
# run is reported.

REG$enigma_bilat <- fname(c("medialorbitofrontal", "rostralanteriorcingulate", "insula", "posteriorcingulate", "fusiform"))
REG$enigma_all   <- fname(c("medialorbitofrontal", "rostralanteriorcingulate", "caudalanteriorcingulate", "insula", "posteriorcingulate", "fusiform", "inferiortemporal", "middletemporal"))
lab2 <- function(x) ifelse(x == "enigma_bilat", "ENIGMA set A (5 parcels: medial OFC, rostral ACC, insula, posterior cingulate, fusiform)",
                    ifelse(x == "enigma_all", "ENIGMA set B (8 parcels: set A + caudal ACC, inferior and middle temporal)", lab(x)))
AD_ext <- make_atrophy_data(regs = REG[c("mpfc", "enigma_bilat", "enigma_all", "mtl", "racc", "mofc", "pfc", "dlpfc", "occ")], norm = PRIMARY_NORM, vol = PRIMARY_VOL)$med_dat

## 11C.1 Region sets defined only from the depression study --------

ext_tab <- map_dfr(c("mpfc", "enigma_bilat", "enigma_all", "mtl"), function(nm) { r <- region_fit(AD_ext, nm, cov_cox)
  tibble(`Region set` = lab2(nm), n = r$n, Events = r$events, `Rate, adjusted for volume` = fmt3(r$rate_adj), `Volume, adjusted for rate` = fmt3(r$base_adj), `p (rate adds)` = pf(r$p_rate_adds)) })
kable(ext_tab, caption = "Atrophy rate (HR per +1 SD faster atrophy, adjusted for baseline volume and the usual covariates) for the primary pair and for region sets defined only from the ENIGMA depression analysis (composites are the sum of the parcels' volumes).")
inc_beyond <- function(d, a, b) {
  dd <- d %>% mutate(ra = as.numeric(scale(.data[[paste0("loss_", a)]])), rb = as.numeric(scale(.data[[paste0("loss_", b)]])), ba = .data[[paste0("z_", a)]], bb = .data[[paste0("z_", b)]]) %>%
    filter(!is.na(ra), !is.na(rb), !is.na(ba), !is.na(bb), !is.na(time_lm), time_lm > 0, !is.na(event))
  S <- "Surv(time_lm, event) ~"; rhs <- paste(cov_cox, collapse = " + ")
  f0 <- fit_cox(as.formula(paste(S, rhs, "+ rb + ba + bb")), dd); f1 <- fit_cox(as.formula(paste(S, rhs, "+ ra + rb + ba + bb")), dd)
  tibble(`Rate of` = lab2(a), `Adjusted for the rate and volume of` = lab2(b), n = nrow(dd), `Rate HR [95% CI]` = fmt3(cs(f1, "ra")), p = pf(lrt_p(f0, f1)))
}
kable(bind_rows(inc_beyond(AD_ext, "mpfc", "mtl"), inc_beyond(AD_ext, "mtl", "mpfc"), inc_beyond(AD_ext, "enigma_bilat", "mtl"), inc_beyond(AD_ext, "enigma_all", "mtl")),
      caption = "Does each rate carry information beyond the other? Likelihood-ratio test that adds the rate to a model already containing the other region's rate and both baseline volumes.")

## 11C.2 How reliable are two-scan atrophy rates? --------
# A linear mixed model of percent change on time, with a random slope per person, separates between-
# person variation in true slope from scan-to-scan noise. The approximate reliability of a two-scan
# rate is the share of its variance that is true variation, using each person's actual scan span.
# runs only if: requireNamespace("lme4", quietly = TRUE)
if (requireNamespace("lme4", quietly = TRUE)) {
  scan_long2 <- function(nm) {
    scans_valid %>% filter(OASISID %in% dat1$OASISID) %>% inner_join(dat1 %>% select(OASISID, mri_day0 = mri_day, span), by = "OASISID") %>%
      mutate(t = (mri_day - mri_day0) / 365.25, v = rowSums(across(all_of(REG[[nm]])))) %>% filter(t >= 0, t <= span + 1e-6) %>%
      group_by(OASISID) %>% arrange(t, .by_group = TRUE) %>% mutate(pct = 100 * v / v[t == 0][1]) %>% ungroup() %>% filter(is.finite(pct))
  }
  rel_one <- function(nm) {
    sl <- scan_long2(nm) %>% filter(t > 0) %>% mutate(y = pct - 100)
    fit <- suppressWarnings(lme4::lmer(y ~ 0 + t + (0 + t | OASISID), data = sl, REML = TRUE))
    vc <- as.data.frame(lme4::VarCorr(fit)); s2_slope <- vc$vcov[vc$grp == "OASISID"][1]; s2_e <- stats::sigma(fit)^2
    sp <- dat1$span[!is.na(dat1$span)]
    tibble(Region = lab2(nm), `Between-person SD of true slope (percentage points per year)` = round(sqrt(s2_slope), 2), `Residual SD of a scan (percentage points)` = round(sqrt(s2_e), 2),
           `Approximate reliability of a two-scan rate` = round(mean(s2_slope / (s2_slope + 2 * s2_e / sp^2)), 2))
  }
  rel_tab <- map_dfr(c(REF_REGIONS, "mtl", "mpfc", "pfc", "dlpfc", "occ", "enigma_bilat", "enigma_all"), function(nm) safe(rel_one(nm), paste("reliability", nm)))
  kable(rel_tab, caption = "Approximate reliability of the two-scan atrophy rate for each region (heuristic).")
}

## 11C.3 Atrophy relative to global cortical atrophy --------
# Adjusting for a highly correlated global rate leaves little independent variation. This section
# reports how much of each rate is shared with the global cortical rate, the variance inflation if
# both are in one model, and the hazard ratio for the part of each rate that is independent of the
# global rate (the residual of the regional rate regressed on the global cortical rate; its
# likelihood-ratio test equals the test of the regional rate after adjusting for the global rate).
# runs only if: HAVE_GLOBALS
if (HAVE_GLOBALS) {
  rel_resid <- function(nm) {
    d <- AD_ext %>% filter(!is.na(.data[[paste0("loss_", nm)]]), !is.na(loss_g_cx), !is.na(time_lm), time_lm > 0, !is.na(event))
    m <- lm(d[[paste0("loss_", nm)]] ~ d$loss_g_cx); d$resid_rz <- as.numeric(scale(resid(m))); d$bz <- d[[paste0("z_", nm)]]; r2 <- summary(m)$r.squared
    S <- "Surv(time_lm, event)"; rhs <- paste(cov_cox, collapse = " + ")
    f0 <- fit_cox(as.formula(paste(S, "~", rhs, "+ bz")), d); f1 <- fit_cox(as.formula(paste(S, "~", rhs, "+ resid_rz + bz")), d)
    tibble(Region = lab2(nm), n = nrow(d), `Share of rate variance shared with the global cortical rate (R2)` = round(r2, 2), `Variance inflation if both are in one model` = round(1 / (1 - r2), 1),
           `HR per +1 SD of the global-independent part of the rate [95% CI]` = fmt3(cs(f1, "resid_rz")), p = pf(lrt_p(f0, f1)))
  }
  kable(map_dfr(c("racc", "mofc", "mpfc", "enigma_bilat", "enigma_all", "mtl", "pfc", "dlpfc", "occ"), function(nm) safe(rel_resid(nm), paste("relative", nm))),
        caption = "How much of each regional atrophy rate is shared with global cortical atrophy, and the hazard ratio for the part of the rate that is independent of it.")
}

## 11C.4 Do the regions stand out from random sets of cortical parcels? --------
# The occipital control is one arbitrary region. Here the primary pair and ENIGMA set A are compared
# with many random sets of cortical parcels of the same size.
cort_pool <- feat$feature[paste0("lh_", feat$feature, "_thickness") %in% names(df_brain) | grepl("^[a-z]", feat$feature)]
ok_pool <- setdiff(cort_pool, c(REG$enigma_all, "entorhinal", "parahippocampal"))
parcels <- unique(c(ok_pool, REG$enigma_all))
ADX <- make_atrophy_data(regs = setNames(as.list(parcels), parcels), norm = PRIMARY_NORM)$med_dat   # rates for these parcels only
has_g <- all(c("loss_g_cx", "z_g_cx") %in% names(ADX))
ok_pool <- ok_pool[paste0("loss_", ok_pool) %in% names(ADX) & paste0("z_", ok_pool) %in% names(ADX)]
comp_hr <- function(parcels, adjust_global = FALSE) {
  d <- ADX
  d$rz <- as.numeric(scale(rowMeans(as.matrix(d[, paste0("loss_", parcels), drop = FALSE]), na.rm = TRUE)))
  d$bz <- as.numeric(scale(rowMeans(as.matrix(d[, paste0("z_", parcels), drop = FALSE]), na.rm = TRUE)))
  extra <- NULL
  if (adjust_global) { d$gcx <- as.numeric(scale(d$loss_g_cx)); d$gbx <- d$z_g_cx; extra <- c("gcx", "gbx") }
  dd <- d %>% filter(!is.na(time_lm), time_lm > 0, !is.na(event), is.finite(rz), is.finite(bz))
  if (adjust_global) dd <- dd %>% filter(is.finite(gcx), is.finite(gbx))
  f <- tryCatch(coxph(as.formula(paste("Surv(time_lm, event) ~", paste(c(cov_cox, extra, "rz", "bz"), collapse = " + "))), data = dd), error = function(e) NULL)
  if (is.null(f)) NA_real_ else unname(exp(coef(f)["rz"]))
}
set.seed(2026)
null_hr <- function(k, adjust_global) vapply(seq_len(PERM_B), function(i) comp_hr(sample(ok_pool, k), adjust_global), numeric(1))
cat("Random pool:", length(ok_pool), "cortical parcels;", PERM_B, "random sets per comparison\n")
targets <- list(mpfc = REG$mpfc, enigma_bilat = REG$enigma_bilat)
perm_rows <- function(adjust_global) {
  map_dfr(names(targets), function(nm) { k <- length(targets[[nm]]); nul <- null_hr(k, adjust_global); obs <- comp_hr(targets[[nm]], adjust_global)
    tibble(`Region set` = lab2(nm), `Parcels in the set` = k, `Observed HR` = round(obs, 2), `Median HR, random sets` = round(median(nul, na.rm = TRUE), 2),
           `95th percentile, random sets` = round(quantile(nul, 0.95, na.rm = TRUE), 2), `Share of random sets at or above the observed HR` = round(mean(nul >= obs, na.rm = TRUE), 3)) })
}
kable(perm_rows(FALSE), caption = "Specificity test, unadjusted: each region set (mean-of-rates version) compared with random sets of cortical parcels of the same size.")
if (has_g) kable(perm_rows(TRUE), caption = "Specificity test, adjusted for the global cortical atrophy rate and baseline volume (same random sets).")

# 11D. Is the rostral ACC + medial OFC pair a better predictor than the rest of the earlier frontal–cingulate set? --------
# The depression-based choice of regions predicts that the rostral ACC and medial OFC should carry at
# least as much information as regions with weaker evidence of thinning in depression. The earlier
# frontal–cingulate set (ACC, DLPFC and OFC) contained these two regions plus the caudal ACC, the
# lateral OFC and the middle frontal gyri.
h2h <- function(d, a, b, B = BOOT_B) {
  dd <- d %>% mutate(ra = as.numeric(scale(.data[[paste0("loss_", a)]])), rb = as.numeric(scale(.data[[paste0("loss_", b)]])), ba = .data[[paste0("z_", a)]], bb = .data[[paste0("z_", b)]]) %>%
    filter(!is.na(ra), !is.na(rb), !is.na(ba), !is.na(bb), !is.na(time_lm), time_lm > 0, !is.na(event))
  fm <- as.formula(paste("Surv(time_lm, event) ~", paste(c(cov_cox, "ra", "rb", "ba", "bb"), collapse = " + ")))
  stat <- function(x) { f <- tryCatch(coxph(fm, data = x), error = function(e) NULL); if (is.null(f)) c(NA_real_, NA_real_) else unname(coef(f)[c("ra", "rb")]) }
  f <- coxph(fm, data = dd); b0 <- coef(f); V <- vcov(f)
  dlog <- unname(b0["ra"] - b0["rb"]); se <- sqrt(V["ra", "ra"] + V["rb", "rb"] - 2 * V["ra", "rb"])
  bt <- replicate(B, { s_ <- stat(dd[sample.int(nrow(dd), replace = TRUE), ]); s_[1] - s_[2] }); q <- quantile(bt, c(0.025, 0.975), na.rm = TRUE)
  tibble(`Compared with the pair` = lab(b), n = nrow(dd), Events = sum(dd$event), `HR, pair [95% CI]` = fmt3(cs(f, "ra")), `HR, comparison region [95% CI]` = fmt3(cs(f, "rb")),
         `Ratio of HRs, pair / comparison [95% CI, Wald]` = sprintf("%.2f [%.2f, %.2f]", exp(dlog), exp(dlog - 1.96 * se), exp(dlog + 1.96 * se)),
         `Bootstrap interval for the ratio` = sprintf("[%.2f, %.2f]", exp(q[1]), exp(q[2])), `p (Wald)` = pf(2 * pnorm(-abs(dlog / se))))
}
set.seed(2026)
h2h_tab <- map_dfr(c("pfc_rest", "dlpfc", "cacc", "lofc", "mtl"), function(b) safe(h2h(dat1, "mpfc", b), paste("head-to-head", b)))
kable(h2h_tab, caption = "Head-to-head comparison in one Cox model: the rostral ACC + medial OFC pair against each comparison region (no overlapping parcels).")

# 12. Depression and the story (exploratory) --------

# Status. This section is exploratory and was written after the main results were known; none of it is
# used to choose the primary analysis. It tries four ways of giving depression a role in the story:
# (12.1) does the depression-related pair's association survive adjustment for symptoms; (12.2) a
# "depression signature" compared with an "AD signature"; (12.3) whether symptoms change how much the
# rate matters (with the direction of the interaction); and (12.4) symptoms before the landmark, alone
# and combined with fast atrophy.
# Report every analysis that is run. The interaction tests below are one named family (pair x four
# depression measures) and are Bonferroni-corrected within it; everything else is descriptive.

# Depression measures. `gds_total` is the baseline GDS (nearest the baseline assessment). `mean_gds`
# is the mean of all valid GDS scores from one year before the baseline scan to the landmark, which is
# less noisy than one score. `gds14_base` and `mean_gds14` repeat both without item 10 ("more problems
# with memory than most"), because a score of 1 can reflect a memory complaint and not low mood, and
# the outcome is cognitive impairment. `persistence` is the course in that window for people with at
# least two assessments (None = 0 at every assessment, Persistent = 1 or more at every assessment,
# Intermittent = otherwise).

p_fmt <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<.001", sub("^0", "", sprintf("%.3f", p))))
gds_long <- df_gds %>% transmute(OASISID = as.character(OASISID), day = as.numeric(days_to_visit), gds_total = if_else(GDS %in% 0:15, as.numeric(GDS), NA_real_),
  memprob = if_else(MEMPROB %in% 0:1, as.numeric(MEMPROB), NA_real_),                                                                      # item 10: more memory problems than most (1 = yes)
  gds14 = if_else(GDS %in% 0:15 & MEMPROB %in% 0:1, as.numeric(GDS) - as.numeric(MEMPROB), NA_real_))                                       # GDS without the memory item (0 to 14)
gpre <- gds_long %>% filter(!is.na(gds_total)) %>% inner_join(dat1 %>% select(OASISID, mri_day, span), by = "OASISID") %>%
  mutate(tg = (day - mri_day) / 365.25) %>% filter(tg >= -GDS_WINDOW_DAYS / 365.25, tg <= span)
course_of <- function(n, npos) factor(case_when(n < 2 ~ NA_character_, npos == 0 ~ "None", npos == n ~ "Persistent", TRUE ~ "Intermittent"), levels = c("None", "Intermittent", "Persistent"))
dm <- gpre %>% group_by(OASISID) %>% summarise(n_assess = n(), mean_gds = mean(gds_total), n_pos = sum(gds_total >= 1), .groups = "drop") %>% mutate(persistence = course_of(n_assess, n_pos))
dm14 <- gpre %>% filter(!is.na(gds14)) %>% group_by(OASISID) %>% summarise(n_assess14 = n(), mean_gds14 = mean(gds14), n_pos14 = sum(gds14 >= 1), .groups = "drop") %>% mutate(persistence14 = course_of(n_assess14, n_pos14))
base14 <- nearest_to_baseline(gds_long %>% filter(!is.na(gds14)), bd, c("gds14", "memprob"), GDS_WINDOW_DAYS) %>% rename(gds14_base = gds14, memprob_base = memprob)
dm <- dm %>% left_join(dm14, by = "OASISID") %>% left_join(base14, by = "OASISID")
dat_d <- dat1 %>% left_join(dm, by = "OASISID")
REG_LABEL <- c(REG_LABEL, enigma_bilat = "ENIGMA set A", enigma_all = "ENIGMA set B", ad_sig_v = "AD-signature proxy (core parcels)", ad_sig_x = "AD-signature proxy (extended)")
dep_label <- c(gds_total = "Baseline GDS", mean_gds = "Mean GDS before the landmark", gds14_base = "Baseline GDS without the memory item", mean_gds14 = "Mean GDS without the memory item before the landmark")
cat("Landmark sample:", nrow(dat_d), "| with a mean pre-landmark GDS:", sum(!is.na(dat_d$mean_gds)), "| with a course (>= 2 assessments):", sum(!is.na(dat_d$persistence)),
    "| with a course without the memory item:", sum(!is.na(dat_d$persistence14)), "\n")
print(summary(dat_d$mean_gds)); print(table(dat_d$persistence, useNA = "ifany"))
# helper for the interaction sections: relative excess risk due to interaction (RERI) with groups from two binary splits ha, hb
reri_fit <- function(dd, covs, extra, labs, B = BOOT_B) {
  dd <- dd %>% mutate(x10 = ha * (1 - hb), x01 = (1 - ha) * hb, x11 = ha * hb)
  fm <- as.formula(paste("Surv(time_lm, event) ~", paste(c(covs, extra, "x10", "x01", "x11"), collapse = " + ")))
  f <- coxph(fm, data = dd)
  rr <- function(g) { h <- exp(coef(g)[c("x10", "x01", "x11")]); unname(h["x11"] - h["x10"] - h["x01"] + 1) }
  bt <- replicate(B, { g <- tryCatch(coxph(fm, data = dd[sample.int(nrow(dd), replace = TRUE), ]), error = function(e) NULL); if (is.null(g)) NA_real_ else rr(g) })
  q <- quantile(bt, c(0.025, 0.975), na.rm = TRUE)
  cells <- dd %>% mutate(cell = case_when(ha == 0 & hb == 0 ~ labs[1], ha == 1 & hb == 0 ~ labs[2], ha == 0 & hb == 1 ~ labs[3], TRUE ~ labs[4])) %>% group_by(cell) %>% summarise(n = n(), Events = sum(event), .groups = "drop")
  tab <- tibble(cell = labs, HR = c("1 (reference)", fmt3(cs(f, "x10")), fmt3(cs(f, "x01")), fmt3(cs(f, "x11")))) %>% left_join(cells, by = "cell") %>% select(Group = cell, n, Events, `HR [95% CI]` = HR)
  list(tab = tab, reri = sprintf("RERI = %.2f (95%% bootstrap interval %.2f to %.2f); above 0 means the joint effect exceeds the sum of the separate effects.", rr(f), q[1], q[2]))
}

## 12.1 The dissociation: does the pair's association survive adjustment for depressive symptoms? --------

# If the regions work through brain change and not through symptom level, adding symptoms should leave
# the rate's hazard ratio almost unchanged. The table gives the rate's hazard ratio without and with
# each depression measure, the percent change in the log hazard ratio (negative = attenuation) with a
# bootstrap interval, and the hazard ratio of the depression measure itself.

D_all <- AD_ext %>% left_join(dm, by = "OASISID")
if (!"gds_total" %in% names(D_all)) D_all <- D_all %>% left_join(dat1 %>% select(OASISID, gds_total), by = "OASISID")
dissoc_fit <- function(d, nm, dep, B = BOOT_B) {
  dd <- d %>% mutate(rz = as.numeric(scale(.data[[paste0("loss_", nm)]])), bz = .data[[paste0("z_", nm)]], dz = as.numeric(scale(.data[[dep]]))) %>%
    filter(!is.na(rz), !is.na(bz), !is.na(dz), !is.na(time_lm), time_lm > 0, !is.na(event))
  rhs <- paste(cov_cox, collapse = " + ")
  fm0 <- as.formula(paste("Surv(time_lm, event) ~", rhs, "+ rz + bz")); fm1 <- as.formula(paste("Surv(time_lm, event) ~", rhs, "+ rz + bz + dz"))
  f0 <- coxph(fm0, data = dd); f1 <- coxph(fm1, data = dd)
  chg <- function(x) { g0 <- tryCatch(coxph(fm0, data = x), error = function(e) NULL); g1 <- tryCatch(coxph(fm1, data = x), error = function(e) NULL)
    if (is.null(g0) || is.null(g1)) return(NA_real_); unname(100 * (coef(g1)["rz"] - coef(g0)["rz"]) / coef(g0)["rz"]) }
  bt <- replicate(B, chg(dd[sample.int(nrow(dd), replace = TRUE), ])); q <- quantile(bt, c(0.025, 0.975), na.rm = TRUE)
  c0 <- cs(f0, "rz"); c1 <- cs(f1, "rz"); cd <- cs(f1, "dz"); ch <- chg(dd)
  tibble(Region = lab2(nm), `Depression measure` = unname(dep_label[dep]), n = nrow(dd), Events = sum(dd$event), `Rate HR, without depression` = fmt3(c0),
         `Rate HR, with depression` = fmt3(c1), `Change in log HR, % [95% CI]` = sprintf("%.0f [%.0f, %.0f]", ch, q[1], q[2]),
         `Depression HR per +1 SD [95% CI]` = fmt3(cd), `p (depression adds)` = p_fmt(lrt_p(f0, f1)),
         num_hr0 = c0[1], num_lo0 = c0[2], num_hi0 = c0[3], num_hr1 = c1[1], num_lo1 = c1[2], num_hi1 = c1[3], num_dhr = cd[1], num_dlo = cd[2], num_dhi = cd[3],
         num_chg = ch, num_chg_lo = unname(q[1]), num_chg_hi = unname(q[2]))
}
set.seed(2026)
dis_tab <- map_dfr(c("mpfc", "racc", "mofc", "enigma_bilat"), function(nm) map_dfr(names(dep_label), function(dep) safe(dissoc_fit(D_all, nm, dep), paste(nm, dep))))
kable(dis_tab %>% select(-starts_with("num_")), caption = "Rate of each depression-related region set with and without a depression measure in the model (HR per +1 SD faster atrophy; depression HR per +1 SD of the measure).")

# colours: brain regions in orange/navy, anything about depression in purple
col_dep <- unname(PAL$depression["Intermittent"])
short_lab <- function(x) dplyr::case_when(grepl("^Medial prefrontal", x) ~ "Pair (rostral ACC + medial OFC)", grepl("^ENIGMA set A", x) ~ "ENIGMA set A (5 parcels)", TRUE ~ x)
dp <- dis_tab %>% mutate(Region = factor(short_lab(Region), levels = unique(short_lab(Region))), Measure = factor(`Depression measure`, levels = rev(unique(`Depression measure`))))
# Figure A: the rate's hazard ratio without and with each depression measure in the model
fa <- bind_rows(dp %>% transmute(Region, Measure, Model = "Without the depression measure", hr = num_hr0, lo = num_lo0, hi = num_hi0),
                dp %>% transmute(Region, Measure, Model = "With the depression measure", hr = num_hr1, lo = num_lo1, hi = num_hi1))
ggplot(fa, aes(hr, Measure, colour = Model)) + geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), size = 0.35) + facet_wrap(~ Region, ncol = 2) +
  scale_x_log10(breaks = c(1, 1.5, 2, 3)) + scale_y_discrete(labels = scales::label_wrap(26)) +
  scale_colour_manual(values = c("Without the depression measure" = PAL$neutral, "With the depression measure" = col_dep)) +
  labs(x = "Hazard ratio per +1 SD faster atrophy (95% CI)", y = NULL, colour = NULL, title = "Adding depressive symptoms leaves the atrophy-rate hazard ratio unchanged") +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
ggsave("fig_dissociation_A_rate_with_without.png", width = 8, height = 5.5, dpi = 300, bg = "white")

# Figure B: percent change in the rate's log hazard ratio when depression is added (0 = no change, negative = attenuation)
ggplot(dp, aes(num_chg, Measure)) + geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = num_chg_lo, xmax = num_chg_hi), colour = col_dep, size = 0.35) + facet_wrap(~ Region, ncol = 2) +
  scale_y_discrete(labels = scales::label_wrap(26)) +
  labs(x = "Change in the rate's log hazard ratio when the depression measure is added, % (95% bootstrap interval)", y = NULL, title = "How much does the rate's hazard ratio change when symptoms are added?") +
  theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank())
ggsave("fig_dissociation_B_percent_change.png", width = 8, height = 4.8, dpi = 300, bg = "white")

# Figure C (the key one): in the same model, brain change versus symptoms, both per +1 SD, for the pair
fc <- dp %>% filter(Region == "Pair (rostral ACC + medial OFC)") %>%
  transmute(Measure, `Atrophy rate of the pair` = num_hr1, lo_r = num_lo1, hi_r = num_hi1, `Depression measure` = num_dhr, lo_d = num_dlo, hi_d = num_dhi)
fc <- bind_rows(fc %>% transmute(Measure, Term = "Atrophy rate of the pair", hr = `Atrophy rate of the pair`, lo = lo_r, hi = hi_r),
                fc %>% transmute(Measure, Term = "Depression measure", hr = `Depression measure`, lo = lo_d, hi = hi_d))
ggplot(fc, aes(hr, Measure, colour = Term)) + geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.55), size = 0.4) +
  scale_x_log10(breaks = c(0.75, 1, 1.5, 2, 3)) + scale_y_discrete(labels = scales::label_wrap(26)) +
  scale_colour_manual(values = c("Atrophy rate of the pair" = PAL$frontal, "Depression measure" = col_dep)) +
  labs(x = "Hazard ratio per +1 SD, both in the same model (95% CI)", y = NULL, colour = NULL, title = "Brain change, not symptom level, carries the prediction") +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
ggsave("fig_dissociation_C_rate_vs_depression.png", width = 7.5, height = 3.8, dpi = 300, bg = "white")

## 12.2 A depression signature compared with an AD signature --------

# Dickerson et al. (2011) defined an "AD signature" as the average cortical thickness of nine regions
# chosen a priori from earlier work in mild AD dementia (Dickerson et al., 2009), and found that it
# predicted dementia in cognitively normal adults. The parallel
# here is a depression signature (the pair, and the ENIGMA-defined sets A and B) compared with an AD-
# signature proxy and with the MTL.
# The AD signature is defined on cortical *thickness* with a surface-based atlas, and this analysis uses
# Desikan-Killiany *volume* change, so `ad_sig_v` (core parcels) and `ad_sig_x` (extended set) are proxies.

fname_ok <- function(x) { m <- feat$feature[match(tolower(x), tolower(feat$feature))]; if (anyNA(m)) cat("Not found (skipped):", paste(x[is.na(m)], collapse = ", "), "\n"); m[!is.na(m)] }
REG$ad_sig_v <- fname_ok(c("entorhinal", "superiorfrontal", "inferiorparietal", "supramarginal"))                                                      # core parcels
REG$ad_sig_x <- fname_ok(c("entorhinal", "inferiortemporal", "inferiorparietal", "supramarginal", "superiorfrontal", "superiorparietal", "precuneus"))   # extended set
AD_sig <- make_atrophy_data(regs = REG[c("mpfc", "enigma_bilat", "enigma_all", "mtl", "ad_sig_v", "ad_sig_x")], norm = PRIMARY_NORM, vol = PRIMARY_VOL)$med_dat
sig_tab <- map_dfr(c("mpfc", "enigma_bilat", "enigma_all", "mtl", "ad_sig_v", "ad_sig_x"), function(nm) { r <- region_fit(AD_sig, nm, cov_cox)
  tibble(Signature = lab(nm), Parcels = length(REG[[nm]]), n = r$n, Events = r$events, `Rate HR, adjusted for volume` = fmt3(r$rate_adj), p = p_fmt(r$p_rate_adds)) })
kable(sig_tab, caption = "Atrophy rate (HR per +1 SD faster atrophy, adjusted for baseline volume) of the depression signatures, the MTL, and the AD-signature proxies.")

# which signature's rate predicts conversion, and do they add independently?
set.seed(2026)
pairs_sig <- tibble(a = c("mpfc", "enigma_bilat", "mpfc", "enigma_bilat", "ad_sig_v"), b = c("ad_sig_v", "ad_sig_v", "mtl", "mtl", "mtl"))
h2h_sig <- pmap_dfr(pairs_sig, function(a, b) safe(h2h(AD_sig, a, b) %>% mutate(First = lab(a), .before = 1) %>%
  rename(Second = `Compared with the pair`, `HR, first [95% CI]` = `HR, pair [95% CI]`, `HR, second [95% CI]` = `HR, comparison region [95% CI]`), paste(a, b)))
kable(h2h_sig, caption = "Head-to-head: two signatures in one Cox model (rate and baseline volume of both); the ratio of hazard ratios is first over second.")
kable(bind_rows(inc_beyond(AD_sig, "mpfc", "ad_sig_v"), inc_beyond(AD_sig, "ad_sig_v", "mpfc"), inc_beyond(AD_sig, "enigma_bilat", "ad_sig_v"), inc_beyond(AD_sig, "ad_sig_v", "enigma_bilat")),
      caption = "Does each signature carry information beyond the other? Likelihood-ratio test adding one rate to a model with the other region's rate and both baseline volumes.")
dd_sig <- AD_sig %>% mutate(ra = as.numeric(scale(loss_mpfc)), rb = as.numeric(scale(loss_ad_sig_v)), ba = z_mpfc, bb = z_ad_sig_v) %>%
  filter(!is.na(ra), !is.na(rb), !is.na(ba), !is.na(bb), !is.na(time_lm), time_lm > 0, !is.na(event)) %>% mutate(ha = as.integer(ra > median(ra)), hb = as.integer(rb > median(rb)))
set.seed(2026)
jc_sig <- reri_fit(dd_sig, cov_cox, c("ba", "bb"), c("Both slower", "Depression signature faster only", "AD signature faster only", "Both faster"))
kable(jc_sig$tab, caption = "Joint categories of the depression signature (rostral ACC + medial OFC) and the AD-signature proxy (each split at the median); HRs relative to both slower.")
cat(jc_sig$reri, "\n")

## 12.3 Depression as an amplifier: the direction of the rate x depression interaction --------

# The earlier table tests the rate x GDS interaction for the pair without showing its direction. Here the interaction is fitted with each depression measure, the
# hazard ratio for the rate is shown at different levels of the measure, and the joint categories of
# fast rate and any symptoms are given.

amp_fit <- function(d, nm, dep) {
  dd <- d %>% mutate(rz = as.numeric(scale(.data[[paste0("loss_", nm)]])), bz = .data[[paste0("z_", nm)]], draw = .data[[dep]], dz = as.numeric(scale(.data[[dep]]))) %>%
    filter(!is.na(rz), !is.na(bz), !is.na(dz), !is.na(time_lm), time_lm > 0, !is.na(event))
  rhs <- paste(cov_cox, collapse = " + ")
  f0 <- coxph(as.formula(paste("Surv(time_lm, event) ~", rhs, "+ rz + dz + bz")), data = dd); f1 <- coxph(as.formula(paste("Surv(time_lm, event) ~", rhs, "+ rz * dz + bz")), data = dd)
  b <- coef(f1); V <- vcov(f1)
  sl <- map_dfr(seq(-1, 2.5, by = 0.25), function(sv) { est <- b["rz"] + b["rz:dz"] * sv; se <- sqrt(V["rz", "rz"] + sv^2 * V["rz:dz", "rz:dz"] + 2 * sv * V["rz", "rz:dz"])
    tibble(sd_level = sv, depression_value = mean(dd$draw) + sv * sd(dd$draw), hr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se)) })
  list(row = tibble(Region = lab2(nm), `Depression measure` = unname(dep_label[dep]), n = nrow(dd), `Rate x depression, HR of the product term [95% CI]` = fmt3(cs(f1, "rz:dz")), p = lrt_p(f0, f1)),
       slopes = sl %>% mutate(Region = lab2(nm), Measure = unname(dep_label[dep])))
}
amp <- map(names(dep_label), function(dep) amp_fit(dat_d, "mpfc", dep))
amp_tab <- bind_rows(map(amp, "row")) %>% mutate(`Bonferroni p (4 tests)` = p_fmt(p.adjust(p, "bonferroni")), p = p_fmt(p))
kable(amp_tab, caption = "Interaction between the standardized rate of the rostral ACC + medial OFC pair and each depression measure (likelihood-ratio test; Bonferroni across the four measures).")
amp_slopes <- bind_rows(map(amp, "slopes"))
kable(amp_slopes %>% filter(sd_level %in% c(-1, 0, 1, 2)) %>% transmute(Measure, `Level of the measure` = sprintf("%+d SD (value %.1f)", as.integer(sd_level), depression_value), `HR per +1 SD faster atrophy [95% CI]` = sprintf("%.2f [%.2f, %.2f]", hr, lo, hi)),
      caption = "Hazard ratio of the pair's rate at different levels of the depression measure (simple slopes). If the three are similar, there is no interaction; a rising HR means the rate matters more when symptoms are higher.")

ggplot(amp_slopes, aes(depression_value, hr)) + geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = PAL$light, alpha = 0.5) + geom_line(colour = PAL$frontal, linewidth = 0.9) + facet_wrap(~ Measure, scales = "free_x", ncol = 2) +
  scale_y_log10(breaks = c(0.5, 1, 2, 4, 8)) + labs(x = "Depression measure (GDS points)", y = "HR per +1 SD faster atrophy of the pair (95% CI)", title = "Does the pair's atrophy rate matter more at higher symptom levels?") +
  theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank())
ggsave("fig_depression_amplifier.png", width = 7.5, height = 5.5, dpi = 300, bg = "white")

set.seed(2026)
joint_sym <- function(dep, cut) {
  dd <- dat_d %>% mutate(ra = as.numeric(scale(loss_mpfc)), ba = z_mpfc, hs = as.integer(.data[[dep]] >= cut)) %>%
    filter(!is.na(ra), !is.na(ba), !is.na(hs), !is.na(time_lm), time_lm > 0, !is.na(event)) %>% mutate(ha = as.integer(ra > median(ra)), hb = hs)
  r_ <- reri_fit(dd, cov_cox, "ba", c("Slower rate, below the cut", "Faster rate only", "Symptoms only", "Faster rate and symptoms"))
  list(tab = r_$tab %>% mutate(Measure = sprintf("%s >= %g", dep_label[dep], cut), .before = 1), reri = paste(sprintf("%s >= %g:", dep_label[dep], cut), r_$reri))
}
js <- list(joint_sym("gds_total", 1), joint_sym("mean_gds", 1), joint_sym("gds14_base", 1), joint_sym("mean_gds14", 1))
kable(bind_rows(map(js, "tab")), caption = "Joint categories of the pair's rate (split at the median) and any symptoms (a GDS of 1 or more); HRs relative to a slower rate with symptoms below the cut.")
for (x in js) cat(x$reri, "\n")

## 12.4 Depression as prodrome: symptoms before the landmark, alone and with fast atrophy --------

# Persistent symptoms may mark early disease. This section reproduces the course analysis (None,
# Intermittent, Persistent) for the pair and then asks whether fast atrophy plus persistent symptoms
# is a "double hit". The groups are small, so intervals are wide and nothing here is corrected for
# multiplicity.

dd_p <- dat_d %>% filter(!is.na(persistence), !is.na(time_lm), time_lm > 0, !is.na(event)) %>% mutate(rz = as.numeric(scale(loss_mpfc)), bz = z_mpfc) %>% filter(!is.na(rz), !is.na(bz))
cnt <- dd_p %>% group_by(persistence) %>% summarise(n = n(), Converted = sum(event), `% converting` = round(100 * mean(event), 1), .groups = "drop")
kable(cnt, caption = "Participants and conversions by course of depressive symptoms before the landmark (crude).")
course_hr <- function(extra, label) {
  f <- coxph(as.formula(paste("Surv(time_lm, event) ~", paste(c("persistence", extra, cov_cox), collapse = " + "))), data = dd_p)
  broom::tidy(f, exponentiate = TRUE, conf.int = TRUE) %>% filter(str_detect(term, "^persistence")) %>%
    transmute(Model = label, Comparison = paste(sub("^persistence", "", term), "vs none"), `HR [95% CI]` = sprintf("%.2f [%.2f, %.2f]", estimate, conf.low, conf.high), p = p_fmt(p.value))
}
kable(bind_rows(course_hr(NULL, "Usual covariates"), course_hr(c("rz", "bz"), "+ pair rate and volume")), caption = "Conversion by course of depressive symptoms (Cox models of time from the landmark).")
dd_p <- dd_p %>% mutate(pers = as.integer(persistence == "Persistent"))
f_int <- coxph(as.formula(paste("Surv(time_lm, event) ~", paste(c("rz * pers", "bz", cov_cox), collapse = " + "))), data = dd_p)
cat("Rate x persistent symptoms (multiplicative interaction), HR of the product term:", fmt3(cs(f_int, "rz:pers")), "\n")

dd_p <- dd_p %>% mutate(ha = as.integer(rz > median(rz)), hb = as.integer(persistence == "Persistent"))
set.seed(2026)
jc_p <- reri_fit(dd_p, cov_cox, "bz", c("Slower rate, not persistent", "Faster rate only", "Persistent symptoms only", "Faster rate and persistent symptoms"))
kable(jc_p$tab, caption = "Joint categories of the pair's rate (median split) and persistent depressive symptoms; HRs relative to a slower rate without persistent symptoms.")
cat(jc_p$reri, "\n")
dd_p <- dd_p %>% mutate(grp = factor(case_when(ha == 0 & hb == 0 ~ "Slower rate, not persistent", ha == 1 & hb == 0 ~ "Faster rate only", ha == 0 & hb == 1 ~ "Persistent symptoms only", TRUE ~ "Faster rate and persistent symptoms"),
                                      levels = c("Slower rate, not persistent", "Faster rate only", "Persistent symptoms only", "Faster rate and persistent symptoms")))
kmg <- broom::tidy(survfit(Surv(time_lm, event) ~ grp, data = dd_p)) %>% mutate(Group = factor(sub("grp=", "", strata), levels = levels(dd_p$grp)))
ggplot(kmg, aes(time, 1 - estimate, colour = Group)) + geom_step(linewidth = 0.8) +
  scale_colour_manual(values = setNames(c(unname(PAL$depression["None"]), PAL$frontal, unname(PAL$depression["Persistent"]), PAL$neutral), levels(dd_p$grp))) +
  scale_y_continuous(labels = scales::percent) + coord_cartesian(xlim = c(0, 10)) + labs(x = "Years since the landmark", y = "Cumulative incidence of conversion", colour = NULL, title = "Fast atrophy of the pair and persistent symptoms: crude cumulative incidence") +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom", panel.grid.minor = element_blank()) + guides(colour = guide_legend(nrow = 2))
ggsave("fig_depression_double_hit.png", width = 6.5, height = 4, dpi = 300, bg = "white")

# the same course analysis without the memory item
dd_14 <- dat_d %>% filter(!is.na(persistence14), !is.na(time_lm), time_lm > 0, !is.na(event)) %>% mutate(rz = as.numeric(scale(loss_mpfc)), bz = z_mpfc) %>% filter(!is.na(rz), !is.na(bz))
kable(dd_14 %>% group_by(persistence14) %>% summarise(n = n(), Converted = sum(event), `% converting` = round(100 * mean(event), 1), .groups = "drop"),
      caption = "Course of depressive symptoms without the memory item (GDS items other than item 10): participants and conversions (crude).")
course_hr14 <- function(extra, label) {
  f <- coxph(as.formula(paste("Surv(time_lm, event) ~", paste(c("persistence14", extra, cov_cox), collapse = " + "))), data = dd_14)
  broom::tidy(f, exponentiate = TRUE, conf.int = TRUE) %>% filter(str_detect(term, "^persistence14")) %>%
    transmute(Model = label, Comparison = paste(sub("^persistence14", "", term), "vs none"), `HR [95% CI]` = sprintf("%.2f [%.2f, %.2f]", estimate, conf.low, conf.high), p = p_fmt(p.value))
}
kable(bind_rows(course_hr14(NULL, "Usual covariates"), course_hr14(c("rz", "bz"), "+ pair rate and volume")), caption = "Conversion by course of depressive symptoms without the memory item (Cox models of time from the landmark).")
dd_14 <- dd_14 %>% mutate(ha = as.integer(rz > median(rz)), hb = as.integer(persistence14 == "Persistent"))
set.seed(2026)
jc_14 <- reri_fit(dd_14, cov_cox, "bz", c("Slower rate, not persistent", "Faster rate only", "Persistent symptoms only", "Faster rate and persistent symptoms"))
kable(jc_14$tab, caption = "Joint categories of the pair's rate and persistent symptoms without the memory item; HRs relative to a slower rate without persistent symptoms.")
cat(jc_14$reri, "\n")

## 12.5 Is the depression signal driven by the memory item? --------

# The first table shows how many people cross the "1 or more" line when item 10 is removed. The second
# compares, in the same people and with the pair's rate in the model, the hazard ratio of the full
# GDS, the GDS without the memory item, the memory item alone, and the last two together.
# If the GDS association shrinks without the memory item and the memory item carries it, the symptom
# signal is partly a memory complaint.

mi <- dat_d %>% filter(!is.na(gds_total), !is.na(gds14_base), !is.na(memprob_base))
cat("Participants with all three baseline measures:", nrow(mi), "| endorsed the memory item:", sum(mi$memprob_base == 1), "\n")
print(table(`GDS >= 1` = mi$gds_total >= 1, `GDS without the memory item >= 1` = mi$gds14_base >= 1))
mem_models <- list(`GDS total` = "gds_total", `GDS without the memory item` = "gds14_base", `Memory item only` = "memprob_base", `GDS without the memory item + memory item` = c("gds14_base", "memprob_base"))
mem_tab <- imap_dfr(mem_models, function(vars, nm) {
  dd <- dat_d %>% mutate(rz = as.numeric(scale(loss_mpfc)), bz = z_mpfc) %>% filter(!is.na(time_lm), time_lm > 0, !is.na(event))
  dd <- dd[complete.cases(dd[, c(vars, "rz", "bz")]), ]
  f <- coxph(as.formula(paste("Surv(time_lm, event) ~", paste(c(vars, "rz", "bz", cov_cox), collapse = " + "))), data = dd)
  broom::tidy(f, exponentiate = TRUE, conf.int = TRUE) %>% filter(term %in% c(vars, "rz")) %>%
    transmute(Model = nm, n = nrow(dd), Events = sum(dd$event), Term = recode(term, gds_total = "GDS total (per point)", gds14_base = "GDS without the memory item (per point)",
              memprob_base = "Memory item endorsed (yes vs no)", rz = "Pair atrophy rate (per +1 SD)"), `HR [95% CI]` = sprintf("%.2f [%.2f, %.2f]", estimate, conf.low, conf.high), p = p_fmt(p.value))
})
kable(mem_tab, caption = "Baseline GDS, the GDS without the memory item, and the memory item alone, each with the pair's rate and volume and the usual covariates.")

# Notes --------

# * The choice of the rostral ACC and medial OFC is not independent of these data (see Caution), so
#   estimates are probably optimistic; an independent cohort is the real test.
# * Rates come from a median of two scans and are noisy (Section 11C.2), so hazard ratios are probably
#   attenuated.
# * Only the two primary regions are Bonferroni-adjusted; the family was narrowed to them after the earlier
#   results were seen. Everything else is exploratory.
# * About 54 events: models have 8 to 10 parameters.
# * Speed settings (`BOOT_B`, `CV_B`, `PERM_B`) are in the config chunk; this file uses 200, 100 and
#   200 (the full file uses 500, 300 and 500).
# * Section 12 (depression and the story) is exploratory and was written after the main results; the
#   AD-signature parcel lists in 12.2 must be checked against Dickerson et al. (2009) before use.
