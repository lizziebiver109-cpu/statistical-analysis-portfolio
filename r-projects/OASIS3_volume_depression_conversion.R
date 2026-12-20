# ===============================================================================================
# OASIS-3: Baseline entorhinal and amygdala volume, cognitive decline (MMSE), and conversion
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
for (.v in c("HAVE_LCMM", "RUN_GMM", "GMM_OK", "HAVE_INTERACTIONR", "HAVE_TIMEREG", "HAVE_DCURVES", "GDS_GMM_OK", "fs_ok")) if (!exists(.v)) assign(.v, FALSE)
if (!exists("cap")) cap <- list()

# Aims and hypotheses (how this document is organised) --------

# The analyses are grouped by outcome. Hypothesis numbers differ from the original Methods (where H1
# was the volume-decline
# association, H2 depression as a modifier and H3 conversion); the mapping is stated here so the
# document and the paper agree.

# | Aim | Hypothesis | Question | Status | Where |
# |---|---|---|---|---|
# | 1. Conversion (CDR >= 0.5) | H1 | Does lower baseline entorhinal / amygdala volume predict
# conversion? | Prespecified (Cox; Benjamini-Hochberg across 6 tests) | Section 7 |
# | | H2 | Do depressive symptoms (baseline and course) predict conversion, independently of volume? |
# Post hoc / exploratory | 6.6(b), 6.7 |
# | | H3 | Do low volume and depressive symptoms combine on the additive scale (and what is the joint
# hazard)? | Post hoc / exploratory | 6.6(a) |
# | 2. Cognitive decline (MMSE) | H4 | Does lower volume predict faster MMSE decline? | Prespecified
# (weighted GEE; Benjamini-Hochberg across 6 tests) | Sections 5 and 6.2 |
# | | Exploratory | Are there latent MMSE trajectory classes, and does volume predict the declining
# class? | Exploratory | 6.5 |
# | | H5 | Do depressive symptoms predict membership of the declining class, independently of volume?
# | Post hoc | 6.5 (end) |
# | Supplementary | original H2 | Does depression modify the volume associations? (three-way tests,
# alternative codings, power) | Prespecified (original H2) and exploratory | 6.3-6.4, 8.4 |

# All analyses other than H1 and H4 are exploratory or post hoc and are not adjusted for multiple
# testing.

# 0. Packages and configuration --------

options(repos = c(CRAN = "https://cloud.r-project.org"))   # fixes "no CRAN mirror" error when knitting

core_pkgs <- c("dplyr", "tidyr", "readr", "stringr", "purrr", "tibble",
               "geepack", "survival", "broom", "gtsummary", "gt",
               "naniar",    # Little's MCAR test
               "ggplot2", "knitr")
opt_pkgs  <- c("icenReg", "lcmm", "interactionR", "timereg", "dcurves")   # optional: interval-censored sensitivity (icenReg), latent classes (lcmm), RERI cross-check (interactionR), additive hazards (timereg); analysis continues without them

to_install <- c(core_pkgs, opt_pkgs)[!c(core_pkgs, opt_pkgs) %in% rownames(installed.packages())]
for (p in to_install) {
  tryCatch(install.packages(p, dependencies = TRUE),
           error = function(e) message("Could not install ", p, ": ", conditionMessage(e)))
}
invisible(lapply(core_pkgs, library, character.only = TRUE))
HAVE_ICENREG <- requireNamespace("icenReg", quietly = TRUE)
HAVE_LCMM    <- requireNamespace("lcmm", quietly = TRUE)
HAVE_INTERACTIONR <- requireNamespace("interactionR", quietly = TRUE)
HAVE_TIMEREG      <- requireNamespace("timereg", quietly = TRUE)
HAVE_DCURVES      <- requireNamespace("dcurves", quietly = TRUE)

# ---- Paths ----------------------------------------------------------------
data_dir <- get_data_dir("OASIS3_DIR")

# ---- Analytic decisions flagged as [decide / specify] in the Methods ------
MRI_WINDOW_DAYS    <- 730     # MRI must fall within 2 years of baseline CDR
GDS_WINDOW_DAYS    <- 365     # [specify] window around baseline for GDS
HEALTH_WINDOW_DAYS <- 730     # [specify] window for health history / BMI
CONVERSION_CUTOFF  <- 0.5     # CDRTOT cutoff defining conversion
CONVERSION_RULE    <- ">="    # [decide] ">=" (CDRTOT >= 0.5) or ">" (CDRTOT > 0.5)
FS_QC_EXCLUDE      <- character(0)  # e.g. "Failed" to drop failed FreeSurfer QC
COMMON_SAMPLE      <- TRUE   # TRUE: ONE analytic sample (>= 1 follow-up CDR AND >= 1 follow-up MMSE)
                             #       for every analysis. FALSE: Cox uses everyone with a follow-up CDR
                             #       (useful as a sensitivity check on the extra exclusion).

# ---- Cox / EPV --------------------------------------------------------------
MIN_EPV <- 10                 # events-per-variable threshold (Peduzzi et al., 1995)

# ---- Missing data -----------------------------------------------------------
DROPOUT_MIN_FU_VISITS <- 2    # person-level "dropout" = fewer than this many follow-up visits
IPW_TRUNC             <- 0.99 # truncate IPW at this percentile (weights are used in the sensitivity analysis)
MAX_WIDE_YEAR         <- 5    # annual bins (0..5) used for Little's MCAR test

# ---- Dropout vs administrative end of follow-up (see Notes) -----------------
# OASIS-3 days are relative to each participant's entry (no calendar dates), so the end of
# follow-up cannot be separated from dropout directly. Mitigations:
#  * a last visit within DEATH_WINDOW_YEARS before death is NOT dropout (terminal event)
#  * a last visit at/after ADMIN_YEARS of follow-up is treated as administrative, not dropout
#    (Inf = every non-death last visit is dropout). ADMIN_YEARS_GRID drives the sensitivity table.
DEATH_WINDOW_YEARS <- 1.5
ADMIN_YEARS        <- 5
ADMIN_YEARS_GRID   <- c(Inf, 8, 5, 3)
WEIGHT_FLAG        <- 10     # flag visits whose weight exceeds this

# Outcome for the longitudinal (GEE) analysis. Higher MMSE = better, so H4 (lower volume ->
# faster decline) corresponds to a POSITIVE volume-by-time coefficient (beta3 > 0).
OUTCOME <- "MMSE"

# ---- Slow models --------------------------------------------------------------
# The latent trajectory class models (Section 6.5 MMSE classes, Section 6.7b GDS classes) use many random
# starting sets and can take 20-60+ minutes. Set RUN_GMM <- FALSE to skip them (the sections that depend
# on them are skipped automatically), or lower GMM_REP (in the gmm-setup chunk) for a quicker run.
RUN_GMM <- TRUE

# ---- Colour theme for every figure (colour-blind safe) -------------------------------------------------
# Each theme is three colours ordered dark -> light = roles A, B, C. A = main analysis, lowest volume tertile,
# class 1; B = comparison, middle tertile, class 2; C = third group, highest tertile, class 3.
# Every pair in each theme differs clearly under normal vision, deuteranopia, protanopia and tritanopia,
# and every colour has at least 3:1 contrast with white. Change THEME to switch the whole document.
THEMES <- list(
  P02 = c("#651D49", "#37A53D", "#AC77ED"),   # plum / green / lavender      (largest safety margin)
  P57 = c("#651D49", "#8F60C8", "#E76D35"),   # plum / violet / orange
  P58 = c("#01396F", "#A7293E", "#08A295"),   # navy / crimson / teal
  P63 = c("#462D65", "#A7293E", "#08A295"),   # deep purple / crimson / teal
  CB  = c("#0B2D6B", "#C77700", "#3A9AD9"))   # navy / orange / light blue: no red-green axis (worst pair dE2000 >= 34 under
                                              # deuteranopia, protanopia and tritanopia; every colour >= 3:1 contrast with white)
THEME <- "CB"
theme_cols <- THEMES[[THEME]]

set.seed(2026)

is_event <- function(x) {
  if (CONVERSION_RULE == ">=") x >= CONVERSION_CUTOFF else x > CONVERSION_CUTOFF
}

p_txt <- function(p) ifelse(is.na(p), NA_character_,
                            ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))

# For each participant, take the row closest in time to the baseline cognitive
# assessment (within `window` days), using the closest NON-MISSING value of each var.
nearest_to_baseline <- function(df, base_days, vars, window = Inf) {
  df %>%
    inner_join(base_days, by = "OASISID") %>%
    mutate(gap = abs(day - base_day)) %>%
    filter(gap <= window) %>%
    arrange(OASISID, gap, day) %>%
    group_by(OASISID) %>%
    summarise(across(all_of(vars), ~ .x[which(!is.na(.x))[1]]), .groups = "drop")
}

# ---------------------------------------------------------------------------------------
# All figure captions live here (edit in one place). They state the choices made, the
# caveats, and the interpretation of the CURRENT results; re-check the interpretive
# sentences whenever the data, models or settings change.
# ---------------------------------------------------------------------------------------
cap <- list(

fig1 = "Figure 1. Participant flow from the OASIS-3 cohort to the single analytic sample used for all analyses. Models are complete-case on the covariates.",

fig2 = c(
"Figure 2a. GEE estimates of the volume-by-time interaction (beta3: difference in annual MMSE slope per 1-SD higher baseline volume) with 95% CIs, by depressive-symptom group. Blue = stabilized IPW-GEE (primary analysis); orange = unweighted GEE (sensitivity analysis). Higher MMSE is better, so H4 predicts positive estimates (higher volume, slower decline); the dashed line is no association. Intervals are not multiplicity-adjusted; BH q-values are in the primary table. Strata are descriptive (Figure S1).",
"Figure 2b. Hazard ratios for conversion (CDR >= 0.5) per 1-SD higher baseline volume (log scale) with 95% CIs, by depressive-symptom group. Blue = standard Cox model (secondary analysis); orange = IPCW-weighted sensitivity analysis. Intervals are not multiplicity-adjusted; BH q-values are in the Cox table."
),

fig3 = "Figure 3. Cumulative incidence of conversion (1 minus Kaplan-Meier) by tertile of baseline volume, by region (rows) and depressive-symptom group (columns; panel labels give n and events). Tertiles are cut on the whole analytic sample so panels are comparable and are used for display only: the models use continuous volume and adjust for covariates, whereas these curves are unadjusted.",

fig4 = "Figure 4. Model-predicted mean MMSE over 10 years at -1 SD, mean and +1 SD baseline volume, by region (rows) and depressive-symptom group (columns), with 95% CIs. Predictions are marginal means from the primary stabilized IPW-GEE, averaged over each group's covariate distribution; CIs use the robust covariance. The model assumes linear time. MMSE is bounded at 30, so predictions near 30 are approximate; bands overlap early and widen with time because fewer participants contribute.",

fig5 = "Figure 5. beta3 (95% CI) in all participants (blue) and among participants who never converted (orange), by region and depressive-symptom group, on the same axis, using the primary weighted model.",

figS1 = "Figure S1. Difference in beta3 between depressive-symptom strata (GDS >= 1 minus GDS = 0) from the pooled weighted model with the volume x time x depression interaction, with 95% CIs.",

figS2 = "Figure S2. Hazard ratio of conversion (log scale) versus baseline volume relative to the sample mean (z = 0), from Cox models with a natural spline (3 df) for volume adjusted for the primary covariates, by region (rows) and depressive-symptom group (columns). Bands are 95% CIs, shown over the central 95% of the volume distribution. The y-axis is clipped to 0.1 to 10.",

figS3 = "Figure S3. Stabilized IPW-GEE beta3 (95% CI) under alternative definitions of dropout, by region (rows) and depressive-symptom group (columns). ADMIN_YEARS is the follow-up time after which a last MMSE observation is treated as the administrative end of follow-up instead of dropout (Inf = every last observation not followed by death counts as dropout). Dashed line = the primary estimate (ADMIN_YEARS = 5).",

figS4a = "Figure S4a. Follow-up ends for several reasons (death, dropout and the end of the study) that cannot be separated in OASIS-3, so this is not a dropout curve; it shows how much follow-up is available at later times, where estimates rest on fewer participants.",

figS4b = "Figure S4b. Distribution of the raw inverse-probability weights (unstabilized and stabilized) for the visits used in the primary weighted analysis (5-year dropout definition).",

figS5 = c(
"Figure S5a. Scaled Schoenfeld residuals for entorhinal volume in the full-sample Cox model (smooth with CI band; dashed line = 0).",
"Figure S5b. Scaled Schoenfeld residuals for amygdala volume in the full-sample Cox model (smooth with CI band; dashed line = 0)."
),

figS6 = "Figure S6. Distribution of MMSE at baseline and follow-up (bin width 1). Scores are left-skewed and bounded, so the Gaussian GEE is used for its interpretable marginal slope with robust standard errors, not as a literal model of individual trajectories. MMSE is also missing at many later visits, which is why missingness is modelled explicitly.",

figS7 = "Figure S7. Weighted-GEE beta3 (volume x time) implied by the model with a continuous GDS x volume x time interaction, plotted against baseline GDS score (0 to 8), by region, with 95% CIs from the robust covariance. A flat line means the volume-decline association does not change with depressive symptoms. Linear in GDS is assumed; the curve is exploratory and not multiplicity-adjusted.",

figS8 = "Figure S8. Estimated mean MMSE trajectories (model-based, at mean age) for the two latent classes from the selected growth mixture model, labelled by predicted MMSE at 10 years. Caveats: the classes are data-driven and exploratory; the number of classes was chosen by pre-specified rules; the Gaussian model is only an approximation for a bounded, skewed outcome with a ceiling at 30; the model assumes data are missing at random given the model without using the inverse-probability weights; class membership is probabilistic; and part of the decline in Class 2 may reflect dementia progression after conversion and not preclinical decline.",

figS9 = "Figure S9. Estimated mean GDS trajectories (model-based, at mean age) for the three latent classes over the first 3 years, from a growth mixture model of the square root of GDS shown back-transformed to the GDS scale; classes are labelled by mean predicted GDS.",

figSummary = "Summary figure. Key associations on a common log scale (estimate and 95% CI), in two panels: hazard ratios for conversion to CDR >= 0.5 (top) and odds ratios for membership of the declining MMSE class (bottom). Circles = baseline entorhinal or amygdala volume (per +1 SD); triangles = depressive symptoms (landmark persistence, most recent GDS score in the time-varying model, or baseline GDS), shown with and without adjustment for baseline volume; squares = joint effect of low volume (lowest third) and GDS >= 1 versus neither (Cox). Colours and shapes mark the same three groups and are colour-blind safe. The estimates come from the models in Sections 6.4 to 6.7 and 7; MMSE slope estimates (beta3) are on a different scale and are not shown. Exploratory estimates are not adjusted for multiple testing."
)

# 1. Load data --------

rd <- function(f) read_csv(file.path(data_dir, f), show_col_types = FALSE)

df_brain       <- rd("OASIS3_Freesurfer_output.csv")
df_health      <- rd("OASIS3_UDSa5_health_history.csv")
df_demographics<- rd("OASIS3_demographics.csv")
df_physical    <- rd("OASIS3_UDSb1_physical_eval.csv")
df_cdr         <- rd("OASIS3_UDSb4_cdr.csv")
df_gds         <- rd("OASIS3_UDSb6_gds.csv")

table(df_demographics$race, useNA = "ifany")   # confirm race recoding below captures every category

# 2. Data preparation (Methods: Participants, Exposures, Covariates) --------

## 2.1 Cognitive data and baseline (CDRTOT = 0 at earliest valid assessment) --------

cdr <- df_cdr %>%
  transmute(
    OASISID = as.character(OASISID),
    day     = as.numeric(days_to_visit),
    age     = `age at visit`,
    MMSE, CDRSUM, CDRTOT
  ) %>%
  arrange(OASISID, day)

# Earliest VALID assessment (non-missing CDRSUM) defines baseline
cog_base <- cdr %>%
  filter(!is.na(CDRSUM)) %>%
  group_by(OASISID) %>%
  slice(1) %>%
  ungroup() %>%
  rename(base_day = day, baseline_age = age, baseline_MMSE = MMSE,
         baseline_CDRSUM = CDRSUM, baseline_CDRTOT = CDRTOT)

ids_cn <- cog_base %>% filter(baseline_CDRTOT == 0) %>% pull(OASISID)

base_days <- cog_base %>% filter(OASISID %in% ids_cn) %>% select(OASISID, base_day)

# Number of follow-up CDRSUM assessments after baseline
fu_counts <- cdr %>%
  filter(!is.na(CDRSUM)) %>%
  inner_join(base_days, by = "OASISID") %>%
  filter(day > base_day) %>%
  count(OASISID, name = "n_followup")

## 2.2 Baseline MRI: scan closest in time to baseline cognitive assessment --------

mri <- df_brain %>%
  transmute(
    OASISID = str_extract(MR_session, "OAS\\d+"),
    mr_session = as.character(MR_session),
    mri_day = as.numeric(str_extract(MR_session, "(?<=_d)\\d+")),
    fs_qc   = `FS QC Status`,
    etiv    = IntraCranialVol,
    # bilateral average of raw volumes
    entorhinal_avg = (lh_entorhinal_volume + rh_entorhinal_volume) / 2,
    amygdala_avg   = (`Left-Amygdala_volume` + `Right-Amygdala_volume`) / 2,
    # comparator region (Section 8.6); it is NOT used to select scans or participants
    hippocampus_avg = (`Left-Hippocampus_volume` + `Right-Hippocampus_volume`) / 2
  ) %>%
  mutate(
    entorhinal_norm = entorhinal_avg / etiv,   # head-size adjusted (ratio to eTIV)
    amygdala_norm   = amygdala_avg   / etiv,
    hippocampus_norm = hippocampus_avg / etiv
  )

table(mri$fs_qc, useNA = "ifany")   # review FreeSurfer QC; set FS_QC_EXCLUDE above if needed

mri_valid <- mri %>%
  filter(!is.na(OASISID), !is.na(mri_day),
         !is.na(entorhinal_avg), !is.na(amygdala_avg),
         !is.na(etiv), etiv > 0,
         !(fs_qc %in% FS_QC_EXCLUDE))

# Among cognitively normal participants, pick the valid scan closest in time to
# baseline cognition (ties -> earlier scan), then apply the 2-year window.
mri_best <- base_days %>%
  inner_join(mri_valid, by = "OASISID") %>%
  mutate(mri_gap_days = abs(mri_day - base_day)) %>%
  arrange(OASISID, mri_gap_days, mri_day) %>%
  group_by(OASISID) %>%
  slice(1) %>%
  ungroup()

ids_mri_any <- mri_best$OASISID
ids_mri_2y  <- mri_best %>% filter(mri_gap_days <= MRI_WINDOW_DAYS) %>% pull(OASISID)
ids_cdr_fu  <- intersect(ids_mri_2y, fu_counts$OASISID)        # >= 1 follow-up CDR (needed for conversion)

# >= 1 follow-up MMSE (needed for the GEE)
ids_mmse_fu <- cdr %>%
  filter(!is.na(MMSE)) %>%
  inner_join(base_days, by = "OASISID") %>%
  filter(day > base_day) %>%
  distinct(OASISID) %>%
  pull(OASISID)
ids_mmse_sample <- intersect(ids_cdr_fu, ids_mmse_fu)

# Analytic sample used for everything (unless COMMON_SAMPLE = FALSE)
ids_final <- if (COMMON_SAMPLE) ids_mmse_sample else ids_cdr_fu

## 2.3 Participant flow (Figure 1) --------

demo_n <- n_distinct(df_demographics$OASISID)

flow <- tibble(
  step  = 1:7,
  label = c("All OASIS-3 participants",
            "At least one valid CDR assessment (non-missing CDRSUM)",
            "Cognitively normal at baseline (CDRTOT = 0)",
            "Valid MRI (entorhinal, amygdala, eTIV non-missing)",
            paste0("Baseline MRI within ", MRI_WINDOW_DAYS / 365, " years of baseline CDR"),
            "At least one follow-up CDR",
            if (COMMON_SAMPLE) "At least one follow-up MMSE (analytic sample for all analyses)"
            else "At least one follow-up MMSE (GEE sample)"),
  n     = c(demo_n, nrow(cog_base), length(ids_cn),
            length(ids_mri_any), length(ids_mri_2y), length(ids_cdr_fu),
            length(ids_mmse_sample))
) %>%
  mutate(excluded = lag(n) - n)

flow %>% kable(caption = "Participant flow. 'excluded' is the number removed relative to the line above. Step 6 requires at least one follow-up CDR (needed for conversion) and step 7 at least one follow-up MMSE (needed for the GEE); the participants meeting both form the single analytic sample for all analyses (set COMMON_SAMPLE to FALSE to run the Cox analyses in everyone with a follow-up CDR as a check). The one participant lost at step 2 has no valid CDR data.")

flow_plot <- flow %>%
  mutate(txt = paste0(label, "\nn = ", n,
                      ifelse(is.na(excluded), "", paste0("  (excluded: ", excluded, ")")))) %>%
  ggplot(aes(x = 0, y = -step)) +
  geom_label(aes(label = txt), size = 3.4, label.padding = unit(0.5, "lines")) +
  theme_void()
flow_plot

## 2.4 Covariates (baseline values closest to baseline cognitive assessment) --------

# --- Demographics ---
demo <- df_demographics %>%
  transmute(
    OASISID = as.character(OASISID),
    sex_factor  = factor(GENDER, levels = c(1, 2), labels = c("Male", "Female")),
    # [specify race categories] binary White vs Non-white, as in the original code
    race_factor = factor(case_when(
      race == "White" ~ "White",
      race %in% c("Black", "ASIAN", "AIAN", "more than one") ~ "Non-white",
      TRUE ~ NA_character_), levels = c("White", "Non-white")),
    educ_years  = if_else(EDUC %in% c(88, 99), NA_real_, as.numeric(EDUC)),
    # >= 1 e4 allele vs none
    apoe_e4_carrier = factor(case_when(
      as.character(APOE) %in% c("22", "23", "32", "33") ~ "Non-carrier",
      as.character(APOE) %in% c("24", "42", "34", "43", "44") ~ "Carrier",
      TRUE ~ NA_character_), levels = c("Non-carrier", "Carrier")),
    AgeatDeath = as.numeric(AgeatDeath)
  )

# --- Geriatric Depression Scale (UDS B6; 15-item version) ---
gds <- df_gds %>%
  transmute(
    OASISID   = as.character(OASISID),
    day       = as.numeric(days_to_visit),
    gds_total = if_else(GDS %in% 0:15, as.numeric(GDS), NA_real_),   # 88 etc. -> NA
    gds_any   = factor(case_when(is.na(gds_total) ~ NA_character_,
                                 gds_total == 0 ~ "None",
                                 TRUE ~ "Any"), levels = c("None", "Any")),
    # Item 10: "Do you feel you have more problems with memory than most?" (1 = yes); a memory-complaint item,
    # removed from the total in a robustness check because it is itself related to cognitive decline.
    memprob   = if_else(MEMPROB %in% c(0, 1), as.numeric(MEMPROB), NA_real_)
  )

# --- Cardiometabolic risk factors (sensitivity analysis only) ---
yn <- function(x) factor(case_when(x %in% c(1, 2) ~ "Yes",   # 1 = recent/active, 2 = remote/inactive
                                   x == 0 ~ "No",
                                   TRUE ~ NA_character_), levels = c("No", "Yes"))
health <- df_health %>%
  transmute(
    OASISID = as.character(OASISID),
    day     = as.numeric(days_to_visit),
    ht_binary       = yn(HYPERTEN),
    hypercho_binary = yn(HYPERCHO),
    diabetes_binary = yn(DIABETES),
    smoking_ever    = factor(case_when(TOBAC100 == 1 ~ "Yes",     # smoked >= 100 cigarettes lifetime
                                       TOBAC100 == 0 ~ "No",
                                       TRUE ~ NA_character_), levels = c("No", "Yes"))
  )

# --- BMI (inches / pounds); 999 / 99.9 / 888 missing codes removed by plausibility ranges ---
phys <- df_physical %>%
  transmute(
    OASISID   = as.character(OASISID),
    day       = as.numeric(days_to_visit),
    height_in = if_else(HEIGHT >= 40 & HEIGHT <= 90,  as.numeric(HEIGHT), NA_real_),
    weight_lb = if_else(WEIGHT >= 70 & WEIGHT <= 500, as.numeric(WEIGHT), NA_real_),
    BMI       = weight_lb / height_in^2 * 703
  ) %>%
  mutate(BMI = if_else(BMI >= 12 & BMI <= 70, BMI, NA_real_)) %>%
  select(OASISID, day, BMI)

bd <- base_days
gds_base    <- nearest_to_baseline(gds,    bd, c("gds_total", "gds_any", "memprob"), GDS_WINDOW_DAYS)
health_base <- nearest_to_baseline(health, bd, c("ht_binary", "hypercho_binary",
                                                 "diabetes_binary", "smoking_ever"), HEALTH_WINDOW_DAYS)
phys_base   <- nearest_to_baseline(phys,   bd, "BMI", HEALTH_WINDOW_DAYS)

## 2.5 Analytic baseline dataset (one row per participant) --------

base <- cog_base %>%
  filter(OASISID %in% ids_final) %>%
  left_join(mri_best %>% select(OASISID, mri_day, mri_gap_days, etiv, mr_session,
                                entorhinal_avg, amygdala_avg, hippocampus_avg,
                                entorhinal_norm, amygdala_norm, hippocampus_norm), by = "OASISID") %>%
  left_join(demo,        by = "OASISID") %>%
  left_join(gds_base,    by = "OASISID") %>%
  left_join(health_base, by = "OASISID") %>%
  left_join(phys_base,   by = "OASISID") %>%
  left_join(fu_counts,   by = "OASISID") %>%
  mutate(
    # z-scores use the mean/SD of the ANALYTIC sample (1 SD higher volume = +1)
    entorhinal_z     = as.numeric(scale(entorhinal_norm)),
    amygdala_z       = as.numeric(scale(amygdala_norm)),
    hippocampus_z    = as.numeric(scale(hippocampus_norm)),     # comparator only (Section 8.6)
    # for the eTIV sensitivity analysis (raw volume + eTIV as covariate)
    entorhinal_raw_z = as.numeric(scale(entorhinal_avg)),
    amygdala_raw_z   = as.numeric(scale(amygdala_avg)),
    etiv_z           = as.numeric(scale(etiv)),
    age_c            = baseline_age - mean(baseline_age, na.rm = TRUE),
    death_time       = AgeatDeath - baseline_age,   # years from baseline CDR to death (NA if alive/unknown)
    BMI_c            = BMI - mean(BMI, na.rm = TRUE)
  )

stopifnot(!anyDuplicated(base$OASISID), nrow(base) == length(ids_final))

# Primary covariate set. Depression is dropped in GDS-stratified models.
BASE_COVARS <- c("age_c", "sex_factor", "race_factor", "educ_years",
                 "apoe_e4_carrier", "gds_any")

# Missing covariate data (complete-case analysis) -> Table 1 footnote
base %>%
  summarise(across(all_of(c(BASE_COVARS, "entorhinal_z", "amygdala_z",
                            "ht_binary", "hypercho_binary", "diabetes_binary",
                            "smoking_ever", "BMI_c")), ~ sum(is.na(.x)))) %>%
  pivot_longer(everything(), names_to = "variable", values_to = "n_missing") %>%
  mutate(pct_missing = round(100 * n_missing / nrow(base), 1)) %>%
  kable(caption = "Missing baseline covariate data in the analytic sample. Models are complete-case on the six core covariates, so each model uses slightly fewer participants than the analytic sample. Complete-case analysis is valid only if missingness is unrelated to the outcome given the covariates; counts are small here. Cardiometabolic variables are prepared but not used in the current analyses.")

## 2.6 Longitudinal data: CDR visits (conversion) and MMSE visits (GEE) --------

join_base <- function(d) {
  d %>%
    inner_join(base %>% select(-any_of(c("MMSE", "CDRSUM", "CDRTOT", "age", "day"))),
               by = "OASISID") %>%
    filter(day >= base_day) %>%
    mutate(time_years = (day - base_day) / 365.25) %>%
    arrange(OASISID, day) %>%
    group_by(OASISID) %>%
    mutate(wave = row_number(), n_visits = n()) %>%
    ungroup()
}

# --- CDR visits: used for time to conversion (Cox, IPCW) ---
df_cdr_long <- join_base(filter(cdr, !is.na(CDRSUM)))

surv_dat <- df_cdr_long %>%
  filter(time_years > 0, !is.na(CDRTOT)) %>%
  mutate(ev = is_event(CDRTOT)) %>%
  group_by(OASISID) %>%
  summarise(
    event = as.integer(any(ev)),
    time  = if (any(ev)) min(time_years[ev]) else max(time_years),
    # interval (left, right] containing the true conversion time (for interval censoring)
    int_left  = if (any(ev)) {
                  x <- time_years[!ev & time_years < min(time_years[ev])]
                  if (length(x)) max(x) else 0
                } else max(time_years),
    int_right = if (any(ev)) min(time_years[ev]) else Inf,
    .groups = "drop"
  )

surv_df <- base %>% inner_join(surv_dat, by = "OASISID")

# --- MMSE visits: used for the GEE (outcome = MMSE; needs >= 1 follow-up MMSE) ---
df_long <- join_base(filter(cdr, !is.na(MMSE))) %>%
  group_by(OASISID) %>%
  filter(any(day > base_day)) %>%
  ungroup() %>%
  left_join(surv_dat %>% select(OASISID, converted = event), by = "OASISID") %>%
  mutate(converted = coalesce(converted, 0L))

cat("Participants in GEE sample (MMSE visits):", n_distinct(df_long$OASISID),
    "| MMSE observations:", nrow(df_long), "\n")
cat("Participants in Cox sample (CDR visits):", nrow(surv_df),
    "| conversions:", sum(surv_df$event), "\n")

# 3. Descriptive analyses --------

person_fu <- df_cdr_long %>%
  group_by(OASISID) %>%
  summarise(n_visits = n(), followup_years = max(time_years),
            last_CDRSUM = last(CDRSUM), .groups = "drop")
person_mmse <- df_long %>%
  group_by(OASISID) %>%
  summarise(n_mmse_visits = n(), last_MMSE = last(MMSE), .groups = "drop")

# Missing GDS gets its own column so the Overall column and the strata add up
tab1_dat <- base %>%
  left_join(person_fu, by = "OASISID") %>%
  left_join(person_mmse, by = "OASISID") %>%
  left_join(surv_dat %>% select(OASISID, converted = event), by = "OASISID") %>%
  mutate(
    gds_group = factor(case_when(is.na(gds_any) ~ "GDS missing",
                                 gds_any == "None" ~ "GDS = 0",
                                 TRUE ~ "GDS >= 1"),
                       levels = c("GDS = 0", "GDS >= 1", "GDS missing")),
    converted = factor(converted, 0:1, c("No", "Yes")),
    entorhinal_norm_x1000 = entorhinal_norm * 1000,
    amygdala_norm_x1000   = amygdala_norm * 1000
  ) %>%
  select(gds_group, baseline_age, sex_factor, race_factor, educ_years, apoe_e4_carrier,
         gds_total, baseline_MMSE, baseline_CDRSUM,
         entorhinal_norm_x1000, amygdala_norm_x1000, etiv, mri_gap_days,
         n_visits, followup_years, last_CDRSUM, n_mmse_visits, last_MMSE, converted,
         ht_binary, hypercho_binary, diabetes_binary, smoking_ever, BMI)

skewed <- c("gds_total", "baseline_MMSE", "baseline_CDRSUM", "n_visits",
            "followup_years", "last_CDRSUM", "mri_gap_days", "n_mmse_visits", "last_MMSE")

table1 <- tab1_dat %>%
  tbl_summary(
    by = gds_group,
    # force numeric scores to be summarised as continuous (few distinct values otherwise
    # makes gtsummary treat them as categories)
    type = list(all_of(c("baseline_MMSE", "baseline_CDRSUM", "last_CDRSUM", "last_MMSE",
                         "gds_total", "n_visits", "n_mmse_visits")) ~ "continuous"),
    statistic = list(
      all_continuous()  ~ "{mean} ({sd})",
      all_of(skewed)    ~ "{median} ({p25}, {p75})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    missing = "ifany"
  ) %>%
  add_overall() %>%
  modify_caption("**Table 1. Baseline characteristics by baseline depressive symptoms (GDS).** This table describes the single analytic sample used for every analysis. Mean (SD), median (Q1, Q3) for skewed variables, or n (%). No significance tests are shown: groups are described, not compared. Missing values for other variables appear as 'Unknown'.")
table1

# MMSE distribution at baseline (baseline visit) vs follow-up
df_long %>%
  mutate(period = if_else(day == base_day, "Baseline", "Follow-up")) %>%
  group_by(period) %>%
  summarise(n_obs = n(), mean = mean(MMSE), sd = sd(MMSE),
            median = median(MMSE), p25 = quantile(MMSE, .25),
            p75 = quantile(MMSE, .75), min = min(MMSE),
            pct_30 = 100 * mean(MMSE == 30), pct_29plus = 100 * mean(MMSE >= 29),
            .groups = "drop") %>%
  kable(digits = 2, caption = "MMSE distribution at baseline (the baseline visit) and follow-up. MMSE is bounded at 30 and left-skewed.")

ggplot(df_long, aes(MMSE)) + geom_histogram(binwidth = 1) +
  facet_wrap(~ if_else(day == base_day, "Baseline", "Follow-up"), scales = "free_y") +
  theme_minimal()

## 3.1 Additional descriptive tables (with 95% confidence intervals) --------

# Helper functions used here and in the supplementary tables (Section 10A): exact (Clopper-Pearson)
# confidence
# intervals for proportions, and t-based confidence intervals for means.

ci_prop <- function(x, n) {
  if (is.na(n) || n == 0) return(c(NA_real_, NA_real_))
  as.numeric(binom.test(x, n)$conf.int)
}
prop_row <- function(label, x, n) {
  ci <- ci_prop(x, n)
  tibble(quantity = label, x = as.integer(x), n = as.integer(n),
         pct = 100 * x / n, lcl = 100 * ci[1], ucl = 100 * ci[2])
}
summ_cont <- function(x) {
  x <- x[!is.na(x)]; n <- length(x); m <- mean(x); se <- sd(x) / sqrt(n)
  tibble(n = n, mean = m, lcl = m - qt(.975, n - 1) * se, ucl = m + qt(.975, n - 1) * se,
         sd = sd(x), median = median(x), q1 = unname(quantile(x, .25)), q3 = unname(quantile(x, .75)),
         min = min(x), max = max(x))
}

# Categorical variables: n, percent and exact 95% CI
cat_vars <- c("sex_factor", "race_factor", "apoe_e4_carrier", "gds_group", "converted",
              "ht_binary", "hypercho_binary", "diabetes_binary", "smoking_ever")
cat_tab <- map_dfr(cat_vars, function(v) {
  tt <- table(tab1_dat[[v]], useNA = "no")
  map_dfr(names(tt), function(lv) prop_row(paste0(v, ": ", lv), as.integer(tt[[lv]]), sum(tt)))
})
kable(cat_tab %>% mutate(across(c(pct, lcl, ucl), ~ round(.x, 1))),
      caption = "Categorical baseline characteristics of the analytic sample: n, percent and exact (Clopper-Pearson) 95% CI among participants with non-missing data.")

# Continuous variables: n, mean with t-based 95% CI, SD, median, IQR, range
cont_vars <- c("baseline_age", "educ_years", "gds_total", "baseline_MMSE", "baseline_CDRSUM",
               "entorhinal_norm_x1000", "amygdala_norm_x1000", "etiv", "mri_gap_days", "BMI")
cont_tab <- map_dfr(cont_vars, function(v) bind_cols(variable = v, summ_cont(tab1_dat[[v]])))
kable(cont_tab, digits = 2, caption = "Continuous baseline characteristics: n, mean with t-based 95% CI, SD, median, interquartile range (q1, q3) and range. Skewed variables (e.g. GDS) are better summarised by median and IQR; the confidence interval refers to the mean.")

# Data availability per participant (counts of assessments)
n_gds <- gds %>% filter(!is.na(gds_total), OASISID %in% base$OASISID) %>% count(OASISID)
n_scan <- mri_valid %>%
  inner_join(base %>% select(OASISID, mri_day_base = mri_day), by = "OASISID") %>%
  filter(mri_day >= mri_day_base) %>% count(OASISID)
avail_tab <- bind_rows(
  bind_cols(quantity = "CDR assessments per participant", summ_cont(tab1_dat$n_visits)),
  bind_cols(quantity = "MMSE observations per participant", summ_cont(tab1_dat$n_mmse_visits)),
  bind_cols(quantity = "Years of CDR follow-up", summ_cont(tab1_dat$followup_years)),
  bind_cols(quantity = "GDS assessments per participant", summ_cont(n_gds$n)),
  bind_cols(quantity = "MRI scans per participant (from baseline scan)", summ_cont(n_scan$n)))
kable(avail_tab, digits = 2, caption = "Data available per participant: number of CDR, MMSE, GDS and MRI assessments and years of CDR follow-up (mean with t-based 95% CI, SD, median, IQR, range).")

# Baseline characteristics by conversion status
table_conv <- tab1_dat %>%
  select(-gds_group) %>%
  tbl_summary(
    by = converted,
    type = list(all_of(c("baseline_MMSE", "baseline_CDRSUM", "last_CDRSUM", "last_MMSE",
                         "gds_total", "n_visits", "n_mmse_visits")) ~ "continuous"),
    statistic = list(all_continuous() ~ "{mean} ({sd})",
                     all_of(skewed) ~ "{median} ({p25}, {p75})",
                     all_categorical() ~ "{n} ({p}%)"),
    missing = "ifany") %>%
  add_overall() %>%
  modify_caption("**Baseline characteristics by conversion status.** Mean (SD), median (Q1, Q3) for skewed variables, or n (%). Descriptive only; no significance tests.")
table_conv

## 3.2 Severity reached on follow-up (what "conversion" means in this sample) --------

# The conversion outcome is a global CDR of 0.5 or higher. This table shows how severe participants'
# follow-up CDR
# ratings became, so readers can see that most conversions are to the very mild range and that
# progression to CDR >= 1
# (mild dementia) is too infrequent to analyse separately.

cdr_fu <- df_cdr_long %>%
  filter(time_years > 0, !is.na(CDRTOT)) %>%
  group_by(OASISID) %>%
  summarise(max_cdr = max(CDRTOT),
            t_05 = if (any(CDRTOT >= 0.5)) min(time_years[CDRTOT >= 0.5]) else NA_real_,
            t_1  = if (any(CDRTOT >= 1))   min(time_years[CDRTOT >= 1])   else NA_real_,
            .groups = "drop")
n_cdr <- nrow(cdr_fu)
n_conv <- sum(cdr_fu$max_cdr >= 0.5)

cdr_levels <- bind_rows(
  prop_row("Highest follow-up CDR = 0 (never converted)", sum(cdr_fu$max_cdr == 0), n_cdr),
  prop_row("Highest follow-up CDR = 0.5", sum(cdr_fu$max_cdr == 0.5), n_cdr),
  prop_row("Highest follow-up CDR = 1", sum(cdr_fu$max_cdr == 1), n_cdr),
  prop_row("Highest follow-up CDR = 2", sum(cdr_fu$max_cdr == 2), n_cdr),
  prop_row("Highest follow-up CDR = 3", sum(cdr_fu$max_cdr == 3), n_cdr),
  prop_row("Reached CDR >= 0.5 (the conversion outcome)", n_conv, n_cdr),
  prop_row("Reached CDR >= 1", sum(cdr_fu$max_cdr >= 1), n_cdr),
  prop_row("Reached CDR >= 2", sum(cdr_fu$max_cdr >= 2), n_cdr),
  prop_row("Among converters: highest CDR stayed at 0.5", sum(cdr_fu$max_cdr == 0.5), n_conv),
  prop_row("Among converters: went on to CDR >= 1", sum(cdr_fu$max_cdr >= 1), n_conv))
kable(cdr_levels %>% mutate(across(c(pct, lcl, ucl), ~ round(.x, 1))),
      caption = "Highest global CDR reached during follow-up in the analytic sample (x = participants, n = denominator, exact 95% CI).")

cdr_fu %>%
  summarise(
    median_years_to_first_CDR_ge_0.5 = median(t_05, na.rm = TRUE),
    q1_05 = quantile(t_05, .25, na.rm = TRUE), q3_05 = quantile(t_05, .75, na.rm = TRUE),
    median_years_to_first_CDR_ge_1 = median(t_1, na.rm = TRUE),
    q1_1 = quantile(t_1, .25, na.rm = TRUE), q3_1 = quantile(t_1, .75, na.rm = TRUE)) %>%
  kable(digits = 1, caption = "Median (and interquartile range) years from baseline to the first follow-up CDR of at least 0.5 and at least 1, among participants who reached each level.")

# 4. Model helpers --------

vols       <- c("entorhinal_z", "amygdala_z")
dep_groups <- c("Full sample", "GDS = 0", "GDS >= 1")

# ---- Subgroup selection and covariates to omit when stratifying ----
get_group_data <- function(df, group) {
  switch(group,
    "Full sample"         = df,
    "GDS = 0"             = filter(df, gds_any == "None"),
    "GDS >= 1"            = filter(df, gds_any == "Any"),
    "GDS 1-2"             = filter(df, gds_total >= 1, gds_total <= 2),
    "GDS >= 3"            = filter(df, gds_total >= 3),
    stop("Unknown group: ", group))
}
omit_for <- function(group) {
  switch(group,
    "GDS = 0" = , "GDS >= 1" = , "GDS 1-2" = , "GDS >= 3" = "gds_any",
    character(0))
}

# ---- Core GEE fit (geepack) ----
# QIC() re-evaluates the model call, so it is computed here, where `dat` and `f` exist.
fit_gee <- function(f, data, corstr = "independence", weight_col = NULL,
                    family = gaussian(), qic = FALSE) {
  vars <- unique(c(all.vars(f), "OASISID", "wave", weight_col))
  dat <- data %>%
    select(all_of(vars)) %>%
    drop_na() %>%
    arrange(OASISID, wave) %>%
    mutate(gee_id = as.integer(factor(OASISID)))
  if (!is.null(weight_col)) dat$ipw_w <- dat[[weight_col]]

  fit <- if (is.null(weight_col)) {
    geeglm(f, data = dat, id = gee_id, waves = wave, family = family, corstr = corstr)
  } else {
    geeglm(f, data = dat, id = gee_id, waves = wave, family = family, corstr = corstr,
           weights = ipw_w)
  }
  list(fit = fit, n_id = n_distinct(dat$OASISID), n_obs = nrow(dat),
       qic = if (qic) QIC(fit) else NULL)
}

# ---- E[outcome] = b0 + b1*Vol + b2*Time + b3*Vol:Time + covariates ----
gee_vol_time <- function(data, vol, covars, quad = FALSE, weight_col = NULL,
                         corstr = "independence") {
  rhs <- sprintf("%s * time_years", vol)
  if (quad) rhs <- c(rhs, "I(time_years^2)", sprintf("%s:I(time_years^2)", vol))
  f <- as.formula(paste(OUTCOME, "~", paste(c(rhs, covars), collapse = " + ")))
  r <- fit_gee(f, data, corstr, weight_col)
  broom::tidy(r$fit, conf.int = TRUE) %>% mutate(n_id = r$n_id, n_obs = r$n_obs)
}

# ---- Run across regions x groups ----
run_gee_grid <- function(df, vols, groups, label, extra_covars = NULL, quad = FALSE,
                         weight_col = NULL) {
  expand_grid(vol = vols, group = groups) %>%
    mutate(res = map2(vol, group, \(v, g) {
      gee_vol_time(get_group_data(df, g), v,
                   c(setdiff(BASE_COVARS, omit_for(g)), extra_covars),
                   quad = quad, weight_col = weight_col)
    })) %>%
    unnest(res) %>%
    mutate(region = sub("_.*$", "", vol), analysis = label, .before = 1)
}

key_rows <- function(tab) tab %>%
  filter(str_detect(term, ":time_years$|:I\\(time_years\\^2\\)$"))

show_gee <- function(tab, caption) {
  tab %>%
    transmute(region, group, term, n_id, n_obs,
              estimate = round(estimate, 4), conf.low = round(conf.low, 4),
              conf.high = round(conf.high, 4), p = p_txt(p.value),
              across(any_of("q_fdr"), ~ p_txt(.x))) %>%
    kable(caption = caption)
}

# ---------------------------------------------------------------------------
# Attendance (dropout) models and inverse-probability weights
#   Denominator model: P(attend next visit | prior outcome, time, covariates, volumes)
#   Numerator model  : P(attend next visit | time, covariates)       (for stabilization)
#   w_ij = prod_{k<j} p_num_k / p_den_k       (visit j weight; baseline weight = 1)
# ---------------------------------------------------------------------------
WEIGHT_COLS <- c("ipw_raw", "ipw_trunc", "sw_raw", "sw_trunc")

fit_attendance <- function(rows) {
  den_vars <- c("prev_outcome", "time_years", BASE_COVARS, "entorhinal_z", "amygdala_z")
  num_vars <- c("time_years", BASE_COVARS)
  dat <- rows %>%
    drop_na(all_of(c("attend_next", den_vars))) %>%
    mutate(gee_id = as.integer(factor(OASISID))) %>%
    arrange(gee_id, wave)
  den_f <- as.formula(paste("attend_next ~", paste(den_vars, collapse = " + ")))
  num_f <- as.formula(paste("attend_next ~", paste(num_vars, collapse = " + ")))
  den_fit <- geeglm(den_f, data = dat, id = gee_id, family = binomial("logit"),
                    corstr = "independence")
  num_fit <- geeglm(num_f, data = dat, id = gee_id, family = binomial("logit"),
                    corstr = "independence")
  dat$p_den <- as.numeric(fitted(den_fit))
  dat$p_num <- as.numeric(fitted(num_fit))
  list(dat = dat, den_fit = den_fit, num_fit = num_fit)
}

# Visit-level weights for the MMSE GEE
make_ipw <- function(dat, admin_years = ADMIN_YEARS) {
  v <- dat %>%
    arrange(OASISID, wave) %>%
    mutate(
      is_last        = wave == n_visits,
      death_gap      = death_time - time_years,
      # last visit shortly before death: terminal event, not dropout
      death_terminal = is_last & !is.na(death_gap) & death_gap <= DEATH_WINDOW_YEARS,
      # last visit after `admin_years` of follow-up: treated as administrative end
      admin_end      = is_last & time_years >= admin_years,
      at_risk        = !(death_terminal | admin_end),   # row informs the attendance model
      attend_next    = as.integer(!is_last),
      prev_outcome    = MMSE
    )

  counts <- v %>% filter(is_last) %>%
    summarise(last_visits = n(),
              n_death_terminal = sum(death_terminal),
              n_admin_end      = sum(admin_end & !death_terminal),
              n_dropout        = sum(at_risk))

  fit <- fit_attendance(filter(v, at_risk))

  v <- v %>%
    left_join(select(fit$dat, OASISID, wave, p_den, p_num), by = c("OASISID", "wave")) %>%
    group_by(OASISID) %>%
    arrange(wave, .by_group = TRUE) %>%
    mutate(ipw_raw = 1 / cumprod(lag(p_den, default = 1)),
           sw_raw  = cumprod(lag(p_num, default = 1)) / cumprod(lag(p_den, default = 1))) %>%
    ungroup() %>%
    mutate(ipw_trunc = pmin(ipw_raw, quantile(ipw_raw, IPW_TRUNC, na.rm = TRUE)),
           sw_trunc  = pmin(sw_raw,  quantile(sw_raw,  IPW_TRUNC, na.rm = TRUE)))

  list(w = select(v, OASISID, wave, all_of(WEIGHT_COLS)), fit = fit, counts = counts,
       n_at_risk = nrow(fit$dat), n_dropout = sum(fit$dat$attend_next == 0))
}

attach_weights <- function(dat, w) {
  dat %>% select(-any_of(WEIGHT_COLS)) %>% left_join(w, by = c("OASISID", "wave"))
}

# Kish effective sample size
ess <- function(w) { w <- w[!is.na(w)]; sum(w)^2 / sum(w^2) }

# ---- Cox model for one region ----
fit_cox <- function(data, vol, covars) {
  na_row <- tibble(n = NA_integer_, events = NA_integer_, n_params = NA_integer_,
                   epv = NA_real_, HR = NA_real_, conf.low = NA_real_,
                   conf.high = NA_real_, p.value = NA_real_,
                   ph_p_vol = NA_real_, ph_p_global = NA_real_, exploratory = NA)
  tryCatch({
    dat <- data %>% select(OASISID, time, event, all_of(c(vol, covars))) %>% drop_na()
    f   <- as.formula(paste("Surv(time, event) ~", paste(c(vol, covars), collapse = " + ")))
    fit <- coxph(f, data = dat, model = TRUE, x = TRUE)
    zph <- tryCatch(cox.zph(fit, transform = "km", terms = TRUE), error = function(e) NULL)

    sm  <- summary(fit)
    n_params <- length(coef(fit))
    row <- tibble(
      n = fit$n, events = fit$nevent, n_params = n_params,
      epv = fit$nevent / n_params,
      HR = unname(sm$conf.int[vol, "exp(coef)"]),
      conf.low  = unname(sm$conf.int[vol, "lower .95"]),
      conf.high = unname(sm$conf.int[vol, "upper .95"]),
      p.value   = unname(sm$coefficients[vol, "Pr(>|z|)"]),
      ph_p_vol    = if (!is.null(zph)) unname(zph$table[vol, "p"]) else NA_real_,
      ph_p_global = if (!is.null(zph)) unname(zph$table["GLOBAL", "p"]) else NA_real_,
      exploratory = (fit$nevent / n_params) < MIN_EPV
    )
    list(row = row, fit = fit, zph = zph)
  }, error = function(e) {
    message("Cox model failed (", vol, "): ", conditionMessage(e))
    list(row = na_row, fit = NULL, zph = NULL)
  })
}

run_cox_grid <- function(df, vols, groups, label) {
  g <- expand_grid(vol = vols, group = groups)
  res <- map2(g$vol, g$group, \(v, gr) {
    fit_cox(get_group_data(df, gr), v, setdiff(BASE_COVARS, omit_for(gr)))
  })
  tab <- bind_cols(g, map_dfr(res, \(x) x$row)) %>%
    mutate(region = sub("_.*$", "", vol), analysis = label, .before = 1)
  list(tab = tab, objs = setNames(res, paste(g$vol, g$group, sep = " | ")))
}

show_cox <- function(tab, caption) {
  tab %>%
    transmute(region, group, n, events, EPV = round(epv, 1),
              HR = round(HR, 3), conf.low = round(conf.low, 3),
              conf.high = round(conf.high, 3), p = p_txt(p.value),
              across(any_of("q_fdr"), ~ p_txt(.x)),
              PH_p_volume = p_txt(ph_p_vol), PH_p_global = p_txt(ph_p_global),
              exploratory = ifelse(exploratory, "yes (EPV < threshold)", "no")) %>%
    kable(caption = caption)
}

# ---- Inverse-probability-of-censoring weights (IPCW) for the Cox sensitivity analysis ----
# Counting-process data: one interval (t_j, t_{j+1}] per event-free visit. "Censoring" is
# not attending the next visit before conversion. Interval j is weighted by
# prod_{k<=j} p_num_k / p_den_k, the (stabilized) inverse probability of having been
# followed through the end of the interval.
build_ipcw <- function(dat, admin_years = ADMIN_YEARS) {
  v <- dat %>%
    filter(!is.na(CDRTOT)) %>%
    arrange(OASISID, day) %>%
    group_by(OASISID) %>%
    mutate(k = row_number(), n_k = n(),
           ev = is_event(CDRTOT),
           first_ev = if (any(ev)) as.numeric(min(k[ev])) else Inf,
           stop = lead(time_years),
           event = as.integer(is.finite(first_ev) & (k + 1 == first_ev))) %>%
    ungroup() %>%
    filter(k < first_ev) %>%                       # event-free visits only
    mutate(
      wave           = k,
      is_last        = k == n_k,
      death_gap      = death_time - time_years,
      death_terminal = is_last & !is.na(death_gap) & death_gap <= DEATH_WINDOW_YEARS,
      admin_end      = is_last & time_years >= admin_years,
      at_risk        = !(death_terminal | admin_end),
      attend_next    = as.integer(!is_last),         # converters always have a next (event) visit
      prev_outcome    = CDRSUM
    )

  fit <- fit_attendance(filter(v, at_risk))

  iv <- v %>%
    left_join(select(fit$dat, OASISID, wave, p_den, p_num), by = c("OASISID", "wave")) %>%
    group_by(OASISID) %>%
    arrange(wave, .by_group = TRUE) %>%
    mutate(ipcw_raw    = 1 / cumprod(p_den),
           ipcw_sw_raw = cumprod(p_num) / cumprod(p_den)) %>%
    ungroup() %>%
    filter(!is.na(stop), stop > time_years) %>%
    rename(start = time_years) %>%
    mutate(ipcw_trunc    = pmin(ipcw_raw,    quantile(ipcw_raw,    IPW_TRUNC, na.rm = TRUE)),
           ipcw_sw_trunc = pmin(ipcw_sw_raw, quantile(ipcw_sw_raw, IPW_TRUNC, na.rm = TRUE)))

  list(data = iv, fit = fit)
}

fit_cox_ipcw <- function(data, vol, covars, wcol = "ipcw_sw_trunc") {
  tryCatch({
    dat <- data %>%
      select(OASISID, start, stop, event, all_of(c(vol, covars, wcol))) %>%
      drop_na()
    dat$w <- dat[[wcol]]
    f <- as.formula(paste("Surv(start, stop, event) ~",
                          paste(c(vol, covars), collapse = " + "), "+ cluster(OASISID)"))
    fit <- coxph(f, data = dat, weights = w)
    sm <- summary(fit)
    tibble(n = n_distinct(dat$OASISID), events = sum(dat$event),
           HR = unname(sm$conf.int[vol, "exp(coef)"]),
           conf.low  = unname(sm$conf.int[vol, "lower .95"]),
           conf.high = unname(sm$conf.int[vol, "upper .95"]),
           p.value   = unname(sm$coefficients[vol, "Pr(>|z|)"]))
  }, error = function(e) {
    message("IPCW Cox failed (", vol, "): ", conditionMessage(e))
    tibble(n = NA_integer_, events = NA_integer_, HR = NA_real_,
           conf.low = NA_real_, conf.high = NA_real_, p.value = NA_real_)
  })
}

# 5. Missing data and loss to follow-up --------

# MMSE is missing at a growing share of later visits and follow-up ends for many participants, so
# the GEE needs a missing-data strategy. The prespecified checks below evaluate how missingness
# behaves and generate the weights used in the primary inverse-probability-weighted (IPW) GEE.
# Section 5.6 states why weighted GEE is the primary analysis and unweighted GEE a sensitivity
# analysis.

## 5.1 (a) Person-level logistic model of dropout --------

# Every participant in the GEE sample has at least one follow-up MMSE, so person-level "dropout" is
# defined as having fewer than `DROPOUT_MIN_FU_VISITS` follow-up MMSE assessments.

gee_people <- df_long %>%
  group_by(OASISID) %>%
  summarise(n_mmse_followup = sum(day > base_day), .groups = "drop")

dropout_dat <- base %>%
  inner_join(gee_people, by = "OASISID") %>%
  mutate(dropout = as.integer(n_mmse_followup < DROPOUT_MIN_FU_VISITS))

cat("Dropouts:", sum(dropout_dat$dropout), "of", nrow(dropout_dat), "\n")

# Baseline CDRSUM is ~constant (0) among CDRTOT = 0 participants, so it is only included
# when it has enough variation; baseline MMSE is the main baseline-cognition term.
pred_person <- c("baseline_MMSE",
                 if (sum(base$baseline_CDRSUM > 0, na.rm = TRUE) >= 10) "baseline_CDRSUM",
                 BASE_COVARS, "entorhinal_z", "amygdala_z")

drop_fit <- glm(as.formula(paste("dropout ~", paste(pred_person, collapse = " + "))),
                data = dropout_dat, family = binomial)

drop_or <- broom::tidy(drop_fit, exponentiate = TRUE, conf.int = TRUE, conf.method = "wald")
kable(drop_or %>% mutate(across(where(is.numeric), ~ round(.x, 3))),
      caption = "Person-level dropout model (odds ratios, Wald CIs). Dependence on baseline variables included in the model does not bias unweighted estimates, but the other region's volume is not in each model.")

drop_null <- glm(dropout ~ 1, data = drop_fit$model, family = binomial)
drop_lrt  <- anova(drop_null, drop_fit, test = "LRT")
drop_lrt

cat("Events per predictor parameter:",
    round(sum(drop_fit$y) / (length(coef(drop_fit)) - 1), 1),
    "(low values -> interpret cautiously)\n")

## 5.2 (b) Little's MCAR test on wide-format MMSE --------

# MMSE is placed in annual bins (observation nearest each year since baseline) and combined with
# fully observed baseline covariates (complete cases on those covariates only, so the test
# isolates missingness in the repeated outcome).

wide <- df_long %>%
  mutate(year_bin = round(time_years)) %>%
  filter(year_bin <= MAX_WIDE_YEAR) %>%
  group_by(OASISID, year_bin) %>%
  slice_min(abs(time_years - year_bin), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(OASISID, year_bin, MMSE) %>%
  pivot_wider(names_from = year_bin, values_from = MMSE,
              names_prefix = "MMSE_y", names_sort = TRUE)

wide_full <- base %>%
  filter(OASISID %in% df_long$OASISID) %>%
  transmute(OASISID, age_c, educ_years, entorhinal_z, amygdala_z,
            female   = as.numeric(sex_factor == "Female"),
            nonwhite = as.numeric(race_factor == "Non-white"),
            apoe4    = as.numeric(apoe_e4_carrier == "Carrier"),
            gds_any_num = as.numeric(gds_any == "Any")) %>%
  drop_na() %>%
  left_join(wide, by = "OASISID")

year_cols <- grep("^MMSE_y", names(wide_full), value = TRUE)
wide_full %>% summarise(across(all_of(year_cols), ~ round(100 * mean(!is.na(.x)), 1))) %>%
  pivot_longer(everything(), names_to = "annual_bin", values_to = "pct_observed") %>%
  kable(caption = "Percent of participants with an observed MMSE in each annual bin (years 0 to 5). Binning to the nearest year is approximate because visits are irregularly spaced, so Little's test on MMSE alone should be read with caution.")

mcar_dat <- wide_full %>% select(-OASISID)
mcar_dat <- mcar_dat[, vapply(mcar_dat, function(x) sd(x, na.rm = TRUE) > 0, logical(1))]

little <- tryCatch(naniar::mcar_test(mcar_dat), error = function(e) {
  message("Little's MCAR test failed: ", conditionMessage(e)); NULL })
cat("Little's test, MMSE + baseline covariates:\n"); print(little)

# Same test on the MMSE columns only: covariates (e.g. age) that predict dropout cannot
# drive this one, so it speaks more directly to dependence of missingness on the outcome.
little_outcome <- tryCatch(
  naniar::mcar_test(mcar_dat[, intersect(year_cols, names(mcar_dat)), drop = FALSE]),
  error = function(e) { message("Outcome-only Little's test failed: ", conditionMessage(e)); NULL })
cat("\nLittle's test, MMSE columns only:\n"); print(little_outcome)

# A significant result is evidence against MCAR. The test assumes multivariate normality
# (MMSE is bounded at 30 and left-skewed) and uneven visit timing blurs the annual bins,
# so the visit-level model below carries more weight than this test.

## 5.3 (c) Visit-level attendance model and the weights --------

# This model generates the weights used in the primary analysis. Its key test is whether the MMSE at
# the
# previous visit predicts having a next MMSE observation (MAR rather than MCAR).

# How the last visit is handled (see Notes): a last visit within `DEATH_WINDOW_YEARS` of
# death is not counted as dropout, and a last visit at or after `ADMIN_YEARS` of follow-up is
# treated as the administrative end of follow-up. Neither contributes a "no next visit" outcome.

ipw_primary <- make_ipw(df_long, ADMIN_YEARS)
df_long     <- attach_weights(df_long, ipw_primary$w)

kable(ipw_primary$counts,
      caption = paste0("Classification of participants' last visits (ADMIN_YEARS = ",
                       ADMIN_YEARS, ", DEATH_WINDOW_YEARS = ", DEATH_WINDOW_YEARS,
                       "). Of 688 last MMSE observations, 44 fall within the death window (not dropout), 384 are at or after ADMIN_YEARS of follow-up and are treated as the administrative end, and 260 are counted as dropout ('no next visit') in the attendance model. These are modelling assumptions because OASIS-3 has no calendar dates (see Figure S3 for sensitivity to them)."))
cat("Visits in attendance model:", ipw_primary$n_at_risk,
    "| 'no next visit' events:", ipw_primary$n_dropout, "\n")

visit_tab <- broom::tidy(ipw_primary$fit$den_fit, conf.int = TRUE, exponentiate = TRUE)
kable(visit_tab %>% mutate(across(where(is.numeric), ~ round(.x, 3))),
      caption = "Visit-level attendance model: odds of having a next MMSE observation (robust SEs). This model generates the weights for the primary analysis.")

p_prev <- visit_tab %>% filter(term == "prev_outcome") %>% pull(p.value)
cat("\nPrevious-visit MMSE -> next-visit attendance: p =", p_txt(p_prev), "\n")

## 5.4 Weight diagnostics (weights are used in the primary analysis) --------

diag_tab <- tibble(
  weight = c("Unstabilized (raw)", "Unstabilized (truncated)",
             "Stabilized (raw)", "Stabilized (truncated)"),
  col    = c("ipw_raw", "ipw_trunc", "sw_raw", "sw_trunc")
) %>%
  mutate(
    n_visits_weighted = map_int(col, ~ sum(!is.na(df_long[[.x]]))),
    mean   = map_dbl(col, ~ mean(df_long[[.x]], na.rm = TRUE)),
    median = map_dbl(col, ~ median(df_long[[.x]], na.rm = TRUE)),
    max    = map_dbl(col, ~ max(df_long[[.x]], na.rm = TRUE)),
    n_over_flag = map_int(col, ~ sum(df_long[[.x]] > WEIGHT_FLAG, na.rm = TRUE)),
    ess    = map_dbl(col, ~ ess(df_long[[.x]]))
  ) %>% select(-col)
kable(diag_tab, digits = 2,
      caption = paste0("Weight distributions (ESS = effective sample size; flag = weight > ",
                       WEIGHT_FLAG, ")."))

# Which visits / participants carry weights above the flag?
flagged <- df_long %>%
  filter(ipw_raw > WEIGHT_FLAG | sw_raw > WEIGHT_FLAG) %>%
  arrange(desc(ipw_raw)) %>%
  select(OASISID, wave, n_visits, time_years, MMSE, converted,
         ipw_raw, ipw_trunc, sw_raw, sw_trunc)

cat("Visits with a raw weight >", WEIGHT_FLAG, ":", nrow(flagged),
    "| participants:", n_distinct(flagged$OASISID), "\n")
if (nrow(flagged) > 0) {
  cat("Share of total unstabilized weight carried by those visits:",
      round(100 * sum(flagged$ipw_raw, na.rm = TRUE) / sum(df_long$ipw_raw, na.rm = TRUE), 1), "%\n")
  print(as.data.frame(head(flagged, 25)), digits = 3, row.names = FALSE)
}

## 5.5 Summary of evidence against MCAR --------

evidence <- tibble(
  check = c("(a) Person-level dropout model (omnibus LRT)",
            "(b) Little's MCAR test (MMSE + baseline covariates)",
            "(b') Little's MCAR test (MMSE only)",
            "(c) Visit-level model: previous-visit MMSE -> next-visit attendance"),
  targets = c("baseline covariates / volumes", "covariates + outcome", "outcome",
              "outcome (depends on last-visit definition)"),
  p_value = c(drop_lrt$`Pr(>Chi)`[2],
              if (!is.null(little)) little$p.value else NA_real_,
              if (!is.null(little_outcome)) little_outcome$p.value else NA_real_,
              p_prev)
) %>%
  mutate(p = p_txt(p_value),
         evidence_against_MCAR = case_when(is.na(p_value) ~ "not available",
                                           p_value < 0.05 ~ "yes", TRUE ~ "no"))
kable(evidence %>% select(-p_value),
      caption = "Checks of the missing-completely-at-random (MCAR) assumption. (a) and (b) can be driven by dependence of dropout on baseline variables (depressive symptoms, regional volumes) that unweighted GEE tolerates when they are in the model. (b') and (c) target dependence on the outcome: Little's test on MMSE alone assumes multivariate normality, which MMSE (bounded, left-skewed) only roughly satisfies, and the visit-level test (c) depends on how last observations are classified (Figure S3). Passing a check would not have proved MCAR, and none of these analyses can address dropout driven by unobserved decline (MNAR).")

## 5.6 Why weighted GEE is the primary analysis --------

# 1. What unweighted GEE requires. A GEE with an independence working correlation and robust
# (sandwich) standard errors estimates the marginal mean consistently when missing data are
# completely at random, and also when missingness depends only on covariates that are included in the
# mean model, provided that model is correctly specified (Liang & Zeger, 1986; Fitzmaurice, Laird, &
# Ware, 2011). It is biased when missingness depends on *previous outcomes*: the observed data are
# then
# a selected sample of the outcome distribution, which inverse-probability weighting corrects
# (Robins, Rotnitzky, & Zhao, 1995).

# 2. Why the missing data here need handling. MMSE is missing at an increasing share of later visits
# and follow-up
# ends
# for many participants. Missingness therefore depends strongly on time since baseline, and may depend
# on baseline variables (age, regional volume) and on earlier scores. Sections 5.1-5.5 test which of
# these hold. OASIS-3 provides no calendar dates, so the administrative end of follow-up and the end
# of
# MMSE collection cannot be distinguished from dropout (Section 8.3 shows how the results depend on
# how last observations are classified), and outcome-dependent missingness therefore cannot be
# excluded.

# 3. Why weighted GEE is primary. IPW-GEE is valid when missingness depends on the observed history
# (missing at random), including the previous MMSE score, covariates and baseline volumes, which
# unweighted GEE does not allow. No follow-up cut-off is imposed: late visits stay in the analysis
# and the weights reflect how likely they were to be observed. Weights are stabilized and truncated at
# the 99th percentile (Section 5.4 reports their distribution).

# 4. Unweighted comparison. Unweighted GEE is reported as a sensitivity analysis (Section 8.1).
# Comparing the two shows whether the conclusions depend on the missing-data handling;
# if they differ, the weighted estimates are preferred.

# 5. What this does not establish. Weights adjust only for *observed* variables. Missingness that
# depends on unobserved decline (MNAR) is not addressed by either analysis. Where MMSE is missing
# because a different instrument was used at later visits, this is plausibly unrelated to cognitive
# status, but that is an assumption. Sandwich standard errors ignore that the weights were estimated,
# which makes them conservative. Each region is modelled separately, so the other region's volume,
# which may also predict attendance, enters only through the weights.

# 6. Aim 2: Cognitive decline (H4: volume and MMSE slope; stabilized IPW-GEE) and extensions --------

## 6.1 Working correlation structure (QIC) --------

# Each region is modelled separately. Independence is the pre-specified structure; the comparison
# reports the values the Methods ask for (Pan, 2001).

qic_tab <- map_dfr(vols, function(v) {
  f <- as.formula(paste(OUTCOME, "~", v, "* time_years +", paste(BASE_COVARS, collapse = " + ")))
  map_dfr(c("independence", "exchangeable", "ar1"), function(cs) {
    q <- fit_gee(f, df_long, corstr = cs, qic = TRUE)$qic
    tibble(region = sub("_z$", "", v), corstr = cs,
           QIC = unname(q["QIC"]), QICu = unname(q["QICu"]), CIC = unname(q["CIC"]))
  })
})
kable(qic_tab, digits = 1, caption = "QIC by working correlation structure (unweighted models; lower = better). Independence has the lowest QIC for both regions (entorhinal 10451 vs 10477 exchangeable and 10493 AR(1); amygdala 10473 vs 10503 and 10532), supporting the pre-specified choice. Inference uses robust (sandwich) standard errors, which stay valid for the mean parameters even if the working structure is misspecified.")

## 6.2 H4 (prespecified; primary family): volume and MMSE slope, full sample and depression strata --------

# Primary family = 6 tests of beta3 (2 regions x 3 groups); Benjamini-Hochberg within the family.
# Higher MMSE is better, so H4 (lower volume predicts faster decline) corresponds to beta3 > 0.
# Weights are the stabilized, truncated weights from Section 5.3; inference uses robust (sandwich)
# standard errors.

primary_gee <- run_gee_grid(df_long, vols, dep_groups,
                            label = "Primary: stabilized IPW-GEE", weight_col = "sw_trunc")

primary_key <- key_rows(primary_gee) %>%
  mutate(q_fdr = p.adjust(p.value, method = "BH"))

primary_key %>%
  transmute(region, group, n_id, n_obs,
            beta3 = round(estimate, 4),
            ci = sprintf("%.4f, %.4f", conf.low, conf.high),
            p = p_txt(p.value), q_fdr = p_txt(q_fdr)) %>%
  kable(caption = "PRIMARY: stabilized IPW-GEE beta3 (change in annual MMSE slope per 1-SD higher baseline volume), BH-adjusted across the 6 tests of the primary family. Weights correct for missingness that depends on observed prior MMSE, covariates and baseline volumes (Section 5.6); they cannot address dropout driven by unobserved decline. Sandwich SEs ignore that the weights were estimated, which makes them conservative. Stratum-specific results are descriptive (see the interaction test).")

## 6.3 Supplementary: does depression modify the volume-decline association? (original H2; three-way interaction) --------

threeway <- map_dfr(vols, function(v) {
  f <- as.formula(paste(OUTCOME, "~", v, "* time_years * gds_any +",
                        paste(setdiff(BASE_COVARS, "gds_any"), collapse = " + ")))
  r <- fit_gee(f, df_long, weight_col = "sw_trunc")
  broom::tidy(r$fit, conf.int = TRUE) %>%
    mutate(region = sub("_z$", "", v), n_id = r$n_id, n_obs = r$n_obs, .before = 1)
}) %>%
  filter(str_detect(term, ":time_years:gds_any"))

kable(threeway %>% select(region, term, estimate, conf.low, conf.high, statistic, p.value, n_id),
      digits = 4, caption = "Three-way interaction (volume x time x depressive symptoms, weighted): difference in beta3 between GDS >= 1 and GDS = 0.")

## 6.4 Supplementary: alternative codings of depressive symptoms as a modifier (exploratory) --------

# The prespecified split (GDS = 0 vs >= 1) treats a score of 1, which is within the normal range, as
# "depressive symptoms", and few participants have high scores (see the counts below). This section
# therefore examines the
# depression interaction in two other ways: (a) GDS as a continuous score, which uses all the
# information
# and needs no cutoff; and (b) an ordinal coding (0, 1-2, >= 3) with a trend test and stratified
# estimates.
# Both are exploratory and unadjusted for multiplicity; the
# prespecified analysis is the 0 vs >= 1 stratification in Sections 6.2 and 6.3.

add_gds_codes <- function(d) {
  d %>% mutate(gds_ord = case_when(gds_total == 0 ~ 0, gds_total <= 2 ~ 1, gds_total >= 3 ~ 2))
}
df_alt   <- add_gds_codes(df_long)
surv_alt <- add_gds_codes(surv_df)

# How many participants (and conversions) fall in each category?
gds_counts <- surv_alt %>%
  filter(!is.na(gds_total)) %>%
  mutate(category = case_when(gds_total == 0 ~ "0", gds_total <= 2 ~ "1-2",
                              gds_total <= 4 ~ "3-4", TRUE ~ "5+")) %>%
  group_by(category) %>%
  summarise(participants = n(), conversions = sum(event), .groups = "drop")
kable(gds_counts, caption = "Participants and conversions by baseline GDS score (0, 1-2, 3-4, 5 or more); a score of 1 or 2 is within the normal range.")

### GEE: does the volume-by-time association change with depressive symptoms? --------

gee_codings <- tibble(
  gvar  = c("gds_total", "gds_ord"),
  label = c("Continuous (per 1 GDS point)", "Ordinal trend (0 / 1-2 / >=3)"))

gee_gds_int <- function(v, gvar, label) {
  covars <- setdiff(BASE_COVARS, "gds_any")
  f <- as.formula(paste(OUTCOME, "~", v, "* time_years *", gvar, "+",
                        paste(covars, collapse = " + ")))
  r <- fit_gee(f, df_alt, weight_col = "sw_trunc")
  int_term <- paste0(v, ":time_years:", gvar)
  broom::tidy(r$fit, conf.int = TRUE) %>%
    filter(term == int_term) %>%
    mutate(region = sub("_z$", "", v), coding = label, n_id = r$n_id, .before = 1)
}

gds_gee_int <- map_dfr(vols, function(v) {
  map_dfr(seq_len(nrow(gee_codings)),
          function(i) gee_gds_int(v, gee_codings$gvar[i], gee_codings$label[i]))
})
gds_gee_int %>%
  transmute(region, coding, n_id, change_in_beta3_per_unit = estimate,
            conf.low, conf.high, p = p_txt(p.value)) %>%
  kable(digits = 4, caption = "Weighted GEE: change in beta3 (volume x time) per unit of the depression variable, from pooled models with the three-way interaction (volume x time x depression). Units: one GDS point or one step on the 0 / 1-2 / >=3 scale. Exploratory; not multiplicity-adjusted.")

# beta3 at chosen GDS scores from the continuous model (linear combination, robust covariance)
beta3_by_gds <- function(v, at = 0:8) {
  covars <- setdiff(BASE_COVARS, "gds_any")
  f <- as.formula(paste(OUTCOME, "~", v, "* time_years * gds_total +",
                        paste(covars, collapse = " + ")))
  fit <- fit_gee(f, df_alt, weight_col = "sw_trunc")$fit
  b <- coef(fit); V <- fit$geese$vbeta
  t1 <- paste0(v, ":time_years"); t2 <- paste0(v, ":time_years:gds_total")
  map_dfr(at, function(g) {
    L <- setNames(rep(0, length(b)), names(b))
    L[t1] <- 1; L[t2] <- g
    est <- sum(L * b); se <- sqrt(drop(t(L) %*% V %*% L))
    tibble(region = sub("_z$", "", v), gds = g, beta3 = est,
           lcl = est - 1.96 * se, ucl = est + 1.96 * se)
  })
}
gds_curve <- map_dfr(vols, beta3_by_gds)

gds_curve %>% filter(gds %in% c(0, 2, 5)) %>%
  kable(digits = 4, caption = "Weighted GEE: beta3 implied by the continuous-GDS model at GDS scores of 0, 2 and 5 (95% CI). The full curve is in Figure S7.")

### GEE: stratified by three GDS categories --------

gds3_groups <- c("GDS = 0", "GDS 1-2", "GDS >= 3")
gds3_gee <- run_gee_grid(df_long, vols, gds3_groups,
                         label = "GDS in 3 categories (weighted)", weight_col = "sw_trunc")
show_gee(key_rows(gds3_gee), "Weighted GEE beta3 (volume x time) by three GDS categories (0, 1-2, >= 3), each model omitting the depression covariate. There is no monotone gradient: for both regions the middle category (1-2) has the smallest estimate (entorhinal 0.022, amygdala 0.014, both with intervals including 0), while GDS 0 and GDS >= 3 are larger (entorhinal 0.026 and 0.052; amygdala 0.046 and 0.036). Exploratory; not multiplicity-adjusted.")

### Cox: does the volume-hazard association change with depressive symptoms? --------

cox_gds_int <- function(v, gvar, label) {
  covars <- setdiff(BASE_COVARS, "gds_any")
  dat <- surv_alt %>% select(time, event, all_of(c(v, gvar, covars))) %>% drop_na()
  f <- as.formula(paste("Surv(time, event) ~", v, "*", gvar, "+", paste(covars, collapse = " + ")))
  fit <- coxph(f, data = dat)
  sm <- summary(fit)
  int_term <- paste0(v, ":", gvar)
  tibble(region = sub("_z$", "", v), coding = label, n = fit$n, events = fit$nevent,
         ratio_of_HRs = unname(sm$conf.int[int_term, "exp(coef)"]),
         conf.low  = unname(sm$conf.int[int_term, "lower .95"]),
         conf.high = unname(sm$conf.int[int_term, "upper .95"]),
         p = unname(sm$coefficients[int_term, "Pr(>|z|)"]))
}
gds_cox_int <- map_dfr(vols, function(v) {
  map_dfr(seq_len(nrow(gee_codings)),
          function(i) cox_gds_int(v, gee_codings$gvar[i], gee_codings$label[i]))
})
kable(gds_cox_int %>% mutate(p = p_txt(p)), digits = 3,
      caption = "Cox: ratio of hazard ratios per unit of the depression variable (the multiplicative change in the per-SD volume hazard ratio per GDS point, or per step on the ordinal scale). Exploratory; not multiplicity-adjusted.")

gds3_cox <- run_cox_grid(surv_df, vols, gds3_groups, label = "Cox, GDS in 3 categories")
show_cox(gds3_cox$tab, "Cox hazard ratio of conversion per 1-SD higher baseline volume by three GDS categories (0, 1-2, >= 3). The GDS = 0 and GDS >= 3 models are exploratory. Compare hazard ratios and intervals across categories rather than individual p-values. Not multiplicity-adjusted.")

## 6.5 Aim 2 (exploratory): latent trajectory classes of MMSE, and H5 (depression and the declining class) --------

# A growth mixture model asks whether participants fall into groups with different MMSE trajectories
# (for example a stable majority and a declining minority) and whether baseline volume predicts group
# membership. Rules fixed before looking at results: models with 1 to 4 classes; fixed effects of
# time (years) and age; random intercept and slope; class-specific mean intercept and slope; 30 random
# starting sets per model; the number of classes is the model with the lowest BIC among those with
# entropy >= 0.7 and no class smaller than 5% of participants (one class if none qualifies).
# This is a descriptive, exploratory analysis; it is not weighted, assumes missingness at random
# given the model, and uses a Gaussian model for a bounded, skewed outcome, which can create spurious
# classes. It is skipped automatically if the `lcmm` package is not installed.

GMM_OK <- FALSE      # set to TRUE below only if a model with > 1 class is selected
chosen_G <- NA_integer_
GMM_REP <- 30        # random starting sets per model (reduce for a quicker, less thorough run)
if (!HAVE_LCMM) message("Package lcmm not installed: latent trajectory section skipped.")

# runs only if: HAVE_LCMM && RUN_GMM
if (HAVE_LCMM && RUN_GMM) {
  library(lcmm)

  dat <- df_long %>%
    filter(!is.na(MMSE)) %>%
    mutate(id = as.integer(factor(OASISID)), t = time_years) %>%
    arrange(id, t) %>%
    as.data.frame()

  # The fits take a long time, so they are cached. The first knit fits and saves them; later knits reload them.
  # Delete the .rds file (or change GMM_REP / the data) to refit.
  GMM_CACHE <- "gmm_mmse_models.rds"
  gmm_sig   <- list(n_obs = nrow(dat), n_id = length(unique(dat$id)), rep = GMM_REP, max_g = 4)
  cached    <- if (file.exists(GMM_CACHE)) readRDS(GMM_CACHE) else NULL
  if (!is.null(cached) && identical(cached$sig, gmm_sig)) {
    message("Loading cached MMSE latent-class models from ", GMM_CACHE)
    m1 <- cached$m1; m2 <- cached$m2; m3 <- cached$m3; m4 <- cached$m4
  } else {
    set.seed(2026)
    message("Fitting 1-class model ..."); m1 <- hlme(MMSE ~ t + age_c, random = ~ t, subject = "id", ng = 1, data = dat)
    message("Fitting 2-class model (", GMM_REP, " random starts) ...")
    m2 <- gridsearch(rep = GMM_REP, maxiter = 30, minit = m1,
                     hlme(MMSE ~ t + age_c, mixture = ~ t, random = ~ t, subject = "id",
                          ng = 2, nwg = TRUE, data = dat))
    message("Fitting 3-class model ...")
    m3 <- gridsearch(rep = GMM_REP, maxiter = 30, minit = m1,
                     hlme(MMSE ~ t + age_c, mixture = ~ t, random = ~ t, subject = "id",
                          ng = 3, nwg = TRUE, data = dat))
    message("Fitting 4-class model ...")
    m4 <- gridsearch(rep = GMM_REP, maxiter = 30, minit = m1,
                     hlme(MMSE ~ t + age_c, mixture = ~ t, random = ~ t, subject = "id",
                          ng = 4, nwg = TRUE, data = dat))
    saveRDS(list(sig = gmm_sig, m1 = m1, m2 = m2, m3 = m3, m4 = m4), GMM_CACHE)
  }

  gmm_tab <- as.data.frame(summarytable(m1, m2, m3, m4,
                                        which = c("G", "loglik", "npm", "BIC", "entropy", "%class")))
  kable(gmm_tab, digits = 2, caption = "Growth mixture models with 1 to 4 classes: log-likelihood, number of parameters, BIC, entropy and class sizes (%). Gaussian models for a bounded, skewed outcome can over-extract classes, so a class that is not clinically interpretable should not be taken at face value.")

  pct_cols <- grep("^%class", names(gmm_tab), value = TRUE)
  gmm_tab$min_class_pct <- apply(gmm_tab[, pct_cols, drop = FALSE], 1, min, na.rm = TRUE)
  ok <- gmm_tab$G == 1 | (gmm_tab$entropy >= 0.7 & gmm_tab$min_class_pct >= 5)
  chosen_G <- gmm_tab$G[ok][which.min(gmm_tab$BIC[ok])]
  GMM_OK   <- chosen_G > 1
  cat("Selected number of classes:", chosen_G, "\n")
  if (!GMM_OK) cat("A single class is selected: no evidence of distinct trajectory classes under the pre-specified rules; the class-based analyses below are skipped.\n")
}

# runs only if: GMM_OK
if (GMM_OK) {
  best <- get(paste0("m", chosen_G))
  print(postprob(best))     # average posterior class probabilities

  # class-specific mean trajectories at mean age
  newd <- data.frame(t = seq(0, 10, by = 0.5), age_c = 0)
  py   <- predictY(best, newd, var.time = "t")
  pred <- as.data.frame(py$pred)
  pred$t <- newd$t
  traj_long <- pred %>%
    pivot_longer(-t, names_to = "class_raw", values_to = "MMSE_pred") %>%
    mutate(class_num = as.integer(str_extract(class_raw, "\\d+$")))

  # order classes by predicted MMSE at 10 years (class 1 = highest)
  ord <- traj_long %>% filter(t == max(t)) %>% arrange(desc(MMSE_pred)) %>%
    mutate(class_label = paste0("Class ", row_number())) %>% select(class_num, class_label)
  traj_long <- left_join(traj_long, ord, by = "class_num")

  ggplot(traj_long, aes(t, MMSE_pred, colour = class_label)) +
    geom_line(linewidth = 1) +
    scale_colour_manual(values = theme_cols[seq_len(n_distinct(traj_long$class_label))]) +
    labs(x = "Years from baseline", y = "Predicted MMSE", colour = NULL) +
    theme_minimal(base_size = 11) + theme(legend.position = "bottom")
}

# runs only if: GMM_OK
if (GMM_OK) {
  # Class assignment (most likely class) merged with baseline data
  id_map   <- dat %>% distinct(id, OASISID)
  class_df <- as.data.frame(best$pprob)[, c("id", "class")] %>%
    left_join(id_map, by = "id") %>%
    left_join(ord %>% rename(class = class_num), by = "class") %>%
    left_join(base %>% select(OASISID, entorhinal_z, amygdala_z, all_of(BASE_COVARS)), by = "OASISID") %>%
    left_join(surv_dat %>% select(OASISID, event), by = "OASISID") %>%
    mutate(class_label = factor(class_label),
           converted = factor(event, 0:1, c("No", "Yes")))

  class_df %>%
    group_by(class_label) %>%
    summarise(n = n(), pct_converted = round(100 * mean(event == 1, na.rm = TRUE), 1),
              mean_entorhinal_z = mean(entorhinal_z, na.rm = TRUE),
              mean_amygdala_z = mean(amygdala_z, na.rm = TRUE),
              pct_GDS_ge1 = round(100 * mean(gds_any == "Any", na.rm = TRUE), 1),
              .groups = "drop") %>%
    kable(digits = 2, caption = "Latent classes (most likely class): size, percent who converted, mean baseline volumes (z-scores) and percent with GDS >= 1. The difference in depressive symptoms is tested post hoc below.")

  # Does baseline volume predict class membership? (multinomial regression on assigned class;
  # ignores classification uncertainty, so estimates are somewhat biased toward the null)
  ref <- names(which.max(table(class_df$class_label)))
  class_df$class_f <- relevel(class_df$class_label, ref = ref)
  class_models <- map_dfr(vols, function(v) {
    f <- as.formula(paste("class_f ~", v, "+", paste(BASE_COVARS, collapse = " + ")))
    fit <- nnet::multinom(f, data = class_df, trace = FALSE)
    broom::tidy(fit, conf.int = TRUE, exponentiate = TRUE) %>%
      filter(term == v) %>%
      mutate(region = sub("_z$", "", v), reference_class = ref, .before = 1)
  })
  kable(class_models %>% select(region, y.level, reference_class, estimate, conf.low, conf.high, p.value),
        digits = 3, caption = "Multinomial regression of latent class on baseline volume: with two classes this is a logistic model, so each odds ratio is for membership of Class 2 (the declining class) relative to Class 1 (stable), per 1-SD higher baseline volume, adjusted for the primary covariates. Classes were assigned by most likely membership, so classification error biases estimates toward the null. Exploratory; not multiplicity-adjusted.")

  count(class_df, class_label, converted) %>%
    kable(caption = "Latent class by conversion status: counts and percentages of converters in each class and of each class that converted.")
}

### H5 (post hoc): do depressive symptoms predict membership of the declining class? --------

# This question arose after seeing that the declining class had more depressive symptoms
# (descriptively), so it
# is explicitly post hoc and exploratory. Logistic regression of membership of the lowest-trajectory
# class
# (the declining class) versus the others on baseline depressive symptoms, adjusted for the primary
# covariates
# (without the depression covariate). Two codings are the focus, decided before fitting: the
# prespecified
# GDS >= 1 vs 0 and the per-point GDS score; the per-point score without the memory-complaint item is
# reported as a check.
# Both codings are also adjusted for baseline volume (each region separately) to see
# whether depression adds to volume. Because classification is uncertain and the declining class is
# small
# (about 100 participants), estimates are imprecise. Not multiplicity-adjusted.

# runs only if: GMM_OK
if (GMM_OK) {
  class_dep <- class_df %>%
    left_join(base %>% select(OASISID, gds_total, memprob), by = "OASISID") %>%
    add_gds_codes() %>%
    mutate(gds_nomem = gds_total - memprob,
           declining = as.integer(as.character(class_label) == paste0("Class ", chosen_G)))

  class_dep %>%
    filter(!is.na(gds_total)) %>%
    mutate(category = case_when(gds_total == 0 ~ "0", gds_total <= 2 ~ "1-2",
                                gds_total <= 4 ~ "3-4", TRUE ~ "5+")) %>%
    group_by(category) %>%
    summarise(participants = n(), in_declining_class = sum(declining),
              pct_declining = round(100 * mean(declining), 1), .groups = "drop") %>%
    kable(caption = "Share of participants in the declining latent class by baseline GDS score (0, 1-2, 3-4, 5 or more): counts and percentages.")

  glm_dep <- function(pred, label, adj_vol = NULL) {
    covars <- setdiff(BASE_COVARS, "gds_any")
    rhs <- c(pred, covars, adj_vol)
    dat <- class_dep %>% select(declining, all_of(rhs)) %>% drop_na()
    fit <- glm(as.formula(paste("declining ~", paste(rhs, collapse = " + "))),
               data = dat, family = binomial)
    broom::tidy(fit, exponentiate = TRUE, conf.int = TRUE, conf.method = "wald") %>%
      filter(str_starts(term, pred)) %>%
      transmute(coding = label,
                adjusted_for = if (is.null(adj_vol)) "primary covariates"
                               else paste("primary covariates +", sub("_z$", "", adj_vol)),
                n = nrow(dat), declining_n = sum(dat$declining),
                OR = estimate, conf.low, conf.high, p = p.value)
  }

  dep_codings <- tibble(
    pred  = c("gds_any", "gds_total", "gds_nomem"),
    label = c("GDS >= 1 vs 0 (prespecified)", "Per GDS point",
              "Per GDS point excluding memory-complaint item (item 10)"))

  dep_class_tab <- bind_rows(
    map_dfr(seq_len(nrow(dep_codings)),
            function(i) glm_dep(dep_codings$pred[i], dep_codings$label[i], NULL)),
    map_dfr(1:2, function(i) map_dfr(vols, function(v)
            glm_dep(dep_codings$pred[i], dep_codings$label[i], v))))

  kable(dep_class_tab %>% mutate(p = p_txt(p)), digits = 3,
        caption = "Post hoc logistic regression: odds ratio for membership of the declining latent class (vs the others) by baseline depressive symptoms, adjusted for the primary covariates (without the depression covariate) and, for the two main codings, additionally for baseline volume (each region separately). Caveats: this was noticed descriptively and then tested, so it is post hoc and needs replication; a Bonferroni threshold for seven tests is the stricter reference; the declining class is small; classification error biases estimates toward the null; and the association does not show that depressive symptoms cause decline, because they may be an early marker of neurodegeneration. The last row repeats the per-point analysis with the memory-complaint item (GDS item 10) removed from the total.")
}

## 6.6 Post hoc analyses of depressive symptoms: H3 (joint effect) and H2 (symptom course) --------

# Two additional questions about depressive symptoms, run as exploratory analyses with no correction
# for
# multiplicity (to be interpreted as hypothesis-generating, and together with the other exploratory
# analyses in Sections 6.4 to 6.5): (a) whether low volume and depressive symptoms combine on the
# additive scale, and (b) whether the course of depressive symptoms over time predicts conversion.

RERI_LOW_PROB  <- 1/3   # "low volume" = lowest third of the analytic sample (display-motivated; see Figure S2)
LANDMARK_YEARS <- 2     # exposure window for the course of depressive symptoms; conversion follow-up starts here
set.seed(2026)

### (a) H3 (post hoc): joint effect of low volume and depressive symptoms on the additive scale (RERI) --------

# Interaction tests earlier in this document were multiplicative. Two risk factors can have a null
# multiplicative
# interaction and still combine beyond the sum of their separate effects, which is the additive scale
# and is often
# the more relevant one for risk. The model has one four-level exposure (neither; low volume only;
# symptoms only;
# both) in a Cox model. The relative excess risk due to interaction is RERI = HR(both) - HR(low only)
# -
# HR(symptoms only) + 1, and the attributable proportion is AP = RERI / HR(both); RERI > 0 means the
# joint effect is
# greater than the sum of the separate effects. 95% intervals are the 2.5th and 97.5th percentiles of
# 10,000
# draws from the multivariate normal distribution of the model coefficients. Low volume is the lowest
# third of the
# sample for each region; depressive symptoms are defined as GDS >= 1 (prespecified) and GDS >= 3
# (more
# clinically meaningful).

surv_reri <- surv_df %>%
  mutate(low_entorhinal = entorhinal_z <= quantile(entorhinal_z, RERI_LOW_PROB, na.rm = TRUE),
         low_amygdala   = amygdala_z   <= quantile(amygdala_z,   RERI_LOW_PROB, na.rm = TRUE),
         dep_ge1 = gds_total >= 1,
         dep_ge3 = gds_total >= 3)

reri_fit <- function(region, dep_var, dep_label, extra_covars = NULL, data = surv_reri) {
  low_var <- paste0("low_", region)
  covars  <- c(setdiff(BASE_COVARS, "gds_any"), extra_covars)
  dat <- data %>%
    mutate(low = .data[[low_var]], dep = .data[[dep_var]],
           joint = factor(case_when(!low & !dep ~ "Neither",
                                    low & !dep  ~ "Low volume only",
                                    !low & dep  ~ "Symptoms only",
                                    low & dep   ~ "Both"),
                          levels = c("Neither", "Low volume only", "Symptoms only", "Both"))) %>%
    select(time, event, joint, all_of(covars)) %>%
    drop_na()
  fit <- coxph(as.formula(paste("Surv(time, event) ~ joint +", paste(covars, collapse = " + "))),
               data = dat)
  nm <- c("jointLow volume only", "jointSymptoms only", "jointBoth")
  b  <- coef(fit)[nm]
  V  <- vcov(fit)[nm, nm]
  se <- sqrt(diag(V))
  reri_f <- function(b) unname(exp(b[3]) - exp(b[1]) - exp(b[2]) + 1)
  ap_f   <- function(b) unname((exp(b[3]) - exp(b[1]) - exp(b[2]) + 1) / exp(b[3]))
  sims   <- MASS::mvrnorm(10000, b, V)
  reri_s <- apply(sims, 1, reri_f)
  ap_s   <- apply(sims, 1, ap_f)
  cells  <- dat %>% group_by(joint) %>% summarise(n = n(), events = sum(event), .groups = "drop")
  tibble(region = region, depression = dep_label,
         HR_low_only = unname(exp(b[1])), HR_low_low = unname(exp(b[1] - 1.96 * se[1])),
         HR_low_high = unname(exp(b[1] + 1.96 * se[1])),
         HR_symptoms_only = unname(exp(b[2])), HR_sym_low = unname(exp(b[2] - 1.96 * se[2])),
         HR_sym_high = unname(exp(b[2] + 1.96 * se[2])),
         HR_both = unname(exp(b[3])),
         HR_both_low = unname(exp(b[3] - 1.96 * se[3])), HR_both_high = unname(exp(b[3] + 1.96 * se[3])),
         RERI = reri_f(b), RERI_low = unname(quantile(reri_s, .025)), RERI_high = unname(quantile(reri_s, .975)),
         AP = ap_f(b), AP_low = unname(quantile(ap_s, .025)), AP_high = unname(quantile(ap_s, .975)),
         n_both = cells$n[cells$joint == "Both"], events_both = cells$events[cells$joint == "Both"],
         n = nrow(dat), events = sum(dat$event))
}

reri_tab <- bind_rows(
  reri_fit("entorhinal", "dep_ge1", "GDS >= 1"),
  reri_fit("entorhinal", "dep_ge3", "GDS >= 3"),
  reri_fit("amygdala",   "dep_ge1", "GDS >= 1"),
  reri_fit("amygdala",   "dep_ge3", "GDS >= 3"))
kable(reri_tab, digits = 2, caption = "Additive interaction between low baseline volume (lowest third) and depressive symptoms for conversion (Cox, adjusted for the primary covariates without the depression covariate). HR_low_only, HR_symptoms_only and HR_both are hazard ratios versus participants with neither. A positive RERI is expected by construction when two factors each raise the hazard and combine multiplicatively, so it does not by itself indicate synergy. The 'both' cell can be small, so intervals can be wide, and because conversion is not rare hazard ratios only approximate risk ratios, so RERI is approximate. Exploratory; not multiplicity-adjusted.")

### (a2) H3 checks: multiplicative scale, other cutoffs, absolute risk, a package cross-check and additive hazards --------

# These analyses probe the joint effect from four further angles. All are exploratory and unadjusted
# for multiplicity.

# Multiplicative scale and cutoffs. For each region the same adjusted Cox model is fitted with a four-
# level exposure (as above) and
# with a product term (`low x symptoms`). The product term tests the *multiplicative* interaction: the
# ratio of HR(both) to
# HR(low only) x HR(symptoms only); 1 means the two factors multiply. Because RERI is positive
# whenever two hazard ratios above 1
# simply multiply (for example 2 x 2 = 4 gives RERI = 4 - 2 - 2 + 1 = 1), a positive RERI is not by
# itself evidence of synergy; read
# RERI together with the multiplicative ratio. The table repeats the analysis with low volume defined
# as the lowest third or the lowest
# quarter and with symptoms defined as GDS >= 1 or >= 3, to show whether the conclusion depends on the
# cutoffs.

JOINT_LEVELS <- c("Neither", "Low volume only", "Symptoms only", "Both")
RISK_TIMES   <- c(5, 10)     # years at which absolute risks are compared
RISK_BOOT    <- 1000         # bootstrap replicates for the risk-scale contrast (lower, e.g. 200, for a quick run)
covars_j     <- setdiff(BASE_COVARS, "gds_any")
f_ci <- function(e, l, h, d = 2) sprintf("%.*f [%.*f, %.*f]", d, e, d, l, d, h)
dep_labels <- c(dep_ge1 = "GDS >= 1", dep_ge3 = "GDS >= 3")

make_joint <- function(region, dep_var, low_prob = RERI_LOW_PROB, data = surv_reri) {
  v <- paste0(region, "_z")
  data %>%
    mutate(low = .data[[v]] <= quantile(.data[[v]], low_prob, na.rm = TRUE), dep = .data[[dep_var]],
           joint = factor(case_when(!low & !dep ~ "Neither", low & !dep ~ "Low volume only",
                                    !low & dep ~ "Symptoms only", low & dep ~ "Both"), levels = JOINT_LEVELS),
           low01 = as.integer(low), dep01 = as.integer(dep)) %>%
    select(time, event, joint, low01, dep01, all_of(covars_j)) %>% drop_na()
}
ref_row_j <- function(d, vars) {        # mean of numeric covariates, most common level of factors
  cols <- lapply(vars, function(v) {
    x <- d[[v]]
    if (is.numeric(x)) mean(x) else { x <- if (is.factor(x)) x else factor(x); factor(names(which.max(table(x))), levels = levels(x)) }
  })
  names(cols) <- vars; as_tibble(cols)
}

joint_summary <- function(region, dep_var, low_prob) {
  d   <- make_joint(region, dep_var, low_prob)
  rhs <- paste(covars_j, collapse = " + ")
  fit4 <- coxph(as.formula(paste("Surv(time, event) ~ joint +", rhs)), data = d)
  nm <- c("jointLow volume only", "jointSymptoms only", "jointBoth")
  b <- unname(coef(fit4)[nm]); V <- vcov(fit4)[nm, nm]; se <- sqrt(diag(V))
  sims <- MASS::mvrnorm(10000, b, V)
  reri_s <- exp(sims[, 3]) - exp(sims[, 1]) - exp(sims[, 2]) + 1
  ap_s   <- reri_s / exp(sims[, 3])
  reri_h <- exp(b[3]) - exp(b[1]) - exp(b[2]) + 1
  fitm <- coxph(as.formula(paste("Surv(time, event) ~ low01 * dep01 +", rhs)), data = d)
  sm   <- summary(fitm)
  cells <- d %>% group_by(joint) %>% summarise(ev = sum(event), .groups = "drop")
  tibble(Region = str_to_title(region),
         `Low volume` = if (abs(low_prob - 1/3) < 1e-8) "lowest third" else if (abs(low_prob - 1/4) < 1e-8) "lowest quarter" else paste0("lowest ", round(100 * low_prob), "%"),
         Symptoms = dep_labels[[dep_var]],
         `HR low only` = f_ci(exp(b[1]), exp(b[1] - 1.96 * se[1]), exp(b[1] + 1.96 * se[1])),
         `HR symptoms only` = f_ci(exp(b[2]), exp(b[2] - 1.96 * se[2]), exp(b[2] + 1.96 * se[2])),
         `HR both` = f_ci(exp(b[3]), exp(b[3] - 1.96 * se[3]), exp(b[3] + 1.96 * se[3])),
         `RERI [95% CI]` = f_ci(reri_h, unname(quantile(reri_s, .025)), unname(quantile(reri_s, .975))),
         `AP [95% CI]` = f_ci(reri_h / exp(b[3]), unname(quantile(ap_s, .025)), unname(quantile(ap_s, .975))),
         `Ratio of HRs, multiplicative [95% CI]` = f_ci(sm$conf.int["low01:dep01", "exp(coef)"], sm$conf.int["low01:dep01", "lower .95"], sm$conf.int["low01:dep01", "upper .95"]),
         `p, multiplicative` = p_txt(sm$coefficients["low01:dep01", "Pr(>|z|)"]),
         `Events in both group` = cells$ev[cells$joint == "Both"], n = nrow(d), Events = sum(d$event))
}
set.seed(2026)
cut_grid <- tidyr::expand_grid(region = c("entorhinal", "amygdala"), low_prob = c(1/3, 1/4), dep_var = c("dep_ge1", "dep_ge3"))
cut_tab  <- pmap_dfr(cut_grid, function(region, low_prob, dep_var) joint_summary(region, dep_var, low_prob))
kable(cut_tab, caption = "Joint effect of low volume and depressive symptoms across cutoffs, on the additive scale (RERI, AP) and the multiplicative scale (ratio of hazard ratios from a product term). Cox models adjusted for the primary covariates without the depression covariate.")

# Absolute-risk scale. The most direct public health question is how many additional people develop
# impairment when both factors are
# present beyond what the two single factors would give. The contrast is risk(both) - risk(low volume
# only) - risk(symptoms only) +
# risk(neither), taken from the adjusted cumulative incidence at the average covariate profile (the
# same curves as Figure 2) at 5 and 10 years.
# A positive value means the joint risk exceeds the sum of the separate risk increases. Intervals are
# percentile intervals from
# `RISK_BOOT` bootstrap resamples of participants (the Cox model is refitted in each resample).

risk_boot <- function(d, B = RISK_BOOT) {
  rhs <- paste(covars_j, collapse = " + ")
  one <- function(dd) {
    fit <- coxph(as.formula(paste("Surv(time, event) ~ joint +", rhs)), data = dd)
    nd  <- bind_cols(tibble(joint = factor(JOINT_LEVELS, levels = JOINT_LEVELS)), ref_row_j(dd, covars_j)[rep(1, 4), ])
    sf  <- survfit(fit, newdata = nd, se.fit = FALSE)
    out <- numeric(0)
    for (t0 in RISK_TIMES) {
      idx <- max(which(sf$time <= t0))
      r   <- 1 - as.numeric(sf$surv[idx, ])
      out <- c(out, setNames(c(r, r[4] - r[2] - r[3] + r[1]), paste0(c(JOINT_LEVELS, "Contrast"), "@", t0)))
    }
    out
  }
  est <- one(d)
  bt  <- replicate(B, tryCatch(one(d[sample.int(nrow(d), replace = TRUE), ]), error = function(e) rep(NA_real_, length(est))))
  tibble(measure = names(est), est = unname(est),
         lo = apply(bt, 1, quantile, probs = 0.025, na.rm = TRUE),
         hi = apply(bt, 1, quantile, probs = 0.975, na.rm = TRUE),
         n_ok = sum(complete.cases(t(bt))))
}
set.seed(2026)
risk_grid <- tidyr::expand_grid(region = c("entorhinal", "amygdala"), dep_var = c("dep_ge1", "dep_ge3"))
risk_tab <- pmap_dfr(risk_grid, function(region, dep_var) {
  rb <- risk_boot(make_joint(region, dep_var))
  rb %>% mutate(group = sub("@.*", "", measure), Years = as.numeric(sub(".*@", "", measure)),
                txt = sprintf("%.1f [%.1f, %.1f]", 100 * est, 100 * lo, 100 * hi)) %>%
    select(group, Years, txt) %>% pivot_wider(names_from = group, values_from = txt) %>%
    mutate(Region = str_to_title(region), Symptoms = dep_labels[[dep_var]], `Bootstrap resamples used` = rb$n_ok[1], .before = 1)
})
kable(risk_tab %>% rename(`Risk-scale contrast (percentage points)` = Contrast),
      caption = "Adjusted cumulative incidence of conversion (%) at 5 and 10 years for the four joint groups (low volume = lowest third), and the additive-scale contrast risk(both) - risk(low volume only) - risk(symptoms only) + risk(neither), with 95% bootstrap percentile intervals. Entries are estimate [95% CI].")

# Cross-check with the `interactionR` package. It computes RERI, the attributable proportion (AP) and
# the synergy index (SI) from a Cox
# model with a product term, with delta-method intervals. These should agree with the simulation-based
# RERI and AP above; they are a
# check on the simulation, not independent evidence.

# runs only if: HAVE_INTERACTIONR
if (HAVE_INTERACTIONR) {
  ir_tab <- pmap_dfr(tidyr::expand_grid(region = c("entorhinal", "amygdala"), dep_var = c("dep_ge1", "dep_ge3")), function(region, dep_var) {
    d   <- as.data.frame(make_joint(region, dep_var))
    fit <- coxph(as.formula(paste("Surv(time, event) ~ low01 * dep01 +", paste(covars_j, collapse = " + "))), data = d)
    out <- tryCatch(interactionR::interactionR(fit, exposure_names = c("low01", "dep01"), ci.type = "delta", ci.level = 0.95, em = FALSE, recode = FALSE),
                    error = function(e) { cat("interactionR failed for", region, dep_var, ":", conditionMessage(e), "\n"); NULL })
    if (is.null(out)) return(NULL)
    df <- as.data.frame(out$dframe); df$Region <- str_to_title(region); df$Symptoms <- dep_labels[[dep_var]]
    df
  })
  if (nrow(ir_tab) > 0) kable(ir_tab, digits = 3, caption = "interactionR output (delta-method 95% CIs): hazard ratios for each exposure combination and RERI, AP and the synergy index (SI). Low volume = lowest third.")
}

# runs only if: !HAVE_INTERACTIONR
if (!HAVE_INTERACTIONR) {
  cat("Package interactionR is not installed; the cross-check is skipped (install.packages('interactionR')).\n")
}

# Additive hazards model. An additive hazards model estimates differences in the event rate directly
# (excess events per
# person-year) instead of ratios, so the coefficient for the *both* indicator is the additive
# interaction on the hazard-difference scale.
# It is a different estimator from RERI and does not depend on the proportional hazards assumption.
# Here the model is a semiparametric additive (Lin-Ying) model fitted with `timereg::aalen`, with
# constant effects for low volume,
# symptoms, their product and the covariates, and a time-varying baseline.

# runs only if: HAVE_TIMEREG
if (HAVE_TIMEREG) {
  const <- timereg::const      # aalen() looks up const() by name inside the formula, so it must be visible here
  aalen_one <- function(region, dep_var) {
    d <- as.data.frame(make_joint(region, dep_var))
    X <- model.matrix(as.formula(paste("~", paste(covars_j, collapse = " + "))), d)[, -1, drop = FALSE]
    colnames(X) <- make.names(colnames(X))
    da <- data.frame(time = d$time, event = d$event, low01 = d$low01, dep01 = d$dep01, both01 = d$low01 * d$dep01, X)
    rhs <- paste0("const(", c("low01", "dep01", "both01", colnames(X)), ")", collapse = " + ")
    fit <- timereg::aalen(as.formula(paste("Surv(time, event) ~", rhs)), data = da, n.sim = 0, robust = 1)
    est <- as.numeric(fit$gamma); nm <- rownames(fit$gamma)
    V   <- if (!is.null(fit$robvar.gamma)) fit$robvar.gamma else fit$var.gamma
    se  <- sqrt(diag(as.matrix(V)))
    tibble(term = nm, est = est, se = se) %>%
      filter(str_detect(term, "low01|dep01|both01")) %>%
      mutate(Term = case_when(str_detect(term, "both01") ~ "Both (additive interaction)", str_detect(term, "low01") ~ "Low volume", TRUE ~ "Symptoms"),
             Region = str_to_title(region), Symptoms = dep_labels[[dep_var]],
             `Excess events per 100 person-years [95% CI]` = f_ci(100 * est, 100 * (est - 1.96 * se), 100 * (est + 1.96 * se)),
             p = p_txt(2 * pnorm(-abs(est / se)))) %>%
      select(Region, Symptoms, Term, `Excess events per 100 person-years [95% CI]`, p)
  }
  aal_tab <- pmap_dfr(tidyr::expand_grid(region = c("entorhinal", "amygdala"), dep_var = c("dep_ge1", "dep_ge3")), function(region, dep_var)
    tryCatch(aalen_one(region, dep_var), error = function(e) { cat("aalen failed for", region, dep_var, ":", conditionMessage(e), "\n"); NULL }))
  if (nrow(aal_tab) > 0) kable(aal_tab, caption = "Additive hazards model: excess events per 100 person-years for low volume (lowest third), depressive symptoms and, in the last row of each block, their additive interaction (the extra excess hazard when both are present). Models are adjusted for the primary covariates without the depression covariate.")
}

# runs only if: !HAVE_TIMEREG
if (!HAVE_TIMEREG) {
  cat("Package timereg is not installed; the additive hazards model is skipped (install.packages('timereg')).\n")
}

### (b) H2 (post hoc): course of depressive symptoms over time and conversion (landmark analysis) --------

# To reduce reverse causation and immortal-time bias, depressive symptoms are summarised over a fixed
# exposure window
# (from baseline to `LANDMARK_YEARS`) and conversion is then followed from the end of that window (a
# landmark
# analysis): only participants still conversion-free and under follow-up at the landmark are included,
# and
# conversions before the landmark are not counted. Participants need at least two GDS assessments in
# the window.
# Three exposures are examined: persistence (none, intermittent, persistent GDS >= 1 across the window
# assessments),
# the mean GDS over the window, and the change in GDS from the first to the last assessment in the
# window
# (adjusted for the first score). Each is adjusted for the primary covariates (without the baseline-
# depression
# covariate), with and without baseline entorhinal and amygdala volume.

gds_win <- gds %>%
  filter(!is.na(gds_total), OASISID %in% surv_df$OASISID) %>%
  inner_join(base_days, by = "OASISID") %>%
  mutate(tgds = (day - base_day) / 365.25) %>%
  filter(tgds >= -GDS_WINDOW_DAYS / 365.25, tgds <= LANDMARK_YEARS) %>%
  arrange(OASISID, tgds)

course <- gds_win %>%
  group_by(OASISID) %>%
  summarise(n_assess = n(), first_gds = first(gds_total), last_gds = last(gds_total),
            mean_gds = mean(gds_total), n_pos = sum(gds_total >= 1), .groups = "drop") %>%
  filter(n_assess >= 2) %>%
  mutate(persistence = factor(case_when(n_pos == 0 ~ "None",
                                        n_pos == n_assess ~ "Persistent",
                                        TRUE ~ "Intermittent"),
                              levels = c("None", "Intermittent", "Persistent")),
         change_gds = last_gds - first_gds)

lm_dat <- surv_df %>%
  inner_join(course, by = "OASISID") %>%
  filter(time > LANDMARK_YEARS) %>%
  mutate(time_lm = time - LANDMARK_YEARS)

cat("Participants in the analytic sample:", nrow(surv_df),
    "| with >= 2 GDS assessments in the window:", nrow(course),
    "| still event-free and followed at the landmark:", nrow(lm_dat),
    "| conversions after the landmark:", sum(lm_dat$event), "\n")

lm_dat %>%
  group_by(persistence) %>%
  summarise(participants = n(), conversions = sum(event),
            pct_converted = round(100 * mean(event), 1),
            mean_assessments = round(mean(n_assess), 1), .groups = "drop") %>%
  kable(caption = "Landmark sample by course of depressive symptoms over the 2-year exposure window (none, intermittent, persistent): participants, conversions after the landmark and mean number of GDS assessments. Persistence is classified from few observations. Conversions before the landmark are excluded.")

covars_c <- setdiff(BASE_COVARS, "gds_any")
cox_course <- function(exposure, label, extra = NULL) {
  rhs <- c(exposure, extra, covars_c)
  dat <- lm_dat %>% select(time_lm, event, all_of(rhs)) %>% drop_na()
  fit <- coxph(as.formula(paste("Surv(time_lm, event) ~", paste(rhs, collapse = " + "))), data = dat)
  sm  <- summary(fit)
  terms <- rownames(sm$coefficients)[str_starts(rownames(sm$coefficients), exposure)]
  tibble(exposure = label,
         adjusted_for = ifelse(any(c("entorhinal_z", "amygdala_z") %in% extra), "covariates + both volumes",
                               "primary covariates"),
         term = terms, n = fit$n, events = fit$nevent,
         HR = sm$conf.int[terms, "exp(coef)"], conf.low = sm$conf.int[terms, "lower .95"],
         conf.high = sm$conf.int[terms, "upper .95"], p = sm$coefficients[terms, "Pr(>|z|)"])
}
vol_adj <- c("entorhinal_z", "amygdala_z")
course_tab <- bind_rows(
  cox_course("persistence", "Persistence (vs none)"),
  cox_course("persistence", "Persistence (vs none)", vol_adj),
  cox_course("mean_gds", "Mean GDS over window (per point)"),
  cox_course("mean_gds", "Mean GDS over window (per point)", vol_adj),
  cox_course("change_gds", "Change in GDS (per point), adjusted for first score", "first_gds"),
  cox_course("change_gds", "Change in GDS (per point), adjusted for first score", c("first_gds", vol_adj)))
kable(course_tab %>% mutate(p = p_txt(p)), digits = 3,
      caption = "Landmark Cox analysis: hazard ratios for conversion after the 2-year landmark by course of depressive symptoms in the exposure window, adjusted for the primary covariates and, in the second row of each pair, baseline entorhinal and amygdala volume. Reverse causation is only partly addressed: symptoms may rise as impairment begins and the landmark excludes early converters. Only participants with at least two GDS assessments are included. Exploratory; not multiplicity-adjusted.")

## 6.6A Incremental prognostic value (post hoc): does adding depressive symptoms to volume improve prediction of conversion? --------

# The earlier sections ask whether depressive symptoms are *associated* with conversion beyond volume.
# A different question is whether
# they improve *prediction*: association does not guarantee a better risk score. Four nested Cox
# models are compared: covariates only
# (age, sex, race, education, APOE e4); covariates + volume; covariates + baseline GDS (per point);
# and covariates + volume + GDS.
# Volume is entered as both regions together (entorhinal + amygdala), with each region alone shown as
# a sensitivity analysis.

# * Discrimination. Harrell's concordance index (C): the probability that, of two participants, the
#   one who converts sooner has the
#   higher predicted risk (0.5 = chance, 1 = perfect). Because models are fitted and tested in the
# same sample, the C is optimistic; an
#   optimism-corrected C is computed with the bootstrap (refit in each resample, test on the original
# data, average the drop). The
#   change in C when a predictor is added (Delta C) is shown with a bootstrap interval and a
# likelihood-ratio test.
# * Calibration. Predicted 10-year risk (from the model) is compared with the observed 10-year risk
#   (Kaplan-Meier) in five risk groups,
#   and the bootstrap-corrected calibration slope is reported (1 = ideal; below 1 = predictions too
# extreme).
# * Clinical usefulness. A decision curve (if the `dcurves` package is available) shows the net
#   benefit of acting on each model's
#   predicted 10-year risk across a range of risk thresholds, compared with treating everyone or no
# one.

# A small Delta C is expected when adding one weak predictor to a model that already has strong ones,
# so read Delta C together with the
# likelihood-ratio test, the calibration and the decision curve. `PROG_BOOT` resamples are used (lower
# it, e.g. 100, for a quick run).

PROG_BOOT  <- 500
GDS_TERM   <- "gds_total"        # baseline GDS, per point
cov_prog   <- setdiff(BASE_COVARS, "gds_any")
vol_sets   <- list(`Entorhinal + amygdala` = c("entorhinal_z", "amygdala_z"), `Entorhinal only` = "entorhinal_z", `Amygdala only` = "amygdala_z")
prog_forms <- function(vol) list(`Covariates only` = cov_prog, `Covariates + volume` = c(cov_prog, vol),
                                 `Covariates + GDS` = c(cov_prog, GDS_TERM), `Covariates + volume + GDS` = c(cov_prog, vol, GDS_TERM))
fit_prog   <- function(terms, d) coxph(as.formula(paste("Surv(time, event) ~", paste(terms, collapse = " + "))), data = d)
cidx       <- function(lp, d) unname(concordance(Surv(time, event) ~ lp, data = data.frame(time = d$time, event = d$event, lp = lp), reverse = TRUE)$concordance)
risk_at    <- function(fit, d, t0) { sf <- survfit(fit, newdata = d, se.fit = FALSE); idx <- max(which(sf$time <= t0)); 1 - as.numeric(sf$surv[idx, ]) }

prog_run <- function(vol, B = PROG_BOOT) {
  d <- surv_df %>% select(time, event, all_of(c(cov_prog, GDS_TERM, vol))) %>% drop_na() %>% as.data.frame()
  forms <- prog_forms(vol); K <- length(forms)
  fits  <- lapply(forms, fit_prog, d = d)
  app   <- sapply(lapply(fits, predict, type = "lp"), cidx, d = d)
  boot  <- replicate(B, {
    dd <- d[sample.int(nrow(d), replace = TRUE), ]
    tryCatch({
      fb  <- lapply(forms, fit_prog, d = dd)
      lpb <- lapply(fb, predict, type = "lp")
      lpt <- lapply(fb, predict, newdata = d, type = "lp")
      c(sapply(lpb, cidx, d = dd), sapply(lpt, cidx, d = d),
        sapply(lpt, function(l) unname(coef(coxph(Surv(time, event) ~ l, data = data.frame(time = d$time, event = d$event, l = l)))[1])))
    }, error = function(e) rep(NA_real_, 3 * K))
  })
  c_app_b <- boot[1:K, , drop = FALSE]; c_test_b <- boot[(K + 1):(2 * K), , drop = FALSE]; slope_b <- boot[(2 * K + 1):(3 * K), , drop = FALSE]
  opt <- rowMeans(c_app_b - c_test_b, na.rm = TRUE)
  models <- tibble(Model = names(forms), n = nrow(d), Events = sum(d$event), AIC = sapply(fits, AIC),
                   `Apparent C` = app, `Optimism-corrected C` = app - opt, `Calibration slope (corrected)` = rowMeans(slope_b, na.rm = TRUE))
  pair <- function(a, b, lab) {
    i <- which(names(forms) == a); j <- which(names(forms) == b)
    dap <- app[j] - app[i]
    dopt <- mean((c_app_b[j, ] - c_test_b[j, ]) - (c_app_b[i, ] - c_test_b[i, ]), na.rm = TRUE)
    ci <- quantile(c_app_b[j, ] - c_app_b[i, ], c(.025, .975), na.rm = TRUE)
    an <- anova(fits[[i]], fits[[j]])
    tibble(Comparison = lab, `Delta C, apparent [95% bootstrap CI]` = f_ci(unname(dap), ci[[1]], ci[[2]], 3),
           `Delta C, optimism-corrected` = round(unname(dap) - dopt, 3),
           `LR chi-square` = round(an[2, "Chisq"], 2), df = an[2, "Df"], p = p_txt(an[2, ncol(an)]))
  }
  pairs <- bind_rows(pair("Covariates + volume", "Covariates + volume + GDS", "GDS added to volume"),
                     pair("Covariates + GDS", "Covariates + volume + GDS", "Volume added to GDS"),
                     pair("Covariates only", "Covariates + volume", "Volume added to covariates"),
                     pair("Covariates only", "Covariates + GDS", "GDS added to covariates"))
  calib <- function(fit, lab) {
    r <- risk_at(fit, d, 10)
    q <- cut(r, quantile(r, 0:5 / 5), include.lowest = TRUE, labels = FALSE)
    map_dfr(1:5, function(k) {
      dk <- d[q == k, ]; sf <- survfit(Surv(time, event) ~ 1, data = dk)
      tibble(Model = lab, `Risk group` = k, n = nrow(dk), `Mean predicted 10-year risk, %` = 100 * mean(r[q == k]),
             `Observed 10-year risk (Kaplan-Meier), %` = 100 * (1 - summary(sf, times = 10, extend = TRUE)$surv))
    })
  }
  list(d = d, fits = fits, models = models, pairs = pairs,
       calib = bind_rows(calib(fits[["Covariates + volume"]], "Covariates + volume"), calib(fits[["Covariates + volume + GDS"]], "Covariates + volume + GDS")))
}
set.seed(2026)
prog_res <- lapply(vol_sets, prog_run)

map_dfr(names(prog_res), function(nm) prog_res[[nm]]$models %>% mutate(`Volume predictors` = nm, .before = 1)) %>%
  mutate(across(c(AIC), ~ round(.x, 1)), across(c(`Apparent C`, `Optimism-corrected C`, `Calibration slope (corrected)`), ~ round(.x, 3))) %>%
  kable(caption = "Discrimination and calibration of the four nested Cox models for conversion. C = Harrell's concordance index (0.5 = chance); the optimism-corrected C and calibration slope come from the bootstrap. AIC: lower is better.")
map_dfr(names(prog_res), function(nm) prog_res[[nm]]$pairs %>% mutate(`Volume predictors` = nm, .before = 1)) %>%
  kable(caption = "Change in discrimination when a predictor is added (Delta C, with a percentile interval from resampling and refitting) and the likelihood-ratio test for the added term(s).")

cal <- prog_res[["Entorhinal + amygdala"]]$calib
cal %>% mutate(across(where(is.numeric), ~ round(.x, 1))) %>%
  kable(caption = "Predicted versus observed 10-year risk of conversion in fifths of predicted risk (entorhinal + amygdala models). Close agreement means good calibration.")
ggplot(cal, aes(`Mean predicted 10-year risk, %`, `Observed 10-year risk (Kaplan-Meier), %`, colour = Model)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey50") +
  geom_point(size = 2.4) + geom_line(linewidth = 0.6) +
  labs(x = "Mean predicted 10-year risk (%)", y = "Observed 10-year risk (%)", colour = NULL) +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom")

# runs only if: HAVE_DCURVES
if (HAVE_DCURVES) {
  pr <- prog_res[["Entorhinal + amygdala"]]
  dca_dat <- pr$d %>% mutate(r_cov = risk_at(pr$fits[["Covariates only"]], pr$d, 10), r_vol = risk_at(pr$fits[["Covariates + volume"]], pr$d, 10),
                             r_gds = risk_at(pr$fits[["Covariates + GDS"]], pr$d, 10), r_all = risk_at(pr$fits[["Covariates + volume + GDS"]], pr$d, 10))
  dc <- tryCatch(dcurves::dca(Surv(time, event) ~ r_cov + r_vol + r_gds + r_all, data = dca_dat, time = 10, thresholds = seq(0.05, 0.50, by = 0.01),
                              label = list(r_cov = "Covariates only", r_vol = "Covariates + volume", r_gds = "Covariates + GDS", r_all = "Covariates + volume + GDS")),
                 error = function(e) { cat("dcurves failed:", conditionMessage(e), "\n"); NULL })
  if (!is.null(dc)) {
    print(plot(dc, smooth = TRUE) + labs(caption = "Net benefit of acting on each model's predicted 10-year risk of conversion (entorhinal + amygdala models)."))
    dc_tab <- tibble::as_tibble(dc) %>% mutate(thr = round(threshold, 2)) %>% filter(thr %in% c(0.10, 0.15, 0.20, 0.30)) %>%
      transmute(`Risk threshold` = thr, Strategy = label, `Net benefit` = round(net_benefit, 3)) %>%
      tidyr::pivot_wider(names_from = `Risk threshold`, values_from = `Net benefit`, names_prefix = "At ")
    kable(dc_tab, caption = "Net benefit at selected risk thresholds (higher is better; 'Treat all' and 'Treat none' are the reference strategies).")
  }
}

# runs only if: !HAVE_DCURVES
if (!HAVE_DCURVES) {
  cat("Package dcurves is not installed; the decision curve is skipped (install.packages('dcurves')).\n")
}

## 6.7 H2 (post hoc), continued: GDS trajectories as predictors of conversion and of the declining MMSE class --------

# Instead of baseline depressive symptoms alone, this section uses how depressive symptoms change over
# time. The
# key design rule is that the exposure must be measured before the outcome it predicts, otherwise
# symptoms recorded as impairment develops would be built into the predictor. Two designs are used.
# (a) A time-varying Cox model: the conversion hazard in each interval between CDR visits is related
# to the
# participant's most recent GDS score recorded at least `lag` years earlier (lags of 0 and 1 year),
# and to the mean
# of all earlier GDS scores; this uses all participants and all follow-up. (b) Latent trajectory
# classes of
# GDS over the first 3 years (growth mixture model on the square root of the score), followed by a
# landmark analysis
# of conversion after year 3 and a comparison with the declining MMSE class from Section 6.5; this
# needs at least
# three GDS assessments in the window, so it uses a subset. Exploratory; no correction for
# multiplicity.

### (a) Time-varying, lagged GDS and conversion --------

tv_iv <- build_ipcw(df_cdr_long, ADMIN_YEARS)$data %>%
  select(OASISID, start, stop, event, all_of(setdiff(BASE_COVARS, "gds_any")),
         entorhinal_z, amygdala_z)

gds_tv <- gds %>%
  filter(!is.na(gds_total), OASISID %in% surv_df$OASISID) %>%
  inner_join(base_days, by = "OASISID") %>%
  mutate(tgds = (day - base_day) / 365.25) %>%
  filter(tgds >= -GDS_WINDOW_DAYS / 365.25) %>%
  arrange(OASISID, tgds) %>%
  group_by(OASISID) %>%
  mutate(gds_cum_mean = cummean(gds_total)) %>%
  ungroup() %>%
  transmute(OASISID, tgds, gds_prev = gds_total, gds_cum_mean)

# For each interval, the latest GDS assessment taken at least `lag` years before the interval starts
attach_gds <- function(iv, lag) {
  iv %>%
    mutate(ref = start - lag) %>%
    left_join(gds_tv, by = join_by(OASISID, closest(ref >= tgds)))
}

cox_tv <- function(lag, xvar, label, adj_vol = FALSE) {
  covars <- setdiff(BASE_COVARS, "gds_any")
  rhs <- c(xvar, covars, if (adj_vol) c("entorhinal_z", "amygdala_z"))
  dat <- attach_gds(tv_iv, lag) %>%
    select(OASISID, start, stop, event, all_of(rhs)) %>%
    drop_na()
  f <- as.formula(paste("Surv(start, stop, event) ~", paste(rhs, collapse = " + "), "+ cluster(OASISID)"))
  sm <- summary(coxph(f, data = dat))
  tibble(lag_years = lag, exposure = label,
         adjusted_for = ifelse(adj_vol, "covariates + both volumes", "primary covariates"),
         participants = n_distinct(dat$OASISID), intervals = nrow(dat), events = sum(dat$event),
         HR = sm$conf.int[xvar, "exp(coef)"], conf.low = sm$conf.int[xvar, "lower .95"],
         conf.high = sm$conf.int[xvar, "upper .95"], p = sm$coefficients[xvar, "Pr(>|z|)"])
}
tv_tab <- map_dfr(c(0, 1), function(l) {
  bind_rows(
    cox_tv(l, "gds_prev",     "Most recent earlier GDS score (per point)"),
    cox_tv(l, "gds_prev",     "Most recent earlier GDS score (per point)", TRUE),
    cox_tv(l, "gds_cum_mean", "Mean of all earlier GDS scores (per point)"),
    cox_tv(l, "gds_cum_mean", "Mean of all earlier GDS scores (per point)", TRUE))
})
kable(tv_tab %>% mutate(p = p_txt(p)), digits = 3,
      caption = "Time-varying Cox model for conversion: hazard ratio per GDS point for the most recent earlier GDS score, or the mean of all earlier scores, taken at least `lag_years` before each interval between CDR visits (intervals with no earlier score are excluded, so the 1-year lag drops early follow-up). Counting-process data with robust (cluster) standard errors; adjusted for the primary covariates (without the baseline-depression covariate) and, in the second row of each pair, baseline entorhinal and amygdala volume. The 1-year lag guards against symptoms recorded just before conversion, but reverse causation (symptoms rising as impairment begins) cannot be excluded. Exploratory; not multiplicity-adjusted.")

### (b) Latent trajectory classes of GDS --------

GDS_GMM_WINDOW     <- 3      # years of GDS used to define the trajectory; conversion is followed after this landmark
GDS_GMM_MIN_ASSESS <- 3      # minimum GDS assessments in the window
GDS_GMM_OK <- FALSE
gds_chosen_G <- NA_integer_

# runs only if: HAVE_LCMM && RUN_GMM
if (HAVE_LCMM && RUN_GMM) {
  library(lcmm)
  gdat <- gds %>%
    filter(!is.na(gds_total), OASISID %in% surv_df$OASISID) %>%
    inner_join(base_days, by = "OASISID") %>%
    mutate(t = (day - base_day) / 365.25) %>%
    filter(t >= -GDS_WINDOW_DAYS / 365.25, t <= GDS_GMM_WINDOW) %>%
    group_by(OASISID) %>%
    filter(n() >= GDS_GMM_MIN_ASSESS) %>%
    ungroup() %>%
    left_join(base %>% select(OASISID, age_c), by = "OASISID") %>%
    mutate(id = as.integer(factor(OASISID)), g = sqrt(gds_total)) %>%
    arrange(id, t) %>%
    as.data.frame()
  cat("Participants with >=", GDS_GMM_MIN_ASSESS, "GDS assessments in the window:", n_distinct(gdat$id),
      "| observations:", nrow(gdat), "\n")

  GDS_CACHE <- "gmm_gds_models.rds"
  gds_sig   <- list(n_obs = nrow(gdat), n_id = length(unique(gdat$id)), rep = GMM_REP, max_g = 3)
  gcached   <- if (file.exists(GDS_CACHE)) readRDS(GDS_CACHE) else NULL
  if (!is.null(gcached) && identical(gcached$sig, gds_sig)) {
    message("Loading cached GDS latent-class models from ", GDS_CACHE)
    gm1 <- gcached$gm1; gm2 <- gcached$gm2; gm3 <- gcached$gm3
  } else {
    set.seed(2026)
    message("Fitting GDS 1-class model ..."); gm1 <- hlme(g ~ t + age_c, random = ~ t, subject = "id", ng = 1, data = gdat)
    message("Fitting GDS 2-class model ...")
    gm2 <- gridsearch(rep = GMM_REP, maxiter = 30, minit = gm1,
                      hlme(g ~ t + age_c, mixture = ~ t, random = ~ t, subject = "id",
                           ng = 2, nwg = TRUE, data = gdat))
    message("Fitting GDS 3-class model ...")
    gm3 <- gridsearch(rep = GMM_REP, maxiter = 30, minit = gm1,
                      hlme(g ~ t + age_c, mixture = ~ t, random = ~ t, subject = "id",
                           ng = 3, nwg = TRUE, data = gdat))
    saveRDS(list(sig = gds_sig, gm1 = gm1, gm2 = gm2, gm3 = gm3), GDS_CACHE)
  }

  gds_gmm_tab <- as.data.frame(summarytable(gm1, gm2, gm3,
                                            which = c("G", "loglik", "npm", "BIC", "entropy", "%class")))
  kable(gds_gmm_tab, digits = 2, caption = "Growth mixture models of GDS (square-root scale) with 1 to 3 classes: log-likelihood, number of parameters, BIC, entropy and class sizes (%). GDS is a skewed score with a floor at 0, so a Gaussian model can over-extract classes.")

  gpct <- grep("^%class", names(gds_gmm_tab), value = TRUE)
  gds_gmm_tab$min_class_pct <- apply(gds_gmm_tab[, gpct, drop = FALSE], 1, min, na.rm = TRUE)
  gok <- gds_gmm_tab$G == 1 | (gds_gmm_tab$entropy >= 0.7 & gds_gmm_tab$min_class_pct >= 5)
  gds_chosen_G <- gds_gmm_tab$G[gok][which.min(gds_gmm_tab$BIC[gok])]
  GDS_GMM_OK   <- gds_chosen_G > 1
  cat("Selected number of GDS classes:", gds_chosen_G, "\n")
  if (!GDS_GMM_OK) cat("A single class is selected: no distinct GDS trajectory classes under the pre-specified rules; the class-based analyses are skipped.\n")
}

# runs only if: GDS_GMM_OK
if (GDS_GMM_OK) {
  gbest <- get(paste0("gm", gds_chosen_G))
  print(postprob(gbest))

  gnew <- data.frame(t = seq(0, GDS_GMM_WINDOW, by = 0.25), age_c = 0)
  gpy  <- predictY(gbest, gnew, var.time = "t")
  gpred <- as.data.frame(gpy$pred); gpred$t <- gnew$t
  gtraj <- gpred %>%
    pivot_longer(-t, names_to = "class_raw", values_to = "g_pred") %>%
    mutate(class_num = as.integer(str_extract(class_raw, "\\d+$")), gds_pred = pmax(g_pred, 0)^2)

  # label classes by mean predicted GDS (class 1 = lowest symptoms)
  gord <- gtraj %>% group_by(class_num) %>% summarise(m = mean(gds_pred), .groups = "drop") %>%
    arrange(m) %>% mutate(gds_class = paste0("GDS class ", row_number()))
  gtraj <- left_join(gtraj, gord, by = "class_num")

  ggplot(gtraj, aes(t, gds_pred, colour = gds_class)) +
    geom_line(linewidth = 1) +
    scale_colour_manual(values = theme_cols[seq_len(n_distinct(gtraj$gds_class))]) +
    labs(x = "Years from baseline", y = "Predicted GDS", colour = NULL) +
    theme_minimal(base_size = 11) + theme(legend.position = "bottom")
}

# runs only if: GDS_GMM_OK
if (GDS_GMM_OK) {
  gclass <- as.data.frame(gbest$pprob)[, c("id", "class")] %>%
    left_join(distinct(gdat, id, OASISID), by = "id") %>%
    left_join(gord %>% select(class_num, gds_class) %>% rename(class = class_num), by = "class") %>%
    select(OASISID, gds_class)

  glm_dat <- surv_df %>%
    inner_join(gclass, by = "OASISID") %>%
    filter(time > GDS_GMM_WINDOW) %>%
    mutate(time_lm = time - GDS_GMM_WINDOW,
           gds_class = factor(gds_class, levels = gord$gds_class))

  glm_dat %>%
    group_by(gds_class) %>%
    summarise(participants = n(), conversions = sum(event),
              pct_converted = round(100 * mean(event), 1), .groups = "drop") %>%
    kable(caption = "Landmark sample by latent GDS trajectory class: participants still event-free and followed at the 3-year landmark, and conversions afterwards.")

  gcovars <- setdiff(BASE_COVARS, "gds_any")
  cox_gclass <- function(adj_vol) {
    rhs <- c("gds_class", gcovars, if (adj_vol) c("entorhinal_z", "amygdala_z"))
    dat <- glm_dat %>% select(time_lm, event, all_of(rhs)) %>% drop_na()
    sm <- summary(coxph(as.formula(paste("Surv(time_lm, event) ~", paste(rhs, collapse = " + "))), data = dat))
    tms <- rownames(sm$coefficients)[str_starts(rownames(sm$coefficients), "gds_class")]
    tibble(adjusted_for = ifelse(adj_vol, "covariates + both volumes", "primary covariates"),
           term = tms, n = nrow(dat), events = sum(dat$event),
           HR = sm$conf.int[tms, "exp(coef)"], conf.low = sm$conf.int[tms, "lower .95"],
           conf.high = sm$conf.int[tms, "upper .95"], p = sm$coefficients[tms, "Pr(>|z|)"])
  }
  gclass_cox <- bind_rows(cox_gclass(FALSE), cox_gclass(TRUE))
  kable(gclass_cox %>% mutate(p = p_txt(p)), digits = 3,
        caption = "Landmark Cox analysis: hazard ratios for conversion after the landmark by latent GDS trajectory class (reference = class 1, no symptoms), adjusted for the primary covariates and, in the second set of rows, baseline volumes. Classes were assigned by most likely membership, so classification error biases estimates toward the null; participants need at least three GDS assessments, so the sample is a subset, and reverse causation is only partly addressed. Exploratory; not multiplicity-adjusted.")
}

# runs only if: GMM_OK && GDS_GMM_OK
if (GMM_OK && GDS_GMM_OK) {
  # Do the GDS trajectory classes relate to membership of the declining MMSE class (Section 6.5)?
  gm_dat <- class_dep %>%
    select(OASISID, declining, all_of(gcovars)) %>%
    inner_join(gclass, by = "OASISID") %>%
    mutate(gds_class = factor(gds_class, levels = gord$gds_class)) %>%
    drop_na()
  gm_fit <- glm(as.formula(paste("declining ~ gds_class +", paste(gcovars, collapse = " + "))),
                data = gm_dat, family = binomial)
  kable(broom::tidy(gm_fit, exponentiate = TRUE, conf.int = TRUE, conf.method = "wald") %>%
          filter(str_starts(term, "gds_class")) %>%
          transmute(term, n = nrow(gm_dat), declining_n = sum(gm_dat$declining),
                    OR = estimate, conf.low, conf.high, p = p_txt(p.value)),
        digits = 3,
        caption = "Logistic regression: odds of membership of the declining MMSE class (Section 6.5) by latent GDS trajectory class (reference = class 1, no symptoms), adjusted for the primary covariates. Only participants with enough GDS assessments to be classified are included, so the sample is a subset; both classifications are data-driven and uncertain. Exploratory; not multiplicity-adjusted.")
}

# 7. Aim 1: Conversion (H1: volume and conversion; Cox) --------

# The Cox model addresses H1 directly. Conversion (CDR >= 0.5) is a clinician-rated staging event, a
# different instrument from the MMSE outcome in Section 6, and the model handles differing follow-up
# lengths through censoring.

cox_primary <- run_cox_grid(surv_df, vols, dep_groups, label = "Cox")

# Secondary family = 6 tests of the volume hazard ratio; BH within family
cox_tab <- cox_primary$tab %>% mutate(q_fdr = p.adjust(p.value, method = "BH"))
show_cox(cox_tab, "SECONDARY: Cox hazard ratio of conversion per 1-SD higher baseline volume (H1: HR < 1), BH-adjusted across the 6 tests of the secondary family. Models with fewer than 10 events per parameter are exploratory. Proportional hazards are checked with Schoenfeld residuals; where the test is borderline the hazard ratio is an average over follow-up.")

cat("\nOverall events:", sum(surv_df$event), "\n")
surv_df %>%
  mutate(gds_any = as.character(gds_any)) %>%
  group_by(gds_any) %>% summarise(n = n(), events = sum(event), .groups = "drop") %>% kable()

# Scaled Schoenfeld residual plots for the volume term, full-sample models
for (v in vols) {
  z <- cox_primary$objs[[paste(v, "Full sample", sep = " | ")]]$zph
  if (!is.null(z)) {
    plot(z, var = 1, main = paste("Schoenfeld residuals:", v))
    abline(h = 0, lty = 2)
  }
}

## 7.1 Sensitivity: interval-censored and competing-risk models --------

# (a) Interval-censored Weibull proportional-hazards model (icenReg)
fit_icens <- function(data, vol, covars) {
  tryCatch({
    if (!HAVE_ICENREG) stop("icenReg is not installed")
    dat <- data %>% select(int_left, int_right, all_of(c(vol, covars))) %>% drop_na()
    f <- as.formula(paste("cbind(int_left, int_right) ~", paste(c(vol, covars), collapse = " + ")))
    fit <- icenReg::ic_par(f, data = dat, model = "ph", dist = "weibull")
    b  <- unname(coef(fit)[vol])
    se <- unname(sqrt(diag(vcov(fit)))[vol])
    tibble(n = nrow(dat), HR = exp(b), conf.low = exp(b - 1.96 * se),
           conf.high = exp(b + 1.96 * se), p.value = 2 * pnorm(-abs(b / se)))
  }, error = function(e) {
    message("Interval-censored model failed (", vol, "): ", conditionMessage(e))
    tibble(n = NA_integer_, HR = NA_real_, conf.low = NA_real_,
           conf.high = NA_real_, p.value = NA_real_)
  })
}

icens_tab <- expand_grid(vol = vols, group = dep_groups) %>%
  mutate(res = map2(vol, group, \(v, g) fit_icens(get_group_data(surv_df, g), v,
                                                   setdiff(BASE_COVARS, omit_for(g))))) %>%
  unnest(res) %>%
  mutate(region = sub("_z$", "", vol), analysis = "Interval-censored (Weibull PH)", .before = 1)
kable(icens_tab %>% select(region, group, n, HR, conf.low, conf.high, p.value),
      digits = 3, caption = "Interval-censored Weibull proportional-hazards models (sensitivity): conversion is only known to lie between two visits, so the event time is treated as an interval. Assumes a Weibull baseline hazard; not multiplicity-adjusted.")

# (b) Fine-Gray subdistribution hazard with death as a competing risk
fit_fg <- function(data, vol, covars) {
  tryCatch({
    dat <- data %>%
      mutate(
        death_t = AgeatDeath - baseline_age,                  # years from baseline CDR
        status = case_when(event == 1 ~ 1L,
                           !is.na(death_t) & death_t >= time ~ 2L,
                           TRUE ~ 0L),
        fg_time = pmax(if_else(status == 2L, death_t, time), 1e-6),
        status_f = factor(status, levels = 0:2, labels = c("censor", "conversion", "death"))
      ) %>%
      select(OASISID, fg_time, status_f, all_of(c(vol, covars))) %>%
      drop_na()
    fgd <- finegray(Surv(fg_time, status_f) ~ ., data = dat, etype = "conversion")
    f <- as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~",
                          paste(c(vol, covars), collapse = " + "), "+ cluster(OASISID)"))
    fit <- coxph(f, data = fgd, weights = fgwt)
    sm <- summary(fit)
    tibble(n = nrow(dat), conversions = sum(dat$status_f == "conversion"),
           deaths_competing = sum(dat$status_f == "death"),
           sHR = unname(sm$conf.int[vol, "exp(coef)"]),
           conf.low = unname(sm$conf.int[vol, "lower .95"]),
           conf.high = unname(sm$conf.int[vol, "upper .95"]),
           p.value = unname(sm$coefficients[vol, "Pr(>|z|)"]))
  }, error = function(e) {
    message("Fine-Gray model failed (", vol, "): ", conditionMessage(e))
    tibble(n = NA_integer_, conversions = NA_integer_, deaths_competing = NA_integer_,
           sHR = NA_real_, conf.low = NA_real_, conf.high = NA_real_, p.value = NA_real_)
  })
}

fg_tab <- tibble(region = character(), group = character(), n = integer(),
                 conversions = integer(), deaths_competing = integer(),
                 sHR = numeric(), conf.low = numeric(), conf.high = numeric(),
                 p.value = numeric())
if (any(!is.na(surv_df$AgeatDeath))) {
  fg_tab <- expand_grid(vol = vols, group = dep_groups) %>%
    mutate(res = map2(vol, group, \(v, g) fit_fg(get_group_data(surv_df, g), v,
                                                  setdiff(BASE_COVARS, omit_for(g))))) %>%
    unnest(res) %>%
    mutate(region = sub("_z$", "", vol)) %>%
    select(region, group, n, conversions, deaths_competing, sHR, conf.low, conf.high, p.value)
} else {
  message("No dates/ages of death available; Fine-Gray analysis skipped.")
}
kable(fg_tab, digits = 3, caption = "Fine-Gray subdistribution hazard ratios with death as a competing risk (sensitivity). Subdistribution HRs answer a different question (effect on cumulative incidence) than the cause-specific HRs in the main table; not multiplicity-adjusted.")

## 7.2 Sensitivity: IPCW Cox (informative censoring / loss to follow-up) --------

# The Cox model assumes censoring (loss to follow-up before conversion) is unrelated to
# impending conversion. Here the Cox model is re-fitted on counting-process data with
# stabilized inverse-probability-of-censoring weights, using the same attendance-model
# machinery and the same last-visit rules as Section 5.3, restricted to event-free visits.
# Robust (cluster) SEs are reported.

ipcw_primary <- build_ipcw(df_cdr_long, ADMIN_YEARS)
ipcw_data    <- ipcw_primary$data

cat("Counting-process intervals:", nrow(ipcw_data),
    "| participants:", n_distinct(ipcw_data$OASISID),
    "| conversions:", sum(ipcw_data$event), "\n")
cat("IPCW (stabilized, truncated): mean =", round(mean(ipcw_data$ipcw_sw_trunc, na.rm = TRUE), 2),
    " max =", round(max(ipcw_data$ipcw_sw_trunc, na.rm = TRUE), 2),
    " ESS =", round(ess(ipcw_data$ipcw_sw_trunc)), "\n")

kable(broom::tidy(ipcw_primary$fit$den_fit, conf.int = TRUE, exponentiate = TRUE) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))),
      caption = "Censoring (attendance) model among event-free visits (odds ratios), used to build the IPCW weights. Censoring = not attending the next visit before conversion; the same last-visit rules as the main attendance model apply.")

ipcw_tab <- expand_grid(vol = vols, group = dep_groups) %>%
  mutate(res = map2(vol, group, \(v, g) fit_cox_ipcw(get_group_data(ipcw_data, g), v,
                                                      setdiff(BASE_COVARS, omit_for(g))))) %>%
  unnest(res) %>%
  mutate(region = sub("_z$", "", vol), .before = 1)

ipcw_compare <- cox_tab %>%
  select(region, group, events_unw = events, HR_unweighted = HR,
         lcl_unw = conf.low, ucl_unw = conf.high, p_unweighted = p.value) %>%
  left_join(ipcw_tab %>%
              select(region, group, events_ipcw = events, HR_ipcw = HR,
                     lcl_ipcw = conf.low, ucl_ipcw = conf.high, p_ipcw = p.value),
            by = c("region", "group")) %>%
  mutate(pct_change_HR = 100 * (HR_ipcw - HR_unweighted) / HR_unweighted)
kable(ipcw_compare, digits = 3, caption = "Cox HR: standard vs IPCW-weighted (sensitivity; not FDR-adjusted). The standard Cox model assumes loss to follow-up is unrelated to impending conversion; IPCW relaxes this using observed predictors of attendance. IPCW cannot address censoring driven by unobserved factors, and its robust SEs ignore weight estimation.")

# 8. Sensitivity analyses (supportive; not FDR-adjusted) --------

# Four sensitivity analyses: unweighted GEE (8.1), never-converters (8.2), the definition of
# dropout (8.3) and cardiometabolic risk factors as additional covariates (8.5). The IPCW-weighted Cox
# model is in Section 7.2.

## 8.1 Unweighted GEE (assumes missing MMSE data are unrelated to prior outcomes) --------

unw_gee <- run_gee_grid(df_long, vols, dep_groups, label = "Sensitivity: unweighted GEE")
unw_key <- key_rows(unw_gee)

unw_compare <- primary_key %>%
  select(region, group, beta_weighted = estimate, p_weighted = p.value) %>%
  left_join(unw_key %>% select(region, group, beta_unweighted = estimate,
                               lcl_unw = conf.low, ucl_unw = conf.high,
                               p_unweighted = p.value),
            by = c("region", "group")) %>%
  mutate(pct_change = 100 * (beta_unweighted - beta_weighted) / abs(beta_weighted),
         same_sign = sign(beta_unweighted) == sign(beta_weighted),
         same_significance = (p_unweighted < 0.05) == (p_weighted < 0.05))
kable(unw_compare, digits = 4, caption = "Primary (stabilized IPW-GEE) vs unweighted GEE beta3 (sensitivity). The unweighted model assumes missing MMSE data do not depend on prior outcomes beyond the covariates. Neither analysis rules out MNAR.")

cat("Largest |% change| in beta3:", round(max(abs(unw_compare$pct_change)), 1), "%\n",
    "All estimates same sign:", all(unw_compare$same_sign), "\n",
    "All same nominal significance (p < 0.05):", all(unw_compare$same_significance), "\n")

## 8.2 Never-converters only --------

# MMSE decline and conversion may share information, so this asks whether the volume-by-time
# association persists once converters are removed (weighted, as in the primary analysis).

s_nc <- run_gee_grid(filter(df_long, converted == 0), vols, dep_groups,
                     label = "Never-converters only", weight_col = "sw_trunc")
show_gee(key_rows(s_nc), "Never-converters only (weighted): GEE volume x time (beta3). Exploratory subgroup analysis; not multiplicity-adjusted.")

## 8.3 Sensitivity to the definition of dropout (last-visit artifact) --------

# `ADMIN_YEARS` is the follow-up time after which a last visit is treated as the administrative
# end of follow-up instead of dropout (`Inf` = every non-death last visit is dropout). The table
# shows the visit-level result (p for the previous MMSE score) and the weighted beta3 under each
# definition. If the estimates are stable, the conclusions do not hinge on this unidentifiable choice.

def_grid <- map_dfr(ADMIN_YEARS_GRID, function(a) {
  w <- make_ipw(df_long, a)
  d <- attach_weights(df_long, w$w)
  res <- run_gee_grid(d, vols, dep_groups, label = "def", weight_col = "sw_trunc") %>%
    key_rows() %>%
    transmute(region, group, estimate, conf.low, conf.high, p = p.value)
  prev <- broom::tidy(w$fit$den_fit, exponentiate = TRUE) %>% filter(term == "prev_outcome")
  res %>% mutate(admin_years = a,
                 dropout_events = w$n_dropout,
                 max_sw_trunc = max(d$sw_trunc, na.rm = TRUE),
                 ess = ess(d$sw_trunc),
                 or_prev_outcome = prev$estimate, p_prev_outcome = prev$p.value,
                 .before = 1)
})
kable(def_grid %>% mutate(p = p_txt(p), p_prev_outcome = p_txt(p_prev_outcome)),
      digits = 3, caption = "Stabilized IPW-GEE beta3 under alternative dropout definitions (admin_years = follow-up time after which a last MMSE observation is treated as administrative; Inf = every last observation not followed by death counts as dropout). dropout_events = 'no next visit' events in the attendance model; or_prev_outcome and p_prev_outcome = the visit-level test of the previous MMSE score. admin_years = 5 was chosen after initial runs; disclose this.")

## 8.4 Precision and power of the depression-interaction tests --------

# A non-significant interaction is only informative if the analysis could have detected a meaningful
# difference. This section reports, from the standard errors actually obtained, (a) the smallest
# difference
# between depressive-symptom groups that the tests could detect with 80% power (two-sided alpha =
# 0.05),
# (b) the power to detect a difference as large as the overall volume association, and (c) the power
# within each stratum to detect the full-sample effect size. These are design-based sensitivity
# calculations that use the observed standard errors and the full-sample effect as the target; they
# are not "observed power" computed from each estimate's own p-value, and they are not adjusted for
# multiplicity.

z_a   <- qnorm(0.975)
z_b80 <- qnorm(0.80)
pow <- function(delta, se) pnorm(abs(delta) / se - z_a) + pnorm(-abs(delta) / se - z_a)
is_binary <- function(x) str_detect(x, "Prespecified")

# ---- (a), (b): interaction tests, GEE ----
full_beta3 <- primary_key %>% filter(group == "Full sample") %>%
  select(region, overall_beta3 = estimate)

power_gee_int <- bind_rows(
  threeway    %>% transmute(region, coding = "Prespecified: GDS >= 1 vs 0", se = std.error),
  gds_gee_int %>% transmute(region, coding, se = std.error)) %>%
  left_join(full_beta3, by = "region") %>%
  mutate(smallest_detectable_80 = (z_a + z_b80) * se,
         as_multiple_of_overall = if_else(is_binary(coding),
                                          smallest_detectable_80 / abs(overall_beta3), NA_real_),
         power_for_overall_sized_diff = if_else(is_binary(coding),
                                                pow(overall_beta3, se), NA_real_)) %>%
  select(region, coding, se, smallest_detectable_80, overall_beta3,
         as_multiple_of_overall, power_for_overall_sized_diff)
kable(power_gee_int, digits = 3, caption = "Precision of the depression interaction in the weighted GEE. smallest_detectable_80 = the smallest change in beta3 (per unit of the depression variable) detectable with 80% power; for the binary coding it is also expressed as a multiple of the overall beta3 and as the power to detect a difference exactly as large as the overall association.")

# ---- (a), (b): interaction tests, Cox ----
cox_pre <- map_dfr(vols, function(v) {
  covars <- setdiff(BASE_COVARS, "gds_any")
  dat <- surv_df %>% select(time, event, all_of(c(v, "gds_any", covars))) %>% drop_na()
  f <- as.formula(paste("Surv(time, event) ~", v, "* gds_any +", paste(covars, collapse = " + ")))
  sm <- summary(coxph(f, data = dat))
  int_term <- paste0(v, ":gds_anyAny")
  tibble(region = sub("_z$", "", v), coding = "Prespecified: GDS >= 1 vs 0",
         se = unname(sm$coefficients[int_term, "se(coef)"]))
})

power_cox_int <- bind_rows(
  cox_pre,
  gds_cox_int %>% transmute(region, coding,
                            se = (log(conf.high) - log(conf.low)) / (2 * z_a))) %>%
  left_join(cox_tab %>% filter(group == "Full sample") %>%
              transmute(region, overall_logHR = log(HR)), by = "region") %>%
  mutate(smallest_detectable_ratio_80 = exp((z_a + z_b80) * se),
         power_for_overall_sized_diff = if_else(is_binary(coding),
                                                pow(overall_logHR, se), NA_real_)) %>%
  select(region, coding, se, smallest_detectable_ratio_80, overall_logHR,
         power_for_overall_sized_diff)
kable(power_cox_int, digits = 3, caption = "Precision of the depression interaction in the Cox models. se = standard error of the log ratio of hazard ratios; smallest_detectable_ratio_80 = the smallest ratio of hazard ratios between groups (per unit of the depression variable) detectable with 80% power.")

# ---- (c): power within each stratum to detect the full-sample effect ----
power_strata <- bind_rows(
  primary_key %>%
    transmute(outcome = "MMSE slope (GEE)", region, group,
              se = (conf.high - conf.low) / (2 * z_a)) %>%
    left_join(rename(full_beta3, effect = overall_beta3), by = "region"),
  cox_tab %>%
    transmute(outcome = "Conversion (Cox)", region, group,
              se = (log(conf.high) - log(conf.low)) / (2 * z_a)) %>%
    left_join(cox_tab %>% filter(group == "Full sample") %>%
                transmute(region, effect = log(HR)), by = "region")) %>%
  mutate(power_for_full_sample_effect = pow(effect, se))
kable(power_strata, digits = 3, caption = "Power within each depression stratum to detect an association as large as the full-sample effect (beta3 for the GEE; log hazard ratio for Cox), using that stratum's standard error. Power is computed from observed standard errors and the full-sample effect, not from each stratum's own estimate.")

## 8.5 Sensitivity: cardiometabolic risk factors as additional covariates --------

# Hypertension, high cholesterol, diabetes and smoking (from the UDS A5 health history; coded "No" or
# "Yes" for recent or
# remote) and BMI are potential confounders of both depressive symptoms and cognitive outcomes, but
# they also lie partly on
# the pathway from vascular disease to brain atrophy, so adjusting for them can over-adjust. They are
# therefore a
# sensitivity analysis and not part of the primary covariate set. Participants with a missing value on
# any of them are
# dropped, so every comparison below is made in the same restricted sample: the primary-covariate
# model and the
# cardiometabolic-adjusted model are fitted to the same people, which separates the effect of the
# covariates from the effect
# of losing participants. The first row of each H1 block shows the primary estimate in the full Cox
# sample for reference.
# "Strength relative to primary covariates" is 100 x log(HR in the model) / log(HR with primary
# covariates): 100% means
# unchanged, more than 100% a stronger association, less than 100% a weaker one.

CM_COVARS <- c("ht_binary", "hypercho_binary", "diabetes_binary", "smoking_ever")
cm_ids <- surv_df %>% filter(if_all(all_of(c(CM_COVARS, "BMI_c")), ~ !is.na(.x))) %>% pull(OASISID)
cat("Participants with every cardiometabolic covariate:", length(cm_ids), "of", nrow(surv_df), "in the Cox sample (",
    round(100 * length(cm_ids) / nrow(surv_df), 1), "%)\n")
cm_dat <- surv_df %>% filter(OASISID %in% cm_ids)
cm_models <- list(`Primary covariates` = BASE_COVARS,
                  `+ hypertension, high cholesterol, diabetes, smoking` = c(BASE_COVARS, CM_COVARS),
                  `+ the above and BMI` = c(BASE_COVARS, CM_COVARS, "BMI_c"))

# ---- (a) H1: volume and conversion (Cox) ----
h1_cm <- map_dfr(vols, function(v) {
  imap_dfr(cm_models, function(cv, nm) mutate(fit_cox(cm_dat, v, cv)$row, model = nm)) %>%
    mutate(region = sub("_.*$", "", v), .before = 1)
}) %>%
  group_by(region) %>%
  mutate(strength = round(100 * log(HR) / log(HR[model == "Primary covariates"]), 0)) %>% ungroup()
h1_ref <- cox_tab %>% filter(group == "Full sample") %>%
  transmute(region, model = "Primary covariates, full Cox sample (reference)", n, events, HR, conf.low, conf.high, p.value, strength = NA_real_)
bind_rows(h1_ref, h1_cm %>% select(region, model, n, events, HR, conf.low, conf.high, p.value, strength)) %>%
  arrange(region, desc(model == "Primary covariates, full Cox sample (reference)"), match(model, names(cm_models))) %>%
  transmute(Region = region, Model = model, n, Events = events,
            `HR per +1 SD [95% CI]` = sprintf("%.2f [%.2f, %.2f]", HR, conf.low, conf.high), p = p_txt(p.value),
            `Strength relative to primary covariates (%)` = strength) %>%
  kable(caption = "H1 sensitivity: hazard ratio of conversion per 1-SD higher baseline volume with and without cardiometabolic covariates, in the same restricted sample.")

# ---- (b) H2 (post hoc): course of depressive symptoms and conversion (landmark Cox) ----
lm_cm <- lm_dat %>% filter(OASISID %in% cm_ids)
cox_course_cm <- function(exposure, label, extra = NULL, add_cm = FALSE) {
  rhs <- c(exposure, extra, covars_c, if (add_cm) CM_COVARS)
  dat <- lm_cm %>% select(time_lm, event, all_of(rhs)) %>% drop_na()
  fit <- coxph(as.formula(paste("Surv(time_lm, event) ~", paste(rhs, collapse = " + "))), data = dat)
  sm <- summary(fit); terms <- rownames(sm$coefficients)[str_starts(rownames(sm$coefficients), exposure)]
  tibble(exposure = label, volume_adjusted = ifelse(any(vol_adj %in% extra), "yes", "no"),
         cardiometabolic = ifelse(add_cm, "yes", "no"), term = terms, n = fit$n, events = fit$nevent,
         HR = sm$conf.int[terms, "exp(coef)"], conf.low = sm$conf.int[terms, "lower .95"],
         conf.high = sm$conf.int[terms, "upper .95"], p = sm$coefficients[terms, "Pr(>|z|)"])
}
h2_cm <- map_dfr(list(c("persistence", "Persistence (vs none)"), c("mean_gds", "Mean GDS over window (per point)")), function(e)
  map_dfr(list(NULL, vol_adj), function(ex) map_dfr(c(FALSE, TRUE), function(cm) cox_course_cm(e[1], e[2], ex, cm))))
h2_cm %>% transmute(Exposure = exposure, Term = sub("^(persistence|mean_gds)", "", term), `Adjusted for volume` = volume_adjusted,
                    `Cardiometabolic covariates` = cardiometabolic, n, Events = events,
                    `HR [95% CI]` = sprintf("%.2f [%.2f, %.2f]", HR, conf.low, conf.high), p = p_txt(p)) %>%
  kable(caption = "H2 sensitivity: course of depressive symptoms and conversion after the landmark, with and without cardiometabolic covariates, in the same restricted sample.")

# ---- (c) H3 (post hoc): joint effect of low volume and depressive symptoms (GDS >= 1) ----
surv_reri_cm <- surv_reri %>% filter(OASISID %in% cm_ids)
h3_cm <- bind_rows(
  mutate(reri_fit("entorhinal", "dep_ge1", "GDS >= 1", data = surv_reri_cm), model = "Primary covariates"),
  mutate(reri_fit("entorhinal", "dep_ge1", "GDS >= 1", CM_COVARS, surv_reri_cm), model = "+ cardiometabolic covariates"),
  mutate(reri_fit("amygdala", "dep_ge1", "GDS >= 1", data = surv_reri_cm), model = "Primary covariates"),
  mutate(reri_fit("amygdala", "dep_ge1", "GDS >= 1", CM_COVARS, surv_reri_cm), model = "+ cardiometabolic covariates"))
h3_cm %>% transmute(Region = region, Model = model, n, Events = events,
                    `HR, both vs neither [95% CI]` = sprintf("%.2f [%.2f, %.2f]", HR_both, HR_both_low, HR_both_high),
                    `RERI [95% CI]` = sprintf("%.2f [%.2f, %.2f]", RERI, RERI_low, RERI_high)) %>%
  kable(caption = "H3 sensitivity: joint effect of low volume and depressive symptoms (GDS >= 1), with and without cardiometabolic covariates, in the same restricted sample.")

# ---- (d) H4: volume and MMSE slope (weighted GEE), full sample ----
df_cm <- df_long %>% filter(OASISID %in% cm_ids)
h4_cm <- bind_rows(
  mutate(run_gee_grid(df_cm, vols, "Full sample", label = "primary", weight_col = "sw_trunc"), model = "Primary covariates"),
  mutate(run_gee_grid(df_cm, vols, "Full sample", label = "cardiometabolic", extra_covars = CM_COVARS, weight_col = "sw_trunc"),
         model = "+ cardiometabolic covariates")) %>%
  key_rows() %>%
  transmute(Region = region, Model = model, `Participants` = n_id, Observations = n_obs,
            `beta3 [95% CI]` = sprintf("%.4f [%.4f, %.4f]", estimate, conf.low, conf.high), p = p_txt(p.value))
kable(h4_cm, caption = "H4 sensitivity: volume-by-time association (beta3) in the stabilized IPW-GEE with and without cardiometabolic covariates, in the same restricted sample.")

# How to read this section. If the hazard ratios and beta3 estimates change little (strength close to
# 100%) and the
# intervals tell the same story, the findings are not explained by these risk factors. A weaker
# association after adjustment
# would be consistent with cardiometabolic factors confounding it or lying on the pathway (so it
# should not be read as
# proof of either). The latent-class analyses (H5) and the time-varying GDS models are not repeated
# here.

## 8.6 Comparator: hippocampus --------

# The primary exposures are entorhinal and amygdala volume. The hippocampus is the best-studied medial
# temporal region,
# so a reviewer will ask how it compares. This section repeats the three headline associations
# (conversion, MMSE slope,
# declining-class membership) for the hippocampus in the same participants and with the same
# covariates, and asks whether
# the depressive-symptom course findings hold when the hippocampus is added as an adjustment. The
# hippocampus was not used to
# select participants or scans, so the analytic sample is unchanged. These are comparisons, not new
# tests: no correction for
# multiplicity.

vols3 <- c("entorhinal_z", "amygdala_z", "hippocampus_z")
f3 <- function(e, l, h, d = 2) sprintf(paste0("%.", d, "f [%.", d, "f, %.", d, "f]"), e, l, h)
cat("Correlation between the three baseline volumes (analytic sample):\n")
print(round(cor(surv_df[, vols3], use = "pairwise.complete.obs"), 2))

# --- conversion (Cox), full sample ---
h1_h <- map_dfr(vols3, function(v) fit_cox(surv_df, v, BASE_COVARS)$row %>% mutate(region = sub("_z$", "", v), .before = 1))

# --- MMSE slope (weighted GEE; the weights come from the primary attendance model), full sample ---
h4_h <- run_gee_grid(df_long, vols3, "Full sample", label = "comparator", weight_col = "sw_trunc") %>% key_rows()

# --- declining-class membership (most likely class; same approach as Section 6.5) ---
if (exists("class_df") && "class_f" %in% names(class_df)) {
  class_h_df <- class_df %>% select(-any_of("hippocampus_z")) %>%
    left_join(base %>% select(OASISID, hippocampus_z), by = "OASISID")
  h5_h <- map_dfr(vols3, function(v) {
    fit <- nnet::multinom(as.formula(paste("class_f ~", v, "+", paste(BASE_COVARS, collapse = " + "))),
                          data = class_h_df, trace = FALSE)
    broom::tidy(fit, conf.int = TRUE, exponentiate = TRUE) %>% filter(term == v) %>%
      mutate(region = sub("_z$", "", v), .before = 1)
  })
} else h5_h <- tibble(region = sub("_z$", "", vols3), estimate = NA_real_, conf.low = NA_real_, conf.high = NA_real_, p.value = NA_real_)

comp_tab <- tibble(region = sub("_z$", "", vols3)) %>%
  left_join(h1_h %>% transmute(region, n, events, cox = f3(HR, conf.low, conf.high), cox_p = p_txt(p.value)), by = "region") %>%
  left_join(h4_h %>% transmute(region, gee = f3(estimate, conf.low, conf.high, 3), gee_p = p_txt(p.value)), by = "region") %>%
  left_join(h5_h %>% transmute(region, cls = f3(estimate, conf.low, conf.high), cls_p = p_txt(p.value)), by = "region")
kable(comp_tab %>% transmute(Region = region, n, Events = events,
                             `Conversion HR per +1 SD [95% CI]` = cox, p = cox_p,
                             `MMSE slope difference, beta3 [95% CI]` = gee, `p (beta3)` = gee_p,
                             `Declining class OR per +1 SD [95% CI]` = cls, `p (class)` = cls_p),
      caption = "Hippocampus as a comparator: each region modeled on its own, full sample, primary covariates (age, sex, race, education, APOE e4, baseline GDS >= 1). The IPW-GEE weights are the primary weights.")

# --- do the depressive-symptom course findings hold with the hippocampus in the model? (landmark Cox, Section 6.6b) ---
cox_course_h <- function(exposure, label, extra = NULL, adj_label = "primary covariates") {
  rhs <- c(exposure, extra, covars_c)
  dat <- lm_dat %>% select(time_lm, event, all_of(rhs)) %>% drop_na()
  fit <- coxph(as.formula(paste("Surv(time_lm, event) ~", paste(rhs, collapse = " + "))), data = dat)
  sm  <- summary(fit); terms <- rownames(sm$coefficients)[str_starts(rownames(sm$coefficients), exposure)]
  tibble(exposure = label, adjusted_for = adj_label, term = terms, n = fit$n, events = fit$nevent,
         HR = sm$conf.int[terms, "exp(coef)"], conf.low = sm$conf.int[terms, "lower .95"],
         conf.high = sm$conf.int[terms, "upper .95"], p = sm$coefficients[terms, "Pr(>|z|)"])
}
course_h <- map_dfr(list(c("persistence", "Persistence (vs none)"), c("mean_gds", "Mean GDS over window (per point)")), function(e)
  bind_rows(cox_course_h(e[1], e[2]),
            cox_course_h(e[1], e[2], "hippocampus_z", "+ hippocampus"),
            cox_course_h(e[1], e[2], c("entorhinal_z", "amygdala_z"), "+ entorhinal and amygdala"),
            cox_course_h(e[1], e[2], vols3, "+ all three volumes")))
kable(course_h %>% transmute(Exposure = exposure, Term = sub("^(persistence|mean_gds)", "", term), `Adjusted for` = adjusted_for, n, Events = events,
                             `HR [95% CI]` = f3(HR, conf.low, conf.high), p = p_txt(p)),
      caption = "Landmark Cox analysis of the course of depressive symptoms with different volume adjustments. If the hazard ratios barely move when the hippocampus is added, the depressive-symptom findings are not explained by the hippocampus either.")

## 8.7 Sensitivity: the GDS memory-complaint item in the conversion analyses --------

# GDS item 10 ("Do you feel you have more problems with memory than most?") can reflect early
# cognitive change, so a
# depressive-symptom score that includes it may partly predict conversion for that reason. Section 6.5
# already removes it
# for the declining-class analysis; this section does the same for the conversion analyses. In each
# pair of models the
# version with and without item 10 is fitted in exactly the same participants, so any difference comes
# from the item and not
# from a different sample. Exploratory; no correction for multiplicity.

# (a) the covariate in the volume models: baseline GDS >= 1 with and without item 10
surv_nm <- surv_df %>%
  mutate(gds_nm = gds_total - memprob,
         gds_any_nm = factor(case_when(is.na(gds_nm) ~ NA_character_, gds_nm == 0 ~ "None", TRUE ~ "Any"), levels = c("None", "Any")))
dat_nm <- surv_nm %>% filter(!is.na(gds_any_nm))
cov_nm <- c(setdiff(BASE_COVARS, "gds_any"), "gds_any_nm")
h1_nm <- map_dfr(vols, function(v) bind_rows(
  mutate(fit_cox(dat_nm, v, BASE_COVARS)$row, version = "Baseline GDS >= 1 including item 10 (primary)"),
  mutate(fit_cox(dat_nm, v, cov_nm)$row,      version = "Baseline GDS >= 1 excluding item 10")) %>%
  mutate(region = sub("_z$", "", v), .before = 1))
kable(h1_nm %>% transmute(Region = region, `Depression covariate` = version, n, Events = events,
                          `HR per +1 SD [95% CI]` = sprintf("%.2f [%.2f, %.2f]", HR, conf.low, conf.high), p = p_txt(p.value)),
      caption = "H1 with the baseline depression covariate computed with and without item 10, same participants.")

# (b) landmark analysis: course of depressive symptoms with and without item 10 (same assessments)
gds_win_nm <- gds_win %>% filter(!is.na(memprob)) %>% mutate(gds_nm = gds_total - memprob)
make_course <- function(d, v) d %>%
  group_by(OASISID) %>%
  summarise(n_assess = n(), n_pos = sum(.data[[v]] >= 1), mean_x = mean(.data[[v]]), .groups = "drop") %>%
  filter(n_assess >= 2) %>%
  mutate(persistence = factor(case_when(n_pos == 0 ~ "None", n_pos == n_assess ~ "Persistent", TRUE ~ "Intermittent"),
                              levels = c("None", "Intermittent", "Persistent")))
cox_lm2 <- function(course_df, exposure, label, version, adj_vol = FALSE) {
  d <- surv_df %>% inner_join(course_df %>% select(OASISID, persistence, mean_x), by = "OASISID") %>%
    filter(time > LANDMARK_YEARS) %>% mutate(time_lm = time - LANDMARK_YEARS)
  rhs <- c(exposure, covars_c, if (adj_vol) vol_adj)
  dat <- d %>% select(time_lm, event, all_of(rhs)) %>% drop_na()
  fit <- coxph(as.formula(paste("Surv(time_lm, event) ~", paste(rhs, collapse = " + "))), data = dat)
  sm  <- summary(fit); terms <- rownames(sm$coefficients)[str_starts(rownames(sm$coefficients), exposure)]
  tibble(exposure = label, version = version, adjusted_for = ifelse(adj_vol, "covariates + both volumes", "primary covariates"),
         term = terms, n = fit$n, events = fit$nevent, HR = sm$conf.int[terms, "exp(coef)"],
         conf.low = sm$conf.int[terms, "lower .95"], conf.high = sm$conf.int[terms, "upper .95"],
         p = sm$coefficients[terms, "Pr(>|z|)"])
}
course_inc <- make_course(gds_win_nm, "gds_total"); course_exc <- make_course(gds_win_nm, "gds_nm")
lm_item10 <- bind_rows(
  map_dfr(c(FALSE, TRUE), function(a) bind_rows(
    cox_lm2(course_inc, "persistence", "Persistence (vs none)", "Including item 10", a),
    cox_lm2(course_exc, "persistence", "Persistence (vs none)", "Excluding item 10", a),
    cox_lm2(course_inc, "mean_x", "Mean GDS over window (per point)", "Including item 10", a),
    cox_lm2(course_exc, "mean_x", "Mean GDS over window (per point)", "Excluding item 10", a))))
kable(lm_item10 %>% transmute(Exposure = exposure, Term = sub("^(persistence|mean_x)", "", term), `GDS score` = version,
                              `Adjusted for` = adjusted_for, n, Events = events,
                              `HR [95% CI]` = sprintf("%.2f [%.2f, %.2f]", HR, conf.low, conf.high), p = p_txt(p)),
      caption = "Landmark Cox analysis of the course of depressive symptoms with and without GDS item 10, same participants and assessments.")

# (c) time-varying Cox: most recent earlier GDS score (lag 1 year) with and without item 10
gds_tv2 <- gds %>%
  filter(!is.na(gds_total), !is.na(memprob), OASISID %in% surv_df$OASISID) %>%
  inner_join(base_days, by = "OASISID") %>%
  mutate(tgds = (day - base_day) / 365.25) %>% filter(tgds >= -GDS_WINDOW_DAYS / 365.25) %>%
  arrange(OASISID, tgds) %>%
  transmute(OASISID, tgds, gds_inc = gds_total, gds_exc = gds_total - memprob)
cox_tv2 <- function(lag, xvar, version, adj_vol = FALSE) {
  rhs <- c(xvar, covars_c, if (adj_vol) vol_adj)
  dat <- tv_iv %>% mutate(ref = start - lag) %>%
    left_join(gds_tv2, by = join_by(OASISID, closest(ref >= tgds))) %>%
    select(OASISID, start, stop, event, all_of(rhs)) %>% drop_na()
  sm <- summary(coxph(as.formula(paste("Surv(start, stop, event) ~", paste(rhs, collapse = " + "), "+ cluster(OASISID)")), data = dat))
  tibble(lag_years = lag, version = version, adjusted_for = ifelse(adj_vol, "covariates + both volumes", "primary covariates"),
         participants = n_distinct(dat$OASISID), events = sum(dat$event),
         HR = sm$conf.int[xvar, "exp(coef)"], conf.low = sm$conf.int[xvar, "lower .95"],
         conf.high = sm$conf.int[xvar, "upper .95"], p = sm$coefficients[xvar, "Pr(>|z|)"])
}
tv_item10 <- map_dfr(c(FALSE, TRUE), function(a) bind_rows(
  cox_tv2(1, "gds_inc", "Including item 10", a), cox_tv2(1, "gds_exc", "Excluding item 10", a)))
kable(tv_item10 %>% transmute(`Lag (years)` = lag_years, `GDS score` = version, `Adjusted for` = adjusted_for, Participants = participants,
                              Events = events, `HR per GDS point [95% CI]` = sprintf("%.2f [%.2f, %.2f]", HR, conf.low, conf.high), p = p_txt(p)),
      caption = "Time-varying Cox model: hazard ratio per point of the most recent GDS score recorded at least 1 year earlier, with and without item 10, same intervals.")

## 8.8 Sensitivity: MRI field strength --------

# OASIS-3 scans came from several Siemens scanners at 1.5T and 3T, and FreeSurfer 5.0 or 5.1 was used
# for the 1.5T scans and
# 5.3 for the 3T scans (OASIS-3 Imaging Methods and Data Dictionary v2.3). Volumes can differ
# systematically between
# scanners, and the primary models do not adjust for this. This section reads the scan-level scanner
# information from
# `OASIS3_MR_json.csv`, derives field strength, and repeats the headline volume analyses with field
# strength as a covariate in
# the same participants. The chunk prints the columns it finds so the mapping can be checked; if the
# file has no usable scanner
# field it says so and stops.

mrj <- tryCatch(rd("OASIS3_MR_json.csv"), error = function(e) NULL)
fs_ok <- FALSE
if (is.null(mrj)) {
  cat("OASIS3_MR_json.csv could not be read, so the field-strength sensitivity analysis is skipped.\n")
} else {
  cat("Columns in OASIS3_MR_json.csv:\n"); print(names(mrj))
  sess_col  <- names(mrj)[vapply(mrj, function(x) any(grepl("OAS3\\d{4}_MR_d\\d+", as.character(x))), logical(1))][1]
  fs_col    <- names(mrj)[str_detect(names(mrj), regex("field.?strength|tesla|magnetic", ignore_case = TRUE))][1]
  model_col <- names(mrj)[str_detect(names(mrj), regex("model|scanner|device|manufactur", ignore_case = TRUE))]
  cat("\nSession column:", sess_col, "| field-strength column:", fs_col, "| model columns:", paste(model_col, collapse = ", "), "\n")
  if (!is.na(sess_col)) {
    mrj2 <- mrj %>% mutate(mr_session = str_extract(as.character(.data[[sess_col]]), "OAS3\\d{4}_MR_d\\d+"))
    field_t <- if (!is.na(fs_col)) suppressWarnings(as.numeric(mrj2[[fs_col]])) else {
      txt <- if (length(model_col)) apply(mrj2[, model_col, drop = FALSE], 1, paste, collapse = " ") else rep("", nrow(mrj2))
      case_when(str_detect(txt, regex("Vision|Sonata|Avanto", ignore_case = TRUE)) ~ 1.5,
                str_detect(txt, regex("Trio|mMR|Biograph|Prisma|Vida", ignore_case = TRUE)) ~ 3, TRUE ~ NA_real_)
    }
    fs_tab <- mrj2 %>% mutate(field_t = field_t) %>% filter(!is.na(mr_session), !is.na(field_t)) %>%
      group_by(mr_session) %>% summarise(field_t = first(field_t), .groups = "drop") %>%
      mutate(field_strength = factor(if_else(field_t < 2, "1.5T", "3T"), levels = c("3T", "1.5T")))
    fs_ok <- nrow(fs_tab) > 0
  }
  if (!fs_ok) cat("\nNo usable field-strength information was found; the analysis is skipped.\n")
}

# runs only if: fs_ok
if (fs_ok) {
  surv_fs <- surv_df %>% left_join(fs_tab %>% select(mr_session, field_strength), by = "mr_session") %>% filter(!is.na(field_strength))
  cat("Participants with a field-strength value:", nrow(surv_fs), "of", nrow(surv_df), "\n")
  surv_fs %>% group_by(`Field strength` = field_strength) %>%
    summarise(Participants = n(), Conversions = sum(event), `Converted, %` = round(100 * mean(event), 1),
              `Entorhinal volume, mean z` = round(mean(entorhinal_z, na.rm = TRUE), 2),
              `Amygdala volume, mean z` = round(mean(amygdala_z, na.rm = TRUE), 2),
              `Age, mean` = round(mean(baseline_age, na.rm = TRUE), 1), .groups = "drop") %>%
    kable(caption = "Analytic sample by MRI field strength. Differences in mean volume by field strength may reflect scanner effects, cohort differences between projects, or both.")

  h1_fs <- map_dfr(vols, function(v) bind_rows(
    mutate(fit_cox(surv_fs, v, BASE_COVARS)$row, model = "Primary covariates"),
    mutate(fit_cox(surv_fs, v, c(BASE_COVARS, "field_strength"))$row, model = "+ field strength")) %>%
    mutate(region = sub("_z$", "", v), .before = 1))
  kable(h1_fs %>% transmute(Region = region, Model = model, n, Events = events,
                            `HR per +1 SD [95% CI]` = sprintf("%.2f [%.2f, %.2f]", HR, conf.low, conf.high), p = p_txt(p.value)),
        caption = "H1 with and without field strength as a covariate, same participants.")

  df_fs <- df_long %>% left_join(fs_tab %>% select(mr_session, field_strength), by = "mr_session") %>% filter(!is.na(field_strength))
  h4_fs <- bind_rows(
    mutate(run_gee_grid(df_fs, vols, "Full sample", label = "primary", weight_col = "sw_trunc"), model = "Primary covariates"),
    mutate(run_gee_grid(df_fs, vols, "Full sample", label = "field strength", extra_covars = "field_strength", weight_col = "sw_trunc"),
           model = "+ field strength")) %>% key_rows()
  kable(h4_fs %>% transmute(Region = region, Model = model, Participants = n_id, Observations = n_obs,
                            `beta3 [95% CI]` = sprintf("%.4f [%.4f, %.4f]", estimate, conf.low, conf.high), p = p_txt(p.value)),
        caption = "H4 with and without field strength as a covariate (weighted GEE), same participants.")
}

## 8.9 Sustained versus not-sustained conversion --------

# Conversion is defined as the first CDR >= 0.5, but a single CDR of 0.5 can be transient (for example
# when depressed
# mood or an acute illness influences the clinician's rating). Each converter is therefore classified
# by what happens at the
# CDR visits after the first CDR >= 0.5:

# * Sustained: at least one later CDR visit, and every later visit is also >= 0.5.
# * Not sustained: the CDR returns to 0 at a later visit (reversion).
# * Unconfirmed: the conversion visit is the participant's last CDR visit, so persistence cannot be
#   checked.

# The classification is used for (a) a table of participant characteristics, including the
# cardiometabolic variables that are
# not in the models, by conversion status, and (b) a sensitivity analysis that repeats the volume and
# depressive-symptom
# analyses with sustained conversion as the outcome. Exploratory; not adjusted for multiplicity.

st_none <- "No conversion"; st_sus <- "Converted, sustained"; st_not <- "Converted, not sustained"; st_unc <- "Converted, unconfirmed"

cdr_vis <- df_cdr_long %>% filter(time_years > 0, !is.na(CDRTOT)) %>%
  select(OASISID, time_years, CDRTOT) %>% arrange(OASISID, time_years)
sust <- cdr_vis %>%
  mutate(ev = is_event(CDRTOT)) %>%
  group_by(OASISID) %>%
  summarise(converted  = any(ev),
            t_conv     = if (any(ev)) min(time_years[ev]) else NA_real_,
            n_later    = if (any(ev)) sum(time_years > min(time_years[ev])) else 0L,
            n_later_ge = if (any(ev)) sum(time_years > min(time_years[ev]) & ev) else 0L,
            last_t     = max(time_years), .groups = "drop") %>%
  mutate(conv_status = factor(case_when(!converted ~ st_none,
                                        n_later == 0 ~ st_unc,
                                        n_later_ge == n_later ~ st_sus,
                                        TRUE ~ st_not),
                              levels = c(st_none, st_sus, st_not, st_unc)))
# the classification must reproduce the number of conversions used everywhere else
stopifnot(sum(sust$converted[sust$OASISID %in% surv_df$OASISID]) == sum(surv_df$event))

sust %>% filter(OASISID %in% surv_df$OASISID) %>% count(conv_status, name = "Participants") %>%
  mutate(`% of converters` = if_else(conv_status == st_none, NA_real_, round(100 * Participants / sum(Participants[conv_status != st_none]), 1))) %>%
  rename(`Conversion status` = conv_status) %>%
  kable(caption = "Conversion status among the analytic sample: what happens at the CDR visits after the first CDR >= 0.5.")

### Participant characteristics by conversion status --------

# This table describes the single analytic sample, including variables that were measured but not used
# in the models
# (hypertension, high cholesterol, diabetes, smoking, BMI, scan characteristics and follow-up).

tab2_dat <- surv_df %>%
  left_join(person_fu %>% select(OASISID, n_visits, followup_years, last_CDRSUM), by = "OASISID") %>%
  left_join(sust %>% select(OASISID, conv_status), by = "OASISID") %>%
  mutate(entorhinal_x1000  = entorhinal_norm  * 1000,
         amygdala_x1000    = amygdala_norm    * 1000,
         hippocampus_x1000 = hippocampus_norm * 1000,
         time_to_conv      = if_else(event == 1, time, NA_real_))
has_fs <- exists("fs_tab") && "mr_session" %in% names(tab2_dat)
if (has_fs) tab2_dat <- tab2_dat %>% left_join(fs_tab %>% select(mr_session, field_strength), by = "mr_session")

tab2_vars <- c("baseline_age", "sex_factor", "race_factor", "educ_years", "apoe_e4_carrier",
               "ht_binary", "hypercho_binary", "diabetes_binary", "smoking_ever", "BMI",
               "gds_total", "gds_any", "baseline_MMSE", "baseline_CDRSUM",
               "entorhinal_x1000", "amygdala_x1000", "hippocampus_x1000", "etiv", "mri_gap_days",
               if (has_fs) "field_strength",
               "n_visits", "followup_years", "time_to_conv", "last_CDRSUM")
skewed2 <- c("gds_total", "baseline_MMSE", "baseline_CDRSUM", "n_visits", "followup_years", "time_to_conv",
             "last_CDRSUM", "mri_gap_days")
tab2 <- tab2_dat %>%
  select(conv_status, all_of(tab2_vars)) %>%
  tbl_summary(
    by = conv_status,
    type = list(all_of(c("baseline_MMSE", "baseline_CDRSUM", "last_CDRSUM", "gds_total", "n_visits")) ~ "continuous",
                sex_factor ~ "categorical", race_factor ~ "categorical"),
    label = list(baseline_age ~ "Age at baseline, years", sex_factor ~ "Sex", race_factor ~ "Race",
                 educ_years ~ "Education, years", apoe_e4_carrier ~ "APOE e4 carrier",
                 ht_binary ~ "Hypertension", hypercho_binary ~ "High cholesterol", diabetes_binary ~ "Diabetes",
                 smoking_ever ~ "Ever smoked (>= 100 cigarettes)", BMI ~ "Body mass index",
                 gds_total ~ "GDS score", gds_any ~ "GDS >= 1", baseline_MMSE ~ "Baseline MMSE",
                 baseline_CDRSUM ~ "Baseline CDR sum of boxes",
                 entorhinal_x1000 ~ "Entorhinal volume / eTIV (x 1000)", amygdala_x1000 ~ "Amygdala volume / eTIV (x 1000)",
                 hippocampus_x1000 ~ "Hippocampal volume / eTIV (x 1000)", etiv ~ "Estimated total intracranial volume",
                 mri_gap_days ~ "Days between baseline cognition and MRI", n_visits ~ "CDR visits, n",
                 followup_years ~ "CDR follow-up, years", time_to_conv ~ "Years to first CDR >= 0.5 (converters)",
                 last_CDRSUM ~ "CDR sum of boxes at last visit"),
    statistic = list(all_continuous()  ~ "{mean} ({sd})",
                     all_of(skewed2)   ~ "{median} ({p25}, {p75})",
                     all_categorical() ~ "{n} ({p}%)"),
    missing = "ifany") %>%
  add_overall() %>%
  modify_caption("**Participant characteristics by conversion status.** Sustained = every later CDR visit also >= 0.5; not sustained = CDR returned to 0 at a later visit; unconfirmed = the conversion was at the last CDR visit. Cardiometabolic variables, scan characteristics and follow-up are shown although they were not model covariates. Values are mean (SD), median (Q1, Q3) or n (%).")
tab2

### Double-panel table: depressive-symptom level and conversion status --------

# One table compares the same characteristics two ways, with two groups in each panel (four data
# columns):
# columns 1 and 2 split the sample by baseline depressive symptoms (GDS = 0 vs GDS >= 1) and columns 3
# and 4 split it by
# conversion status. Each cell shows n (%) for binary characteristics or mean (SD) for continuous
# ones, with its 95% CI, and each
# panel has one unadjusted p-value for the comparison of its two groups. Every column heading shows
# the number of participants in
# that group (n). The conversion split is set by `CONV_COMPARISON` in the chunk: `"converted_vs_not"`
# (default; converters versus
# non-converters), `"sustained_vs_not_sustained"` (converters only: every later CDR >= 0.5 versus the
# CDR returning to 0) or
# `"sustained_vs_rest"` (sustained conversion versus everyone else).
# `CI_STYLE` puts the CI in the same cell (`"inline"`, default) or in its own column (`"split"`).
# Descriptive; no adjustment and no
# correction for multiplicity.

CONV_COMPARISON <- "converted_vs_not"   # "sustained_vs_not_sustained" | "sustained_vs_rest"
CI_STYLE        <- "inline"                       # "split" puts n (%) / mean (SD) and the 95% CI in separate columns

dpd <- tab2_dat %>%
  mutate(gds_grp   = factor(case_when(is.na(gds_any) ~ NA_character_, gds_any == "None" ~ "GDS = 0", TRUE ~ "GDS >= 1"),
                            levels = c("GDS = 0", "GDS >= 1")),
         converted = ifelse(event == 1, "Yes", "No"))
dpd$conv_grp <- switch(CONV_COMPARISON,
  converted_vs_not = factor(ifelse(dpd$event == 1, "Converters", "Non-converters"), levels = c("Non-converters", "Converters")),
  sustained_vs_not_sustained = factor(case_when(dpd$conv_status == st_sus ~ "Sustained conversion",
                                                dpd$conv_status == st_not ~ "Not sustained conversion", TRUE ~ NA_character_),
                                      levels = c("Sustained conversion", "Not sustained conversion")),
  sustained_vs_rest = factor(ifelse(dpd$conv_status == st_sus, "Sustained conversion", "No sustained conversion"),
                             levels = c("Sustained conversion", "No sustained conversion")),
  stop("CONV_COMPARISON must be converted_vs_not, sustained_vs_not_sustained or sustained_vs_rest"))
a_levels <- levels(dpd$gds_grp); b_levels <- levels(dpd$conv_grp)
n_a <- as.integer(table(dpd$gds_grp)[a_levels]); n_b <- as.integer(table(dpd$conv_grp)[b_levels])
cat("Column sizes (n):", paste0(a_levels, " = ", n_a, collapse = "; "), "|", paste0(b_levels, " = ", n_b, collapse = "; "), "\n")

# one row per characteristic: continuous ("cont", mean (SD)) or binary ("bin", n (%) of the level named in `event`)
spec <- tibble::tribble(
  ~label,                                            ~var,                 ~type,  ~digits, ~event,
  "Age at baseline, years",                          "baseline_age",       "cont", 1L,      NA,
  "Female sex",                                      "sex_factor",         "bin",  NA,      "Female",
  "Non-White race",                                  "race_factor",        "bin",  NA,      "Non-white",
  "Education, years",                                "educ_years",         "cont", 1L,      NA,
  "APOE \u03b54 carrier",                            "apoe_e4_carrier",    "bin",  NA,      "Carrier",
  "Hypertension",                                    "ht_binary",          "bin",  NA,      "Yes",
  "High cholesterol",                                "hypercho_binary",    "bin",  NA,      "Yes",
  "Diabetes",                                        "diabetes_binary",    "bin",  NA,      "Yes",
  "Ever smoked (\u2265 100 cigarettes)",             "smoking_ever",       "bin",  NA,      "Yes",
  "Body mass index",                                 "BMI",                "cont", 1L,      NA,
  "GDS score",                                       "gds_total",          "cont", 1L,      NA,
  "GDS \u2265 1",                                    "gds_any",            "bin",  NA,      "Any",
  "Baseline MMSE",                                   "baseline_MMSE",      "cont", 1L,      NA,
  "Entorhinal volume / eTIV (\u00d7 1000)",          "entorhinal_x1000",   "cont", 2L,      NA,
  "Amygdala volume / eTIV (\u00d7 1000)",            "amygdala_x1000",     "cont", 2L,      NA,
  "Hippocampal volume / eTIV (\u00d7 1000)",         "hippocampus_x1000",  "cont", 2L,      NA,
  "Estimated total intracranial volume, mL",         "etiv_ml",            "cont", 0L,      NA,
  "Days between baseline cognition and MRI",         "mri_gap_days",       "cont", 0L,      NA,
  "Scanned at 1.5T",                                 "field_strength",     "bin",  NA,      "1.5T",
  "CDR visits, n",                                   "n_visits",           "cont", 1L,      NA,
  "CDR follow-up, years",                            "followup_years",     "cont", 1L,      NA,
  "Years to first CDR \u2265 0.5 (converters only)", "time_to_conv",       "cont", 1L,      NA,
  "Converted (CDR \u2265 0.5)",                      "converted",          "bin",  NA,      "Yes")
dpd$etiv_ml <- dpd$etiv / 1000
if (!("field_strength" %in% names(dpd))) spec <- spec[spec$var != "field_strength", ]

fmt_n  <- function(x, d) formatC(x, format = "f", digits = d)
fmt_p  <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<.001", sub("^0", "", sprintf("%.3f", p))))
cell_cont <- function(x, d) {
  x <- x[!is.na(x)]; n <- length(x); if (n < 2) return(c("\u2014", ""))
  m <- mean(x); sdv <- sd(x); h <- qt(0.975, n - 1) * sdv / sqrt(n)
  c(paste0(fmt_n(m, d), " (", fmt_n(sdv, d), ")"), paste0("[", fmt_n(m - h, d), ", ", fmt_n(m + h, d), "]"))
}
cell_bin <- function(x, ev) {                      # exact (Clopper-Pearson) 95% CI; denominator = participants with data
  x <- x[!is.na(x)]; n <- length(x); if (n == 0) return(c("\u2014", ""))
  k <- sum(as.character(x) == ev); ci <- 100 * binom.test(k, n)$conf.int
  c(sprintf("%d (%.1f%%)", k, 100 * k / n), sprintf("[%.1f, %.1f]", ci[1], ci[2]))
}
p_two <- function(x, g, type, ev) {                 # unadjusted p for two groups
  d <- data.frame(x = x, g = g); d <- d[!is.na(d$x) & !is.na(d$g), ]; d$g <- droplevels(d$g)
  if (nlevels(d$g) < 2) return(NA_real_)
  tryCatch({
    if (type == "cont") wilcox.test(x ~ g, data = d, exact = FALSE)$p.value
    else { tb <- table(as.character(d$x) == ev, d$g); if (nrow(tb) < 2) NA_real_ else fisher.test(tb)$p.value }
  }, error = function(e) NA_real_)
}
put_cell <- function(row, prefix, k, cc) {
  if (CI_STYLE == "inline") row[[paste0(prefix, k)]] <- trimws(paste(cc[1], cc[2]))
  else { row[[paste0(prefix, k, "_est")]] <- cc[1]; row[[paste0(prefix, k, "_ci")]] <- cc[2] }
  row
}
make_row <- function(i) {
  v <- spec$var[i]; type <- spec$type[i]; ev <- spec$event[i]; d <- spec$digits[i]; x <- dpd[[v]]
  cellf <- function(xx) if (type == "cont") cell_cont(xx, d) else cell_bin(xx, ev)
  na_a <- v %in% c("gds_any", "gds_total")             # circular within the GDS split
  na_b <- v %in% c("converted")                         # circular within the conversion split
  row <- list(label = spec$label[i])
  for (k in seq_along(a_levels)) row <- put_cell(row, "a", k, if (na_a) c("\u2014", "") else cellf(x[dpd$gds_grp %in% a_levels[k]]))
  row$a_p <- if (na_a) "\u2014" else fmt_p(p_two(x, dpd$gds_grp, type, ev))
  for (k in seq_along(b_levels)) row <- put_cell(row, "b", k, if (na_b) c("\u2014", "") else cellf(x[dpd$conv_grp %in% b_levels[k]]))
  row$b_p <- if (na_b) "\u2014" else fmt_p(p_two(x, dpd$conv_grp, type, ev))
  tibble::as_tibble(row)
}
tab2d <- purrr::map_dfr(seq_len(nrow(spec)), make_row)
utils::write.csv(tab2d, "table2_double_panel.csv", row.names = FALSE)

conv_desc <- switch(CONV_COMPARISON,
  converted_vs_not = "Panel B compares converters (first CDR >= 0.5) with non-converters.",
  sustained_vs_not_sustained = paste0("Panel B compares converters whose CDR stayed >= 0.5 at every later visit (sustained) with converters whose CDR returned to 0 at a later visit (not sustained); ",
                                      sum(dpd$conv_status == st_unc, na.rm = TRUE), " converters whose conversion was at the last CDR visit (unconfirmed) and ",
                                      sum(dpd$conv_status == st_none, na.rm = TRUE), " non-converters are not in Panel B."),
  sustained_vs_rest = "Panel B compares participants with sustained conversion (every later CDR visit also >= 0.5) with all other participants (non-converters, converters whose CDR returned to 0, and unconfirmed conversions).")
foot <- paste0(
  "Panel A compares baseline GDS = 0 with GDS >= 1 (", sum(is.na(dpd$gds_grp)), " participants with missing GDS excluded). ", conv_desc, " ",
  "The n in each column heading is the number of participants in that group; for characteristics with missing values the percentage and mean use the participants with data. ",
  "Binary characteristics: n (%) with exact (Clopper-Pearson) 95% CI, denominator = participants with data. ",
  "Continuous characteristics: mean (SD) with t-based 95% CI. ",
  "Unadjusted p-values: Wilcoxon rank-sum test for continuous characteristics and Fisher's exact test for binary characteristics. ",
  "Descriptive; no adjustment and no correction for multiplicity. \u2014 = not applicable (the characteristic defines the split).")

build_gt <- function() {
  if (CI_STYLE == "inline") {
    labs <- c(list(label = "Characteristic", a_p = "p", b_p = "p"),
              setNames(lapply(seq_along(a_levels), function(k) gt::html(paste0(a_levels[k], "<br>(n = ", n_a[k], ")"))), paste0("a", seq_along(a_levels))),
              setNames(lapply(seq_along(b_levels), function(k) gt::html(paste0(b_levels[k], "<br>(n = ", n_b[k], ")"))), paste0("b", seq_along(b_levels))))
    g <- gt::gt(tab2d) %>% gt::cols_label(.list = labs) %>%
      gt::tab_spanner(label = "By depressive symptoms (GDS)", columns = tidyselect::all_of(c(paste0("a", seq_along(a_levels)), "a_p")), id = "panel_a") %>%
      gt::tab_spanner(label = "By conversion status", columns = tidyselect::all_of(c(paste0("b", seq_along(b_levels)), "b_p")), id = "panel_b")
  } else {
    labs <- list(label = "Characteristic", a_p = "p", b_p = "p")
    for (pre in c("a", "b")) for (k in 1:2) { labs[[paste0(pre, k, "_est")]] <- "n (%) or mean (SD)"; labs[[paste0(pre, k, "_ci")]] <- "95% CI" }
    g <- gt::gt(tab2d) %>% gt::cols_label(.list = labs)
    for (k in seq_along(a_levels)) g <- gt::tab_spanner(g, label = paste0(a_levels[k], " (n = ", n_a[k], ")"), columns = tidyselect::all_of(paste0("a", k, c("_est", "_ci"))), id = paste0("a_g", k))
    g <- gt::tab_spanner(g, label = "By depressive symptoms (GDS)", spanners = c("a_g1", "a_g2"), columns = tidyselect::all_of("a_p"), id = "panel_a")
    for (k in seq_along(b_levels)) g <- gt::tab_spanner(g, label = paste0(b_levels[k], " (n = ", n_b[k], ")"), columns = tidyselect::all_of(paste0("b", k, c("_est", "_ci"))), id = paste0("b_g", k))
    g <- gt::tab_spanner(g, label = "By conversion status", spanners = c("b_g1", "b_g2"), columns = tidyselect::all_of("b_p"), id = "panel_b")
  }
  g %>%
    gt::cols_align("left", columns = "label") %>%
    gt::cols_align("center", columns = -1) %>%
    gt::tab_options(table.font.size = gt::px(12), data_row.padding = gt::px(3), column_labels.font.weight = "bold") %>%
    gt::tab_header(title = "Participant characteristics by depressive-symptom level and by conversion status") %>%
    gt::tab_source_note(foot)
}
t2_gt <- tryCatch(build_gt(), error = function(e) { message("gt table failed: ", conditionMessage(e)); NULL })
if (!is.null(t2_gt)) t2_gt else {
  cat("The two-level header could not be built (your gt version may be older), so the same table is shown with flat headers.\n")
  flat <- tab2d; names(flat) <- c("Characteristic", paste0("A: ", names(tab2d)[2:(ncol(tab2d) - 1)]), "B: p")
  knitr::kable(flat, caption = foot)
}

### Volume and depressive-symptom analyses with sustained conversion as the outcome --------

make_surv_def <- function(def = c("primary", "sustained", "sustained_or_unconfirmed")) {
  def <- match.arg(def)
  if (def == "primary") return(surv_df)
  surv_df %>% select(-any_of(c("time", "event"))) %>%
    inner_join(sust %>% select(OASISID, conv_status, t_conv, last_t), by = "OASISID") %>%
    mutate(event = as.integer(conv_status == st_sus | (def == "sustained_or_unconfirmed" & conv_status == st_unc)),
           time  = if_else(event == 1, t_conv, last_t))
}
def_lab <- c(primary = "Primary: first CDR >= 0.5", sustained = "Sustained conversion only (unconfirmed censored)",
             sustained_or_unconfirmed = "Sustained or unconfirmed conversion")
vols3 <- c("entorhinal_z", "amygdala_z", "hippocampus_z")

# (a) volume and conversion
h1_sust <- map_dfr(names(def_lab), function(df_) {
  d <- make_surv_def(df_)
  map_dfr(vols3, function(v) fit_cox(d, v, BASE_COVARS)$row %>% mutate(region = sub("_z$", "", v), definition = def_lab[[df_]], .before = 1))
})
kable(h1_sust %>% transmute(Definition = definition, Region = region, n, Events = events,
                            `HR per +1 SD [95% CI]` = sprintf("%.2f [%.2f, %.2f]", HR, conf.low, conf.high), p = p_txt(p.value)),
      caption = "Volume and conversion with different definitions of the outcome. Events: first CDR >= 0.5 (primary); sustained conversion only, with unconfirmed conversions censored; or sustained plus unconfirmed conversions. Participants whose CDR returned to 0 are not counted as events in the two sustained definitions.")

# (b) course of depressive symptoms (landmark Cox, Section 6.6b)
cox_course_s <- function(def, exposure, label, adj_vol = FALSE) {
  d <- make_surv_def(def) %>% inner_join(course %>% select(OASISID, persistence, mean_gds), by = "OASISID") %>%
    filter(time > LANDMARK_YEARS) %>% mutate(time_lm = time - LANDMARK_YEARS)
  rhs <- c(exposure, covars_c, if (adj_vol) vol_adj)
  dat <- d %>% select(time_lm, event, all_of(rhs)) %>% drop_na()
  fit <- coxph(as.formula(paste("Surv(time_lm, event) ~", paste(rhs, collapse = " + "))), data = dat)
  sm  <- summary(fit); terms <- rownames(sm$coefficients)[str_starts(rownames(sm$coefficients), exposure)]
  tibble(definition = def_lab[[def]], exposure = label, adjusted_for = ifelse(adj_vol, "covariates + both volumes", "primary covariates"),
         term = terms, n = fit$n, events = fit$nevent, HR = sm$conf.int[terms, "exp(coef)"],
         conf.low = sm$conf.int[terms, "lower .95"], conf.high = sm$conf.int[terms, "upper .95"],
         p = sm$coefficients[terms, "Pr(>|z|)"])
}
course_sust <- map_dfr(names(def_lab), function(df_) map_dfr(c(FALSE, TRUE), function(a) bind_rows(
  cox_course_s(df_, "persistence", "Persistence (vs none)", a),
  cox_course_s(df_, "mean_gds", "Mean GDS over window (per point)", a))))
kable(course_sust %>% transmute(Definition = definition, Exposure = exposure, Term = sub("^(persistence|mean_gds)", "", term),
                                `Adjusted for` = adjusted_for, n, Events = events,
                                `HR [95% CI]` = sprintf("%.2f [%.2f, %.2f]", HR, conf.low, conf.high), p = p_txt(p)),
      caption = "Landmark Cox analysis of the course of depressive symptoms with different definitions of the conversion outcome (events after the 2-year landmark).")

# If the volume hazard ratios and the persistent-symptom hazard ratio change little when only
# sustained conversions count, the
# findings are not driven by transient CDR 0.5 ratings. If the depressive-symptom hazard ratio falls
# markedly while the
# volume hazard ratios do not, part of the depression association reflects ratings that later
# reverted.

# 9. Figures --------

# Colour-blind-safe palette (blue = primary analysis, orange = sensitivity analysis); identical axes
# across GDS strata. Captions state the choices made and the caveats; the captions are defined
# together
# in the `captions` chunk near the top of this file. The captions also give the interpretation of the
# current results; re-check them if the data or models change.
# Add `survminer::ggsurvplot` to Figure 3 if a journal requires a risk table.

fig_theme <- theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold"),
        panel.grid.minor = element_blank())
pal2 <- theme_cols[1:2]   # main analysis vs comparison
pal3 <- theme_cols        # lowest -> highest volume tertile
grp_levels <- rev(dep_groups)
tidy_region <- function(x) str_to_title(sub("_.*$", "", x))

## Figure 2. Effect estimates by depressive-symptom group (GEE and Cox) --------

gee_forest <- bind_rows(
  primary_key %>% transmute(region, group, method = "Stabilized IPW-GEE (primary)",
                            est = estimate, lcl = conf.low, ucl = conf.high),
  unw_key     %>% transmute(region, group, method = "Unweighted GEE",
                            est = estimate, lcl = conf.low, ucl = conf.high)
) %>% mutate(region = str_to_title(region), group = factor(group, levels = grp_levels))

dodge <- position_dodge(width = 0.6)

ggplot(gee_forest, aes(est, group, colour = method)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_linerange(aes(xmin = lcl, xmax = ucl), position = dodge, linewidth = 0.7) +
  geom_point(position = dodge, size = 2.4) +
  facet_wrap(~ region, ncol = 1) +
  scale_colour_manual(values = c("Stabilized IPW-GEE (primary)" = pal2[1],
                                 "Unweighted GEE" = pal2[2])) +
  labs(x = "beta3: change in annual MMSE slope per 1-SD higher baseline volume (95% CI)",
       y = NULL, colour = NULL, title = "GEE: volume x time") +
  fig_theme

expl <- cox_tab %>% select(region, group, exploratory)
cox_forest <- bind_rows(
  cox_tab  %>% transmute(region, group, method = "Cox (secondary)",
                         est = HR, lcl = conf.low, ucl = conf.high),
  ipcw_tab %>% transmute(region, group, method = "IPCW Cox",
                         est = HR, lcl = conf.low, ucl = conf.high)
) %>%
  left_join(expl, by = c("region", "group")) %>%
  mutate(region = str_to_title(region), group = factor(group, levels = grp_levels),
         events_flag = factor(ifelse(exploratory, "EPV < 10 (exploratory)", "EPV >= 10"),
                              levels = c("EPV >= 10", "EPV < 10 (exploratory)")))

ggplot(cox_forest, aes(est, group, colour = method, shape = events_flag)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_linerange(aes(xmin = lcl, xmax = ucl), position = dodge, linewidth = 0.7) +
  geom_point(position = dodge, size = 2.6) +
  facet_wrap(~ region, ncol = 1) +
  scale_x_log10() +
  scale_colour_manual(values = c("Cox (secondary)" = pal2[1], "IPCW Cox" = pal2[2])) +
  scale_shape_manual(values = c(16, 17)) +
  labs(x = "Hazard ratio of conversion per 1-SD higher baseline volume (95% CI, log scale)",
       y = NULL, colour = NULL, shape = NULL, title = "Cox: time to conversion") +
  fig_theme

## Figure 3. Cumulative incidence of conversion by baseline volume tertile --------

# Tertiles are built explicitly for each region (no across()/.data pronoun), and checked below.
tert_cut <- function(x) {
  cut(x, breaks = quantile(x, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE),
      labels = c("Low", "Middle", "High"), include.lowest = TRUE)
}
cif_dat <- surv_df
cif_dat$tert_entorhinal_z <- tert_cut(cif_dat$entorhinal_z)
cif_dat$tert_amygdala_z   <- tert_cut(cif_dat$amygdala_z)
print(table(entorhinal = cif_dat$tert_entorhinal_z, amygdala = cif_dat$tert_amygdala_z))

cif_one <- function(vol, group) {
  d <- get_group_data(cif_dat, group)
  d$tertile <- d[[paste0("tert_", vol)]]
  d <- d[!is.na(d$tertile), ]
  sf <- survfit(Surv(time, event) ~ tertile, data = d)
  tt <- broom::tidy(sf)
  tt$tertile <- sub("tertile=", "", tt$strata)
  zero <- tibble(time = 0, estimate = 1, tertile = unique(tt$tertile))
  bind_rows(zero, select(tt, time, estimate, tertile)) %>%
    mutate(vol = vol, group = group, cif = 1 - estimate, n = nrow(d), events = sum(d$event))
}

cif_curves <- map2_dfr(rep(vols, each = length(dep_groups)),
                       rep(dep_groups, times = length(vols)), cif_one) %>%
  mutate(region  = tidy_region(vol),
         panel   = paste0(group, "\n(n = ", n, ", events = ", events, ")"),
         tertile = factor(tertile, levels = c("Low", "Middle", "High")))
cif_curves <- cif_curves %>% mutate(panel = factor(panel, levels = unique(panel)))

# Sanity check: the two regions must not give identical curves
chk <- cif_curves %>%
  group_by(region, group, tertile) %>% summarise(final = max(cif), .groups = "drop") %>%
  pivot_wider(names_from = region, values_from = final)
if (isTRUE(all.equal(chk$Entorhinal, chk$Amygdala))) {
  warning("Entorhinal and amygdala curves are identical: check tertile construction.")
}

ggplot(cif_curves, aes(time, cif, colour = tertile)) +
  geom_step(linewidth = 0.8) +
  facet_grid(region ~ panel) +
  scale_colour_manual(values = pal3) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  coord_cartesian(xlim = c(0, 15)) +
  labs(x = "Years from baseline", y = "Cumulative incidence of conversion",
       colour = "Baseline volume tertile") +
  fig_theme

## Figure 4. Model-predicted MMSE over time at -1 SD, mean and +1 SD volume --------

traj_fit <- function(df, vol, group) {
  d      <- get_group_data(df, group)
  covars <- setdiff(BASE_COVARS, omit_for(group))
  f      <- as.formula(paste(OUTCOME, "~", vol, "* time_years +", paste(covars, collapse = " + ")))
  fit    <- fit_gee(f, d, weight_col = "sw_trunc")$fit
  mf     <- d %>% select(OASISID, all_of(c(vol, covars))) %>%
    distinct(OASISID, .keep_all = TRUE) %>% drop_na()
  V <- fit$geese$vbeta
  grid <- expand_grid(level = c(-1, 0, 1), time_years = 0:10)
  pmap_dfr(grid, function(level, time_years) {
    nd <- mf
    nd[[vol]]     <- level
    nd$time_years <- time_years
    X    <- model.matrix(delete.response(terms(fit)), data = nd)
    xbar <- colMeans(X)
    est  <- sum(xbar * coef(fit))
    se   <- sqrt(drop(t(xbar) %*% V %*% xbar))
    tibble(level = level, time_years = time_years, est = est, se = se)
  }) %>% mutate(vol = vol, group = group)
}

traj <- expand_grid(vol = vols, group = dep_groups) %>%
  pmap_dfr(\(vol, group) traj_fit(df_long, vol, group)) %>%
  mutate(region = tidy_region(vol),
         group  = factor(group, levels = dep_groups),
         volume = factor(level, levels = c(-1, 0, 1), labels = c("-1 SD", "Mean", "+1 SD")))

ggplot(traj, aes(time_years, est, colour = volume, fill = volume)) +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.9) +
  facet_grid(region ~ group) +
  scale_colour_manual(values = pal3) + scale_fill_manual(values = pal3) +
  labs(x = "Years from baseline", y = "Predicted mean MMSE", colour = "Baseline volume",
       fill = "Baseline volume") +
  fig_theme

## Figure 5. Volume-by-time estimates: all participants vs never-converters --------

nc_plot <- bind_rows(
  key_rows(primary_gee) %>% mutate(sample = "All participants"),
  key_rows(s_nc)        %>% mutate(sample = "Never-converters only")
) %>%
  mutate(region = str_to_title(region), group = factor(group, levels = grp_levels))

ggplot(nc_plot, aes(estimate, group, colour = sample)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_linerange(aes(xmin = conf.low, xmax = conf.high), position = dodge, linewidth = 0.7) +
  geom_point(position = dodge, size = 2.4) +
  facet_wrap(~ region, ncol = 1) +
  scale_colour_manual(values = c("All participants" = pal2[1],
                                 "Never-converters only" = pal2[2])) +
  labs(x = "beta3 (95% CI)", y = NULL, colour = NULL) +
  fig_theme

# Supplementary figures --------

## Figure S1. Difference in beta3 between depression strata (three-way interaction) --------

threeway %>%
  mutate(region = str_to_title(region)) %>%
  ggplot(aes(estimate, region)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_linerange(aes(xmin = conf.low, xmax = conf.high), linewidth = 0.8, colour = pal2[1]) +
  geom_point(size = 2.6, colour = pal2[1]) +
  labs(x = "Difference in beta3: GDS >= 1 minus GDS = 0 (95% CI)", y = NULL) +
  fig_theme

## Figure S2. Shape of the volume-conversion association (natural spline, Cox) --------

SPLINE_DF <- 3

spline_curve <- function(d, vol, covars) {
  tryCatch({
    dat <- d %>% select(time, event, all_of(c(vol, covars))) %>% drop_na()
    basis <- splines::ns(dat[[vol]], df = SPLINE_DF)
    sp <- as.data.frame(unclass(basis)); names(sp) <- paste0("s", seq_len(SPLINE_DF))
    dat2 <- bind_cols(dat, sp)
    f <- as.formula(paste("Surv(time, event) ~", paste(names(sp), collapse = " + "),
                          "+", paste(covars, collapse = " + ")))
    fit <- coxph(f, data = dat2)
    z   <- seq(quantile(dat[[vol]], 0.025), quantile(dat[[vol]], 0.975), length.out = 60)
    D   <- sweep(predict(basis, z), 2, as.numeric(predict(basis, 0)), "-")
    b   <- coef(fit)[names(sp)]
    V   <- vcov(fit)[names(sp), names(sp)]
    est <- as.numeric(D %*% b)
    se  <- sqrt(rowSums((D %*% V) * D))
    tibble(z = z, hr = exp(est), lcl = exp(est - 1.96 * se), ucl = exp(est + 1.96 * se))
  }, error = function(e) { message("Spline fit failed (", vol, "): ", conditionMessage(e)); NULL })
}

spline_df <- expand_grid(vol = vols, group = dep_groups) %>%
  mutate(res = map2(vol, group, \(v, g) spline_curve(get_group_data(surv_df, g), v,
                                                      setdiff(BASE_COVARS, omit_for(g))))) %>%
  filter(!map_lgl(res, is.null)) %>%
  unnest(res) %>%
  mutate(region = tidy_region(vol), group = factor(group, levels = dep_groups))

ggplot(spline_df, aes(z, hr)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_ribbon(aes(ymin = lcl, ymax = ucl), alpha = 0.2, fill = pal2[1]) +
  geom_line(colour = pal2[1], linewidth = 0.9) +
  facet_grid(region ~ group) +
  scale_y_log10() +
  coord_cartesian(ylim = c(0.1, 10)) +
  labs(x = "Baseline volume (z-score)", y = "Hazard ratio vs mean volume (log scale)") +
  fig_theme

## Figure S3. Stability of beta3 across dropout definitions (weighted GEE) --------

grid_plot <- def_grid %>%
  mutate(region = str_to_title(region),
         group  = factor(group, levels = dep_groups),
         definition = factor(ifelse(is.infinite(admin_years), "Inf",
                                    as.character(admin_years)), levels = c("Inf", "8", "5", "3"))) %>%
  left_join(primary_key %>% transmute(region = str_to_title(region), group = factor(group, levels = dep_groups),
                                      primary = estimate),
            by = c("region", "group"))

ggplot(grid_plot, aes(definition, estimate)) +
  geom_hline(aes(yintercept = primary), linetype = "dashed", colour = "grey40") +
  geom_linerange(aes(ymin = conf.low, ymax = conf.high), colour = pal2[1], linewidth = 0.7) +
  geom_point(colour = pal2[1], size = 2.4) +
  facet_grid(region ~ group) +
  labs(x = "ADMIN_YEARS (last visits after this many years treated as administrative)",
       y = "beta3 (95% CI)") +
  fig_theme

## Figure S4. Follow-up retention and inverse-probability weights --------

ret <- tab1_dat %>%
  filter(gds_group != "GDS missing") %>%
  mutate(one = 1)
ret_sf <- survfit(Surv(followup_years, one) ~ gds_group, data = ret)
ret_tidy <- broom::tidy(ret_sf) %>%
  mutate(group = sub("gds_group=", "", strata))
bind_rows(ret_tidy %>% distinct(group) %>% mutate(time = 0, estimate = 1),
          ret_tidy %>% select(group, time, estimate)) %>%
  ggplot(aes(time, estimate, colour = group)) +
  geom_step(linewidth = 0.9) +
  scale_colour_manual(values = pal2) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(x = "Years from baseline", y = "Participants with follow-up beyond time t", colour = NULL) +
  fig_theme

df_long %>%
  select(ipw_raw, sw_raw) %>%
  pivot_longer(everything(), names_to = "weight", values_to = "value") %>%
  mutate(weight = recode(weight, ipw_raw = "Unstabilized (raw)", sw_raw = "Stabilized (raw)")) %>%
  filter(!is.na(value)) %>%
  ggplot(aes(value)) +
  geom_histogram(bins = 40, fill = pal2[1], colour = "white") +
  facet_wrap(~ weight, scales = "free_x") +
  labs(x = "Weight", y = "Visits") +
  fig_theme

## Figure S7. Association between volume and decline across the range of depressive symptoms --------

gds_curve %>%
  mutate(region = str_to_title(region)) %>%
  ggplot(aes(gds, beta3)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_ribbon(aes(ymin = lcl, ymax = ucl), alpha = 0.2, fill = pal2[1]) +
  geom_line(colour = pal2[1], linewidth = 0.9) +
  facet_wrap(~ region) +
  scale_x_continuous(breaks = 0:8) +
  labs(x = "Baseline GDS score", y = "beta3: volume x time (95% CI)") +
  fig_theme

# Figure S5 (scaled Schoenfeld residuals for the Cox proportional-hazards check) is produced in
# Section 7.

## Summary figure: key associations on a common scale --------

# This figure collects the main estimates from the models above into one forest plot: hazard ratios
# for conversion
# (top panel) and odds ratios for membership of the declining MMSE class (bottom panel). It uses the
# result objects
# created earlier (`cox_tab`, `course_tab`, `tv_tab`, `reri_tab`, `class_models`, `dep_class_tab`), so
# run those
# sections first. Rows whose source object is missing are skipped.

# Colours come from the document theme (see THEME in the config chunk): volume = C, depressive symptoms = B,
# joint effect = A. The shapes repeat the grouping, so the figure also works in grayscale.
pal_summary <- c("Brain volume" = theme_cols[3], "Depressive symptoms" = theme_cols[2], "Joint effect" = theme_cols[1])

pnl_conv  <- "Conversion (hazard ratio)"
pnl_class <- "Declining MMSE class (odds ratio)"
ttl <- function(x) paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
srows <- function(expr) tryCatch(expr, error = function(e) NULL)

sum_conv <- bind_rows(
  srows(cox_tab %>% filter(group == dep_groups[1]) %>%
          transmute(panel = pnl_conv, type = "Brain volume",
                    label = paste0(ttl(region), " volume, per +1 SD"),
                    est = HR, lo = conf.low, hi = conf.high)),
  srows(course_tab %>%
          filter(str_detect(term, "ersistent"), adjusted_for == "primary covariates") %>%
          transmute(panel = pnl_conv, type = "Depressive symptoms",
                    label = "Persistent vs no symptoms (landmark)",
                    est = HR, lo = conf.low, hi = conf.high)),
  srows(course_tab %>%
          filter(str_detect(term, "ersistent"), adjusted_for == "covariates + both volumes") %>%
          transmute(panel = pnl_conv, type = "Depressive symptoms",
                    label = "Persistent vs no symptoms, adjusted for volume",
                    est = HR, lo = conf.low, hi = conf.high)),
  srows(tv_tab %>%
          filter(lag_years == 0, str_detect(exposure, "Most recent"), adjusted_for == "primary covariates") %>%
          transmute(panel = pnl_conv, type = "Depressive symptoms",
                    label = "Recent GDS score, per point (time-varying)",
                    est = HR, lo = conf.low, hi = conf.high)),
  srows(tv_tab %>%
          filter(lag_years == 0, str_detect(exposure, "Most recent"), adjusted_for == "covariates + both volumes") %>%
          transmute(panel = pnl_conv, type = "Depressive symptoms",
                    label = "Recent GDS score, per point, adjusted for volume",
                    est = HR, lo = conf.low, hi = conf.high)),
  srows(reri_tab %>% filter(depression == "GDS >= 1") %>%
          transmute(panel = pnl_conv, type = "Joint effect",
                    label = paste0("Low ", region, " volume and GDS >= 1 vs neither"),
                    est = HR_both, lo = HR_both_low, hi = HR_both_high)))

sum_class <- bind_rows(
  srows(class_models %>%
          transmute(panel = pnl_class, type = "Brain volume",
                    label = paste0(ttl(region), " volume, per +1 SD"),
                    est = estimate, lo = conf.low, hi = conf.high)),
  srows(dep_class_tab %>%
          filter(adjusted_for == "primary covariates",
                 coding %in% c("GDS >= 1 vs 0 (prespecified)", "Per GDS point")) %>%
          transmute(panel = pnl_class, type = "Depressive symptoms",
                    label = ifelse(coding == "Per GDS point", "GDS, per point", "GDS >= 1 vs 0"),
                    est = OR, lo = conf.low, hi = conf.high)),
  srows(dep_class_tab %>%
          filter(coding == "Per GDS point", adjusted_for != "primary covariates") %>%
          transmute(panel = pnl_class, type = "Depressive symptoms",
                    label = paste0("GDS, per point, adjusted for ",
                                   sub("primary covariates \\+ ", "", adjusted_for), " volume"),
                    est = OR, lo = conf.low, hi = conf.high)))

sum_all <- bind_rows(sum_conv, sum_class) %>%
  mutate(panel = factor(panel, levels = c(pnl_conv, pnl_class)),
         row = paste(panel, label, sep = "|"),
         row = factor(row, levels = rev(unique(row))))

ggplot(sum_all, aes(est, row, colour = type, shape = type)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.45) +
  geom_text(aes(label = sprintf("%.2f", est)), vjust = -1.1, size = 2.8, show.legend = FALSE) +
  scale_x_log10(breaks = c(0.3, 0.5, 1, 2, 4, 8)) +
  scale_y_discrete(labels = function(x) sub("^[^|]*\\|", "", x)) +
  scale_colour_manual(values = pal_summary) +
  scale_shape_manual(values = c("Brain volume" = 16, "Depressive symptoms" = 17, "Joint effect" = 15)) +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Hazard ratio (conversion) or odds ratio (declining class), log scale, 95% CI",
       y = NULL, colour = NULL, shape = NULL) +
  fig_theme + theme(legend.position = "bottom")

# 10. Prespecified test families and final summary --------

# Primary family (6 unweighted-GEE tests of beta3) and secondary family (6 Cox tests of the volume
# HR) were each adjusted with Benjamini-Hochberg within family. Sensitivity analyses are
# reported unadjusted.

primary_key %>%
  transmute(family = "Primary: unweighted GEE (beta3)", region, group,
            estimate = round(estimate, 4),
            ci = sprintf("%.4f, %.4f", conf.low, conf.high),
            p = p_txt(p.value), q_fdr = p_txt(q_fdr)) %>%
  bind_rows(
    cox_tab %>%
      transmute(family = "Secondary: Cox (HR)", region, group,
                estimate = round(HR, 3), ci = sprintf("%.3f, %.3f", conf.low, conf.high),
                p = p_txt(p.value), q_fdr = p_txt(q_fdr))
  ) %>%
  kable(caption = "Prespecified test families with BH-adjusted q-values. Primary family: 6 stabilized-IPW-GEE tests of beta3 (MMSE); secondary family: 6 Cox tests (conversion); BH is applied within each family, not across. The families are related (same participants), so read them as two views of one question. Sensitivity analyses are not adjusted. Estimates are associations in a research cohort of cognitively normal adults, not predictions or causal effects.")

# 10A. Supplementary tables: confidence intervals, descriptives by class, and model specifications --------

## 10A.1 Percentages reported in the text, with 95% confidence intervals --------

# Exact (Clopper-Pearson) intervals for proportions of participants; for percentages of MMSE
# *observations* (ceiling
# effect), intervals come from a cluster bootstrap that resamples participants (1,000 resamples),
# because
# observations within a participant are correlated.

safe <- function(expr) tryCatch(expr, error = function(e) NULL)
set.seed(2026)

clust_boot_ci <- function(id, x, B = 1000, pct = TRUE) {
  per <- tibble(id = id, x = x) %>% group_by(id) %>% summarise(s = sum(x), m = n(), .groups = "drop")
  est <- sum(per$s) / sum(per$m)
  bs  <- replicate(B, { i <- sample.int(nrow(per), replace = TRUE); sum(per$s[i]) / sum(per$m[i]) })
  k <- if (pct) 100 else 1
  tibble(estimate = k * est, lcl = k * unname(quantile(bs, .025)), ucl = k * unname(quantile(bs, .975)))
}

rows <- list(
  prop_row("Converted to CDR >= 0.5 (overall)", sum(surv_df$event), nrow(surv_df)),
  safe(map_dfr(c("None", "Any"), function(g) {
    d <- filter(surv_df, gds_any == g)
    prop_row(paste0("Converted, GDS ", ifelse(g == "None", "= 0", ">= 1")), sum(d$event), nrow(d)) })),
  prop_row("Female", sum(base$sex_factor == "Female", na.rm = TRUE), sum(!is.na(base$sex_factor))),
  prop_row("White", sum(base$race_factor == "White", na.rm = TRUE), sum(!is.na(base$race_factor))),
  prop_row("APOE e4 carrier", sum(base$apoe_e4_carrier == "Carrier", na.rm = TRUE), sum(!is.na(base$apoe_e4_carrier))),
  prop_row("GDS >= 1 at baseline", sum(base$gds_any == "Any", na.rm = TRUE), sum(!is.na(base$gds_any))),
  safe(prop_row("Dropout (< 2 follow-up MMSE)", sum(dropout_dat$dropout), nrow(dropout_dat))),
  safe({ lc <- ipw_primary$counts
    bind_rows(prop_row("Last MMSE observation: within death window", lc$n_death_terminal, lc$last_visits),
              prop_row("Last MMSE observation: administrative end", lc$n_admin_end, lc$last_visits),
              prop_row("Last MMSE observation: dropout", lc$n_dropout, lc$last_visits)) }),
  safe(map_dfr(seq_len(nrow(gds_counts)), function(i) {
    bind_rows(prop_row(paste0("GDS ", gds_counts$category[i], ": share of sample"),
                       gds_counts$participants[i], sum(gds_counts$participants)),
              prop_row(paste0("GDS ", gds_counts$category[i], ": converted"),
                       gds_counts$conversions[i], gds_counts$participants[i])) })),
  safe({ stopifnot(GMM_OK)
    class_df %>% group_by(class_label) %>%
      group_modify(~ bind_rows(
        prop_row("share of participants", nrow(.x), nrow(class_df)),
        prop_row("converted", sum(.x$event == 1, na.rm = TRUE), nrow(.x)),
        prop_row("GDS >= 1", sum(.x$gds_any == "Any", na.rm = TRUE), sum(!is.na(.x$gds_any))))) %>%
      ungroup() %>% mutate(quantity = paste0("MMSE class ", class_label, ": ", quantity)) %>% select(-class_label) }),
  safe({ stopifnot(GMM_OK)
    class_dep %>% filter(!is.na(gds_total)) %>%
      mutate(category = case_when(gds_total == 0 ~ "0", gds_total <= 2 ~ "1-2", gds_total <= 4 ~ "3-4", TRUE ~ "5+")) %>%
      group_by(category) %>%
      group_modify(~ prop_row("in declining MMSE class", sum(.x$declining), nrow(.x))) %>%
      ungroup() %>% mutate(quantity = paste0("GDS ", category, ": ", quantity)) %>% select(-category) }),
  safe(lm_dat %>% group_by(persistence) %>%
         group_modify(~ bind_rows(prop_row("share of landmark sample", nrow(.x), nrow(lm_dat)),
                                  prop_row("converted after landmark", sum(.x$event), nrow(.x)))) %>%
         ungroup() %>% mutate(quantity = paste0("Symptom course ", persistence, ": ", quantity)) %>% select(-persistence)),
  safe({ stopifnot(GDS_GMM_OK)
    glm_dat %>% group_by(gds_class) %>%
      group_modify(~ bind_rows(prop_row("share of landmark sample", nrow(.x), nrow(glm_dat)),
                               prop_row("converted after landmark", sum(.x$event), nrow(.x)))) %>%
      ungroup() %>% mutate(quantity = paste0(gds_class, ": ", quantity)) %>% select(-gds_class) })
)
prop_tab <- bind_rows(rows)
kable(prop_tab %>% mutate(across(c(pct, lcl, ucl), ~ round(.x, 1))),
      caption = "Percentages of participants reported in the text with exact (Clopper-Pearson) 95% CIs (x = number meeting the condition, n = denominator). Rows from exploratory analyses appear only if that analysis was run. Subgroup percentages with small n have wide intervals.")

mm <- df_long %>% mutate(period = ifelse(day == base_day, "Baseline", "Follow-up"))
ceil_tab <- map_dfr(c("Baseline", "Follow-up"), function(pp) {
  d <- filter(mm, period == pp)
  bind_rows(
    clust_boot_ci(d$OASISID, d$MMSE == 30) %>% mutate(quantity = paste0("MMSE = 30, ", pp, " (% of observations)"), .before = 1),
    clust_boot_ci(d$OASISID, d$MMSE >= 29) %>% mutate(quantity = paste0("MMSE >= 29, ", pp, " (% of observations)"), .before = 1),
    clust_boot_ci(d$OASISID, d$MMSE, pct = FALSE) %>% mutate(quantity = paste0("Mean MMSE, ", pp, " (points)"), .before = 1))
})
kable(ceil_tab, digits = 2, caption = "MMSE ceiling effect and mean MMSE with cluster-bootstrap 95% CIs (participants resampled, 1,000 resamples).")

## 10A.2 Predicted MMSE at 5 and 10 years, with 95% CIs --------

# Model-based marginal predictions from the primary weighted GEE (the values plotted in Figure 4), at
# -1 SD, mean and
# +1 SD volume, and the difference between +1 SD and -1 SD volume, each with a 95% CI from the robust
# covariance.

traj %>%
  filter(time_years %in% c(5, 10)) %>%
  transmute(region, group, time_years, volume, predicted_MMSE = est,
            lcl = est - 1.96 * se, ucl = est + 1.96 * se) %>%
  kable(digits = 2, caption = "Predicted mean MMSE at 5 and 10 years at -1 SD, mean and +1 SD baseline volume (weighted GEE; 95% CI from the robust covariance; linear time assumed; MMSE is bounded at 30 so predictions near 30 are approximate).")

traj_contrast <- function(df, vol, group, times = c(5, 10)) {
  d <- get_group_data(df, group)
  covars <- setdiff(BASE_COVARS, omit_for(group))
  f <- as.formula(paste(OUTCOME, "~", vol, "* time_years +", paste(covars, collapse = " + ")))
  fit <- fit_gee(f, d, weight_col = "sw_trunc")$fit
  mf <- d %>% select(OASISID, all_of(c(vol, covars))) %>%
    distinct(OASISID, .keep_all = TRUE) %>% drop_na()
  V <- fit$geese$vbeta
  map_dfr(times, function(tt) {
    xb <- function(level) {
      nd <- mf; nd[[vol]] <- level; nd$time_years <- tt
      colMeans(model.matrix(delete.response(terms(fit)), data = nd))
    }
    dv  <- xb(1) - xb(-1)
    est <- sum(dv * coef(fit)); se <- sqrt(drop(t(dv) %*% V %*% dv))
    tibble(region = tidy_region(vol), group = group, time_years = tt,
           difference_plus1_vs_minus1 = est, lcl = est - 1.96 * se, ucl = est + 1.96 * se)
  })
}
contrast_tab <- expand_grid(vol = vols, group = dep_groups) %>%
  pmap_dfr(\(vol, group) traj_contrast(df_long, vol, group))
kable(contrast_tab, digits = 2, caption = "Difference in predicted MMSE between +1 SD and -1 SD baseline volume at 5 and 10 years (weighted GEE) with 95% CIs from the robust covariance.")

## 10A.3 Characteristics by latent MMSE trajectory class --------

# runs only if: GMM_OK
if (GMM_OK) {
  class_desc <- class_df %>%
    select(OASISID, class_label) %>%
    left_join(base %>% select(OASISID, baseline_age, sex_factor, race_factor, educ_years, apoe_e4_carrier,
                              gds_total, baseline_MMSE, entorhinal_norm, amygdala_norm), by = "OASISID") %>%
    select(-OASISID) %>%
    mutate(entorhinal_norm_x1000 = entorhinal_norm * 1000, amygdala_norm_x1000 = amygdala_norm * 1000) %>%
    select(-entorhinal_norm, -amygdala_norm)
  class_desc %>%
    tbl_summary(by = class_label,
                type = list(all_of(c("baseline_MMSE", "gds_total")) ~ "continuous"),
                statistic = list(all_continuous() ~ "{mean} ({sd})",
                                 all_of(c("gds_total", "baseline_MMSE")) ~ "{median} ({p25}, {p75})",
                                 all_categorical() ~ "{n} ({p}%)"),
                missing = "ifany") %>%
    add_overall() %>%
    modify_caption("**Baseline characteristics by latent MMSE trajectory class (most likely class).** Mean (SD), median (Q1, Q3) for skewed variables, or n (%). Descriptive only; classes are data-driven and uncertain.")
}

## 10A.4 Model specifications for every analysis --------

# Formulas are built from the same objects the models use (`BASE_COVARS`, `OUTCOME`, settings in the
# config chunk), so
# they match the code. `cov` = age_c + sex_factor + race_factor + educ_years + apoe_e4_carrier +
# gds_any;
# `cov (no dep)` = the same without gds_any (used whenever depressive symptoms are the stratifier,
# interacting
# variable or exposure).

cov_all   <- paste(BASE_COVARS, collapse = " + ")
cov_nodep <- paste(setdiff(BASE_COVARS, "gds_any"), collapse = " + ")
g_gee <- primary_key %>% filter(group == "Full sample") %>% slice(1)
g_cox <- cox_tab %>% filter(group == "Full sample") %>% slice(1)
sp <- function(section, analysis, status, outcome, formula, model, weights, sample, multiplicity) {
  tibble(section, analysis, status, outcome, formula, model, weights, sample, multiplicity)
}

spec_tab <- bind_rows(
  sp("5.1", "Person-level dropout model", "Prespecified missing-data check",
     "dropout (< 2 follow-up MMSE assessments)",
     paste0("dropout ~ baseline_MMSE + ", cov_all, " + entorhinal_z + amygdala_z"),
     "Logistic regression (glm); omnibus likelihood-ratio test vs intercept-only; Wald 95% CIs", "none",
     paste0(nrow(dropout_dat), " participants"), "diagnostic; none"),
  sp("5.2", "Little's MCAR test", "Prespecified missing-data check",
     "pattern of missing MMSE in annual bins (years 0 to 5)",
     "MMSE_y0 ... MMSE_y5 with age_c, educ_years, entorhinal_z, amygdala_z, female, nonwhite, apoe4, gds_any (and a second test on the MMSE columns only)",
     "naniar::mcar_test (chi-square test of MCAR)", "none", "participants with complete baseline covariates", "diagnostic; none"),
  sp("5.3", "Visit-level attendance model (generates the weights)", "Prespecified missing-data check",
     "attend_next (has a next MMSE observation)",
     paste0("attend_next ~ prev_outcome + time_years + ", cov_all, " + entorhinal_z + amygdala_z [denominator]; attend_next ~ time_years + ", cov_all, " [numerator]"),
     "GEE, binomial logit, independence, robust SE (geepack). Weight = cumulative product of lagged numerator/denominator probabilities (stabilized), truncated at the 99th percentile",
     "n/a (builds sw_trunc)", paste0(ipw_primary$n_at_risk, " at-risk visits; ", ipw_primary$n_dropout, " 'no next visit' events"), "diagnostic; none"),
  sp("6.1", "Working correlation comparison", "Prespecified", OUTCOME,
     paste0(OUTCOME, " ~ volume_z * time_years + ", cov_all),
     "GEE, Gaussian, identity; independence vs exchangeable vs AR(1); QIC", "none (unweighted)", "full sample", "none"),
  sp("6.2", "H4 (primary): volume x time", "Prespecified (primary)", OUTCOME,
     paste0(OUTCOME, " ~ volume_z * time_years + ", cov_all, "   [gds_any omitted in GDS strata]"),
     "GEE, Gaussian, identity link, independence working correlation, robust SE (geepack::geeglm); beta3 = volume_z:time_years; entorhinal and amygdala modelled separately; full sample, GDS = 0, GDS >= 1",
     "stabilized IPW (sw_trunc)", paste0(g_gee$n_id, " participants; ", g_gee$n_obs, " MMSE observations (full sample)"), "Benjamini-Hochberg across 6 tests"),
  sp("6.3", "Volume x time x depression interaction", "Prespecified (original H2, supplementary)", OUTCOME,
     paste0(OUTCOME, " ~ volume_z * time_years * gds_any + ", cov_nodep),
     "GEE as above; test of the three-way term", "stabilized IPW (sw_trunc)", "full sample", "none (supplementary test of original H2)"),
  sp("6.4", "Alternative codings of depressive symptoms (GEE and Cox)", "Exploratory", paste0(OUTCOME, "; time to conversion"),
     paste0(OUTCOME, " ~ volume_z * time_years * D + ", cov_nodep, ";  Surv(time, event) ~ volume_z * D + ", cov_nodep, ";   D = gds_total (per point) | gds_ord (0/1-2/>=3); stratified by 0 / 1-2 / >=3"),
     "GEE (weighted) and Cox (coxph); interaction term; stratified models", "stabilized IPW for GEE", "full sample", "none"),
  sp("6.5a", "Latent MMSE trajectory classes", "Exploratory", OUTCOME,
     "hlme: MMSE ~ t + age_c; mixture = ~ t; random = ~ t; subject = id; ng = 1 to 4; nwg = TRUE; gridsearch with 30 random starts",
     "Growth mixture model (lcmm::hlme); class number = lowest BIC among models with entropy >= 0.7 and no class < 5%; most-likely class assignment", "none", paste0(n_distinct(df_long$OASISID), " participants"), "none"),
  sp("6.5b", "H5 (part): volume predicting MMSE class", "Exploratory", "latent MMSE class",
     paste0("class ~ volume_z + ", cov_all),
     "Logistic (two classes) or multinomial regression (nnet::multinom); largest class = reference", "none", "participants with a class assignment", "none"),
  sp("6.5c", "H5: depressive symptoms predicting the declining class", "Post hoc", "membership of the declining MMSE class",
     paste0("declining ~ D + ", cov_nodep, "  [+ volume_z]; D = gds_any | gds_total | gds_nomem (GDS minus item 10)"),
     "Logistic regression (glm), Wald 95% CIs", "none", "participants with a class assignment", "none (7 tests; Bonferroni threshold about 0.007 noted)"),
  sp("6.6a", "H3: additive interaction (RERI)", "Exploratory", "time to conversion",
     paste0("Surv(time, event) ~ joint + ", cov_nodep, ";  joint = neither / low volume only / symptoms only / both"),
     "Cox (coxph); low volume = lowest third; symptoms = GDS >= 1 or >= 3; RERI and AP by simulation (10,000 draws from the coefficient distribution)", "none", "full sample", "none"),
  sp("6.6a2", "H3 checks: multiplicative scale, cutoffs, risk scale, interactionR, additive hazards", "Exploratory", "time to conversion",
     paste0("Surv(time, event) ~ low01 * dep01 + ", cov_nodep, "  |  Surv(time, event) ~ joint + ", cov_nodep, "  |  Aalen additive: const(low01) + const(dep01) + const(low01*dep01) + covariates"),
     "Cox (product term; four-level joint exposure); bootstrap risk-scale contrast at 5 and 10 years; interactionR (delta method); timereg::aalen (additive hazards); low volume = lowest third or quarter, symptoms = GDS >= 1 or >= 3", "none", "full sample", "none"),
  sp("6.6c", "Incremental prognostic value of depressive symptoms beyond volume", "Exploratory", "time to conversion",
     paste0("Surv(time, event) ~ ", cov_nodep, "  [+ entorhinal_z + amygdala_z]  [+ gds_total]  (four nested models)"),
     paste0("Cox (coxph); Harrell C with bootstrap optimism correction (", PROG_BOOT, " resamples), Delta C with percentile CI, likelihood-ratio tests, calibration by risk fifths and slope, decision curve (dcurves)"), "none", "full sample", "none"),
  sp("6.6b", "H2: course of depressive symptoms (landmark)", "Exploratory", "time to conversion after the landmark",
     paste0("Surv(time_lm, event) ~ X + ", cov_nodep, "  [+ entorhinal_z + amygdala_z]; X = persistence | mean_gds | change_gds (+ first_gds)"),
     paste0("Cox (coxph), landmark at ", LANDMARK_YEARS, " years; GDS assessments in the window from baseline to the landmark (>= 2 required)"), "none", "participants event-free and followed at the landmark", "none"),
  sp("6.7a", "H2: time-varying lagged GDS and conversion", "Exploratory", "time to conversion",
     paste0("Surv(start, stop, event) ~ X + ", cov_nodep, "  [+ volumes] + cluster(OASISID);  X = most recent earlier GDS | mean of earlier GDS (lag 0 or 1 year)"),
     "Cox, counting-process data with robust SE", "none", "all participants (intervals between CDR visits)", "none"),
  sp("6.7b", "H2: GDS trajectory classes", "Exploratory", "GDS (square root); time to conversion; declining MMSE class",
     paste0("hlme: sqrt(GDS) ~ t + age_c (mixture ~ t, random ~ t, ng = 1 to 3);  Surv(time_lm, event) ~ gds_class + ", cov_nodep, ";  declining ~ gds_class + ", cov_nodep),
     "Growth mixture model, then landmark Cox and logistic regression", "none", "participants with >= 3 GDS assessments in 3 years", "none"),
  sp("7", "H1: volume and conversion", "Prespecified (secondary)", "time to conversion (CDR >= 0.5)",
     paste0("Surv(time, event) ~ volume_z + ", cov_all, "   [gds_any omitted in GDS strata]"),
     "Cox proportional hazards (coxph); Schoenfeld residuals for proportional hazards; events per parameter reported", "none",
     paste0(g_cox$n, " participants; ", g_cox$events, " events (full sample)"), "Benjamini-Hochberg across 6 tests"),
  sp("7.1a", "Interval-censored model", "Prespecified sensitivity", "time to conversion (interval-censored)",
     paste0("cbind(int_left, int_right) ~ volume_z + ", cov_all), "icenReg::ic_par, Weibull, proportional hazards", "none", "as Cox", "none"),
  sp("7.1b", "Fine-Gray competing-risks model", "Prespecified sensitivity", "conversion with death as a competing event",
     paste0("Surv(fgstart, fgstop, fgstatus) ~ volume_z + ", cov_all, " + cluster(OASISID)"), "Subdistribution hazard (survival::finegray + coxph)", "Fine-Gray weights", "as Cox", "none"),
  sp("7.2", "IPCW Cox model", "Prespecified sensitivity", "time to conversion",
     paste0("Surv(start, stop, event) ~ volume_z + ", cov_all, " + cluster(OASISID)"),
     "Cox, counting-process data with stabilized inverse-probability-of-censoring weights and robust SE", "stabilized IPCW (truncated at the 99th percentile)", "as Cox", "none"),
  sp("8.1-8.3", "GEE sensitivity analyses", "Prespecified sensitivity", OUTCOME,
     paste0(OUTCOME, " ~ volume_z * time_years + ", cov_all),
     "Unweighted GEE; never-converters only; weighted GEE under administrative thresholds of Inf, 8, 5 and 3 years", "none / stabilized IPW", "as primary (never-converters: converted == 0)", "none"),
  sp("8.4", "Precision and power", "Design-based", "-", "smallest detectable difference = (z[0.975] + z[0.80]) x SE of the interaction; power = P(|Z| > 1.96) given the effect and SE",
     "calculations from observed standard errors (not 'observed power')", "n/a", "as the corresponding models", "none")
)
gt::gt(spec_tab) %>%
  gt::tab_header(title = "Model specifications for every analysis") %>%
  gt::tab_options(table.font.size = gt::px(11)) %>%
  gt::cols_width(section ~ gt::px(60), analysis ~ gt::px(150), status ~ gt::px(110), formula ~ gt::px(320),
                 model ~ gt::px(260), weights ~ gt::px(110), sample ~ gt::px(150), multiplicity ~ gt::px(110))

## 10A.5 Variable definitions and analysis settings --------

settings_tab <- tibble::tribble(
  ~item, ~definition,
  "Time origin", "Baseline cognitive assessment (earliest valid CDR sum of boxes); time in years = days / 365.25",
  "Cognitively normal", "Global CDR = 0 at baseline",
  "Baseline MRI", paste0("Valid FreeSurfer scan closest in time to baseline; must be within ", MRI_WINDOW_DAYS, " days"),
  "Brain volumes", "Mean of left and right entorhinal or amygdala volume divided by eTIV, z-scored in the analytic sample (1 SD higher = +1)",
  "Conversion", paste0("First follow-up visit with global CDR ", CONVERSION_RULE, " ", CONVERSION_CUTOFF, "; censored at last CDR visit"),
  "Cognitive decline outcome", "MMSE (0-30; higher is better); H4 corresponds to a positive volume x time coefficient",
  "Depressive symptoms", paste0("GDS-15 closest to baseline within ", GDS_WINDOW_DAYS, " days; codes outside 0-15 set to missing; prespecified coding GDS = 0 vs >= 1"),
  "Alternative GDS codings", "Continuous; ordinal (0 / 1-2 / >= 3)",
  "Covariates (primary)", paste(BASE_COVARS, collapse = ", "),
  "Covariate coding", "age_c = age at baseline centred at the sample mean; sex (male/female); race (White vs non-White); educ_years; apoe_e4_carrier (>= 1 e4 allele); gds_any (GDS 0 vs >= 1)",
  "Analytic sample", paste0("Participants with >= 1 follow-up CDR and >= 1 follow-up MMSE (COMMON_SAMPLE = ", COMMON_SAMPLE, ")"),
  "Dropout rules", paste0("Last observation within ", DEATH_WINDOW_YEARS, " years before death = not dropout; last observation at or after ", ADMIN_YEARS, " years = administrative end"),
  "Weights", paste0("Stabilized inverse-probability weights, truncated at the ", 100 * IPW_TRUNC, "th percentile"),
  "Events per variable threshold", paste0(MIN_EPV, " events per model parameter"),
  "Low volume (RERI)", paste0("Lowest ", round(100 * RERI_LOW_PROB), "% of the sample, per region"),
  "Landmark (symptom course)", paste0(LANDMARK_YEARS, " years"),
  "Multiplicity", "Benjamini-Hochberg within two prespecified families (6 GEE tests; 6 Cox tests); all other analyses unadjusted and exploratory"
)
kable(settings_tab, caption = "Variable definitions and analysis settings (values are read from the config chunk).")

# 11. Software --------

sessionInfo()

## Notes and assumptions to confirm --------

# * Outcome. The longitudinal outcome is MMSE (higher = better, so H4 is beta3 > 0). It replaced
#   CDRSUM
#   because CDRSUM is mostly zeros in cognitively normal adults and overlaps with conversion, which is
#   built from the same instrument. Disclose this change and the reason in the Methods. MMSE has its
# own
#   ceiling (about half of scores are 30), so expect small slopes and limited power.
# * Sample. One analytic sample is used for every analysis: cognitively normal participants with a
#   baseline MRI within 2 years and at least one follow-up CDR and at least one follow-up MMSE
#   (`COMMON_SAMPLE = TRUE`). Requiring a follow-up MMSE drops participants who have a follow-up CDR
# but
#   no follow-up MMSE; set `COMMON_SAMPLE <- FALSE` to run the Cox analyses on everyone with a follow-
# up
#   CDR as a check that this exclusion does not change the conversion results.
# * Primary analysis. Stabilized IPW-GEE is primary and unweighted GEE is a sensitivity analysis (see
#   5.6). The MCAR checks are evidence, not proof; nothing in the observed data can rule out MNAR.
# * No follow-up cut-off. MMSE is missing at many late visits. Late visits are kept and the weights
#   reflect how likely they were to be observed; restricting follow-up (e.g. to 11 years) is a
# possible
#   extra sensitivity analysis.
# * The last-visit artifact. OASIS-3 `days_to_visit` is relative to each participant's own entry, so
#   the end of the study cannot be distinguished from dropout. In the weights, a last MMSE observation
#   within `DEATH_WINDOW_YEARS` of death is not dropout and one at or after `ADMIN_YEARS` of follow-up
#   is treated as administrative; Section 8.3 shows the results across thresholds. `ADMIN_YEARS` was
# set
#   after initial runs; say so in the Methods. Skipped (non-terminal) visits are not modelled.
# * Weights are estimated once in the full GEE sample and applied within strata; truncation at the
#   `IPW_TRUNC` percentile trades some bias for stability. Sandwich SEs ignore weight estimation
#   (conservative).
# * IPCW Cox treats non-attendance before conversion as censoring and weights the intervals
#   accordingly; it is a sensitivity analysis and is not FDR-adjusted.
# * Depressive-symptom coding. The prespecified split (GDS = 0 vs >= 1) is kept for Sections 6.2-6.3.
#   Section 6.4 adds exploratory alternatives (continuous GDS and an ordinal 0 / 1-2 / >= 3 coding
# with a
#   trend test). Report all codings tried, state
#   that the 0 vs >= 1 split was prespecified and the others were added afterwards, and do not adjust
# or
#   select among them on the basis of which gives a significant interaction.
# * Latent trajectory classes. Section 6.5 fits growth mixture models (1 to 4 classes) to MMSE with
#   pre-specified selection rules. It is exploratory, unweighted, and a Gaussian model is only an
# approximation
#   for a bounded outcome; class assignment is probabilistic. It needs the optional `lcmm` package and
# a few
#   minutes to run; if a single class is selected the class-based analyses are skipped.
# * Post hoc depression-by-class analysis. Section 6.5 includes a post hoc logistic regression of
#   membership of the declining latent class on depressive symptoms, added after noticing that the
# class
#   had more symptoms descriptively. Report it as post hoc and exploratory, with the codings shown.
# * Two further depression analyses (Section 6.6). Additive interaction (RERI) between low volume and
#   depressive symptoms, and a landmark analysis of the course of depressive symptoms and conversion.
# They were
#   added after seeing the other results,
#   are exploratory, and no correction for multiplicity was applied; report them as hypothesis-
# generating
#   together with all the other exploratory depression analyses.
# * GDS trajectories (Section 6.7). A time-varying lagged Cox model and a latent-class analysis of GDS
#   trajectories (landmark design), added after the other depression analyses and exploratory; no
# correction for
#   multiplicity. Predictors are always measured before the outcome they predict. The latent-class
# part uses only
#   participants with at least three GDS assessments in the first three years and needs the optional
# `lcmm` package.
# * Supplementary tables (Section 10A) and extra descriptive tables (Section 3.1). Added to document
#   descriptive statistics with 95% confidence intervals (exact intervals for proportions, t-based for
# means,
#   cluster-bootstrap for percentages of MMSE observations), predicted-MMSE contrasts with CIs,
# characteristics by
#   latent class, and a specification table for every model. Rows from exploratory analyses appear
# only if those
#   analyses were run. QIC values, Little's test and power calculations are not estimates with
# confidence
#   intervals and are reported as they are.
# * Colour theme. All figures take their colours from one theme (`THEME` in the config chunk; options
#   P02, P57,
#   P58, P63, all colour-blind safe). Changing `THEME` recolours every figure on the next knit,
# including the class
#   and retention plots, which previously used ggplot's default colours.
# * Power. Section 8.4 reports the smallest between-group difference the depression-interaction tests
#   could detect and the power within each stratum. Cite these when stating that there is "no
# evidence"
#   of effect modification, since the intervals are wide.
# * Aims and hypotheses. Hypotheses are numbered by outcome (see the table at the top of this
#   document):
#   Aim 1 conversion (H1 volume, H2 depressive symptoms, H3 joint effect); Aim 2 decline (H4 volume,
# exploratory latent
#   classes, H5 depression and the declining class). Only H1 and H4 were prespecified (as the original
# H3 and H1), and only they
#   are adjusted for multiple testing; the Methods should state the renumbering.
# * Caching of the slow models. The latent-class models are saved to `gmm_mmse_models.rds` and
#   `gmm_gds_models.rds` in the
#   working folder on the first knit and reloaded afterwards. Delete those files to refit. Set
# `RUN_GMM <- FALSE` to skip them.
# * What "conversion" means. Conversion is a global CDR of 0.5 or higher, which covers mild cognitive
#   impairment and very mild dementia (CDR is a staging scale, not a diagnosis). Most converters
# stayed at 0.5
#   (Section 3.2); progression to CDR >= 1 was too infrequent to analyse separately. State this as a
# limitation and
#   describe the outcome as conversion to cognitive impairment (CDR >= 0.5), not dementia and not a
# diagnosis of MCI.
# * Conversion rule (`>=` vs `>` 0.5), GDS window, and race categories are exposed in the
#   config/covariate chunks for you to confirm and report in the Methods.
# * References for 5.6: Fitzmaurice, G. M., Laird, N. M., & Ware, J. H. (2011). *Applied
#   longitudinal analysis* (2nd ed.). Wiley. Liang & Zeger (1986), Robins et al. (1995) and Pan (2001)
#   are already in your Methods reference list.
