# ===============================================================================================
# HABS-HD and OASIS-3 pooled analysis: brain structure, depressive symptoms, and conversion
#
# No data are included. Put your data folders in config.R (copy config_example.R): HABS_HD_DIR and OASIS3_DIR.
# In RStudio: Session > Set Working Directory > To Source File Location, then run top to bottom
# (Ctrl+Shift+Enter = Source with Echo, which also prints the tables).
# ===============================================================================================

# This file prints counts, percentiles, and model results only. It never prints a participant's row or
# ID.
# Do not add `head(df)` or `print(df)`. Any count of 1 to 10 people is shown as "<11".
# If a step fails, the error message is printed in the HTML and the file keeps going.

## How the two cohorts are combined --------

# Both cohorts are analyzed together as individual-level data, with five choices that make the two
# comparable:

# 1. Same outcome. Conversion is a Clinical Dementia Rating (CDR) of 0.5 or higher after a CDR of 0 at
#   baseline. (HABS-HD also has a consensus diagnosis, but OASIS-3 does not, so the CDR is the shared
#   outcome.)
# 2. Same depressive-symptom measure. OASIS-3 uses the 15-item Geriatric Depression Scale (GDS-15).
#   HABS-HD gave the 30-item version, so the GDS-15 is scored from its 30 items. The main modifier is
#   the GDS-15 per 3 points; "high" is a GDS-15 of 5 or more.
# 3. Same brain measures, standardized within each cohort. Hippocampal volume (adjusted for head size)
#   and the thickness of the five cortical regions, each averaged over left and right and converted to
#   a z-score within its own cohort. If the OASIS-3 file has no thickness columns, its cortical
#   regions fall back to volumes adjusted for head size, and the script says so.
# 4. Same covariates. Age, sex, education, APOE e4, ethnicity (White, Black, Hispanic, Other), and a
#   scanner group (Skyra, Vida1, or OASIS-3). The OASIS-3 scanner group also absorbs other differences
#   between the cohorts.
# 5. Same model. The discrete-time hazard model from the HABS-HD script, with one baseline hazard per
#   interval. Results are shown for the pooled data and for each cohort, with a test of whether the
#   cohorts differ (heterogeneity).

# The age cutoff is 55 or older in both cohorts. Because OASIS-3 has few people with high GDS-15
# scores, the continuous GDS-15 is the main modifier.

## Settings and helpers --------

library(readxl)
library(knitr)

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
folder <- get_data_dir("HABS_HD_DIR")
min_age       <- 55          # youngest age to include
gds_cutoff    <- 10          # GDS-30 score that counts as "high symptoms"
adjust_method <- "BH"        # p value adjustment: "BH", "BY", "bonferroni", or "none"
oasis_dir <- get_data_dir("OASIS3_DIR")
gds15_cutoff  <- 5           # GDS-15 score that counts as "high symptoms" (the standard cutoff)

# ---- small utilities --------------------------------------------------------------------------
hide_small <- function(n) ifelse(n > 0 & n < 11, "<11", trimws(formatC(n, format = "d", big.mark = ",")))
z_score    <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
fmt_p      <- function(p) ifelse(p < 0.001, "<.001", sub("^0", "", sprintf("%.3f", p)))
fmt_hr     <- function(est, lo, hi) sprintf("%.2f [%.2f, %.2f]", est, lo, hi)
safe       <- function(expr) tryCatch(expr, error = function(e) NULL)

# Turn a year and month (number like 4 or text like "Apr") into a decimal year
visit_date <- function(year, month) {
  m <- suppressWarnings(as.numeric(month))
  m[is.na(m)] <- match(substr(month[is.na(m)], 1, 3), month.abb)
  year + (m - 1) / 12
}

# A tidy table of counts for one variable (small groups hidden)
count_tab <- function(x, label) {
  t <- as.data.frame(table(x))
  names(t) <- c(label, "people")
  t$people <- hide_small(t$people)
  t
}

# A one-row summary of a number (percentiles), ignoring codes like -8888 and -9999
pct_tab <- function(x, label) {
  x <- x[!is.na(x) & x > -8000]
  if (length(x) < 11) return(data.frame(variable = label, n = "<11"))
  q <- round(as.numeric(quantile(x, c(0.05, 0.25, 0.5, 0.75, 0.95))), 1)
  data.frame(variable = label, n = hide_small(length(x)), p5 = q[1], p25 = q[2], median = q[3], p75 = q[4], p95 = q[5])
}

# ---- reading files ----------------------------------------------------------------------------
# Newest CSV that starts with a name (for example "dx"); column names made UPPER CASE
read_clean <- function(name) {
  files <- list.files(folder, pattern = paste0("^", name, "_.*csv$"), full.names = TRUE)
  file  <- sort(files, decreasing = TRUE)[1]
  df    <- read.csv(file, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  names(df) <- toupper(names(df))
  df
}

# The "Scan k ... Inclusions" sheet of an imaging Excel file (k = 1 for the first MRI, 2 for the second)
read_scan <- function(name, k = 1) {
  file   <- list.files(folder, pattern = paste0(name, ".*xlsx$"), full.names = TRUE)[1]
  sheets <- excel_sheets(file)
  sheet  <- sheets[grepl(paste0("scan ?", k, "([^0-9]|$)"), sheets, ignore.case = TRUE) & grepl("inclusion", sheets, ignore.case = TRUE)][1]
  df     <- as.data.frame(read_excel(file, sheet = sheet))
  names(df) <- toupper(names(df))
  df
}

# Row means that return NA (not NaN) when nothing is available; na_ok = TRUE uses whatever is available
row_mean <- function(m, na_ok = FALSE) {
  r <- rowMeans(m, na.rm = na_ok)
  r[is.nan(r)] <- NA
  r
}

# ---- the survival data: one row per person per interval between visits -------------------------
# v needs: MED_ID, time (decimal year), bad (1 = impaired at that visit), sorted by MED_ID and time.
# Each interval runs from one visit to the next visit of the SAME person. A person leaves after the first "bad" visit.
make_long <- function(v) {
  n    <- nrow(v)
  same <- v$MED_ID[-1] == v$MED_ID[-n]
  out  <- data.frame(MED_ID = v$MED_ID[-1][same], start_time = v$time[-n][same], years = diff(v$time)[same], event = as.numeric(v$bad[-1][same]))
  out$interval <- ave(seq_len(nrow(out)), out$MED_ID, FUN = seq_along)      # works for numeric or text IDs
  out$end_time <- ave(out$years, out$MED_ID, FUN = function(x) cumsum(ifelse(is.na(x), 0, x)))   # years since the start
  before       <- ave(out$event, out$MED_ID, FUN = cumsum) - out$event
  out <- out[before == 0 & !is.na(out$years) & out$years > 0, ]
  out$interval3 <- pmin(out$interval, 3)      # intervals 3 and later are pooled (few people)
  out
}

# Scanner groups with very few people (for example Vida2, which has almost no follow-up yet) cannot be estimated
# and break cross-validation, so they are combined with Vida1. The original scanner is kept as scanner_orig.
collapse_scanner <- function(dat, min_people = 30) {
  n_sc  <- tapply(dat$MED_ID, dat$scanner, function(x) length(unique(x)))
  small <- names(n_sc)[!is.na(n_sc) & n_sc < min_people]
  if (length(small) > 0) {
    levels(dat$scanner)[levels(dat$scanner) %in% small] <- "Vida1"
    cat("Scanner groups with fewer than", min_people, "people were combined with Vida1:", paste(small, collapse = ", "), "\n")
  }
  dat$scanner <- droplevels(dat$scanner)
  dat
}

# Intervals + covariates + brain measures for any person table (used for the MCI and larger-sample analyses)
# bad_from: the diagnosis code that counts as the event (1 = MCI or dementia, 2 = dementia)
analysis_data <- function(ppl, bad_from = 1) {
  v <- dx[dx$MED_ID %in% ppl$MED_ID, c("MED_ID", "VISIT_ID", "VISIT_YEAR", "VISIT_MONTH", "cog")]
  v$time <- visit_date(v$VISIT_YEAR, v$VISIT_MONTH)
  v <- v[order(v$MED_ID, v$VISIT_ID), ]
  v$bad <- as.numeric(v$cog >= bad_from)
  out <- merge(make_long(v), ppl[, keep], by = "MED_ID")
  out <- out[complete.cases(out[, need]), ]
  collapse_scanner(out)
}

# ---- the model ----------------------------------------------------------------------------------
covs <- "factor(interval3) + offset(log(years)) + age + sex + educ + ethnicity + apoe + scanner"

# One brain measure (region) and one symptom measure (moderator). Fits three models:
#   m0: brain measure only;  m1: brain measure + symptoms;  m2: brain measure x symptoms (interaction)
# adjust_for: optional extra column to adjust for (used in the rate-of-loss analysis)
fit_one <- function(label, region, moderator, dat, adjust_for = NULL) {
  d <- dat[!is.na(dat[[region]]) & !is.na(dat[[moderator]]), ]
  if (!is.null(adjust_for)) { d$adj <- d[[adjust_for]]; d <- d[!is.na(d$adj), ] }
  d$z <- d[[region]]
  d$m <- d[[moderator]]
  d$scanner   <- droplevels(d$scanner)
  d$ethnicity <- droplevels(d$ethnicity)
  cov_text <- covs
  if (nlevels(d$scanner) < 2)   cov_text <- sub(" \\+ scanner", "", cov_text)      # a single scanner group cannot be a covariate
  if (nlevels(d$ethnicity) < 2) cov_text <- sub(" \\+ ethnicity", "", cov_text)
  rhs_cov <- paste(cov_text, if (!is.null(adjust_for)) "+ adj" else "")
  fit <- function(rhs) glm(as.formula(paste("event ~", rhs_cov, "+", rhs)), data = d, family = binomial(link = "cloglog"), control = glm.control(maxit = 50))

  m0 <- fit("z")
  m1 <- fit("z + m")
  m2 <- fit("z * m")
  b1 <- summary(m1)$coefficients["z", ]
  b2 <- summary(m2)$coefficients
  v2 <- vcov(m2)
  est_high <- b2["z", 1] + b2["z:m", 1]
  se_high  <- sqrt(v2["z", "z"] + v2["z:m", "z:m"] + 2 * v2["z", "z:m"])
  lrt <- anova(m0, m1, test = "Chisq")

  data.frame(region = label, people = length(unique(d$MED_ID)), events = sum(d$event),
             hr_main = exp(b1[1]), lo_main = exp(b1[1] - 1.96 * b1[2]), hi_main = exp(b1[1] + 1.96 * b1[2]), p_main = b1[4],
             hr_low  = exp(b2["z", 1]), lo_low = exp(b2["z", 1] - 1.96 * b2["z", 2]), hi_low = exp(b2["z", 1] + 1.96 * b2["z", 2]),
             hr_high = exp(est_high), lo_high = exp(est_high - 1.96 * se_high), hi_high = exp(est_high + 1.96 * se_high),
             ratio = exp(b2["z:m", 1]), lo_ratio = exp(b2["z:m", 1] - 1.96 * b2["z:m", 2]), hi_ratio = exp(b2["z:m", 1] + 1.96 * b2["z:m", 2]),
             p_int = b2["z:m", 4], p_gds_added = lrt$"Pr(>Chi)"[2], row.names = NULL)
}

# ---- tables of results ----------------------------------------------------------------------------
# invert = TRUE shows "per 1 SD SMALLER brain measure" (use it for baseline structure).
# invert = FALSE shows "per 1 SD higher" (use it for the rate of loss, where higher means faster loss).
show_main <- function(res, invert = TRUE, caption = "") {
  res$p_adj <- p.adjust(res$p_main, method = adjust_method)
  est <- if (invert) fmt_hr(1 / res$hr_main, 1 / res$hi_main, 1 / res$lo_main) else fmt_hr(res$hr_main, res$lo_main, res$hi_main)
  kable(data.frame(region = res$region, people = hide_small(res$people), events = hide_small(res$events), HR = est,
                   p = fmt_p(res$p_main), p_adjusted = fmt_p(res$p_adj)), caption = caption)
}
show_int <- function(res, invert = TRUE, caption = "") {
  res$p_adj <- p.adjust(res$p_int, method = adjust_method)
  f <- function(e, l, h) if (invert) fmt_hr(1 / e, 1 / h, 1 / l) else fmt_hr(e, l, h)
  kable(data.frame(region = res$region, HR_low_symptoms = f(res$hr_low, res$lo_low, res$hi_low), HR_high_symptoms = f(res$hr_high, res$lo_high, res$hi_high),
                   ratio_of_HRs = f(res$ratio, res$lo_ratio, res$hi_ratio), p_interaction = fmt_p(res$p_int), p_adjusted = fmt_p(res$p_adj)), caption = caption)
}

# A simple CONSORT-style flow chart: main boxes down the left, exclusion boxes to the right.
# main = text for each main box (top to bottom); excl = text for the exclusion box after each main box except the last
draw_flow <- function(main, excl) {
  n <- length(main)
  par(mar = c(0, 0, 1, 0))
  plot(NULL, xlim = c(0, 10), ylim = c(0, 2 * n), axes = FALSE, xlab = "", ylab = "", main = "Participant flow")
  for (i in 1:n) {
    y <- 2 * (n - i) + 1
    rect(0.3, y - 0.65, 4.7, y + 0.65);  text(2.5, y, main[i], cex = 0.8)
    if (i < n) {
      arrows(2.5, y - 0.65, 2.5, y - 1.35, length = 0.08)               # arrow to the next main box
      arrows(2.5, y - 1, 5.4, y - 1, length = 0.08)                     # arrow to the exclusion box
      rect(5.4, y - 1.6, 9.8, y - 0.4);  text(7.6, y - 1, excl[i], cex = 0.75)
    }
  }
}

# Area under the curve (how well a prediction separates events from non-events)
auc_fun <- function(pred, y) {
  r <- rank(pred); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Part A: HABS-HD --------

dx    <- read_clean("dx")
gds   <- read_clean("gds")
demo  <- read_clean("interviewdemographics")
apoe  <- read_clean("genomics")
educ  <- read_clean("residence")
cdr   <- read_clean("consensuscdr")
hippo <- read_scan("Hippocampal_Volume_HippoDeep", 1)
thick <- read_scan("CorticalThickness_Data", 1)

# Usable diagnoses only: 0 = unimpaired, 1 = MCI, 2 = dementia
dx$cog <- dx$CDX_COG
dx$cog[!dx$cog %in% c(0, 1, 2)] <- NA
dx <- dx[!is.na(dx$cog), ]

item_cols  <- paste0("GDS_", 1:30)
thick_cols <- c("L_ENTORHINAL_THICKAVG", "R_ENTORHINAL_THICKAVG", "L_PARAHIPPOCAMPAL_THICKAVG", "R_PARAHIPPOCAMPAL_THICKAVG",
                "L_MEDIALORBITOFRONTAL_THICKAVG", "R_MEDIALORBITOFRONTAL_THICKAVG",
                "L_ROSTRALANTERIORCINGULATE_THICKAVG", "R_ROSTRALANTERIORCINGULATE_THICKAVG", "L_INSULA_THICKAVG", "R_INSULA_THICKAVG")

build_people <- function(start_cog = 0, age_min = 55, relaxed = FALSE) {
  # --- who is in, and their information at visit 1
  p <- dx[dx$VISIT_ID == 1 & dx$cog == start_cog, c("MED_ID", "VISIT_ID")]
  p <- merge(p, demo[, c("MED_ID", "VISIT_ID", "AGE", "ID_GENDER", "ETHNICITY")], by = c("MED_ID", "VISIT_ID"))
  p <- merge(p, educ[, c("MED_ID", "VISIT_ID", "ID_EDUCATION")], by = c("MED_ID", "VISIT_ID"), all.x = relaxed)
  p <- merge(p, gds[, c("MED_ID", "VISIT_ID", "GDS_TOTAL", "GDS_SCORE_C", item_cols)], by = c("MED_ID", "VISIT_ID"))
  p <- merge(p, apoe[, c("MED_ID", "APOE4_POSITIVITY")], by = "MED_ID", all.x = relaxed)
  p <- merge(p, hippo[, c("MED_ID", "L_HIPPOCAMPUS", "R_HIPPOCAMPUS", "ICV_HD", "SCANNER_MRI", "MRI_YEAR", "MRI_MONTH")], by = "MED_ID")
  p <- merge(p, thick[, c("MED_ID", thick_cols)], by = "MED_ID")
  p <- p[!is.na(p$AGE) & p$AGE >= age_min, ]

  # --- codes like -8888 (refused) and -9999 (missing) become NA; brain measures of 0 or less become NA
  for (v in c("ID_GENDER", "ID_EDUCATION", "GDS_TOTAL", "GDS_SCORE_C", "APOE4_POSITIVITY")) p[[v]][p[[v]] < 0] <- NA
  for (v in c("L_HIPPOCAMPUS", "R_HIPPOCAMPUS", "ICV_HD", thick_cols)) {
    x <- as.numeric(p[[v]]); x[x <= 0] <- NA; p[[v]] <- x
  }

  # --- six brain measures: average of left and right (both sides needed unless relaxed)
  p$hippo   <- row_mean(cbind(p$L_HIPPOCAMPUS, p$R_HIPPOCAMPUS), relaxed)
  p$entor   <- row_mean(cbind(p$L_ENTORHINAL_THICKAVG, p$R_ENTORHINAL_THICKAVG), relaxed)
  p$parahip <- row_mean(cbind(p$L_PARAHIPPOCAMPAL_THICKAVG, p$R_PARAHIPPOCAMPAL_THICKAVG), relaxed)
  p$mofc    <- row_mean(cbind(p$L_MEDIALORBITOFRONTAL_THICKAVG, p$R_MEDIALORBITOFRONTAL_THICKAVG), relaxed)
  p$racc    <- row_mean(cbind(p$L_ROSTRALANTERIORCINGULATE_THICKAVG, p$R_ROSTRALANTERIORCINGULATE_THICKAVG), relaxed)
  p$insula  <- row_mean(cbind(p$L_INSULA_THICKAVG, p$R_INSULA_THICKAVG), relaxed)
  p$mri1_time <- visit_date(p$MRI_YEAR, p$MRI_MONTH)

  # Hippocampal volume depends on head size, so remove the part explained by intracranial volume
  ok <- !is.na(p$hippo) & !is.na(p$ICV_HD)
  p$hippo_adj <- NA
  p$hippo_adj[ok] <- resid(lm(hippo ~ ICV_HD, data = p[ok, ]))

  # Standardize each measure within this sample (thickness is not adjusted for head size)
  p$hippo_z   <- z_score(p$hippo_adj)
  p$entor_z   <- z_score(p$entor)
  p$parahip_z <- z_score(p$parahip)
  p$mofc_z    <- z_score(p$mofc)
  p$racc_z    <- z_score(p$racc)
  p$insula_z  <- z_score(p$insula)

  # Composites: MTL = hippocampus + entorhinal + parahippocampal; depression-related = medial OFC + rostral ACC + insula
  p$mtl_z <- z_score(row_mean(p[, c("hippo_z", "entor_z", "parahip_z")], relaxed))
  p$dep_z <- z_score(row_mean(p[, c("mofc_z", "racc_z", "insula_z")], relaxed))

  # --- covariates
  p$age       <- (p$AGE - 65) / 5                       # per 5 years, centered at 65
  p$sex       <- p$ID_GENDER                            # 0 = male, 1 = female
  p$educ      <- p$ID_EDUCATION - 14                    # years, centered at 14
  if (relaxed) p$educ[is.na(p$educ)] <- 0               # missing education set to the typical value (14 years)
  p$ethnicity <- relevel(factor(ifelse(p$ETHNICITY %in% c("White", "Black", "Hispanic"), p$ETHNICITY, NA)), ref = "White")
  p$apoe      <- if (relaxed) factor(ifelse(is.na(p$APOE4_POSITIVITY), "missing", p$APOE4_POSITIVITY), levels = c("0", "1", "missing")) else p$APOE4_POSITIVITY
  p$scanner   <- factor(ifelse(p$SCANNER_MRI == "Vida1a", "Vida1", p$SCANNER_MRI))   # Vida1a treated as Vida1 (to confirm)
  p$scanner_orig <- p$scanner

  # --- depressive symptoms: main measure (GDS-30, high = at or above the cutoff)
  p$gds_high <- as.numeric(p$GDS_TOTAL >= gds_cutoff)
  p$gds5     <- p$GDS_TOTAL / 5                         # per 5 GDS points

  # Alternative versions scored from the 30 items. In this file every item is already coded 1 = the depressed answer
  # (the codebook gives 1 = Yes for most items and 1 = No for the reverse-keyed ones), so a score is the sum of the items.
  pts <- as.matrix(p[, item_cols])
  pts[pts < 0] <- NA
  agree <- mean(rowSums(pts) == p$GDS_TOTAL, na.rm = TRUE)                 # should be close to 1
  p$gds15       <- rowSums(pts[, c(1, 2, 3, 4, 7, 8, 9, 10, 12, 14, 15, 17, 21, 22, 23)])    # 15-item short form
  p$gds15_nomem <- rowSums(pts[, c(1, 2, 3, 4, 7, 8, 9, 10, 12, 15, 17, 21, 22, 23)])        # short form without the memory item (item 14)
  p$gds_nocog   <- p$GDS_TOTAL - p$GDS_SCORE_C                                                # 30-item total without the cognitive subscale
  share <- mean(p$gds_high, na.rm = TRUE)                                                     # each alternative's "high" has the same share of people
  high_like_main <- function(x) {                                                            # lowest cutoff whose "high" group is no larger than the main one
    cuts <- sort(unique(x[!is.na(x)]))                                                       # (scores tie a lot, so the share cannot match exactly)
    ok   <- cuts[sapply(cuts, function(cc) mean(x >= cc, na.rm = TRUE) <= share)]
    if (length(ok) == 0) ok <- max(cuts)
    as.numeric(x >= min(ok))
  }
  p$gds15_high       <- high_like_main(p$gds15)
  p$gds15_nomem_high <- high_like_main(p$gds15_nomem)
  p$gds_nocog_high   <- high_like_main(p$gds_nocog)

  attr(p, "agree") <- agree
  p
}

## HABS-HD people and intervals (outcome: CDR of 0.5 or higher) --------

people <- build_people(start_cog = 0, age_min = min_age, relaxed = FALSE)
cat("GDS-15 scored from the items agrees with the dataset total for", round(100 * attr(people, "agree"), 1), "percent of people (check that this is high).\n")
stopifnot("GDS-15 scoring check failed: the items do not reproduce the dataset total, so the pooled analysis would be wrong" = attr(people, "agree") > 0.95)

cdr$CDR_GLOBAL[cdr$CDR_GLOBAL < 0] <- NA
cdr0 <- cdr$MED_ID[cdr$VISIT_ID == 1 & !is.na(cdr$CDR_GLOBAL) & cdr$CDR_GLOBAL == 0]       # CDR of 0 at visit 1
n_habs_people <- nrow(people)
people <- people[people$MED_ID %in% cdr0, ]
n_habs_cdr0 <- nrow(people)

people$cohort       <- "HABS-HD"
people$gds15_3      <- people$gds15 / 3                                      # GDS-15, per 3 points
people$gds15_high   <- as.numeric(people$gds15 >= gds15_cutoff)              # high = GDS-15 of 5 or more
people$MED_ID       <- paste0("H", people$MED_ID)                            # keep IDs unique across cohorts
people$ethnicity    <- factor(as.character(people$ethnicity), levels = c("White", "Black", "Hispanic", "Other"))

vc <- cdr[paste0("H", cdr$MED_ID) %in% people$MED_ID & !is.na(cdr$CDR_GLOBAL), c("MED_ID", "VISIT_ID", "VISIT_YEAR", "VISIT_MONTH", "CDR_GLOBAL")]
vc$MED_ID <- paste0("H", vc$MED_ID)
vc$time <- visit_date(vc$VISIT_YEAR, vc$VISIT_MONTH)
vc <- vc[order(vc$MED_ID, vc$VISIT_ID), ]
vc$bad <- as.numeric(vc$CDR_GLOBAL >= 0.5)
long_h <- make_long(vc)

# Part B: OASIS-3 --------

# Baseline is the earliest valid CDR; people need a CDR of 0 and age 55 or older. The MRI is the
# FreeSurfer scan closest in time to baseline (within 730 days) and the GDS is the one closest to
# baseline (within 365 days).

rd <- function(f) read.csv(file.path(oasis_dir, f), check.names = FALSE)
o_brain <- rd("OASIS3_Freesurfer_output.csv")
o_demo  <- rd("OASIS3_demographics.csv")
o_cdr   <- rd("OASIS3_UDSb4_cdr.csv")
o_gds   <- rd("OASIS3_UDSb6_gds.csv")

# CDR visits: one row per valid visit, and baseline = the earliest valid visit
o_cdr <- data.frame(id = as.character(o_cdr$OASISID), day = as.numeric(o_cdr$days_to_visit), age = as.numeric(o_cdr[["age at visit"]]),
                    CDRSUM = o_cdr$CDRSUM, CDRTOT = o_cdr$CDRTOT)
o_cdr <- o_cdr[!is.na(o_cdr$CDRSUM) & !is.na(o_cdr$CDRTOT), ]
o_cdr <- o_cdr[order(o_cdr$id, o_cdr$day), ]
first <- o_cdr[!duplicated(o_cdr$id), ]
n_o_all   <- nrow(first)
first     <- first[first$CDRTOT == 0, ];             n_o_cdr0 <- nrow(first)       # unimpaired at baseline
first     <- first[first$age >= min_age, ];          n_o_age  <- nrow(first)       # old enough

# Scan identifiers and the six brain measures (left and right averaged)
o_brain$id      <- sub(".*(OAS[0-9]+).*", "\\1", o_brain$MR_session)
o_brain$mri_day <- as.numeric(sub(".*_d([0-9]+).*", "\\1", o_brain$MR_session))
find_col <- function(pattern) {
  x <- grep(pattern, names(o_brain), ignore.case = TRUE, value = TRUE)
  if (length(x) != 1) stop("Expected one OASIS-3 column for ", pattern, " but found ", length(x))
  x
}
type <- if (any(grepl("^lh_.*_thickness$", names(o_brain)))) "thickness" else "volume"
cat("OASIS-3 cortical measure used:", type, "\n")
side_avg <- function(region) rowMeans(cbind(o_brain[[find_col(paste0("^lh_", region, "_", type, "$"))]], o_brain[[find_col(paste0("^rh_", region, "_", type, "$"))]]))

o_scans <- data.frame(id = o_brain$id, mri_day = o_brain$mri_day, icv = o_brain$IntraCranialVol,
                      hippo = rowMeans(cbind(o_brain[[find_col("^Left-Hippocampus_volume$")]], o_brain[[find_col("^Right-Hippocampus_volume$")]])),
                      entor = side_avg("entorhinal"), parahip = side_avg("parahippocampal"), mofc = side_avg("medialorbitofrontal"),
                      racc = side_avg("rostralanteriorcingulate"), insula = side_avg("insula"))
o_scans <- o_scans[complete.cases(o_scans) & o_scans$icv > 0, ]

# The scan closest to baseline, within 730 days
sc <- merge(first[, c("id", "day")], o_scans, by = "id")
sc$gap <- abs(sc$mri_day - sc$day)
sc <- sc[order(sc$id, sc$gap), ]
sc <- sc[!duplicated(sc$id) & sc$gap <= 730, ]
n_o_mri <- nrow(sc)

# GDS-15 closest to baseline, within 365 days (88 and other codes are not scores)
og <- data.frame(id = as.character(o_gds$OASISID), gday = as.numeric(o_gds$days_to_visit), gds15 = ifelse(o_gds$GDS %in% 0:15, o_gds$GDS, NA))
og <- og[!is.na(og$gds15), ]
og <- merge(first[, c("id", "day")], og, by = "id")
og$gap <- abs(og$gday - og$day)
og <- og[order(og$id, og$gap), ]
og <- og[!duplicated(og$id) & og$gap <= 365, c("id", "gds15")]

# Demographics and APOE
od <- data.frame(id = as.character(o_demo$OASISID), sex = as.numeric(o_demo$GENDER == 2),                         # 1 = female
                 educ_years = ifelse(o_demo$EDUC %in% c(88, 99), NA, as.numeric(o_demo$EDUC)),
                 apoe_raw = as.character(o_demo$APOE), race = o_demo$race)
od$apoe      <- ifelse(od$apoe_raw %in% c("22", "23", "32", "33"), 0, ifelse(od$apoe_raw %in% c("24", "42", "34", "43", "44"), 1, NA))
od$ethnicity <- ifelse(od$race == "White", "White", ifelse(od$race == "Black", "Black", "Other"))

po <- merge(first[, c("id", "day", "age")], sc[, c("id", "icv", "hippo", "entor", "parahip", "mofc", "racc", "insula")], by = "id")
n_before_gds <- nrow(po)
po <- merge(po, og, by = "id");  n_o_gds <- nrow(po)
po <- merge(po, od[, c("id", "sex", "educ_years", "apoe", "ethnicity")], by = "id")
po <- po[complete.cases(po[, c("sex", "educ_years", "apoe", "ethnicity")]), ];  n_o_cov <- nrow(po)

# Standardize within OASIS-3. Volumes are adjusted for head size; thickness is not.
adj <- function(x) if (type == "volume") resid(lm(x ~ po$icv)) else x
po$hippo_z   <- z_score(resid(lm(hippo ~ icv, data = po)))
po$entor_z   <- z_score(adj(po$entor))
po$parahip_z <- z_score(adj(po$parahip))
po$mofc_z    <- z_score(adj(po$mofc))
po$racc_z    <- z_score(adj(po$racc))
po$insula_z  <- z_score(adj(po$insula))
po$mtl_z <- z_score(rowMeans(po[, c("hippo_z", "entor_z", "parahip_z")]))
po$dep_z <- z_score(rowMeans(po[, c("mofc_z", "racc_z", "insula_z")]))

# Same coding as HABS-HD
po$MED_ID <- po$id;  po$cohort <- "OASIS-3"
po$age_years <- po$age
po$age       <- (po$age - 65) / 5
po$educ      <- po$educ_years - 14
po$scanner   <- "OASIS"
po$gds15_3    <- po$gds15 / 3
po$gds15_high <- as.numeric(po$gds15 >= gds15_cutoff)

# Follow-up CDR visits after baseline
vo <- merge(o_cdr[, c("id", "day", "CDRTOT")], po[, c("id", "day")], by = "id", suffixes = c("", "_base"))
vo <- vo[vo$day >= vo$day_base, ]
vo$MED_ID <- vo$id
vo$time <- vo$day / 365.25
vo$bad  <- as.numeric(vo$CDRTOT >= 0.5)
vo <- vo[order(vo$MED_ID, vo$day), ]
long_o <- make_long(vo[, c("MED_ID", "time", "bad")])

# Part C: Combine the two cohorts --------

pool_cols <- c("MED_ID", "cohort", "age", "sex", "educ", "ethnicity", "apoe", "scanner", "gds15_3", "gds15_high",
               "hippo_z", "entor_z", "parahip_z", "mofc_z", "racc_z", "insula_z", "mtl_z", "dep_z")
long_h <- merge(long_h, people[, pool_cols], by = "MED_ID")
long_o <- merge(long_o, po[, pool_cols], by = "MED_ID")
long_h$scanner <- as.character(long_h$scanner)

long_all <- rbind(long_h[, c(pool_cols, "interval3", "years", "event")], long_o[, c(pool_cols, "interval3", "years", "event")])
long_all$ethnicity <- factor(as.character(long_all$ethnicity), levels = c("White", "Black", "Hispanic", "Other"))
long_all$scanner   <- factor(ifelse(long_all$scanner == "Vida2", "Vida1", long_all$scanner), levels = c("Skyra", "Vida1", "OASIS"))   # Vida2 has almost no follow-up
need2 <- c("age", "sex", "educ", "ethnicity", "apoe", "scanner", "gds15_3")
long_all <- long_all[complete.cases(long_all[, need2]), ]

people_in <- function(coh) length(unique(long_all$MED_ID[long_all$cohort == coh]))
conv_in   <- function(coh) length(unique(long_all$MED_ID[long_all$cohort == coh & long_all$event == 1]))
kable(data.frame(cohort = c("HABS-HD", "OASIS-3", "Pooled"),
                 people = hide_small(c(people_in("HABS-HD"), people_in("OASIS-3"), length(unique(long_all$MED_ID)))),
                 conversions = hide_small(c(conv_in("HABS-HD"), conv_in("OASIS-3"), length(unique(long_all$MED_ID[long_all$event == 1])))),
                 intervals = hide_small(c(sum(long_all$cohort == "HABS-HD"), sum(long_all$cohort == "OASIS-3"), nrow(long_all)))),
      caption = "Sample for the pooled models (conversion = CDR of 0.5 or higher)")

kable(data.frame(step = c("Valid CDR at baseline (OASIS-3) or unimpaired at visit 1 with all HABS-HD measures (HABS-HD)", "CDR of 0 at baseline", paste0("Aged ", min_age, " or older"),
                          "Scan within 730 days of baseline (OASIS-3 only)", "GDS-15 within 365 days (OASIS-3 only)", "Complete covariates (OASIS-3 only)", "Follow-up CDR and complete covariates (in the models)"),
                 HABS_HD = hide_small(c(n_habs_people, n_habs_cdr0, NA, NA, NA, NA, people_in("HABS-HD"))),
                 OASIS_3 = hide_small(c(n_o_all, n_o_cdr0, n_o_age, n_o_mri, n_o_gds, n_o_cov, people_in("OASIS-3")))),
      caption = "How many people remain at each step, by cohort (HABS-HD applies age and the other rules inside its person table)")

## Characteristics by cohort --------

pp <- rbind(data.frame(cohort = "HABS-HD", id = people$MED_ID, age = people$AGE, female = people$sex, educ = people$ID_EDUCATION, apoe = people$apoe,
                       gds15 = people$gds15, eth = as.character(people$ethnicity)),
            data.frame(cohort = "OASIS-3", id = po$MED_ID, age = po$age_years, female = po$sex, educ = po$educ_years, apoe = po$apoe,
                       gds15 = po$gds15, eth = po$ethnicity))
pp <- pp[pp$id %in% long_all$MED_ID, ]
med_iqr <- function(x) sprintf("%.1f (%.1f-%.1f)", median(x, na.rm = TRUE), quantile(x, 0.25, na.rm = TRUE), quantile(x, 0.75, na.rm = TRUE))
n_pct   <- function(x) sprintf("%s (%.0f%%)", hide_small(sum(x, na.rm = TRUE)), 100 * mean(x, na.rm = TRUE))
two <- function(label, f, col) data.frame(variable = label, HABS_HD = f(pp[[col]][pp$cohort == "HABS-HD"]), OASIS_3 = f(pp[[col]][pp$cohort == "OASIS-3"]))
fu <- tapply(long_all$years, long_all$MED_ID, sum)
kable(rbind(
  data.frame(variable = "People, n", HABS_HD = hide_small(sum(pp$cohort == "HABS-HD")), OASIS_3 = hide_small(sum(pp$cohort == "OASIS-3"))),
  two("Age, years, median (IQR)", med_iqr, "age"),
  two("Female, n (%)", function(x) n_pct(x == 1), "female"),
  two("Education, years, median (IQR)", med_iqr, "educ"),
  two("APOE e4 carrier, n (%)", function(x) n_pct(x == 1), "apoe"),
  two("White, n (%)", function(x) n_pct(x == "White"), "eth"),
  two("GDS-15, median (IQR)", med_iqr, "gds15"),
  two("GDS-15 of 5 or more, n (%)", function(x) n_pct(x >= gds15_cutoff), "gds15"),
  data.frame(variable = "Follow-up, years, median (IQR)",
             HABS_HD = med_iqr(as.numeric(fu[pp$id[pp$cohort == "HABS-HD"]])), OASIS_3 = med_iqr(as.numeric(fu[pp$id[pp$cohort == "OASIS-3"]])))),
  caption = "Table 1. Characteristics at baseline, by cohort")

# Part D: Pooled models --------

# Values above 1 mean smaller or thinner regions go with more conversion. `p_adjusted` adjusts for the
# six regions in each table. `p_heterogeneity` tests whether the HABS-HD and OASIS-3 estimates differ.

regions <- c("Hippocampus (volume)" = "hippo_z", "Entorhinal (thickness)" = "entor_z", "Parahippocampal (thickness)" = "parahip_z",
             "Medial OFC (thickness)" = "mofc_z", "Rostral ACC (thickness)" = "racc_z", "Insula (thickness)" = "insula_z")
fit_all <- function(moderator, dat) do.call(rbind, lapply(names(regions), function(nm) fit_one(nm, regions[[nm]], moderator, dat)))

# Do two independent estimates differ? (compares the log of two ratios using their confidence intervals)
het_p <- function(a, lo_a, hi_a, b, lo_b, hi_b) {
  se <- function(lo, hi) (log(hi) - log(lo)) / (2 * 1.96)
  2 * pnorm(-abs((log(a) - log(b)) / sqrt(se(lo_a, hi_a)^2 + se(lo_b, hi_b)^2)))
}

pool_tables <- function(moderator, label) {
  r_all <- fit_all(moderator, long_all)
  r_h   <- fit_all(moderator, long_all[long_all$cohort == "HABS-HD", ])
  r_o   <- fit_all(moderator, long_all[long_all$cohort == "OASIS-3", ])
  inv   <- function(r, e, l, h) fmt_hr(1 / r[[e]], 1 / r[[h]], 1 / r[[l]])
  print(kable(data.frame(region = r_all$region, people = hide_small(r_all$people), events = hide_small(r_all$events),
                         pooled_HR = inv(r_all, "hr_main", "lo_main", "hi_main"), HABS_HD = inv(r_h, "hr_main", "lo_main", "hi_main"), OASIS_3 = inv(r_o, "hr_main", "lo_main", "hi_main"),
                         p_unadjusted = fmt_p(r_all$p_main), p_adjusted = fmt_p(p.adjust(r_all$p_main, method = adjust_method)),
                         p_heterogeneity = fmt_p(het_p(r_h$hr_main, r_h$lo_main, r_h$hi_main, r_o$hr_main, r_o$lo_main, r_o$hi_main))),
              caption = paste0("Aim 1 (", label, "): HR per 1 SD smaller brain measure")))
  print(kable(data.frame(region = r_all$region,
                         pooled_ratio = inv(r_all, "ratio", "lo_ratio", "hi_ratio"), HABS_HD = inv(r_h, "ratio", "lo_ratio", "hi_ratio"), OASIS_3 = inv(r_o, "ratio", "lo_ratio", "hi_ratio"),
                         p_unadjusted = fmt_p(r_all$p_int), p_adjusted = fmt_p(p.adjust(r_all$p_int, method = adjust_method)),
                         p_heterogeneity = fmt_p(het_p(r_h$ratio, r_h$lo_ratio, r_h$hi_ratio, r_o$ratio, r_o$lo_ratio, r_o$hi_ratio))),
              caption = paste0("Aim 2 (", label, "): ratio of HRs per 1 SD smaller brain measure (below 1 = weaker link when symptoms are higher)")))
  invisible(r_all)
}

## Main analysis: GDS-15 as a continuous score (per 3 points) --------

res_pool_cont <- pool_tables("gds15_3", "GDS-15 per 3 points")

## Secondary: GDS-15 of 5 or more --------

res_pool_bin <- pool_tables("gds15_high", "GDS-15 of 5 or more")

## Primary contrast: medial temporal versus depression-related composites --------

d <- long_all[!is.na(long_all$mtl_z) & !is.na(long_all$dep_z), ]
d$m <- d$gds15_3
d$scanner <- droplevels(d$scanner); d$ethnicity <- droplevels(d$ethnicity)
fit_h2 <- glm(as.formula(paste("event ~", covs, "+ mtl_z + dep_z + m + mtl_z:m + dep_z:m")), data = d, family = binomial(link = "cloglog"), control = glm.control(maxit = 50))
b <- coef(fit_h2); v <- vcov(fit_h2)
inter  <- grep(":", names(b), value = TRUE)
nm_mtl <- grep("mtl_z", inter, value = TRUE);  nm_dep <- grep("dep_z", inter, value = TRUE)
contrast <- b[nm_mtl] - b[nm_dep]
se_con   <- sqrt(v[nm_mtl, nm_mtl] + v[nm_dep, nm_dep] - 2 * v[nm_mtl, nm_dep])
kable(data.frame(
  quantity = c("MTL composite: ratio of HRs per 3 more GDS-15 points", "Depression-related composite: ratio of HRs per 3 more GDS-15 points", "Contrast: depression-related ratio divided by MTL ratio"),
  estimate = c(fmt_hr(exp(-b[nm_mtl]), exp(-b[nm_mtl] - 1.96 * sqrt(v[nm_mtl, nm_mtl])), exp(-b[nm_mtl] + 1.96 * sqrt(v[nm_mtl, nm_mtl]))),
               fmt_hr(exp(-b[nm_dep]), exp(-b[nm_dep] - 1.96 * sqrt(v[nm_dep, nm_dep])), exp(-b[nm_dep] + 1.96 * sqrt(v[nm_dep, nm_dep]))),
               fmt_hr(exp(contrast), exp(contrast - 1.96 * se_con), exp(contrast + 1.96 * se_con))),
  p = c("", "", fmt_p(2 * pnorm(-abs(contrast / se_con))))),
  caption = paste0("Primary contrast in the pooled data (", hide_small(length(unique(d$MED_ID))), " people); a single test, so no adjustment"))

## Does the brain-measure result depend on the cohort? (all tests in one table) --------

rows <- function(analysis, res, what) {
  if (what == "main") { e <- res$hr_main; l <- res$lo_main; h <- res$hi_main; p <- res$p_main } else { e <- res$ratio; l <- res$lo_ratio; h <- res$hi_ratio; p <- res$p_int }
  data.frame(analysis = analysis, region = res$region, estimate = fmt_hr(1 / e, 1 / h, 1 / l), p = p)
}
all_pool <- rbind(rows("1. Pooled Aim 1: HR per 1 SD smaller (GDS-15 per 3 points)", res_pool_cont, "main"),
                  rows("2. Pooled Aim 2: ratio of HRs per 3 GDS-15 points", res_pool_cont, "int"),
                  rows("3. Pooled Aim 2: ratio of HRs, GDS-15 of 5 or more", res_pool_bin, "int"),
                  data.frame(analysis = "4. Pooled primary contrast: depression-related vs MTL composite", region = "Composites",
                             estimate = fmt_hr(exp(contrast), exp(contrast - 1.96 * se_con), exp(contrast + 1.96 * se_con)), p = 2 * pnorm(-abs(contrast / se_con))))
all_pool$p_adj <- ave(all_pool$p, all_pool$analysis, FUN = function(x) p.adjust(x, method = adjust_method))
kable(data.frame(analysis = all_pool$analysis, region = all_pool$region, estimate_95CI = all_pool$estimate,
                 p_unadjusted = fmt_p(all_pool$p), p_adjusted = fmt_p(all_pool$p_adj)),
      caption = "All pooled tests: estimate with 95% CI, unadjusted p, and p adjusted within each analysis")

# What to remember when reading these results --------

# * The outcome is the CDR in both cohorts, so HABS-HD numbers here differ from the consensus-
#   diagnosis results in the HABS-HD script.
# * GDS-15 is scored from the HABS-HD items; the script checks that the scoring agrees with the
#   dataset total. OASIS-3 has few people with a GDS-15 of 5 or more, so the continuous score carries
#   most of the information.
# * Brain measures are standardized within each cohort, so "1 SD" means a cohort-specific standard
#   deviation. HABS-HD cortical measures are thickness. OASIS-3 uses thickness when the file has it
#   and head-size-adjusted volume otherwise (the script prints which).
# * The scanner group "OASIS" also captures every other difference between the cohorts (population,
#   protocol, follow-up schedule), so no separate cohort term is added.
# * Confidence intervals are Wald intervals. Death and drop-out are not modeled; people are censored
#   at the last visit.
# * Everything here is exploratory until the analysis plan is final.
