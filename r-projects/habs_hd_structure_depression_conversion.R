# ===============================================================================================
# HABS-HD full analysis: brain structure, depressive symptoms, and conversion
#
# No data are included. Put data folders in config.R (copy config_example.R): HABS_HD_DIR.
# In RStudio: Session > Set Working Directory > To Source File Location, then run top to bottom
# (Ctrl+Shift+Enter = Source with Echo, which also prints the tables).
# ===============================================================================================

# This file prints counts, percentiles, and model results only. It never prints a participant's row or
# ID.
# Do not add `head(df)` or `print(df)`. Any count of 1 to 10 people is shown as "<11".
# If a step fails, the error message is printed in the HTML and the file keeps going.

# Primary analysis: people unimpaired at visit 1 and aged 55 or older (Parts A to F). Parts G to I are
# supplementary.

# Parts: 
# (A) simple check of the data, 
# (B) build the analysis data, 
# (C) main models for Aims 1 to 3,
# (D) additive interaction, 
# (E) secondary outcomes, 
# (F) rate of brain loss,
# (G) brain measures that update with each new scan, (H) people who start with MCI, (I) a larger sample, 
# (J) whether the depression-related regions add beyond the MTL (age 50+, partial data allowed).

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

# Part A: Simple check of the data --------

dx    <- read_clean("dx")                              # diagnoses at each visit
gds   <- read_clean("gds")                             # depression scale
demo  <- read_clean("interviewdemographics")           # age, sex, ethnicity
apoe  <- read_clean("genomics")                        # APOE
educ  <- read_clean("residence")                       # education
cdr   <- read_clean("consensuscdr")                    # Clinical Dementia Rating
zs    <- read_clean("zscores")                         # cognitive test z-scores
hippo <- read_scan("Hippocampal_Volume_HippoDeep", 1)  # first MRI: hippocampus
thick <- read_scan("CorticalThickness_Data", 1)        # first MRI: cortical thickness
n_all <- length(unique(dx$MED_ID))      # everyone with a diagnosis record (used in the flow chart)
kable(data.frame(file = list.files(folder)), caption = "Files in the folder (names only)")

## How many people and visits? --------

cat("People with a diagnosis record:", hide_small(length(unique(dx$MED_ID))), "\n")
visit_counts <- as.data.frame(table(dx$VISIT_ID))
names(visit_counts) <- c("visit number", "records")
visit_counts$records <- hide_small(visit_counts$records)
kable(visit_counts, caption = "Records at each visit number")

## Who is unimpaired at visit 1, and what happens next? --------

# CDX_COG codes: 0 = unimpaired, 1 = MCI, 2 = dementia. Anything else (9, -9999) is not usable.
dx$cog <- dx$CDX_COG
dx$cog[!dx$cog %in% c(0, 1, 2)] <- NA
dx <- dx[!is.na(dx$cog), ]

first <- dx[dx$VISIT_ID == 1 & dx$cog == 0, c("MED_ID", "VISIT_ID")]
first <- merge(first, demo[, c("MED_ID", "VISIT_ID", "AGE")], by = c("MED_ID", "VISIT_ID"))
first <- first[!is.na(first$AGE) & first$AGE >= min_age, ]
later <- dx[dx$MED_ID %in% first$MED_ID & dx$VISIT_ID > 1, ]

kable(data.frame(
  step   = c("Unimpaired at visit 1 and old enough", "... with at least one later diagnosed visit", "... who later had MCI or dementia"),
  people = hide_small(c(length(unique(first$MED_ID)), length(unique(later$MED_ID)), length(unique(later$MED_ID[later$cog >= 1]))))),
  caption = "Potential analysis sample")

by_visit <- data.frame(visit = 2:5)
by_visit$people_seen     <- hide_small(sapply(by_visit$visit, function(k) length(unique(later$MED_ID[later$VISIT_ID == k]))))
by_visit$mci_or_dementia <- hide_small(sapply(by_visit$visit, function(k) length(unique(later$MED_ID[later$VISIT_ID == k & later$cog >= 1]))))
kable(by_visit, caption = "Of those unimpaired at visit 1: people seen at each later visit, and how many had MCI or dementia")

## Depressive symptoms at visit 1 --------

g <- merge(first, gds, by = c("MED_ID", "VISIT_ID"))
total <- g$GDS_TOTAL
total[total < 0] <- NA        # -8888 and -9999 are codes for refused or missing
kable(data.frame(percentile = c("5th", "25th", "50th (median)", "75th", "95th"),
                 GDS_30 = as.numeric(quantile(total, c(0.05, 0.25, 0.5, 0.75, 0.95), na.rm = TRUE))),
      caption = "Baseline GDS (30-item) in the potential analysis sample")
groups <- cut(total, c(-1, 9, 19, 30), labels = c("0-9 normal", "10-19 mild", "20-30 severe"))
gtab <- as.data.frame(table(groups)); gtab$Freq <- hide_small(gtab$Freq)
kable(gtab, caption = "People by depression category")

## Brain measures from the first MRI --------

in_sample <- unique(later$MED_ID)
kable(data.frame(
  measure = c("Hippocampal volume", "Cortical thickness"),
  people_with_first_MRI = hide_small(c(nrow(hippo), nrow(thick))),
  of_those_in_our_sample = hide_small(c(sum(hippo$MED_ID %in% in_sample), sum(thick$MED_ID %in% in_sample)))),
  caption = "People with a first MRI measure")

wanted <- c("L_HIPPOCAMPUS", "R_HIPPOCAMPUS", "ICV_HD",
            "L_ENTORHINAL_THICKAVG", "R_ENTORHINAL_THICKAVG", "L_PARAHIPPOCAMPAL_THICKAVG", "R_PARAHIPPOCAMPAL_THICKAVG",
            "L_MEDIALORBITOFRONTAL_THICKAVG", "R_MEDIALORBITOFRONTAL_THICKAVG",
            "L_ROSTRALANTERIORCINGULATE_THICKAVG", "R_ROSTRALANTERIORCINGULATE_THICKAVG", "L_INSULA_THICKAVG", "R_INSULA_THICKAVG")
both <- merge(hippo, thick, by = "MED_ID", all = TRUE)
both <- both[both$MED_ID %in% in_sample, ]
n_ok <- sapply(wanted, function(col) {
  if (!col %in% names(both)) return(NA)
  x <- suppressWarnings(as.numeric(both[[col]]))
  sum(!is.na(x) & x > 0)
})
kable(data.frame(column = wanted, found = !is.na(n_ok), people_with_a_value = hide_small(n_ok)), caption = "Planned brain measures in our sample", row.names = FALSE)

sc <- as.data.frame(table(hippo$SCANNER_MRI)); names(sc) <- c("scanner", "first_MRIs"); sc$first_MRIs <- hide_small(sc$first_MRIs)
kable(sc, caption = "Scanner for the first MRI (everyone with hippocampal volume)")

## Depression group, follow-up, and conversions --------

g$total     <- ifelse(g$GDS_TOTAL < 0, NA, g$GDS_TOTAL)
g$group     <- cut(g$total, c(-1, 9, 19, 30), labels = c("0-9 normal", "10-19 mild", "20-30 severe"))
g$followed  <- g$MED_ID %in% later$MED_ID
g$converted <- g$MED_ID %in% later$MED_ID[later$cog >= 1]
grp <- c(levels(g$group), "10 or higher (mild + severe)")
followed  <- unname(sapply(grp, function(k) if (k == grp[4]) sum(g$total >= 10 & g$followed, na.rm = TRUE) else sum(g$group == k & g$followed, na.rm = TRUE)))
converted <- unname(sapply(grp, function(k) if (k == grp[4]) sum(g$total >= 10 & g$converted, na.rm = TRUE) else sum(g$group == k & g$converted, na.rm = TRUE)))
percent   <- ifelse(converted < 11, "", round(100 * converted / followed, 1))
kable(data.frame(group = grp, people_with_follow_up = hide_small(followed), converted = hide_small(converted), percent_converted = percent),
      caption = "Follow-up and conversions by baseline depression group")

## Who is in the sample, and how far apart are visit 1 and the first MRI? --------

s <- first[first$MED_ID %in% in_sample, ]
s <- merge(s, demo[, c("MED_ID", "VISIT_ID", "ID_GENDER", "ETHNICITY")], by = c("MED_ID", "VISIT_ID"))
s <- merge(s, apoe[, c("MED_ID", "APOE4_POSITIVITY")], by = "MED_ID", all.x = TRUE)
s <- merge(s, educ[, c("MED_ID", "VISIT_ID", "ID_EDUCATION")], by = c("MED_ID", "VISIT_ID"), all.x = TRUE)
cat("People in the sample:", hide_small(nrow(s)), "\n")
kable(rbind(pct_tab(s$AGE, "age at visit 1 (years)"), pct_tab(s$ID_EDUCATION, "education (years)")), caption = "Age and education")
kable(count_tab(c("0" = "Male", "1" = "Female")[as.character(s$ID_GENDER)], "sex"), caption = "Sex")
kable(count_tab(s$ETHNICITY, "ethnicity"), caption = "Ethnicity")
kable(count_tab(c("0" = "No e4 allele", "1" = "At least one e4 allele")[as.character(s$APOE4_POSITIVITY)], "APOE"), caption = "APOE e4 (missing is not shown)")

v1 <- dx[dx$VISIT_ID == 1 & dx$MED_ID %in% in_sample, ]
v1$visit_date <- visit_date(v1$VISIT_YEAR, v1$VISIT_MONTH)
later$visit_date <- visit_date(later$VISIT_YEAR, later$VISIT_MONTH)
first_later <- aggregate(visit_date ~ MED_ID, data = later, FUN = min)
names(first_later)[2] <- "first_later_date"
mri <- hippo[, c("MED_ID", "MRI_YEAR", "MRI_MONTH")]
mri$mri_date <- visit_date(mri$MRI_YEAR, mri$MRI_MONTH)
d <- merge(v1[, c("MED_ID", "visit_date")], mri[, c("MED_ID", "mri_date")], by = "MED_ID")
d <- merge(d, first_later, by = "MED_ID")
gap <- 12 * (d$mri_date - d$visit_date)
kable(pct_tab(gap, "months from visit 1 to first MRI"), caption = "Timing of the first MRI relative to visit 1")
kable(data.frame(question = c("First MRI within 6 months of visit 1", "... within 12 months", "First MRI more than 12 months AFTER visit 1",
                              "First MRI more than 12 months BEFORE visit 1", "First MRI after the first later diagnosed visit"),
                 people = hide_small(c(sum(abs(gap) <= 6, na.rm = TRUE), sum(abs(gap) <= 12, na.rm = TRUE), sum(gap > 12, na.rm = TRUE),
                                       sum(gap < -12, na.rm = TRUE), sum(d$mri_date > d$first_later_date, na.rm = TRUE)))),
      caption = "How well the first MRI lines up with visit 1")

## How new is the cohort, and is death recorded? --------

# Counts only. This shows, for each year of visit 1, how many eligible people have a later visit, and
# counts any reasons for a missed interview that mention death (no text is printed).

first <- dx[dx$VISIT_ID == 1 & dx$cog == 0, c("MED_ID", "VISIT_YEAR")]
first <- merge(first, demo[demo$VISIT_ID == 1, c("MED_ID", "AGE")], by = "MED_ID")
first <- first[which(first$AGE >= min_age), ]                                   # unimpaired at visit 1 and old enough
first$has_later <- first$MED_ID %in% dx$MED_ID[dx$VISIT_ID > 1]                 # has at least one later diagnosed visit
years <- sort(unique(first$VISIT_YEAR))
kable(data.frame(visit_1_year = years,
                 people = hide_small(sapply(years, function(y) sum(first$VISIT_YEAR == y))),
                 with_later_visit = hide_small(sapply(years, function(y) sum(first$VISIT_YEAR == y & first$has_later))),
                 percent_with_later_visit = round(100 * sapply(years, function(y) mean(first$has_later[first$VISIT_YEAR == y])))),
      caption = "People unimpaired at visit 1 and aged 55 or older, by year of visit 1")

st  <- safe(read_clean("interviewstudy"))
if (is.null(st)) cat("The interview study file is not in the folder, so reasons for missed interviews could not be checked.\n")
if (!is.null(st)) {
  why <- tolower(as.character(st$INTERVIEW_NOT_COMPLETE_WHY))
  cat("Visits with a reason recorded for a missed interview:", hide_small(sum(!is.na(why) & why != "")), "\n")
  cat("Of those, reasons that mention death:", hide_small(sum(grepl("death|deceased|died|passed away|expired", why))), "\n")
}

# Part B: Build the analysis data --------

## One function builds the person table for any sample --------

# `build_people()` takes the starting diagnosis (0 = unimpaired, 1 = MCI), the youngest age, and
# `relaxed`. When `relaxed = TRUE`, people are kept even if APOE or education is missing (APOE gets a
# "missing" group; missing education is set to the typical value), and a brain measure is averaged
# from whichever side (left or right) is available.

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

  p
}

## The main sample (unimpaired at visit 1, age 55+, complete data) --------

people <- build_people(start_cog = 0, age_min = min_age, relaxed = FALSE)

# Part C: Main models --------

## Intervals between visits --------

visits <- dx[dx$MED_ID %in% people$MED_ID, c("MED_ID", "VISIT_ID", "VISIT_YEAR", "VISIT_MONTH", "cog")]
visits$time <- visit_date(visits$VISIT_YEAR, visits$VISIT_MONTH)
visits <- visits[order(visits$MED_ID, visits$VISIT_ID), ]
visits$bad <- as.numeric(visits$cog >= 1)                 # 1 = MCI or dementia at that visit
long <- make_long(visits)

keep <- c("MED_ID", "age", "sex", "educ", "ethnicity", "apoe", "scanner", "scanner_orig", "GDS_TOTAL", "gds_high", "gds5",
          "hippo_z", "entor_z", "parahip_z", "mofc_z", "racc_z", "insula_z", "mtl_z", "dep_z")
missing_cols <- setdiff(keep, names(people))
if (length(missing_cols) > 0) stop("These columns are missing from the person table: ", paste(missing_cols, collapse = ", "))
long <- merge(long, people[, keep], by = "MED_ID")

need <- c("age", "sex", "educ", "ethnicity", "apoe", "scanner", "gds_high")
long <- long[complete.cases(long[, need]), ]          # people missing a covariate are left out
long <- collapse_scanner(long)

kable(data.frame(
  measure = c("Unimpaired at visit 1, age 55+, with all merged data", "... in the models (follow-up and complete covariates)", "... who converted to MCI or dementia"),
  n = hide_small(c(nrow(people), length(unique(long$MED_ID)), length(unique(long$MED_ID[long$event == 1]))))),
  caption = "Sample for the models")

by_int <- data.frame(interval = 1:3)
by_int$intervals_at_risk <- hide_small(sapply(by_int$interval, function(k) sum(long$interval3 == k)))
by_int$conversions       <- hide_small(sapply(by_int$interval, function(k) sum(long$interval3 == k & long$event == 1)))
kable(by_int, caption = "Intervals at risk and conversions (interval 3 = third and later)")

regions <- c("Hippocampus (volume)" = "hippo_z", "Entorhinal (thickness)" = "entor_z", "Parahippocampal (thickness)" = "parahip_z",
             "Medial OFC (thickness)" = "mofc_z", "Rostral ACC (thickness)" = "racc_z", "Insula (thickness)" = "insula_z")

## Participant flow (CONSORT-style) --------

# Each step keeps only people who passed all earlier steps. The last box is the sample used in the
# main models.

ids1 <- unique(dx$MED_ID[dx$VISIT_ID == 1])                                          # usable diagnosis at visit 1
ids2 <- unique(dx$MED_ID[dx$VISIT_ID == 1 & dx$cog == 0])                            # unimpaired at visit 1
age1 <- demo[demo$VISIT_ID == 1, c("MED_ID", "AGE")]
ids3 <- intersect(ids2, age1$MED_ID[which(age1$AGE >= min_age)])                     # old enough
ids4 <- intersect(ids3, dx$MED_ID[dx$VISIT_ID > 1])                                  # at least one later diagnosed visit
ids5 <- intersect(ids4, intersect(hippo$MED_ID, thick$MED_ID))                       # first MRI measures
ids6 <- intersect(ids5, gds$MED_ID[which(gds$VISIT_ID == 1 & gds$GDS_TOTAL >= 0)])   # GDS at visit 1
ids7 <- intersect(ids6, apoe$MED_ID[which(apoe$APOE4_POSITIVITY >= 0)])              # APOE genotype
ids8 <- unique(long$MED_ID)                                                          # complete covariates: in the models
n_events <- length(unique(long$MED_ID[long$event == 1]))

counts <- c(n_all, length(ids1), length(ids2), length(ids3), length(ids4), length(ids5), length(ids6), length(ids7), length(ids8))
nice   <- function(x) hide_small(x)
main_text <- c(paste0("People with a diagnosis record\nn = ", nice(counts[1])),
               paste0("Usable diagnosis at visit 1\nn = ", nice(counts[2])),
               paste0("Unimpaired at visit 1\nn = ", nice(counts[3])),
               paste0("Aged ", min_age, " or older\nn = ", nice(counts[4])),
               paste0("At least one later diagnosed visit\nn = ", nice(counts[5])),
               paste0("First MRI measures available\nn = ", nice(counts[6])),
               paste0("GDS at visit 1\nn = ", nice(counts[7])),
               paste0("APOE genotype available\nn = ", nice(counts[8])),
               paste0("INCLUDED IN THE MAIN MODELS\nn = ", nice(counts[9]), "; conversions = ", nice(n_events)))
excl_text <- c(paste0("No usable diagnosis at visit 1\nn = ", nice(counts[1] - counts[2])),
               paste0("MCI or dementia at visit 1\nn = ", nice(counts[2] - counts[3])),
               paste0("Younger than ", min_age, " or age missing\nn = ", nice(counts[3] - counts[4])),
               paste0("No later diagnosed visit\nn = ", nice(counts[4] - counts[5])),
               paste0("No first MRI measures\nn = ", nice(counts[5] - counts[6])),
               paste0("No GDS at visit 1\nn = ", nice(counts[6] - counts[7])),
               paste0("No APOE genotype\nn = ", nice(counts[7] - counts[8])),
               paste0("Missing education, ethnicity,\nor another covariate\nn = ", nice(counts[8] - counts[9])))
draw_flow(main_text, excl_text)

kable(data.frame(step = c("People with a diagnosis record", "Usable diagnosis at visit 1", "Unimpaired at visit 1", paste0("Aged ", min_age, " or older"),
                          "At least one later diagnosed visit", "First MRI measures available", "GDS at visit 1", "APOE genotype available", "Included in the main models"),
                 remaining = hide_small(counts), excluded_at_this_step = c("", hide_small(-diff(counts)))),
      caption = "Participant flow (the same numbers as the flow chart)")

## Characteristics of the main sample --------

t1 <- people[people$MED_ID %in% long$MED_ID, ]           # one row per person in the main models
g  <- t1$gds_high                                         # 1 = high symptoms
med_iqr <- function(x) sprintf("%.1f (%.1f-%.1f)", median(x, na.rm = TRUE), quantile(x, 0.25, na.rm = TRUE), quantile(x, 0.75, na.rm = TRUE))
n_pct   <- function(x) sprintf("%s (%.0f%%)", hide_small(sum(x, na.rm = TRUE)), 100 * mean(x, na.rm = TRUE))
row_num <- function(label, x) data.frame(variable = label, all_people = med_iqr(x), low_symptoms = med_iqr(x[which(g == 0)]), high_symptoms = med_iqr(x[which(g == 1)]))
row_cat <- function(label, x) data.frame(variable = label, all_people = n_pct(x), low_symptoms = n_pct(x[which(g == 0)]), high_symptoms = n_pct(x[which(g == 1)]))

fu_years   <- tapply(long$years, long$MED_ID, sum)[as.character(t1$MED_ID)]       # years of follow-up per person
converted  <- tapply(long$event, long$MED_ID, max)[as.character(t1$MED_ID)]
table1 <- rbind(
  data.frame(variable = "People, n", all_people = hide_small(nrow(t1)), low_symptoms = hide_small(sum(g == 0, na.rm = TRUE)), high_symptoms = hide_small(sum(g == 1, na.rm = TRUE))),
  row_num("Age at visit 1, years, median (IQR)", t1$AGE),
  row_cat("Female, n (%)", t1$sex == 1),
  row_num("Education, years, median (IQR)", t1$ID_EDUCATION),
  row_cat("White, n (%)", t1$ethnicity == "White"),
  row_cat("Black, n (%)", t1$ethnicity == "Black"),
  row_cat("Hispanic, n (%)", t1$ethnicity == "Hispanic"),
  row_cat("APOE e4 carrier, n (%)", t1$apoe == 1),
  row_num("GDS-30 score, median (IQR)", t1$GDS_TOTAL),
  row_cat("Scanner Skyra, n (%)", t1$scanner_orig == "Skyra"),
  row_cat("Scanner Vida (any protocol), n (%)", t1$scanner_orig != "Skyra"),
  row_num("Hippocampal volume, mm3, median (IQR)", t1$hippo),
  row_num("Entorhinal thickness, mm, median (IQR)", t1$entor),
  row_num("Parahippocampal thickness, mm, median (IQR)", t1$parahip),
  row_num("Medial OFC thickness, mm, median (IQR)", t1$mofc),
  row_num("Rostral ACC thickness, mm, median (IQR)", t1$racc),
  row_num("Insula thickness, mm, median (IQR)", t1$insula),
  row_num("Follow-up, years, median (IQR)", as.numeric(fu_years)),
  row_cat("Converted to MCI or dementia, n (%)", converted == 1))
kable(table1, caption = "Table 1. Characteristics at visit 1, by baseline depressive symptoms (high = GDS-30 at or above the cutoff)")

## Every variable used --------

kable(data.frame(
  role = c("Outcome", "Time", "Brain measure", "Brain measure", "Brain measure", "Brain measure", "Brain measure", "Brain measure", "Head size",
           "Modifier", "Modifier", "Covariate", "Covariate", "Covariate", "Covariate", "Covariate", "Covariate", "Covariate"),
  variable = c("Conversion to MCI or dementia", "Years between diagnosed visits", "Hippocampal volume", "Entorhinal thickness", "Parahippocampal thickness",
               "Medial orbitofrontal thickness", "Rostral anterior cingulate thickness", "Insula thickness", "Intracranial volume",
               "High depressive symptoms", "GDS-30 score (per 5 points)",
               "Age", "Sex", "Education", "Ethnicity", "APOE e4", "Scanner and protocol", "Interval number"),
  source = c("dx: CDX_COG (0 = unimpaired, 1 = MCI, 2 = dementia)", "dx: VISIT_YEAR and VISIT_MONTH", "Hippocampal volume file (HippoDeep): L_ and R_HIPPOCAMPUS",
             "Cortical thickness file: L_ and R_ENTORHINAL_THICKAVG", "L_ and R_PARAHIPPOCAMPAL_THICKAVG", "L_ and R_MEDIALORBITOFRONTAL_THICKAVG",
             "L_ and R_ROSTRALANTERIORCINGULATE_THICKAVG", "L_ and R_INSULA_THICKAVG", "Hippocampal volume file: ICV_HD",
             "gds: GDS_TOTAL", "gds: GDS_TOTAL", "interviewdemographics: AGE", "interviewdemographics: ID_GENDER",
             "residence: ID_EDUCATION", "interviewdemographics: ETHNICITY", "genomics: APOE4_POSITIVITY", "Imaging files: SCANNER_MRI", "Built from the visit sequence"),
  coding = c("Event = MCI or dementia at the end of an interval; people leave after their first event", "Offset (log of years) in the model",
             "Mean of left and right, adjusted for head size, standardized; HR per 1 SD smaller", "Mean of left and right, standardized", "Mean of left and right, standardized",
             "Mean of left and right, standardized", "Mean of left and right, standardized", "Mean of left and right, standardized", "Used to adjust hippocampal volume only",
             "1 = GDS-30 at or above the cutoff (default 10)", "Continuous version",
             "Per 5 years, centered at 65", "0 = male, 1 = female", "Years, centered at 14", "White (reference), Black, Hispanic", "1 = at least one e4 allele",
             "Skyra, Vida1 (Vida1a included), Vida2 combined with Vida1 when very small", "1, 2, or 3 and later (separate baseline hazard)")),
  caption = "Variables in the models: where each comes from and how it is coded")

## Aim 1: does each brain measure predict conversion? --------

# Values above 1 mean smaller or thinner regions go with more conversion. Adjusted for age, sex,
# education, ethnicity, APOE e4, scanner, and high GDS.

res_bin <- do.call(rbind, lapply(names(regions), function(nm) fit_one(nm, regions[[nm]], "gds_high", long)))
show_main(res_bin, invert = TRUE, caption = "Aim 1: HR for conversion per 1 SD smaller brain measure (p_adjusted uses the method in the settings)")

# Unadjusted for covariates (crude) versus adjusted:

crude_one <- function(label, region) {
  d <- long[!is.na(long[[region]]), ]
  d$z <- d[[region]]
  m <- glm(event ~ factor(interval3) + offset(log(years)) + z, data = d, family = binomial(link = "cloglog"), control = glm.control(maxit = 50))
  b <- summary(m)$coefficients["z", ]
  data.frame(region = label, hr = exp(b[1]), lo = exp(b[1] - 1.96 * b[2]), hi = exp(b[1] + 1.96 * b[2]), p = b[4], row.names = NULL)
}
res_crude <- do.call(rbind, lapply(names(regions), function(nm) crude_one(nm, regions[[nm]])))
kable(data.frame(region = res_crude$region,
                 crude_HR = fmt_hr(1 / res_crude$hr, 1 / res_crude$hi, 1 / res_crude$lo),
                 crude_p = fmt_p(res_crude$p), crude_p_adjusted = fmt_p(p.adjust(res_crude$p, method = adjust_method)),
                 adjusted_HR = fmt_hr(1 / res_bin$hr_main, 1 / res_bin$hi_main, 1 / res_bin$lo_main),
                 adjusted_p = fmt_p(res_bin$p_main), adjusted_p_adjusted = fmt_p(p.adjust(res_bin$p_main, method = adjust_method))),
      caption = "Aim 1, crude (interval number only) versus adjusted for age, sex, education, ethnicity, APOE e4, scanner, and high GDS; p_adjusted = multiple-comparison adjustment")
kable(data.frame(region = res_bin$region, people_in_model = hide_small(res_bin$people), events = hide_small(res_bin$events)),
      caption = "People and conversions in each region's models (a person needs both sides of a region)")

## Aim 2: does high depressive symptoms change the link? --------

show_int(res_bin, invert = TRUE, caption = "Aim 2: HR per 1 SD smaller brain measure by symptom group; ratio below 1 = weaker link when symptoms are high")

res_con <- do.call(rbind, lapply(names(regions), function(nm) fit_one(nm, regions[[nm]], "gds5", long)))
res_con$p_adj <- p.adjust(res_con$p_int, method = adjust_method)
kable(data.frame(region = res_con$region, ratio_per_5_GDS_points = fmt_hr(1 / res_con$ratio, 1 / res_con$hi_ratio, 1 / res_con$lo_ratio),
                 p_interaction = fmt_p(res_con$p_int), p_adjusted = fmt_p(res_con$p_adj)),
      caption = "Aim 2, continuous GDS: the HR per 1 SD smaller brain measure is multiplied by this ratio for every 5 more GDS points")

## Primary test for Aim 2: medial temporal versus depression-related regions --------

# One model holds both composites, each with its own interaction with high symptoms. The question is
# whether symptoms change the link more for the depression-related composite than for the medial
# temporal composite.

d <- long[!is.na(long$mtl_z) & !is.na(long$dep_z) & !is.na(long$gds_high), ]
d$scanner <- droplevels(d$scanner); d$ethnicity <- droplevels(d$ethnicity)
fit_h2 <- glm(as.formula(paste("event ~", covs, "+ mtl_z + dep_z + gds_high + mtl_z:gds_high + dep_z:gds_high")), data = d, family = binomial(link = "cloglog"), control = glm.control(maxit = 50))
b <- coef(fit_h2); v <- vcov(fit_h2)
inter  <- grep(":", names(b), value = TRUE)          # the two interaction terms
nm_mtl <- grep("mtl_z", inter, value = TRUE)
nm_dep <- grep("dep_z", inter, value = TRUE)
stopifnot(length(nm_mtl) == 1, length(nm_dep) == 1)
se_mtl <- sqrt(v[nm_mtl, nm_mtl]); se_dep <- sqrt(v[nm_dep, nm_dep])
contrast <- b[nm_mtl] - b[nm_dep]          # on the "per SD smaller" scale this is (depression-related) minus (MTL)
se_con   <- sqrt(v[nm_mtl, nm_mtl] + v[nm_dep, nm_dep] - 2 * v[nm_mtl, nm_dep])
p_con    <- 2 * pnorm(-abs(contrast / se_con))
kable(data.frame(
  quantity = c("MTL composite: ratio of HRs, high vs low symptoms", "Depression-related composite: ratio of HRs, high vs low symptoms",
               "Contrast: depression-related ratio divided by MTL ratio"),
  estimate = c(fmt_hr(exp(-b[nm_mtl]), exp(-b[nm_mtl] - 1.96 * se_mtl), exp(-b[nm_mtl] + 1.96 * se_mtl)),
               fmt_hr(exp(-b[nm_dep]), exp(-b[nm_dep] - 1.96 * se_dep), exp(-b[nm_dep] + 1.96 * se_dep)),
               fmt_hr(exp(contrast), exp(contrast - 1.96 * se_con), exp(contrast + 1.96 * se_con))),
  p = c("", "", fmt_p(p_con))), caption = paste0("Primary contrast for Aim 2 (", hide_small(length(unique(d$MED_ID))), " people); a single test, so no adjustment"))

## Aim 3 (exploratory): do depressive symptoms add information beyond the brain measure? --------

# Three checks per region: a likelihood-ratio test for adding high GDS, the change in area under the
# curve (5-fold cross-validated, with people kept together in a fold), and the change in McFadden
# pseudo R-squared.

h3_one <- function(label, region) {
  d <- long[!is.na(long[[region]]) & !is.na(long$gds_high), ]
  d$z <- d[[region]]
  d$scanner <- droplevels(d$scanner); d$ethnicity <- droplevels(d$ethnicity)
  d$fold <- (match(d$MED_ID, unique(d$MED_ID)) %% 5) + 1
  f0 <- as.formula(paste("event ~", covs, "+ z"))
  f1 <- as.formula(paste("event ~", covs, "+ z + gds_high"))
  ctl <- glm.control(maxit = 50)
  p0 <- rep(NA, nrow(d)); p1 <- rep(NA, nrow(d))
  for (k in 1:5) {
    tr <- d$fold != k
    m0k <- glm(f0, data = d[tr, ], family = binomial(link = "cloglog"), control = ctl)
    m1k <- glm(f1, data = d[tr, ], family = binomial(link = "cloglog"), control = ctl)
    p0[!tr] <- predict(m0k, newdata = d[!tr, ], type = "response")
    p1[!tr] <- predict(m1k, newdata = d[!tr, ], type = "response")
  }
  m0 <- glm(f0, data = d, family = binomial(link = "cloglog"), control = ctl)
  m1 <- glm(f1, data = d, family = binomial(link = "cloglog"), control = ctl)
  data.frame(region = label, AUC_without_GDS = round(auc_fun(p0, d$event), 3), AUC_with_GDS = round(auc_fun(p1, d$event), 3),
             change_in_AUC = round(auc_fun(p1, d$event) - auc_fun(p0, d$event), 3),
             change_in_R2 = round((1 - m1$deviance / m1$null.deviance) - (1 - m0$deviance / m0$null.deviance), 4),
             p_LRT = fmt_p(anova(m0, m1, test = "Chisq")$"Pr(>Chi)"[2]), p_raw = anova(m0, m1, test = "Chisq")$"Pr(>Chi)"[2])
}
res_h3 <- do.call(rbind, lapply(names(regions), function(nm) h3_one(nm, regions[[nm]])))
kable(res_h3[, names(res_h3) != "p_raw"], caption = "Aim 3: what adding high GDS does to each model (AUC is cross-validated)")

# Part D: Additive-scale interaction --------

# Both the brain measure and symptoms are split in two: "small brain" = lowest quarter of the brain
# measure, and "high symptoms" as before. The relative excess risk due to interaction (RERI) is
# HR(both) - HR(small brain only) - HR(high symptoms only) + 1. A value above 0 means the two together
# carry more risk than the sum of their separate effects.

reri_one <- function(label, region, low_cut = 0.25) {
  d <- long[!is.na(long[[region]]) & !is.na(long$gds_high), ]
  d$scanner <- droplevels(d$scanner); d$ethnicity <- droplevels(d$ethnicity)
  per <- d[!duplicated(d$MED_ID), ]
  cut_val <- quantile(per[[region]], low_cut, na.rm = TRUE)
  d$low <- as.numeric(d[[region]] <= cut_val)
  d$grp <- factor(paste0(d$low, d$gds_high), levels = c("00", "10", "01", "11"))
  fit <- glm(as.formula(paste("event ~", covs, "+ grp")), data = d, family = binomial(link = "cloglog"), control = glm.control(maxit = 50))
  nm <- c("grp10", "grp01", "grp11")
  b <- coef(fit)[nm]; V <- vcov(fit)[nm, nm]
  hr <- exp(b)
  reri <- as.numeric(hr[3] - hr[1] - hr[2] + 1)
  grad <- c(-hr[1], -hr[2], hr[3])
  se <- sqrt(as.numeric(t(grad) %*% V %*% grad))
  data.frame(region = label, people = hide_small(length(unique(d$MED_ID))),
             HR_small_brain_only = sprintf("%.2f", hr[1]), HR_high_symptoms_only = sprintf("%.2f", hr[2]), HR_both = sprintf("%.2f", hr[3]),
             RERI = sprintf("%.2f [%.2f, %.2f]", reri, reri - 1.96 * se, reri + 1.96 * se), p = fmt_p(2 * pnorm(-abs(reri / se))),
             p_raw = 2 * pnorm(-abs(reri / se)))
}
res_reri <- do.call(rbind, lapply(names(regions), function(nm) reri_one(nm, regions[[nm]])))
kable(res_reri[, names(res_reri) != "p_raw"], caption = "Additive interaction (reference: not-small brain and low symptoms)")

# Part E: Secondary outcomes --------

## Conversion measured by the Clinical Dementia Rating (CDR 0.5 or higher) --------

cdr$CDR_GLOBAL[cdr$CDR_GLOBAL < 0] <- NA
cdr0 <- cdr$MED_ID[cdr$VISIT_ID == 1 & !is.na(cdr$CDR_GLOBAL) & cdr$CDR_GLOBAL == 0]
vc <- cdr[cdr$MED_ID %in% intersect(cdr0, people$MED_ID) & !is.na(cdr$CDR_GLOBAL), c("MED_ID", "VISIT_ID", "VISIT_YEAR", "VISIT_MONTH", "CDR_GLOBAL")]
vc$time <- visit_date(vc$VISIT_YEAR, vc$VISIT_MONTH)
vc <- vc[order(vc$MED_ID, vc$VISIT_ID), ]
vc$bad <- as.numeric(vc$CDR_GLOBAL >= 0.5)
long_cdr <- merge(make_long(vc), people[, keep], by = "MED_ID")
long_cdr <- long_cdr[complete.cases(long_cdr[, need]), ]
long_cdr <- collapse_scanner(long_cdr)
cat("People with CDR 0 at visit 1 in this analysis:", hide_small(length(unique(long_cdr$MED_ID))), "; with a later CDR of 0.5 or higher:",
    hide_small(length(unique(long_cdr$MED_ID[long_cdr$event == 1]))), "\n")

res_cdr <- do.call(rbind, lapply(names(regions), function(nm) fit_one(nm, regions[[nm]], "gds_high", long_cdr)))
show_main(res_cdr, invert = TRUE, caption = "CDR outcome, Aim 1: HR per 1 SD smaller brain measure")
show_int(res_cdr, invert = TRUE, caption = "CDR outcome, Aim 2: HR by symptom group and ratio")

## Cognitive decline (mixed model) --------

# The outcome is the average z-score of up to 8 memory, language, attention, and processing-speed
# tests (higher is better; people need at least 4 tests at a visit). The key term is the three-way
# interaction: does the link between the brain measure and the yearly slope of cognition differ when
# symptoms are high?

cog_cols <- intersect(c("SEVLT_T1235_ZSCORE", "SEVLT_DR_ZSCORE", "LM1_AB_ZSCORE", "LM2_AB_ZSCORE", "FAS_ZSCORE", "DS_ZSCORE",
                        "DIGIT_SYMBOL_SUBSTITUTION_ZSCORE", "ANIMAL_ZSCORE"), names(zs))
cat("Cognitive z-score columns found:", length(cog_cols), "\n")
zz <- as.matrix(zs[, cog_cols]); zz[zz <= -8000] <- NA
zs$cog_z <- rowMeans(zz, na.rm = TRUE)
zs$cog_z[rowSums(!is.na(zz)) < 4] <- NA

cd <- zs[zs$MED_ID %in% people$MED_ID & !is.na(zs$cog_z), c("MED_ID", "VISIT_ID", "VISIT_YEAR", "VISIT_MONTH", "cog_z")]
cd$time  <- visit_date(cd$VISIT_YEAR, cd$VISIT_MONTH)
cd$years <- cd$time - ave(cd$time, cd$MED_ID, FUN = min)           # years since the person's first cognitive visit
cd <- merge(cd, people[, keep], by = "MED_ID")
cd <- cd[complete.cases(cd[, need]), ]
cd <- collapse_scanner(cd)
cat("Cognitive visits:", hide_small(nrow(cd)), "; people:", hide_small(length(unique(cd$MED_ID))), "\n")

cog_one <- function(label, region) {
  d <- cd[!is.na(cd[[region]]), ]
  d$z <- d[[region]]; d$m <- d$gds_high
  d$scanner <- droplevels(d$scanner); d$ethnicity <- droplevels(d$ethnicity)
  m <- tryCatch(nlme::lme(cog_z ~ years * z * m + age + sex + educ + ethnicity + apoe + scanner, random = ~ years | MED_ID, data = d,
                          control = nlme::lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)), error = function(e) NULL)
  if (is.null(m)) return(data.frame(region = label, slope_link_low_symptoms = "model did not converge", three_way_difference = "", p_raw = NA))
  tt <- summary(m)$tTable
  data.frame(region = label,
             slope_link_low_symptoms = sprintf("%.3f (SE %.3f)", tt["years:z", 1], tt["years:z", 2]),
             three_way_difference    = sprintf("%.3f [%.3f, %.3f]", tt["years:z:m", 1], tt["years:z:m", 1] - 1.96 * tt["years:z:m", 2], tt["years:z:m", 1] + 1.96 * tt["years:z:m", 2]),
             p_raw = tt["years:z:m", 5])
}
res_cog <- do.call(rbind, lapply(names(regions), function(nm) cog_one(nm, regions[[nm]])))
p_cog              <- res_cog$p_raw          # keep the numeric p values for the master table
res_cog$p          <- fmt_p(res_cog$p_raw)
res_cog$p_adjusted <- fmt_p(p.adjust(res_cog$p_raw, method = adjust_method))
res_cog$p_raw <- NULL
kable(res_cog,
      caption = "Cognitive slope: change in yearly slope per 1 SD larger brain measure (when symptoms are low), and how much that changes when symptoms are high")

# Part F: Rate of brain loss (second MRI) --------

# Here time zero is the second MRI. For each region, the rate is the yearly percent change between the
# first and second MRI, standardized so that higher means faster loss. The person's visit closest to
# the second MRI (within 12 months) must be unimpaired, and follow-up runs from there. The model also
# adjusts for the baseline measure.

hippo2 <- read_scan("Hippocampal_Volume_HippoDeep", 2)
thick2 <- read_scan("CorticalThickness_Data", 2)
two <- merge(hippo2[, c("MED_ID", "L_HIPPOCAMPUS", "R_HIPPOCAMPUS", "MRI_YEAR", "MRI_MONTH")], thick2[, c("MED_ID", thick_cols)], by = "MED_ID")
for (v in c("L_HIPPOCAMPUS", "R_HIPPOCAMPUS", thick_cols)) { x <- as.numeric(two[[v]]); x[x <= 0] <- NA; two[[v]] <- x }
two$mri2_time <- visit_date(two$MRI_YEAR, two$MRI_MONTH)
two$hippo2   <- rowMeans(two[, c("L_HIPPOCAMPUS", "R_HIPPOCAMPUS")])
two$entor2   <- rowMeans(two[, c("L_ENTORHINAL_THICKAVG", "R_ENTORHINAL_THICKAVG")])
two$parahip2 <- rowMeans(two[, c("L_PARAHIPPOCAMPAL_THICKAVG", "R_PARAHIPPOCAMPAL_THICKAVG")])
two$mofc2    <- rowMeans(two[, c("L_MEDIALORBITOFRONTAL_THICKAVG", "R_MEDIALORBITOFRONTAL_THICKAVG")])
two$racc2    <- rowMeans(two[, c("L_ROSTRALANTERIORCINGULATE_THICKAVG", "R_ROSTRALANTERIORCINGULATE_THICKAVG")])
two$insula2  <- rowMeans(two[, c("L_INSULA_THICKAVG", "R_INSULA_THICKAVG")])

r <- merge(people[, c("MED_ID", "mri1_time", "hippo", "entor", "parahip", "mofc", "racc", "insula")],
           two[, c("MED_ID", "mri2_time", "hippo2", "entor2", "parahip2", "mofc2", "racc2", "insula2")], by = "MED_ID")
yrs <- r$mri2_time - r$mri1_time
yrs[yrs < 0.5] <- NA                                    # need at least about 6 months between scans
for (x in c("hippo", "entor", "parahip", "mofc", "racc", "insula")) {
  r[[paste0("rate_", x, "_z")]] <- z_score(-100 * (r[[paste0(x, "2")]] - r[[x]]) / r[[x]] / yrs)   # positive = faster loss
}
rate_cols <- grep("^rate_", names(r), value = TRUE)

# Anchor visit: the diagnosed visit closest to the second MRI, within 12 months, and unimpaired
vis2 <- merge(visits[, c("MED_ID", "VISIT_ID", "time", "cog")], r[, c("MED_ID", "mri2_time")], by = "MED_ID")
vis2$gap <- abs(vis2$time - vis2$mri2_time)
vis2$best <- ave(vis2$gap, vis2$MED_ID, FUN = min)
anchor <- vis2[vis2$gap == vis2$best & vis2$gap <= 1, ]
anchor <- anchor[!duplicated(anchor$MED_ID), ]
anchor <- anchor[anchor$cog == 0, c("MED_ID", "VISIT_ID")]
names(anchor)[2] <- "anchor_visit"
vis2 <- merge(vis2, anchor, by = "MED_ID")
vis2 <- vis2[vis2$VISIT_ID >= vis2$anchor_visit, ]
vis2 <- vis2[order(vis2$MED_ID, vis2$VISIT_ID), ]
vis2$bad <- as.numeric(vis2$cog >= 1)

long_rate <- merge(make_long(vis2[, c("MED_ID", "time", "bad")]), people[, keep], by = "MED_ID")
long_rate <- merge(long_rate, r[, c("MED_ID", rate_cols)], by = "MED_ID")
long_rate <- long_rate[complete.cases(long_rate[, need]), ]
long_rate <- collapse_scanner(long_rate)

kable(data.frame(
  measure = c("People with two MRIs", "... unimpaired at a visit within 12 months of the second MRI, with later follow-up and complete covariates", "... who converted afterward"),
  n = hide_small(c(nrow(r), length(unique(long_rate$MED_ID)), length(unique(long_rate$MED_ID[long_rate$event == 1]))))),
  caption = "Sample for the rate-of-loss analysis")

rate_regions <- c("Hippocampus (volume)" = "hippo", "Entorhinal (thickness)" = "entor", "Parahippocampal (thickness)" = "parahip",
                  "Medial OFC (thickness)" = "mofc", "Rostral ACC (thickness)" = "racc", "Insula (thickness)" = "insula")
res_rate <- do.call(rbind, lapply(names(rate_regions), function(nm)
  fit_one(nm, paste0("rate_", rate_regions[[nm]], "_z"), "gds_high", long_rate, adjust_for = paste0(rate_regions[[nm]], "_z"))))
show_main(res_rate, invert = FALSE, caption = "Rate of loss: HR for conversion per 1 SD FASTER loss (adjusted for the baseline measure)")
show_int(res_rate, invert = FALSE, caption = "Rate of loss: HR per 1 SD faster loss by symptom group; ratio above 1 = stronger link when symptoms are high")

# Part G: Brain measures that update with each new scan --------

# In the main models each person keeps their first-MRI measure for the whole follow-up. Here, each
# interval uses the most recent scan taken on or before the start of that interval (scans 1 to 4; a
# scan up to 3 months after the interval starts still counts). The measures are standardized against
# the first-scan distribution of the main sample, and the scanner of the scan actually used is the
# covariate. This uses the later scans and keeps the measure current. It does not add new people or
# conversions to the main sample.

get_scan <- function(k) {
  h <- safe(read_scan("Hippocampal_Volume_HippoDeep", k))
  t <- safe(read_scan("CorticalThickness_Data", k))
  if (is.null(h) || is.null(t)) return(NULL)
  m <- merge(h[, c("MED_ID", "L_HIPPOCAMPUS", "R_HIPPOCAMPUS", "ICV_HD", "SCANNER_MRI", "MRI_YEAR", "MRI_MONTH")], t[, c("MED_ID", thick_cols)], by = "MED_ID")
  m$scan_k <- k
  m
}
scans <- do.call(rbind, lapply(1:4, get_scan))
for (v in c("L_HIPPOCAMPUS", "R_HIPPOCAMPUS", "ICV_HD", thick_cols)) { x <- as.numeric(scans[[v]]); x[x <= 0] <- NA; scans[[v]] <- x }
scans$scan_time <- visit_date(scans$MRI_YEAR, scans$MRI_MONTH)
scans$hippo   <- row_mean(cbind(scans$L_HIPPOCAMPUS, scans$R_HIPPOCAMPUS))
scans$entor   <- row_mean(cbind(scans$L_ENTORHINAL_THICKAVG, scans$R_ENTORHINAL_THICKAVG))
scans$parahip <- row_mean(cbind(scans$L_PARAHIPPOCAMPAL_THICKAVG, scans$R_PARAHIPPOCAMPAL_THICKAVG))
scans$mofc    <- row_mean(cbind(scans$L_MEDIALORBITOFRONTAL_THICKAVG, scans$R_MEDIALORBITOFRONTAL_THICKAVG))
scans$racc    <- row_mean(cbind(scans$L_ROSTRALANTERIORCINGULATE_THICKAVG, scans$R_ROSTRALANTERIORCINGULATE_THICKAVG))
scans$insula  <- row_mean(cbind(scans$L_INSULA_THICKAVG, scans$R_INSULA_THICKAVG))
scans$icv_mean <- ave(scans$ICV_HD, scans$MED_ID, FUN = function(x) mean(x, na.rm = TRUE))     # one head-size value per person

# Standardize against the first scans of the main sample
ref <- scans[scans$scan_k == 1 & scans$MED_ID %in% people$MED_ID, ]
icv_fit <- lm(hippo ~ icv_mean, data = ref)
scans$hippo_tv_z <- (scans$hippo - predict(icv_fit, newdata = data.frame(icv_mean = scans$icv_mean))) / sd(resid(icv_fit))
for (x in c("entor", "parahip", "mofc", "racc", "insula")) scans[[paste0(x, "_tv_z")]] <- (scans[[x]] - mean(ref[[x]], na.rm = TRUE)) / sd(ref[[x]], na.rm = TRUE)
scans$scan_scanner <- ifelse(scans$SCANNER_MRI == "Vida1a", "Vida1", scans$SCANNER_MRI)
tv_cols <- c("hippo_tv_z", "entor_tv_z", "parahip_tv_z", "mofc_tv_z", "racc_tv_z", "insula_tv_z")

# For each interval, pick the latest scan on or before its start
cand <- merge(long[, c("MED_ID", "interval", "start_time")], scans[, c("MED_ID", "scan_k", "scan_time", "scan_scanner", tv_cols)], by = "MED_ID")
cand <- cand[cand$scan_time <= cand$start_time + 0.25, ]
cand <- cand[order(cand$MED_ID, cand$interval, -cand$scan_time), ]
cand <- cand[!duplicated(cand[, c("MED_ID", "interval")]), ]
long_tv <- merge(long, cand[, c("MED_ID", "interval", "scan_k", "scan_scanner", tv_cols)], by = c("MED_ID", "interval"))
long_tv$scanner <- factor(long_tv$scan_scanner)
long_tv <- collapse_scanner(long_tv)

kable(data.frame(scan_used = 1:4,
                 intervals = hide_small(sapply(1:4, function(k) sum(long_tv$scan_k == k))),
                 conversions = hide_small(sapply(1:4, function(k) sum(long_tv$scan_k == k & long_tv$event == 1)))),
      caption = "Intervals and conversions by which scan supplied the brain measure")

regions_tv <- stats::setNames(tv_cols, names(regions))
res_tv <- do.call(rbind, lapply(names(regions_tv), function(nm) fit_one(nm, regions_tv[[nm]], "gds_high", long_tv)))
show_main(res_tv, invert = TRUE, caption = "Time-varying brain measure, Aim 1: HR per 1 SD smaller")
show_int(res_tv, invert = TRUE, caption = "Time-varying brain measure, Aim 2: HR by symptom group and ratio")
kable(data.frame(region = res_tv$region,
                 first_scan_only = fmt_hr(1 / res_bin$hr_main, 1 / res_bin$hi_main, 1 / res_bin$lo_main),
                 updated_scans   = fmt_hr(1 / res_tv$hr_main, 1 / res_tv$hi_main, 1 / res_tv$lo_main)),
      caption = "Aim 1 HR per 1 SD smaller: first scan only versus updated scans")

# Part H: People who start with MCI (dementia as the outcome) --------

# A different question on a different group: among people with MCI at visit 1 (age 55+), do brain
# measures, and the interaction with symptoms, predict progression to dementia? The measures are
# standardized within this group.

people_mci <- build_people(start_cog = 1, age_min = min_age, relaxed = FALSE)
long_mci   <- analysis_data(people_mci, bad_from = 2)
kable(data.frame(measure = c("MCI at visit 1, age 55+, with all merged data", "... in the models (follow-up and complete covariates)", "... who progressed to dementia"),
                 n = hide_small(c(nrow(people_mci), length(unique(long_mci$MED_ID)), length(unique(long_mci$MED_ID[long_mci$event == 1]))))),
      caption = "Sample for the MCI-to-dementia models")

res_mci <- do.call(rbind, lapply(names(regions), function(nm) safe(fit_one(nm, regions[[nm]], "gds_high", long_mci))))
show_main(res_mci, invert = TRUE, caption = "MCI to dementia, Aim 1: HR per 1 SD smaller brain measure")
show_int(res_mci, invert = TRUE, caption = "MCI to dementia, Aim 2: HR by symptom group and ratio")

# Part I: A larger sample (age 50+, partial data allowed) --------

# First, where people are lost under the age 55 and age 50 cutoffs (each row keeps only people who
# passed all earlier rows).

cu1 <- dx[dx$VISIT_ID == 1 & dx$cog == 0, c("MED_ID", "VISIT_ID")]
cu1 <- merge(cu1, demo[, c("MED_ID", "VISIT_ID", "AGE")], by = c("MED_ID", "VISIT_ID"))

funnel <- function(age_cut) {
  ids <- cu1$MED_ID[which(cu1$AGE >= age_cut)];                                                   out <- c("Unimpaired at visit 1, age ok" = length(ids))
  ids <- intersect(ids, dx$MED_ID[dx$VISIT_ID > 1]);                                              out <- c(out, "... with a later diagnosed visit" = length(ids))
  ids <- intersect(ids, intersect(hippo$MED_ID, thick$MED_ID));                                   out <- c(out, "... with a first MRI" = length(ids))
  ids <- intersect(ids, gds$MED_ID[which(gds$VISIT_ID == 1 & gds$GDS_TOTAL >= 0)]);               out <- c(out, "... with GDS at visit 1" = length(ids))
  ids <- intersect(ids, apoe$MED_ID[which(apoe$APOE4_POSITIVITY >= 0)]);                          out <- c(out, "... with an APOE genotype" = length(ids))
  ids <- intersect(ids, educ$MED_ID[which(educ$VISIT_ID == 1 & educ$ID_EDUCATION >= 0)]);         out <- c(out, "... with education" = length(ids))
  out
}
f55 <- funnel(55); f50 <- funnel(50)
kable(data.frame(step = names(f55), age_55_plus = hide_small(f55), age_50_plus = hide_small(f50)), caption = "People remaining at each step")

# Now the analysis in the larger sample: age 50 or older; APOE missing becomes its own group; missing
# education is set to the typical value; and a brain measure is averaged from whichever side is
# available.

people_rel <- build_people(start_cog = 0, age_min = 50, relaxed = TRUE)
long_rel   <- analysis_data(people_rel, bad_from = 1)

kable(data.frame(sample = c("Main (age 55+, complete data)", "Larger (age 50+, partial data allowed)"),
                 people = hide_small(c(length(unique(long$MED_ID)), length(unique(long_rel$MED_ID)))),
                 conversions = hide_small(c(length(unique(long$MED_ID[long$event == 1])), length(unique(long_rel$MED_ID[long_rel$event == 1]))))),
      caption = "Sample size: main versus larger")

res_rel <- do.call(rbind, lapply(names(regions), function(nm) fit_one(nm, regions[[nm]], "gds_high", long_rel)))
show_main(res_rel, invert = TRUE, caption = "Larger sample, Aim 1: HR per 1 SD smaller brain measure")
show_int(res_rel, invert = TRUE, caption = "Larger sample, Aim 2: HR by symptom group and ratio")
kable(data.frame(region = res_rel$region,
                 main_sample   = fmt_hr(1 / res_bin$hr_main, 1 / res_bin$hi_main, 1 / res_bin$lo_main),
                 larger_sample = fmt_hr(1 / res_rel$hr_main, 1 / res_rel$hi_main, 1 / res_rel$lo_main)),
      caption = "Aim 1 HR per 1 SD smaller: main versus larger sample")

# Part J: Do the depression-related regions add information beyond the MTL? --------

# A post hoc sensitivity analysis. For each depression-related region, the model from Aim 1 is
# refitted with the MTL measures also in the model (and high symptoms, as before). The question is
# whether the region still predicts conversion once the MTL is accounted for, and the likelihood-ratio
# test (LRT) asks whether adding the region improves the fit. The reverse question (does the MTL add
# beyond the depression-related regions?) is answered with the two composites. Because the cortical
# measures are correlated, the correlations are shown first.

# Correlations among the composites and the three depression-related regions (people with all of them)
cor_vars <- c("mtl_z", "dep_z", "mofc_z", "racc_z", "insula_z")
cm <- round(cor(people[, cor_vars], use = "pairwise.complete.obs"), 2)
rownames(cm) <- colnames(cm) <- c("MTL composite", "Depression-related composite", "Medial OFC", "Rostral ACC", "Insula")
kable(cm, caption = "Correlations among the composites and the depression-related regions (standardized measures)")

# Add one region to a model that already holds the base measures; HR is per 1 SD LARGER here and inverted below
beyond_one <- function(label, region, base) {
  d <- long[complete.cases(long[, c(region, base)]), ]
  d$scanner <- droplevels(d$scanner);  d$ethnicity <- droplevels(d$ethnicity)
  rhs0 <- paste(covs, "+ gds_high +", paste(base, collapse = " + "))
  m0 <- glm(as.formula(paste("event ~", rhs0)),                    data = d, family = binomial(link = "cloglog"), control = glm.control(maxit = 50))
  m1 <- glm(as.formula(paste("event ~", rhs0, "+", region)),       data = d, family = binomial(link = "cloglog"), control = glm.control(maxit = 50))
  b  <- summary(m1)$coefficients[region, ]
  data.frame(region = label, people = length(unique(d$MED_ID)), events = sum(d$event),
             hr = exp(b[1]), lo = exp(b[1] - 1.96 * b[2]), hi = exp(b[1] + 1.96 * b[2]), p = b[4],
             p_lrt = anova(m0, m1, test = "Chisq")$"Pr(>Chi)"[2], row.names = NULL)
}
show_beyond <- function(res, before, caption) {
  res$p_adj <- p.adjust(res$p, method = adjust_method)
  kable(data.frame(region = res$region, people = hide_small(res$people), events = hide_small(res$events),
                   HR_before = before, HR_after = fmt_hr(1 / res$hr, 1 / res$hi, 1 / res$lo),
                   p = fmt_p(res$p), p_adjusted = fmt_p(res$p_adj), p_LRT = fmt_p(res$p_lrt)), caption = caption)
}
dep_regions <- c("Medial OFC (thickness)" = "mofc_z", "Rostral ACC (thickness)" = "racc_z", "Insula (thickness)" = "insula_z")
before <- fmt_hr(1 / res_bin$hr_main[4:6], 1 / res_bin$hi_main[4:6], 1 / res_bin$lo_main[4:6])      # Aim 1 results for the same three regions

## Each depression-related region, adjusted for the MTL composite --------

res_beyond <- do.call(rbind, lapply(names(dep_regions), function(nm) beyond_one(nm, dep_regions[[nm]], "mtl_z")))
show_beyond(res_beyond, before, "Depression-related regions after adjusting for the MTL composite: HR per 1 SD smaller measure (HR_before = Aim 1 estimate)")

## Each depression-related region, adjusted for the three MTL measures separately --------

res_beyond_each <- do.call(rbind, lapply(names(dep_regions), function(nm) beyond_one(nm, dep_regions[[nm]], c("hippo_z", "entor_z", "parahip_z"))))
show_beyond(res_beyond_each, before, "Depression-related regions after adjusting for hippocampal volume, entorhinal thickness, and parahippocampal thickness")

## The two composites against each other --------

res_comp <- rbind(beyond_one("Depression-related composite, adjusted for the MTL composite", "dep_z", "mtl_z"),
                  beyond_one("MTL composite, adjusted for the depression-related composite", "mtl_z", "dep_z"))
kable(data.frame(analysis = res_comp$region, people = hide_small(res_comp$people), events = hide_small(res_comp$events),
                 HR_per_1SD_smaller = fmt_hr(1 / res_comp$hr, 1 / res_comp$hi, 1 / res_comp$lo), p = fmt_p(res_comp$p), p_LRT = fmt_p(res_comp$p_lrt)),
      caption = "Does each composite add beyond the other? (two tests, not adjusted)")

# All tests in one table --------

# Every test from the analyses above, with the 95% confidence interval, the unadjusted p value, and
# the p value adjusted for multiple comparisons (within each analysis, which is one family of six
# regions; the single contrast is one test).

# HR (per 1 SD smaller, or per 1 SD faster loss when invert = FALSE) or ratio of HRs from a fit_one result table
rows_hr <- function(analysis, res, what = "main", invert = TRUE) {
  if (is.null(res)) return(NULL)
  if (what == "main") { e <- res$hr_main; l <- res$lo_main; h <- res$hi_main; p <- res$p_main } else { e <- res$ratio; l <- res$lo_ratio; h <- res$hi_ratio; p <- res$p_int }
  est <- if (invert) fmt_hr(1 / e, 1 / h, 1 / l) else fmt_hr(e, l, h)
  data.frame(analysis = analysis, region = res$region, estimate = est, p = p, stringsAsFactors = FALSE)
}
all_tests <- rbind(
  rows_hr("1. Aim 1: HR per 1 SD smaller brain measure", res_bin, "main"),
  rows_hr("2. Aim 2: ratio of HRs, high vs low symptoms", res_bin, "int"),
  rows_hr("3. Aim 2, continuous GDS: ratio per 5 GDS points", res_con, "int"),
  data.frame(analysis = "4. Aim 2 primary contrast: depression-related vs MTL composite", region = "Composites",
             estimate = fmt_hr(exp(contrast), exp(contrast - 1.96 * se_con), exp(contrast + 1.96 * se_con)), p = p_con),
  data.frame(analysis = "5. Aim 3: change in cross-validated AUC (p = likelihood-ratio test)", region = res_h3$region, estimate = sprintf("%.3f", res_h3$change_in_AUC), p = res_h3$p_raw),
  data.frame(analysis = "6. Additive interaction: RERI", region = res_reri$region, estimate = res_reri$RERI, p = res_reri$p_raw),
  rows_hr("7. CDR outcome, Aim 1", res_cdr, "main"),
  rows_hr("8. CDR outcome, Aim 2", res_cdr, "int"),
  data.frame(analysis = "9. Cognitive slope: three-way interaction (per year)", region = res_cog$region, estimate = res_cog$three_way_difference, p = p_cog),
  rows_hr("10. Updated scans, Aim 1", res_tv, "main"),
  rows_hr("11. Updated scans, Aim 2", res_tv, "int"),
  rows_hr("12. Rate of loss, Aim 1: HR per 1 SD faster loss", res_rate, "main", invert = FALSE),
  rows_hr("13. Rate of loss, Aim 2", res_rate, "int", invert = FALSE),
  rows_hr("14. MCI to dementia, Aim 1 (descriptive: few events)", res_mci, "main"),
  rows_hr("15. MCI to dementia, Aim 2 (descriptive: few events)", res_mci, "int"),
  rows_hr("16. Larger sample (age 50+), Aim 1", res_rel, "main"),
  rows_hr("17. Larger sample (age 50+), Aim 2", res_rel, "int"),
  data.frame(analysis = "18. Depression-related region beyond the MTL composite (post hoc)", region = res_beyond$region,
             estimate = fmt_hr(1 / res_beyond$hr, 1 / res_beyond$hi, 1 / res_beyond$lo), p = res_beyond$p))
all_tests$p_adj <- ave(all_tests$p, all_tests$analysis, FUN = function(x) p.adjust(x, method = adjust_method))
kable(data.frame(analysis = all_tests$analysis, region = all_tests$region, estimate_95CI = all_tests$estimate,
                 p_unadjusted = fmt_p(all_tests$p), p_adjusted = fmt_p(all_tests$p_adj)),
      caption = "All tests: estimate with 95% CI, unadjusted p, and p adjusted for multiple comparisons within each analysis")

# Figures --------

# Figures use only the results above (no individual rows). Each is also saved as a PNG in the
# `figures` folder next to this file. Blue = medial temporal regions, orange = depression-related
# regions. The figures carry no title (the caption supplies it), and the two-panel figures are labeled
# a (low symptoms) and b (high symptoms), which the figure note should define.

short_names <- c("Hippocampal volume", "Entorhinal thickness", "Parahippocampal thickness", "Medial OFC thickness", "Rostral ACC thickness", "Insula thickness")
blue   <- "#1F4E79"
orange <- "#C55A11"
region_col <- c(blue, blue, blue, orange, orange, orange)      # one colour per region, in the same order as the results

# A forest plot: one row per region, points = estimates, lines = 95% confidence intervals, log scale
forest_plot <- function(labels, est, lo, hi, cols, xlab, main, ticks) {
  n <- length(est); y <- n:1
  par(mar = c(4.5, 14, 1, 1))
  plot(NA, xlim = range(c(lo, hi, 1)), ylim = c(-0.3, n + 0.5), log = "x", xaxt = "n", yaxt = "n", ylab = "", xlab = xlab, main = "")
  axis(1, at = ticks)
  abline(v = 1, lty = 2, col = "grey40")
  segments(lo, y, hi, y, lwd = 2, col = cols)
  points(est, y, pch = 16, cex = 1.5, col = cols)
  axis(2, at = y, labels = labels, las = 1, tick = FALSE)
}

## Figure: brain structure and conversion (Aim 1) --------

est <- 1 / res_bin$hr_main                       # the models give HR per 1 SD LARGER, so invert for "per 1 SD smaller"
lo  <- 1 / res_bin$hi_main
hi  <- 1 / res_bin$lo_main
forest_plot(short_names, est, lo, hi, region_col, "Hazard ratio per 1 SD smaller measure (95% CI, log scale)",
            "", ticks = c(0.8, 1, 1.25, 1.5, 2))
legend("bottom", legend = c("Medial temporal", "Depression-related"), col = c(blue, orange), pch = 16, bty = "n", horiz = TRUE)

## Figure: does high depressive symptoms change the link? (Aim 2) --------

# For each region, the hazard ratio per 1 SD smaller measure in people with low symptoms (circles) and
# high symptoms (triangles). The text at the right is the ratio of the two (high divided by low) and
# its unadjusted p value.

n <- nrow(res_bin); y <- n:1
low_est  <- 1 / res_bin$hr_low;   low_lo  <- 1 / res_bin$hi_low;   low_hi  <- 1 / res_bin$lo_low
high_est <- 1 / res_bin$hr_high;  high_lo <- 1 / res_bin$hi_high;  high_hi <- 1 / res_bin$lo_high
xl <- range(c(low_lo, low_hi, high_lo, high_hi, 1))
par(mar = c(4.5, 14, 1, 9))
plot(NA, xlim = xl, ylim = c(-0.3, n + 0.5), log = "x", xaxt = "n", yaxt = "n", ylab = "", xlab = "Hazard ratio per 1 SD smaller measure (95% CI, log scale)",
     main = "")
axis(1, at = c(0.5, 0.75, 1, 1.5, 2))
abline(v = 1, lty = 2, col = "grey40")
segments(low_lo,  y + 0.15, low_hi,  y + 0.15, lwd = 2, col = blue);   points(low_est,  y + 0.15, pch = 16, cex = 1.4, col = blue)
segments(high_lo, y - 0.15, high_hi, y - 0.15, lwd = 2, col = orange); points(high_est, y - 0.15, pch = 17, cex = 1.4, col = orange)
axis(2, at = y, labels = short_names, las = 1, tick = FALSE)
par(xpd = NA)                                                                   # allow text in the right margin
text(xl[2] * 1.08, y, sprintf("ratio %.2f\np = %s", 1 / res_bin$ratio, fmt_p(res_bin$p_int)), adj = 0, cex = 0.75)
legend("bottom", legend = c("Low symptoms", "High symptoms (GDS-30 of 10 or more)"), col = c(blue, orange), pch = c(16, 17), bty = "n", cex = 0.85, horiz = TRUE)
par(xpd = FALSE)

## Figure: model-based conversion over time --------

# Predicted percent converting, from the Aim 2 model for one region at a time. Every participant's own
# covariates are used, and only the brain measure (1 SD smaller or larger) and the symptom group are
# set. Intervals are assumed to last 2 years, and the last point stands for the third or later
# interval. These are model predictions, not observed rates, and they have no confidence intervals.

cum_curves <- function(region) {
  d <- long[!is.na(long[[region]]), ]
  d$z <- d[[region]];  d$m <- d$gds_high
  d$scanner <- droplevels(d$scanner);  d$ethnicity <- droplevels(d$ethnicity)
  m <- glm(as.formula(paste("event ~", covs, "+ z * m")), data = d, family = binomial(link = "cloglog"), control = glm.control(maxit = 50))
  people_d <- d[!duplicated(d$MED_ID), ]                      # one row per person
  out <- NULL
  for (grp in 0:1) for (zz in c(-1, 1)) {
    alive <- rep(1, nrow(people_d))                           # chance of not having converted yet
    cum <- numeric(0)
    for (k in 1:3) {
      nd <- people_d;  nd$z <- zz;  nd$m <- grp;  nd$interval3 <- k;  nd$years <- 2
      h <- predict(m, newdata = nd, type = "response")        # chance of converting in this interval
      alive <- alive * (1 - h)
      cum <- c(cum, mean(1 - alive))                          # average percent converted by the end of this interval
    }
    out <- rbind(out, data.frame(symptoms = grp, z = zz, interval = 1:3, cum_inc = 100 * cum))
  }
  out
}

plot_cum <- function(region, label) {
  cc <- cum_curves(region)
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
  for (grp in 0:1) {
    plot(NA, xlim = c(0, 6), ylim = c(0, max(cc$cum_inc) * 1.1), xlab = "Years from visit 1", ylab = "Predicted % converted", main = "")
    mtext(c("a", "b")[grp + 1], side = 3, adj = 0, line = 0.6, font = 2, cex = 1.5)      # panel letter: a = low symptoms, b = high symptoms
    for (zz in c(-1, 1)) {
      s <- cc[cc$symptoms == grp & cc$z == zz, ]
      lines(c(0, 2, 4, 6), c(0, s$cum_inc), type = "b", pch = 16, lwd = 2, col = if (zz == -1) "#C00000" else "#2E75B6")
    }
    legend("topleft", legend = c("1 SD smaller", "1 SD larger"), col = c("#C00000", "#2E75B6"), lwd = 2, pch = 16, bty = "n")
  }
}

plot_cum("parahip_z", "Parahippocampal thickness")

plot_cum("hippo_z", "Hippocampal volume")

# What to remember when reading these results --------

# * Visit 1 is baseline, and the first MRI was within about 6 months of visit 1 for nearly everyone.
# * Time is treated in intervals between visits. Death and drop-out are not modeled (no death
#   information in the data), so these are cause-specific hazards and a person is simply censored at
#   the last visit.
# * Confidence intervals are Wald intervals. A person must have both left and right values for a brain
#   measure.
# * Scanner is a covariate but the measures are not harmonized across scanners. Vida1a is treated as
#   Vida1 until we confirm what it is.
# * The `p_adjusted` columns use the method in the settings (Benjamini-Hochberg by default) within
#   each family of six regions. The single contrast for the composites is one test and is not
#   adjusted.
# * Part H changes the measure over time but not who is in the sample, so it adds no new conversions.
#   Part J treats missing APOE as its own group and sets missing education to the typical value;
#   multiple imputation was not used.
# * Everything here is exploratory until the analysis plan is final. Anything added after seeing
#   results should be labeled post hoc.
