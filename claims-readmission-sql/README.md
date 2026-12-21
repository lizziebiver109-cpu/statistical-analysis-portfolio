# Predicting 30-Day Hospital Readmission in Synthetic Medicare Claims
Elizabeth Biver

A reproducible analysis of 30-day hospital readmission using CMS
synthetic Medicare claims. SQL (DuckDB) builds the cohort and outcome, R
fits the models, and a machine learning comparison checks whether a more
flexible model adds anything.

**This is a methods demonstration on synthetic data. The results do not
describe real Medicare beneficiaries.**

## Question

Among synthetic Medicare beneficiaries discharged from an inpatient
stay, which patient characteristics are associated with readmission
within 30 days?

## Data

- **Source:** CMS Data Entrepreneurs’ Synthetic Public Use File
  (DE-SynPUF), Sample 1
- **Files used:** Beneficiary Summary (2008, 2009, 2010) and Inpatient
  Claims (2008 to 2010)
- **Documentation:**
  <https://www.cms.gov/Research-Statistics-Data-and-Systems/Downloadable-Public-Use-Files/SynPUFs/DE_Syn_PUF>
- **Codebook:**
  <https://www.cms.gov/files/document/de-10-codebook.pdf-0>
- The raw data are not in this repository. To reproduce, download the
  files above into `data/raw/` and render `README.qmd`.

## Key decisions

Full reasoning is in `DECISIONS.md`. In brief:

- **Index stays** are admissions from 2009-01-01 on, with 30 days of
  follow-up in the data window
- **Readmission** is a new admission 1 to 30 days after discharge
- **Transfers and overlaps** (next admission on the discharge date or
  earlier) are excluded
- **Deaths** within 30 days of discharge are excluded
- **Chronic conditions** come from the prior calendar year’s beneficiary
  file, so they cannot include diagnoses from the readmission itself
- **Calendar time** is adjusted for in every model, because the
  readmission rate falls steadily over the data window
- **Repeated stays** per person are handled with GEE (exchangeable
  correlation)

``` r
library(DBI)
library(duckdb)
library(tidyverse)
library(geepack)
library(broom)
library(ranger)
library(pROC)
```

## 1. Load the data

``` r
con <- dbConnect(duckdb())

dbExecute(con, "CREATE OR REPLACE TABLE bene_2008 AS SELECT * FROM read_csv_auto('data/raw/DE1_0_2008_Beneficiary_Summary_File_Sample_1.csv')")
dbExecute(con, "CREATE OR REPLACE TABLE bene_2009 AS SELECT * FROM read_csv_auto('data/raw/DE1_0_2009_Beneficiary_Summary_File_Sample_1.csv')")
dbExecute(con, "CREATE OR REPLACE TABLE bene_2010 AS SELECT * FROM read_csv_auto('data/raw/DE1_0_2010_Beneficiary_Summary_File_Sample_1.csv')")
dbExecute(con, "CREATE OR REPLACE TABLE inpatient AS SELECT * FROM read_csv_auto('data/raw/DE1_0_2008_to_2010_Inpatient_Claims_Sample_1.csv')")

dbExecute(con, "
  CREATE OR REPLACE TABLE bene AS
  SELECT 2008 AS bene_year, * FROM bene_2008
  UNION ALL SELECT 2009, * FROM bene_2009
  UNION ALL SELECT 2010, * FROM bene_2010")
```

## 2. Data quality checks

Same people across years (the second number should be close to the
first):

``` r
dbGetQuery(con, "
  SELECT (SELECT COUNT(DISTINCT DESYNPUF_ID) FROM bene_2009) AS people_2009,
         (SELECT COUNT(DISTINCT a.DESYNPUF_ID) FROM bene_2010 a
            JOIN bene_2009 b ON a.DESYNPUF_ID = b.DESYNPUF_ID) AS also_in_2010")
```

      people_2009 also_in_2010
    1      114538       112754

Inpatient people found in the beneficiary files:

``` r
dbGetQuery(con, "
  SELECT COUNT(DISTINCT i.DESYNPUF_ID) AS inpatient_people,
         COUNT(DISTINCT b.DESYNPUF_ID) AS found_in_bene
  FROM inpatient i
  LEFT JOIN (SELECT DISTINCT DESYNPUF_ID FROM bene) b ON b.DESYNPUF_ID = i.DESYNPUF_ID")
```

      inpatient_people found_in_bene
    1            37780         37780

Claim dates, duplicates, and payments:

``` r
dbGetQuery(con, "
  SELECT COUNT(*) AS claims,
         SUM(CASE WHEN CLM_ADMSN_DT IS NULL THEN 1 ELSE 0 END) AS missing_admit,
         SUM(CASE WHEN NCH_BENE_DSCHRG_DT IS NULL THEN 1 ELSE 0 END) AS missing_discharge,
         SUM(CASE WHEN NCH_BENE_DSCHRG_DT < CLM_ADMSN_DT THEN 1 ELSE 0 END) AS discharge_before_admit
  FROM inpatient")
```

      claims missing_admit missing_discharge discharge_before_admit
    1  66773             0                 0                      0

``` r
dbGetQuery(con, "
  SELECT COUNT(*) AS duplicated_claims FROM
    (SELECT DESYNPUF_ID, CLM_ID FROM inpatient
     GROUP BY DESYNPUF_ID, CLM_ID HAVING COUNT(*) > 1)")
```

      duplicated_claims
    1                68

``` r
dbGetQuery(con, "
  SELECT MIN(CLM_PMT_AMT) AS min_payment, MAX(CLM_PMT_AMT) AS max_payment,
         SUM(CASE WHEN CLM_PMT_AMT < 0 THEN 1 ELSE 0 END) AS negative_payments
  FROM inpatient")
```

      min_payment max_payment negative_payments
    1       -8000       57000                55

Codes were checked against the CMS codebook: sex 1 = Male, 2 = Female;
race 1 = White, 2 = Black, 3 = Others, 5 = Hispanic; condition flags 1 =
Yes, 2 = No.

## 3. Build stays and the readmission outcome

``` r
dbExecute(con, "
  CREATE OR REPLACE TABLE death AS
  SELECT DESYNPUF_ID AS desynpuf_id,
         MAX(strptime(CAST(BENE_DEATH_DT AS VARCHAR), '%Y%m%d')::DATE) AS dod
  FROM bene WHERE BENE_DEATH_DT IS NOT NULL GROUP BY 1")

dbExecute(con, "
  CREATE OR REPLACE TABLE stays AS
  SELECT DESYNPUF_ID AS desynpuf_id, CLM_ID AS clm_id,
         strptime(CAST(CLM_ADMSN_DT AS VARCHAR), '%Y%m%d')::DATE AS admit_dt,
         strptime(CAST(NCH_BENE_DSCHRG_DT AS VARCHAR), '%Y%m%d')::DATE AS discharge_dt,
         CLM_PMT_AMT AS clm_pmt_amt
  FROM inpatient
  WHERE CLM_ADMSN_DT IS NOT NULL AND NCH_BENE_DSCHRG_DT IS NOT NULL
    AND NCH_BENE_DSCHRG_DT >= CLM_ADMSN_DT
  QUALIFY ROW_NUMBER() OVER (PARTITION BY DESYNPUF_ID, CLM_ID ORDER BY CLM_THRU_DT DESC) = 1")

dbExecute(con, "
  CREATE OR REPLACE TABLE stays_next AS
  SELECT *, LEAD(admit_dt) OVER (PARTITION BY desynpuf_id ORDER BY admit_dt, discharge_dt) AS next_admit_dt
  FROM stays")

dbExecute(con, "
  CREATE OR REPLACE TABLE index_stays AS
  SELECT s.*, d.dod,
         CASE WHEN s.next_admit_dt IS NOT NULL
               AND (s.next_admit_dt - s.discharge_dt) BETWEEN 1 AND 30
              THEN 1 ELSE 0 END AS readmit_30d
  FROM stays_next s
  LEFT JOIN death d ON d.desynpuf_id = s.desynpuf_id
  WHERE s.admit_dt >= DATE '2009-01-01'
    AND s.discharge_dt <= DATE '2010-12-01'
    AND NOT (s.next_admit_dt IS NOT NULL AND (s.next_admit_dt - s.discharge_dt) <= 0)
    AND (d.dod IS NULL OR d.dod > s.discharge_dt + INTERVAL 30 DAY)")
```

## 4. Build the analysis table

``` r
dbExecute(con, "
  CREATE OR REPLACE TABLE prior AS
  SELECT a.desynpuf_id, a.clm_id, COUNT(b.clm_id) AS prior_adm_12m
  FROM index_stays a
  LEFT JOIN stays b ON b.desynpuf_id = a.desynpuf_id
                   AND b.admit_dt < a.admit_dt
                   AND b.admit_dt >= a.admit_dt - INTERVAL 365 DAY
  GROUP BY a.desynpuf_id, a.clm_id")

dbExecute(con, "
  CREATE OR REPLACE TABLE analytic0 AS
  SELECT i.desynpuf_id, i.clm_id, i.admit_dt, i.discharge_dt,
         (i.discharge_dt - i.admit_dt) AS los_days,
         date_diff('month', DATE '2009-01-01', i.discharge_dt) AS month_idx,
         i.clm_pmt_amt, i.readmit_30d, p.prior_adm_12m,
         date_diff('year', strptime(CAST(b.BENE_BIRTH_DT AS VARCHAR), '%Y%m%d')::DATE, i.admit_dt) AS age,
         CASE b.BENE_SEX_IDENT_CD WHEN 1 THEN 'Male' WHEN 2 THEN 'Female' END AS sex,
         CASE b.BENE_RACE_CD WHEN 1 THEN 'White' WHEN 2 THEN 'Black'
                             WHEN 5 THEN 'Hispanic' ELSE 'Other' END AS race_grp,
         CASE WHEN b.SP_ALZHDMTA = 1 THEN 1 ELSE 0 END AS alzh,
         CASE WHEN b.SP_CHF      = 1 THEN 1 ELSE 0 END AS chf,
         CASE WHEN b.SP_CHRNKIDN = 1 THEN 1 ELSE 0 END AS ckd,
         CASE WHEN b.SP_CNCR     = 1 THEN 1 ELSE 0 END AS cancer,
         CASE WHEN b.SP_COPD     = 1 THEN 1 ELSE 0 END AS copd,
         CASE WHEN b.SP_DEPRESSN = 1 THEN 1 ELSE 0 END AS depression,
         CASE WHEN b.SP_DIABETES = 1 THEN 1 ELSE 0 END AS diabetes,
         CASE WHEN b.SP_ISCHMCHT = 1 THEN 1 ELSE 0 END AS ihd,
         CASE WHEN b.SP_OSTEOPRS = 1 THEN 1 ELSE 0 END AS osteoporosis,
         CASE WHEN b.SP_RA_OA    = 1 THEN 1 ELSE 0 END AS ra_oa,
         CASE WHEN b.SP_STRKETIA = 1 THEN 1 ELSE 0 END AS stroke
  FROM index_stays i
  JOIN bene b ON b.DESYNPUF_ID = i.desynpuf_id AND b.bene_year = year(i.admit_dt) - 1
  JOIN prior p ON p.desynpuf_id = i.desynpuf_id AND p.clm_id = i.clm_id")

dbExecute(con, "
  CREATE OR REPLACE TABLE analytic AS
  SELECT *, (alzh + chf + ckd + cancer + copd + depression + diabetes + ihd
             + osteoporosis + ra_oa + stroke) AS n_chronic
  FROM analytic0")
```

## 5. Cohort and descriptive results

Cohort flow:

``` r
flow <- dbGetQuery(con, "
  SELECT 1 AS step, 'Inpatient claim rows' AS label, COUNT(*) AS n FROM inpatient
  UNION ALL SELECT 2, 'Valid, de-duplicated stays', COUNT(*) FROM stays
  UNION ALL SELECT 3, 'Admitted on or after 2009-01-01', COUNT(*) FROM stays WHERE admit_dt >= DATE '2009-01-01'
  UNION ALL SELECT 4, 'Final index stays (follow-up, no transfers, alive)', COUNT(*) FROM index_stays
  UNION ALL SELECT 5, 'With prior-year beneficiary record (analysis table)', COUNT(*) FROM analytic
  ORDER BY step")
knitr::kable(flow)
```

| step | label                                               |     n |
|-----:|:----------------------------------------------------|------:|
|    1 | Inpatient claim rows                                | 66773 |
|    2 | Valid, de-duplicated stays                          | 66705 |
|    3 | Admitted on or after 2009-01-01                     | 38803 |
|    4 | Final index stays (follow-up, no transfers, alive)  | 37757 |
|    5 | With prior-year beneficiary record (analysis table) | 37757 |

Readmission rate by discharge month (the rate falls steadily, which is
why models adjust for calendar time):

``` r
knitr::kable(dbGetQuery(con, "
  SELECT date_trunc('month', discharge_dt) AS discharge_month,
         COUNT(*) AS n_stays, ROUND(AVG(readmit_30d), 3) AS readmit_rate
  FROM analytic GROUP BY 1 ORDER BY 1"))
```

| discharge_month | n_stays | readmit_rate |
|:----------------|--------:|-------------:|
| 2009-01-01      |    1876 |        0.108 |
| 2009-02-01      |    1968 |        0.091 |
| 2009-03-01      |    2164 |        0.090 |
| 2009-04-01      |    2115 |        0.079 |
| 2009-05-01      |    2189 |        0.085 |
| 2009-06-01      |    2048 |        0.074 |
| 2009-07-01      |    2106 |        0.070 |
| 2009-08-01      |    2086 |        0.070 |
| 2009-09-01      |    2074 |        0.073 |
| 2009-10-01      |    1999 |        0.056 |
| 2009-11-01      |    1854 |        0.056 |
| 2009-12-01      |    1881 |        0.051 |
| 2010-01-01      |    1762 |        0.057 |
| 2010-02-01      |    1536 |        0.045 |
| 2010-03-01      |    1590 |        0.045 |
| 2010-04-01      |    1411 |        0.052 |
| 2010-05-01      |    1471 |        0.052 |
| 2010-06-01      |    1292 |        0.033 |
| 2010-07-01      |    1187 |        0.042 |
| 2010-08-01      |    1125 |        0.030 |
| 2010-09-01      |     952 |        0.026 |
| 2010-10-01      |     630 |        0.025 |
| 2010-11-01      |     431 |        0.044 |
| 2010-12-01      |      10 |        0.000 |

Readmission rate by race group and by number of chronic conditions:

``` r
knitr::kable(dbGetQuery(con, "
  SELECT race_grp, COUNT(*) AS n, ROUND(AVG(readmit_30d), 3) AS readmit_rate
  FROM analytic GROUP BY race_grp ORDER BY n DESC"))
```

| race_grp |     n | readmit_rate |
|:---------|------:|-------------:|
| White    | 31935 |        0.063 |
| Black    |  3865 |        0.072 |
| Other    |  1229 |        0.062 |
| Hispanic |   728 |        0.066 |

``` r
knitr::kable(dbGetQuery(con, "
  SELECT n_chronic, COUNT(*) AS n, ROUND(AVG(readmit_30d), 3) AS readmit_rate
  FROM analytic GROUP BY n_chronic ORDER BY n_chronic"))
```

| n_chronic |    n | readmit_rate |
|----------:|-----:|-------------:|
|         0 | 2955 |        0.035 |
|         1 | 3390 |        0.033 |
|         2 | 4341 |        0.041 |
|         3 | 4781 |        0.049 |
|         4 | 5134 |        0.053 |
|         5 | 4943 |        0.072 |
|         6 | 4387 |        0.083 |
|         7 | 3641 |        0.091 |
|         8 | 2539 |        0.106 |
|         9 | 1250 |        0.115 |
|        10 |  347 |        0.133 |
|        11 |   49 |        0.122 |

Inpatient payments by admission year:

``` r
knitr::kable(dbGetQuery(con, "
  SELECT year(admit_dt) AS yr, COUNT(*) AS n_stays,
         ROUND(SUM(clm_pmt_amt)) AS total_pmt,
         ROUND(AVG(clm_pmt_amt)) AS mean_pmt,
         ROUND(median(clm_pmt_amt)) AS median_pmt
  FROM stays GROUP BY year(admit_dt) ORDER BY yr"))
```

|   yr | n_stays | total_pmt | mean_pmt | median_pmt |
|-----:|--------:|----------:|---------:|-----------:|
| 2007 |     224 |   2770000 |    12366 |       8000 |
| 2008 |   27678 | 257732880 |     9312 |       7000 |
| 2009 |   25231 | 244810270 |     9703 |       7000 |
| 2010 |   13572 | 132669330 |     9775 |       7000 |

## 6. Model: GEE logistic regression

``` r
dat <- dbGetQuery(con, "SELECT * FROM analytic")

dat$sex      <- factor(dat$sex, levels = c("Female", "Male"))
dat$race_grp <- factor(dat$race_grp, levels = c("White", "Black", "Hispanic", "Other"))
dat$age10    <- dat$age / 10
dat <- dat[order(dat$desynpuf_id), ]
dat$id_num   <- as.integer(factor(dat$desynpuf_id))

fit <- geeglm(readmit_30d ~ age10 + sex + race_grp + n_chronic + prior_adm_12m +
                los_days + month_idx,
              id = id_num, data = dat, family = binomial, corstr = "exchangeable")

or_table <- tidy(fit, conf.int = TRUE, exponentiate = TRUE)
or_table <- or_table[or_table$term != "(Intercept)", ]
knitr::kable(or_table, digits = 3)
```

| term             | estimate | std.error | statistic | p.value | conf.low | conf.high |
|:-----------------|---------:|----------:|----------:|--------:|---------:|----------:|
| age10            |    1.009 |     0.017 |     0.280 |   0.597 |    0.976 |     1.042 |
| sexMale          |    0.977 |     0.044 |     0.273 |   0.601 |    0.897 |     1.065 |
| race_grpBlack    |    1.138 |     0.067 |     3.785 |   0.052 |    0.999 |     1.297 |
| race_grpHispanic |    1.081 |     0.163 |     0.229 |   0.633 |    0.785 |     1.489 |
| race_grpOther    |    1.038 |     0.118 |     0.101 |   0.750 |    0.824 |     1.309 |
| n_chronic        |    1.152 |     0.009 |   227.404 |   0.000 |    1.131 |     1.173 |
| prior_adm_12m    |    1.030 |     0.021 |     2.105 |   0.147 |    0.990 |     1.073 |
| los_days         |    1.014 |     0.004 |    15.386 |   0.000 |    1.007 |     1.022 |
| month_idx        |    0.950 |     0.004 |   183.295 |   0.000 |    0.943 |     0.957 |

``` r
ggplot(or_table, aes(x = estimate, y = term)) +
  geom_pointrange(aes(xmin = conf.low, xmax = conf.high)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  scale_x_log10() +
  labs(x = "Odds ratio (log scale)", y = NULL,
       title = "30-day readmission: adjusted odds ratios")
```

![](README_files/figure-commonmark/forest-1.png)

Sensitivity check, 2009 discharges only (the claims are fullest in this
period):

``` r
dat09 <- dat[dat$discharge_dt < as.Date("2010-01-01"), ]
fit09 <- geeglm(readmit_30d ~ age10 + sex + race_grp + n_chronic + prior_adm_12m +
                  los_days + month_idx,
                id = id_num, data = dat09, family = binomial, corstr = "exchangeable")
or09 <- tidy(fit09, conf.int = TRUE, exponentiate = TRUE)
knitr::kable(or09[or09$term != "(Intercept)", ], digits = 3)
```

| term             | estimate | std.error | statistic | p.value | conf.low | conf.high |
|:-----------------|---------:|----------:|----------:|--------:|---------:|----------:|
| age10            |    1.010 |     0.019 |     0.296 |   0.587 |    0.973 |     1.049 |
| sexMale          |    0.977 |     0.051 |     0.215 |   0.643 |    0.884 |     1.079 |
| race_grpBlack    |    1.071 |     0.077 |     0.799 |   0.372 |    0.921 |     1.247 |
| race_grpHispanic |    1.058 |     0.196 |     0.083 |   0.774 |    0.720 |     1.554 |
| race_grpOther    |    0.929 |     0.145 |     0.261 |   0.610 |    0.699 |     1.233 |
| n_chronic        |    1.161 |     0.011 |   191.995 |   0.000 |    1.137 |     1.186 |
| prior_adm_12m    |    0.990 |     0.023 |     0.202 |   0.653 |    0.946 |     1.036 |
| los_days         |    1.012 |     0.004 |     7.589 |   0.006 |    1.004 |     1.021 |
| month_idx        |    0.948 |     0.008 |    48.970 |   0.000 |    0.934 |     0.962 |

## 7. Machine learning comparison

Logistic regression and random forests, compared on a held-out test set.
The split is by person, so nobody appears in both the training and test
sets. `n_chronic` is left out because it is the sum of the condition
columns.

``` r
features <- c("age", "sex", "race_grp", "prior_adm_12m", "los_days", "month_idx",
              "alzh", "chf", "ckd", "cancer", "copd", "depression",
              "diabetes", "ihd", "osteoporosis", "ra_oa", "stroke")

set.seed(2026)
ids       <- unique(dat$desynpuf_id)
train_ids <- sample(ids, size = floor(0.7 * length(ids)))
train     <- dat[dat$desynpuf_id %in% train_ids, ]
test      <- dat[!dat$desynpuf_id %in% train_ids, ]

fit_lr <- glm(reformulate(features, response = "readmit_30d"), family = binomial, data = train)
p_lr   <- predict(fit_lr, newdata = test, type = "response")

train_rf <- train[, c(features, "readmit_30d")]
train_rf$readmit_30d <- factor(train_rf$readmit_30d)

fit_rf <- ranger(readmit_30d ~ ., data = train_rf, probability = TRUE,
                 num.trees = 500, importance = "permutation", seed = 2026)
p_rf <- predict(fit_rf, data = test[, features])$predictions[, "1"]

fit_rf2 <- ranger(readmit_30d ~ ., data = train_rf, probability = TRUE,
                  num.trees = 500, min.node.size = 200, mtry = 5, seed = 2026)
p_rf2 <- predict(fit_rf2, data = test[, features])$predictions[, "1"]

roc_lr  <- roc(test$readmit_30d, p_lr,  quiet = TRUE)
roc_rf  <- roc(test$readmit_30d, p_rf,  quiet = TRUE)
roc_rf2 <- roc(test$readmit_30d, p_rf2, quiet = TRUE)

auc_table <- data.frame(
  model = c("Logistic regression", "Random forest (default)", "Random forest (tuned)"),
  auc   = c(auc(roc_lr), auc(roc_rf), auc(roc_rf2)),
  ci_low  = c(ci.auc(roc_lr)[1],  ci.auc(roc_rf)[1],  ci.auc(roc_rf2)[1]),
  ci_high = c(ci.auc(roc_lr)[3],  ci.auc(roc_rf)[3],  ci.auc(roc_rf2)[3]))
knitr::kable(auc_table, digits = 3)
```

| model                   |   auc | ci_low | ci_high |
|:------------------------|------:|-------:|--------:|
| Logistic regression     | 0.642 |  0.622 |   0.663 |
| Random forest (default) | 0.595 |  0.574 |   0.616 |
| Random forest (tuned)   | 0.629 |  0.608 |   0.650 |

DeLong tests comparing each forest with logistic regression:

``` r
roc.test(roc_lr, roc_rf)
```

        DeLong's test for two correlated ROC curves

    data:  roc_lr and roc_rf
    Z = 5.8774, p-value = 4.167e-09
    alternative hypothesis: true difference in AUC is not equal to 0
    95 percent confidence interval:
     0.03157430 0.06316841
    sample estimates:
    AUC of roc1 AUC of roc2 
      0.6420984   0.5947270 

``` r
roc.test(roc_lr, roc_rf2)
```

        DeLong's test for two correlated ROC curves

    data:  roc_lr and roc_rf2
    Z = 2.7106, p-value = 0.006717
    alternative hypothesis: true difference in AUC is not equal to 0
    95 percent confidence interval:
     0.00367057 0.02283950
    sample estimates:
    AUC of roc1 AUC of roc2 
      0.6420984   0.6288433 

Calibration (predicted versus observed risk, by decile):

``` r
cal <- rbind(data.frame(model = "Logistic",      p = p_lr, y = test$readmit_30d),
             data.frame(model = "Random forest", p = p_rf, y = test$readmit_30d))
cal$bin <- ave(cal$p, cal$model, FUN = function(v) dplyr::ntile(v, 10))
cal_summary <- aggregate(cbind(p, y) ~ model + bin, data = cal, FUN = mean)

ggplot(cal_summary, aes(p, y, color = model)) +
  geom_point() + geom_line() + geom_abline(linetype = "dashed") +
  labs(x = "Mean predicted risk", y = "Observed readmission rate")
```

![](README_files/figure-commonmark/calibration-1.png)

## Results

Among 37,757 synthetic inpatient index stays (discharged 2009 to 2010),
6.4% were followed by a readmission within 30 days. In a GEE logistic
model clustered by beneficiary, readmission odds were higher with each
additional chronic condition (OR 1.15, 95% CI 1.13 to 1.17) and longer
length of stay (OR 1.01 per day), and lower with later calendar month
(OR 0.95 per month), a trend that appears to be an artifact of the
synthetic data. A sensitivity analysis restricted to 2009 discharges
gave similar estimates. Associations with race were small and imprecise.
On a held-out, person-level test set, logistic regression (AUC 0.64)
outperformed a default random forest (AUC 0.59) and a tuned forest (AUC
0.63) and was better calibrated.

## Data dictionary

``` r
data_dictionary <- data.frame(
  variable = c(
    "DESYNPUF_ID", "BENE_BIRTH_DT", "BENE_DEATH_DT", "BENE_SEX_IDENT_CD", "BENE_RACE_CD",
    "SP_ALZHDMTA", "SP_CHF", "SP_CHRNKIDN", "SP_CNCR", "SP_COPD", "SP_DEPRESSN",
    "SP_DIABETES", "SP_ISCHMCHT", "SP_OSTEOPRS", "SP_RA_OA", "SP_STRKETIA",
    "CLM_ID", "CLM_ADMSN_DT", "NCH_BENE_DSCHRG_DT", "CLM_THRU_DT", "CLM_PMT_AMT",
    "admit_dt", "discharge_dt", "dod", "next_admit_dt", "readmit_30d", "los_days",
    "month_idx", "prior_adm_12m", "age", "age10", "sex", "race_grp",
    "alzh, chf, ckd, cancer, copd, depression, diabetes, ihd, osteoporosis, ra_oa, stroke",
    "n_chronic", "id_num"),
  source = c(
    rep("Beneficiary summary files", 16),
    rep("Inpatient claims file", 5),
    rep("Derived", 15)),
  description = c(
    "Synthetic beneficiary ID, links all files",
    "Date of birth, YYYYMMDD",
    "Date of death, YYYYMMDD (blank if alive)",
    "Sex, 1 = Male, 2 = Female",
    "Race, 1 = White, 2 = Black, 3 = Others, 5 = Hispanic (altered by CMS for disclosure protection)",
    "Chronic condition: Alzheimer or related disorders, 1 = Yes, 2 = No",
    "Chronic condition: heart failure, 1 = Yes, 2 = No",
    "Chronic condition: chronic kidney disease, 1 = Yes, 2 = No",
    "Chronic condition: cancer, 1 = Yes, 2 = No",
    "Chronic condition: COPD, 1 = Yes, 2 = No",
    "Chronic condition: depression, 1 = Yes, 2 = No",
    "Chronic condition: diabetes, 1 = Yes, 2 = No",
    "Chronic condition: ischemic heart disease, 1 = Yes, 2 = No",
    "Chronic condition: osteoporosis, 1 = Yes, 2 = No",
    "Chronic condition: rheumatoid arthritis or osteoarthritis, 1 = Yes, 2 = No",
    "Chronic condition: stroke or transient ischemic attack, 1 = Yes, 2 = No",
    "Claim ID (random number, unique per claim)",
    "Inpatient admission date, YYYYMMDD",
    "Inpatient discharge date, YYYYMMDD",
    "Claim end date, YYYYMMDD (used to keep one row per duplicated claim)",
    "Medicare payment for the claim in dollars (can be negative, e.g., deductibles)",
    "Admission date as a date",
    "Discharge date as a date",
    "Date of death as a date (from any beneficiary year)",
    "Admission date of the person's next stay",
    "Outcome: 1 = readmitted 1 to 30 days after discharge, 0 = not",
    "Length of stay in days (discharge date minus admission date)",
    "Calendar time: months since 2009-01 at discharge (adjusts for the time trend)",
    "Number of stays in the 365 days before this admission",
    "Age in years at admission",
    "Age in decades (age / 10), used in models",
    "Sex as Female or Male",
    "Race group: White, Black, Hispanic, Other",
    "1/0 indicators from the PRIOR calendar year's beneficiary file (1 = condition present)",
    "Count of the 11 chronic conditions (0 to 11)",
    "Numeric person ID used for GEE clustering"),
  stringsAsFactors = FALSE)
knitr::kable(data_dictionary)
```

| variable | source | description |
|:---|:---|:---|
| DESYNPUF_ID | Beneficiary summary files | Synthetic beneficiary ID, links all files |
| BENE_BIRTH_DT | Beneficiary summary files | Date of birth, YYYYMMDD |
| BENE_DEATH_DT | Beneficiary summary files | Date of death, YYYYMMDD (blank if alive) |
| BENE_SEX_IDENT_CD | Beneficiary summary files | Sex, 1 = Male, 2 = Female |
| BENE_RACE_CD | Beneficiary summary files | Race, 1 = White, 2 = Black, 3 = Others, 5 = Hispanic (altered by CMS for disclosure protection) |
| SP_ALZHDMTA | Beneficiary summary files | Chronic condition: Alzheimer or related disorders, 1 = Yes, 2 = No |
| SP_CHF | Beneficiary summary files | Chronic condition: heart failure, 1 = Yes, 2 = No |
| SP_CHRNKIDN | Beneficiary summary files | Chronic condition: chronic kidney disease, 1 = Yes, 2 = No |
| SP_CNCR | Beneficiary summary files | Chronic condition: cancer, 1 = Yes, 2 = No |
| SP_COPD | Beneficiary summary files | Chronic condition: COPD, 1 = Yes, 2 = No |
| SP_DEPRESSN | Beneficiary summary files | Chronic condition: depression, 1 = Yes, 2 = No |
| SP_DIABETES | Beneficiary summary files | Chronic condition: diabetes, 1 = Yes, 2 = No |
| SP_ISCHMCHT | Beneficiary summary files | Chronic condition: ischemic heart disease, 1 = Yes, 2 = No |
| SP_OSTEOPRS | Beneficiary summary files | Chronic condition: osteoporosis, 1 = Yes, 2 = No |
| SP_RA_OA | Beneficiary summary files | Chronic condition: rheumatoid arthritis or osteoarthritis, 1 = Yes, 2 = No |
| SP_STRKETIA | Beneficiary summary files | Chronic condition: stroke or transient ischemic attack, 1 = Yes, 2 = No |
| CLM_ID | Inpatient claims file | Claim ID (random number, unique per claim) |
| CLM_ADMSN_DT | Inpatient claims file | Inpatient admission date, YYYYMMDD |
| NCH_BENE_DSCHRG_DT | Inpatient claims file | Inpatient discharge date, YYYYMMDD |
| CLM_THRU_DT | Inpatient claims file | Claim end date, YYYYMMDD (used to keep one row per duplicated claim) |
| CLM_PMT_AMT | Inpatient claims file | Medicare payment for the claim in dollars (can be negative, e.g., deductibles) |
| admit_dt | Derived | Admission date as a date |
| discharge_dt | Derived | Discharge date as a date |
| dod | Derived | Date of death as a date (from any beneficiary year) |
| next_admit_dt | Derived | Admission date of the person’s next stay |
| readmit_30d | Derived | Outcome: 1 = readmitted 1 to 30 days after discharge, 0 = not |
| los_days | Derived | Length of stay in days (discharge date minus admission date) |
| month_idx | Derived | Calendar time: months since 2009-01 at discharge (adjusts for the time trend) |
| prior_adm_12m | Derived | Number of stays in the 365 days before this admission |
| age | Derived | Age in years at admission |
| age10 | Derived | Age in decades (age / 10), used in models |
| sex | Derived | Sex as Female or Male |
| race_grp | Derived | Race group: White, Black, Hispanic, Other |
| alzh, chf, ckd, cancer, copd, depression, diabetes, ihd, osteoporosis, ra_oa, stroke | Derived | 1/0 indicators from the PRIOR calendar year’s beneficiary file (1 = condition present) |
| n_chronic | Derived | Count of the 11 chronic conditions (0 to 11) |
| id_num | Derived | Numeric person ID used for GEE clustering |

## Limitations

- **Synthetic data.** CMS notes the synthetic process limits its value
  for conclusions about real beneficiaries.
- **Declining readmission rate over time.** The rate falls steadily
  across the data window, and claims thin out in 2010. Models adjust for
  calendar month, and a 2009-only sensitivity analysis gave similar
  results.
- **Simplified readmission definition.** It does not separate planned
  from unplanned readmissions and handles transfers in a basic way.
- **Race and other variables** were altered by CMS for disclosure
  protection and should not be read as real demographics.
- **Chronic condition flags** were calculated from synthetic claims and
  may not be exactly reproducible.
- **Machine learning** models discriminate only modestly on these data,
  and the comparison demonstrates workflow, not predictive value.

``` r
dbDisconnect(con, shutdown = TRUE)
```
