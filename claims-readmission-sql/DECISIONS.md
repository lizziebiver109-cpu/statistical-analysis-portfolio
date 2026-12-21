# Analytic decisions

| Decision | What I did | Why |
|---|---|---|
| Duplicate claims | Kept one row per beneficiary and claim ID (the latest claim end date) | 68 claims appeared more than once |
| Invalid dates | Dropped stays where discharge was before admission or a date was missing | Cannot compute a stay length or follow-up |
| Study window | Index stays are admissions from 2009-01-01 on, discharged by 2010-12-01 | Gives a full 12-month lookback (claims begin in 2008) and 30 days of follow-up; claims thin out after 2009 |
| Readmission | A new admission 1 to 30 days after discharge | Standard 30-day window |
| Transfers and overlaps | Excluded stays followed by an admission on the discharge date or earlier | These are likely continuing care, not new admissions |
| Deaths | Excluded stays followed by death within 30 days of discharge | Readmission cannot be observed |
| Chronic conditions | Taken from the prior calendar year's beneficiary file | Same-year flags can include diagnoses from the readmission, which would inflate the association |
| Calendar time | Adjusted with a month index in every model | The readmission rate falls steadily over the data window |
| Repeated stays | GEE with exchangeable correlation, clustered by person | A person can contribute more than one stay |
| Negative payments | Kept | The CMS codebook notes negatives can be legitimate (for example, deductibles) |
| Race | Used as given, collapsed to White, Black, Hispanic, Other | CMS altered it for disclosure protection, so results are not interpreted as real demographics |
| ML split | Train and test split by person (70/30) | A row-level split would put the same person in both sets |
| ML features | Excluded the chronic condition count (sum of the condition columns) and any post-discharge information | Avoids redundancy and leakage |