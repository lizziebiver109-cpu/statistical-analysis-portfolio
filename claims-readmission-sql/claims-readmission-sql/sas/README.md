# SAS replication

This folder reproduces the cohort construction and the GEE model from the main report using SAS (PROC IMPORT, PROC SQL, DATA steps, PROC GENMOD), and checks that SAS and R give the same answer.

- [`readmission_report.md`](readmission_report.md): the full report, with each step's purpose, SAS code, and output
- `readmission_report.Rmd`: the source, knitted with R Markdown and the SASmarkdown package (requires a local SAS installation)
- `readmission.sas`: the same program as a single SAS script, runnable without R

## Results: R compared with SAS

| Check | R | SAS |
|---|---|---|
| Index stays | 37,757 | 37,757 |
| Readmitted within 30 days | 6.4% (2,413) | 6.4% (2,413) |

Adjusted odds ratios from the GEE model (95% CI):

| Term | R | SAS |
|---|---|---|
| Age (per decade) | 1.01 (0.98 to 1.04) | 1.01 (0.98 to 1.04) |
| Male vs female | 0.98 (0.90 to 1.07) | 0.98 (0.90 to 1.07) |
| Black vs White | 1.14 (1.00 to 1.30) | 1.14 (1.00 to 1.30) |
| Hispanic vs White | 1.08 (0.79 to 1.49) | 1.08 (0.79 to 1.49) |
| Other vs White | 1.04 (0.82 to 1.31) | 1.04 (0.82 to 1.31) |
| Chronic conditions (per condition) | 1.15 (1.13 to 1.17) | 1.15 (1.13 to 1.17) |
| Prior admissions (12 months) | 1.03 (0.99 to 1.07) | 1.03 (0.99 to 1.07) |
| Length of stay (per day) | 1.01 (1.01 to 1.02) | 1.01 (1.01 to 1.02) |
| Calendar month | 0.95 (0.94 to 0.96) | 0.95 (0.94 to 0.96) |

The two programs agree to two decimal places for every estimate.

## Notes

- The data are CMS DE-SynPUF Sample 1, which are synthetic and do not describe real beneficiaries. They are not included in this repository.
- The 37,757 index stays come from 27,867 beneficiaries (up to 10 stays each). The model uses PROC GENMOD with an exchangeable working correlation (estimated at 0.048), clustered by beneficiary.
- Small differences in the third decimal are expected, because R and SAS compute GEE standard errors slightly differently.
- This version does not include the machine learning comparison, which is in the R report.
