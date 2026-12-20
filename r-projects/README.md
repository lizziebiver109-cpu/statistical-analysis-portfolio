# R Projects

Applied statistical modeling and epidemiologic data management workflows written in R.

> **Data Privacy Note:** Raw cohort datasets and model outputs are excluded in accordance with OASIS-3 and HABS-HD data use agreements. Scripts demonstrate data cleaning, harmonization, modeling, and survival analysis workflows.

## Projects

| Script | Statistical Methods | Description |
| :--- | :--- | :--- |
| [`OASIS3_volume_depression_conversion.R`](./OASIS3_volume_depression_conversion.R) | Cox Proportional Hazards (`survival`), Inverse-Probability-Weighted GEE (`geepack`), Growth Mixture Models (`lcmm`), Fine-Gray Competing Risks, Interval-Censored Weibull Models (`icenReg`), Additive Interaction / RERI (`interactionR`, `timereg`), Decision Curves (`dcurves`), Benjamini-Hochberg Correction, `gtsummary` / `ggplot2` | In OASIS-3, tests whether baseline entorhinal and amygdala volume and depressive symptoms (GDS) predict conversion to cognitive impairment (CDR ≥ 0.5) and MMSE decline. Includes missing-data modeling (IPW), latent MMSE and GDS trajectory classes, joint effects of low volume and symptoms on the additive and multiplicative scales, landmark and time-varying depression analyses, and sensitivity analyses. |
| [`atrophy_oasis3_acc_ofc_conversion.R`](./atrophy_oasis3_acc_ofc_conversion.R) | Landmark Cox Models (`survival`), Proportional-Hazards Diagnostics, Bootstrap Confidence Intervals, Linear Mixed-Effects (`lme4`), Optimism-Corrected C-index, Decision Curves (`dcurves`), Bonferroni / Benjamini-Hochberg Correction | In OASIS-3, derives regional atrophy rates from longitudinal FreeSurfer volumes (head-size adjusted) and tests whether faster atrophy of the rostral anterior cingulate and medial orbitofrontal cortex predicts conversion beyond baseline volume, medial temporal and global atrophy, and depressive symptoms. Includes head-size, scanner, lag, and region-set sensitivity analyses. |
| [`habs_hd_structure_depression_conversion.R`](./habs_hd_structure_depression_conversion.R) | Discrete-Time Hazard Models (complementary log-log GLM), Multiplicative and Additive Interaction (RERI), Natural Splines, Likelihood-Ratio Tests, Cross-Validated AUC, Benjamini-Hochberg Correction | In HABS-HD, harmonizes visit-level data and tests whether baseline regional brain volume and thickness predict conversion to MCI or dementia, whether depressive symptoms (GDS-30) modify these associations, and whether regional measures improve prediction. Reports counts only; small cells are suppressed. |
| [`habs_hd_oasis3_pooled.R`](./habs_hd_oasis3_pooled.R) | Discrete-Time Hazard Models, Pooled Cohort Analysis with Cohort Heterogeneity Tests, Benjamini-Hochberg Correction | Harmonizes HABS-HD and OASIS-3 (outcome, depressive-symptom, and brain-measure definitions) and repeats the conversion and effect-modification analyses in the pooled sample. |

## Data access
No participant-level data are included, and none may be added to this repository.
- **OASIS-3:** available from NITRC / XNAT after agreeing to the OASIS data use terms.
- **HABS-HD:** available through the HABS-HD data center under its data use agreement.

## How to run
1. Install R and RStudio, and obtain the data you are approved to use.
2. For the OASIS-3 and HABS-HD scripts: copy `config_example.R` to `config.R` in the same folder as the scripts and set the data folder paths. `config.R` is listed in `.gitignore` and is never committed. 
3. Open a script in RStudio, choose Session > Set Working Directory > To Source File Location, and run it from top to bottom (Ctrl+Shift+Enter). Missing packages are installed on first run. The random seed is 2026.

Scripts print tables to the console and write figures and CSV files to the working folder. Those outputs are not included.

## Acknowledgments
- **OASIS-3.** Data were provided in part by OASIS-3: Longitudinal Multimodal Neuroimaging (principal investigators T. Benzinger, D. Marcus, and J. Morris), with NIH support from P30 AG066444, P50 AG00561, P30 NS09857781, P01 AG026276, P01 AG003991, R01 AG043434, UL1 TR000448, and R01 EB009352. LaMontagne PJ, et al. (2019). OASIS-3: Longitudinal Neuroimaging, Clinical, and Cognitive Dataset for Normal Aging and Alzheimer Disease. medRxiv. doi:10.1101/2019.12.13.19014902
- **HABS-HD.** The Health and Aging Brain Study: Health Disparities (HABS-HD) is supported by the National Institute on Aging of the National Institutes of Health under award numbers R01AG054073, R01AG058533, R01AG070862, P41EB015922, and U19AG078109. The authors are solely responsible for the content, which does not necessarily reflect the official views of the National Institutes of Health.

## License
Copyright (c) 2026 Elizabeth Biver. All rights reserved.
This code is shared to demonstrate analytic methods. It is not licensed for reuse, modification, or redistribution without written permission.
