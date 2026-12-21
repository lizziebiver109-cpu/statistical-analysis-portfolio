# Statistical Analysis Portfolio

Statistical analysis and data management scripts in R, SAS, and SQL for epidemiologic research and biostatistics coursework.

> **Data Privacy Note:** No participant-level data or model outputs from restricted study data are included. Scripts for those projects are shared to demonstrate analytic methods. The claims project uses public, synthetic CMS data, and its results are shown for demonstration only.

## Contents

- [`r-projects/`](./r-projects): R analyses of brain structure, depressive symptoms, and conversion to cognitive impairment in OASIS-3 and HABS-HD (survival analysis, longitudinal modeling, sensitivity analyses).
- [`sas-longitudinal-survival/`](./sas-longitudinal-survival): SAS workflows for longitudinal data analysis and survival modeling from biostatistics coursework (GEE, mixed models, Kaplan-Meier, Cox models, parametric and discrete-time survival).
- [`claims-readmission-sql/`](./claims-readmission-sql): 30-day readmission analysis of CMS synthetic Medicare claims. SQL (DuckDB) builds the cohort and outcome with window functions, R fits a GEE logistic regression, and a person-level train/test split compares logistic regression with random forests. Includes data quality checks, a data dictionary, and documented analytic decisions. A SAS version is planned. Tools: SQL, R (tidyverse, geepack, ranger, pROC), Quarto.

## License

Copyright (c) 2026 Elizabeth Biver. All rights reserved.

This code is shared to demonstrate analytic methods. It is not licensed for reuse, modification, or redistribution without written permission.
