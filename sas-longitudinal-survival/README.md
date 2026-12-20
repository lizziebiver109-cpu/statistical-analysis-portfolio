# SAS Longitudinal & Survival Analyses

Applied longitudinal data analysis and survival modeling workflows written in SAS.

> **Data Privacy Note:** Raw course and cohort datasets are excluded to respect data use guidelines. Model output, tables, and plots are also not included; only the scrubbed SAS code is shared.

## Projects

| Script | Statistical Methods | Description |
| :--- | :--- | :--- |
| [`gee_longitudinal_vasomotor_symptoms.sas`](./gee_longitudinal_vasomotor_symptoms.sas) | `PROC GENMOD`, GEE (Unstructured, AR(1), Independent), Odds Ratios, Multivariate Wald Tests | Compares working correlation structures for repeated binary outcomes (vasomotor symptoms) across longitudinal visits, adjusting for BMI, age, and race. |
| [`mixed_models_sbp_covariance.sas`](./mixed_models_sbp_covariance.sas) | `PROC MIXED`, Random Intercepts ($G$ matrix), Compound Symmetry, AR(1) Residual Decay ($R$ matrix), Kenward-Roger DDFM | Evaluates longitudinal systolic blood pressure trajectories across menopausal status and covariates under competing within-subject covariance structures. |
| [`kaplan_meier_survival_leukemia.sas`](./kaplan_meier_survival_leukemia.sas) | `PROC LIFETEST`, Kaplan-Meier Estimator, Log-Log CIs, Log-Rank & Fleming-Harrington Tests | Estimates relapse-free survival in a pediatric leukemia clinical trial (Drug B vs. Placebo), including stratified analyses by baseline remission status. |
| [`cox_ph_heart_transplant_diagnostics.sas`](./cox_ph_heart_transplant_diagnostics.sas) | `PROC PHREG`, Effect Modification (`HAZARDRATIO`), Martingale & Schoenfeld Residuals, `PROC LOESS`, Supremum Tests (`ASSESS`) | Models post-transplant survival, tests age-by-surgery interaction, and evaluates covariate functional form and proportional hazards assumptions. |
| [`parametric_discrete_survival_models.sas`](./parametric_discrete_survival_models.sas) | `PROC PHREG` (Time-Dependent Covariates), `PROC LIFEREG` (Exponential & Weibull), `PROC LOGISTIC` (Logit & Cloglog Links) | Contrasts time-varying transplant exposure, parametric hazard distributions, and person-period discrete-time hazard models for incident diabetes. |

## How to run
Each script starts with `%LET proj_dir = path/to/your/data;`. Set this to the folder that holds your copy of the datasets, then run the script in SAS. The scripts also write a PDF report of their output to that folder.
