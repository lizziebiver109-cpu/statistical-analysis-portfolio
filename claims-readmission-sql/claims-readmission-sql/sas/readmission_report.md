30-Day Readmission in CMS Synthetic Medicare Claims: SAS Version
================

This report runs SAS on the CMS DE-SynPUF Sample 1 synthetic claims.
Each step shows its purpose, the SAS code, and the output. The data are
synthetic, so the results demonstrate a method and do not describe real
beneficiaries. The same cohort rules and model are used in the R/SQL
report in this repository.

## Step 1. Import the data

Read the four CMS CSV files (three years of beneficiary data plus
inpatient claims) and stack the beneficiary years into one table.

``` sas
%macro imp(file, out);
  proc import datafile="&rawdir.\&file." out=&out. dbms=csv replace;
    guessingrows=3000;
  run;
%mend imp;

%imp(DE1_0_2008_Beneficiary_Summary_File_Sample_1.csv, bene08);
%imp(DE1_0_2009_Beneficiary_Summary_File_Sample_1.csv, bene09);
%imp(DE1_0_2010_Beneficiary_Summary_File_Sample_1.csv, bene10);
%imp(DE1_0_2008_to_2010_Inpatient_Claims_Sample_1.csv, inpatient);

data bene;
  set bene08(in=a) bene09(in=b) bene10(in=c);
  bene_year = 2007 + a*1 + b*2 + c*3;      /* 2008, 2009, 2010 */
run;
```

## Step 2. Data quality checks

Count claims, missing or impossible dates, and duplicated claim IDs
before using the data.

``` sas
proc sql;
  create table qc1 as
  select count(*) as claims,
         sum(CLM_ADMSN_DT is null) as missing_admit,
         sum(NCH_BENE_DSCHRG_DT is null) as missing_discharge,
         sum(NCH_BENE_DSCHRG_DT < CLM_ADMSN_DT) as discharge_before_admit
  from inpatient;

  create table qc2 as
  select count(*) as duplicated_claims from
    (select DESYNPUF_ID, CLM_ID from inpatient
     group by DESYNPUF_ID, CLM_ID having count(*) > 1);
quit;

proc print data=qc1 noobs; run;
proc print data=qc2 noobs; run;
```

                                                           discharge_
                                  missing_     missing_      before_
                        claims      admit     discharge       admit

                         66773        0           0             0    
     
                                                                                         
     
                                         duplicated_
                                            claims

                                              68    

## Step 3. Build one row per hospital stay

Find the death date for each person, keep valid stays, remove duplicate
claims, and attach the date of the next admission for each person.

``` sas
/* Death date for each person (used to exclude people who die during follow-up) */
proc sql;
  create table death as
  select DESYNPUF_ID,
         max(input(cats(BENE_DEATH_DT), yymmdd8.)) as dod format=date9.
  from bene
  where BENE_DEATH_DT is not null
  group by DESYNPUF_ID;
quit;

/* Keep stays with valid admission and discharge dates, converted to SAS dates */
data stays0;
  set inpatient;
  where CLM_ADMSN_DT is not null and NCH_BENE_DSCHRG_DT is not null
        and NCH_BENE_DSCHRG_DT >= CLM_ADMSN_DT;
  admit_dt     = input(cats(CLM_ADMSN_DT), yymmdd8.);
  discharge_dt = input(cats(NCH_BENE_DSCHRG_DT), yymmdd8.);
  format admit_dt discharge_dt date9.;
  keep DESYNPUF_ID CLM_ID CLM_THRU_DT admit_dt discharge_dt CLM_PMT_AMT;
run;

/* Keep one row per claim (the one with the latest claim end date) */
proc sort data=stays0; by DESYNPUF_ID CLM_ID descending CLM_THRU_DT; run;

data stays;
  set stays0;
  by DESYNPUF_ID CLM_ID;
  if first.CLM_ID;                       /* keep latest claim end date */
run;

/* Sort the stays for each person by date and attach the next admission date (like LEAD in SQL) */
proc sort data=stays; by DESYNPUF_ID admit_dt discharge_dt; run;

data stays_next;
  merge stays
        stays(firstobs=2 keep=DESYNPUF_ID admit_dt
              rename=(DESYNPUF_ID=next_id admit_dt=next_admit_dt));
  if DESYNPUF_ID ne next_id then next_admit_dt = .;
  format next_admit_dt date9.;
run;
```

## Step 4. Define index stays and the 30-day readmission outcome

Keep stays admitted from 2009 with 30 days of follow-up, drop transfers
and deaths, flag a new admission 1 to 30 days after discharge, and count
prior admissions in the last 12 months.

``` sas
proc sql;
  create table index_stays as
  select s.*, d.dod,
         case when s.next_admit_dt is not null
               and (s.next_admit_dt - s.discharge_dt) between 1 and 30
              then 1 else 0 end as readmit_30d
  from stays_next s
  left join death d on s.DESYNPUF_ID = d.DESYNPUF_ID
  where s.admit_dt >= '01JAN2009'd
    and s.discharge_dt <= '01DEC2010'd
    and not (s.next_admit_dt is not null and (s.next_admit_dt - s.discharge_dt) <= 0)
    and (d.dod is null or d.dod > s.discharge_dt + 30);

  create table prior as
  select a.DESYNPUF_ID, a.CLM_ID, count(b.CLM_ID) as prior_adm_12m
  from index_stays a
  left join stays b
    on a.DESYNPUF_ID = b.DESYNPUF_ID
   and b.admit_dt < a.admit_dt
   and b.admit_dt >= a.admit_dt - 365
  group by a.DESYNPUF_ID, a.CLM_ID;
quit;
```

## Step 5. Build the analysis table

Add age, sex, race, length of stay, calendar month, and the chronic
conditions recorded in the PRIOR year, so they cannot come from the
readmission itself.

``` sas
proc sql;
  create table analytic0 as
  select i.DESYNPUF_ID, i.CLM_ID, i.admit_dt, i.discharge_dt,
         (i.discharge_dt - i.admit_dt) as los_days,
         intck('month', '01JAN2009'd, i.discharge_dt) as month_idx,
         i.readmit_30d, p.prior_adm_12m,
         intck('year', input(cats(b.BENE_BIRTH_DT), yymmdd8.), i.admit_dt) as age,
         case b.BENE_SEX_IDENT_CD when 1 then 'Male' when 2 then 'Female' end as sex length=6,
         case b.BENE_RACE_CD when 1 then 'White' when 2 then 'Black'
                             when 5 then 'Hispanic' else 'Other' end as race_grp length=8,
         (b.SP_ALZHDMTA = 1) as alzh,
         (b.SP_CHF      = 1) as chf,
         (b.SP_CHRNKIDN = 1) as ckd,
         (b.SP_CNCR     = 1) as cancer,
         (b.SP_COPD     = 1) as copd,
         (b.SP_DEPRESSN = 1) as depression,
         (b.SP_DIABETES = 1) as diabetes,
         (b.SP_ISCHMCHT = 1) as ihd,
         (b.SP_OSTEOPRS = 1) as osteoporosis,
         (b.SP_RA_OA    = 1) as ra_oa,
         (b.SP_STRKETIA = 1) as stroke
  from index_stays i
  inner join bene b
     on b.DESYNPUF_ID = i.DESYNPUF_ID and b.bene_year = year(i.admit_dt) - 1
  inner join prior p
     on p.DESYNPUF_ID = i.DESYNPUF_ID and p.CLM_ID = i.CLM_ID;
quit;

data analytic;
  set analytic0;
  n_chronic = sum(alzh, chf, ckd, cancer, copd, depression, diabetes, ihd,
                  osteoporosis, ra_oa, stroke);
  age10 = age / 10;
run;

proc sort data=analytic; by DESYNPUF_ID; run;
```

## Step 6. Cohort check

Confirm the final number of stays and the overall 30-day readmission
rate.

``` sas
proc sql;
  select count(*) as n_stays label="Index stays",
         mean(readmit_30d) as readmit_rate format=percent8.1 label="Readmitted within 30 days"
  from analytic;
quit;
```

                                              Readmitted
                                       Index      within
                                       stays     30 days
                                    --------------------
                                       37757       6.4% 

## Step 7. Model: GEE logistic regression

Estimate how each factor relates to 30-day readmission, accounting for
repeated stays by the same person, then convert the estimates to odds
ratios with 95% confidence intervals.

``` sas
/* Fit the model (exchangeable correlation within person) and save the estimates */
ods output GEEEmpPEst=gee_est;
proc genmod data=analytic descending;
  class DESYNPUF_ID sex(ref="Female") race_grp(ref="White") / param=ref;
  model readmit_30d = age10 sex race_grp n_chronic prior_adm_12m los_days month_idx
        / dist=binomial link=logit;
  repeated subject=DESYNPUF_ID / type=exch;
run;

/* Convert the estimates to odds ratios and confidence limits */
data gee_or;
  set gee_est;
  OR  = exp(Estimate);
  LCL = exp(LowerCL);
  UCL = exp(UpperCL);
run;

/* Print the odds ratio table */
proc print data=gee_or noobs label;
  var Parm Level1 OR LCL UCL ProbZ;
  label Parm="Term" Level1="Level" OR="Odds ratio" LCL="Lower 95% CI"
        UCL="Upper 95% CI" ProbZ="P-value";
  format OR LCL UCL 6.3 ProbZ 6.4;
run;
```

                                    The GENMOD Procedure

                                      Model Information

                             Data Set              PROJ.ANALYTIC
                             Distribution               Binomial
                             Link Function                 Logit
                             Dependent Variable      readmit_30d

                           Number of Observations Read       37757
                           Number of Observations Used       37757
                           Number of Events                   2413
                           Number of Trials                  37757

                                  Class Level Information
     
                         Class        Value        Design Variables

                         sex          Female        0              
                                      Male          1              

                         race_grp     Black         1      0      0
                                      Hispanic      0      1      0
                                      Other         0      0      1
                                      White         0      0      0

                                       Response Profile
     
                               Ordered    readmit_        Total
                                 Value    30d         Frequency

                                     1    1                2413
                                     2    0               35344

    PROC GENMOD is modeling the probability that readmit_30d='1'.

                                    Parameter Information
     
                      Parameter       Effect           sex     race_grp

                      Prm1            Intercept                        
                      Prm2            age10                            
                      Prm3            sex              Male            
                      Prm4            race_grp                 Black   
                      Prm5            race_grp                 Hispanic
                      Prm6            race_grp                 Other   
                      Prm7            n_chronic                        
                      Prm8            prior_adm_12m                    
                      Prm9            los_days                         
                      Prm10           month_idx                        

         Algorithm converged.                                                       

                                   GEE Model Information

                 Correlation Structure                         Exchangeable
                 Subject Effect                  DESYNPUF_ID (27867 levels)
                 Number of Clusters                                   27867
                 Correlation Matrix Dimension                            10
                 Maximum Cluster Size                                    10
                 Minimum Cluster Size                                     1

         Algorithm converged.                                                       

                                    Exchangeable Working
                                         Correlation

                                 Correlation    0.0477070907

                                      GEE Fit Criteria

                                    QIC        17351.0864
                                    QICu       17351.2328

                             Analysis Of GEE Parameter Estimates
                             Empirical Standard Error Estimates
     
                                         Standard   95% Confidence
         Parameter              Estimate    Error       Limits            Z Pr > |Z|

         Intercept               -3.1383   0.1384  -3.4097  -2.8670  -22.67   <.0001
         age10                    0.0088   0.0167  -0.0239   0.0415    0.53   0.5967
         sex           Male      -0.0229   0.0438  -0.1088   0.0630   -0.52   0.6013
         race_grp      Black      0.1295   0.0666  -0.0010   0.2600    1.95   0.0517
         race_grp      Hispanic   0.0780   0.1632  -0.2418   0.3978    0.48   0.6326
         race_grp      Other      0.0377   0.1182  -0.1941   0.2694    0.32   0.7501
         n_chronic                0.1412   0.0094   0.1229   0.1596   15.08   <.0001
         prior_adm_12m            0.0296   0.0205  -0.0106   0.0699    1.44   0.1490
         los_days                 0.0144   0.0037   0.0072   0.0216    3.92   <.0001
         month_idx               -0.0517   0.0038  -0.0592  -0.0442  -13.54   <.0001
     
                                                                                         
     
                                            Odds    Lower     Upper
             Term             Level        ratio    95% CI    95% CI    P-value

             Intercept                     0.043     0.033     0.057    0.0000 
             age10                         1.009     0.976     1.042    0.5967 
             sex              Male         0.977     0.897     1.065    0.6013 
             race_grp         Black        1.138     0.999     1.297    0.0517 
             race_grp         Hispanic     1.081     0.785     1.489    0.6326 
             race_grp         Other        1.038     0.824     1.309    0.7501 
             n_chronic                     1.152     1.131     1.173    0.0000 
             prior_adm_12m                 1.030     0.989     1.072    0.1490 
             los_days                      1.014     1.007     1.022    0.0001 
             month_idx                     0.950     0.943     0.957    0.0000 
