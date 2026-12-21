/* ===================================================================
   30-day readmission, CMS DE-SynPUF Sample 1 (SAS version)
   Plain SAS program: run it from top to bottom. 
   Results appear in the SAS Results window. 
   No personal path is written in this file.
   =================================================================== */

/* ---- Find the folder with the four CMS CSV files ----
   The program looks in the usual OneDrive/Desktop locations and uses the first one that exists.
   If data is somewhere else, replace the next line with:  %let rawdir = C:\your\folder;  */
%global rawdir;
%macro findraw;
  %local c1 c2 c3 i;
  %let c1 = %sysget(OneDriveConsumer)\Desktop\CMS\claims-readmission-sql\data\raw;
  %let c2 = %sysget(OneDrive)\Desktop\CMS\claims-readmission-sql\data\raw;
  %let c3 = %sysget(USERPROFILE)\Desktop\CMS\claims-readmission-sql\data\raw;
  %do i = 1 %to 3;
    %if %sysfunc(fileexist(&&c&i.)) %then %do;
      %let rawdir = &&c&i.;
      %return;
    %end;
  %end;
  %put ERROR: Could not find the CMS CSV files. Set rawdir by hand (see the comment above).;
%mend findraw;
%findraw

/* STEP 1. IMPORT THE DATA
   Purpose: Read the CMS CSV files (three years of beneficiary data plus inpatient claims) 
   and stack the beneficiary years into one table. */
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

/* STEP 2. DATA QUALITY CHECKS
   Purpose: Count claims, missing or impossible dates, and duplicated claim IDs 
   before using the data. */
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

/* STEP 3. BUILD ONE ROW PER HOSPITAL STAY
   Purpose: Find the death date for each person, keep valid stays, remove duplicate claims, 
   and attach the date of the next admission for each person. */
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

/* Sort the stays for each person by date and attach the next admission date 
   (like LEAD in SQL) */
proc sort data=stays; by DESYNPUF_ID admit_dt discharge_dt; run;

data stays_next;
  merge stays
        stays(firstobs=2 keep=DESYNPUF_ID admit_dt
              rename=(DESYNPUF_ID=next_id admit_dt=next_admit_dt));
  if DESYNPUF_ID ne next_id then next_admit_dt = .;
  format next_admit_dt date9.;
run;

/* STEP 4. DEFINE INDEX STAYS AND THE 30-DAY READMISSION OUTCOME
   Purpose: Keep stays admitted from 2009 with 30 days of follow-up, drop transfers and deaths, 
   flag a new admission 1 to 30 days after discharge, and count prior admissions in the last 12 months. */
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

/* STEP 5. BUILD THE ANALYSIS TABLE
   Purpose: Add age, sex, race, length of stay, calendar month, and the chronic conditions 
   recorded in the PRIOR year, so they cannot come from the readmission itself. */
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

/* STEP 6. COHORT CHECK
   Purpose: Confirm the final number of stays and the overall 30-day readmission rate. */
proc sql;
  select count(*) as n_stays label="Index stays",
         mean(readmit_30d) as readmit_rate format=percent8.1 label="Readmitted within 30 days"
  from analytic;
quit;

/* STEP 7. MODEL: GEE LOGISTIC REGRESSION
   Purpose: Estimate how each factor relates to 30-day readmission, accounting for repeated stays 
   by the same person, then convert the estimates to odds ratios with 95% confidence intervals. */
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
