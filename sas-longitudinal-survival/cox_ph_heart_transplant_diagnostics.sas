/* Define your local folder path in one place */
%LET proj_dir = path/to/your/data;
/* Enable ODS escape character for inline styling */
ODS ESCAPECHAR='^';

/* Helper macro: prints the scrubbed code block, then executes it */
%MACRO show_and_run(code);
    %LOCAL unquoted clean_code;
    %LET unquoted = %UNQUOTE(&code);
    %LET clean_code = %SYSFUNC(TRANWRD(%SUPERQ(unquoted), &proj_dir, path/to/data));
    ODS PDF TEXT="^S={font_face=Courier font_size=8.5pt background=#F4F4F4 color=#111111}%SUPERQ(clean_code)";
    &unquoted
%MEND show_and_run;

/* Start PDF export and enable ODS graphics for LOESS and ASSESS diagnostic plots */
ODS GRAPHICS ON;
ODS PDF FILE="&proj_dir.\cox_ph_heart_transplant_diagnostics.pdf" STYLE=JOURNAL;

/* =========================================================================
   STEP 1: LOAD THE DATA & CHECK CATEGORICAL DISTRIBUTIONS
   (PROC PRINT omitted to keep individual-level records out of public PDF)
   ========================================================================= */
%show_and_run(%NRSTR(
LIBNAME EPIDEM2 "&proj_dir.";

DATA STAN;
   SET EPIDEM2.STAN;
RUN;

PROC FREQ DATA=STAN;
   TABLE dead trans surg;
RUN;
))

/* =========================================================================
   PART (a): UNIVARIATE COX MODEL - EFFECT OF TRANSPLANTATION (TIME = SURV1)
   ========================================================================= */
%show_and_run(%NRSTR(
PROC PHREG DATA=STAN;
   CLASS trans / DESC;
   MODEL surv1*dead(0) = trans;
RUN;
))

/* =========================================================================
   PART (b): MULTIVARIABLE COX MODEL AMONG TRANSPLANTED PATIENTS (TIME = SURV2)
   ========================================================================= */
%show_and_run(%NRSTR(
PROC PHREG DATA=STAN (WHERE=(trans=1));
   CLASS surg / DESC;
   MODEL surv2*dead(0) = agetrans wait surg;
RUN;
))

/* =========================================================================
   PART (c): INTERACTION BETWEEN AGE AT TRANSPLANT & PRIOR SURGERY HISTORY
   ========================================================================= */
%show_and_run(%NRSTR(
PROC PHREG DATA=STAN (WHERE=(trans=1));
   CLASS surg / DESC;
   MODEL surv2*dead(0) = agetrans|surg wait;
   HAZARDRATIO 'Effect of 1-year increase in age at transplantation by surgery history' agetrans / AT(surg=ALL);
RUN;
))

/* =========================================================================
   PART (d): FUNCTIONAL FORM OF AGETRANS (MARTINGALE RESIDUALS & SUPREMUM TEST)
   ========================================================================= */
%show_and_run(%NRSTR(
/* (i) Smoothed martingale residuals by AGETRANS */
PROC PHREG DATA=STAN (WHERE=(trans=1));
   CLASS surg / DESC;
   MODEL surv2*dead(0) = agetrans wait surg;
   OUTPUT OUT=residuals RESMART=martingale;
RUN;

PROC LOESS DATA=residuals PLOTS=ResidualsBySmooth(smooth);
   MODEL MARTINGALE = agetrans / SMOOTH=0.2 0.4 0.6 0.8;
RUN;

/* (ii) Cumulative martingale residuals and supremum test */
PROC PHREG DATA=STAN (WHERE=(trans=1));
   CLASS surg / DESC;
   MODEL surv2*dead(0) = agetrans wait surg;
   ASSESS VAR=(agetrans) / RESAMPLE;
RUN;
))

/* =========================================================================
   PART (e): PROPORTIONAL HAZARDS ASSUMPTION DIAGNOSTICS
   ========================================================================= */
%show_and_run(%NRSTR(
/* (i) Smoothed Schoenfeld residuals for each predictor */
PROC PHREG DATA=STAN (WHERE=(trans=1));
   CLASS surg / DESC;
   MODEL surv2*dead(0) = agetrans wait surg;
   OUTPUT OUT=schoen RESSCH=schagetrans schwait schsurg;
RUN;

DATA schoen;
   SET schoen;
   logtime = log(surv2);
RUN;

PROC LOESS DATA=schoen;
   MODEL schagetrans = surv2 / SMOOTH=(0.2 0.4 0.6 0.8);
RUN;
PROC LOESS DATA=schoen;
   MODEL schagetrans = logtime / SMOOTH=(0.2 0.4 0.6 0.8);
RUN;

PROC LOESS DATA=schoen;
   MODEL schwait = surv2 / SMOOTH=(0.2 0.4 0.6 0.8);
RUN;
PROC LOESS DATA=schoen;
   MODEL schwait = logtime / SMOOTH=(0.2 0.4 0.6 0.8);
RUN;

PROC LOESS DATA=schoen;
   MODEL schsurg = surv2 / SMOOTH=(0.2 0.4 0.6 0.8);
RUN;
PROC LOESS DATA=schoen;
   MODEL schsurg = logtime / SMOOTH=(0.2 0.4 0.6 0.8);
RUN;
))

%show_and_run(%NRSTR(
/* (ii) Standardized score processes and supremum test */
PROC PHREG DATA=STAN (WHERE=(trans=1));
   CLASS surg / DESC;
   MODEL surv2*dead(0) = agetrans wait surg;
   ASSESS VAR=(agetrans wait) ph / RESAMPLE;
RUN;

/* (iii) Time-dependent interactions between each predictor and SURV2 */
PROC PHREG DATA=STAN (WHERE=(trans=1));
   MODEL surv2*dead(0) = agetrans wait surg agetime waittime surgtime;
   agetime = agetrans*surv2;
   waittime = wait*surv2;
   surgtime = surg*surv2;
RUN;
))

/* Close PDF export and turn off graphics */
ODS PDF CLOSE;
ODS GRAPHICS OFF;
