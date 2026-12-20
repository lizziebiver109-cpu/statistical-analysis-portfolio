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

/* Start PDF export and enable ODS graphics for Kaplan-Meier plots */
ODS GRAPHICS ON;
ODS PDF FILE="&proj_dir.\kaplan_meier_survival_leukemia.pdf" STYLE=JOURNAL;

/* =========================================================================
   STEP 1: LOAD THE DATA
   ========================================================================= */
%show_and_run(%NRSTR(
LIBNAME EPIDEM2 "&proj_dir.";

DATA LEUK;
   SET EPIDEM2.LEUK_2026;
RUN;
))

/* =========================================================================
   STEP 2: FORMATS AND LABELS
   ========================================================================= */
%show_and_run(%NRSTR(
PROC FORMAT;
   VALUE trtf  0 = 'Placebo'
               1 = 'Drug B';
   VALUE remf  1 = 'Partial remission'
               2 = 'Complete remission';
RUN;

DATA LEUK;
   SET LEUK;
   FORMAT treatment trtf. remission remf.;
   LABEL time      = 'Days from randomization to relapse or censoring'
         status    = 'Relapse (1) or censored (0)'
         treatment = 'Treatment arm'
         remission = 'Remission status';
RUN;
))

/* =========================================================================
   STEP 3: DATA CHECKS & DESCRIPTIVE DISTRIBUTIONS
   (PROC PRINT omitted to keep row-level records out of public output)
   ========================================================================= */
%show_and_run(%NRSTR(
PROC CONTENTS DATA=LEUK;
RUN;

PROC FREQ DATA=LEUK;
   TABLE status treatment remission treatment*remission;
RUN;

PROC UNIVARIATE DATA=LEUK;
   VAR time;
   HISTOGRAM;
RUN;

PROC UNIVARIATE DATA=LEUK;
   CLASS status;
   VAR time;
   HISTOGRAM;
RUN;
))

/* =========================================================================
   STEP 4: OVERALL KAPLAN-MEIER ESTIMATOR (ALL 42 PARTICIPANTS)
   ========================================================================= */
%show_and_run(%NRSTR(
PROC LIFETEST DATA=LEUK;
   TIME time*status(0);
RUN;
))

/* =========================================================================
   PART A–D: KM CURVES, QUARTILES, AND LOG-RANK TEST BY TREATMENT ARM
   ========================================================================= */
%show_and_run(%NRSTR(
PROC LIFETEST DATA=LEUK PLOTS=S(TEST ATRISK);
   TIME time*status(0);
   STRATA treatment;
RUN;
))

/* Optional: KM curves with pointwise 95% CI, equal precision bands, & all tests */
%show_and_run(%NRSTR(
PROC LIFETEST DATA=LEUK PLOTS=S(NOCENSOR ATRISK CL);
   TIME time*status(0);
   STRATA treatment;
RUN;

PROC LIFETEST DATA=LEUK PLOTS=S(CB=EP);
   TIME time*status(0);
   STRATA treatment;
RUN;

PROC LIFETEST DATA=LEUK PLOTS=S(TEST);
   TIME time*status(0);
   STRATA treatment / TEST = all fleming(0,1);
RUN;
))

/* =========================================================================
   PART E: STRATIFIED KM CURVES AND LOG-RANK TEST BY REMISSION STATUS
   ========================================================================= */
%show_and_run(%NRSTR(
PROC LIFETEST DATA=LEUK PLOTS=S(TEST);
   TIME time*status(0);
   STRATA remission / GROUP = treatment;
RUN;
))

/* Optional: Separate treatment curves within each remission stratum & remission test */
%show_and_run(%NRSTR(
PROC SORT DATA=LEUK;
   BY remission;
RUN;

PROC LIFETEST DATA=LEUK PLOTS=S(TEST ATRISK);
   BY remission;
   TIME time*status(0);
   STRATA treatment;
RUN;

PROC LIFETEST DATA=LEUK PLOTS=S(TEST);
   TIME time*status(0);
   STRATA remission;
RUN;
))

/* Close PDF export and turn off graphics */
ODS PDF CLOSE;
ODS GRAPHICS OFF;
