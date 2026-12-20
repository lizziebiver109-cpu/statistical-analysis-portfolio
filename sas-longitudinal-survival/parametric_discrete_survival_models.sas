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

/* Start PDF export and enable ODS graphics for PROBPLOT diagnostic charts */
ODS GRAPHICS ON;
ODS PDF FILE="&proj_dir.\parametric_discrete_survival_models.pdf" STYLE=JOURNAL;

/* =========================================================================
   SETUP: ESTABLISH LIBRARY
   ========================================================================= */
%show_and_run(%NRSTR(
LIBNAME hw "&proj_dir.";
))

/* =========================================================================
   PART 1b: COX MODEL WITH TIME-VARYING TRANSPLANT COVARIATE
   ========================================================================= */
%show_and_run(%NRSTR(
PROC PHREG DATA = hw.stan;
  MODEL surv1*dead(0) = plant ageaccpt surg / RISKLIMITS;   
  IF trans = 0 OR surv1 <= wait THEN plant = 0;
  IF trans = 1 AND surv1 > wait THEN plant = 1;
RUN;
))

/* =========================================================================
   PART 2a: EXPONENTIAL PARAMETRIC SURVIVAL MODEL & KM COMPARISON
   ========================================================================= */
%show_and_run(%NRSTR(
PROC LIFEREG DATA = hw.stan;
  MODEL surv1*dead(0) = surg / DISTRIBUTION = exponential;
  PROBPLOT;                                                  
RUN;

/* Kaplan-Meier by prior surgery, to compare with the parametric model */
PROC LIFETEST DATA = hw.stan;
  TIME surv1*dead(0);
  STRATA surg;
RUN;
))

/* =========================================================================
   PART 2b: WEIBULL PARAMETRIC SURVIVAL MODEL
   ========================================================================= */
%show_and_run(%NRSTR(
PROC LIFEREG DATA = hw.stan;
  MODEL surv1*dead(0) = surg / DISTRIBUTION = weibull;
  PROBPLOT;                                                 
RUN;
))

/* =========================================================================
   PART 3a: PERSON-PERIOD EXPANSION & DISCRETE-TIME SURVIVAL MODELS
   ========================================================================= */
%show_and_run(%NRSTR(
DATA swan_pp;
  SET hw.swandiab_2026;
  DO visit = 1 TO diabvisit;
    IF visit = diabvisit AND diabetes = 1 THEN event = 1;
    ELSE event = 0;
    IF visit = 1 THEN D1 = 1; ELSE D1 = 0;
    IF visit = 2 THEN D2 = 1; ELSE D2 = 0;
    IF visit = 3 THEN D3 = 1; ELSE D3 = 0;
    IF visit = 4 THEN D4 = 1; ELSE D4 = 0;
    IF visit = 5 THEN D5 = 1; ELSE D5 = 0;
    IF visit = 6 THEN D6 = 1; ELSE D6 = 0;
    OUTPUT;
  END;
RUN;

/* Logit link (discrete-time proportional odds) */
PROC LOGISTIC DATA = swan_pp DESCENDING;
  MODEL event = d1 d2 d3 d4 d5 d6 white / NOINT;
RUN;

/* Complementary log-log link (discrete-time proportional hazards) */
PROC LOGISTIC DATA = swan_pp DESCENDING;
  MODEL event = d1 d2 d3 d4 d5 d6 white / LINK = cloglog NOINT;
RUN;
))

/* Close PDF export and turn off graphics */
ODS PDF CLOSE;
ODS GRAPHICS OFF;
