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

/* Start PDF export (descriptive portfolio title) */
ODS PDF FILE="&proj_dir.\mixed_models_sbp_covariance.pdf" STYLE=JOURNAL;

/* ----- Step 1 & 2: Establish library and load working dataset ----- */
%show_and_run(%NRSTR(
LIBNAME myfolder "&proj_dir.";

DATA swan_analysis;
    SET myfolder.swan_hw3_2026;
RUN;
))

/* ================================================================= *
   MODEL 1: RANDOM INTERCEPT MODEL (EXPLICIT REPEATED EQUIVALENT)
   * ================================================================= */
%show_and_run(%NRSTR(
TITLE "Model 1: Random Intercept Model with Simple R Matrix";
PROC MIXED DATA=swan_analysis NOCLPRINT COVTEST;
    CLASS swanid status (ref='4');
    MODEL sbpavg = status bmi race / SOLUTION DDFM=kr;
    RANDOM intercept / SUBJECT = swanid G;
RUN;
TITLE;
))

/* ================================================================= *
   MODEL 2: MARGINAL MODEL (COMPOUND SYMMETRIC R MATRIX)
   * ================================================================= */
%show_and_run(%NRSTR(
TITLE "Model 2: Compound Symmetric";
PROC MIXED DATA=swan_analysis NOCLPRINT;
    CLASS swanid status (ref='4');
    MODEL sbpavg = status bmi race / SOLUTION DDFM=kr;
    REPEATED / type = cs SUBJECT = swanid R;
RUN;
TITLE;
))

/* ================================================================= *
   MODEL 3: RANDOM INTERCEPT + AUTOREGRESSIVE RESIDUALS (AR(1))
   * ================================================================= */
%show_and_run(%NRSTR(
TITLE "Model 3: Hybrid Model - Random Intercept with AR(1) Residual Decay";
PROC MIXED DATA=swan_analysis NOCLPRINT;
    CLASS swanid status (ref='4') visit;
    MODEL sbpavg = status bmi race / SOLUTION DDFM=kr;
    RANDOM intercept / SUBJECT = swanid G;
    REPEATED visit / type = AR(1) SUBJECT = swanid R;
RUN;
TITLE;
))

/* Close the PDF file */
ODS PDF CLOSE;
