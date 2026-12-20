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

/* Start PDF export */
ODS PDF FILE="&proj_dir.\gee_longitudinal_vasomotor_symptoms.pdf" STYLE=JOURNAL;

/* ----- Step 1: Load data and inspect contents ----- */
%show_and_run(%NRSTR(
libname use "&proj_dir.\";
proc contents data=use.SWAN;
run;
))

/* ----- Step 2: Sort by subject and time before REPEATED statement ----- */
%show_and_run(%NRSTR(
proc sort data=use.swan;
    by swanid visit;
run;
))

/* ----- Model 1: Unstructured working correlation ----- */
%show_and_run(%NRSTR(
proc genmod data=use.swan descending;
    class swanid race(ref='5') / param=ref;
    model hotfcat = bmi age race / dist=bin link=logit type3;
    repeated subject=swanid / type=un corrw modelse;
    title 'GEE Model 1: Unstructured Working Correlation';
run;
))

/* ----- Model 2: AR(1) working correlation ----- */
%show_and_run(%NRSTR(
proc genmod data=use.swan descending;
    class swanid race(ref='5') visit / param=ref;
    model hotfcat = bmi age race / dist=bin link=logit type3;
    repeated subject=swanid / type=ar(1) corrw modelse within=visit;
    title 'GEE Model 2: AR(1) Working Correlation';
run;
))

/* ----- Model 3: Independent working correlation ----- */
%show_and_run(%NRSTR(
proc genmod data=use.swan descending;
    class swanid race(ref='5') / param=ref;
    model hotfcat = bmi age race / dist=bin link=logit type3;
    repeated subject=swanid / type=indep corrw modelse;
    title 'GEE Model 3: Independent Working Correlation';
run;
))

/* ----- Odds Ratios for BMI and RACE (selected model: AR(1)) ----- */
%show_and_run(%NRSTR(
proc genmod data=use.swan descending;
    class swanid race(ref='5') visit / param=ref;
    model hotfcat = bmi age race / dist=bin link=logit;
    repeated subject=swanid / type=ar(1) corrw modelse within=visit;

    /* OR for a 1-unit increase in BMI */
    estimate 'BMI OR (per 1-unit increase)' bmi 1 / exp;

    /* ORs for each RACE level vs reference (RACE=5, White) */
    estimate 'RACE 1 (Black) vs 5 (White)'    race 1 0 0 0 / exp;
    estimate 'RACE 2 (Chinese) vs 5 (White)'  race 0 1 0 0 / exp;
    estimate 'RACE 3 (Hispanic) vs 5 (White)' race 0 0 1 0 / exp;
    estimate 'RACE 4 (Japanese) vs 5 (White)' race 0 0 0 1 / exp;
    title 'Odds Ratios for BMI and RACE - AR(1) GEE Model';
run;
))

/* ----- Wald test for joint effect of BMI and AGE (selected model: AR(1)) ----- */
%show_and_run(%NRSTR(
proc genmod data=use.swan descending;
    class swanid race(ref='5') visit / param=ref;
    model hotfcat = bmi age race / dist=bin link=logit;
    repeated subject=swanid / type=ar(1) corrw modelse within=visit;
    contrast 'Joint test: BMI and AGE = 0' bmi 1, age 1;
    title 'Wald Test - Joint Effect of BMI and AGE (AR1 Model)';
run;
))

/* Close the PDF file */
ODS PDF CLOSE;
