/* Adapted from main/code/dar_drop_mi1_part1.sas (EIWG-Estimation/TPE-Sim1).
   The %inc of analysis_setup.sas is replaced by the autoexec above. The
   PROC MI block below - monotone regression imputing y1-y5 from the
   treatment group and baseline - is the author's imputation model,
   verbatim (nimpute reduced for a fast captured run). */
%let scenario = dar_drop;

data ds_wide;
  set data.&scenario._data;
  where sim_run le 2500;
run;

********************************************************************;
*** FIT MI1 - MONOTONE REGRESSION IMPUTATION (from dar_drop_mi1) ***;
********************************************************************;

proc mi data    = ds_wide (where = (rdrate = 1))
        out     = mi1 (rename = _imputation_ = imputation)
        nimpute = 5
        seed    = 1111;
  by rdrate sim_run;
  var groupn baseline_var y1 y2 y3 y4 y5;
  monotone reg (y1 = groupn baseline_var);
  monotone reg (y2 = groupn y1 baseline_var);
  monotone reg (y3 = groupn y2 y1 baseline_var);
  monotone reg (y4 = groupn y3 y2 y1 baseline_var);
  monotone reg (y5 = groupn y4 y3 y2 y1 baseline_var);
run;

*** Show a slice of the imputed datasets ***;
proc print data = mi1 (obs=10);
  var imputation rdrate sim_run subjid groupn baseline_var y1 y2 y3 y4 y5;
run;

*** Summarise the imputed final-visit response across the 5 imputations ***;
proc means data = mi1 n mean std min max maxdec=3;
  class imputation;
  var y5;
run;
