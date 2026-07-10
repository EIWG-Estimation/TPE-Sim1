/* autoexec for t004_dar_drop_summary_all
   - caps input rows for the captured run
   - inlines the ods_off/ods_on macros from analysis_setup.sas
   - stands in for the external `results` libname (an HPC path in
     analysis_setup.sas) by synthesising the per-method LSM/DIF result
     datasets that dar_drop_summary_all.sas stacks, plus the `true` datasets,
     so the bias / coverage / RMSE summarisation runs off-cluster */
/* autoexec: obs cap + ODS-control macros + mock of the external results libname */
options obs=100;
%macro ods_off(notes=N); ods results off; ods graphics off; ods select none;
%if &notes.=N %then %do; options nonotes; %end; %mend;
%macro ods_on(); ods results on; ods graphics on; ods select all; options notes; %mend;
%let scenario = dar_drop;

libname results (work);

*** MOCK THE PER-METHOD LSM/DIF RESULT DATASETS THAT summary_all STACKS.        ***;
*** Off cluster the HPC results libname is unavailable - this synthesises the   ***;
*** same column shapes (est/se/var/lower/upper) each method part contributes.   ***;
%macro mk_lsm(dsn);
  data results.&dsn.;
    do rdrate = 1 to 1; do sim_run = 1 to 1; do groupn = 0,1; do visitn = 1 to 2;
      lsm_policy_est   = round(rand("normal",1,0.3),0.001);
      lsm_policy_se    = round(0.25 + 0.05*rand("uniform"),0.001);
      lsm_policy_var   = lsm_policy_se**2;
      lsm_policy_lower = lsm_policy_est - 1.96*lsm_policy_se;
      lsm_policy_upper = lsm_policy_est + 1.96*lsm_policy_se;
      output;
    end; end; end; end;
    keep rdrate sim_run groupn visitn lsm_policy_:;
  run;
%mend;
%macro mk_dif(dsn);
  data results.&dsn.;
    do rdrate = 1 to 1; do sim_run = 1 to 1; do groupn = 1; _groupn = 0; do visitn = 1 to 2; _visitn = visitn;
      dif_policy_est   = round(rand("normal",0.5,0.3),0.001);
      dif_policy_se    = round(0.30 + 0.05*rand("uniform"),0.001);
      dif_policy_var   = dif_policy_se**2;
      dif_policy_lower = dif_policy_est - 1.96*dif_policy_se;
      dif_policy_upper = dif_policy_est + 1.96*dif_policy_se;
      output;
    end; end; end; end;
    keep rdrate sim_run groupn _groupn visitn _visitn dif_policy_:;
  run;
%mend;

%macro mk_lsm_adj(dsn);
  data results.&dsn.;
    do rdrate = 1 to 1; do sim_run = 1 to 1; do groupn = 0,1; do visitn = 1 to 2;
      lsm_policy_est   = round(rand("normal",1,0.3),0.001);
      lsm_policy_se    = round(0.25 + 0.05*rand("uniform"),0.001);
      lsm_policy_var   = lsm_policy_se**2;
      lsm_policy_lower = lsm_policy_est - 1.96*lsm_policy_se;
      lsm_policy_upper = lsm_policy_est + 1.96*lsm_policy_se;
      lsm_policy_se_adj    = round(lsm_policy_se*1.1,0.001);
      lsm_policy_var_adj   = lsm_policy_se_adj**2;
      lsm_policy_lower_adj = lsm_policy_est - 1.96*lsm_policy_se_adj;
      lsm_policy_upper_adj = lsm_policy_est + 1.96*lsm_policy_se_adj;
      output;
    end; end; end; end;
    keep rdrate sim_run groupn visitn lsm_policy_:;
  run;
%mend;
%macro mk_dif_adj(dsn);
  data results.&dsn.;
    do rdrate = 1 to 1; do sim_run = 1 to 1; do groupn = 1; _groupn = 0; do visitn = 1 to 2; _visitn = visitn;
      dif_policy_est   = round(rand("normal",0.5,0.3),0.001);
      dif_policy_se    = round(0.30 + 0.05*rand("uniform"),0.001);
      dif_policy_var   = dif_policy_se**2;
      dif_policy_lower = dif_policy_est - 1.96*dif_policy_se;
      dif_policy_upper = dif_policy_est + 1.96*dif_policy_se;
      dif_policy_se_adj    = round(dif_policy_se*1.1,0.001);
      dif_policy_var_adj   = dif_policy_se_adj**2;
      dif_policy_lower_adj = dif_policy_est - 1.96*dif_policy_se_adj;
      dif_policy_upper_adj = dif_policy_est + 1.96*dif_policy_se_adj;
      output;
    end; end; end; end;
    keep rdrate sim_run groupn _groupn visitn _visitn dif_policy_:;
  run;
%mend;

*** BUILD THE FULL SET OF INPUTS summary_all EXPECTS (explicit names) ***;
%macro build_inputs;
  %mk_lsm(dar_drop_full_lsm); %mk_dif(dar_drop_full_dif);
  %mk_lsm(dar_drop_mmrm1_lsm_part1);
  %mk_lsm(dar_drop_mmrm1_lsm_part2);
  %mk_lsm_adj(dar_drop_mmrm2_lsm_part1);
  %mk_lsm_adj(dar_drop_mmrm2_lsm_part2);
  %mk_lsm_adj(dar_drop_mmrm3_lsm_part1);
  %mk_lsm_adj(dar_drop_mmrm3_lsm_part2);
  %mk_lsm(dar_drop_mi1_lsm_part1);
  %mk_lsm(dar_drop_mi1_lsm_part2);
  %mk_lsm(dar_drop_mi2_lsm_part1);
  %mk_lsm(dar_drop_mi2_lsm_part2);
  %mk_lsm(dar_drop_mi3_lsm_part1);
  %mk_lsm(dar_drop_mi3_lsm_part2);
  %mk_lsm(dar_drop_cir_lsm_part1);
  %mk_lsm(dar_drop_cir_lsm_part2);
  %mk_lsm(dar_drop_cr_lsm_part1);
  %mk_lsm(dar_drop_cr_lsm_part2);
  %mk_lsm(dar_drop_jtr_lsm_part1);
  %mk_lsm(dar_drop_jtr_lsm_part2);
  %mk_dif(dar_drop_mmrm1_dif_part1);
  %mk_dif(dar_drop_mmrm1_dif_part2);
  %mk_dif_adj(dar_drop_mmrm2_dif_part1);
  %mk_dif_adj(dar_drop_mmrm2_dif_part2);
  %mk_dif_adj(dar_drop_mmrm3_dif_part1);
  %mk_dif_adj(dar_drop_mmrm3_dif_part2);
  %mk_dif(dar_drop_mi1_dif_part1);
  %mk_dif(dar_drop_mi1_dif_part2);
  %mk_dif(dar_drop_mi2_dif_part1);
  %mk_dif(dar_drop_mi2_dif_part2);
  %mk_dif(dar_drop_mi3_dif_part1);
  %mk_dif(dar_drop_mi3_dif_part2);
  %mk_dif(dar_drop_cir_dif_part1);
  %mk_dif(dar_drop_cir_dif_part2);
  %mk_dif(dar_drop_cr_dif_part1);
  %mk_dif(dar_drop_cr_dif_part2);
  %mk_dif(dar_drop_jtr_dif_part1);
  %mk_dif(dar_drop_jtr_dif_part2);
%mend;
%build_inputs;

*** TRUE VALUES (one row per groupn*visitn) ***;
data results.dar_drop_true_lsm;
  do groupn = 0,1; do visitn = 1 to 2;
    lsm_true_est = 1.0 + 0.1*visitn + 0.2*groupn; output;
  end; end;
  keep groupn visitn lsm_true_est;
run;
data results.dar_drop_true_dif;
  do groupn = 1; do visitn = 1 to 2;
    dif_true_est = 0.5 + 0.05*visitn; output;
  end; end;
  keep groupn visitn dif_true_est;
run;

