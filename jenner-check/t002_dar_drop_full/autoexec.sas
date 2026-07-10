/* autoexec for t002_dar_drop_full
   - caps input rows for the captured run
   - inlines the ods_off/ods_on macros from analysis_setup.sas
   - stands in for the external `data` and `results` libnames (HPC paths in
     analysis_setup.sas) with a small mock of the wide `_data` dataset that
     dar_drop_full.sas reads, so its MMRM runs off-cluster */
options obs=100;
%macro ods_off(notes=N); ods results off; ods graphics off; ods select none;
%if &notes.=N %then %do; options nonotes; %end; %mend;
%macro ods_on(); ods results on; ods graphics on; ods select all; options notes; %mend;
%let scenario = dar_drop;
*** MOCK OF data.&scenario._data (wide format produced by dar_drop_data.sas) ***;
*** HPC data libname is unavailable off cluster - this synthesises the   ***;
*** same column shape the estimation scripts read. Enough sims/subjects for   ***;
*** PROC MIXED / PROC MI to converge on a small captured run.                  ***;
libname data (work);
data data.dar_drop_data;
  do rdrate = 1 to 2;
  do sim_run = 1 to 1;
  do groupn = 0, 1;
    group = ifc(groupn=1,"trt","ctl");
    do subjid = 1 to 12;
      baseline_var = round(rand("normal", 5, 1), 0.001);
      disctime = 5 - floor(3*rand("uniform"));   * >=2 on-treatment visits;
      withtime = disctime;
      array yf[5] yf1-yf5; array y[5] y1-y5;
      array d[5] d1-d5;    array w[5] w1-w5;
      array p[5] p1-p5;
      array disc[5] disc1-disc5;  array pat[5] pat1-pat5;
      do j = 1 to 5;
        yf[j] = round(baseline_var + 0.4*j + 0.6*groupn + rand("normal",0,1), 0.001);
        if j <= disctime then do; y[j] = yf[j]; d[j] = 0; w[j] = 0; end;
        else do; y[j] = round(yf[j]-0.5,0.001); d[j] = 1; w[j] = (j > disctime+1); if w[j] then y[j] = .; end;
        p[j]    = ifn(j <= disctime, 6, disctime+1);
        disc[j] = ifn(p[j] in (1,2,3,4,5), 12345, p[j]);
        pat[j]  = p[j];
      end;
      issues = "00000"; patmaxn = 6;
      length patmax $30; patmax = "6 Patterns";
      array p_i[5] p_i1-p_i5 (0 0 0 0 0);
      array d_i[5] d_i1-d_i5 (0 0 0 0 0);
      array e_i[5] e_i1-e_i5 (0 0 0 0 0);
      output;
    end;
  end;
  end;
  end;
  keep rdrate sim_run subjid groupn group baseline_var
       yf1-yf5 y1-y5 disctime d1-d5 p1-p5 withtime w1-w5
       issues p_i1-p_i5 d_i1-d_i5 e_i1-e_i5 patmaxn patmax
       disc1-disc5 pat1-pat5;
run;

*** results libname to WORK so the perm output lands locally ***;
libname results (work);
