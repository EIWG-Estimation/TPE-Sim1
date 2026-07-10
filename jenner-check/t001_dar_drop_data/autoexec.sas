/* autoexec for t001_dar_drop_data
   - caps input rows for the captured run
   - inlines the ods_off/ods_on macros that analysis_setup.sas provides
   - stands in for the external `data` libname (an HPC path in the original
     analysis_setup.sas) with a small mock of the base long-format sim data,
     so dar_drop_data.sas's pattern-coding logic runs off-cluster */
options obs=100;

*** ODS-CONTROL MACROS (from analysis_setup.sas) ***;
%macro ods_off(notes=N);
ods results off; ods graphics off; ods select none;
%if &notes.=N %then %do; options nonotes; %end;
%mend;
%macro ods_on();
ods results on; ods graphics on; ods select all; options notes;
%mend;

*** MOCK OF THE EXTERNAL `data` LIBNAME (HPC path unavailable off cluster) ***;
*** long-format base sim data - one row per subject/visit, matching dar_drop ***;
libname data (work);
data data.dar_drop;
  do rdrate = 1 to 2;
  do sim_run = 1 to 3;
  do groupn = 0, 1;
    group = ifc(groupn=1,"trt","ctl");
    do subjid = 1 to 6;
      baseline_var = round(rand("normal", 5, 1), 0.01);
      disc_visit = 2 + mod(subjid + sim_run + groupn, 4);
      do visitn = 1 to 5;
        ontrt = (visitn <= disc_visit);
        response_full = round(baseline_var + 0.4*visitn + 0.5*groupn + rand("normal",0,1), 0.01);
        if ontrt then do; response = response_full; is_missing = 0; end;
        else do;
          is_missing = (visitn > disc_visit + 1);
          if is_missing then response = .;
          else response = round(response_full - 0.5, 0.01);
        end;
        output;
      end;
    end;
  end;
  end;
  end;
  keep rdrate sim_run groupn group subjid baseline_var visitn ontrt response_full response is_missing;
run;
