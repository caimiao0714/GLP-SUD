* ====================================================================;
* Jenner compatibility bundle for caimiao0714/GLP-SUD.
* Adapted from analytical_code.sas, macro %gen_hra1_prev (aim 1: HR for
* incident SUD risk). The original macro opens with a PROC SQL join of
* two site-specific LIBNAMEs (path_ps.ps&ps_tag..., TIR.rv1_outcome)
* that only exist on the author's VA analytic server. Here that join's
* *output* is reproduced directly as a small inline cohort so the rest
* of the macro -- the truncation-weight logic, the weighted PROC PHREG,
* the pairwise hazard ratios, and the baseline survival curve -- runs
* unmodified against Jenner. The truncation-weight step (%gen_hra1_trunc)
* and the downstream weighting/modeling step (%gen_hra1_model) are split
* into two macro calls instead of the original's single macro body --
* purely a call-boundary change, the statements themselves are untouched.
* ====================================================================;

%LET model_id = r1;
%LET endoffollow = '31DEC2025'D;
%LET follow_yr = 3;
%LET ps_tag = SG;
%LET med_tag = SGLT2; * SGLT2 as the control, as in the original script;

* --------------------------------------------------------------------;
* Mock cohort standing in for the PROC SQL join of path_ps.ps&ps_tag...
* and TIR.rv1_outcome in the original macro. Same columns the macro
* consumes downstream: PatientICN, T0, cohort, group, death_date, iptw,
* and the outcome-date column oc_&outcome (here oc_alc).
* --------------------------------------------------------------------;
data model;
  length PatientICN $10 cohort $8 group $16;
  informat T0 death_date oc_alc date9.;
  format T0 death_date oc_alc date9.;
  input PatientICN $ T0 cohort $ group $ death_date iptw oc_alc;
  datalines;
P0001 01JAN2022 c1 SGLT2 . 0.82 .
P0002 03JAN2022 c1 SGLT2 . 1.05 15MAY2023
P0003 05JAN2022 c1 SGLT2 . 0.91 .
P0004 07JAN2022 c1 SGLT2 . 1.32 .
P0005 09JAN2022 c1 SGLT2 . 0.77 22SEP2023
P0006 11JAN2022 c1 SGLT2 . 1.11 .
P0007 13JAN2022 c1 GLP1 . 0.65 .
P0008 15JAN2022 c1 GLP1 . 0.88 .
P0009 17JAN2022 c1 GLP1 . 1.44 03MAR2023
P0010 19JAN2022 c1 GLP1 12DEC2024 0.93 .
P0011 21JAN2022 c1 GLP1 . 1.02 .
P0012 23JAN2022 c1 GLP1 . 0.71 19JUL2023
P0013 25JAN2022 c1 SGLT2 . 1.19 .
P0014 27JAN2022 c1 SGLT2 . 0.84 .
P0015 29JAN2022 c1 SGLT2 . 0.96 .
P0016 31JAN2022 c1 GLP1 . 1.07 .
P0017 02FEB2022 c1 GLP1 . 0.79 .
P0018 04FEB2022 c1 GLP1 . 1.23 09NOV2023
P0019 06FEB2022 c1 SGLT2 . 0.89 .
P0020 08FEB2022 c1 SGLT2 . 1.01 .
;
run;

%MACRO gen_hra1_trunc(hx_var, outcome);

data model;
set  model;
if oc_&outcome ^=. and T0 < oc_&outcome <= t0+365*&follow_yr and oc_&outcome <= &endoffollow then do;
event=1; time=oc_&outcome -t0;
end;
else do;
event=0; time=min(&endoffollow - t0, death_date - T0, 365*&follow_yr);
end;
run;

proc univariate data=model ;
var iptw;
output out=trun pctlpre=trun pctlpts=1 99 pctlname=a b;
where index(group,"&med_tag");
run;

data trun;
set trun;
 call symput("tc_l",truna);
 call symput("tc_h",trunb);
run;

%MEND;

%MACRO gen_hra1_model(hx_var, outcome);

data model;
set model;
if index(group,"&med_tag") then do;
if iptw>&tc_h then attwt=&tc_h ;
else if iptw<&tc_l then attwt=&tc_l ;
else attwt=iptw;
end;
else do;
attwt=1;
end;
run;

proc sort data=model(KEEP=group) out=baseline nodupkey;
by group;
run;

* modeling: weighted;
ods output ParameterEstimates=hr_a1_&hx_var._&outcome;
proc phreg data=model;
class group(ref="&med_tag");
model time*event(0)=group/rl;
hazardratio group/diff=pairwise;
weight attwt;
id patienticn;
baseline covariates=baseline survival=sur lower=sur_l upper=sur_u
timelist=1095
out=sr_a1_&hx_var._&outcome outdiff=df_a1_&hx_var._&outcome/group=group diradj;
run;
%MEND;

%gen_hra1_trunc(hx_var = alc, outcome = alc);
%gen_hra1_model(hx_var = alc, outcome = alc);

proc print data=hr_a1_alc_alc noobs;
title "Weighted hazard ratio: GLP1 vs SGLT2, incident alcohol-use-disorder outcome";
run;
