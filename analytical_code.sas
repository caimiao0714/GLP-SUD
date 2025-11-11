* ====================================================================;
* 0. Libname and macro variables;
* ====================================================================;
OPTIONS FULLSTIMER;

* You need to specify your own path in XXXX here;
LIBNAME path_ps 'XXXXX';
LIBNAME path_hr 'XXXXX';
LIBNAME TIR 'XXXXX';

%LET model_id = r1;
%LET endoffollow = '06OCT2025'D;
%LET follow_yr = 3;
%LET ps_tag = SG;
%LET med_tag = SGLT2; * SGLT2 as the control in this revision;
%LET PSversion = v5;

* ====================================================================;
* 1. HR for aim 1: 
	risk of incident SUD among people without SUD of interest;
* ====================================================================;
%MACRO gen_hra1_prev(hx_var, outcome);
PROC SQL;
CREATE TABLE model AS
SELECT L.PatientICN, L.T0, L.cohort, L.group, L.death_date, L.iptw, R.oc_&outcome
	FROM path_ps.ps&ps_tag.&PSversion._&model_id._&hx_var AS L
LEFT JOIN TIR.rv1_outcome AS R
	ON L.PatientICN = R.PatientICN AND L.T0 = R.T0 AND L.cohort = R.cohort;
QUIT;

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

%gen_hra1_prev(hx_var = alc, outcome = alc);
%gen_hra1_prev(hx_var = opioid, outcome = opioid);
%gen_hra1_prev(hx_var = cannabis, outcome = cannabis);
%gen_hra1_prev(hx_var = cocaine, outcome = cocaine);
%gen_hra1_prev(hx_var = nic, outcome = nic);
%gen_hra1_prev(hx_var = sudother, outcome = sudother);
%gen_hra1_prev(hx_var = sudcomp, outcome = sudcomp);





* ====================================================================;
* 2. KM for aim 1: 
	risk of incident SUD among people without SUD of interest;;
* ====================================================================;
%MACRO gen_kma1(hx_var, outcome);
PROC SQL;
CREATE TABLE model AS
SELECT L.PatientICN, L.T0, L.cohort, L.group, L.death_date, L.iptw, R.oc_&outcome
	FROM path_ps.ps&ps_tag.&PSversion._&model_id._&hx_var AS L
LEFT JOIN TIR.rv1_outcome AS R
	ON L.PatientICN = R.PatientICN AND L.T0 = R.T0 AND L.cohort = R.cohort;
QUIT;

data model;
set  model;
if oc_&outcome ^=. and T0 < oc_&outcome <=t0+365*&follow_yr and oc_&outcome <= &endoffollow then do;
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

proc lifetest data=model notable outsurv=km_wt method=km timelist=0 to 1095 by 5;
time time * event(0) ;
strata group;
weight attwt;
run;

DATA km_&hx_var._&outcome;
SET  km_wt;
WHERE SDF_LCL NE .;
LENGTH ps_tag outcome $128.;
outcome = "&outcome";
ps_tag = "&ps_tag";
RUN;
%MEND;

%gen_kma1(hx_var = alc, outcome = alc);
%gen_kma1(hx_var = opioid, outcome = opioid);
%gen_kma1(hx_var = cannabis, outcome = cannabis);
%gen_kma1(hx_var = cocaine, outcome = cocaine);
%gen_kma1(hx_var = nic, outcome = nic);
%gen_kma1(hx_var = sudother, outcome = sudother);
%gen_kma1(hx_var = sudcomp, outcome = sudcomp);




* ====================================================================;
* 3. HR for aim 2:
	risk of clinical events among people with pre-existing SUD;
* ====================================================================;
%MACRO gen_hra2_prev(oc_data, hx_var, outcome);
PROC SQL;
CREATE TABLE model AS
SELECT L.PatientICN, L.T0, L.cohort, L.group, L.death_date, L.iptw, R.oc_&outcome
	FROM path_ps.ps&ps_tag.&PSversion._r1a2_&hx_var AS L
LEFT JOIN TIR.rv1_outcome AS R
	ON L.PatientICN = R.PatientICN AND L.T0 = R.T0 AND L.cohort = R.cohort;
QUIT;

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
ods output ParameterEstimates=hr_a2_&hx_var._&outcome;
proc phreg data=model;
class group(ref="&med_tag");
model time*event(0)=group/rl;
hazardratio group/diff=pairwise;
weight attwt;
id patienticn;
baseline covariates=baseline survival=sur lower=sur_l upper=sur_u 
timelist=1095
out=sr_a2_&hx_var._&outcome outdiff=df_a2_&hx_var._&outcome/group=group diradj;
run;
%MEND;

%gen_hra2_prev(hx_var = sudcomp, outcome = sudercomp);
%gen_hra2_prev(hx_var = sudcomp, outcome = sudhospcomp);
%gen_hra2_prev(hx_var = sudcomp, outcome = suddeath30d);
%gen_hra2_prev(hx_var = sudcomp, outcome = a2comp);
%gen_hra2_prev(hx_var = sudcomp, outcome = drugoverdose);
%gen_hra2_prev(hx_var = sudcomp, outcome = suiattide);

%gen_hra2_prev(hx_var = alc, outcome = a2comp);
%gen_hra2_prev(hx_var = opioid, outcome = a2comp);
%gen_hra2_prev(hx_var = cocaine, outcome = a2comp);
%gen_hra2_prev(hx_var = sudother, outcome = a2comp);






