filename nhstools '/proj/nhsass/nhsas00/nhstools/sasautos/'; 
filename channing '/usr/local/channing/sasautos/';           
libname readfmt '/proj/nhsass/nhsas00/formats/';    
options mautosource sasautos=(channing nhstools);    
options fmtsearch=(readfmt); 

/*read in signatures*/

PROC IMPORT OUT=pool DATAFILE= "~/data/result/Model_10foldCV_Mode_202604_WHI_6covs_pred_forMediation.csv" 
            DBMS=csv REPLACE; 
     GETNAMES=YES;
RUN;
proc sort; by ID; run;

data pool;
set pool end=_end_;
      %indic3(vbl=white, prefix=white, min=2, max=2, reflev=1, missing=., usemiss=0);
      %indic3(vbl=F45MULTI, prefix=F45MULTI, min=2, max=2, reflev=1, missing=., usemiss=0);
      %indic3(vbl=HYPT, prefix=HYPT, min=2, max=2, reflev=1, missing=., usemiss=0);
      %indic3(vbl=HICHOLRP, prefix=HICHOLRP, min=2, max=2, reflev=1, missing=., usemiss=0);
      %indic3(vbl=hypertensionb, prefix=hypertensionb, min=2, max=2, reflev=1, missing=., usemiss=0);
      %indic3(vbl=statinb, prefix=statinb, min=2, max=2, reflev=1, missing=., usemiss=0);
      %indic3(vbl=SMOKING, prefix=SMOKING, min=2, max=3, reflev=1, missing=., usemiss=0);
      %indic3(vbl=DIAB, prefix=DIAB, min=2, max=2, reflev=1, missing=., usemiss=0);
      %indic3(vbl=cvdfh, prefix=cvdfh, min=2, max=2, reflev=1, missing=., usemiss=0);

run;

proc means data=pool n nmiss min mean max;
run;

%LET covar1 = AGE &white_  &F45MULTI_  &SMOKING_  TEXPWK F60ENRGY ALCSWK;
%LET covar2 = AGE &white_  &F45MULTI_  &SMOKING_  &cvdfh_  TEXPWK F60ENRGY ALCSWK;


/*Remove incident cases at the first year*/
/*mortality*/
data pool_1;
    set pool;
    where ENDFOLLOWDY > 365;
run;

proc printto print='MediationResult/mediation_total_mortality_WHI.log' new;
%mediate(data=pool_1, exposure=PHDI_sc, intermed=BMI, id=ID, time=ENDFOLLOWDY, event=DEATH, covars= &covar1, SURV=T);

%mediate(data=pool_1, exposure=met_phdi_sc, intermed=BMI, id=ID, time=ENDFOLLOWDY, event=DEATH, covars= &covar1, SURV=T);
%mediate(data=pool_1, exposure=BMI, intermed=met_phdi_sc, id=ID, time=ENDFOLLOWDY, event=DEATH, covars= &covar1, SURV=T);

%mediate(data=pool_1, exposure=HICHOLRP2, intermed=met_phdi_sc, id=ID, time=ENDFOLLOWDY, event=DEATH, covars= &covar1, SURV=T);
%mediate(data=pool_1, exposure=met_phdi_sc, intermed=HICHOLRP2, id=ID, time=ENDFOLLOWDY, event=DEATH, covars= &covar1, SURV=T);

%mediate(data=pool_1, exposure=HYPT2, intermed=met_phdi_sc, id=ID, time=ENDFOLLOWDY, event=DEATH, covars= &covar1, SURV=T);
%mediate(data=pool_1, exposure=met_phdi_sc, intermed=HYPT2, id=ID, time=ENDFOLLOWDY, event=DEATH, covars= &covar1, SURV=T);

%mediate(data=pool_1, exposure=DIAB2, intermed=met_phdi_sc, id=ID, time=ENDFOLLOWDY, event=DEATH, covars= &covar1, SURV=T);
%mediate(data=pool_1, exposure=met_phdi_sc, intermed=DIAB2, id=ID, time=ENDFOLLOWDY, event=DEATH, covars= &covar1, SURV=T);


proc printto print='MediationResult/mediation_CVD_mortality_WHI.log' new;
%mediate(data=pool_1, exposure=PHDI_sc, intermed=BMI, id=ID, time=ENDFOLLOWDY, event=dead_cvd, covars= &covar2, SURV=T);

%mediate(data=pool_1, exposure=met_phdi_sc, intermed=BMI, id=ID, time=ENDFOLLOWDY, event=dead_cvd, covars= &covar2, SURV=T);
%mediate(data=pool_1, exposure=BMI, intermed=met_phdi_sc, id=ID, time=ENDFOLLOWDY, event=dead_cvd, covars= &covar2, SURV=T);

%mediate(data=pool_1, exposure=HICHOLRP2, intermed=met_phdi_sc, id=ID, time=ENDFOLLOWDY, event=dead_cvd, covars= &covar2, SURV=T);

%mediate(data=pool_1, exposure=HYPT2, intermed=met_phdi_sc, id=ID, time=ENDFOLLOWDY, event=dead_cvd, covars= &covar2, SURV=T);

%mediate(data=pool_1, exposure=DIAB2, intermed=met_phdi_sc, id=ID, time=ENDFOLLOWDY, event=dead_cvd, covars= &covar2, SURV=T);

/*CHD*/
data pool_2;
    set pool;
    where CHDDY2 > 365;
run;

proc printto print='MediationResult/mediation_CHD_WHI.log' new;
%mediate(data=pool_2, exposure=PHDI_sc, intermed=BMI, id=ID, time=CHDDY2, event=CHD, covars= &covar2, SURV=T);

%mediate(data=pool_2, exposure=met_phdi_sc, intermed=BMI, id=ID, time=CHDDY2, event=CHD, covars= &covar2, SURV=T);
%mediate(data=pool_2, exposure=BMI, intermed=met_phdi_sc, id=ID, time=CHDDY2, event=CHD, covars= &covar2, SURV=T);

%mediate(data=pool_2, exposure=HICHOLRP2, intermed=met_phdi_sc, id=ID, time=CHDDY2, event=CHD, covars= &covar2, SURV=T);
%mediate(data=pool_2, exposure=met_phdi_sc, intermed=HICHOLRP2, id=ID, time=CHDDY2, event=CHD, covars= &covar2, SURV=T);

%mediate(data=pool_2, exposure=HYPT2, intermed=met_phdi_sc, id=ID, time=CHDDY2, event=CHD, covars= &covar2, SURV=T);
%mediate(data=pool_2, exposure=met_phdi_sc, intermed=HYPT2, id=ID, time=CHDDY2, event=CHD, covars= &covar2, SURV=T);

%mediate(data=pool_2, exposure=DIAB2, intermed=met_phdi_sc, id=ID, time=CHDDY2, event=CHD, covars= &covar2, SURV=T);
%mediate(data=pool_2, exposure=met_phdi_sc, intermed=DIAB2, id=ID, time=CHDDY2, event=CHD, covars= &covar2, SURV=T);

/*CVD*/
data pool_3;
    set pool;
    where CVDDY > 365;
run;


proc printto print='MediationResult/mediation_CVD_WHI.log' new;
%mediate(data=pool_3, exposure=PHDI_sc, intermed=BMI, id=ID, time=CVDDY, event=CVD, covars= &covar2, SURV=T);

%mediate(data=pool_3, exposure=met_phdi_sc, intermed=BMI, id=ID, time=CVDDY, event=CVD, covars= &covar2, SURV=T);
%mediate(data=pool_3, exposure=BMI, intermed=met_phdi_sc, id=ID, time=CVDDY, event=CVD, covars= &covar2, SURV=T);

%mediate(data=pool_3, exposure=HICHOLRP2, intermed=met_phdi_sc, id=ID, time=CVDDY, event=CVD, covars= &covar2, SURV=T);
%mediate(data=pool_3, exposure=met_phdi_sc, intermed=HICHOLRP2, id=ID, time=CVDDY, event=CVD, covars= &covar2, SURV=T);

%mediate(data=pool_3, exposure=HYPT2, intermed=met_phdi_sc, id=ID, time=CVDDY, event=CVD, covars= &covar2, SURV=T);
%mediate(data=pool_3, exposure=met_phdi_sc, intermed=HYPT2, id=ID, time=CVDDY, event=CVD, covars= &covar2, SURV=T);

%mediate(data=pool_3, exposure=DIAB2, intermed=met_phdi_sc, id=ID, time=CVDDY, event=CVD, covars= &covar2, SURV=T);
%mediate(data=pool_3, exposure=met_phdi_sc, intermed=DIAB2, id=ID, time=CVDDY, event=CVD, covars= &covar2, SURV=T);



