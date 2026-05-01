filename nhstools '/proj/nhsass/nhsas00/nhstools/sasautos/'; 
filename channing '/usr/local/channing/sasautos/';           
libname readfmt '/proj/nhsass/nhsas00/formats/';    
options mautosource sasautos=(channing nhstools);    
options fmtsearch=(readfmt); 

/*read in signitures*/

PROC IMPORT OUT=pool DATAFILE= "~/data/result/Model_10foldCV_Mode_202512_H3_6covs_pred_forMediation.csv" 
            DBMS=csv REPLACE; 
     GETNAMES=YES;
RUN;
proc sort; by newid; run;

data pool;
set pool end=_end_;
      %indic3(vbl=white, prefix=white, min=1, max=1, reflev=0, missing=., usemiss=0);
      %indic3(vbl=fast, prefix=fast, min=1, max=1, reflev=0, missing=., usemiss=0);
      %indic3(vbl=mvt, prefix=mvt, min=1, max=1, reflev=0, missing=., usemiss=0);
      %indic3(vbl=htn, prefix=htn, min=1, max=1, reflev=0, missing=., usemiss=0);
      %indic3(vbl=hcl, prefix=hcl, min=1, max=1, reflev=0, missing=., usemiss=0);
      %indic3(vbl=hbpmed, prefix=hbpmed, min=1, max=1, reflev=0, missing=., usemiss=0);
      %indic3(vbl=cholmed, prefix=cholmed, min=1, max=1, reflev=0, missing=., usemiss=0);
      %indic3(vbl=smk, prefix=smk, min=2, max=3, reflev=1, missing=., usemiss=0);
      %indic3(vbl=diab, prefix=diab, min=1, max=1, reflev=0, missing=., usemiss=0);
      %indic3(vbl=mifh, prefix=mifh, min=1, max=1, reflev=0, missing=., usemiss=0);

run;

proc means data=pool n nmiss min mean max;
run;

%LET covar1 = agemo &white_ &fast_ &mvt_  &smk_  act calor alco;
%LET covar2 = agemo &white_ &fast_ &mvt_  &smk_  &mifh_  act calor alco;


/*Remove incident cases at the first year*/
/*mortality*/
data pool_1;
    set pool;
    where tdead > 12;
run;

proc printto print='MediationResult/mediation_total_mortality_H3.log' new;
%mediate(data=pool_1, exposure=phd_avg_sc, intermed=bmi, id=newid, time=tdead, event=dead, strata=cacoall labcode,covars= &covar1, SURV=T);

%mediate(data=pool_1, exposure=Prediction_sc, intermed=bmi, id=newid, time=tdead, event=dead, strata=cacoall labcode,covars= &covar1, SURV=T);
%mediate(data=pool_1, exposure=bmi, intermed=Prediction_sc, id=newid, time=tdead, event=dead, strata=cacoall labcode,covars= &covar1, SURV=T);

%mediate(data=pool_1, exposure=hcl1, intermed=Prediction_sc, id=newid, time=tdead, event=dead, strata=cacoall labcode,covars= &covar1, SURV=T);
%mediate(data=pool_1, exposure=Prediction_sc, intermed=hcl1, id=newid, time=tdead, event=dead, strata=cacoall labcode,covars= &covar1, SURV=T);

%mediate(data=pool_1, exposure=htn1, intermed=Prediction_sc, id=newid, time=tdead, event=dead, strata=cacoall labcode,covars= &covar1, SURV=T);
%mediate(data=pool_1, exposure=Prediction_sc, intermed=htn1, id=newid, time=tdead, event=dead, strata=cacoall labcode,covars= &covar1, SURV=T);

%mediate(data=pool_1, exposure=diab1, intermed=Prediction_sc, id=newid, time=tdead, event=dead, strata=cacoall labcode,covars= &covar1, SURV=T);
%mediate(data=pool_1, exposure=Prediction_sc, intermed=diab1, id=newid, time=tdead, event=dead, strata=cacoall labcode,covars= &covar1, SURV=T);


proc printto print='MediationResult/mediation_CVD_mortality_H3.log' new;
%mediate(data=pool_1, exposure=phd_avg_sc, intermed=bmi, id=newid, time=tdead, event=dead_cvd, strata=cacoall labcode,covars= &covar2, SURV=T);

%mediate(data=pool_1, exposure=Prediction_sc, intermed=bmi, id=newid, time=tdead, event=dead_cvd, strata=cacoall labcode,covars= &covar2, SURV=T);
%mediate(data=pool_1, exposure=bmi, intermed=Prediction_sc, id=newid, time=tdead, event=dead_cvd, strata=cacoall labcode,covars= &covar2, SURV=T);

%mediate(data=pool_1, exposure=hcl1, intermed=Prediction_sc, id=newid, time=tdead, event=dead_cvd, strata=cacoall labcode,covars= &covar2, SURV=T);

%mediate(data=pool_1, exposure=htn1, intermed=Prediction_sc, id=newid, time=tdead, event=dead_cvd, strata=cacoall labcode,covars= &covar2, SURV=T);

%mediate(data=pool_1, exposure=diab1, intermed=Prediction_sc, id=newid, time=tdead, event=dead_cvd, strata=cacoall labcode,covars= &covar2, SURV=T);

/*CHD*/
data pool_2;
    set pool;
    where tchd > 12;
run;

proc printto print='MediationResult/mediation_CHD_H3.log' new;
%mediate(data=pool_2, exposure=phd_avg_sc, intermed=bmi, id=newid, time=tchd, event=chdcase, strata=cacoall labcode,covars= &covar2, SURV=T);

%mediate(data=pool_2, exposure=Prediction_sc, intermed=bmi, id=newid, time=tchd, event=chdcase, strata=cacoall labcode,covars= &covar2, SURV=T);
%mediate(data=pool_2, exposure=bmi, intermed=Prediction_sc, id=newid, time=tchd, event=chdcase, strata=cacoall labcode,covars= &covar2, SURV=T);

%mediate(data=pool_2, exposure=hcl1, intermed=Prediction_sc, id=newid, time=tchd, event=chdcase, strata=cacoall labcode,covars= &covar2, SURV=T);
%mediate(data=pool_2, exposure=Prediction_sc, intermed=hcl1, id=newid, time=tchd, event=chdcase, strata=cacoall labcode,covars= &covar2, SURV=T);

%mediate(data=pool_2, exposure=htn1, intermed=Prediction_sc, id=newid, time=tchd, event=chdcase, strata=cacoall labcode,covars= &covar2, SURV=T);
%mediate(data=pool_2, exposure=Prediction_sc, intermed=htn1, id=newid, time=tchd, event=chdcase, strata=cacoall labcode,covars= &covar2, SURV=T);

%mediate(data=pool_2, exposure=diab1, intermed=Prediction_sc, id=newid, time=tchd, event=chdcase, strata=cacoall labcode,covars= &covar2, SURV=T);
%mediate(data=pool_2, exposure=Prediction_sc, intermed=diab1, id=newid, time=tchd, event=chdcase, strata=cacoall labcode,covars= &covar2, SURV=T);

/*CVD*/
data pool_3;
    set pool;
    where tcvd > 12;
run;


proc printto print='MediationResult/mediation_CVD_H3.log' new;
%mediate(data=pool_3, exposure=phd_avg_sc, intermed=bmi, id=newid, time=tcvd, event=cvdcase, strata=cacoall labcode,covars= &covar2, SURV=T);

%mediate(data=pool_3, exposure=Prediction_sc, intermed=bmi, id=newid, time=tcvd, event=cvdcase, strata=cacoall labcode,covars= &covar2, SURV=T);
%mediate(data=pool_3, exposure=bmi, intermed=Prediction_sc, id=newid, time=tcvd, event=cvdcase, strata=cacoall labcode,covars= &covar2, SURV=T);

%mediate(data=pool_3, exposure=hcl1, intermed=Prediction_sc, id=newid, time=tcvd, event=cvdcase, strata=cacoall labcode,covars= &covar2, SURV=T);
%mediate(data=pool_3, exposure=Prediction_sc, intermed=hcl1, id=newid, time=tcvd, event=cvdcase, strata=cacoall labcode,covars= &covar2, SURV=T);

%mediate(data=pool_3, exposure=htn1, intermed=Prediction_sc, id=newid, time=tcvd, event=cvdcase, strata=cacoall labcode,covars= &covar2, SURV=T);
%mediate(data=pool_3, exposure=Prediction_sc, intermed=htn1, id=newid, time=tcvd, event=cvdcase, strata=cacoall labcode,covars= &covar2, SURV=T);

%mediate(data=pool_3, exposure=diab1, intermed=Prediction_sc, id=newid, time=tcvd, event=cvdcase, strata=cacoall labcode,covars= &covar2, SURV=T);
%mediate(data=pool_3, exposure=Prediction_sc, intermed=diab1, id=newid, time=tcvd, event=cvdcase, strata=cacoall labcode,covars= &covar2, SURV=T);



