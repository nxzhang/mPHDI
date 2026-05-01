# ---------------------------------------------------------------------------- #
# Cox regression for each metabolite and metabolic signature
# Cause specific and CHD specific HR model
# ---------------------------------------------------------------------------- #

library(data.table)
library(survival)
library(parallel)
library(ggplot2)


trndt <- readRDS("~/data/NHS12HPFS_train.RDS")
valdt <- readRDS("~/data/NHS12HPFS_validation.RDS")

cols <- colnames(trndt)[grepl("HMDB",colnames(trndt))]
trndt[,(cols):=lapply(.SD,as.double),.SDcols = cols]

cols <- colnames(valdt)[grepl("HMDB",colnames(valdt))]
valdt[,(cols):=lapply(.SD,as.double),.SDcols = cols]

dt.comb.fin <- rbindlist(list(trndt,valdt),use.names = T,fill = T,idcol = T)

dt.pred <- readRDS("~/data/result/NHS12HPFS_LOOCV_prediction_Mode_6covs.RDS")
dt.comb.fin2 <- merge(dt.pred,dt.comb.fin,by = "newid")

cols <- c("white", "fast", "mvt", "diab", "htn", "hcl", "hbpmed", "cholmed", "smk", "bmi", "act", "calor", "alco")
summary(dt.comb.fin2[,..cols])

# covariate as factor
cols <- c("white", "fast", "mvt", "diab", "htn", "hcl", "hbpmed", "cholmed", "smk", "cacoall", "cohort", "endpoint")
dt.comb.fin2[,(cols):=lapply(.SD,as.factor),.SDcols = cols]

# covariate with NAs: fill with median 
dt.comb.fin2[,act:=ifelse(is.na(act),median(act,na.rm = T),act)]
dt.comb.fin2[,bmi:=ifelse(is.na(bmi),median(bmi,na.rm = T),bmi)]
dt.comb.fin2[,calor:=ifelse(is.na(calor),median(calor,na.rm = T),calor)]
dt.comb.fin2[,alco:=ifelse(is.na(alco),median(alco,na.rm = T),alco)]


dt.comb.fin.pred <- copy(dt.comb.fin2)
dt.comb.fin.pred$Prediction_sc <- scale(dt.comb.fin.pred$Prediction)
dt.comb.fin.pred$phd_avg_sc <- scale(dt.comb.fin.pred$phd_avg)
saveRDS(object = dt.comb.fin.pred,"~/data/result/Model_10foldCV_Mode_H3_6covs_pred.RDS")

table(dt.comb.fin$cohort)

median(dt.comb.fin$tdead)


met.info <- fread("~/data/MetabolitesAll_info.csv")
metabolites <- colnames(dt.comb.fin)[grepl("HMDB",colnames(dt.comb.fin))]


# ---------------------------------------------------------------------------- #
# Normalized prediction
PropCox <- function(xDT = dt.comb.fin.pred,xFeature = "Prediction_sc"){
  if(xFeature == "Prediction_sc"){
    model3.comp <- "phd_avg"
  } else{
    model3.comp <- "Prediction"
  }
  
  dead.m1.f <- as.formula(paste0("Surv(tdead, dead) ~ ", xFeature,
                                 " + agemo + white + fast + mvt + smk  + act + calor + alco +
                                 diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  dead.m2.f <- as.formula(paste0("Surv(tdead, dead) ~ ", xFeature,
                                 " + agemo + white + fast + mvt + smk  + act + calor + alco + bmi +
                                 diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  dead.m3.f <- as.formula(paste0("Surv(tdead, dead) ~ ", xFeature,
                                 " + agemo + white + fast + mvt + smk  + act + calor + alco + bmi +
                                 diab + htn + hcl + hbpmed + cholmed +",model3.comp,"+ strata(cacoall, cohort, endpoint)"))
  
  # sensitivity analysis
  dead.m4.f <- as.formula(paste0("Surv(tdead, dead) ~ ", xFeature,
                                 "+ agemo + white + fast + mvt + smk  + act + calor + alco + bmi + strata(cacoall, cohort, endpoint)"))
  dead.m5.f <- as.formula(paste0("Surv(tdead, dead) ~ ", xFeature,
                                 " + agemo + white + fast + mvt + smk + act + calor + alco + bmi + 
                                 diab + htn + hcl + strata(cacoall, cohort, endpoint)"))
  
  # cause specific death: cvd
  dead_cvd.m1.f <- as.formula(paste0("Surv(tdead, dead_cvd) ~ ", xFeature,
                                     " + agemo + white + fast + mvt + smk  + act + calor + alco + 
                                     diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  dead_cvd.m2.f <- as.formula(paste0("Surv(tdead, dead_cvd) ~ ", xFeature,
                                     " + agemo + white + fast + mvt + smk  + act + calor + alco + bmi +
                    diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  dead_cvd.m3.f <- as.formula(paste0("Surv(tdead, dead_cvd) ~ ", xFeature,
                                     " + agemo + white + fast + mvt + smk  + act + calor + alco + bmi +",model3.comp,"+
                    diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  
  # sensitivity analysis
  dead_cvd.m4.f <- as.formula(paste0("Surv(tdead, dead_cvd) ~ ", xFeature,
                                     " + agemo + white + fast + mvt + smk + act + calor + alco + bmi + strata(cacoall, cohort, endpoint)"))
  dead_cvd.m5.f <- as.formula(paste0("Surv(tdead, dead_cvd) ~ ", xFeature,
                                     " + agemo + white + fast + mvt + smk + act + calor + alco + bmi + 
                                 diab + htn + hcl + strata(cacoall, cohort, endpoint)"))
  
  cvd.m1.f <- as.formula(paste0("Surv(tcvd, cvdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk  + act + calor + alco + mifh +
                                 diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  cvd.m2.f <- as.formula(paste0("Surv(tcvd, cvdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk  + act + calor + alco + mifh + bmi + 
                    diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  cvd.m3.f <- as.formula(paste0("Surv(tcvd, cvdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk  + act + calor + alco + mifh + bmi +",model3.comp,"+
                    diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  
  # sensitivity analysis
  cvd.m4.f <- as.formula(paste0("Surv(tcvd, cvdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk + act + calor + alco + mifh + bmi + strata(cacoall, cohort, endpoint)"))
  cvd.m5.f <- as.formula(paste0("Surv(tcvd, cvdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk + act + calor + alco + mifh + bmi + 
                                 diab + htn + hcl + strata(cacoall, cohort, endpoint)"))
  
  
  
  chd.m1.f <- as.formula(paste0("Surv(tchd, chdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk  + act + calor + alco + mifh +
                                 diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  chd.m2.f <- as.formula(paste0("Surv(tchd, chdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk  + act + calor + alco + mifh + bmi + 
                    diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  chd.m3.f <- as.formula(paste0("Surv(tchd, chdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk  + act + calor + alco + mifh + bmi +",model3.comp,"+
                    diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  
  # sensitivity analysis
  chd.m4.f <- as.formula(paste0("Surv(tchd, chdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk + act + calor + alco + mifh + bmi + strata(cacoall, cohort, endpoint)"))
  chd.m5.f <- as.formula(paste0("Surv(tchd, chdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk + act + calor + alco + mifh + bmi + 
                                 diab + htn + hcl + strata(cacoall, cohort, endpoint)"))
  
  
  str.m1.f <- as.formula(paste0("Surv(tstr, strcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk  + act + calor + alco + mifh +
                                 diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  str.m2.f <- as.formula(paste0("Surv(tstr, strcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk  + act + calor + alco + mifh + bmi + 
                    diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  str.m3.f <- as.formula(paste0("Surv(tstr, strcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk  + act + calor + alco + mifh + bmi +",model3.comp,"+
                    diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  
  # sensitivity analysis
  str.m4.f <- as.formula(paste0("Surv(tstr, strcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk + act + calor + alco + mifh + bmi + strata(cacoall, cohort, endpoint)"))
  str.m5.f <- as.formula(paste0("Surv(tstr, strcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk + act + calor + alco + mifh + bmi + 
                                 diab + htn + hcl + strata(cacoall, cohort, endpoint)"))
  
  dead.m1 <- coxph(dead.m1.f, data = xDT)
  dead.m2 <- coxph(dead.m2.f,data = xDT)
  dead.m3 <- coxph(dead.m3.f,data = xDT)
  dead.m4 <- coxph(dead.m4.f,data = xDT)
  dead.m5 <- coxph(dead.m5.f,data = xDT)
  
  dead_cvd.m1 <- coxph(dead_cvd.m1.f, data = xDT)
  dead_cvd.m2 <- coxph(dead_cvd.m2.f,data = xDT)
  dead_cvd.m3 <- coxph(dead_cvd.m3.f,data = xDT)
  dead_cvd.m4 <- coxph(dead_cvd.m4.f,data = xDT)
  dead_cvd.m5 <- coxph(dead_cvd.m5.f,data = xDT)
  
  cvd.m1 <- coxph(cvd.m1.f, data = xDT)
  cvd.m2 <- coxph(cvd.m2.f,data = xDT)
  cvd.m3 <- coxph(cvd.m3.f,data = xDT)
  cvd.m4 <- coxph(cvd.m4.f,data = xDT)
  cvd.m5 <- coxph(cvd.m5.f,data = xDT)
  
  chd.m1 <- coxph(chd.m1.f, data = xDT)
  chd.m2 <- coxph(chd.m2.f,data = xDT)
  chd.m3 <- coxph(chd.m3.f,data = xDT)
  chd.m4 <- coxph(chd.m4.f,data = xDT)
  chd.m5 <- coxph(chd.m5.f,data = xDT)
  
  str.m1 <- coxph(str.m1.f, data = xDT)
  str.m2 <- coxph(str.m2.f,data = xDT)
  str.m3 <- coxph(str.m3.f,data = xDT)
  str.m4 <- coxph(str.m4.f,data = xDT)
  str.m5 <- coxph(str.m5.f,data = xDT)
  
  result <- list(dead.m1,dead.m2,dead.m3,dead.m4,dead.m5,
                 dead_cvd.m1,dead_cvd.m2,dead_cvd.m3,dead_cvd.m4,dead_cvd.m5,
                 cvd.m1,cvd.m2,cvd.m3,cvd.m4,cvd.m5,
                 chd.m1,chd.m2,chd.m3,chd.m4,chd.m5,
                 str.m1,str.m2,str.m3,str.m4,str.m5)
  
  return(result)
}
PropCox.ov1yr <- function(xDT = dt.comb.fin.pred,xFeature = "Prediction_sc"){
  if(xFeature == "Prediction_sc"){
    model3.comp <- "phd_avg"
  } else{
    model3.comp <- "Prediction"
  }
  
  dead.m1.f <- as.formula(paste0("Surv(tdead, dead) ~ ", xFeature,
                                 " + agemo + white + fast + mvt + smk  + act + calor + alco +
                                 diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  dead.m2.f <- as.formula(paste0("Surv(tdead, dead) ~ ", xFeature,
                                 " + agemo + white + fast + mvt + smk  + act + calor + alco + bmi +
                                 diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  dead.m3.f <- as.formula(paste0("Surv(tdead, dead) ~ ", xFeature,
                                 " + agemo + white + fast + mvt + smk  + act + calor + alco + bmi +
                                 diab + htn + hcl + hbpmed + cholmed +",model3.comp,"+ strata(cacoall, cohort, endpoint)"))
  
  # sensitivity analysis
  dead.m4.f <- as.formula(paste0("Surv(tdead, dead) ~ ", xFeature,
                                 "+ agemo + white + fast + mvt + smk  + act + calor + alco + bmi + strata(cacoall, cohort, endpoint)"))
  dead.m5.f <- as.formula(paste0("Surv(tdead, dead) ~ ", xFeature,
                                 " + agemo + white + fast + mvt + smk + act + calor + alco + bmi + 
                                 diab + htn + hcl + strata(cacoall, cohort, endpoint)"))
  
  # cause specific death: cvd
  dead_cvd.m1.f <- as.formula(paste0("Surv(tdead, dead_cvd) ~ ", xFeature,
                                     " + agemo + white + fast + mvt + smk  + act + calor + alco + 
                                     diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  dead_cvd.m2.f <- as.formula(paste0("Surv(tdead, dead_cvd) ~ ", xFeature,
                                     " + agemo + white + fast + mvt + smk  + act + calor + alco + bmi +
                    diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  dead_cvd.m3.f <- as.formula(paste0("Surv(tdead, dead_cvd) ~ ", xFeature,
                                     " + agemo + white + fast + mvt + smk  + act + calor + alco + bmi +",model3.comp,"+
                    diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  
  # sensitivity analysis
  dead_cvd.m4.f <- as.formula(paste0("Surv(tdead, dead_cvd) ~ ", xFeature,
                                     " + agemo + white + fast + mvt + smk + act + calor + alco + bmi + strata(cacoall, cohort, endpoint)"))
  dead_cvd.m5.f <- as.formula(paste0("Surv(tdead, dead_cvd) ~ ", xFeature,
                                     " + agemo + white + fast + mvt + smk + act + calor + alco + bmi + 
                                 diab + htn + hcl + strata(cacoall, cohort, endpoint)"))
  
  cvd.m1.f <- as.formula(paste0("Surv(tcvd, cvdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk  + act + calor + alco + mifh +
                                 diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  cvd.m2.f <- as.formula(paste0("Surv(tcvd, cvdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk  + act + calor + alco + mifh + bmi + 
                    diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  cvd.m3.f <- as.formula(paste0("Surv(tcvd, cvdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk  + act + calor + alco + mifh + bmi +",model3.comp,"+
                    diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  
  # sensitivity analysis
  cvd.m4.f <- as.formula(paste0("Surv(tcvd, cvdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk + act + calor + alco + mifh + bmi + strata(cacoall, cohort, endpoint)"))
  cvd.m5.f <- as.formula(paste0("Surv(tcvd, cvdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk + act + calor + alco + mifh + bmi + 
                                 diab + htn + hcl + strata(cacoall, cohort, endpoint)"))
  
  
  
  chd.m1.f <- as.formula(paste0("Surv(tchd, chdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk  + act + calor + alco + mifh +
                                 diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  chd.m2.f <- as.formula(paste0("Surv(tchd, chdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk  + act + calor + alco + mifh + bmi + 
                    diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  chd.m3.f <- as.formula(paste0("Surv(tchd, chdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk  + act + calor + alco + mifh + bmi +",model3.comp,"+
                    diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  
  # sensitivity analysis
  chd.m4.f <- as.formula(paste0("Surv(tchd, chdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk + act + calor + alco + mifh + bmi + strata(cacoall, cohort, endpoint)"))
  chd.m5.f <- as.formula(paste0("Surv(tchd, chdcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk + act + calor + alco + mifh + bmi + 
                                 diab + htn + hcl + strata(cacoall, cohort, endpoint)"))
  
  
  str.m1.f <- as.formula(paste0("Surv(tstr, strcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk  + act + calor + alco + mifh +
                                 diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  str.m2.f <- as.formula(paste0("Surv(tstr, strcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk  + act + calor + alco + mifh + bmi + 
                    diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  str.m3.f <- as.formula(paste0("Surv(tstr, strcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk  + act + calor + alco + mifh + bmi +",model3.comp,"+
                    diab + htn + hcl + hbpmed + cholmed + strata(cacoall, cohort, endpoint)"))
  
  # sensitivity analysis
  str.m4.f <- as.formula(paste0("Surv(tstr, strcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk + act + calor + alco + mifh + bmi + strata(cacoall, cohort, endpoint)"))
  str.m5.f <- as.formula(paste0("Surv(tstr, strcase) ~ ", xFeature,
                                " + agemo + white + fast + mvt + smk + act + calor + alco + mifh + bmi + 
                                 diab + htn + hcl + strata(cacoall, cohort, endpoint)"))
  
  dead.m1 <- coxph(dead.m1.f, data = xDT[tdead > 12])
  dead.m2 <- coxph(dead.m2.f,data = xDT[tdead > 12])
  dead.m3 <- coxph(dead.m3.f,data = xDT[tdead > 12])
  dead.m4 <- coxph(dead.m4.f,data = xDT[tdead > 12])
  dead.m5 <- coxph(dead.m5.f,data = xDT[tdead > 12])
  
  dead_cvd.m1 <- coxph(dead_cvd.m1.f, data = xDT[tdead > 12])
  dead_cvd.m2 <- coxph(dead_cvd.m2.f,data = xDT[tdead > 12])
  dead_cvd.m3 <- coxph(dead_cvd.m3.f,data = xDT[tdead > 12])
  dead_cvd.m4 <- coxph(dead_cvd.m4.f,data = xDT[tdead > 12])
  dead_cvd.m5 <- coxph(dead_cvd.m5.f,data = xDT[tdead > 12])
  
  cvd.m1 <- coxph(cvd.m1.f, data = xDT[tcvd > 12])
  cvd.m2 <- coxph(cvd.m2.f,data = xDT[tcvd > 12])
  cvd.m3 <- coxph(cvd.m3.f,data = xDT[tcvd > 12])
  cvd.m4 <- coxph(cvd.m4.f,data = xDT[tcvd > 12])
  cvd.m5 <- coxph(cvd.m5.f,data = xDT[tcvd > 12])
  
  chd.m1 <- coxph(chd.m1.f, data = xDT[tchd > 12])
  chd.m2 <- coxph(chd.m2.f,data = xDT[tchd > 12])
  chd.m3 <- coxph(chd.m3.f,data = xDT[tchd > 12])
  chd.m4 <- coxph(chd.m4.f,data = xDT[tchd > 12])
  chd.m5 <- coxph(chd.m5.f,data = xDT[tchd > 12])
  
  str.m1 <- coxph(str.m1.f, data = xDT[tstr > 12])
  str.m2 <- coxph(str.m2.f,data = xDT[tstr > 12])
  str.m3 <- coxph(str.m3.f,data = xDT[tstr > 12])
  str.m4 <- coxph(str.m4.f,data = xDT[tstr > 12])
  str.m5 <- coxph(str.m5.f,data = xDT[tstr > 12])
  
  result <- list(dead.m1,dead.m2,dead.m3,dead.m4,dead.m5,
                 dead_cvd.m1,dead_cvd.m2,dead_cvd.m3,dead_cvd.m4,dead_cvd.m5,
                 cvd.m1,cvd.m2,cvd.m3,cvd.m4,cvd.m5,
                 chd.m1,chd.m2,chd.m3,chd.m4,chd.m5,
                 str.m1,str.m2,str.m3,str.m4,str.m5)
  
  return(result)
}

GetHR <- function(xMd = sg.models,xFeature = "Prediction_sc"){
  result <- lapply(xMd,function(yModel){
    md.summary <- summary(yModel)
    dt.result <- as.data.table(md.summary$conf.in,keep.rownames = T)[rn == xFeature,]
    dt.result$p.value <- md.summary$coefficients[xFeature,5]
    dt.result$n <- yModel$n
    dt.result$nevent <- yModel$nevent
    return(dt.result)
  })
  names(result) <- c("Total mortality model 1","Total mortality model 2","Total mortality model 3","Total mortality model 4","Total mortality model 5",
                     "CVD mortality model 1","CVD mortality model 2","CVD mortality model 3","CVD mortality model 4","CVD mortality model 5",
                     "CVD model 1","CVD model 2","CVD model 3","CVD model 4","CVD model 5",
                     "CHD model 1","CHD model 2","CHD model 3","CHD model 4","CHD model 5",
                     "Stroke model 1","Stroke model 2","Stroke model 3","Stroke model 4","Stroke model 5")
  result.dt <- rbindlist(result,idcol = T)
  
  result.dt[,HR:=sprintf("%.02f (%.02f-%.02f)",round(`exp(coef)`,2),round(`lower .95`,2),round(`upper .95`,2))]
  result.dt[,p.sign:=symnum(p.value, corr = FALSE, na = FALSE, 
                            cutpoints = c(0, 1e-04, 0.001, 0.01, 0.05, 1), 
                            symbols = c("p<0.0001", "p<0.001", "p<0.01", "p<0.05", "ns"))]
  result.dt[,p.sign:= ifelse(p.sign == "ns",round(p.value,2),p.sign)]
  
  result.dt[,p.exact:= sprintf("%.3f",p.value)]
  result.dt[p.value < 0.001,p.exact:= "<0.001"]
  
  return(result.dt)
}

sg.models <- PropCox(xDT = dt.comb.fin.pred,xFeature ="Prediction_sc")
sg.result <- GetHR(xMd = sg.models,xFeature = "Prediction_sc")

sg.models2 <- PropCox(xDT = dt.comb.fin.pred,xFeature ="phd_avg_sc")
sg.result2 <- GetHR(xMd = sg.models2,xFeature = "phd_avg_sc")


# ---------------------------------------------------------------------------- #
# report HR to a table
library(grid)

PrepareDT <- function(xDT = rbindlist(list(sg.result,sg.result2))){
  xDT[,model:=gsub(".*model ","",`.id`)]
  xDT[,outcome:=gsub(" model.*","",`.id`)]
  xDT[,text:=paste(HR,p.exact,sep = ", ")]
  xDT[,outcome:=factor(outcome,levels = c("CVD","CHD","Stroke","Total mortality","CVD mortality"))]
  xDT[,model:=factor(model,levels = rev(c("1","2","3","4","5")))]
  xDT[,model2:=dplyr::case_when((model == "1") ~ "MV",
                                (model == "2") ~ "MV + BMI",
                                (model == "3") ~ "MV + BMI + mutual adjustment",
                                (model == "4") ~ "MV + BMI - comorbidities",
                                (model == "5") ~ "MV + BMI - treatment")]
  xDT[,model2:=factor(model2,levels = rev(c("MV","MV + BMI",
                                            "MV + BMI + mutual adjustment",
                                            "MV + BMI - comorbidities",
                                            "MV + BMI - treatment")))]
  
  xDT[,rn2:=dplyr::case_when((rn == "Prediction_sc") ~ "Metabolomic",
                             (rn == "phd_avg_sc") ~ "Self-reported")]
  xDT[,rn2:=factor(rn2,levels = c("Metabolomic","Self-reported"))]
  
  xDT[,facet_name:= paste(outcome,"; n = ",formatC(nevent, format="d", big.mark=","),"/",
                          formatC(n, format="d", big.mark=","),sep = "")]
  
  return(xDT)
}
dt.report <- PrepareDT()
# dt.report[,p.sign := gsub("p<","<",p.sign)]

dt.report.wide1 <- dcast.data.table(dt.report,facet_name+model2~rn2,value.var = "HR")
dt.report.wide2 <- dcast.data.table(dt.report,facet_name+model2~rn2,value.var = "p.exact")
dt.report.wide <- merge(dt.report.wide1,dt.report.wide2,by = c("facet_name","model2"))
dt.report.wide[,model2:=factor(model2,levels = c("MV","MV + BMI",
                                                 "MV + BMI + mutual adjustment",
                                                 "MV + BMI - comorbidities",
                                                 "MV + BMI - treatment"))]

dt.report.wide.od <- dt.report.wide[order(facet_name,model2)]

cols <- c("facet_name","model2","Self-reported.x","Self-reported.y","Metabolomic.x","Metabolomic.y")
dt.report.wide.od2 <- dt.report.wide.od[,..cols]
fwrite(dt.report.wide.od2,file = "~/result/PHDsig_Prospective_Assoc_Report_6covs.csv")

# ---------------------------------------------------------------------------- #
# only consider cases incident after the first year of follow up
sg.models <- PropCox.ov1yr(xDT = dt.comb.fin.pred,xFeature ="Prediction_sc")
sg.result <- GetHR(xMd = sg.models,xFeature = "Prediction_sc")

sg.models2 <- PropCox.ov1yr(xDT = dt.comb.fin.pred,xFeature ="phd_avg_sc")
sg.result2 <- GetHR(xMd = sg.models2,xFeature = "phd_avg_sc")

dt.report <- PrepareDT()
# dt.report[,p.sign := gsub("p<","<",p.sign)]

dt.report.wide1 <- dcast.data.table(dt.report,facet_name+model2~rn2,value.var = "HR")
dt.report.wide2 <- dcast.data.table(dt.report,facet_name+model2~rn2,value.var = "p.exact")
dt.report.wide <- merge(dt.report.wide1,dt.report.wide2,by = c("facet_name","model2"))
dt.report.wide[,model2:=factor(model2,levels = c("MV","MV + BMI",
                                                 "MV + BMI + mutual adjustment",
                                                 "MV + BMI - comorbidities",
                                                 "MV + BMI - treatment"))]
dt.report.wide.od <- dt.report.wide[order(facet_name,model2)]

cols <- c("facet_name","model2","Self-reported.x","Self-reported.y","Metabolomic.x","Metabolomic.y")
dt.report.wide.od2 <- dt.report.wide.od[,..cols]
fwrite(dt.report.wide.od2,file = "~/result/PHDsig_Prospective_Assoc_Ov1yr_Report_6covs.csv")


# ---------------------------------------------------------------------------- #
# Check PH assumptions
PropCox.check <- function(xDT = dt.comb.fin.pred,xFeature = "Prediction_sc"){
  if(xFeature == "Prediction_sc"){
    model3.comp <- "phd_avg"
  } else{
    model3.comp <- "Prediction"
  }
  
  
  dead.m1.f <- as.formula(paste0("Surv(tdead, dead) ~ ", xFeature,
                                 " + agemo + strata(cacoall, cohort, endpoint)"))
  dead.m2.f <- as.formula(paste0("Surv(tdead, dead) ~ ", xFeature,
                                 " + agemo +white + fast + mvt + diab + htn + hcl + hbpmed +
                    cholmed + smk + bmi + act + calor + alco +
                    strata(cacoall, cohort, endpoint)"))
  dead.m3.f <- as.formula(paste0("Surv(tdead, dead) ~ ", xFeature,
                                 " + agemo +white + fast + mvt + diab + htn + hcl + hbpmed +
                    cholmed + smk + bmi + act + calor + alco +",model3.comp,"+
                    strata(cacoall, cohort, endpoint)"))
  
  # cause specific death: cvd
  dead_cvd.m1.f <- as.formula(paste0("Surv(tdead, dead_cvd) ~ ", xFeature,
                                     " + agemo + strata(cacoall, cohort, endpoint)"))
  dead_cvd.m2.f <- as.formula(paste0("Surv(tdead, dead_cvd) ~ ", xFeature,
                                     " + agemo +white + fast + mvt + diab + htn + hcl + hbpmed +
                    cholmed + smk + bmi + act + calor + alco +
                    strata(cacoall, cohort, endpoint)"))
  dead_cvd.m3.f <- as.formula(paste0("Surv(tdead, dead_cvd) ~ ", xFeature,
                                     " + agemo +white + fast + mvt + diab + htn + hcl + hbpmed +
                    cholmed + smk + bmi + act + calor + alco +",model3.comp,"+
                    strata(cacoall, cohort, endpoint)"))
  
  
  cvd.m1.f <- as.formula(paste0("Surv(tcvd, cvdcase) ~ ", xFeature,
                                " + agemo + strata(cacoall, cohort, endpoint)"))
  cvd.m2.f <- as.formula(paste0("Surv(tcvd, cvdcase) ~ ", xFeature,
                                " + agemo +white + fast + mvt + diab + htn + hcl + hbpmed +
                    cholmed + smk + bmi + act + calor + alco +  mifh +
                    strata(cacoall, cohort, endpoint)"))
  cvd.m3.f <- as.formula(paste0("Surv(tcvd, cvdcase) ~ ", xFeature,
                                " + agemo +white + fast + mvt + diab + htn + hcl + hbpmed +
                    cholmed + smk + bmi + act + calor + alco +  mifh +",model3.comp,"+
                    strata(cacoall, cohort, endpoint)"))
  
  
  chd.m1.f <- as.formula(paste0("Surv(tchd, chdcase) ~ ", xFeature,
                                " + agemo + strata(cacoall, cohort, endpoint)"))
  chd.m2.f <- as.formula(paste0("Surv(tchd, chdcase) ~ ", xFeature,
                                " + agemo +white + fast + mvt + diab + htn + hcl + hbpmed +
                    cholmed + smk + bmi + act + calor + alco +  mifh +
                    strata(cacoall, cohort, endpoint)"))
  chd.m3.f <- as.formula(paste0("Surv(tchd, chdcase) ~ ", xFeature,
                                " + agemo +white + fast + mvt + diab + htn + hcl + hbpmed +
                    cholmed + smk + bmi + act + calor + alco +  mifh +",model3.comp,"+
                    strata(cacoall, cohort, endpoint)"))
  
  
  str.m1.f <- as.formula(paste0("Surv(tstr, strcase) ~ ", xFeature,
                                " + agemo + strata(cacoall, cohort, endpoint)"))
  str.m2.f <- as.formula(paste0("Surv(tstr, strcase) ~ ", xFeature,
                                " + agemo +white + fast + mvt + diab + htn + hcl + hbpmed +
                    cholmed + smk + bmi + act + calor + alco +  mifh +
                    strata(cacoall, cohort, endpoint)"))
  str.m3.f <- as.formula(paste0("Surv(tstr, strcase) ~ ", xFeature,
                                " + agemo +white + fast + mvt + diab + htn + hcl + hbpmed +
                    cholmed + smk + bmi + act + calor + alco +  mifh +",model3.comp,"+
                    strata(cacoall, cohort, endpoint)"))
  
  
  dead.m1 <- coxph(dead.m1.f, data = xDT)
  dead.m2 <- coxph(dead.m2.f,data = xDT)
  dead.m3 <- coxph(dead.m3.f,data = xDT)
  
  dead_cvd.m1 <- coxph(dead_cvd.m1.f, data = xDT)
  dead_cvd.m2 <- coxph(dead_cvd.m2.f,data = xDT)
  dead_cvd.m3 <- coxph(dead_cvd.m3.f,data = xDT)
  
  cvd.m1 <- coxph(cvd.m1.f, data = xDT)
  cvd.m2 <- coxph(cvd.m2.f,data = xDT)
  cvd.m3 <- coxph(cvd.m3.f,data = xDT)
  
  chd.m1 <- coxph(chd.m1.f, data = xDT)
  chd.m2 <- coxph(chd.m2.f,data = xDT)
  chd.m3 <- coxph(chd.m3.f,data = xDT)
  
  str.m1 <- coxph(str.m1.f, data = xDT)
  str.m2 <- coxph(str.m2.f,data = xDT)
  str.m3 <- coxph(str.m3.f,data = xDT)
  
  phtest.dead.m1 <- cox.zph(dead.m1)
  phtest.dead.m2 <- cox.zph(dead.m2)
  phtest.dead.m3 <- cox.zph(dead.m3)
  phtest.dead_cvd.m1 <- cox.zph(dead_cvd.m1)
  phtest.dead_cvd.m2 <- cox.zph(dead_cvd.m2)
  phtest.dead_cvd.m3 <- cox.zph(dead_cvd.m3)
  phtest.cvd.m1 <- cox.zph(cvd.m1)
  phtest.cvd.m2 <- cox.zph(cvd.m2)
  phtest.cvd.m3 <- cox.zph(cvd.m3)
  phtest.chd.m1 <- cox.zph(chd.m1)
  phtest.chd.m2 <- cox.zph(chd.m2)
  phtest.chd.m3 <- cox.zph(chd.m3)
  phtest.str.m1 <- cox.zph(str.m1)
  phtest.str.m2 <- cox.zph(str.m2)
  phtest.str.m3 <- cox.zph(str.m3)
  
  result <- list(phtest.dead.m1, phtest.dead.m2, phtest.dead.m3, phtest.dead_cvd.m1, phtest.dead_cvd.m2,
                 phtest.dead_cvd.m3, phtest.cvd.m1, phtest.cvd.m2, phtest.cvd.m3, phtest.chd.m1, phtest.chd.m2, 
                 phtest.chd.m3, phtest.str.m1, phtest.str.m2, phtest.str.m3)
  return(result)
}
GetCheck.rslt <- function(xMd = phtests,xFeature = "Prediction_sc"){
  result <- lapply(xMd,function(yModel){
    dt.result <- as.data.table(yModel$table,keep.rownames = T)
    return(dt.result)
  })
  names(result) <- c("Total\nmortality model 1","Total\nmortality model 2","Total\nmortality model 3",
                     "CVD\nmortality model 1","CVD\nmortality model 2","CVD\nmortality model 3",
                     "CVD model 1","CVD model 2","CVD model 3",
                     "CHD model 1","CHD model 2","CHD model 3","Stroke model 1","Stroke model 2","Stroke model 3")
  result.dt <- rbindlist(result,idcol = T)
  
  result.dt[,p.sign:=symnum(p, corr = FALSE, na = FALSE, 
                            cutpoints = c(0, 1e-04, 0.001, 0.01, 0.05, 1), 
                            symbols = c("p<0.0001", "p<0.001", "p<0.01", "p<0.05", "ns"))]
  result.dt[,p.sign:= ifelse(p.sign == "ns",round(p,2),p.sign)]
  result.dt[,feature:=xFeature]
  result.dt[,model:=gsub(".*model ","",`.id`)]
  result.dt[,outcome:=gsub(" model.*","",`.id`)]
  
  return(result.dt)
}

phtests <- PropCox.check(xDT = dt.comb.fin.pred,xFeature ="Prediction_sc")
phtest.rslt<- GetCheck.rslt(xMd = phtests,xFeature = "Prediction_sc")

phtest.rslt.sig <- phtest.rslt[p < 0.05]
phtest.rslt.sig.uq <- phtest.rslt.sig[!duplicated(phtest.rslt.sig[,c("outcome","rn")])]

fwrite(phtest.rslt.sig.uq,file = "~/result/PHDsig_Prospective_Assoc_LOOCV_AssumptionCheck_6covs.csv")



