writeLines(sprintf("Start time: %s",Sys.time()))

# ---------------------------------------------------------------------------- #
# Construct metabolic signature on three cohorts: Elastic Net
# Best model with mode of selected features and max mean of R2
# ---------------------------------------------------------------------------- #
library(data.table)
library(glmnet)
library(caret)
library(parallel)
library(Metrics)
library(dplyr)

set.seed(2024)

trndt <- readRDS("~/data/NHS12HPFS_train.RDS")
valdt <- readRDS("~/data/NHS12HPFS_validation.RDS")

cols <- c("white", "fast", "mvt", "htn", "hcl",  "hbpmed", "cholmed", "smk","cacoall","cohort","endpoint") 
trndt[,(cols):=lapply(.SD,function(x)factor(x)),.SDcols = cols]
valdt[,(cols):=lapply(.SD,function(x)factor(x)),.SDcols = cols]

# covariate with NAs: fill with median 
trndt[,act:=ifelse(is.na(act),median(act,na.rm = T),act)]
trndt[,bmi:=ifelse(is.na(bmi),median(bmi,na.rm = T),bmi)]
trndt[,calor:=ifelse(is.na(calor),median(calor,na.rm = T),calor)]
trndt[,alco:=ifelse(is.na(alco),median(alco,na.rm = T),alco)]

valdt[,act:=ifelse(is.na(act),median(act,na.rm = T),act)]
valdt[,bmi:=ifelse(is.na(bmi),median(bmi,na.rm = T),bmi)]
valdt[,calor:=ifelse(is.na(calor),median(calor,na.rm = T),calor)]
valdt[,alco:=ifelse(is.na(alco),median(alco,na.rm = T),alco)]

# combined
dt.comb.fin <- rbindlist(list(trndt,valdt),use.names = T,fill = T,idcol = T)
saveRDS(dt.comb.fin,"~/data/NHS12HPFS_TraVal.RDS")

metabolites <- colnames(trndt)[grepl("HMDB",colnames(trndt))]
# get risiduals of metabolites
GetRsd <- function(xDT){
  dt <- copy(xDT)
  invisible(lapply(metabolites,function(xMet){
    m.f <- as.formula(paste0(xMet, "~   agemo + white + fast + mvt  + smk +  alco"))
    m <- lm(m.f,data = dt)
    
    dt[,paste0("re",xMet):= residuals(m)]
  }))
  return(dt)
}

trndt.re <- GetRsd(trndt)
valdt.re <- GetRsd(valdt)
dt.comb.re <- rbindlist(list(trndt.re,valdt.re),use.names = T,fill = T,idcol = T)
saveRDS(dt.comb.re,"~/data/NHS12HPFS_TraVal_Rsd_6covs.RDS")

dt.comb.re <- readRDS("~/data/NHS12HPFS_TraVal_Rsd_6covs.RDS")
metabolites.re <- paste0("re",metabolites)

# 100X 10-fold CV to predict: phd_avg
GetModel <- function(xDT,xMet){
  
  dt.train <- xDT[Tra_Val == "Training"]
  
  # remove rows with NA
  cols <- c("newid","phd_avg",xMet)
  nrow(dt.train[!complete.cases(dt.train[,..cols]), ..cols])
  dt.sub <- dt.train[complete.cases(dt.train[,..cols]), ..cols]
  
  result.list <- mclapply(1:100,function(i){
    
    set.seed(1234+i)
    # 10-fold CV for lambda selection
    cv.fit <- cv.glmnet(as.matrix(dt.sub[,..xMet]), unlist(dt.sub[,"phd_avg"]), 
                        nfolds=10, alpha=0.5, family="gaussian")
    lambda.1se <- cv.fit$lambda.1se # conservative choice
    
    # to get the performance of each fold
    folds <- createFolds(dt.sub$newid, k = 10, list = TRUE, returnTrain = FALSE) # indices
    cv.perf <- rbindlist(lapply(1:10,function(xFold){
      test.subj <- dt.sub$newid[folds[[xFold]]]
      train.subj <- setdiff(dt.sub$newid,test.subj)
      
      test.dt <- dt.sub[newid %in% test.subj,]
      train.dt <- dt.sub[newid %in% train.subj,]
      
      # retrain with selected lambda
      en.model <- glmnet(as.matrix(train.dt[,..xMet]), unlist(train.dt[,"phd_avg"]), alpha = 0.5)
      # predictions
      test.pred <- predict(en.model, s = lambda.1se, newx = as.matrix(test.dt[,..xMet]))
      
      # Calculate residuals
      residuals <- unlist(test.dt[,"phd_avg"]) - test.pred
      
      # Calculate R-squared
      SS_res <- sum(residuals^2)
      SS_tot <- sum((unlist(test.dt[,"phd_avg"]) - mean(unlist(test.dt[,"phd_avg"])))^2)
      r_squared <-  1 - SS_res / SS_tot
      
      # Calculate Adjusted R-squared
      n <- length(unlist(test.dt[,"phd_avg"]))
      p <- sum(coef(en.model, s = lambda.1se) != 0) - 1
      
      perf.dt <- data.table(iter=i,fold=xFold,lambda = lambda.1se,
                            r.squared = r_squared,
                            r.squared.adj = 1 - (1 - r_squared) * (n - 1) / (n - p - 1),
                            mse = mse(unlist(test.dt[,"phd_avg"]), test.pred),
                            rmse = rmse(unlist(test.dt[,"phd_avg"]), test.pred))
      return(perf.dt)
    }))
    
    # retrain with selected lambda
    en.model <- glmnet(as.matrix(dt.sub[,..xMet]),unlist(dt.sub[,"phd_avg"]),
                       family="gaussian", alpha=0.5) 
    coeff.min <- coef(en.model, s = lambda.1se)
    coeff.min.dt <- data.table(iter = i, lambda = lambda.1se,
                               Feature = rownames(as.data.frame(as.matrix(coeff.min))),
                               coeff = as.data.frame(as.matrix(coeff.min))[,1])[abs(coeff) > 0]
    
    cv.perf$nof <- nrow(coeff.min.dt) - 1
    
    # performance table
    result <- list(coeff.min.dt,cv.perf)
    names(result) <- c("model","performance")
    return(result)
  },mc.cores = 10)
  model.comb <- rbindlist(lapply(result.list, function(x){x$model}))
  performance.comb <- rbindlist(lapply(result.list, function(x){x$performance}))
  
  result <- list("model"=model.comb,"performance"=performance.comb)
  return(result)
}
result <- GetModel(xDT = trndt.re, xMet = metabolites.re)

dt.perf <- result$performance
dt.perf.stat <- dt.perf[,.(r2mean=mean(r.squared),r2sd=sd(r.squared),msemean=mean(mse)),
                        by=list(iter,lambda,nof)]

table(dt.perf.stat$nof)

nf.oi <- as.numeric(names(sort(-table(dt.perf.stat$nof)))[1])
nf.oi

# Best model: mode of selected features and max mean r2
dt.perf.best <- dt.perf.stat[nof == nf.oi][r2mean == max(r2mean,na.rm = T),]

result$model[iter == dt.perf.best$iter & lambda == dt.perf.best$lambda, comment:= "Best"]
result$performance[iter == dt.perf.best$iter & lambda == dt.perf.best$lambda, comment:= "Best"]
saveRDS(result,"~/data/result/Model_10foldCV_Mode_6covs.RDS")


writeLines(sprintf("End time: %s",Sys.time()))

