writeLines(sprintf("Start time: %s",Sys.time()))

# ---------------------------------------------------------------------------- #
# LOOCV for training set
# ---------------------------------------------------------------------------- #
library(data.table)
library(glmnet)
library(caret)
library(parallel)
library(Metrics)


# Get residual of metabolomic data
set.seed(2024)
dt.comb.re <- readRDS("~/data/NHS12HPFS_TraVal_Rsd_6covs.RDS")
trndt <- dt.comb.re[Tra_Val == "Training"]
valdt <- dt.comb.re[Tra_Val == "Validation"]

# phdi.partialcor <- fread("~/data/PHDI_Metabolites_PartialCorr.csv")
# metabolites <- phdi.partialcor$Feature

metabolites <- colnames(trndt)[grepl("reHMDB",colnames(trndt))]

result <- readRDS("~/data/result/Model_10foldCV_Mode_6covs.RDS")
model.performance <- result$performance
model.dt <- result$model


# ---------------------------------------------------------------------------- #
# Final prediction: testing set using the model computed with best lambda
# Training set using the LOOCV
t1 <- Sys.time()
GetPred.loocv <- function(xMet){
  cols <- c("newid","phd_avg",xMet)
  
  # remove rows with NA
  dt.sub <- trndt[complete.cases(trndt[,..cols]),..cols]
  
  set.seed(1234)
  result.list <- mclapply(unique(dt.sub$newid),function(xSubj){
    # 10-fold CV for lambda selection
    cv.fit <- cv.glmnet(as.matrix(dt.sub[newid != xSubj,..xMet]), unlist(dt.sub[newid != xSubj,"phd_avg"]), 
                        nfolds=10, alpha=0.5, family="gaussian")
    lambda.1se <- cv.fit$lambda.1se # conservative choice
    pred <- predict(cv.fit, dt.sub[newid == xSubj,..xMet], type="response", s=lambda.1se) 
    rm(cv.fit)
    pred.dt <- data.table(newid = xSubj, Tra_Val="Training", Prediction = pred[1,1])
    return(pred.dt)
  },mc.cores = 30)
  result <- rbindlist(result.list)
  return(result)
}
pred.train <- GetPred.loocv(xMet = metabolites)
t2 <- Sys.time()
t2 - t1

GetPred <- function(){
  dt.perf.best <- model.performance[comment == "Best",]
  
  dt.model <- model.dt[iter == unique(dt.perf.best$iter) &
                         lambda == unique(dt.perf.best$lambda)]
  model.features <- dt.model$Feature[-1]
  
  cols <- c("newid","phd_avg",model.features)
  valdt.sub <- valdt[,..cols]
  valdt.sub.cp <- valdt.sub[complete.cases(valdt.sub)]
  valdt.pred <- dt.model$coeff[1] + as.matrix(valdt.sub.cp[,..model.features]) %*% dt.model$coeff[-1]
  
  pred.val <- data.table(newid = valdt.sub.cp$newid,
                         Tra_Val = rep("Validation",nrow(valdt.sub.cp)),
                         Prediction = valdt.pred[,1])
  dt.pred <- rbindlist(list(pred.train,pred.val))
  
  return(dt.pred)
}
pred.final <- GetPred()
saveRDS(pred.final,"~/data/result/NHS12HPFS_LOOCV_prediction_Mode_6covs.RDS")

writeLines(sprintf("End time: %s",Sys.time()))
