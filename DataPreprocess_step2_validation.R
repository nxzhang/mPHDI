writeLines(sprintf("Start time: %s",Sys.time()))

# ---------------------------------------------------------------------------- #
# preprocess sample data [within each dataset]
# 4. z-score within labcode
# 5. missing value imputation: Random forest
# ---------------------------------------------------------------------------- #
library(data.table)
library(missRanger)

dt.comb.filter <- readRDS("~/data/NHS12HPFS_final_log2.RDS")

set.seed(2025)

# missing value imputation: RF
ImputeNA <- function(xDT = dt.comb.filter){
  dt <- copy(xDT)
  metabolites <- colnames(dt)[grepl("HMDB",colnames(dt))]
  
  # z-score for each metabolite within each labcode
  dt[,(metabolites):=lapply(.SD,scale),.SDcols = metabolites,by = labcode]
  
  # random forest
  dt.met.fillNA <- missRanger(dt[,..metabolites], num.trees = 100, seed=1234)
  
  # combine covariates and NA imputed data
  cols <- colnames(dt)[!grepl("HMDB",colnames(dt))]
  dt.final <- cbind(dt[,..cols],dt.met.fillNA)
  
  return(dt.final)
}

valdt.fillNA <- ImputeNA(xDT = dt.comb.filter[Tra_Val == "Validation",])

saveRDS(valdt.fillNA,"~/data/NHS12HPFS_validation.RDS")
