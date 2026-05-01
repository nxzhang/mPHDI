writeLines(sprintf("Start time: %s",Sys.time()))

# ---------------------------------------------------------------------------- #
# preprocess sample data
# 1. baseline PHDI as the average of two nearest questionnaires
# 2. remove metabolites and samples with low detection rate (25%) ...
# 3. log2-transform highly skewed metabolites
# 4. z-score within labcode
# 5. missing value imputation: Random forest
# ---------------------------------------------------------------------------- #
library(data.table)
library(missRanger)

nhs1 <- fread("~/data/NHS.csv")

nhs1[bldyr < 91,
     `:=` (calor = dplyr::case_when(!is.na(calor86n) & !is.na(calor90n) ~ (calor86n + calor90n)/2,
                                    !is.na(calor86n) & is.na(calor90n) ~ calor86n,
                                    is.na(calor86n) & !is.na(calor90n) ~ calor90n),
           phd_avg = dplyr::case_when(!is.na(phd_86) & !is.na(phd_90) ~ (phd_86 + phd_90)/2,
                                      !is.na(phd_86) & is.na(phd_90) ~ phd_86,
                                      is.na(phd_86) & !is.na(phd_90) ~ phd_90))]
nhs1[bldyr >= 91,
     `:=` (calor = dplyr::case_when(!is.na(calor90n) & !is.na(calor94n) ~ (calor90n + calor94n)/2,
                                    !is.na(calor90n) & is.na(calor94n) ~ calor90n,
                                    is.na(calor90n) & !is.na(calor94n) ~ calor94n),
           phd_avg = dplyr::case_when(!is.na(phd_90) & !is.na(phd_94) ~ (phd_90 + phd_94)/2,
                                      !is.na(phd_90) & is.na(phd_94) ~ phd_90,
                                      is.na(phd_90) & !is.na(phd_94) ~ phd_94))]
nhs1.cp <- nhs1[complete.cases(phd_avg)]
sum(is.na(nhs1$phd_avg))
# samples without phd_avg

nhs2 <- fread("~/data/NHS2.csv")

nhs2[bldyr < 100,
     `:=` (calor = dplyr::case_when(!is.na(calor95n) & !is.na(calor99n) ~ (calor95n + calor99n)/2,
                                    !is.na(calor95n) & is.na(calor99n) ~ calor95n,
                                    is.na(calor95n) & !is.na(calor99n) ~ calor99n),
           phd_avg = dplyr::case_when(!is.na(phd_95) & !is.na(phd_99) ~ (phd_95 + phd_99)/2,
                                      !is.na(phd_95) & is.na(phd_99) ~ phd_95,
                                      is.na(phd_95) & !is.na(phd_99) ~ phd_99))]
nhs2[bldyr >= 100,
     `:=` (calor = dplyr::case_when(!is.na(calor99n) & !is.na(calor03n) ~ (calor99n + calor03n)/2,
                                    !is.na(calor99n) & is.na(calor03n) ~ calor99n,
                                    is.na(calor99n) & !is.na(calor03n) ~ calor03n),
           phd_avg = dplyr::case_when(!is.na(phd_99) & !is.na(phd_03) ~ (phd_99 + phd_03)/2,
                                      !is.na(phd_99) & is.na(phd_03) ~ phd_99,
                                      is.na(phd_99) & !is.na(phd_03) ~ phd_03))]
nhs2.cp <- nhs2[complete.cases(phd_avg)]
sum(is.na(nhs2$phd_avg))
# samples without phd_avg

hpfs <- fread("~/data/HPFS.csv")

hpfs[bldyr < 95,
     `:=` (calor = dplyr::case_when(!is.na(calor90n) & !is.na(calor94n) ~ (calor90n + calor94n)/2,
                                    !is.na(calor90n) & is.na(calor94n) ~ calor90n,
                                    is.na(calor90n) & !is.na(calor94n) ~ calor94n),
           phd_avg = dplyr::case_when(!is.na(phd_90) & !is.na(phd_94) ~ (phd_90 + phd_94)/2,
                                      !is.na(phd_90) & is.na(phd_94) ~ phd_90,
                                      is.na(phd_90) & !is.na(phd_94) ~ phd_94))]
hpfs[bldyr >= 95 & bldyr < 99,
     `:=` (calor = dplyr::case_when(!is.na(calor94n) & !is.na(calor98n) ~ (calor94n + calor98n)/2,
                                    !is.na(calor94n) & is.na(calor98n) ~ calor94n,
                                    is.na(calor94n) & !is.na(calor98n) ~ calor98n),
           phd_avg = dplyr::case_when(!is.na(phd_94) & !is.na(phd_98) ~ (phd_94 + phd_98)/2,
                                      !is.na(phd_94) & is.na(phd_98) ~ phd_94,
                                      is.na(phd_94) & !is.na(phd_98) ~ phd_98))]
hpfs.cp <- hpfs[complete.cases(phd_avg)]
sum(is.na(hpfs$phd_avg))
# samples without phd_avg


dt.list <- list(NHS1 = nhs1.cp, NHS2 = nhs2.cp, HPFS = hpfs.cp)
dt.comb <- rbindlist(dt.list,use.names = T,fill = T,idcol = T)
dt.comb$cohort <- dt.comb$`.id`
dt.comb$cohort <- factor(dt.comb$cohort,levels = c("NHS1","NHS2","HPFS"))
dt.comb$`.id` <- NULL
dt.comb$cohort2 <- NULL

metabolites <- colnames(dt.comb)[grepl("HMDB",colnames(dt.comb))]
dt.comb[,(metabolites) := lapply(.SD,as.double),.SDcols = metabolites]

# ---------------------------------------------------------------------------- #
# food group data
# for each food group, calculate partial spearman correlation with PHD score
cols <- colnames(dt.comb)[grep("phd_",colnames(dt.comb))]
cols2 <- unique(gsub("[0-9].*","",cols))
fdgps <- setdiff(unique(gsub("I$","",cols2)),c("phd_","phd_avg"))
fdgps.index <- paste(fdgps,"I",sep = "")

fdgps.avg <- c(paste(c(fdgps,"phd"),"_avg",sep = ""))
fdgpsI.avg <- c(paste(c(fdgps.index,"phd"),"_avg",sep = ""))

fdgps.info <- data.table(food_group = fdgps.avg,
                         food_group_index = fdgpsI.avg,
                         name = c("Whole grains", "Starchy vegetables", "Vegetables", 
                                  "Whole fruits", "Dairy", "Red/processed meat", "Poultry",
                                  "Eggs", "Fish", "Nuts and seeds", "Legumes", "Soy",
                                  "Unsaturated oils", "Saturated oils, transfat", 
                                  "Added sugar and fruit juices","PHDI"))


# average of each food group
GetFoodGp <- function(xGP = "phd_whgrn"){
  dt.comb[bldyr < 91 & cohort == "NHS1",
          paste(xGP,"_avg",sep = ""):=
            dplyr::case_when(!is.na(get(paste0(xGP,86))) & !is.na(get(paste0(xGP,90))) ~ (get(paste0(xGP,86)) + get(paste0(xGP,90)))/2,
                             !is.na(get(paste0(xGP,86))) & is.na(get(paste0(xGP,90)))  ~ get(paste0(xGP,86)),
                             is.na(get(paste0(xGP,86))) & !is.na(get(paste0(xGP,90))) ~ get(paste0(xGP,90)))]
  dt.comb[bldyr >= 91 & cohort == "NHS1",
          paste(xGP,"_avg",sep = ""):=
            dplyr::case_when(!is.na(get(paste0(xGP,94))) & !is.na(get(paste0(xGP,90))) ~ (get(paste0(xGP,94)) + get(paste0(xGP,90)))/2,
                             !is.na(get(paste0(xGP,94))) & is.na(get(paste0(xGP,90)))  ~ get(paste0(xGP,94)),
                             is.na(get(paste0(xGP,94))) & !is.na(get(paste0(xGP,90))) ~ get(paste0(xGP,90)))]
  dt.comb[bldyr < 100 & cohort == "NHS2",
          paste(xGP,"_avg",sep = ""):=
            dplyr::case_when(!is.na(get(paste0(xGP,95))) & !is.na(get(paste0(xGP,99))) ~ (get(paste0(xGP,95)) + get(paste0(xGP,99)))/2,
                             !is.na(get(paste0(xGP,95))) & is.na(get(paste0(xGP,99)))  ~ get(paste0(xGP,95)),
                             is.na(get(paste0(xGP,95))) & !is.na(get(paste0(xGP,99))) ~ get(paste0(xGP,99)))]
  dt.comb[bldyr >= 100 & cohort == "NHS2",
          paste(xGP,"_avg",sep = ""):=
            dplyr::case_when(!is.na(get(paste0(xGP,"03"))) & !is.na(get(paste0(xGP,99))) ~ (get(paste0(xGP,"03")) + get(paste0(xGP,99)))/2,
                             !is.na(get(paste0(xGP,"03"))) & is.na(get(paste0(xGP,99)))  ~ get(paste0(xGP,"03")),
                             is.na(get(paste0(xGP,"03"))) & !is.na(get(paste0(xGP,99))) ~ get(paste0(xGP,99)))]
  dt.comb[bldyr < 95 & cohort == "HPFS",
          paste(xGP,"_avg",sep = ""):=
            dplyr::case_when(!is.na(get(paste0(xGP,90))) & !is.na(get(paste0(xGP,94))) ~ (get(paste0(xGP,90)) + get(paste0(xGP,94)))/2,
                             !is.na(get(paste0(xGP,90))) & is.na(get(paste0(xGP,94)))  ~ get(paste0(xGP,90)),
                             is.na(get(paste0(xGP,90))) & !is.na(get(paste0(xGP,94))) ~ get(paste0(xGP,94)))]
  dt.comb[bldyr >= 95 & bldyr < 99 & cohort == "HPFS",
          paste(xGP,"_avg",sep = ""):=
            dplyr::case_when(!is.na(get(paste0(xGP,98))) & !is.na(get(paste0(xGP,94))) ~ (get(paste0(xGP,98)) + get(paste0(xGP,94)))/2,
                             !is.na(get(paste0(xGP,98))) & is.na(get(paste0(xGP,94)))  ~ get(paste0(xGP,98)),
                             is.na(get(paste0(xGP,98))) & !is.na(get(paste0(xGP,94))) ~ get(paste0(xGP,94)))]
  
}
invisible(lapply(fdgps, GetFoodGp))
invisible(lapply(fdgps.index, GetFoodGp))

saveRDS(dt.comb,"~/data/NHS12HPFS_raw.RDS")

# ---------------------------------------------------------------------------- #
# Description Analysis: sample size? distribution?
met.info <- fread("~/data/MetabolitesAll_info.csv")

# randomly split dt.comb.fin into train set and validation set
set.seed(2024)
trndt <- dt.comb[sample(1:nrow(dt.comb), size = floor(0.7*nrow(dt.comb)))]
valdt <- dt.comb[!(newid %in% trndt$newid),]
trn.sps <- trndt$newid
val.sps <- valdt$newid

my.summary <- function(x,...){
  list(mean= round(mean(x, na.rm=T),2),
       sd=round(sd(x, na.rm=T),2),
       median=round(median(x, na.rm=T),2),
       min=round(min(x, na.rm=T),2),
       max=round(max(x,na.rm=T),2), 
       NAs=sum(is.na(x)),
       NAratio=sum(is.na(x))/length(x))
}


# remove metabolites and samples with low quality
# log2-transform for highly skewed metabolites
FilterDT <- function(xDT = dt.comb){
  dt <- copy(xDT)
  metabolites <- colnames(dt)[grepl("HMDB",colnames(dt))]
  dt.met <- dt[,..metabolites]
  # plot(density(colMeans(is.na(dt.met))))
  
  # 1. remove metabolites with lowdtc, highcv and low
  dt.stat <- data.table(t(dt.met[,lapply(.SD,my.summary),.SDcols = metabolites]),keep.rownames = T)
  colnames(dt.stat)[-1] <- c("mean","sd","median","min","max","NAs","NAratio")
  dt.stat <- dt.stat[, lapply(.SD, unlist)]
  
  met.lowdtc <- metabolites[which(colMeans(is.na(dt.met)) >= 0.25)]
  met.highcv <- met.info[!(hmdb_id %in% met.lowdtc) & mean_cv > 30 & hmdb_id %in% metabolites]$hmdb_id
  met.lowicc <- met.info[!(hmdb_id %in% c(met.lowdtc,met.highcv)) & mean_icc < 0.3 & hmdb_id %in% metabolites]$hmdb_id
  
  met.keep <- metabolites[!(metabolites %in% c(met.lowdtc,met.highcv,met.lowicc))]
  
  dt.stat.keep <- dt.stat[rn %in% met.keep]
  # met.info[hmdb_id %in% met.keep,.N,by = "sub_class_metabolon"][order(N)]
  
  # 2. How many samples?
  # remove samples with all NaN metabolites
  dt.met2 <- dt.met[,..met.keep]
  # plot(density(rowMeans(is.na(dt.met2))))
  sp.lowdtc <- dt$newid[rowMeans(is.na(dt.met2)) >= 0.3] # 0 samples
  
  # print stat info
  writeLines(sprintf("All metabolites: %d\n Low detection rate: %d\n High CV: %d\n Low ICC: %d\n After filtering: %d\nSamples :%d\n Low detection rate: %d",
                     length(metabolites),length(met.lowdtc),length(met.highcv),length(met.lowicc),
                     length(met.keep),length(dt$newid),length(sp.lowdtc)))
  
  
  # after filtering out metabolites and samples
  cols <- c(colnames(dt)[!grepl("HMDB",colnames(dt))],met.keep)
  dt.tokp <- dt[!newid %in% sp.lowdtc,..cols]
  
  
  # check skewness of metabolites
  met.skew <- dt.tokp[,lapply(.SD,function(x)e1071::skewness(as.numeric(x),na.rm=T)),.SDcols = met.keep]
  met.skew.tolog <- names(met.skew)[abs(met.skew) >= 2]
  
  
  # log2 transform of highly skewed metabolites
  dt.tokp[,(met.skew.tolog):=lapply(.SD,function(x)log2(x)),.SDcols = met.skew.tolog]
  
  
  return(dt.tokp)
}


dt.comb.filter <- FilterDT(xDT = dt.comb)
dt.comb.filter[newid %in% trn.sps, Tra_Val := "Training"]
dt.comb.filter[newid %in% val.sps, Tra_Val := "Validation"]

saveRDS(dt.comb.filter,"~/data/NHS12HPFS_final_log2.RDS")


writeLines(sprintf("End time: %s",Sys.time()))









