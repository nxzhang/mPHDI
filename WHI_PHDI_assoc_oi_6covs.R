writeLines(sprintf("Start time: %s",Sys.time()))

# ---------------------------------------------------------------------------- #
# WHI PHDI prediction and association
# ---------------------------------------------------------------------------- #

library(data.table)
library(ggplot2)
library(grid)
library(survival)
library(dplyr)

set.seed(2024)
WHI.cov <- fread("~/data/WHI_final.csv")
WHI.cov[SMOKING == "",SMOKING:="Never Smoked"]
WHI.cov[HYPT == "",HYPT:="No"]
WHI.cov[is.na(HICHOLRP),HICHOLRP:=0]

whi.met.sp <- fread("~/data/WHI/BA24/BAA24_CaseControl_04Jun2019.csv")
colnames(whi.met.sp)[grepl("ID",colnames(whi.met.sp))] <- "ID"

WHI.cov[is.na(cvdfh),cvdfh := 0]
WHI.cov[DIAB == ""|is.na(DIAB),DIAB:= "No"]

cols <- c("white","F45MULTI","HYPT","HICHOLRP","hypertensionb","statinb","SMOKING","cvdfh","DIAB")
WHI.cov[,(cols):=lapply(.SD,as.character),.SDcols = cols]
WHI.cov[,(cols):=lapply(.SD,as.factor),.SDcols = cols]
WHI.cov[,SMOKING := factor(SMOKING,levels = c("Never Smoked","Past Smoker","Current Smoker"))]
WHI.cov[,white := factor(white,levels = c("1","0"))]

WHI.cov[,BMI:= ifelse(is.na(BMI),median(BMI,na.rm = T),BMI)]
WHI.cov[,ALCSWK:= ifelse(is.na(ALCSWK),median(ALCSWK,na.rm = T),ALCSWK)]
WHI.cov[,TEXPWK:= ifelse(is.na(TEXPWK),median(TEXPWK,na.rm = T),TEXPWK)]


library(openxlsx)
whi.met.annot <- read.xlsx("~/data/WHI/BA24/BAA24_WHI-MetaboliteAnnotation_additions_10232018.xlsx")
setDT(whi.met.annot)
whi.met.annot[,HMDBID.ny:=gsub("\\*","",HMDB.ID)]
whi.met.annot[,HMDBID.ny:=gsub("HMDB","HMDB00",HMDBID.ny)]
whi.met.annot[,HMDBID.ny:=ifelse(is.na(HMDB.ID),MetabID,HMDBID.ny)]

WHI.met.before <- fread("~/data/WHI_met_log2_zscore.csv")
whi.met.annot.sub <- whi.met.annot[MetabID %in% colnames(WHI.met.before)]
rm(WHI.met.before)


# get risiduals of metabolites
GetRsd <- function(xDT = WHI.met.NHSfillNA){
  
  cols <- c("ID","AGE","white","F45MULTI","HYPT","HICHOLRP","hypertensionb","statinb","SMOKING","BMI","ALCSWK")
  WHI.cov.oi <- WHI.cov[,..cols]
  
  dt <- merge(WHI.cov.oi,xDT, by ="ID")
  
  invisible(lapply(metabolites,function(xMet){
    m.f <- as.formula(paste0(xMet, "~  AGE + white + F45MULTI  + SMOKING +  ALCSWK"))
    m <- lm(m.f,data = dt)
    
    dt[,paste0("re",xMet):= residuals(m)]
  }))
  return(dt)
}

# Read metabolomics datasets
WHI.met <- fread("~/data/WHI_met.csv")

met.map <- whi.met.annot$HMDBID.ny
names(met.map) <- whi.met.annot$MetabID
colnames(WHI.met)[-c(1:4)] <- met.map[colnames(WHI.met)[-c(1:4)]]
metabolites <- colnames(WHI.met)[grepl("HMDB",colnames(WHI.met))]

WHI.met.re <- GetRsd(xDT = WHI.met)

# ---------------------------------------------------------------------------- #
# 1. metabolic PHDI in WHI
# constructed enet model
result <- readRDS("~/data/result/Model_10foldCV_Mode_6covs.RDS")
model.performance <- result$performance
model.dt <- result$model

fin.model <- model.dt[comment == "Best"]

GetMetPHDI <- function(xDT = WHI.met.re){
  dt <- copy(xDT)
  mets.cm <- intersect(fin.model$Feature,colnames(dt))
  whi.met.annot.od <- dt[,..mets.cm]
  
  fin.oi.coeff <- fin.model[Feature %in% mets.cm]$coeff
  names(fin.oi.coeff) <- fin.model[Feature %in% mets.cm]$Feature
  
  writeLines(sprintf("Metabolites in the model: %.0f\nMetabolites found in WHI: %.0f ",
                     nrow(fin.model)-1,length(names(fin.oi.coeff))))
  
  whi.pred <- fin.model$coeff[1] + as.matrix(whi.met.annot.od) %*% fin.oi.coeff
  
  whi.pred.dt <- data.table(ID = dt$ID,
                            met_phdi = as.numeric(whi.pred),
                            met_phdi_sc = scale(as.numeric(whi.pred)))
  colnames(whi.pred.dt)[3] <- "met_phdi_sc"
  return(whi.pred.dt)
}
whi.pred.dt <- GetMetPHDI(xDT = WHI.met.re)


# numbers of metabolites profiled in WHI (without NHS/NHS2/HPFS imputation)
sum(whi.met.annot.sub$HMDBID.ny %in% gsub("re","",fin.model$Feature))

# ---------------------------------------------------------------------------- #
# 2. association analysis in WHI
### Merge dataframes together 
cols <- c("ID","PHDI","ENDFOLLOWDY","DEATH","DEATHCAUSE","CHDDY","CHD","STROKEDY","STROKE",
          "AGE","AGER","white","F45MULTI","HYPT","HICHOLRP","diabetesb","hypertensionb","statinb","HTNTRT","SMOKING",
          "BMI","TEXPWK","ALCSWK","F60ENRGY","cvdfh","DIAB")
WHI.cov.sub <- merge(whi.met.sp,WHI.cov[,..cols],by = "ID")

whi.pred.info <- merge(whi.pred.dt, WHI.cov.sub, by="ID", all.x=TRUE)
cor(whi.pred.info[!is.na(PHDI),c("met_phdi","PHDI")])
whi.pred.info[,PHDI_sc:=scale(PHDI)]

### event day for CHD
whi.pred.info[,CHDDY2:=ifelse(!is.na(CHDDY)&CHDDY <= ENDFOLLOWDY,CHDDY,ENDFOLLOWDY)]
whi.pred.info[,dead_cvd:=0]
whi.pred.info[DEATHCAUSE %in% c(11,14,18,19),dead_cvd:=1]

whi.pred.info[,STROKEDY2:=ifelse(!is.na(STROKEDY)&STROKEDY <= ENDFOLLOWDY,STROKEDY,ENDFOLLOWDY)]
whi.pred.info[,CVD:=0]
whi.pred.info[STROKE == 1 | CHD == 1,CVD:=1]
whi.pred.info[, CVDDY := do.call(pmin, c(.SD, list(na.rm = TRUE))),.SDcols = c("CHDDY2","STROKEDY2")]

saveRDS(whi.pred.info,"~/data/result/Model_10foldCV_Mode_WHI_6covs_pred.RDS")

# ---------------------------------------------------------------------------- #
# Corr
PlotPredicted.whi <- function(){
  dt.pred <- whi.pred.info
  
  overall.cor <- cor(dt.pred[!is.na(PHDI),c("met_phdi","PHDI")])[1,2]
  
  pred.cor.t <- cor.test(dt.pred[!is.na(PHDI)]$PHDI,
                         dt.pred[!is.na(PHDI)]$met_phdi,method = "pearson")
  p.value.t <- round(pred.cor.t$estimate,2)
  p.sign.t <- symnum(pred.cor.t$p.value, corr = FALSE, na = FALSE, 
                     cutpoints = c(0, 1e-04, 0.001, 0.01, 0.05, 1), 
                     symbols = c("P < 0.0001", "P < 0.001", "P < 0.01", "P < 0.05", "ns"))
  dt.pred$Tra_Val <- "WHI"
  
  p <- ggplot(dt.pred, aes(x=PHDI, y = met_phdi,  color = Tra_Val)) + 
    geom_point(alpha = 0.4,size = 0.1)+
    stat_smooth(method = "lm")+
    scale_x_continuous(limits = c(35,125), breaks = c(40,60,80,100,120))+
    scale_y_continuous(limits = c(35,125), breaks = c(40,60,80,100,120))+
    scale_color_manual(values = c(WHI = "#088BBEFF"))+
    labs(y = "Metabolomic PHDI", x = "Self-reported PHDI", 
         title = sprintf("WHI, Pearson r = %0.2f (%s)",
                         p.value.t,p.sign.t))+
    theme_classic() +
    theme(legend.position = "none",
          legend.title = element_blank(),
          plot.margin = margin(1, 20, 1, 1),
          plot.title = element_text(hjust=0.5,size=9)) ;p
  return(p)
}
ggsave("~/figures/Model_Mode_Prediction_WHI_6covs.png",device = "png",dpi = 300,
       plot = PlotPredicted.whi(),width = 3,height = 2.6,units = "in")


# ---------------------------------------------------------------------------- #

# follow up years > 1
# whi.sub <- whi.pred.info[!is.na(PHDI) & ENDFOLLOWDY > 365,]
# whi.sub <- whi.pred.info[!is.na(PHDI) & !is.na(ENDFOLLOWDY) & ENDFOLLOWDY > 365 & CVDDY > 365,]
whi.sub <- whi.pred.info[!is.na(PHDI) & !is.na(ENDFOLLOWDY) ,]

cols <- c("ID","AGE","F45MULTI","HYPT","HICHOLRP","hypertensionb","statinb","SMOKING","BMI","ALCSWK","cvdfh","DIAB")

cols <- c("white","F45MULTI","HYPT","HICHOLRP","hypertensionb","statinb","SMOKING","BMI","ALCSWK","TEXPWK","F60ENRGY","cvdfh","DIAB")
colSums(is.na(whi.sub[,..cols]))
str(whi.sub[,..cols])


PropCox <- function(xDT = whi.sub,xFeature = "met_phdi_sc"){
  if(xFeature == "met_phdi_sc"){
    model3.comp <- "PHDI"
  } else{
    model3.comp <- "met_phdi"
  }
  
  
  dead.m1.f <- as.formula(paste0("Surv(ENDFOLLOWDY, DEATH)~ ", xFeature,
                                 " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB"))
  dead.m2.f <- as.formula(paste0("Surv(ENDFOLLOWDY, DEATH) ~ ", xFeature,
                                 " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + BMI+ 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB"))
  dead.m3.f <- as.formula(paste0("Surv(ENDFOLLOWDY, DEATH)~ ", xFeature,
                                 " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + BMI+ 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB +",model3.comp))
  dead.m4.f <- as.formula(paste0("Surv(ENDFOLLOWDY, DEATH) ~ ", xFeature,
                                 " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + BMI"))
  dead.m5.f <- as.formula(paste0("Surv(ENDFOLLOWDY, DEATH) ~ ", xFeature,
                                 " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + 
                                 BMI + HYPT + HICHOLRP  + DIAB"))
  
  dead_cvd.m1.f <- as.formula(paste0("Surv(ENDFOLLOWDY, dead_cvd)~ ", xFeature,
                                     " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK+ 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB"))
  dead_cvd.m2.f <- as.formula(paste0("Surv(ENDFOLLOWDY, dead_cvd) ~ ", xFeature,
                                     " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + BMI+ 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB"))
  dead_cvd.m3.f <- as.formula(paste0("Surv(ENDFOLLOWDY, dead_cvd)~ ", xFeature,
                                     " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + BMI+ 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB +",model3.comp))
  dead_cvd.m4.f <- as.formula(paste0("Surv(ENDFOLLOWDY, dead_cvd) ~ ", xFeature,
                                     " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + BMI"))
  dead_cvd.m5.f <- as.formula(paste0("Surv(ENDFOLLOWDY, dead_cvd) ~ ", xFeature,
                                     " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + 
                                     BMI + HYPT + HICHOLRP + DIAB"))
  
  chd.m1.f <- as.formula(paste0("Surv(CHDDY2, CHD)~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh+ 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB"))
  chd.m2.f <- as.formula(paste0("Surv(CHDDY2, CHD) ~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh + BMI+ 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB"))
  chd.m3.f <- as.formula(paste0("Surv(CHDDY2, CHD)~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh + BMI + 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB +",model3.comp))
  chd.m4.f <- as.formula(paste0("Surv(CHDDY2, CHD) ~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh + BMI"))
  chd.m5.f <- as.formula(paste0("Surv(CHDDY2, CHD) ~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh + 
                                BMI + HYPT + HICHOLRP  + DIAB"))
  
  
  cvd.m1.f <- as.formula(paste0("Surv(CVDDY, CVD)~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh+ 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB"))
  cvd.m2.f <- as.formula(paste0("Surv(CVDDY, CVD) ~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh + BMI+ 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB"))
  cvd.m3.f <- as.formula(paste0("Surv(CVDDY, CVD)~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh + BMI + 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB+",model3.comp))
  cvd.m4.f <- as.formula(paste0("Surv(CVDDY, CVD) ~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh + BMI"))
  cvd.m5.f <- as.formula(paste0("Surv(CVDDY, CVD) ~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh + 
                                BMI + HYPT + HICHOLRP  + DIAB"))
  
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
  chd.m1 <- coxph(chd.m1.f, data = xDT)
  chd.m2 <- coxph(chd.m2.f,data = xDT)
  chd.m3 <- coxph(chd.m3.f,data = xDT)
  chd.m4 <- coxph(chd.m4.f,data = xDT)
  chd.m5 <- coxph(chd.m5.f,data = xDT)
  cvd.m1 <- coxph(cvd.m1.f, data = xDT)
  cvd.m2 <- coxph(cvd.m2.f,data = xDT)
  cvd.m3 <- coxph(cvd.m3.f,data = xDT)
  cvd.m4 <- coxph(cvd.m4.f,data = xDT)
  cvd.m5 <- coxph(cvd.m5.f,data = xDT)
  
  result <- list(dead.m1,dead.m2,dead.m3,dead.m4,dead.m5,
                 dead_cvd.m1,dead_cvd.m2,dead_cvd.m3,dead_cvd.m4,dead_cvd.m5,
                 cvd.m1,cvd.m2,cvd.m3,cvd.m4,cvd.m5,
                 chd.m1,chd.m2,chd.m3,chd.m4,chd.m5)
  return(result)
}

# cases happened over 1 year
PropCox.ov1yr <- function(xDT = whi.sub,xFeature = "met_phdi_sc"){
  if(xFeature == "met_phdi_sc"){
    model3.comp <- "PHDI"
  } else{
    model3.comp <- "met_phdi"
  }
  
  
  dead.m1.f <- as.formula(paste0("Surv(ENDFOLLOWDY, DEATH)~ ", xFeature,
                                 " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB"))
  dead.m2.f <- as.formula(paste0("Surv(ENDFOLLOWDY, DEATH) ~ ", xFeature,
                                 " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + BMI+ 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB"))
  dead.m3.f <- as.formula(paste0("Surv(ENDFOLLOWDY, DEATH)~ ", xFeature,
                                 " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + BMI+ 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB +",model3.comp))
  dead.m4.f <- as.formula(paste0("Surv(ENDFOLLOWDY, DEATH) ~ ", xFeature,
                                 " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + BMI"))
  dead.m5.f <- as.formula(paste0("Surv(ENDFOLLOWDY, DEATH) ~ ", xFeature,
                                 " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + 
                                 BMI + HYPT + HICHOLRP  + DIAB"))
  
  dead_cvd.m1.f <- as.formula(paste0("Surv(ENDFOLLOWDY, dead_cvd)~ ", xFeature,
                                     " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK+ 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB"))
  dead_cvd.m2.f <- as.formula(paste0("Surv(ENDFOLLOWDY, dead_cvd) ~ ", xFeature,
                                     " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + BMI+ 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB"))
  dead_cvd.m3.f <- as.formula(paste0("Surv(ENDFOLLOWDY, dead_cvd)~ ", xFeature,
                                     " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + BMI+ 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB +",model3.comp))
  dead_cvd.m4.f <- as.formula(paste0("Surv(ENDFOLLOWDY, dead_cvd) ~ ", xFeature,
                                     " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + BMI"))
  dead_cvd.m5.f <- as.formula(paste0("Surv(ENDFOLLOWDY, dead_cvd) ~ ", xFeature,
                                     " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + 
                                     BMI + HYPT + HICHOLRP + DIAB"))
  
  chd.m1.f <- as.formula(paste0("Surv(CHDDY2, CHD)~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh+ 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB"))
  chd.m2.f <- as.formula(paste0("Surv(CHDDY2, CHD) ~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh + BMI+ 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB"))
  chd.m3.f <- as.formula(paste0("Surv(CHDDY2, CHD)~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh + BMI + 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB +",model3.comp))
  chd.m4.f <- as.formula(paste0("Surv(CHDDY2, CHD) ~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh + BMI"))
  chd.m5.f <- as.formula(paste0("Surv(CHDDY2, CHD) ~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh + 
                                BMI + HYPT + HICHOLRP  + DIAB"))
  
  
  cvd.m1.f <- as.formula(paste0("Surv(CVDDY, CVD)~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh+ 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB"))
  cvd.m2.f <- as.formula(paste0("Surv(CVDDY, CVD) ~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh + BMI+ 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB"))
  cvd.m3.f <- as.formula(paste0("Surv(CVDDY, CVD)~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh + BMI + 
                                 HYPT + HICHOLRP  + hypertensionb + statinb + DIAB+",model3.comp))
  cvd.m4.f <- as.formula(paste0("Surv(CVDDY, CVD) ~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh + BMI"))
  cvd.m5.f <- as.formula(paste0("Surv(CVDDY, CVD) ~ ", xFeature,
                                " + AGE + white  + F45MULTI + SMOKING + TEXPWK + F60ENRGY + ALCSWK + cvdfh + 
                                BMI + HYPT + HICHOLRP  + DIAB"))
  
  dead.m1 <- coxph(dead.m1.f, data = xDT[ENDFOLLOWDY > 365,])
  dead.m2 <- coxph(dead.m2.f,data = xDT[ENDFOLLOWDY > 365,])
  dead.m3 <- coxph(dead.m3.f,data = xDT[ENDFOLLOWDY > 365,])
  dead.m4 <- coxph(dead.m4.f,data = xDT[ENDFOLLOWDY > 365,])
  dead.m5 <- coxph(dead.m5.f,data = xDT[ENDFOLLOWDY > 365,])
  dead_cvd.m1 <- coxph(dead_cvd.m1.f, data = xDT[ENDFOLLOWDY > 365,])
  dead_cvd.m2 <- coxph(dead_cvd.m2.f,data = xDT[ENDFOLLOWDY > 365,])
  dead_cvd.m3 <- coxph(dead_cvd.m3.f,data = xDT[ENDFOLLOWDY > 365,])
  dead_cvd.m4 <- coxph(dead_cvd.m4.f,data = xDT[ENDFOLLOWDY > 365,])
  dead_cvd.m5 <- coxph(dead_cvd.m5.f,data = xDT[ENDFOLLOWDY > 365,])
  chd.m1 <- coxph(chd.m1.f, data = xDT[CHDDY2 > 365,])
  chd.m2 <- coxph(chd.m2.f,data = xDT[CHDDY2 > 365,])
  chd.m3 <- coxph(chd.m3.f,data = xDT[CHDDY2 > 365,])
  chd.m4 <- coxph(chd.m4.f,data = xDT[CHDDY2 > 365,])
  chd.m5 <- coxph(chd.m5.f,data = xDT[CHDDY2 > 365,])
  cvd.m1 <- coxph(cvd.m1.f, data = xDT[CVDDY > 365,])
  cvd.m2 <- coxph(cvd.m2.f,data = xDT[CVDDY > 365,])
  cvd.m3 <- coxph(cvd.m3.f,data = xDT[CVDDY > 365,])
  cvd.m4 <- coxph(cvd.m4.f,data = xDT[CVDDY > 365,])
  cvd.m5 <- coxph(cvd.m5.f,data = xDT[CVDDY > 365,])
  
  result <- list(dead.m1,dead.m2,dead.m3,dead.m4,dead.m5,
                 dead_cvd.m1,dead_cvd.m2,dead_cvd.m3,dead_cvd.m4,dead_cvd.m5,
                 cvd.m1,cvd.m2,cvd.m3,cvd.m4,cvd.m5,
                 chd.m1,chd.m2,chd.m3,chd.m4,chd.m5)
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
                     "CHD model 1","CHD model 2","CHD model 3","CHD model 4","CHD model 5")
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


sg.models <- PropCox.ov1yr(xDT = whi.sub,xFeature ="met_phdi_sc")
sg.result <- GetHR(xMd = sg.models,xFeature = "met_phdi_sc")

sg.models2 <- PropCox.ov1yr(xDT = whi.sub,xFeature ="PHDI_sc")
sg.result2 <- GetHR(xMd = sg.models2,xFeature = "PHDI_sc")


PrepareDT <- function(xDT = rbindlist(list(sg.result,sg.result2))){
  xDT[,model:=gsub(".*model ","",`.id`)]
  xDT[,outcome:=gsub(" model.*","",`.id`)]
  xDT[,text:=paste(HR,p.exact,sep = ", ")]
  xDT[,outcome:=factor(outcome,levels = c("CVD","CHD","Total mortality","CVD mortality"))]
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
  
  xDT[,rn2:=dplyr::case_when((rn == "met_phdi_sc") ~ "Metabolomic",
                             (rn == "PHDI_sc") ~ "Self-reported")]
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
fwrite(dt.report.wide.od[,..cols],file = "~/result/WHI_Prospective_Assoc_Report_6covs.csv")



writeLines(sprintf("End time: %s",Sys.time()))



