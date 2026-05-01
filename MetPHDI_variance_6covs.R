writeLines(sprintf("Start time: %s",Sys.time()))

library(data.table)
library(ggpubr)
library(parallel)


models.cv <- readRDS("~/data/result/Model_10foldCV_Mode_6covs.RDS")
model.best <- models.cv$model[comment == "Best"]
metabolites <- model.best$Feature[-1]

dt.comb <- readRDS("~/data/NHS12HPFS_TraVal_Rsd_6covs.RDS")


met.info <- fread("~/data/MetabolitesAll_info.csv")
met.info[,metabolite_name2:=gsub("/.*","",metabolite_name)]
met.info[grepl("^C",metabolite_name2)&!grepl("carnitine",metabolite_name2),
         metabolite_name2:=gsub(" \\(.*\\)","",metabolite_name2)]
met.info[,metabolite_name2:=gsub("_pending_conf","",metabolite_name2)]
met.info[,hmdb_id_re:=paste0("re",hmdb_id)]


H3.pred <- readRDS("~/data/result/Model_10foldCV_Mode_H3_6covs_pred.RDS")
WHI.pred <- readRDS("~/data/result/Model_10foldCV_Mode_WHI_6covs_pred.RDS")


# ---------------------------------------------------------------------------- #
# Variance of Metabolic PHDI explained by covariates

meds <- c("bmi","diab","htn","hcl","act")
covs <- c("agemo","sex","white","fast","bmi","diab","htn","hcl","hbpmed","cholmed","smk","act","calor","alco","mvt")
H3.pred[,(covs) := lapply(.SD,as.numeric),.SDcols = covs]


cols <- c("Prediction_sc","phd_avg_sc",covs)
df_sub <- na.omit(H3.pred[,..cols])

H3.var <- rbindlist(lapply(cols[-1],function(xCov){
  cols2 <- setdiff(cols,c("Prediction_sc",xCov))
  form_reduced <- as.formula(paste0("Prediction_sc"," ~ ", paste(cols2,collapse = "+")))
  form_full    <- as.formula(paste0("Prediction_sc"," ~ ", paste(cols2,collapse = "+"), "+", xCov))
  
  m0 <- lm(form_reduced, data = df_sub)
  m1 <- lm(form_full, data = df_sub)
  
  # Total Sum of Squares
  tss <- sum((df_sub[,Prediction_sc] - mean(df_sub[,Prediction_sc]))^2)
  
  r2_reduced <- 1 - sum(residuals(m0)^2)/tss
  r2_full    <- 1 - sum(residuals(m1)^2)/tss
  r2_cov    <- r2_full - r2_reduced
  
  # Partial F-test for the covariate block
  tt <- anova(m0, m1)
  p_block <- tt$`Pr(>F)`[2]
  
  result <- data.table(Feature = "Prediction_sc",
                       covariate = xCov,
                       r2_covariates = r2_reduced,
                       r2_full       = r2_full,
                       r2_cov       = r2_cov,
                       p_block       = p_block)
  return(result)
}))
H3.var[,p.adj := p.adjust(p_block,"bonferroni")]


round(H3.var$r2_cov * 100,1)

map <- c("Self-reported PHDI","Age (in month)","Sex","Race","Fasting", "BMI (kg/m2)","Diabetes status","Hypertension", "Hypercholesterolemia", "Hypertensive medication use",
         "Lipid-lowering medication use","Smoking status", "Physical activity (MET/week)","Energy intake (kcal/day)","Alcohol intake (g/day)",
         "Multivitamin use")
names(map)  <- c("phd_avg_sc",covs)
H3.var$cov2 <- map[H3.var$covariate]

H3.var.od <- H3.var[order(r2_cov,decreasing = F),]
H3.var.od[,cov2 := factor(cov2,levels = cov2)]

p.H3 <- ggplot(H3.var.od[p.adj < 0.05], aes(y=r2_cov*100, x=cov2)) + 
  geom_bar(position=position_dodge(), stat="identity") +
  scale_y_continuous(expand = c(0,0.5),limits = c(0,20))+
  labs(y = "Explained variance (%)")+
  coord_flip()+ # with fliped x and y
  theme_classic() +
  theme(axis.title.y = element_blank(),
        legend.position = "none")
ggsave(plot = p.H3,filename = "~/figures/MetPHDI_var_H3.pdf", width = 4,height = 3)

# WHI
meds2 <- c("BMI","diabetesb","HYPT","HICHOLRP","TEXPWK")
covs2 <- c("AGE","white","BMI","DIAB","HYPT","HICHOLRP","hypertensionb","statinb","SMOKING","TEXPWK","F60ENRGY","ALCSWK","F45MULTI")
WHI.pred[,(covs2) := lapply(.SD,as.numeric),.SDcols = covs2]

cols <- c("met_phdi_sc","PHDI_sc", covs2)
df_sub2 <- na.omit(WHI.pred[,..cols])

WHI.var <- rbindlist(lapply(cols[-1],function(xCov){
  cols2 <- setdiff(cols,c("met_phdi_sc",xCov))
  form_reduced <- as.formula(paste0("met_phdi_sc"," ~ ", paste(cols2,collapse = "+")))
  form_full    <- as.formula(paste0("met_phdi_sc"," ~ ", paste(cols2,collapse = "+"), "+", xCov))
  
  m0 <- lm(form_reduced, data = df_sub2)
  m1 <- lm(form_full, data = df_sub2)
  
  # Total Sum of Squares
  tss <- sum((df_sub2[,met_phdi_sc] - mean(df_sub2[,met_phdi_sc]))^2)
  
  r2_reduced <- 1 - sum(residuals(m0)^2)/tss
  r2_full    <- 1 - sum(residuals(m1)^2)/tss
  r2_cov    <- r2_full - r2_reduced
  
  # Partial F-test for the covariate block
  tt <- anova(m0, m1)
  p_block <- tt$`Pr(>F)`[2]
  
  result <- data.table(Feature = "met_phdi_sc",
                       covariate = xCov,
                       r2_covariates = r2_reduced,
                       r2_full       = r2_full,
                       r2_cov       = r2_cov,
                       p_block       = p_block)
  return(result)
}))

WHI.var[,p.adj := p.adjust(p_block,"bonferroni")]

map <- c("Self-reported PHDI","Age (in days)", "Race","BMI (kg/m2)","Diabetes status","Hypertension", "Hypercholesterolemia", "Hypertensive medication use",
         "Lipid-lowering medication use","Smoking status","Physical activity (MET/week)","Energy intake (kcal/day)","Alcohol intake (g/day)","Multivitamin use")
names(map)  <-  c("PHDI_sc",covs2)
WHI.var$cov2 <- map[WHI.var$covariate]

WHI.var.od <- WHI.var[order(r2_cov,decreasing = F),]
WHI.var.od[,cov2 := factor(cov2,levels = cov2)]


p.WHI <- ggplot(WHI.var.od[p.adj < 0.05], aes(y=r2_cov*100, x=cov2)) + 
  geom_bar(position=position_dodge(), stat="identity") +
  scale_y_continuous(expand = c(0,0.5),limits = c(0,20))+
  labs(y = "Explained variance (%)")+
  coord_flip()+ # with fliped x and y
  theme_classic() +
  theme(axis.title.y = element_blank(),
        legend.position = "none")
ggsave(plot = p.WHI,filename = "~/figures/MetPHDI_var_WHI.pdf", width = 4,height = 2)




writeLines(sprintf("Start time: %s",Sys.time()))








