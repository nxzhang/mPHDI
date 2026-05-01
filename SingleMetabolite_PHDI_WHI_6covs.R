writeLines(sprintf("Start time: %s",Sys.time()))


# ---------------------------------------------------------------------------- #
# Cox regression for each metabolite and metabolic signature
# in WHI
# ---------------------------------------------------------------------------- #
library(data.table)
library(survival)
library(parallel)
library(ggplot2)
library(lme4)
library(ggpubr)
library(openxlsx)


# read data after RF filling (with only WHI data)
WHI.met.before <- fread("~/data/WHI_met_log2_zscore.csv")

# metabolites info
whi.met.annot <- read.xlsx("~/data/WHI/BA24/BAA24_WHI-MetaboliteAnnotation_additions_10232018.xlsx")
setDT(whi.met.annot)
whi.met.annot[,HMDBID.ny:=gsub("\\*","",HMDB.ID)]
whi.met.annot[,HMDBID.ny:=gsub("HMDB","HMDB00",HMDBID.ny)]
whi.met.annot[,HMDBID.ny:=ifelse(is.na(HMDB.ID),MetabID,HMDBID.ny)]
whi.met.annot.sub <- whi.met.annot[MetabID %in% colnames(WHI.met.before)]

# covariates
WHI.cov <- fread("~/data/WHI_final.csv")
WHI.cov[SMOKING == "",SMOKING:="Never Smoked"]
WHI.cov[HYPT == "",HYPT:="No"]
WHI.cov[is.na(HICHOLRP),HICHOLRP:=0]

whi.met.sp <- fread("~/data/WHI/BA24/BAA24_CaseControl_04Jun2019.csv")
colnames(whi.met.sp)[grepl("ID",colnames(whi.met.sp))] <- "ID"

WHI.cov[is.na(cvdfh),cvdfh:=0]
cols <- c("white","F45MULTI","HYPT","HICHOLRP","hypertensionb","statinb","SMOKING","cvdfh")
WHI.cov[,(cols):=lapply(.SD,as.character),.SDcols = cols]
WHI.cov[,(cols):=lapply(.SD,as.factor),.SDcols = cols]
WHI.cov[,SMOKING := factor(SMOKING,levels = c("Never Smoked","Past Smoker","Current Smoker"))]

WHI.cov[,BMI:= ifelse(is.na(BMI),median(BMI,na.rm = T),BMI)]
WHI.cov[,ALCSWK:= ifelse(is.na(ALCSWK),median(ALCSWK,na.rm = T),ALCSWK)]
WHI.cov[,TEXPWK:= ifelse(is.na(TEXPWK),median(TEXPWK,na.rm = T),TEXPWK)]

cols <- c("ID","PHDI","ENDFOLLOWDY","DEATH","DEATHCAUSE","CHDDY","CHD","STROKEDY","STROKE",
          "AGE","AGER","white","F45MULTI","HYPT","HICHOLRP","diabetesb","hypertensionb","statinb","HTNTRT","SMOKING",
          "BMI","TEXPWK","ALCSWK","F60ENRGY","cvdfh")
WHI.cov.sub <- merge(whi.met.sp,WHI.cov[,..cols],by = "ID")

WHI.comb <- merge( WHI.cov.sub,WHI.met.before, by="ID", all.x=TRUE)

### event day for CHD
WHI.comb[,CHDDY2:=ifelse(!is.na(CHDDY)&CHDDY <= ENDFOLLOWDY,CHDDY,ENDFOLLOWDY)]
WHI.comb[,dead_cvd:=0]
WHI.comb[DEATHCAUSE %in% c(11,14,18,19),dead_cvd:=1]

WHI.comb[,STROKEDY2:=ifelse(!is.na(STROKEDY)&STROKEDY <= ENDFOLLOWDY,STROKEDY,ENDFOLLOWDY)]
WHI.comb[,CVD:=0]
WHI.comb[STROKE == 1 | CHD == 1,CVD:=1]
WHI.comb[, CVDDY := do.call(pmin, c(.SD, list(na.rm = TRUE))),.SDcols = c("CHDDY2","STROKEDY2")]


# ---------------------------------------------------------------------------- #
# metabolite-wide associations with PHDI (partial correlation)
# Ref: https://stats.stackexchange.com/questions/629851/partial-correlation-with-random-effects
cols <- c("white", "F45MULTI", "HYPT", "HICHOLRP",  "hypertensionb", "statinb", "SMOKING", "diabetesb","cvdfh") 
WHI.comb[,(cols):=lapply(.SD,function(x)factor(x)),.SDcols = cols]

PartialCor <- function(xFeature = whi.met.annot.sub$MetabID[1]){
  cols <- c(xFeature,"PHDI","AGE", "F45MULTI","white","HYPT","HICHOLRP","diabetesb","hypertensionb","statinb","HTNTRT","SMOKING",
            "BMI","TEXPWK","ALCSWK","F60ENRGY")
  dt.sub <- WHI.comb[complete.cases(WHI.comb[,..cols]),]
  
  
  m2.f <- as.formula(paste0(xFeature, "~  AGE + white + F45MULTI + SMOKING + ALCSWK"))
  
  m2 <- lm(m2.f,data = dt.sub)
  
  partial.cor <- cor.test(dt.sub$PHDI, residuals(m2),method = "spearman")
  
  result <- data.table(Feature = xFeature,rho=partial.cor$estimate,p.value = partial.cor$p.value,n=nrow(dt.sub))
  
  return(result)
}
sg.models.phd <- mclapply(whi.met.annot.sub$MetabID,PartialCor,mc.cores = 5)
sg.result.phd <- rbindlist(sg.models.phd)
sg.result.phd[,p.adj := p.adjust(p.value,method = "bonferroni")]
sg.result.phd.sub <- sg.result.phd[p.adj<0.05,]

fwrite(sg.result.phd.sub,"~/data/PHDI_Metabolites_PartialCorr_WHI_6covs.csv")

sg.result.phd.sub[,p.sign:=symnum(p.adj, corr = FALSE, na = FALSE, 
                                  cutpoints = c(0, 1e-04, 0.001, 0.01, 0.05, 1),
                                  symbols = c("****", "***", "**", "*", "ns"))]

# ---------------------------------------------------------------------------- #
# metabolite-wide associations
# covariate with NAs: fill with median 
PropCox <- function(xFeature = mets[1]){
  dead.m1.f <- as.formula(paste0("Surv(ENDFOLLOWDY, DEATH)~ ", xFeature,
                                 " + AGE "))
  dead.m2.f <- as.formula(paste0("Surv(ENDFOLLOWDY, DEATH) ~ ", xFeature,
                                 " + AGE + white  + F45MULTI + HYPT + HICHOLRP  + hypertensionb + statinb+ 
                               SMOKING + BMI + TEXPWK + F60ENRGY + ALCSWK"))
  
  
  dead_cvd.m1.f <- as.formula(paste0("Surv(ENDFOLLOWDY, dead_cvd)~ ", xFeature,
                                     " + AGE "))
  dead_cvd.m2.f <- as.formula(paste0("Surv(ENDFOLLOWDY, dead_cvd) ~ ", xFeature,
                                     " + AGE + white  + F45MULTI + HYPT + HICHOLRP  + hypertensionb + statinb+ 
                               SMOKING + BMI + TEXPWK + F60ENRGY + ALCSWK + cvdfh"))
  
  
  chd.m1.f <- as.formula(paste0("Surv(CHDDY2, CHD)~ ", xFeature,
                                " + AGE "))
  chd.m2.f <- as.formula(paste0("Surv(CHDDY2, CHD) ~ ", xFeature,
                                " + AGE + white  + F45MULTI + HYPT + HICHOLRP  + hypertensionb + statinb+ 
                               SMOKING + BMI + TEXPWK + F60ENRGY + ALCSWK + cvdfh"))
  
  cvd.m1.f <- as.formula(paste0("Surv(CVDDY, CVD)~ ", xFeature,
                                " + AGE "))
  cvd.m2.f <- as.formula(paste0("Surv(CVDDY, CVD) ~ ", xFeature,
                                " + AGE + white  + F45MULTI + HYPT + HICHOLRP  + hypertensionb + statinb+ 
                               SMOKING + BMI + TEXPWK + F60ENRGY + ALCSWK + cvdfh"))
  
  
  dead.m1 <- coxph(dead.m1.f, data = WHI.comb)
  dead.m2 <- coxph(dead.m2.f,data = WHI.comb)
  dead_cvd.m1 <- coxph(dead_cvd.m1.f, data = WHI.comb)
  dead_cvd.m2 <- coxph(dead_cvd.m2.f,data = WHI.comb)
  chd.m1 <- coxph(chd.m1.f, data = WHI.comb)
  chd.m2 <- coxph(chd.m2.f,data = WHI.comb)
  cvd.m1 <- coxph(cvd.m1.f, data = WHI.comb)
  cvd.m2 <- coxph(cvd.m2.f,data = WHI.comb)
  
  result <- list(dead.m1,dead.m2,
                 dead_cvd.m1,dead_cvd.m2,
                 chd.m1,chd.m2,
                 cvd.m1,cvd.m2)
  return(result)
}
# ~30s
sg.models <- mclapply(sg.result.phd.sub$Feature,PropCox,mc.cores = 5)
names(sg.models) <- sg.result.phd.sub$Feature

GetHR <- function(xFeature = "Prediction_sc"){
  result <- lapply(sg.models[[xFeature]],function(yModel){
    md.summary <- summary(yModel)
    dt.result <- as.data.table(md.summary$conf.in,keep.rownames = T)[rn == xFeature,]
    dt.result$p.value <- md.summary$coefficients[xFeature,5]
    dt.result$n <- md.summary$n
    return(dt.result)
  })
  names(result) <- c("Total\nmortality model 1","Total\nmortality model 2",
                     "CVD\nmortality model 1","CVD\nmortality model 2",
                     "CHD model 1","CHD model 2","CVD model 1","CVD model 2")
  result.dt <- rbindlist(result,idcol = T)
  return(result.dt)
}
sg.result <- rbindlist(mclapply(sg.result.phd.sub$Feature,GetHR,mc.cores = 5))
sg.result[, p.adj := p.adjust(p.value,method = "bonferroni"),by = c(".id")]
sg.result[p.adj<0.05, group := "sig."]

sg.result[,p.sign:=symnum(p.adj, corr = FALSE, na = FALSE, 
                          cutpoints = c(0, 1e-04, 0.001, 0.01, 0.05, 1),
                          symbols = c("****", "***", "**", "*", "ns"))]

top20 <- sg.result.phd.sub[order(abs(rho),decreasing = T)][1:20]
top40 <- sg.result.phd.sub[order(abs(rho),decreasing = T)][1:40]

sg.result[grepl("model 2",`.id`) & p.adj<0.05 ,.N,by = ".id"]
fwrite(sg.result,"~/data/PHDI_Metabolites_Cox_WHI_6covs.csv")


# ---------------------------------------------------------------------------- #
PlotHCA <- function(xFeature = sg.result.phd.sub$Feature){
  map2 <- whi.met.annot.sub$Metabolite
  names(map2) <- whi.met.annot.sub$MetabID
  
  # rho 
  dt.rho <- sg.result.phd.sub[Feature %in% xFeature]
  dt.rho$NameA <- map2[dt.rho$Feature]
  dt.rho[,NameA:=gsub("/.*","",NameA)]
  dt.rho[,x:="Rho"]
  
  dt.rho$NameA  <- factor(dt.rho$NameA ,levels = dt.rho[order(rho)]$NameA )
  
  p.rho <- ggplot(dt.rho, aes(x = x, y = NameA,fill = rho)) +
    geom_tile()+
    geom_text(aes(label = sprintf("%.2f",rho)),
              color = "black", size = 2) +
    labs(x = NULL, y = NULL, fill = "Spearman\npartial\ncorrelation") + 
    theme_facetfill2() +
    scale_fill_gradient2(mid="#FBFEF9",high="#A63446",low="#0C6291", limits=c(-0.3,0.3)) +
    scale_x_discrete(position = "top") 
  # + theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust= 0))
  
  # 
  dt.hr <- sg.result[grepl("model 2",`.id`) & rn %in% xFeature  & !grepl("T2D",`.id`)]
  dt.hr[,`.id`:=gsub(" model 2","",`.id`)]
  dt.hr$NameA <- map2[dt.hr$rn]
  dt.hr[,NameA:=gsub("/.*","",NameA)]
  dt.hr$NameA  <- factor(dt.hr$NameA ,levels = dt.rho[order(rho)]$NameA )
  
  dt.hr.sub <- dt.hr[.id %in% c("T2D","CVD","CHD","Total\nmortality")]
  dt.hr.sub$`.id`  <- factor(dt.hr.sub$`.id` ,levels = c("T2D","CVD","CHD","Total\nmortality") )
  
  p.HR <- ggplot(data = dt.hr.sub, aes(y = NameA, x = `.id`, fill=`exp(coef)`)) +
    geom_tile()+
    geom_text(aes(label = ifelse(p.sign != "ns",p.sign,"")),
              color = "black", size = 2) +
    labs(x = NULL, y = NULL, fill = "HR") + 
    theme_facetfill2() +
    scale_fill_gradient2(mid="#FBFEF9",high="#FFB900FF",low="#5773CCFF", midpoint = 1,limits=c(0.65,1.35)) +
    scale_x_discrete(position = "top") +
    theme(
      # axis.text.x = element_text(angle = 45, vjust = 1, hjust= 0),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank())
  
  
  # Merging legends
  legend_1 <- get_legend(p.rho)
  legend_2 <- get_legend(p.HR)
  legends <- ggarrange(legend_1, legend_2, nrow=2)
  
  # Combining plots
  rm_legend <- function(p){p + theme(legend.position = "none")}
  
  # plots + merged legends
  comb.left <- plot_grid(plotlist = lapply(list(p.rho,p.HR),rm_legend),
                         rel_widths  = c(2,1.8), ncol = 2,
                         align = 'h', axis = 'tb')  
  # comb.right <- plot_grid(legend_1,legend_2,
  #                         rel_widths  = c(1,1), ncol = 1,
  #                         align = 'v', axis = 'tblr') 
  comb.all <- plot_grid(comb.left,legends,rel_widths = c(4,1),
                        ncol = 2,axis = 'tb')
  return(comb.all)
  
}
ggsave(plot = PlotHCA(),
       filename = "~/figures/MWAS_PartialCorr_WHI.pdf",
       width = 5,height = 9)

ggsave(plot = PlotHCA(xFeature = top40$Feature),
       filename = "~/figures/MWAS_PartialCorr_top40_WHI.pdf",
       width = 5,height = 6)


H3.pcor <- fread("~/data/PHDI_Metabolites_PartialCorr_6covs.csv")
sg.result.phd.sub.info <- merge(sg.result.phd.sub,whi.met.annot.sub,by.x = "Feature",by.y = "MetabID")
pcor.overlap <- sg.result.phd.sub.info[HMDBID.ny %in% H3.pcor$Feature]$Feature
fwrite(sg.result.phd.sub.info,"~/data/PHDI_Metabolites_PartialCorr_info_WHI_6covs.csv")


ggsave(plot = PlotHCA(xFeature = pcor.overlap),
       filename = sprintf("~/figures/MWAS_PartialCorr_%.0foverlap_WHI.pdf",length(pcor.overlap)),
       width = 3.5,height = 6.3)
# ---------------------------------------------------------------------------- #
## Intersection of metabolites associated with PHDI and outcomes
library(ggvenn)
# get a list of lists
met.lists <- list(sg.result[.id == "CVD model 2" & group == "sig.",]$rn,
                  sg.result[.id == "CHD model 2" & group == "sig.",]$rn,
                  sg.result[.id == "Total\nmortality model 2" & group == "sig.",]$rn)
# name nested lists
names(met.lists) <- c("CVD","CHD","Total\nmortality")
vennofIS <- ggvenn(
  met.lists,
  fill_color = rev(c( "#E9DABAFF", "#CF8B64FF", "#5E98C6FF")),
  stroke_size = 0.5, set_name_size = 5,
  show_percentage = F
)
ggsave(filename = "~/figures/MWAS_Venn_Outcomes_WHI.pdf",
       plot = vennofIS,width = 4,height = 4)



# ---------------------------------------------------------------------------- #
# MSEA
library(Biobase)
#source("https://bioconductor.org/biocLite.R")
#biocLite("fgsea")
library(fgsea)

map2 <- whi.met.annot.sub$Metabolite
names(map2) <- whi.met.annot.sub$MetabID

sg.result.phd.info <- merge(sg.result.phd.sub,whi.met.annot.sub,by.x = "Feature",by.y = "MetabID")
sg.result.phd.info[grepl(":",Metabolite),str := stringr::str_split_fixed(pattern = " ",string = Metabolite,2)[,1]]
sg.result.phd.info[,noC := stringr::str_split_fixed(pattern = ":",string = gsub("C","",str),2)[,1]]
sg.result.phd.info[,noDB := stringr::str_split_fixed(pattern = ":",string = gsub("C","",str),2)[,2]]
sg.result.phd.info[,metabolite_name := Metabolite]
sg.result.phd.info[grepl("TAG",Metabolite) & noC <= 56 & noDB <= 3,metabolite_name :=  gsub("TAG","TAG_1",metabolite_name) ]
sg.result.phd.info[grepl("TAG",Metabolite) & (noC > 56 | noDB > 3) ,metabolite_name :=  gsub("TAG","TAG_2",metabolite_name) ]


# Modify classes of metabolites based on name for more informative results - code inspired from Oana
assignClassBasedOnName = function(my.data){
  #my.data = ovca.res
  #length(which(is.na(my.data$class)))
  
  my.data[grep(pattern = "*TAG_1",x = my.data$metabolite_name),"class"] = "Triacylglycerols (≤56 C and ≤3 double bonds)"
  #length(which(is.na(my.data$class)))
  my.data[grep(pattern = "*TAG_2",x = my.data$metabolite_name),"class"] = "Triacylglycerols (>56 C or >3 double bonds)"
  #length(which(is.na(my.data$class)))
  my.data[grep(pattern = "*DAG*",x = my.data$metabolite_name),"class"] = "Diglycerides"
  #length(which(is.na(my.data$class)))
  my.data[grep(pattern = "*SM",x = my.data$metabolite_name,ignore.case = F),"class"] = "Sphingomyelins"
  #length(which(is.na(my.data$class)))
  my.data[grep(pattern = "* PS$",x = my.data$metabolite_name,ignore.case = F),"class"] = "Phosphatidylserines"
  #length(which(is.na(my.data$class)))
  my.data[grep(pattern = "* PS plasmalogen$",x = my.data$metabolite_name,ignore.case = F),"class"] = "Phosphatidylserine plasmalogens"
  #length(which(is.na(my.data$class)))
  my.data[grep(pattern = "* LPS",x = my.data$metabolite_name,ignore.case = F),"class"] = "Lysophosphatidylserines"
  #length(which(is.na(my.data$class)))
  my.data[grep(pattern = "LPS plasmalogen",x = my.data$metabolite_name,ignore.case = F),"class"] = "Lysophosphatidylserine plasmalogens"
  #length(which(is.na(my.data$class)))
  my.data[grep(pattern = "* CE$",x = my.data$metabolite_name,ignore.case = F),"class"] = "Cholesteryl esters"
  #length(which(is.na(my.data$class)))
  my.data[grep(pattern = "* PC$",x = my.data$metabolite_name,ignore.case = F),"class"] = "Phosphatidylcholines"
  #length(which(is.na(my.data$class)))
  my.data[grep(pattern = "* LPC$",x = my.data$metabolite_name,ignore.case = F),"class"] = "Lysophosphatidylcholines"
  #length(which(is.na(my.data$class)))
  my.data[grep(pattern = "* PC plasmalogen",x = my.data$metabolite_name,ignore.case = F),"class"] = "Phosphatidylcholine plasmalogens"
  #length(which(is.na(my.data$class)))
  my.data[grep(pattern = "* PC-[A,B]$",x = my.data$metabolite_name,ignore.case = F),"class"] = "Phosphatidylcholines"
  #length(which(is.na(my.data$class)))
  my.data[grep(pattern = "* PE$",x = my.data$metabolite_name,ignore.case = F),"class"] = "Phosphatidylethanolamines"
  #length(which(is.na(my.data$class)))
  my.data[grep(pattern = "* LPE$",x = my.data$metabolite_name,ignore.case = F),"class"] = "Lysophosphatidylethanolamines"
  #length(which(is.na(my.data$class)))
  my.data[grep(pattern = "* LPE_[i,m]*",x = my.data$metabolite_name,ignore.case = F),"class"] = "Lysophosphatidylethanolamines"
  #length(which(is.na(my.data$class)))
  my.data[grep(pattern = "* PE plasmalogen",x = my.data$metabolite_name,ignore.case = F),"class"] = "Phosphatidylethanolamine plasmalogens"
  #length(which(is.na(my.data$class)))
  my.data[grep(pattern = "* LPE plasmalogen",x = my.data$metabolite_name,ignore.case = F),"class"] = "Lysophosphatidylethanolamine plasmalogens"
  #length(which(is.na(my.data$class)))
  my.data[grep(pattern = "* Ceramide*",x = my.data$metabolite_name,ignore.case = F),"class"] = "Ceramides"
  #length(which(is.na(my.data$class)))
  
  return(my.data)
}

sg.info <- assignClassBasedOnName(sg.result.phd.info)

# get metabolite classes
met.classes <-  lapply(unique(sg.info$class),
                       function(x)unlist(sg.info[class == x,]$metabolite_name))
# name nested lists
names(met.classes) <- unique(sg.info$class)
met.classes[["NA"]] <-  NULL

PHD_beta <- sg.info$rho
names(PHD_beta) <- sg.info$metabolite_name
fgsea_PHD <- fgseaMultilevel(pathways = met.classes, 
                             stats = PHD_beta, 
                             minSize=3, 
                             maxSize=500, 
                             nPermSimple=1000)
setDT(fgsea_PHD)
fgsea_PHD[,dir:=ifelse(NES>0,"Positive","Negative")]
fgsea_PHD[,lbl:=ifelse(padj<0.05,"*","")]

fgsea_PHD$pathway <- factor(fgsea_PHD$pathway,levels = fgsea_PHD[order(NES)]$pathway)
p.msea <- ggplot(fgsea_PHD, aes(fill=dir, y=NES, x=pathway)) + 
  geom_bar(position=position_dodge(), stat="identity") +
  geom_text(data= fgsea_PHD[pval<0.05,],aes(y = NES*1.05,x=pathway),label = "*")+
  scale_fill_manual(values = c("Negative"="#0571b0","Positive"= "#d7191c"))+
  labs(y = "Normalized enrichment score", fill = "Omics")+
  coord_flip()+ # with fliped x and y
  theme_classic2() +
  theme(axis.title.y = element_blank(),
        legend.position = "none")
ggsave(filename = "~/figures/MWAS_enrichment_PHD_WHI.pdf",
       plot = p.msea,width = 4,height = 1.5)



writeLines(sprintf("End time: %s",Sys.time()))








