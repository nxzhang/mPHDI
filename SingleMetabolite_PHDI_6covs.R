writeLines(sprintf("Start time: %s",Sys.time()))


# ---------------------------------------------------------------------------- #
# Cox regression for each metabolite and metabolic signature
# ---------------------------------------------------------------------------- #
library(data.table)
library(survival)
library(parallel)
library(ggplot2)
library(lme4)
library(ggpubr)


# USE the data before normalization and RF imputation
dt.comb <- readRDS("~/data/NHS12HPFS_final_log2.RDS")

met.info <- fread("~/data/MetabolitesAll_info_202508.csv")
mets <- colnames(dt.comb)[grep("HMDB",colnames(dt.comb))]

# scale within each lab
dt.comb[,(mets):=lapply(.SD,scale),.SDcols = mets,by = labcode]


# ---------------------------------------------------------------------------- #
# metabolite-wide associations with PHDI (partial correlation)
# Ref: https://stats.stackexchange.com/questions/629851/partial-correlation-with-random-effects
cols <- c("white", "fast", "mvt", "htn", "hcl",  "hbpmed", "cholmed", "smk", "dbfh","diab","mifh","cacoall","cohort","endpoint") 
dt.comb[,(cols):=lapply(.SD,function(x)factor(x)),.SDcols = cols]

PartialCor <- function(xFeature = mets[1]){
  cols <- c(xFeature,"phd_avg","agemo", "fast", "mvt", "htn", "hcl",  "hbpmed", "cholmed", "smk","diab","act",
            "bmi","alco")
  dt.sub <- dt.comb[complete.cases(dt.comb[,..cols]),]
  
  m2.f <- as.formula(paste0(xFeature, "~ agemo + white + fast + mvt  + smk +  alco"))
  
  m2 <- lm(m2.f,data = dt.sub)
  
  partial.cor <- cor.test(dt.sub$phd_avg, residuals(m2),method = "spearman")
  
  result <- data.table(Feature = xFeature,rho=partial.cor$estimate,p.value = partial.cor$p.value,n=nrow(dt.sub))
  
  return(result)
}
sg.models.phd <- mclapply(mets,PartialCor,mc.cores = 5)
sg.result.phd <- rbindlist(sg.models.phd)
sg.result.phd[,p.adj := p.adjust(p.value,method = "bonferroni")]
sg.result.phd.sub <- sg.result.phd[p.adj < 0.05,]

fwrite(sg.result.phd.sub,"~/data/PHDI_Metabolites_PartialCorr_6covs.csv")

sg.result.phd.sub <- fread("~/data/PHDI_Metabolites_PartialCorr_6covs.csv")
sg.result.phd.sub[,p.sign:=symnum(p.adj, corr = FALSE, na = FALSE, 
                                  cutpoints = c(0, 1e-04, 0.001, 0.01, 0.05, 1),
                                  symbols = c("****", "***", "**", "*", "ns"))]

# ---------------------------------------------------------------------------- #
# metabolite-wide associations with incident diseases
# covariates with NAs: fill with median 
dt.comb[,act:=ifelse(is.na(act),median(act,na.rm = T),act)]
dt.comb[,bmi:=ifelse(is.na(bmi),median(bmi,na.rm = T),bmi)]
dt.comb[,calor:=ifelse(is.na(calor),median(calor,na.rm = T),calor)]
dt.comb[,alco:=ifelse(is.na(alco),median(alco,na.rm = T),alco)]

PropCox <- function(xFeature = mets[1]){
  dead.m1.f <- as.formula(paste0("Surv(tdead, dead) ~ ", xFeature,
                                 " + agemo + strata(cacoall, cohort, endpoint)"))
  dead.m2.f <- as.formula(paste0("Surv(tdead, dead) ~ ", xFeature,
                                 " + agemo +white + fast + mvt + diab + htn + hcl + hbpmed +
                    cholmed + smk + bmi + act + calor + alco +
                    strata(cacoall, cohort, endpoint)"))
  
  # cause specific death: cancer and cvd
  dead_can.m1.f <- as.formula(paste0("Surv(tdead, dead_can) ~ ", xFeature,
                                     " + agemo + strata(cacoall, cohort, endpoint)"))
  dead_can.m2.f <- as.formula(paste0("Surv(tdead, dead_can) ~ ", xFeature,
                                     " + agemo +white + fast + mvt + diab + htn + hcl + hbpmed +
                    cholmed + smk + bmi + act + calor + alco +
                    strata(cacoall, cohort, endpoint)"))
  dead_cvd.m1.f <- as.formula(paste0("Surv(tdead, dead_cvd) ~ ", xFeature,
                                     " + agemo + strata(cacoall, cohort, endpoint)"))
  dead_cvd.m2.f <- as.formula(paste0("Surv(tdead, dead_cvd) ~ ", xFeature,
                                     " + agemo +white + fast + mvt + diab + htn + hcl + hbpmed +
                    cholmed + smk + bmi + act + calor + alco +  mifh +
                    strata(cacoall, cohort, endpoint)"))
  
  
  t2d.m1.f <- as.formula(paste0("Surv(tdb2, db2case) ~ ", xFeature,
                                " + agemo + strata(cacoall, cohort, endpoint)"))
  t2d.m2.f <- as.formula(paste0("Surv(tdb2, db2case) ~ ", xFeature,
                                " + agemo +white + fast + mvt + diab + htn + hcl + hbpmed +
                    cholmed + smk + bmi + act + calor + alco +
                    strata(cacoall, cohort, endpoint)"))
  cvd.m1.f <- as.formula(paste0("Surv(tcvd, cvdcase) ~ ", xFeature,
                                " + agemo + strata(cacoall, cohort, endpoint)"))
  cvd.m2.f <- as.formula(paste0("Surv(tcvd, cvdcase) ~ ", xFeature,
                                " + agemo +white + fast + mvt + diab + htn + hcl + hbpmed +
                    cholmed + smk + bmi + act + calor + alco + mifh +
                    strata(cacoall, cohort, endpoint)"))
  chd.m1.f <- as.formula(paste0("Surv(tchd, chdcase) ~ ", xFeature,
                                " + agemo + strata(cacoall, cohort, endpoint)"))
  chd.m2.f <- as.formula(paste0("Surv(tchd, chdcase) ~ ", xFeature,
                                " + agemo +white + fast + mvt + diab + htn + hcl + hbpmed +
                    cholmed + smk + bmi + act + calor + alco + mifh +
                    strata(cacoall, cohort, endpoint)"))
  str.m1.f <- as.formula(paste0("Surv(tstr, strcase) ~ ", xFeature,
                                " + agemo + strata(cacoall, cohort, endpoint)"))
  str.m2.f <- as.formula(paste0("Surv(tstr, strcase) ~ ", xFeature,
                                " + agemo +white + fast + mvt + diab + htn + hcl + hbpmed +
                    cholmed + smk + bmi + act + calor + alco + mifh +
                    strata(cacoall, cohort, endpoint)"))
  
  dead.m1 <- coxph(dead.m1.f, data = dt.comb)
  dead.m2 <- coxph(dead.m2.f,data = dt.comb)
  dead_can.m1 <- coxph(dead_can.m1.f, data = dt.comb)
  dead_can.m2 <- coxph(dead_can.m2.f,data = dt.comb)
  dead_cvd.m1 <- coxph(dead_cvd.m1.f, data = dt.comb)
  dead_cvd.m2 <- coxph(dead_cvd.m2.f,data = dt.comb)
  t2d.m1 <- coxph(t2d.m1.f, data = dt.comb[tdb2 >0])
  t2d.m2 <- coxph(t2d.m2.f,data = dt.comb[tdb2 >0])
  cvd.m1 <- coxph(cvd.m1.f, data = dt.comb)
  cvd.m2 <- coxph(cvd.m2.f,data = dt.comb)
  chd.m1 <- coxph(chd.m1.f, data = dt.comb)
  chd.m2 <- coxph(chd.m2.f,data = dt.comb)
  str.m1 <- coxph(str.m1.f, data = dt.comb)
  str.m2 <- coxph(str.m2.f,data = dt.comb)
  
  result <- list(dead.m1,dead.m2,dead_can.m1,dead_can.m2,
                 dead_cvd.m1,dead_cvd.m2,
                 t2d.m1,t2d.m2,cvd.m1,cvd.m2,
                 chd.m1,chd.m2,str.m1,str.m2)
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
                     "Cancer\nmortality model 1","Cancer\nmortality model 2",
                     "CVD\nmortality model 1","CVD\nmortality model 2",
                     "T2D model 1","T2D model 2", 
                     "CVD model 1","CVD model 2",
                     "CHD model 1","CHD model 2","Stroke model 1","Stroke model 2")
  result.dt <- rbindlist(result,idcol = T)
  return(result.dt)
}
sg.result <- rbindlist(mclapply(sg.result.phd.sub$Feature,GetHR,mc.cores = 5))
sg.result[, p.adj := p.adjust(p.value,"bonferroni"),by = c(".id")]
sg.result[p.adj<0.05, group := "sig."]

sg.result[,p.sign:=symnum(p.adj, corr = FALSE, na = FALSE, 
                          cutpoints = c(0, 1e-04, 0.001, 0.01, 0.05, 1),
                          symbols = c("****", "***", "**", "*", "ns"))]
sg.result[,HR:=sprintf("%.02f (%.02f, %.02f)",`exp(coef)`,`lower .95`,`upper .95`)]

sg.result.oi <- sg.result[`.id` %in% c("CVD model 2","CHD model 2","CVD\nmortality model 2","Total\nmortality model 2") 
                          & p.adj<0.05,]
sg.result.oi$rn <- gsub("\n"," ", sg.result.oi$rn)
sg.result.oi$rn <- gsub("model 2","", sg.result.oi$rn)

sg.result.oi[,.N, by = `.id`]

fwrite(sg.result,"~/data/PHDI_Metabolites_Cox_6covs.csv")
fwrite(sg.result.oi,"~/data/PHDI_Metabolites_Cox_6covs_sig.csv")

sg.result <- fread("~/data/PHDI_Metabolites_Cox_6covs.csv")

# ---------------------------------------------------------------------------- #
sg.result.sub <- sg.result[grepl("model 2",`.id`) & rn %in% sg.result.phd.sub$Feature  & !grepl("T2D",`.id`)]
sg.result.sub.info <- merge(sg.result.sub,met.info,by.x = "rn",by.y = "hmdb_id")
sg.result.sub.stat <- sg.result.sub[p.adj<0.05,.N,by = rn]
nrow(sg.result.sub.stat)


PlotHCA <- function(xFeature = sg.result.sub.stat$rn){
  map2 <- met.info$metabolite_name
  names(map2) <- met.info$hmdb_id
  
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
ggsave(plot = PlotHCA(xFeature = sg.result.sub.stat$rn),
       filename = sprintf("~/figures/MWAS_PartialCorr_%.0fcox_6covs.pdf",nrow(sg.result.sub.stat)),
       width = 3.5,height = 6)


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
ggsave(filename = "~/figures/MWAS_Venn_Outcomes_6covs.pdf",
       plot = vennofIS,width = 4,height = 4)



# ---------------------------------------------------------------------------- #
# MSEA
library(Biobase)
#source("https://bioconductor.org/biocLite.R")
#biocLite("fgsea")
library(fgsea)
hmdb_name <- fread(file = "~/data/MSEA/met264_MSEA_TGchain.csv", sep =",", header = T, stringsAsFactors = F)

# cols <- c("hmdb_id","metabolite_name","class_metabolon")
# met.info.sub <- met.info[hmdb_id %in% setdiff(metabolites,hmdb_name$met),..cols]
# met.info.sub[,metabolite_name:=gsub("\\/.*","",metabolite_name)]
# colnames(met.info.sub) <- c("met","metabolite_name","class") 


cols <- c("met","metabolite_name","class")
hmdb_name_full <- hmdb_name[,..cols]

sg.info <- merge(hmdb_name_full, sg.result.phd.sub, by.x = "met",by.y = "Feature")
setDT(sg.info)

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

sg.info <- assignClassBasedOnName(sg.info)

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
# fgsea_PHD[,lbl:=ifelse(padj<0.05,"*","")]

# using bonferroni-adjusted p
fgsea_PHD[,p.adj:=p.adjust(pval,method = "bonferroni")]
fgsea_PHD[,lbl:=ifelse(p.adj<0.05,"*","")]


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
ggsave(filename = "~/figures/MWAS_enrichment_PHD_6covs.pdf",
       plot = p.msea,width = 4,height = 3)

# ---------------------------------------------------------------------------- #
# Pie plot: metabolite classes
sum(mets %in% hmdb_name$met)

getPalette <- colorRampPalette(c( "#F8AFA8FF","white","#FDDDA0FF", "white","#7FC0C6FF"))

tt <- hmdb_name[met %in% mets,.N,by = CATE][order(N,decreasing = T)]
set.seed(2024)
myPalette <- sample(getPalette(10),replace = F)
names(myPalette) <- tt$CATE[1:10]


PlotPie <- function(xMet = mets){
  dt.sub <- hmdb_name[met %in% xMet,]
  dt.stat <- dt.sub[,.N,by = CATE]
  dt.stat[,value:= N/sum(N)*100]
  dt.stat[N < 5,class2 := "Others"]
  dt.stat[N >= 5,class2 := CATE]
  
  dt.stat2 <- dt.stat[,.(N2 = sum(N)), by = class2]
  dt.stat2[,value:= N2/sum(N2)*100]
  
  dt.stat2[,class2:=factor(class2,levels = names(myPalette))]
  dt.stat2.od <- dt.stat2[order(class2,decreasing = F)]
  
  p <- ggplot(dt.stat2.od, aes(x="", y=value, fill=class2))+
    geom_bar(width = 1, stat = "identity",color="black",
             linejoin = 'bevel') + coord_polar("y") +
    scale_fill_manual(values = myPalette) + 
    theme_void() +
    theme(axis.text.x=element_blank())+
    geom_text(aes(y = 100 - cumsum(value) + value/2, 
                  label = sprintf("%s\n(%.0f)",class2,N2)), size=4.5) +
    labs(x = "", y = "");p
  
  return(p)
}

pdf(sprintf("~/figures/Pie_AllMetabolites_%.0f_6covs.pdf",length(mets)),width = 6,height = 5)
PlotPie(xMet = mets)
dev.off()

pdf(sprintf("~/figures/Pie_AllMetabolites_%.0f_6covs.pdf",length(sg.result.phd.sub$Feature)),width = 6,height = 5)
PlotPie(xMet = sg.result.phd.sub$Feature)
dev.off()

writeLines(sprintf("End time: %s",Sys.time()))








