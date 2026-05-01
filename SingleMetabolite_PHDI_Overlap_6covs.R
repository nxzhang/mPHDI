# ---------------------------------------------------------------------------- #
# Cox regression for each metabolite and metabolic signature
# Single metabolites: NHS/NHS2/HPFS vs WHI
# ---------------------------------------------------------------------------- #
library(data.table)
library(ggplot2)
library(ggpubr)


# NHS/NHSII/HPFS
H3.pcor <- fread("~/data/PHDI_Metabolites_PartialCorr_6covs.csv")
H3.cox <- fread("~/data/PHDI_Metabolites_Cox_6covs.csv")

dt.comb <- readRDS("~/data/NHS12HPFS_final_log2.RDS")

mets <- colnames(dt.comb)[grep("HMDB",colnames(dt.comb))]
# scale within each lab
dt.comb[,(mets):=lapply(.SD,scale),.SDcols = mets,by = labcode]

met.info <- fread("~/data/MetabolitesAll_info_202508.csv")
met.info.sub <- met.info[hmdb_id %in% colnames(dt.comb)[grepl("HMDB",colnames(dt.comb))]]
rm(dt.comb)

met.info.pcor <- met.info[hmdb_id %in% H3.pcor$Feature]

H3.pcor.info <- merge(met.info[,c("hmdb_id","metabolite_name"),with = F],H3.pcor,by.y = "Feature",by.x = "hmdb_id")
H3.pcor.info[,metabolite_name:=gsub("/.*","",metabolite_name)]

fwrite(H3.pcor.info,"~/data/PHDI_Metabolites_PartialCorr_6covs_info.csv")

H3.cox.sub <- H3.cox[grepl("model 2",`.id`)   & !grepl("T2D",`.id`)& !grepl("Cancer",`.id`)& !grepl("Stroke",`.id`)]
H3.cox.sub[,`.id`:=gsub(" model 2","",`.id`)]
H3.cox.info <- merge(met.info[,c("hmdb_id","metabolite_name"),with = F],
                     H3.cox.sub,by.y = "rn",by.x = "hmdb_id")
H3.cox.info[,metabolite_name:=gsub("/.*","",metabolite_name)]
H3.cox.info[,HR:=sprintf("%.02f (%.02f, %.02f)",`exp(coef)`,`lower .95`,`upper .95`)]

H3.cox.info[,`.id`:=gsub("\n"," ",`.id`)]
fwrite(H3.cox.info,"~/data/PHDI_Metabolites_Cox_6covs_info.csv")


# ---------------------------------------------------------------------------- #
# WHI
WHI.pcor <- fread("~/data/PHDI_Metabolites_PartialCorr_WHI_6covs.csv")
WHI.cox <- fread("~/data/PHDI_Metabolites_Cox_WHI_6covs.csv")

# read data before RF NA filling
WHI.met.before <- fread("~/data/WHI_met_log2_zscore.csv")

# metabolites info
whi.met.annot <- openxlsx::read.xlsx("~/data/WHI/BA24/BAA24_WHI-MetaboliteAnnotation_additions_10232018.xlsx")
setDT(whi.met.annot)
whi.met.annot[,HMDBID.ny:=gsub("\\*","",HMDB.ID)]
whi.met.annot[,HMDBID.ny:=gsub("HMDB","HMDB00",HMDBID.ny)]
whi.met.annot[,HMDBID.ny:=ifelse(is.na(HMDB.ID),MetabID,HMDBID.ny)]
whi.met.annot.sub <- whi.met.annot[MetabID %in% colnames(WHI.met.before)]
rm(WHI.met.before)

WHI.pcor.info <- merge(whi.met.annot.sub,WHI.pcor,by.y = "Feature",by.x = "MetabID")
fwrite(WHI.pcor.info,"~/data/PHDI_Metabolites_PartialCorr_WHI_6covs_info.csv")


WHI.cox.info <- merge(WHI.cox[grepl("model 2",`.id`) & rn %in% WHI.pcor.info$Feature],
                      whi.met.annot.sub,by.x = "rn",by.y = "MetabID")

WHI.cox.sub <- WHI.cox[grepl("model 2",`.id`)   & !grepl("T2D",`.id`)& !grepl("Cancer",`.id`)& !grepl("Stroke",`.id`)]
WHI.cox.sub[,`.id`:=gsub(" model 2","",`.id`)]
WHI.cox.info <- merge(whi.met.annot.sub,WHI.cox.sub,by.y = "rn",by.x = "MetabID")
WHI.cox.info[,HR:=sprintf("%.02f (%.02f, %.02f)",`exp(coef)`,`lower .95`,`upper .95`)]

WHI.cox.info[,`.id`:=gsub("\n"," ",`.id`)]
fwrite(WHI.cox.info,"~/data/PHDI_Metabolites_Cox_WHI_6covs_info.csv")


# 1. overlap of metabolites between two cohort
library(ggvenn)
# get a list of lists
met.lists <- list(met.info.sub$hmdb_id,whi.met.annot.sub$HMDBID.ny)
# name nested lists
names(met.lists) <- c("NHS/NHSII/HPFS","WHI")
vennofIS <- ggvenn(
  met.lists,
  fill_color = rev(c( "#E9DABAFF",  "#5E98C6FF")),
  stroke_size = 0.5, set_name_size = 5,
  show_percentage = F
)
# ggsave(filename = "~/figures/Venn_OverlapMet.pdf",
#        plot = vennofIS,width = 4,height = 4)


# 2. overlap of PHDI-related metabolites
mets.overlap <- intersect(met.info.sub$hmdb_id,whi.met.annot.sub$HMDBID.ny)
met.lists <- list(H3.pcor[Feature %in% mets.overlap]$Feature,WHI.pcor.info[HMDBID.ny %in% mets.overlap]$HMDBID.ny)
names(met.lists) <- c("NHS/NHSII/HPFS","WHI")
vennofIS <- ggvenn(
  met.lists,
  fill_color = rev(c( "#E9DABAFF",  "#5E98C6FF")),
  stroke_size = 0.5, set_name_size = 5,
  show_percentage = F
)
# ggsave(filename = "~/figures/Venn_OverlapMet_PHDI-related.pdf",
#        plot = vennofIS,width = 4,height = 4)


# 2.1 Heatmap of overlapped PHDI-related metabolites
mets.overlap.inpcor <- H3.pcor[Feature %in% WHI.pcor.info$HMDBID.ny][order(rho)]$Feature

PlotHCA <- function(xDT.pcor = H3.pcor,xDT.cox = H3.cox.info,xFeature = mets.overlap.inpcor){
  map2 <- met.info$metabolite_name
  names(map2) <- met.info$hmdb_id
  
  # rho 
  dt.rho <- xDT.pcor[Feature %in% xFeature]
  
  dt.rho$NameA <- map2[dt.rho$Feature]
  dt.rho[,NameA:=gsub("/.*","",NameA)]
  dt.rho[,x:="Rho"]
  
  dt.rho[,Feature:=factor(Feature,levels = xFeature)]
  dt.rho.od <- dt.rho[order(Feature)]
  
  dt.rho$NameA  <- factor(dt.rho$NameA ,levels = dt.rho.od$NameA )
  
  
  p.rho <- ggplot(dt.rho, aes(x = x, y = NameA,fill = rho)) +
    geom_tile()+
    geom_text(aes(label = sprintf("%.2f",rho)),
              color = "black", size = 2) +
    labs(x = NULL, y = NULL, fill = "Spearman\npartial\ncorrelation") + 
    theme_facetfill2() +
    scale_fill_gradient2(mid="#FBFEF9",high="#A63446",low="#0C6291", limits=c(-0.3,0.3)) +
    scale_x_discrete(position = "top") 

  dt.hr <- xDT.cox[hmdb_id %in% xFeature  & !grepl("T2D",`.id`)]
  dt.hr$NameA <- map2[dt.hr$hmdb_id]
  dt.hr[,NameA:=gsub("/.*","",NameA)]
  dt.hr$NameA  <- factor(dt.hr$NameA ,levels = dt.rho.od$NameA )
  
  dt.hr.sub <- dt.hr[.id %in% c("T2D","CVD","CHD","Total mortality")]
  dt.hr.sub$`.id`  <- factor(dt.hr.sub$`.id` ,levels = c("T2D","CVD","CHD","Total mortality") )
  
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
pcor.overlap.H3 <- PlotHCA()
ggsave(plot = pcor.overlap.H3,
       filename = sprintf("~/figures/MWAS_PartialCorr_%.0foverlap_H3.pdf",length(mets.overlap.inpcor)),
       width = 3.5,height = 6.3)

PlotHCA2 <- function(xDT.pcor = WHI.pcor.info,xDT.cox = WHI.cox.info,xFeature = mets.overlap.inpcor){
  map2 <- met.info$metabolite_name
  names(map2) <- met.info$hmdb_id
  
  # rho 
  dt.rho <- xDT.pcor[HMDBID.ny %in% xFeature]
  
  dt.rho$NameA <- map2[dt.rho$HMDBID.ny]
  dt.rho[,NameA:=gsub("/.*","",NameA)]
  dt.rho[,x:="Rho"]
  
  dt.rho[,HMDBID.ny:=factor(HMDBID.ny,levels = xFeature)]
  dt.rho.od <- dt.rho[order(HMDBID.ny)]
  
  dt.rho$NameA  <- factor(dt.rho$NameA ,levels = dt.rho.od$NameA )
  
  
  p.rho <- ggplot(dt.rho, aes(x = x, y = NameA,fill = rho)) +
    geom_tile()+
    geom_text(aes(label = sprintf("%.2f",rho)),
              color = "black", size = 2) +
    labs(x = NULL, y = NULL, fill = "Spearman\npartial\ncorrelation") + 
    theme_facetfill2() +
    scale_fill_gradient2(mid="#FBFEF9",high="#A63446",low="#0C6291", limits=c(-0.3,0.3)) +
    scale_x_discrete(position = "top") 

  dt.hr <- xDT.cox[HMDBID.ny %in% xFeature  & !grepl("T2D",`.id`)]
  dt.hr$NameA <- map2[dt.hr$HMDBID.ny]
  dt.hr[,NameA:=gsub("/.*","",NameA)]
  dt.hr$NameA  <- factor(dt.hr$NameA ,levels = dt.rho.od$NameA )
  
  dt.hr.sub <- dt.hr[.id %in% c("T2D","CVD","CHD","Total mortality")]
  dt.hr.sub$`.id`  <- factor(dt.hr.sub$`.id` ,levels = c("T2D","CVD","CHD","Total mortality") )
  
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
  comb.all <- plot_grid(comb.left,legends,rel_widths = c(4,1),
                        ncol = 2,axis = 'tb')
  return(comb.all)
  
}
pcor.overlap.WHI <- PlotHCA2()
ggsave(plot = pcor.overlap.WHI,
       filename = sprintf("~/figures/MWAS_PartialCorr_%.0foverlap_WHI.pdf",length(mets.overlap.inpcor)),
       width = 3.5,height = 6.3)



# 3. overlap of metabolites with metabolomic signature of PHDI
models.cv <- readRDS("~/data/result/Model_10foldCV_Mode_202512_6covs.RDS")
model.best <- models.cv$model[comment == "Best"]
metabolites <- gsub("re","",model.best$Feature[-1])


met.lists <- list(H3.pcor$Feature,metabolites)
names(met.lists) <- c("PHDI-associated","Metabolomic signature")
vennofIS <- ggvenn(
  met.lists,
  fill_color = rev(c( "#E9DABAFF",  "#5E98C6FF")),
  stroke_size = 0.5, set_name_size = 5,
  show_percentage = F
)
ggsave(filename = "~/figures/Venn_OverlapMet_MetSig.pdf",
       plot = vennofIS,width = 4,height = 4)



# 4. overlap of metabolites with metabolomic signature of PHDI in WHI
met.lists <- list(whi.met.annot.sub$HMDBID.ny,metabolites)
names(met.lists) <- c("WHI","Metabolomic signature")
vennofIS <- ggvenn(
  met.lists,
  fill_color = rev(c( "#E9DABAFF",  "#5E98C6FF")),
  stroke_size = 0.5, set_name_size = 5,
  show_percentage = F
)
ggsave(filename = "~/figures/Venn_OverlapMet_MetSig_WHI.pdf",
       plot = vennofIS,width = 4,height = 4)


# 5. metabolite groups of met sig
met.info.sig <- met.info[hmdb_id %in% metabolites]

hmdb_name <- fread(file = "~/data/MSEA/met264_MSEA_TGchain.csv", sep =",", header = T, stringsAsFactors = F)

getPalette <- colorRampPalette(c( "#F8AFA8FF","white","#FDDDA0FF", "white","#7FC0C6FF"))

tt <- hmdb_name[met %in% met.info.sig$hmdb_id,.N,by = CATE][order(N,decreasing = T)]
set.seed(2024)
myPalette <- sample(getPalette(10),replace = F)
names(myPalette) <- tt$CATE[1:10]

PlotPie <- function(xMet = met.info.sig$hmdb_id){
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

pdf("~/figures/Pie_AllMetabolites_MetSig.pdf",width = 6,height = 5)
PlotPie(xMet = met.info.sig$hmdb_id)
dev.off()











