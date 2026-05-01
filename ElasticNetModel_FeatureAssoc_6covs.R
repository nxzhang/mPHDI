writeLines(sprintf("Start time: %s",Sys.time()))

# ---------------------------------------------------------------------------- #
# Selected features associations
# ---------------------------------------------------------------------------- #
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

# ---------------------------------------------------------------------------- #
# Spearman partial correlation with each food group 
library(ppcor)
cols <- colnames(dt.comb)[grep("phd_.*_avg",colnames(dt.comb))]
fdgps <- cols[!grepl("phd_.*I_avg",cols)]
fdgps.index <- cols[grepl("phd_.*I_avg",cols)]


fdgps.info <- data.table(food_group = c(fdgps,"phd_avg"),
                         food_group_index = c(fdgps.index,"phd_avg"),
                         name = c("Whole grains", "Starchy vegetables", "Vegetables", 
                                  "Whole fruits", "Dairy", "Red/processed meat", "Poultry",
                                  "Eggs", "Fish", "Nuts and seeds", "Legumes", "Soy",
                                  "Unsaturated oils", "Saturated oils, transfat", 
                                  "Added sugar and fruit juices","PHDI"))
fdgps.info.od <- fdgps.info[c(1,3,4,9,5,10,11,12,13,2,6,7,8,14,15,16)]


fdgps.cor <- rbindlist(mclapply(metabolites, function(a){
  result_tmp <- rbindlist(lapply(fdgps.info$food_group, function(b){
    dt_null <- data.table("featureA" = a, "featureB" = b)
    df_sub <- na.omit(dt.comb[, c(a, b, "calor"),with = F])
    if(a == b){ 
      dt_null$estimate <- 1
      return(dt_null)
    }
    
    try(result <- data.table(pcor.test(
      x = df_sub[, get(a)],
      y = df_sub[, get(b)],
      z = df_sub[, get("calor")],
      method = "spearman")), silent = T)
    if(!exists("result")) return(dt_null)
    result$featureA <- a
    result$featureB <- b
    return(result)
  }), fill = T)
  return(result_tmp)
}, mc.cores = 6), fill=T)
fdgps.cor[,p.adj := p.adjust(p.value,method = "bonferroni")]
fdgps.cor[,p.sign:= ifelse(p.adj < 0.05,"*","")]

fdgpsI.cor <- rbindlist(mclapply(metabolites, function(a){
  result_tmp <- rbindlist(lapply(fdgps.info$food_group_index, function(b){
    dt_null <- data.table("featureA" = a, "featureB" = b)
    df_sub <- na.omit(dt.comb[, c(a, b, "calor"),with = F])
    try(result <- data.table(pcor.test(
      x = df_sub[, get(a)],
      y = df_sub[, get(b)],
      z = df_sub[, get("calor")],
      method = "spearman")), silent = T)
    if(!exists("result")) return(dt_null)
    result$featureA <- a
    result$featureB <- b
    return(result)
  }), fill = T)
  return(result_tmp)
}, mc.cores = 6), fill=T)

fdgpsI.cor[,p.adj := p.adjust(p.value,method = "bonferroni")]
fdgpsI.cor[,p.sign:= ifelse(p.adj < 0.05,"*","")]


# ---------------------------------------------------------------------------- #
# Variance of metabolite profiles explained by each food group 

# fill in NAs in covariates
dt.comb[,act:=ifelse(is.na(act),median(act,na.rm = T),act)]
dt.comb[,bmi:=ifelse(is.na(bmi),median(bmi,na.rm = T),bmi)]
dt.comb[,calor:=ifelse(is.na(calor),median(calor,na.rm = T),calor)]
dt.comb[,alco:=ifelse(is.na(alco),median(alco,na.rm = T),alco)]

metabolites.og <- gsub("re","",model.best$Feature[-1])
fdgps.var <- rbindlist(mclapply(metabolites.og, function(a){
  result_tmp <- rbindlist(lapply(fdgps.info[name != "PHDI"]$food_group, function(b){
    covs <-  c( "calor","agemo", "fast", "mvt", "htn", "hcl",  "hbpmed", "cholmed", "smk", "bmi","alco")
    cols <- c(a, b, covs)
    df_sub <- na.omit(dt.comb[,..cols])
    
    form_reduced <- as.formula(paste0(a," ~ ", paste(covs,collapse = "+")))
    form_full    <- as.formula(paste0(a," ~ ", paste(covs,collapse = "+"), "+", b))
    
    m0 <- lm(form_reduced, data = df_sub)
    m1 <- lm(form_full, data = df_sub)
    
    # Total Sum of Squares
    tss <- sum((df_sub[,get(a)] - mean(df_sub[,get(a)]))^2)
    
    r2_reduced <- 1 - sum(residuals(m0)^2)/tss
    r2_full    <- 1 - sum(residuals(m1)^2)/tss
    r2_foodgp    <- r2_full - r2_reduced
    
    # Partial F-test for the diet block
    tt <- anova(m0, m1)
    p_block <- tt$`Pr(>F)`[2]
    
    result <- data.table(Feature = a,
                         FoodGp = b,
                         r2_covariates = r2_reduced,
                         r2_full       = r2_full,
                         r2_foodgp       = r2_foodgp,
                         p_block       = p_block)
    return(result)
    
  }))
  return(result_tmp)
}, mc.cores = 6), fill=T)
fdgps.var[,p.adj := p.adjust(p_block,method = "bonferroni")]

fdgps.var.oi <- fdgps.var[p.adj < 0.05,]

PlotHCA <- function(xDT = fdgpsI.cor){
  toplot <- copy(xDT)
  
  if(grepl("I_avg",toplot$featureB[1])){
    map <- fdgps.info$name
    names(map) <- fdgps.info$food_group_index
    toplot$NameB <- map[toplot$featureB]
  }else{
    map <- fdgps.info$name
    names(map) <- fdgps.info$food_group
    toplot$NameB <- map[toplot$featureB]
  }
  
  map2 <- met.info$metabolite_name2
  names(map2) <- met.info$hmdb_id_re
  toplot$NameA <- map2[toplot$featureA]
  
  # coefficient 
  model.best.info <- merge(model.best[Feature %in% unique(xDT$featureA),],met.info,by.x = "Feature",by.y = "hmdb_id_re",all.x = T)
  model.best.info$metabolite_name2 <- factor(model.best.info$metabolite_name2,
                                             levels = unique(model.best.info[order(abs(coeff),decreasing = T)]$metabolite_name2))
  toplot$NameA  <- factor(toplot$NameA ,levels = levels(model.best.info$metabolite_name2))
  
  toplot.PHDI <- toplot[featureB == "phd_avg"]
  toplot <- toplot[featureB != "phd_avg"]
  
  dt.wide <- dcast.data.table(toplot,NameA~NameB,value.var = "estimate")
  dt.mt <- as.matrix(dt.wide[,-1])
  rownames(dt.mt) <- dt.wide$NameA
  
  col.clust <- hclust(dist(t(dt.mt)), "ave")
  col.order <- col.clust$labels[col.clust$order]
  
  row.clust <- hclust(dist(dt.mt), "ave")
  row.order <- rev(row.clust$labels[row.clust$order])
  
  toplot$NameB  <- factor(toplot$NameB ,levels = col.order)
  toplot$NameA  <- factor(toplot$NameA ,levels = row.order)
  model.best.info$metabolite_name2 <- factor(model.best.info$metabolite_name2,levels = row.order)
  model.best.info[,coeffdir := ifelse(coeff > 0, "pos","neg")]
  
  toplot.PHDI$NameA  <- factor(toplot.PHDI$NameA ,levels = row.order)
  
  p.coeff <- ggplot(model.best.info, aes(x = coeff, y = metabolite_name2,fill = coeffdir))+
    geom_bar(position="stack", stat="identity") +
    scale_fill_manual(values = c(pos = "#FC8D59",neg = "#91BFDB")) +
    labs(x = "Signature coefficient", y = NULL) + 
    scale_x_continuous(position = "top",breaks = c(-1,-0.5,0,0.5,1)) +
    theme_facetfill2() +
    theme( # axis.title.x = element_text(vjust = 1),
      axis.title.y = element_blank(),
      strip.text.y = element_text(angle = 0)) 
  
  p.cor <- ggplot(data = toplot, aes(y = NameA, x = NameB, fill=estimate)) +
    geom_tile()+
    geom_text(aes(label = ifelse(p.sign != "ns",p.sign,"")),
              color = "black", size = 2) +
    labs(x = NULL, y = NULL, fill = "Spearman\npartial\ncorrelation") + 
    theme_facetfill2() +
    scale_fill_gradient2(mid="#FBFEF9",high="#A63446",low="#0C6291", limits=c(-0.4,0.4),breaks = c(-0.4,-0.2,0,0.2,0.4)) +
    scale_x_discrete(position = "top") +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust= 0),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          legend.position = "bottom")
  
  p.cor2 <- ggplot(data = toplot.PHDI, aes(y = NameA, x = NameB, fill=estimate)) +
    geom_tile()+
    geom_text(aes(label = ifelse(p.sign != "ns",p.sign,"")),
              color = "black", size = 2) +
    labs(x = NULL, y = NULL, fill = "Spearman\npartial\ncorrelation") + 
    theme_facetfill2() +
    scale_fill_gradient2(mid="#FBFEF9",high="#A63446",low="#0C6291", limits=c(-0.36,0.36)) +
    scale_x_discrete(position = "top") +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust= 0),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank())
  
  map <- fdgps.info$name
  names(map) <- fdgps.info$food_group
  toplot$NameB <- map[toplot$featureB]
  
  fdgps.var.info <- merge(fdgps.var,met.info,by.x = "Feature",by.y = "hmdb_id",all.x = T)
  fdgps.var.info$metabolite_name2 <- factor(fdgps.var.info$metabolite_name2,levels = row.order)
  fdgps.var.info$FoodGp2 <- map[fdgps.var.info$FoodGp]
  fdgps.var.info[,FoodGp2:=factor(FoodGp2,levels = fdgps.info.od$name)]
  fdgps.var.info[,comment:= fifelse(p.adj < 0.05,"Adjusted P < 0.05","Not significant")]
  fdgps.var.info[,comment:= factor(comment)]
  fdgps.var.info[,r2_foodgp_100 := r2_foodgp*100]
  fdgps.var.info[p.adj > 0.05,r2_foodgp_100 := 0]
  
  p.var <- ggplot(fdgps.var.info, aes(x = r2_foodgp_100, y = metabolite_name2,fill = FoodGp2))+
    geom_bar(position="stack", stat="identity") +
    scale_fill_manual(values = getPalette2(15)) +
    labs(x = "Explained variance in the metabolite (%)", y = NULL, fill = "Food group") + 
    scale_x_continuous(position = "top") +
    theme_facetfill2() +
    theme( # axis.title.x = element_text(vjust = 1),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank()) 
  
  # Merging legends
  legend_1 <- get_legend(p.coeff)
  legend_2 <- get_legend(p.cor)
  legend_3 <- get_legend(p.var)
  
  legends <- ggarrange(legend_1, legend_2,legend_3, nrow=3)
  
  # Combining plots
  rm_legend <- function(p){p + theme(legend.position = "none")}
  
  # plots + merged legends
  comb.left <- plot_grid(plotlist = lapply(list(p.coeff,p.cor2,p.cor,p.var),rm_legend),
                         rel_widths  = c(2,0.25,2,1.5), ncol = 4,
                         align = 'h', axis = 'tb')  

  comb.all <- plot_grid(comb.left,legends,rel_widths = c(5.5,1.5),
                        ncol = 2,axis = 'tb')
  return(comb.all)
  
}
ggsave(plot = PlotHCA(xDT = fdgpsI.cor),
       filename = "~/figures/EnetModel_Coeff_all_Corr_Var_Index_6covs.pdf",
       width = 11,height = 10)
ggsave(plot = PlotHCA(xDT = fdgps.cor),
       filename = "~/figures/EnetModel_Coeff_all_Corr_Var_6covs.pdf",
       width = 11,height = 10)

PlotHCA2 <- function(xDT = fdgpsI.cor){
  toplot <- copy(xDT)
  
  if(grepl("I_avg",toplot$featureB[1])){
    map <- fdgps.info$name
    names(map) <- fdgps.info$food_group_index
    toplot$NameB <- map[toplot$featureB]
  }else{
    map <- fdgps.info$name
    names(map) <- fdgps.info$food_group
    toplot$NameB <- map[toplot$featureB]
  }
  
  map2 <- met.info$metabolite_name2
  names(map2) <- met.info$hmdb_id_re
  toplot$NameA <- map2[toplot$featureA]
  
  # coefficient 
  model.best.info <- merge(model.best[Feature %in% unique(xDT$featureA),],met.info,by.x = "Feature",by.y = "hmdb_id_re",all.x = T)
  model.best.info$metabolite_name2 <- factor(model.best.info$metabolite_name2,
                                             levels = unique(model.best.info[order(abs(coeff),decreasing = T)]$metabolite_name2))
  toplot$NameA  <- factor(toplot$NameA ,levels = levels(model.best.info$metabolite_name2))
  
  toplot.PHDI <- toplot[featureB == "phd_avg"]
  toplot <- toplot[featureB != "phd_avg"]
  
  dt.wide <- dcast.data.table(toplot,NameA~NameB,value.var = "estimate")
  dt.mt <- as.matrix(dt.wide[,-1])
  rownames(dt.mt) <- dt.wide$NameA
  
  col.clust <- hclust(dist(t(dt.mt)), "ave")
  col.order <- col.clust$labels[col.clust$order]
  
  row.clust <- hclust(dist(dt.mt), "ave")
  row.order <- rev(row.clust$labels[row.clust$order])
  
  toplot$NameB  <- factor(toplot$NameB ,levels = col.order)
  toplot$NameA  <- factor(toplot$NameA ,levels = row.order)
  model.best.info$metabolite_name2 <- factor(model.best.info$metabolite_name2,levels = row.order)
  model.best.info[,coeffdir := ifelse(coeff > 0, "pos","neg")]
  
  toplot.PHDI$NameA  <- factor(toplot.PHDI$NameA ,levels = row.order)
  
  p.coeff <- ggplot(model.best.info, aes(x = coeff, y = metabolite_name2,fill = coeffdir))+
    geom_bar(position="stack", stat="identity") +
    scale_fill_manual(values = c(pos = "#FC8D59",neg = "#91BFDB")) +
    labs(x = "Signature coefficient", y = NULL) + 
    scale_x_continuous(position = "top",breaks = c(-1,-0.5,0,0.5,1)) +
    theme_facetfill2() +
    theme( # axis.title.x = element_text(vjust = 1),
      axis.title.y = element_blank(),
      strip.text.y = element_text(angle = 0)) 
  
  p.cor <- ggplot(data = toplot, aes(y = NameA, x = NameB, fill=estimate)) +
    geom_tile()+
    geom_text(aes(label = ifelse(p.sign != "ns",p.sign,"")),
              color = "black", size = 2) +
    labs(x = NULL, y = NULL, fill = "Spearman\npartial\ncorrelation") + 
    theme_facetfill2() +
    scale_fill_gradient2(mid="#FBFEF9",high="#A63446",low="#0C6291", limits=c(-0.4,0.4),breaks = c(-0.4,-0.2,0,0.2,0.4)) +
    scale_x_discrete(position = "top") +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust= 0),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          legend.position = "bottom")
  
  p.cor2 <- ggplot(data = toplot.PHDI, aes(y = NameA, x = NameB, fill=estimate)) +
    geom_tile()+
    geom_text(aes(label = ifelse(p.sign != "ns",p.sign,"")),
              color = "black", size = 2) +
    labs(x = NULL, y = NULL, fill = "Spearman\npartial\ncorrelation") + 
    theme_facetfill2() +
    scale_fill_gradient2(mid="#FBFEF9",high="#A63446",low="#0C6291", limits=c(-0.36,0.36)) +
    scale_x_discrete(position = "top") +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust= 0),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank())
  
  map <- fdgps.info$name
  names(map) <- fdgps.info$food_group
  toplot$NameB <- map[toplot$featureB]
  
  fdgps.var.info <- merge(fdgps.var,met.info,by.x = "Feature",by.y = "hmdb_id",all.x = T)
  fdgps.var.info$metabolite_name2 <- factor(fdgps.var.info$metabolite_name2,levels = row.order)
  fdgps.var.info$FoodGp2 <- map[fdgps.var.info$FoodGp]
  fdgps.var.info[,FoodGp2:=factor(FoodGp2,levels = fdgps.info.od$name)]
  fdgps.var.info[,comment:= fifelse(p.adj < 0.05,"Adjusted P < 0.05","Not significant")]
  fdgps.var.info[,comment:= factor(comment)]
  
  p.var <- ggplot(fdgps.var.info, aes(x = r2_foodgp*100, y = metabolite_name2,fill = FoodGp2))+
    geom_bar(aes(alpha = comment),position="fill", stat="identity") +
    scale_alpha_discrete(range = c(1,0.1))+
    scale_fill_manual(values = getPalette2(15)) +
    labs(x = "Explained variance in the metabolite (%)", y = NULL, fill = "Food group") + 
    scale_x_continuous(position = "top") +
    theme_facetfill2() +
    theme( # axis.title.x = element_text(vjust = 1),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank()) 
  
  # Merging legends
  legend_1 <- get_legend(p.coeff)
  legend_2 <- get_legend(p.cor)
  legend_3 <- get_legend(p.var)
  
  legends <- ggarrange(legend_1, legend_2,legend_3, nrow=3)
  
  # Combining plots
  rm_legend <- function(p){p + theme(legend.position = "none")}
  
  # plots + merged legends
  comb.left <- plot_grid(plotlist = lapply(list(p.coeff,p.cor2,p.cor,p.var),rm_legend),
                         rel_widths  = c(2,0.25,2,1.5), ncol = 4,
                         align = 'h', axis = 'tb')  
  # comb.right <- plot_grid(legend_1,legend_2,
  #                         rel_widths  = c(1,1), ncol = 1,
  #                         align = 'v', axis = 'tblr') 
  comb.all <- plot_grid(comb.left,legends,rel_widths = c(5.5,1.5),
                        ncol = 2,axis = 'tb')
  return(comb.all)
  
}
ggsave(plot = PlotHCA2(xDT = fdgpsI.cor),
       filename = "~/figures/EnetModel_Coeff_all_Corr_Var2_Index_6covs.pdf",
       width = 11,height = 10)
ggsave(plot = PlotHCA2(xDT = fdgps.cor),
       filename = "~/figures/EnetModel_Coeff_all_Corr_Var2_6covs.pdf",
       width = 11,height = 10)

# ---------------------------------------------------------------------------- #
# just for index and metabolites
PlotCor <- function(xDT = fdgpsI.cor){
  toplot <- copy(xDT)
  
  if(grepl("I_avg",toplot$featureB[1])){
    map <- fdgps.info$name
    names(map) <- fdgps.info$food_group_index
    toplot$NameB <- map[toplot$featureB]
  }else{
    map <- fdgps.info$name
    names(map) <- fdgps.info$food_group
    toplot$NameB <- map[toplot$featureB]
  }
  
  map2 <- met.info$metabolite_name2
  names(map2) <- met.info$hmdb_id_re
  toplot$NameA <- map2[toplot$featureA]
  
  # coefficient 
  model.best.info <- merge(model.best[Feature %in% unique(xDT$featureA),],met.info,by.x = "Feature",by.y = "hmdb_id_re",all.x = T)
  model.best.info$metabolite_name2 <- factor(model.best.info$metabolite_name2,
                                             levels = unique(model.best.info[order(abs(coeff),decreasing = T)]$metabolite_name2))
  toplot$NameA  <- factor(toplot$NameA ,levels = levels(model.best.info$metabolite_name2))
  
  toplot.PHDI <- toplot[featureB == "phd_avg"]
  toplot <- toplot[featureB != "phd_avg"]
  
  dt.wide <- dcast.data.table(toplot,NameA~NameB,value.var = "estimate")
  dt.mt <- as.matrix(dt.wide[,-1])
  rownames(dt.mt) <- dt.wide$NameA
  
  col.clust <- hclust(dist(t(dt.mt)), "ave")
  col.order <- col.clust$labels[col.clust$order]
  
  row.clust <- hclust(dist(dt.mt), "ave")
  row.order <- rev(row.clust$labels[row.clust$order])
  
  toplot$NameB  <- factor(toplot$NameB ,levels = col.order)
  toplot$NameA  <- factor(toplot$NameA ,levels = row.order)
  
  p.cor <- ggplot(data = toplot, aes(y = NameA, x = NameB, fill=estimate)) +
    geom_tile()+
    geom_text(aes(label = ifelse(p.sign != "ns",p.sign,"")),
              color = "black", size = 2) +
    labs(x = NULL, y = NULL, fill = "Spearman\npartial\ncorrelation") + 
    theme_facetfill2() +
    scale_fill_gradient2(mid="#FBFEF9",high="#A63446",low="#0C6291", limits=c(-0.4,0.4),breaks = c(-0.4,-0.2,0,0.2,0.4)) +
    scale_x_discrete(position = "top") +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust= 0))
  # axis.text.y = element_blank(),
  # axis.ticks.y = element_blank()
  
  
  return(p.cor)
}
ggsave(plot = PlotCor(xDT = fdgpsI.cor),
       filename = "~/figures/EnetModel_Corr_Index_6covs.pdf",
       width = 6,height = 10)

writeLines(sprintf("End time: %s",Sys.time()))








