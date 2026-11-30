# --------------------------------------------------------------------------------
#Purpose: Explore the roles of inflammatory biomarkers in the diet-aging relationship
#Server: nantucket
#Programmer: Huan Yun
#Date: 2026/01/01
# --------------------------------------------------------------------------------

#load packages
library(data.table)
library(readxl)
library(dplyr)
library(plyr)
library(ggpubr)
library(coxme)
library(CMAverse)
library(interactionR)
library(ggalluvial)
library(openxlsx)
library(tibble)
library(ggplot2)
library(ComplexHeatmap)
library(cowplot)
library(circlize)
library(RColorBrewer)

#define functions for analysis
inormal <- function(x){
  qnorm((rank(x, na.last = "keep") - 0.5) / sum(!is.na(x)))
} #inverse-normal transformation

prscat = function(prs,cutofftype,data) { # tertile, decile, top10, top20, topbut10, topbut20
  
  dat = data[c(prs)]
  names(dat) = c("prs")
  dat$cats = 0
  
  y.all = dat$prs
  
  
  if (cutofftype=="tertile") {
    dat$cats[ which( dat$prs>quantile(y.all, 0.33, na.rm=TRUE) ) ] = 1
    dat$cats[ which( dat$prs>quantile(y.all, 0.67, na.rm=TRUE) ) ] = 2
    
  }  else if (cutofftype=="median") {
    dat$cats[ which( dat$prs>quantile(y.all, 0.5, na.rm=TRUE) ) ] = 1
    
  } else if (cutofftype=="decile") {
    dat$cats[ which( dat$prs>quantile(y.all, 0.1, na.rm=TRUE) ) ] = 1
    dat$cats[ which( dat$prs>quantile(y.all, 0.2, na.rm=TRUE) ) ] = 2
    dat$cats[ which( dat$prs>quantile(y.all, 0.3, na.rm=TRUE) ) ] = 3
    dat$cats[ which( dat$prs>quantile(y.all, 0.4, na.rm=TRUE) ) ] = 4
    dat$cats[ which( dat$prs>quantile(y.all, 0.5, na.rm=TRUE) ) ] = 5
    dat$cats[ which( dat$prs>quantile(y.all, 0.6, na.rm=TRUE) ) ] = 6
    dat$cats[ which( dat$prs>quantile(y.all, 0.7, na.rm=TRUE) ) ] = 7
    dat$cats[ which( dat$prs>quantile(y.all, 0.8, na.rm=TRUE) ) ] = 8
    dat$cats[ which( dat$prs>quantile(y.all, 0.9, na.rm=TRUE) ) ] = 9
    
  } else if (cutofftype=="top10") {
    dat$cats[ which( dat$prs>quantile(y.all, 0.9, na.rm=TRUE) ) ] = 1
    
  } else if (cutofftype=="top20") {
    dat$cats[ which( dat$prs>quantile(y.all, 0.8, na.rm=TRUE) ) ] = 1
    
    
  } else if (cutofftype=="topbut10") {
    dat$cats[ which( dat$prs<quantile(y.all, 0.1, na.rm=TRUE) ) ] = -1
    dat$cats[ which( dat$prs>quantile(y.all, 0.9, na.rm=TRUE) ) ] = 1
    
  } else if (cutofftype=="topbut20") {
    dat$cats[ which( dat$prs<quantile(y.all, 0.2, na.rm=TRUE) ) ] = -1
    dat$cats[ which( dat$prs>quantile(y.all, 0.8, na.rm=TRUE) ) ] = 1
    
  } 
  
  dat$cats[is.na(dat$prs)]=NA
  return(dat$cats)
  
}

coxfit <- function(x){
  fit1 = coxph(Surv(ptime_death, dead_all) ~ x + ageyr, data = data)
  fit2 = coxph(Surv(ptime_death, dead_all) ~ x + ageyr + cohort + platform + as.factor(smoking) + actcat + Disease + PC1 + PC2 + PC3 + PC4, data = data)
  fit3 = coxph(Surv(ptime_death, dead_all) ~ x + ageyr + cohort + platform + as.factor(smoking) + actcat + Disease + PC1 + PC2 + PC3 + PC4 + BMIcont, data = data)
  res = cbind(coef(summary(fit1))[1,c(1,3,5)], coef(summary(fit2))[1,c(1,3,5)], coef(summary(fit3))[1,c(1,3,5)])
  round(res,digit=50)
  res
} #all-cause mortality

coxfit2 <- function(x){
  fit1 = coxph(Surv(ptime_healthspan, healthspan2) ~ x + ageyr, data = data)
  fit2 = coxph(Surv(ptime_healthspan, healthspan2) ~ x + ageyr + cohort + platform + as.factor(smoking) + actcat + Disease + PC1 + PC2 + PC3 + PC4, data = data)
  fit3 = coxph(Surv(ptime_healthspan, healthspan2) ~ x + ageyr + cohort + platform + as.factor(smoking) + actcat + Disease + PC1 + PC2 + PC3 + PC4 + BMIcont, data = data)
  res = cbind(coef(summary(fit1))[1,c(1,3,5)], coef(summary(fit2))[1,c(1,3,5)], coef(summary(fit3))[1,c(1,3,5)])
  round(res,digit=50)
  res
} #healthspan


logfit <- function(x){
  fit1 = glm(healthy_ager_full ~ x + ageyr, family = binomial, data = data) #age-adjusted
  fit2 = glm(healthy_ager_full ~ x + ageyr + cohort + platform + as.factor(smoking) + actcat + Disease + PC1 + PC2 + PC3 + PC4, family = binomial, data = data)
  fit3 = glm(healthy_ager_full ~ x + ageyr + cohort + platform + as.factor(smoking) + actcat + Disease + PC1 + PC2 + PC3 + PC4 + BMIcont, family = binomial, data = data)
  res = cbind(coef(summary(fit1))[2,c(1,2,4)], coef(summary(fit2))[2,c(1,2,4)], coef(summary(fit3))[2,c(1,2,4)])
  round(res,digit=50)
  res
} #healthy aging

run_cox_model <- function(formula, i, j, neg_i = NULL, neg_j = NULL, data) {
  model <- coxph(formula, data = data)
  # coef_i <- coef(summary(model))[i, "coef"]
  # coef_j <- coef(summary(model))[j, "coef"]
  
  if (!is.null(neg_i)) i <- neg_i
  if (!is.null(neg_j)) j <- neg_j
  
  exp_result <- cbind(c(i, j), coef(summary(model))[c(i, j), c(1:3, 4)]) #?
  int_model <- interactionR(model, exposure_names = c(i, j), ci.type = "delta", 
                            ci.level = 0.95, em = FALSE, recode = FALSE)
  int_result <- int_model$dframe[int_model$dframe$Measures %in% 
                                   c("Multiplicative scale", "RERI", "AP", "SI"),]
  int_result <- cbind(rep(i, 4), rep(j, 4), int_result)
  colnames(int_result) <- c("Diet", "PRS", "Measures", "Beta", "CI_lower", "CI_upper", "P_int")
  return(list(exp = exp_result, int = int_result))
}

# Define a helper function to handle logistic models and interaction results
run_log_model <- function(formula, i, j, neg_i = NULL, neg_j = NULL, data) {
  model <- glm(formula, family = binomial(link = "logit"), data = data)
  # coef_i <- coef(summary(model))[i, "coef"]
  # coef_j <- coef(summary(model))[j, "coef"]
  
  if (!is.null(neg_i)) i <- neg_i
  if (!is.null(neg_j)) j <- neg_j
  
  exp_result <- cbind(c(i, j), coef(summary(model))[c(i, j), c(1:2, 4)]) 
  int_model <- interactionR(model, exposure_names = c(i, j), ci.type = "delta", 
                            ci.level = 0.95, em = FALSE, recode = FALSE)
  int_result <- int_model$dframe[int_model$dframe$Measures %in% 
                                   c("Multiplicative scale", "RERI", "AP", "SI"),]
  int_result <- cbind(rep(i, 4), rep(j, 4), int_result)
  colnames(int_result) <- c("Diet", "PRS", "Measures", "Beta", "CI_lower", "CI_upper", "P_int")
  return(list(exp = exp_result, int = int_result))
}

#--------------------------------------------------------------------------------------------
#
#            step 1 - Individual metabolites and inflammatory biomarkers 
#
#--------------------------------------------------------------------------------------------
load("~/Data_For_Use.RData")

#load and split metabolic signature for each dietary score
sig_list <- read_excel("~/Metabolic signature of DQSs_Feb 13.xlsx", sheet = "Cross-platform_SOL (n=122)") %>% as.data.frame()

amed0 <- na.omit(sig_list[,1:2]); amed <- data.frame(amed0[,-1]); rownames(amed) <- amed0[,1]
ahei0 <- na.omit(sig_list[,4:5]); ahei <- data.frame(ahei0[,-1]); rownames(ahei) <- ahei0[,1]
dash0 <- na.omit(sig_list[,7:8]); dash <- data.frame(dash0[,-1]); rownames(dash) <- dash0[,1]
hpdi0 <- na.omit(sig_list[,13:14]); hpdi <- data.frame(hpdi0[,-1]); rownames(hpdi) <- hpdi0[,1]
edip0 <- na.omit(sig_list[,19:20]); edip <- data.frame(edip0[,-1]); rownames(edip) <- edip0[,1]
edih0 <- na.omit(sig_list[,22:23]); edih <- data.frame(edih0[,-1]); rownames(edih) <- edih0[,1]

amed$amed0....1. <- as.numeric(amed$amed0....1.)
ahei$ahei0....1. <- as.numeric(ahei$ahei0....1.)
dash$dash0....1. <- as.numeric(dash$dash0....1.)
hpdi$hpdi0....1. <- as.numeric(hpdi$hpdi0....1.)
edip$edip0....1. <- as.numeric(edip$edip0....1.)
edih$edih0....1. <- as.numeric(edih$edih0....1.)

names(amed0) <- c("HMDB","AMED")
names(ahei0) <- c("HMDB","AHEI")
names(dash0) <- c("HMDB","DASH")
names(hpdi0) <- c("HMDB","hPDI")
names(edip0) <- c("HMDB","rEDIP")
names(edih0) <- c("HMDB","rEDIH")

#association between individual metabolites and inflamamtory biomarkers
data <- mortality_for_use_new

cov <- c("ageyr","studycaco","fast","racewhite","BMIcont")
bio <- c("adj_hsCRP","adj_IL6","adj_TNFaR2")
metvar <-  c("edip2",edip0[-1,]$HMDB)

data <- data[,c(cov,bio,metvar)]
data[bio] <- apply(data[bio],2,inormal)
data[metvar] <- apply(data[metvar],2,inormal)

data[which(is.na(data$ageyr)),"ageyr"] <- median(data$ageyr,na.rm=T)
data$fast[is.na(data$fast)] <- 0

res = data.frame(Trait=NA,HMDB=NA,Est=NA,SE=NA,P=NA)

x = 0

for (i in metvar){
  for (j in bio){
    data_use <- data[,c(i,j,cov)]
    data_use <- data_use[complete.cases(data_use),]
    data_use$exposure <- data_use[,j]
    data_use$outcome <- data_use[,i]
    fit <- coef(summary(glm(outcome~exposure+ageyr+studycaco+fast+racewhite,data=data_use)))
    x = x+1
    res[x,"Trait"] = j
    res[x,"HMDB"] = i
    res[x,3:5] = fit[2,c(1:2,4:4)]
  }
}

anno <- fread("~/Annotation_final.csv")
anno[218:227,3] <- "Other lipids"

res_inf <- right_join(anno,res,by="HMDB")
res_inf$FDR <- p.adjust(res_inf$P,method="fdr")

res_inf <- res_inf[which(res_inf$Trait %in% c("adj_hsCRP","adj_IL6","adj_TNFaR2")),]
write.xlsx(list("EDIP_Inflmmatory"=res_inf),rowNames = T,file = "Figure6B_suppl.xlsx")

#get edip weight
names(edip0) <- c("HMDB","Coefficient")
res_coef <- edip0[-1,] %>% left_join(anno,by="HMDB")

res_inf <- left_join(res_inf,res_coef[,c(1:2)],by="HMDB")

res_inf[which(res_inf$FDR<=0.05),"sig"] <- 0.01
res_inf[which(res_inf$FDR>0.05&res$P_Meta<=0.05),"sig"] <- 0.05
res_inf[which(res_inf$P>0.05),"sig"] <- 0.1

#transform long data to wide data
coef <- res_inf[,c(2:2,5:6)] %>%
  tidyr::pivot_wider(
    names_from = Trait,
    values_from = Est,
    values_fn = first   # or median, first, sum, etc.
  ) %>% as.data.frame()

coef[67,1] <- "rEDIP"

rownames(coef) <- coef$Name
coef <- coef[,-1]

pval <- res_inf[,c(2:2,5:5,9:9)] %>%
  tidyr::pivot_wider(
    names_from = Trait,
    values_from = FDR,
    values_fn = first# or median, first, sum, etc.
  ) %>% as.data.frame()

pval[67,1] <- "rEDIP"

rownames(pval) <- pval$Name
pval <- pval[,-1]

pval[is.na(pval)] <- 0.1

#order metabolites based on weight
res_coef <- res_coef[,1:3]
res_coef[67,] <- c("rEDIP","0","rEDIP")

res_coef$Coefficient <- as.numeric(res_coef$Coefficient)

res_coef <- arrange(res_coef,desc(Coefficient))
res_coef <- rbind(res_coef[42,],res_coef[-42,])

coef <- coef[match(unique(res_coef$Name),rownames(coef)),]
pval <- pval[match(unique(res_coef$Name),rownames(pval)),]

names(coef) <- names(pval) <- c("CRP","IL6","TNFR2")

names(coef) <- c("CRP","IL6","TNFR2")

coef2 <- t(coef) %>% as.data.frame()
pval2 <- t(pval) %>% as.data.frame()

#--------------------------------------------------------------------------------------------
#
#            step 2 - Association of inflammatory PRS with aging outcomes
#
#--------------------------------------------------------------------------------------------
#mortality
var <- c("adj_hsCRP","CRP_PRS","adj_IL6","IL6_PRS","adj_TNFaR2","TNFR2_PRS")

data <- mortality_for_use_new[which(mortality_for_use_new$PC1>-5),]
data[var] <- apply(data[var],2,inormal)

res1 <- apply(data[var],2,coxfit) %>% t() %>% as.data.frame() 
names(res1) <- c("Est1","SE1","P1","Est2","SE2","P2","Est3","SE3","P3")
res1$Outcome = "Shortened lifespan"

#healthspan
data <- heaspan_for_use_new[which(heaspan_for_use_new$PC1>-5),]
data[var] <- apply(data[var],2,inormal)

res2 <- apply(data[var],2,coxfit2) %>% t() %>% as.data.frame() 
names(res2) <- c("Est1","SE1","P1","Est2","SE2","P2","Est3","SE3","P3") 
res2$Outcome = "Shortened healthspan"

#healthy aging
data <- aging_for_use_new[which(aging_for_use_new$PC1>-5),]
data[var] <- apply(data[var],2,inormal)

res3 <- apply(data[var],2,logfit) %>% t() %>% as.data.frame() 
names(res3) <- c("Est1","SE1","P1","Est2","SE2","P2","Est3","SE3","P3")
res3$Outcome = "Healthy aging"

#combine and save all results
res_all <- rbind(res1,res2,res3)
res_all$PRS <- rownames(res_all)
res_all <- res_all[,c("PRS","Outcome","Est1","SE1","P1","Est2","SE2","P2","Est3","SE3","P3")]

res1 <- res_all[,1:5]; res1$Model = "Age-adjusted"
res2 <- res_all[,c(1:2,6:8)]; res2$Model = "MV"
res3 <- res_all[,c(1:2,9:11)]; res3$Model = "MV+BMI"
names(res1) <- names(res2) <- names(res3) <- c("Exposure","Outcome","Est","SE","P","Model")
res <- rbind(res1,res2,res3)

res$Exposure <- rep(c("CRP_Blood","CRP_PRS","IL6_Blood","IL6_PRS","TNFR1_Blood","TNFR1_PRS","TNFR2_Blood","TNFR2_PRS","Leptin_Blood","Leptin_PRS","adj_tAdipo_Blood","adj_hAdipo_Blood","Adiponectin_PRS"),times=9)

res$Exposure <- factor(res$Exposure, levels=unique(res$Exposure))
res$Outcome <- factor(res$Outcome, levels=c("Shortened lifespan","Shortened healthspan","Healthy aging"))
res$Model <- factor(res$Model, levels=c("Age-adjusted","MV","MV+BMI"))

write.csv(res,file="Assoc_CRP_Aging.csv")

#--------------------------------------------------------------------------------------------
#
#            step 3 - Interaction 
#
#--------------------------------------------------------------------------------------------
# Define covariates common to all models
covariates <- "+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont+PC1+PC2+PC3+PC4"

#mortality dataset
data <- mortality_for_use_new[which(mortality_for_use_new$CRP_PRS>-5),]

var <- c("edip_av","edip2","adj_hsCRP","CRP_PRS","adj_IL6","IL6_PRS","adj_TNFaR1","TNFR1_PRS","adj_TNFaR2","TNFR2_PRS","adj_Leptin","Leptin_PRS","adj_tAdipo","adj_hAdipo","Adiponectin_PRS")

data[var] <- apply(data[var],2,scale)

fit1 <- glm(adj_hsCRP~CRP_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res1 <- as.data.frame(coef(summary(fit1))[c("CRP_PRS","edip2","CRP_PRS:edip2"),c(1:2,4)])

fit2 <- glm(adj_IL6~IL6_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res2 <- as.data.frame(coef(summary(fit2))[c("IL6_PRS","edip2","IL6_PRS:edip2"),c(1:2,4)])

fit3 <- glm(adj_TNFaR1~TNFR1_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res3 <- as.data.frame(coef(summary(fit3))[c("TNFR1_PRS","edip2","TNFR1_PRS:edip2"),c(1:2,4)])

fit4 <- glm(adj_TNFaR2~TNFR2_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res4 <- as.data.frame(coef(summary(fit4))[c("TNFR2_PRS","edip2","TNFR2_PRS:edip2"),c(1:2,4)])

fit5 <- glm(adj_tAdipo~Adiponectin_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res5 <- as.data.frame(coef(summary(fit5))[c("Adiponectin_PRS","edip2","Adiponectin_PRS:edip2"),c(1:2,4)])

fit6 <- glm(adj_Leptin~Leptin_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res6 <- as.data.frame(coef(summary(fit6))[c("Leptin_PRS","edip2","Leptin_PRS:edip2"),c(1:2,4)])

fit7 <- coxph(Surv(ptime_death, dead_all)~CRP_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res7 <- as.data.frame(coef(summary(fit7))[c("CRP_PRS","edip2","CRP_PRS:edip2"),c(1,3,5)])

fit8 <- coxph(Surv(ptime_death, dead_all)~IL6_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res8 <- as.data.frame(coef(summary(fit8))[c("IL6_PRS","edip2","IL6_PRS:edip2"),c(1,3,5)])

fit9 <- coxph(Surv(ptime_death, dead_all)~TNFR1_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res9 <- as.data.frame(coef(summary(fit9))[c("TNFR1_PRS","edip2","TNFR1_PRS:edip2"),c(1,3,5)])

fit10 <- coxph(Surv(ptime_death, dead_all)~TNFR2_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res10 <- as.data.frame(coef(summary(fit10))[c("TNFR2_PRS","edip2","TNFR2_PRS:edip2"),c(1,3,5)])

fit11 <- coxph(Surv(ptime_death, dead_all)~Adiponectin_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res11 <- as.data.frame(coef(summary(fit11))[c("Adiponectin_PRS","edip2","Adiponectin_PRS:edip2"),c(1,3,5)])

fit12 <- coxph(Surv(ptime_death, dead_all)~Leptin_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res12 <- as.data.frame(coef(summary(fit12))[c("Leptin_PRS","edip2","Leptin_PRS:edip2"),c(1,3,5)])

names(res1) <- names(res2) <-names(res3) <-names(res4) <-names(res5) <-names(res6) <-names(res7) <-names(res8) <-names(res9) <-names(res10) <-names(res11) <-names(res12) <- c("Est","SE","P")

dat1 <- rbind(res1,res2,res3,res4,res5,res6,res7,res8,res9,res10,res11,res12)

dat1$Outcome <- c(rep(c("CRP_Blood","IL6_Blood","TNFR1_Blood","TNFR2_Blood","Adiponectin_Blood","Leptin_Blood"),each=3),rep("Shortened_Lifespan",time=18))

dat1$Name <- rep(c("CRP_PRS","rEDIP","CRP_PRS:rEDIP","IL6_PRS","rEDIP","IL6_PRS:rEDIP",
                   "TNFR1_PRS","rEDIP","TNFR1_PRS:rEDIP","TNFR2_PRS","rEDIP","TNFR2_PRS:rEDIP",
                   "Adiponectin_PRS","rEDIP","Adiponectin_PRS:rEDIP","Leptin_PRS","rEDIP","Leptin_PRS:rEDIP"),times=2)

dat1$PRS<- rep(rep(c("CRP","IL6","TNFR1","TNFR2","Adiponectin","Leptin"),each=3),times=2)

#healthspan dataset
data <- heaspan_for_use_new[which(heaspan_for_use_new$CRP_PRS>-5),]

data[var] <- apply(data[var],2,scale)

fit1 <- glm(adj_hsCRP~CRP_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res1 <- as.data.frame(coef(summary(fit1))[c("CRP_PRS","edip2","CRP_PRS:edip2"),c(1:2,4)])

fit2 <- glm(adj_IL6~IL6_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res2 <- as.data.frame(coef(summary(fit2))[c("IL6_PRS","edip2","IL6_PRS:edip2"),c(1:2,4)])

fit3 <- glm(adj_TNFaR1~TNFR1_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res3 <- as.data.frame(coef(summary(fit3))[c("TNFR1_PRS","edip2","TNFR1_PRS:edip2"),c(1:2,4)])

fit4 <- glm(adj_TNFaR2~TNFR2_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res4 <- as.data.frame(coef(summary(fit4))[c("TNFR2_PRS","edip2","TNFR2_PRS:edip2"),c(1:2,4)])

fit5 <- glm(adj_tAdipo~Adiponectin_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res5 <- as.data.frame(coef(summary(fit5))[c("Adiponectin_PRS","edip2","Adiponectin_PRS:edip2"),c(1:2,4)])

fit6 <- glm(adj_Leptin~Leptin_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res6 <- as.data.frame(coef(summary(fit6))[c("Leptin_PRS","edip2","Leptin_PRS:edip2"),c(1:2,4)])

fit7 <- coxph(Surv(ptime_healthspan, healthspan)~CRP_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res7 <- as.data.frame(coef(summary(fit7))[c("CRP_PRS","edip2","CRP_PRS:edip2"),c(1,3,5)])

fit8 <- coxph(Surv(ptime_healthspan, healthspan)~IL6_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res8 <- as.data.frame(coef(summary(fit8))[c("IL6_PRS","edip2","IL6_PRS:edip2"),c(1,3,5)])

fit9 <- coxph(Surv(ptime_healthspan, healthspan)~TNFR1_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res9 <- as.data.frame(coef(summary(fit9))[c("TNFR1_PRS","edip2","TNFR1_PRS:edip2"),c(1,3,5)])

fit10 <- coxph(Surv(ptime_healthspan, healthspan)~TNFR2_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res10 <- as.data.frame(coef(summary(fit10))[c("TNFR2_PRS","edip2","TNFR2_PRS:edip2"),c(1,3,5)])

fit11 <- coxph(Surv(ptime_healthspan, healthspan)~Adiponectin_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res11 <- as.data.frame(coef(summary(fit11))[c("Adiponectin_PRS","edip2","Adiponectin_PRS:edip2"),c(1,3,5)])

fit12 <- coxph(Surv(ptime_healthspan, healthspan)~Leptin_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data)
res12 <- as.data.frame(coef(summary(fit12))[c("Leptin_PRS","edip2","Leptin_PRS:edip2"),c(1,3,5)])

names(res1) <- names(res2) <-names(res3) <-names(res4) <-names(res5) <-names(res6) <-names(res7) <-names(res8) <-names(res9) <-names(res10) <-names(res11) <-names(res12) <- c("Est","SE","P")

dat2 <- rbind(res7,res8,res9,res10,res11,res12)

dat2$Outcome <- rep("Shortened_healthspan",time=18)

dat2$Name <- rep(c("CRP_PRS","rEDIP","CRP_PRS:rEDIP","IL6_PRS","rEDIP","IL6_PRS:rEDIP",
                   "TNFR1_PRS","rEDIP","TNFR1_PRS:rEDIP","TNFR2_PRS","rEDIP","TNFR2_PRS:rEDIP",
                   "Adiponectin_PRS","rEDIP","Adiponectin_PRS:rEDIP","Leptin_PRS","rEDIP","Leptin_PRS:rEDIP"),times=1)

dat2$PRS<- rep(c("CRP","IL6","TNFR1","TNFR2","Adiponectin","Leptin"),each=3)

#healthy aging dataset
data <- aging_for_use_new[which(aging_for_use_new$CRP_PRS>-5),]

data[var] <- apply(data[var],2,scale)

fit1 <-glm(healthy_ager_full~CRP_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+BMIcont,family = binomial(link = "logit"), data=data)
res1 <- as.data.frame(coef(summary(fit1))[c("CRP_PRS","edip2","CRP_PRS:edip2"),c(1,2,4)])

fit2 <- glm(healthy_ager_full~IL6_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+BMIcont,family = binomial(link = "logit"), data=data)
res2 <- as.data.frame(coef(summary(fit2))[c("IL6_PRS","edip2","IL6_PRS:edip2"),c(1,2,4)])

fit3 <-glm(healthy_ager_full~TNFR1_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+BMIcont,family = binomial(link = "logit"), data=data)
res3 <- as.data.frame(coef(summary(fit3))[c("TNFR1_PRS","edip2","TNFR1_PRS:edip2"),c(1,2,4)])

fit4 <- glm(healthy_ager_full~TNFR2_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+BMIcont,family = binomial(link = "logit"), data=data)
res4 <- as.data.frame(coef(summary(fit4))[c("TNFR2_PRS","edip2","TNFR2_PRS:edip2"),c(1,2,4)])

fit5 <-glm(healthy_ager_full~Adiponectin_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+BMIcont,family = binomial(link = "logit"), data=data)
res5 <- as.data.frame(coef(summary(fit5))[c("Adiponectin_PRS","edip2","Adiponectin_PRS:edip2"),c(1,2,4)])

fit6 <- glm(healthy_ager_full~Leptin_PRS*edip2+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+BMIcont,family = binomial(link = "logit"), data=data)
res6 <- as.data.frame(coef(summary(fit6))[c("Leptin_PRS","edip2","Leptin_PRS:edip2"),c(1,2,4)])

names(res1) <- names(res2) <- names(res3) <- names(res4) <- names(res5) <- names(res6) <- c("Est","SE","P")
dat3 <- rbind(res1,res2,res3,res4,res5,res6)

dat3$Outcome <- rep("Healthy_aging",time=18)

dat3$Name <- rep(c("CRP_PRS","rEDIP","CRP_PRS:rEDIP","IL6_PRS","rEDIP","IL6_PRS:rEDIP",
                   "TNFR1_PRS","rEDIP","TNFR1_PRS:rEDIP","TNFR2_PRS","rEDIP","TNFR2_PRS:rEDIP",
                   "Adiponectin_PRS","rEDIP","Adiponectin_PRS:rEDIP","Leptin_PRS","rEDIP","Leptin_PRS:rEDIP"),times=1)

dat3$PRS<- rep(c("CRP","IL6","TNFR1","TNFR2","Adiponectin","Leptin"),each=3)

res<- rbind(dat1,dat2,dat3)

res <- res[,c("Name","Outcome","PRS","Est","SE","P")]

res$Name <- factor(res$Name,levels=c("CRP_PRS","rEDIP","IL6_PRS","TNFR1_PRS","TNFR2_PRS","Adiponectin_PRS","Leptin_PRS",
                                     "CRP_PRS:rEDIP","IL6_PRS:rEDIP","TNFR1_PRS:rEDIP","TNFR2_PRS:rEDIP","Adiponectin_PRS:rEDIP","Leptin_PRS:rEDIP"))

res$Outcome <- factor(res$Outcome,levels=c("CRP_Blood","IL6_Blood","TNFR1_Blood","TNFR2_Blood","Adiponectin_Blood","Leptin_Blood","Shortened_Lifespan","Shortened_healthspan","Healthy_aging"))

res$sig <- ifelse(res$P<=0.05,"*","")

write.csv(res,file="EDIP_PRS_Aging.csv")

#--------------------------------------------------------------------------------------------
#
#            step4 - run mediation for rEDIP-lifespan
#
#--------------------------------------------------------------------------------------------
data <-mortality_for_use_new

#define exposure for use
exp <- "edip2"

adj_covar <- c("ageyr","cohort","study","fast","aspirinuse","multivtuse","antihluse","smoking","actcont","phxchol","phxhbp","totenergy_av","BMIcont")

#define mediator
metab_names <- c("adj_hsCRP","adj_IL6","adj_TNFaR2")

#inverse-normal transformation
data[,c(exp,metab_names)] <- apply(data[,c(exp,metab_names)],2,inormal)

#define the controlled values of mediators
metab_dataset <- data %>% dplyr::select(metab_names) %>% as.data.frame()

controlled_med<- metab_dataset%>%
  dplyr::select(metab_names)%>%reshape2::melt()%>%
  group_by(variable)%>%
  summarize(median=median(value,na.rm = T))

controlled_med<-as.vector(controlled_med$median)

#run model
nb <- 200

singlemed_test_result<-list()  

for(i in 1:length(metab_names)){
  
  dati =data[,c(exp,metab_names[i],"ptime_death","dead_all",adj_covar)] #note: mediator,exposure,outcome,event can not be NA
  dati = dati[complete.cases(dati),]
  
  adj_covar_use = c("ageyr","actcont","totenergy_av","BMIcont")
  
  #add cohort
  if(length(unique(dati$cohort))>1) {
    adj_covar_use = c(adj_covar_use,"cohort")
  } 
  
  #add study
  if(length(unique(dati$study))>1) {
    adj_covar_use = c(adj_covar_use,"study")
  } 
  
  #add fast
  if(length(unique(dati$fast))>1) {
    adj_covar_use = c(adj_covar_use,"fast")
  } 
  
  #add aspirinuse
  if(length(unique(dati$aspirinuse))>1) {
    adj_covar_use = c(adj_covar_use,"aspirinuse")
  } 
  
  #add multivtuse
  if(length(unique(dati$multivtuse))>1) {
    adj_covar_use = c(adj_covar_use,"multivtuse")
  }  
  
  #add antihluse
  if(length(unique(dati$antihluse))>1) {
    adj_covar_use = c(adj_covar_use,"antihluse")
  }
  
  #add smoking
  if(length(unique(dati$smoking))>1) {
    adj_covar_use = c(adj_covar_use,"smoking")
  }
  
  #add phxchol
  if(length(unique(dati$phxchol))>1) {
    adj_covar_use = c(adj_covar_use,"phxchol")
  }
  
  #add phxhbp
  if(length(unique(dati$phxhbp))>1) {
    adj_covar_use = c(adj_covar_use,"phxhbp")
  }
  
  med_list <- as.vector(metab_names[i]) 
  med_controll_value_list <- as.list(controlled_med[1])      #this is a list with single value
  mreg_list <- as.list(rep("linear",length(metab_names[i]))) #this for models in mediator analysis 
  
  model_cmest<- cmest(data = dati, 
                      model = "rb", 
                      outcome = "ptime_death",          
                      event = "dead_all",                   
                      exposure = exp,                   
                      mediator = med_list,          
                      basec = c(adj_covar_use), 
                      EMint = FALSE,
                      mreg =mreg_list, 
                      yreg = "coxph",
                      # define the exposure change values. Results could be different if astar=1, a=2, or astar=-1,a=0
                      astar = 0, a = 1, 
                      mval = med_controll_value_list , # controlled values for mediators when calculating the controlled effects
                      estimation = "imputation",
                      inference = "bootstrap",
                      nboot=nb) 
  
  #print(paste0(a,"-",i)) #to monitoring the process of cmest model
  
  save_singlemed_result<-as.data.frame(as.matrix(summary(model_cmest)$summarydf))
  save_singlemed_result<-save_singlemed_result%>%rownames_to_column()
  
  save_singlemed_result$mediators<-paste0(metab_names[i],collapse = "+")
  singlemed_test_result[[i]]<-save_singlemed_result
}

singlemed_test_result_save <- do.call(rbind.data.frame,singlemed_test_result)

singlemed_test_result_save <- singlemed_test_result_save %>% group_by(rowname) %>% mutate(fdr=p.adjust(`P.val`,"BH"))

singlemed_test_result_save$exposure<-exp
singlemed_test_result_save$type<-"Single_mediator"

med1 <- singlemed_test_result_save


data <- heaspan_for_use_new

#define exposure for use
exp <- "edip2"

adj_covar <- c("ageyr","cohort","study","fast","aspirinuse","multivtuse","antihluse","smoking","actcont","phxchol","phxhbp","totenergy_av","BMIcont")

#define mediator
metab_names <- c("adj_hsCRP","adj_IL6","adj_TNFaR2")

#inverse-normal transformation
data[,c(exp,metab_names)] <- apply(data[,c(exp,metab_names)],2,inormal)

#define the controlled values of mediators
metab_dataset <- data %>% dplyr::select(metab_names)

controlled_med<- metab_dataset%>%
  dplyr::select(metab_names)%>%reshape2::melt()%>%
  group_by(variable)%>%
  summarize(median=median(value,na.rm = T))

controlled_med<-as.vector(controlled_med$median)

#run model
nb <- 200

singlemed_test_result<-list()  

for(i in 1:length(metab_names)){
  
  dati =data[,c(exp,metab_names[i],"ptime_healthspan","healthspan",adj_covar)] #note: mediator,exposure,outcome,event can not be NA
  dati = dati[complete.cases(dati),]
  
  adj_covar_use = c("ageyr","actcont","totenergy_av","BMIcont")
  
  #add cohort
  if(length(unique(dati$cohort))>1) {
    adj_covar_use = c(adj_covar_use,"cohort")
  } 
  
  #add study
  if(length(unique(dati$study))>1) {
    adj_covar_use = c(adj_covar_use,"study")
  } 
  
  #add fast
  if(length(unique(dati$fast))>1) {
    adj_covar_use = c(adj_covar_use,"fast")
  } 
  
  #add aspirinuse
  if(length(unique(dati$aspirinuse))>1) {
    adj_covar_use = c(adj_covar_use,"aspirinuse")
  } 
  
  #add multivtuse
  if(length(unique(dati$multivtuse))>1) {
    adj_covar_use = c(adj_covar_use,"multivtuse")
  }  
  
  #add antihluse
  if(length(unique(dati$antihluse))>1) {
    adj_covar_use = c(adj_covar_use,"antihluse")
  }
  
  #add smoking
  if(length(unique(dati$smoking))>1) {
    adj_covar_use = c(adj_covar_use,"smoking")
  }
  
  #add phxchol
  if(length(unique(dati$phxchol))>1) {
    adj_covar_use = c(adj_covar_use,"phxchol")
  }
  
  #add phxhbp
  if(length(unique(dati$phxhbp))>1) {
    adj_covar_use = c(adj_covar_use,"phxhbp")
  }
  
  med_list <- as.vector(metab_names[i]) 
  med_controll_value_list <- as.list(controlled_med[1])      #this is a list with single value
  mreg_list <- as.list(rep("linear",length(metab_names[i]))) #this for models in mediator analysis 
  
  model_cmest<- cmest(data = dati, 
                      model = "rb", 
                      outcome = "ptime_healthspan",          
                      event = "healthspan",                   
                      exposure = exp,                   
                      mediator = med_list,          
                      basec = c(adj_covar_use), 
                      EMint = FALSE,
                      mreg =mreg_list, 
                      yreg = "coxph",
                      # define the exposure change values. Results could be different if astar=1, a=2, or astar=-1,a=0
                      astar = 0, a = 1, 
                      mval = med_controll_value_list , # controlled values for mediators when calculating the controlled effects
                      estimation = "imputation",
                      inference = "bootstrap",
                      nboot=nb) 
  
  #print(paste0(a,"-",i)) #to monitoring the process of cmest model
  
  save_singlemed_result<-as.data.frame(as.matrix(summary(model_cmest)$summarydf))
  save_singlemed_result<-save_singlemed_result%>%rownames_to_column()
  
  save_singlemed_result$mediators<-paste0(metab_names[i],collapse = "+")
  singlemed_test_result[[i]]<-save_singlemed_result
}

singlemed_test_result_save <- do.call(rbind.data.frame,singlemed_test_result)

singlemed_test_result_save <- singlemed_test_result_save %>% group_by(rowname) %>% mutate(fdr=p.adjust(`P.val`,"BH"))

singlemed_test_result_save$exposure<-exp
singlemed_test_result_save$type<-"Single_mediator"

med2 <- singlemed_test_result_save


data <- aging_for_use_new

#define exposure for use
exp <- "edip2"

adj_covar <- c("ageyr","cohort","study","fast","aspirinuse","multivtuse","antihluse","smoking","actcont","phxchol","phxhbp","totenergy_av","BMIcont")

#define mediator
metab_names <- c("adj_hsCRP","adj_IL6","adj_TNFaR2")

#inverse-normal transformation
data[,c(exp,metab_names)] <- apply(data[,c(exp,metab_names)],2,inormal)

#define the controlled values of mediators
metab_dataset <- data %>% dplyr::select(metab_names)

controlled_med<- metab_dataset%>%
  dplyr::select(metab_names)%>%reshape2::melt()%>%
  group_by(variable)%>%
  summarize(median=median(value,na.rm = T))

controlled_med<-as.vector(controlled_med$median)

#run model
nb <- 200

singlemed_test_result<-list()  

for(i in 1:length(metab_names)){
  
  dati =data[,c(exp,metab_names[i],"healthy_ager_full",adj_covar)] #note: mediator,exposure,outcome,event can not be NA
  dati = dati[complete.cases(dati),]
  
  adj_covar_use = c("ageyr","actcont","totenergy_av","BMIcont")
  
  #add cohort
  if(length(unique(dati$cohort))>1) {
    adj_covar_use = c(adj_covar_use,"cohort")
  } 
  
  #add study
  if(length(unique(dati$study))>1) {
    adj_covar_use = c(adj_covar_use,"study")
  } 
  
  #add fast
  if(length(unique(dati$fast))>1) {
    adj_covar_use = c(adj_covar_use,"fast")
  } 
  
  #add aspirinuse
  if(length(unique(dati$aspirinuse))>1) {
    adj_covar_use = c(adj_covar_use,"aspirinuse")
  } 
  
  #add multivtuse
  if(length(unique(dati$multivtuse))>1) {
    adj_covar_use = c(adj_covar_use,"multivtuse")
  }  
  
  #add antihluse
  if(length(unique(dati$antihluse))>1) {
    adj_covar_use = c(adj_covar_use,"antihluse")
  }
  
  #add smoking
  if(length(unique(dati$smoking))>1) {
    adj_covar_use = c(adj_covar_use,"smoking")
  }
  
  #add phxchol
  if(length(unique(dati$phxchol))>1) {
    adj_covar_use = c(adj_covar_use,"phxchol")
  }
  
  #add phxhbp
  if(length(unique(dati$phxhbp))>1) {
    adj_covar_use = c(adj_covar_use,"phxhbp")
  }
  
  med_list <- as.vector(metab_names[i]) 
  med_controll_value_list <- as.list(controlled_med[1])      #this is a list with single value
  mreg_list <- as.list(rep("linear",length(metab_names[i]))) #this for models in mediator analysis 
  
  model_cmest<- cmest(data = dati, 
                      model = "rb", 
                      outcome="healthy_ager_full",                 
                      exposure = exp,                   
                      mediator = med_list,          
                      basec = c(adj_covar_use), 
                      EMint = FALSE,
                      mreg =mreg_list, 
                      yreg="logistic",
                      # define the exposure change values. Results could be different if astar=1, a=2, or astar=-1,a=0
                      astar = 0, a = 1, 
                      mval = med_controll_value_list , # controlled values for mediators when calculating the controlled effects
                      estimation = "imputation",
                      inference = "bootstrap",
                      nboot=nb) 
  
  #print(paste0(a,"-",i)) #to monitoring the process of cmest model
  
  save_singlemed_result<-as.data.frame(as.matrix(summary(model_cmest)$summarydf))
  save_singlemed_result<-save_singlemed_result%>%rownames_to_column()
  
  save_singlemed_result$mediators<-paste0(metab_names[i],collapse = "+")
  singlemed_test_result[[i]]<-save_singlemed_result
}

singlemed_test_result_save <- do.call(rbind.data.frame,singlemed_test_result)

singlemed_test_result_save <- singlemed_test_result_save %>% group_by(rowname) %>% mutate(fdr=p.adjust(`P.val`,"BH"))

singlemed_test_result_save$exposure<-exp
singlemed_test_result_save$type<-"Single_mediator"

med3 <- singlemed_test_result_save

med1$Outcome <- "Shortened lifespan"
med2$Outcome <- "Shortened healthspan"
med3$Outcome <- "Healthy aging"

med <- rbind(med1,med2,med3)

med$Mediator <- rep(rep(c("CRP","IL6","TNFR2"),each=7),times=3)
med$Exposure <- "rEDIP"
med_use <- med[which(med$rowname=="pm"),]
med_use$PM <- round(100*med_use$Estimate,2)

med_use <- med_use[which(med_use$PM>0),]

med_use2 <- med_use[,c("Exposure","Mediator","Outcome","PM","P.val")]

res_med <- med_use2[which(med_use2$PM>0&med_use2$P.val<=0.05),]

res_med$Outcome <- factor(res_med$Outcome,levels=c("Shortened lifespan","Shortened healthspan"))
res_med$Mediator <- factor(res_med$Mediator,levels=c("CRP","IL6","TNFR2"))

#--------------------------------------------------------------------------------------------
#
#            step 5 - make Figure 6
#
#--------------------------------------------------------------------------------------------
g1 <- ggplot(mortality_for_use_new, aes(y = log10(adj_hsCRP), x = ageyr)) +
  geom_point(color = "#5B75E3", size = 1.0) +
  geom_smooth(method = "lm", se = TRUE, color="#9EA3ED", fill="#9EA3ED",linetype = "solid",alpha=0.5) + 
  scale_y_continuous(limits=c(-2,2.5), breaks=seq(-2,2.5,0.5))+
  #stat_cor(method = "pearson", label.x = 30, label.y = 55, size=4, color = "black",family = "Calibri",scientific = TRUE,p.accuracy = 1e-300)+
  labs(title = "",y = "Plasma Log(CRP) (mg/L)", x = "Age (year)") +
  #scale_x_continuous(limits=c(0,20), breaks=seq(0,20,2))+
  theme_bw()+
  theme(strip.text.x=element_text(color = "black",family = "Calibri",size=12),
        strip.background = element_blank(),
        legend.position='right',
        panel.grid=element_blank(),
        axis.text.y = element_text(color = "black",family = "Calibri",size=11),
        axis.text.x = element_text(color = "black",family = "Calibri",size=11),
        legend.title = element_text(family = "Calibri",size=11),
        legend.text = element_text(family = "Calibri",size=11)) 

g2 <- ggplot(mortality_for_use_new, aes(y = log10(adj_IL6), x = ageyr)) +
  geom_point(color = "#5B75E3", size = 1.0) + 
  geom_smooth(method = "lm", se = TRUE, color="#9EA3ED", fill="#9EA3ED",linetype = "solid",alpha=0.5) + 
  scale_y_continuous(limits=c(-1,1.75), breaks=seq(-1,1.75,0.45))+
  #stat_cor(method = "pearson", label.x = 30, label.y = 23, size=4, color = "black",family = "Calibri",scientific = TRUE,p.accuracy = 1e-300)+
  labs(title = "",y = "Plasma Log(IL6) (pg/mL)", x = "Age (year)") +
  theme_bw()+
  theme(strip.text.x=element_text(color = "black",family = "Calibri",size=12),
        strip.background = element_blank(),
        legend.position='right',
        panel.grid=element_blank(),
        axis.text.y = element_text(color = "black",family = "Calibri",size=11),
        axis.text.x = element_text(color = "black",family = "Calibri",size=11),
        legend.title = element_text(family = "Calibri",size=11),
        legend.text = element_text(family = "Calibri",size=11)) 

g4 <- ggplot(mortality_for_use_new, aes(y = log10(adj_TNFaR2), x = ageyr)) +
  geom_point(color = "#5B75E3", size = 1.0) + 
  geom_smooth(method = "lm", se = TRUE, color="#9EA3ED", fill="#9EA3ED",linetype = "solid",alpha=0.5) + 
  scale_y_continuous(limits=c(3,4.0), breaks=seq(3,4.0,0.2))+
  labs(title = "",y = "Plasma Log(TNFR2) (pg/mL)", x = "Age (year)") +
  theme_bw()+
  theme(strip.text.x=element_text(color = "black",family = "Calibri",size=12),
        strip.background = element_blank(),
        legend.position='right',
        panel.grid=element_blank(),
        axis.text.y = element_text(color = "black",family = "Calibri",size=11),
        axis.text.x = element_text(color = "black",family = "Calibri",size=11),
        legend.title = element_text(family = "Calibri",size=11),
        legend.text = element_text(family = "Calibri",size=11)) 

f1 <- plot_grid(g1,g2,g4,nrow = 1)

ggsave("Figure6A.png", f1, width = 12, height = 3, dpi = 600)

#get results between individual metabolites and major aging outcomes
res_out <- fread("/udd/nhhyu/DP_Aging/results/EDIP_Metabolite_Aging.csv") %>% as.data.frame()
res_out <- res_out[which(res_out$HMDB %in% res_coef$HMDB),]
res_out$Est_Meta <- round(exp(res_out$Est_Meta),2)
res_out$Dir <- ifelse(res_out$Est_Meta>1&res_out$FDR<=0.05,"1","0")
res_out$Outcome <- gsub("All-cause mortality","Lifespan",res_out$Outcome)

res_out1 <- res_out[which(res_out$Outcome=="Lifespan"),]
res_out2 <- res_out[which(res_out$Outcome=="Healthspan"),]
res_out3 <- res_out[which(res_out$Outcome=="Healthy aging"),]

res_out1$FDR <- p.adjust(res_out1$P_Meta,method="fdr")
res_out2$FDR <- p.adjust(res_out2$P_Meta,method="fdr")
res_out3$FDR <- p.adjust(res_out3$P_Meta,method="fdr")

res_out1[which(res_out1$Est_Meta>1&res_out1$FDR<=0.05),"Dir"] <- "Positive"
res_out1[which(res_out1$Est_Meta<1&res_out1$FDR<=0.05),"Dir"] <- "Negative"
res_out1[which(res_out1$FDR>0.05),"Dir"] <- "Null"

res_out2[which(res_out2$Est_Meta>1&res_out2$FDR<=0.05),"Dir"] <- "Positive"
res_out2[which(res_out2$Est_Meta<1&res_out2$FDR<=0.05),"Dir"] <- "Negative"
res_out2[which(res_out2$FDR>0.05),"Dir"] <- "Null"

res_out3[which(res_out3$Est_Meta>1&res_out3$P_Meta<=0.05),"Dir"] <- "Positive"
res_out3[which(res_out3$Est_Meta<1&res_out3$P_Meta<=0.05),"Dir"] <- "Negative"
res_out3[which(res_out3$P_Meta>0.05),"Dir"] <- "Null"

res_out <- rbind(res_out1,res_out2,res_out3)

res_out$Dir <- factor(res_out$Dir,levels=c("Positive","Negative","Null"))

anno2 <- res_out[,c("Outcome","HMDB_ID","Metabolite","Dir")]
anno2[c(199:201),"Outcome"] <- unique(res_out$Outcome)
anno2[c(199:201),"HMDB_ID"] <- "rEDIP"
anno2[c(199:201),"Metabolite"] <- "rEDIP"
anno2[c(199:201),"Dir"] <- "Negative"

anno2$Metabolite <- factor(anno2$Metabolite,levels=colnames(coef2))
anno2$Dir <- factor(anno2$Dir,levels=c("Positive","Negative","Null"))

anno2_1 <- anno2[which(anno2$Outcome=="Healthspan"),]
anno2_1 <- anno2_1[match(colnames(coef2),anno2_1$Metabolite),]
anno2_1[1,] <- c("Healthspan","rEDIP","Negative","rEDIP")

anno2_2 <- anno2[which(anno2$Outcome=="Lifespan"),]
anno2_2 <- anno2_2[match(colnames(coef2),anno2_2$Metabolite),]
anno2_2[1,] <- c("Lifespan","rEDIP","Negative","rEDIP")

anno2_3 <- anno2[which(anno2$Outcome=="Healthy aging"),]
anno2_3 <- anno2_3[match(colnames(coef2),anno2_3$Metabolite),]
anno2_3[1,] <- c("Healthy aging","rEDIP","Negative","rEDIP")

row_ha <-columnAnnotation("Healthspan"=anno2_1$Dir,
                          "Lifespan"=anno2_2$Dir,
                          "Healthy_aging"=anno2_3$Dir,
                          annotation_name_side = "left",
                          annotation_name_gp = gpar(fontfmaily="calibri",fontsize=7),
                          annotation_name_rot=0,
                          annotation_label = NULL,
                          simple_anno_size = unit(0.2, "cm"),
                          col=list(Healthspan = c("Positive" = "#FF7F0E", "Negative" = "#2CA02C", "Null" = "grey80"),
                                   Lifespan = c("Positive" = "#FF7F0E", "Negative" = "#2CA02C", "Null" = "grey80"),
                                   Healthy_aging = c("Positive" = "#FF7F0E", "Negative" = "#2CA02C", "Null" = "grey80"),labels_gp = gpar(fontfamily = "calibri", fontsize = 7),title_gp  = gpar(fontfamily = "calibri", fontsize = 7)))

row_ha2 <-columnAnnotation("EN Weight" = anno_barplot(as.numeric(res_coef$Coefficient),gp = gpar(fontmaily="calibri",fontsize=8, fill = "#5B75E3",border="grey", lwd = 0)),
                           annotation_name_side = "left",
                           annotation_name_rot=0,
                           annotation_name_gp = gpar(fontmaily="calibri",fontsize=8),
                           annotation_label = NULL,
                           height=unit(1.8,"cm")) #overall h2

col_fun = colorRamp2(
  breaks = seq(0.4, -0.4, length.out = 9),  # Adjust range based on your data
  colors = brewer.pal(9, "RdBu")
)

f2 <- Heatmap(coef2, 
        col=col_fun,
        rect_gp = gpar(col = "grey50", lwd = 1),
        row_names_side = "left",
        column_names_side = "bottom",
        column_names_gp = gpar(fontsize = 8,fontfamily = "Calibri"),
        row_names_gp = gpar(fontsize = 7,fontfamily = "Calibri"), 
        column_split = c(rep('A',each=1),rep('B',each=66)),
        show_column_dend = FALSE,
        column_names_rot = 90,
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        width  = unit(18.5, "cm"),
        height = unit(1.0, "cm"),
        bottom_annotation = row_ha,
        top_annotation = row_ha2,
        heatmap_legend_param = list(title = "Effect size"),
        cell_fun = function(j, i, x, y, w, h, fill) {
          if(pval2[i, j] <= 0.05) {
            grid.text("*", x, y,gp = gpar(fontsize = 6, fontfamily="calibri",color="grey50"))
          } 
        }
)

png("Figure6B.png",width = 3400, height = 1500, res = 300)
f2
dev.off()

ggsave("Figure6B.png", grid.grabExpr(draw(f2)), width = 14, height = 3.5, dpi = 600)

res <- fread("~/Assoc_CRP_Aging.csv") %>% as.data.frame()

res$Outcome <- factor(res$Outcome,levels=c("Shortened healthspan","Shortened lifespan","Healthy aging"))

f3 <- ggplot(res[which(res$Exposure %in% c("CRP_Blood","IL6_Blood","TNFR2_Blood")&res$Model %in% c("MV","MV+BMI")),], aes(x = round(exp(Est),2), y = Exposure, colour = Model)) +
  geom_point(size = 2, stat = "identity", position = position_dodge(width = 0.75)) +
  geom_errorbarh(aes(xmin = round(exp(Est-1.96*SE),2), xmax = round(exp(Est+1.96*SE),2)), height = 0.0, stat = "identity", position = position_dodge(width = 0.75)) +
  scale_colour_manual(values = c("#006EBE","#1b9e77", "orange")) +
  geom_vline(aes(xintercept = 1.0),colour="grey50", linetype="dashed", size=0.3) +
  xlab('HR (95% CI)') + ylab('') +
  facet_wrap(~Outcome,nrow=1) +
  theme_bw()+
  theme(strip.text.x=element_text(color = "black",family = "Calibri",size=10),
        legend.position='none',
        panel.grid = element_blank(),
        axis.text.y = element_text(color = "black",family = "Calibri",size=10),
        axis.line.y = element_blank(),
        axis.text.x = element_text(color = "black",family = "Calibri",size=10,angle = 45,hjust=1))+
  coord_flip()

ggsave("Figure6C.png", f3, width = 6, height = 2.8, dpi = 600)

data <- mortality_for_use_new[which(mortality_for_use_new$CRP_PRS>-5),]

data$CRP_Risk <- ifelse(data$CRP_PRS>=median(data$CRP_PRS),"High GRS","Low GRS")
data$IL6_Risk <- ifelse(data$IL6_PRS>=median(data$IL6_PRS),"High GRS","Low GRS")
data$TNF_Risk <- ifelse(data$TNFR2_PRS>=median(data$TNFR2_PRS),"High GRS","Low GRS")

a1 <- ggplot(data,aes(x=edip2,y=log10(adj_hsCRP),color=CRP_Risk))+
  geom_point(size=2,alpha=0.7,border = "black", stroke = 1)+
  geom_smooth(method="lm", fill=NA)+
  scale_color_manual(labels=c("High genetic risk","Low genetic risk"),values=c("#FA5555","#006EBE"))+
  labs(x="rEDIP signature",y="Plasma Log(CRP) (mg/L)")+
  scale_y_continuous(limits=c(-1,2.2), breaks=seq(-1,2.2,0.4))+
  theme_bw()+
  theme(strip.text.x=element_text(color = "black",family = "Calibri",size=8),
        legend.position='none',
        panel.grid = element_blank(),
        axis.text.y = element_text(color = "black",family = "Calibri",size=8),
        axis.title = element_text(color = "black",family = "Calibri",size=8),
        axis.line.y = element_blank(),
        legend.title = element_text(color = "black",family = "Calibri",size=8),
        legend.text = element_text(color = "black",family = "Calibri",size=8),
        axis.text.x = element_text(color = "black",family = "Calibri",size=7,angle=45,hjust=1))

a2 <- ggplot(data,aes(x=edip2,y=log10(adj_IL6),color=IL6_Risk))+
  geom_point(size=2,alpha=0.7,border = "black", stroke = 1)+
  geom_smooth(method="lm", fill=NA)+
  scale_color_manual(labels=c("High genetic risk","Low genetic risk"),values=c("#FF7F0E", "#2CA02C"))+
  labs(x="rEDIP signature",y="Plasma Log(IL6) (pg/mL)")+
  scale_y_continuous(limits=c(-1,1.4), breaks=seq(-1,1.4,0.2))+
  theme_bw()+
  theme(strip.text.x=element_text(color = "black",family = "Calibri",size=8),
        legend.position='none',
        panel.grid = element_blank(),
        axis.text.y = element_text(color = "black",family = "Calibri",size=8),
        axis.title = element_text(color = "black",family = "Calibri",size=8),
        axis.line.y = element_blank(),
        legend.title = element_text(color = "black",family = "Calibri",size=8),
        legend.text = element_text(color = "black",family = "Calibri",size=8),
        axis.text.x = element_text(color = "black",family = "Calibri",size=7,angle=45,hjust=1))

a3 <- ggplot(data,aes(x=edip2,y=log10(adj_TNFaR2),color=TNF_Risk))+
  geom_point(size=2,alpha=0.7,border = "black", stroke = 1)+
  geom_smooth(method="lm", fill=NA)+
  scale_color_manual(labels=c("High genetic risk","Low genetic risk"),values=c("#9467BD", "#8C564B"))+
  labs(x="rEDIP signature",y="Plasma Log(TNFR2) (pg/mL)")+
  scale_y_continuous(limits=c(3,4), breaks=seq(3,4,0.2))+
  theme_bw()+
  theme(strip.text.x=element_text(color = "black",family = "Calibri",size=8),
        legend.position='none',
        panel.grid = element_blank(),
        axis.text.y = element_text(color = "black",family = "Calibri",size=8),
        axis.title = element_text(color = "black",family = "Calibri",size=8),
        axis.line.y = element_blank(),
        legend.title = element_text(color = "black",family = "Calibri",size=8),
        legend.text = element_text(color = "black",family = "Calibri",size=8),
        axis.text.x = element_text(color = "black",family = "Calibri",size=7,angle=45,hjust=1))

f4 <- plot_grid(a1,a2,a3,a4,nrow = 2)

ggsave("Figure6D.png", f4, width = 4.5, height = 4.0, dpi = 600)

f5 <- ggplot(data = res_med[which(res_med$Exposure=="rEDIP"&res_med$Mediator %in% c("CRP","IL6","TNFR2")),],
             aes(axis1 = Exposure,   # First variable on the X-axis
                 axis2 = Mediator, # Second variable on the X-axis
                 axis3 = Outcome,   # Third variable on the X-axis
                 y = PM)) +
  geom_alluvium(aes(fill = Mediator)) +
  geom_stratum(aes()) +
  geom_text(stat = "stratum",aes(label = after_stat(stratum)),family = "Calibri",color="white",size=0.2) +
  scale_fill_manual(values = c( "#FF7F0E", "#2CA02C", "#9467BD", "#8C564B"))+
  theme_void()+
  theme(strip.text.x=element_text(color = "black",family = "Calibri",size=8),
        legend.position='none',
        axis.text.y = element_blank(),
        axis.line.y = element_blank(),
        axis.text.x = element_blank(),
        legend.title = element_text(family = "Calibri",size=8),
        legend.text = element_text(family = "Calibri",size=8))

ggsave("Figure6E.png", f5, width = 3.5, height = 5, dpi = 600)

fit1 <- coxph(Surv(ptime_death, dead_all)~log(edip2)+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data[which(data$CRP_PRS<median(data$CRP_PRS)),])
res1 <- as.data.frame(coef(summary(fit1))[c("log(edip2)"),c(1,3,5)]) %>% t() %>% as.data.frame()

fit2 <- coxph(Surv(ptime_death, dead_all)~log(edip2)+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+Disease+BMIcont,data=data[which(data$CRP_PRS>=median(data$CRP_PRS)),])
res2 <- as.data.frame(coef(summary(fit2))[c("log(edip2)"),c(1,3,5)]) %>% t() %>% as.data.frame()

names(res1) <- names(res2)

res <- rbind(res1,res2)

names(res) <- c("Est","SE","P")
rownames(res) <- c("High GRS","Low GRS")
res$Exposure <- rownames(res)

#data to use
dat <- mortality_for_use_new[which(mortality_for_use_new$PC1>-5),]

#make sure categorical variables are factor type
var <- c("cohort","study","fast","aspirinuse","multivtuse","antihluse","smoking","phxchol","phxhbp","platform")

for (i in var){
  dat[,i] <- as.factor(dat[,i])
}

#define exposures
exposures = c("edip2")

#define prs
allprs = c("CRP_PRS","IL6_PRS","TNFR2_PRS")

#uniform  dataset to make sure both exposures are detrimental to the outcome!!!
for (i in exposures) {
  for (j in allprs) {
    # Fit the base model and get coefficients
    formula_base <- as.formula(paste0("Surv(ptime_death, dead_all) ~ ",i, "*", j, covariates))
    data <- dat
    var <- c(exposures,allprs)
    data[var] <- apply(data[var],2,inormal)
    base_model <- coxph(formula_base, data = data)
    coef_i <- coef(summary(base_model))[i, "coef"]
    coef_j <- coef(summary(base_model))[j, "coef"]
    
    # Decide which model to run based on coefficients
    if (coef_i < 0 & coef_j > 0) {
      dat[,i] <- -1*dat[,i]
      dat[,j] <- dat[,j]
    } else if (coef_i > 0 & coef_j < 0) {
      dat[,i] <- dat[,i]
      dat[,j] <- -1*dat[,j]
    } else if (coef_i < 0 & coef_j < 0) {
      dat[,i] <- -1*dat[,i]
      dat[,j] <- -1*dat[,j]
    } else {
      dat[,i] <- dat[,i]
      dat[,j] <- dat[,j]
    }
  }
}

#define outcomes
outcomes = "dead_all"

#define models to be used/catagorical, per sd, linear interaction 
touse_adj = c("ageyr","cohort","study","fast","aspirinuse","multivtuse","antihluse","smoking","actcont","phxchol","phxhbp","totenergy_av","BMIcont","platform","PC1","PC2","PC3","PC4")

Model_s = as.formula(paste("Surv(ptime_death, dead_all) ~ relevel(as.factor(diet_category),ref='0') + ", paste( touse_adj, collapse=" + "),sep=''))
Model_m = as.formula(paste("Surv(ptime_death, dead_all) ~ diet_std + ", paste( touse_adj, collapse=" + "),sep=''))
Model_i = as.formula(paste("Surv(ptime_death, dead_all) ~ diet_std + prs_std + diet_std:prs_std + ", paste( touse_adj, collapse=" + "),sep=''))
Model_j = as.formula(paste("Surv(ptime_death, dead_all) ~ diet_std + prs_category + diet_std:prs_category + ", paste( touse_adj, collapse=" + "),sep=''))

Model_add = as.formula(paste("Surv(ptime_death, dead_all) ~ relevel(as.factor(add_cata),ref='1') + ", paste( touse_adj, collapse=" + "),sep=''))

#association analysis
res = data.frame(PRS=NA,N=NA,Diet=NA,prs_strata=NA,T2.Est=NA,T2.se=NA,T2.P=NA,T3.Est=NA,T3.se=NA,T3.P=NA,Est=NA,se=NA,P=NA,inter.Est=NA,inter.se=NA,inter.P=NA,inter.Est2=NA,inter.se2=NA,inter.P2=NA)

x = 0

# model results set-up - additive model

add = NULL

# association cycles

for(i in 1:length(allprs)) {
  
  # prs to be used
  
  prsi = allprs[i]
  
  # the dataset to be used
  
  datuse = dat[,c(prsi,exposures,outcomes,"ptime_death",touse_adj,"id")]
  names(datuse)[1] = "PRS"
  
  # process prs - normalization already
  
  datuse$prs_category = prscat("PRS","topbut20",datuse)
  datuse$prs_std = scale(datuse$PRS)
  uniqstrata = sort(unique(datuse$prs_category))
  
  # by different diet
  
  for(j in 1:length(exposures)) {
    
    dieti = exposures[j]
    
    # cat of diet - normalization already
    
    datuse$diet_category = prscat(dieti,"tertile",datuse)
    datuse$diet_std = qnorm((rank(datuse[dieti],na.last="keep")-0.5)/sum(!is.na(datuse[dieti])))
    
    # additive figure
    
    datuse$add_cata = datuse$prs_category+datuse$diet_category*2+1
    datuse$add_cata <- factor(datuse$add_cata,levels=c("1","3","5","2","4","6"))
    
    # ------------------------------------------------ # 
    # by prs strata - get diets effect by Q and per SD # 
    # ------------------------------------------------ # 
    
    for(k in uniqstrata) {
      
      # dietary categories
      
      fit1 = coef(summary(coxph(Model_s, data=datuse[which(datuse$prs_category==k),])))[1:2,c(1,3,5)]
      
      # dietary 1sd
      
      fit2 = coef(summary(coxph(Model_m, data=datuse[which(datuse$prs_category==k),])))[1,c(1,3,5)]
      
      x = x+1
      res[x,"PRS"] = prsi
      res[x,"N"] = nrow(datuse[which(datuse$prs_category==k),])
      res[x,"Diet"] = dieti
      res[x,"prs_strata"] = k
      res[x,5:10] = c(fit1[1,],fit1[2,])
      res[x,11:13] = fit2
      
    }
    
    # interaction test (diet_sd:prs_category)
    
    int = coxph(Model_j, data=datuse, na.action=na.exclude)
    res[x,14:16] = coef(summary(int))["diet_std:prs_category",c(1,3,5)]
    
    # interaction test (diet_sd:prs_sd)
    
    int = coxph(Model_i, data=datuse, na.action=na.exclude)
    res[x,17:19] = coef(summary(int))["diet_std:prs_std",c(1,3,5)]
    
    
    # ------------------------------------------------ # 
    # additive figure for diet * prs  # 
    # ------------------------------------------------ # 
    
    fit = as.data.frame(coef(summary(coxph(Model_add, data=datuse)))[1:5,c(1,3,5)])
    fit = rbind(c(0,0,1),fit)
    names(fit) = c("Est","se","P")
    
    rownames(fit) = paste(c(rep(paste("PRS.",c("L"),sep=''),3),rep(paste("PRS.",c("H"),sep=''),3)),
                          ".diet.",rep(seq(1:3),2),sep='')
    fit$PRS=prsi
    fit$Diet=dieti
    fit$category=rownames(fit)
    fit=fit[,c(4:6,1:3)]
    fit$N = as.data.frame(table(datuse$add_cata))$Freq
    
    add = rbind(add,fit)
    
    
    # -------------- # 
    # track progress # 
    # -------------- # 
    
    print(paste("i=",i,"; j=",j,sep=''))
    
    
  }
  
}

res <- add[1:6,]
res$PRS <- c("Low PRS","Low PRS","Low PRS","High PRS","High PRS","High PRS")
res$Diet <- c("High-quality diet","Meidum-quality diet","Low-quality PRS","High-quality diet","Meidum-quality diet","Low-quality PRS")

res$category <- factor(res$category,levels = c("PRS.L.diet.1","PRS.L.diet.2","PRS.L.diet.3","PRS.H.diet.1","PRS.H.diet.2","PRS.H.diet.3"))
res$name <- c("Low PRS + High rEDIP","Low PRS + Medium rEDIP","Low PRS + Low rEDIP",
              "High PRS + High rEDIP","High PRS + Medium rEDIP","High PRS + Low rEDIP")

res$name <- factor(res$name,levels = c("Low PRS + High rEDIP","Low PRS + Medium rEDIP","Low PRS + Low rEDIP",
                                       "High PRS + High rEDIP","High PRS + Medium rEDIP","High PRS + Low rEDIP"))

res$name2 <- c("1","2","3","4","5","6")

a4 <- ggplot(res, aes(x = round(exp(Est),2), y = name2,color=PRS,shape=Diet)) +
  geom_point(size = 3, stat = "identity", position = position_dodge(width = 0.75)) +
  geom_errorbarh(aes(xmin = round(exp(Est-1.96*se),2), xmax = round(exp(Est+1.96*se),2)), height = 0.0, stat = "identity", position = position_dodge(width = 0.75)) +
  scale_colour_manual(values = c("#FA5555","#1b9e77")) +
  xlab('Association with shortened lifesapn') + ylab('Category') +
  geom_vline(aes(xintercept = 1.0),colour="grey50", linetype="dashed", size=0.3) +
  theme_bw()+
  theme(strip.text.x=element_text(color = "black",family = "Calibri",size=8),
        legend.position='none',
        panel.grid = element_blank(),
        axis.text.y = element_text(color = "black",family = "Calibri",size=8),
        axis.title = element_text(color = "black",family = "Calibri",size=8),
        axis.line.y = element_blank(),
        legend.title = element_text(color = "black",family = "Calibri",size=8),
        legend.text = element_text(color = "black",family = "Calibri",size=8),
        axis.text.x = element_text(color = "black",family = "Calibri",size=7,angle=45,hjust=1))+
  coord_flip()

f4 <- plot_grid(a1,a2,a3,a4,nrow = 2)

ggsave("Figure6D.png", f4, width = 6, height = 5, dpi = 600)