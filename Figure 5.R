# --------------------------------------------------------------------------------
#Title: Dietary patterns, genetic risk with healthy aging and mortality
#Purpose: Explore the interplay among genetics, diet, and aging outcomes
#Study: NHS/HPFS
#Server: nantucket
#Programmer: Huan Yun
#Date: 20240729
# --------------------------------------------------------------------------------

#load packages
library(data.table)
library(dplyr)
library(psych)
library(coxme)
library(ggplot2)
library(corrplot)
library(pheatmap)
library(ComplexHeatmap)
library(ggpubr)
library(interactionR)

#set working dir
setwd("~/results")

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

fun_to_corr <- function(heat_in_1, heat_in_2) {
  t <- corr.test(heat_in_1, heat_in_2, use = "pairwise", method = "spearman", adjust = "fdr")
  t_cor <- data.frame(t$r, check.names = FALSE)
  t_p <- data.frame(t$p, check.names = FALSE)
  cut_sig <- function(p) {
    out <- cut(p, breaks = c(0, 0.005,0.05,1), include.lowest = T, labels = c("**", "*", ""))
    return(out)
  }
  t_p_sig <- apply(t_p, 2, cut_sig)
  rownames(t_p_sig) <- rownames(t_p)
  return(list(t_cor = t_cor, t_p_sig = t_p_sig, t_p = t_p))
} #correlation

coxfit <- function(x){
  fit1 = coxph(Surv(ptime_death, dead_all) ~ x + ageyr, data = data)
  fit2 = coxph(Surv(ptime_death, dead_all) ~ x + ageyr + cohort + platform + as.factor(smoking) + actcat + disease_genetics + PC1 + PC2 + PC3 + PC4, data = data)
  fit3 = coxph(Surv(ptime_death, dead_all) ~ x + ageyr + cohort + platform + as.factor(smoking) + actcat + disease_genetics + PC1 + PC2 + PC3 + PC4 + BMIcont, data = data)
  res = cbind(coef(summary(fit1))[1,c(1,3,5)], coef(summary(fit2))[1,c(1,3,5)], coef(summary(fit3))[1,c(1,3,5)])
  round(res,digit=50)
  res
} #all-cause mortality

coxfit2 <- function(x){
  fit1 = coxph(Surv(ptime_healthspan, healthspan2) ~ x + ageyr, data = data)
  fit2 = coxph(Surv(ptime_healthspan, healthspan2) ~ x + ageyr + cohort + platform + as.factor(smoking) + actcat + disease_genetics + PC1 + PC2 + PC3 + PC4, data = data)
  fit3 = coxph(Surv(ptime_healthspan, healthspan2) ~ x + ageyr + cohort + platform + as.factor(smoking) + actcat + disease_genetics + PC1 + PC2 + PC3 + PC4 + BMIcont, data = data)
  res = cbind(coef(summary(fit1))[1,c(1,3,5)], coef(summary(fit2))[1,c(1,3,5)], coef(summary(fit3))[1,c(1,3,5)])
  round(res,digit=50)
  res
} #healthspan


logfit <- function(x){
  fit1 = glm(healthy_ager_full ~ x + ageyr, family = binomial, data = data) #age-adjusted
  fit2 = glm(healthy_ager_full ~ x + ageyr + cohort + platform + as.factor(smoking) + actcat + disease_genetics + PC1 + PC2 + PC3 + PC4, family = binomial, data = data)
  fit3 = glm(healthy_ager_full ~ x + ageyr + cohort + platform + as.factor(smoking) + actcat + disease_genetics + PC1 + PC2 + PC3 + PC4 + BMIcont, family = binomial, data = data)
  res = cbind(coef(summary(fit1))[2,c(1,2,4)], coef(summary(fit2))[2,c(1,2,4)], coef(summary(fit3))[2,c(1,2,4)])
  round(res,digit=50)
  res
} #healthy aging

#--------------------------------------------------------------------------------------------
#
#            step 1 - Association between PRS and aging outcomes
#
#--------------------------------------------------------------------------------------------
load("~/PRS_Aging_Use.RData")

#get prs name
intvar <- c("LDpred2_Auto_prs_scaled_Lifespan","LDpred2_Auto_prs_scaled_Healthspan","LDpred2_Auto_prs_scaled_Healthy_aging")

#mortality
data <- mortality_for_use_p[which(mortality_for_use_p$PC1>-5),]
data[intvar] <- apply(data[intvar],2,inormal)

res1 <- apply(data[intvar],2,coxfit) %>% t() %>% as.data.frame() 
names(res1) <- c("Est1","SE1","P1","Est2","SE2","P2","Est3","SE3","P3")
res1$Outcome = "All-cause mortality"

#healthspan
data <- heaspan_for_use_p[which(heaspan_for_use_p$PC1>-5),]
data[intvar] <- apply(data[intvar],2,inormal)

res2 <- apply(data[intvar],2,coxfit2) %>% t() %>% as.data.frame() 
names(res2) <- c("Est1","SE1","P1","Est2","SE2","P2","Est3","SE3","P3") 
res2$Outcome = "Healthspan"

#healthy aging
data <- aging_for_use_p[which(aging_for_use_p$PC1>-5),]
data[intvar] <- apply(data[intvar],2,inormal)

res3 <- apply(data[intvar],2,logfit) %>% t() %>% as.data.frame() 
names(res3) <- c("Est1","SE1","P1","Est2","SE2","P2","Est3","SE3","P3")
res3$Outcome = "Healthy aging"

#combine and save all results
res_all <- rbind(res1,res2,res3)
res_all$PRS <- rownames(res_all)
res_all <- res_all[,c("PRS","Outcome","Est1","SE1","P1","Est2","SE2","P2","Est3","SE3","P3")]

res1 <- res_all[,1:5]; res1$Model = "Model1"
res2 <- res_all[,c(1:2,6:8)]; res2$Model = "Model2"
res3 <- res_all[,c(1:2,9:11)]; res3$Model = "Model3"
names(res1) <- names(res2) <- names(res3) <- c("PRS","Outcome","Est","SE","P","Model")
res <- rbind(res1,res2,res3)

res$Outcome <- factor(res$Outcome, levels=c("All-cause mortality","Healthspan","Healthy aging"))
res$Model <- factor(res$Model, levels=c("Model3","Model2","Model1"))
res$PRS <- gsub("LDpred2_Auto_prs_scaled_", "", res$PRS)

data1 <- res[which(res$PRS=="Lifespan"&res$Outcome=="All-cause mortality"),]
data2 <- res[which(res$PRS=="Healthspan1"&res$Outcome=="Healthspan"),]
data3 <- res[which(res$PRS=="mvAge2"&res$Outcome=="Healthy aging"),]

data1$Est <- -1*data1$Est
data2$PRS <- "Healthspan"
data3$PRS <- "Healthy aging"

data <- rbind(data1,data2,data3)
data$PRS <- factor(data$PRS,levels=c("Lifespan","Healthspan","Healthy aging"))
data$Model <- factor(data$Model,levels=c("Model1","Model2","Model3"))

p <- ggplot(data, aes(x = round(exp(Est),2), y = Model, colour = Model)) +
  geom_point(size = 2, stat = "identity", position = position_dodge(width = 0.75)) +
  geom_errorbarh(aes(xmin = round(exp(Est-1.96*SE),2), xmax = round(exp(Est+1.96*SE),2)), height = 0.4, stat = "identity", position = position_dodge(width = 0.75)) +
  scale_colour_manual(values = c("#1b9e77", "#FA5555","#006EBE")) +
  geom_vline(aes(xintercept = 1.0),colour="grey50", linetype="dashed", size=0.3) +
  xlab('OR (95% CI)') + ylab('PRS') +
  facet_wrap(~Outcome,nrow=1) +
  theme_bw()+
  theme(strip.text.x=element_text(color = "black",family = "Calibri",size=10),
        legend.position='none',
        panel.grid = element_blank(),
        axis.text.y = element_text(color = "black",family = "Calibri",size=10),
        axis.line.y = element_blank(),
        axis.text.x = element_text(color = "black",family = "Calibri",size=10),
        legend.title = element_blank(),
        legend.text = element_blank(),)+
  coord_flip()

ggsave("Figure5a.png", plot = p, width = 9, height = 3, dpi = 1000)

#--------------------------------------------------------------------------------------------
#
#            step 2 - Association between dietary metabolomic signatures and shortened lifespan stratified by PRS
#
#--------------------------------------------------------------------------------------------
#data to use
dat <- mortality_for_use_p[which(mortality_for_use_p$PC1>-5),]

#make sure categorical variables are factor type
var <- c("cohort","study","fast","aspirinuse","multivtuse","antihluse","smoking","phxchol","phxhbp","platform","disease_genetics")

for (i in var){
  dat[,i] <- as.factor(dat[,i])
}

#define exposures
exposures = c("amed_av","ahei_av","dash_av","hpdi_av","edip_av","edih_av","amed2","ahei2","dash2","hpdi2","edip2","edih2")

#define prs
allprs = c("LDpred2_Auto_prs_scaled_Lifespan")

#define covariates
covariates <- "+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+disease_genetics+BMIcont+PC1+PC2+PC3+PC4"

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
touse_adj = c("ageyr","cohort","study","fast","aspirinuse","multivtuse","antihluse","smoking","actcont","phxchol","phxhbp","totenergy_av","BMIcont","platform","disease_genetics","PC1","PC2","PC3","PC4")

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
  
  datuse$prs_category = prscat("PRS","median",datuse)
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

write.csv(res, file="PRS_Diet_Mortality_median.csv")
write.csv(add, file="PRS_Diet_Mortality_Add_median.csv")

#--------------------------------------------------------------------------------------------
#
#            step 3 - Association between dietary metabolomic signatures and shortened healthspan stratified by PRS
#
#--------------------------------------------------------------------------------------------
#data to use
dat <- heaspan_for_use_p[which(heaspan_for_use_p$PC1>-5),]

#make sure categorical variables are factor type
var <- c("cohort","study","fast","aspirinuse","multivtuse","antihluse","smoking","phxchol","phxhbp","platform","disease_genetics")

for (i in var){
  dat[,i] <- as.factor(dat[,i])
}

#define exposures
exposures = c("amed_av","ahei_av","dash_av","hpdi_av","edip_av","edih_av","amed2","ahei2","dash2","hpdi2","edip2","edih2")

#define prs
allprs = c("LDpred2_Auto_prs_scaled_Healthspan")

#uniform  dataset to make sure both exposures are detrimental to the outcome
for (i in exposures) {
  for (j in allprs) {
    # Fit the base model and get coefficients
    formula_base <- as.formula(paste0("Surv(ptime_healthspan, healthspan) ~ ",i, "*", j, covariates))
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
outcomes = "healthspan"

#define models to be used/catagorical, per sd, linear interaction 
touse_adj = c("ageyr","cohort","study","fast","aspirinuse","multivtuse","antihluse","smoking","actcont","phxchol","phxhbp","totenergy_av","BMIcont","platform","disease_genetics","PC1","PC2","PC3","PC4")

Model_s = as.formula(paste("Surv(ptime_healthspan, healthspan) ~ relevel(as.factor(diet_category),ref='0') + ", paste( touse_adj, collapse=" + "),sep=''))
Model_m = as.formula(paste("Surv(ptime_healthspan, healthspan) ~ diet_std + ", paste( touse_adj, collapse=" + "),sep=''))
Model_i = as.formula(paste("Surv(ptime_healthspan, healthspan) ~ diet_std + prs_std + diet_std:prs_std + ", paste( touse_adj, collapse=" + "),sep=''))
Model_j = as.formula(paste("Surv(ptime_healthspan, healthspan) ~ diet_std + prs_category + diet_std:prs_category + ", paste( touse_adj, collapse=" + "),sep=''))

Model_add = as.formula(paste("Surv(ptime_healthspan, healthspan) ~ relevel(as.factor(add_cata),ref='1') + ", paste( touse_adj, collapse=" + "),sep=''))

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
  
  datuse = dat[,c(prsi,exposures,outcomes,"ptime_healthspan",touse_adj,"id")]
  names(datuse)[1] = "PRS"
  
  # process prs - normalization already
  
  datuse$prs_category = prscat("PRS","median",datuse)
  datuse$prs_std = scale(datuse$PRS)
  uniqstrata = sort(unique(datuse$prs_category))
  
  # by different diet
  
  for(j in 1:length(exposures)) {
    
    dieti = exposures[j]
    
    # cat of diet - normalization already
    
    datuse$diet_category = prscat(dieti,"tertile",datuse)
    datuse$diet_std = scale(datuse[dieti])
    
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

write.csv(res, file="PRS_Diet_Healthspan_median.csv")
write.csv(add, file="PRS_Diet_Healthspan_Add_median.csv")

#--------------------------------------------------------------------------------------------
#
#            step 4 - Association between dietary metabolomic signatures and healthy aging stratified by PRS
#
#--------------------------------------------------------------------------------------------
#data to use
dat <- aging_for_use_p[which(aging_for_use_p$PC1>-5),]

#make sure categorical variables are factor type
var <- c("cohort","study","fast","aspirinuse","multivtuse","antihluse","smoking","phxchol","phxhbp","platform","disease_genetics")

for (i in var){
  dat[,i] <- as.factor(dat[,i])
}

#define outcomes
outcomes = "healthy_ager_full"

#define exposures to be used
exposures = c("amed_av","ahei_av","dash_av","hpdi_av","edip_av","edih_av","amed2","ahei2","dash2","hpdi2","edip2","edih2")

#define prs to be used
allprs = c("LDpred2_Auto_prs_scaled_mvAge")

#define covariates
covariates = "+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+disease_genetics+BMIcont+PC1+PC2+PC3+PC4"

#uniform  dataset to make sure both exposures are detrimental to the outcome
for (i in exposures) {
  for (j in allprs) {
    # Fit the base model and get coefficients
    formula_base <- as.formula(paste0("healthy_ager_full ~",i, "*", j, covariates))
    data <- dat
    var <- c(exposures,allprs)
    data[var] <- apply(data[var],2,inormal)
    base_model <- glm(formula_base, family = binomial(link = "logit"), data = data)
    coef_i <- coef(summary(base_model))[i, "Estimate"]
    coef_j <- coef(summary(base_model))[j, "Estimate"]
    
    # Decide which model to run based on coefficients
    if (coef_i > 0 & coef_j < 0) {
      dat[,i] <- -1*dat[,i]
      dat[,j] <- dat[,j]
    } else if (coef_i < 0 & coef_j > 0) {
      dat[,i] <- dat[,i]
      dat[,j] <- -1*dat[,j]
    } else if (coef_i > 0 & coef_j > 0) {
      dat[,i] <- -1*dat[,i]
      dat[,j] <- -1*dat[,j]
    } else {
      dat[,i] <- dat[,i]
      dat[,j] <- dat[,j]
    }
  }
}

#define models to be used/categorical, per sd, linear interaction 
touse_adj = c("ageyr","cohort","study","fast","aspirinuse","multivtuse","antihluse","smoking","actcont","phxchol","phxhbp","totenergy_av","BMIcont","platform","disease_genetics","PC1","PC2","PC3","PC4")

Model_s = as.formula(paste("healthy_ager_full ~ relevel(as.factor(diet_category),ref='0') + ", paste( touse_adj, collapse=" + "),sep=''))
Model_m = as.formula(paste("healthy_ager_full ~ diet_std + ", paste( touse_adj, collapse=" + "),sep=''))
Model_i = as.formula(paste("healthy_ager_full ~ diet_std + prs_std + diet_std:prs_std + ", paste( touse_adj, collapse=" + "),sep=''))
Model_j = as.formula(paste("healthy_ager_full ~ diet_std + prs_category + diet_std:prs_category + ", paste( touse_adj, collapse=" + "),sep=''))

Model_add = as.formula(paste("healthy_ager_full ~ relevel(as.factor(add_cata),ref='1') + ", paste( touse_adj, collapse=" + "),sep=''))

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
  
  datuse = dat[,c(prsi,exposures,outcomes,touse_adj,"id")]
  names(datuse)[1] = "PRS"
  
  # process prs - normalization already
  
  datuse$prs_category = prscat("PRS","median",datuse)
  datuse$prs_std = scale(datuse$PRS)
  uniqstrata = sort(unique(datuse$prs_category))
  
  # by different diet
  
  for(j in 1:length(exposures)) {
    
    dieti = exposures[j]
    
    # cat of diet - normalization already
    
    datuse$diet_category = prscat(dieti,"tertile",datuse)
    datuse$diet_std = scale(datuse[dieti])
    
    # additive figure
    
    datuse$add_cata = datuse$prs_category+datuse$diet_category*2+1
    datuse$add_cata <- factor(datuse$add_cata,levels=c("1","3","5","2","4","6"))
    
    
    # ------------------------------------------------ # 
    # by prs strata - get diets effect by Q and per SD # 
    # ------------------------------------------------ # 
    
    for(k in uniqstrata) {
      
      # dietary categories
      
      fit1 = coef(summary(glm(Model_s, family = binomial(link = "logit"), data=datuse[which(datuse$prs_category==k),])))[2:3,c(1,2,4)]
      
      # dietary 1sd
      
      fit2 = coef(summary(glm(Model_m, family = binomial(link = "logit"), data=datuse[which(datuse$prs_category==k),])))[2,c(1,2,4)]
      
      x = x+1
      res[x,"PRS"] = prsi
      res[x,"N"] = nrow(datuse[which(datuse$prs_category==k),])
      res[x,"Diet"] = dieti
      res[x,"prs_strata"] = k
      res[x,5:10] = c(fit1[1,],fit1[2,])
      res[x,11:13] = fit2
      
    }
    
    # interaction test (diet_sd:prs_category)
    
    int = glm(Model_j, family = binomial(link = "logit"), data=datuse, na.action=na.exclude)
    res[x,14:16] = coef(summary(int))["diet_std:prs_category",c(1,2,4)]
    
    # interaction test (diet_sd:prs_sd)
    
    int = glm(Model_i, family = binomial(link = "logit"), data=datuse, na.action=na.exclude)
    res[x,17:19] = coef(summary(int))["diet_std:prs_std",c(1,2,4)]
    
    
    # ------------------------------------------------ # 
    # additive figure for diet * prs  # 
    # ------------------------------------------------ # 
    
    fit = as.data.frame(coef(summary(glm(Model_add, data=datuse,family="binomial")))[2:6,c(1,2,4)])
    fit = rbind(c(0,0,1),fit)
    names(fit) = c("Est","se","P")
    
    rownames(fit) = paste(c(rep(paste("PRS.",c("H"),sep=''),3),rep(paste("PRS.",c("L"),sep=''),3)),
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

write.csv(res, file="PRS_Diet_Healthy_aging_median.csv")
write.csv(add, file="PRS_Diet_Healthy_aging_Add_median.csv")

#--------------------------------------------------------------------------------------------
#
#            step 5 - Calculate both Multiplicative and additive interaction using interactionR
#
#--------------------------------------------------------------------------------------------
# Define a helper function to handle cox models and interaction results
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


# Define covariates common to all models
covariates <- "+ageyr+cohort+study+fast+aspirinuse+multivtuse+antihluse+smoking+actcont+phxchol+phxhbp+PC1+PC2+PC3+PC4+platform+disease_genetics+BMIcont+PC1+PC2+PC3+PC4"

# Initialize lists to store results
int_results <- list()
exp_results <- list()

# Loop through diet and PRS variables for healthspan
diet_factor_all <- c("amed_av","ahei_av","dash_av","hpdi_av","edip_av","edih_av","amed2","ahei2","dash2","hpdi2","edip2","edih2")
prs_vars_all <- c("LDpred2_Auto_prs_scaled_Lifespan","LDpred2_Auto_prs_scaled_Healthspan","LDpred2_Auto_prs_scaled_mvAge","LDpred2_Auto_prs_scaled_PhenoAge")

heaspan_for_use_p[diet_factor_all] <- apply(heaspan_for_use_p[diet_factor_all],2,inormal)
heaspan_for_use_p[prs_vars_all] <- apply(heaspan_for_use_p[prs_vars_all],2,inormal)

for (i in diet_factor_all) {
  for (j in prs_vars_all) {
    # Generate formulas
    formula_base <- as.formula(paste0("Surv(ptime_healthspan, healthspan) ~",
                                      i, "*", j, covariates))
    formula_neg_i <- as.formula(paste0("Surv(ptime_healthspan, healthspan) ~", 
                                       i, "_neg*", j, covariates))
    formula_neg_j <- as.formula(paste0("Surv(ptime_healthspan, healthspan) ~", 
                                       i, "*", j, "_neg", covariates))
    formula_neg_both <- as.formula(paste0("Surv(ptime_healthspan, healthspan) ~", 
                                          i, "_neg*", j, "_neg", covariates))
    
    # Fit the base model and get coefficients
    base_model <- coxph(formula_base, data = heaspan_for_use_p)
    coef_i <- coef(summary(base_model))[i, "coef"]
    coef_j <- coef(summary(base_model))[j, "coef"]
    
    # Decide which model to run based on coefficients
    if (coef_j > 0 & coef_i < 0) {
      neg_i = paste0(i, "_neg")
      heaspan_for_use_p[,neg_i] <- -1*heaspan_for_use_p[,i]
      results <- run_cox_model(formula_neg_i, i, j, neg_i=neg_i, data = heaspan_for_use_p)
    } else if (coef_i > 0 & coef_j < 0) {
      neg_j = paste0(j, "_neg")
      heaspan_for_use_p[,neg_j] <- -1*heaspan_for_use_p[,j]
      results <- run_cox_model(formula_neg_j, i, j, neg_j=neg_j, data = heaspan_for_use_p)
    } else if (coef_i < 0 & coef_j < 0) {
      neg_i = paste0(i, "_neg")
      neg_j = paste0(j, "_neg")
      heaspan_for_use_p[,neg_i] <- -1*heaspan_for_use_p[,i]
      heaspan_for_use_p[,neg_j] <- -1*heaspan_for_use_p[,j]
      results <- run_cox_model(formula_neg_both, i, j, neg_i=neg_i, neg_j=neg_j, data = heaspan_for_use_p)
    } else {
      results <- run_cox_model(formula_base, i, j, data = heaspan_for_use_p)
    }
    
    # Store results in lists
    exp_results[[length(exp_results) + 1]] <- results$exp
    int_results[[length(int_results) + 1]] <- results$int
  }
}

# Combine lists into dataframes
re_exp <- do.call(rbind, exp_results)
re_int <- do.call(rbind, int_results)

# Add cohort column and format the final results
re_exp_hea <- as.data.frame(re_exp)
re_int_hea <- as.data.frame(re_int)

re_exp_hea$Outcome <- "Healthspan"
re_int_hea$Outcome <- "Healthspan"

# Check the results
head(re_exp_hea)
head(re_int_hea)

# Loop through diet and PRS variables for mortality
int_results <- list()
exp_results <- list()

diet_factor_all <- c("amed_av","ahei_av","dash_av","hpdi_av","edip_av","edih_av","amed2","ahei2","dash2","hpdi2","edip2","edih2")
prs_vars_all <- c("LDpred2_Auto_prs_scaled_Lifespan","LDpred2_Auto_prs_scaled_Healthspan","LDpred2_Auto_prs_scaled_mvAge")

mortality_for_use_p[diet_factor_all] <- apply(mortality_for_use_p[diet_factor_all],2,inormal)
mortality_for_use_p[prs_vars_all] <- apply(mortality_for_use_p[prs_vars_all],2,inormal)

for (i in diet_factor_all) {
  for (j in prs_vars_all) {
    # Generate formulas
    formula_base <- as.formula(paste0("Surv(ptime_death, dead_all) ~",
                                      i, "*", j, covariates))
    formula_neg_i <- as.formula(paste0("Surv(ptime_death, dead_all) ~", 
                                       i, "_neg*", j, covariates))
    formula_neg_j <- as.formula(paste0("Surv(ptime_death, dead_all) ~", 
                                       i, "*", j, "_neg", covariates))
    formula_neg_both <- as.formula(paste0("Surv(ptime_death, dead_all) ~", 
                                          i, "_neg*", j, "_neg", covariates))
    
    # Fit the base model and get coefficients
    base_model <- coxph(formula_base, data = mortality_for_use_p)
    coef_i <- coef(summary(base_model))[i, "coef"]
    coef_j <- coef(summary(base_model))[j, "coef"]
    
    # Decide which model to run based on coefficients
    if (coef_j > 0 & coef_i < 0) {
      neg_i = paste0(i, "_neg")
      mortality_for_use_p[,neg_i] <- -1*mortality_for_use_p[,i]
      results <- run_cox_model(formula_neg_i, i, j, neg_i=neg_i, data = mortality_for_use_p)
    } else if (coef_i > 0 & coef_j < 0) {
      neg_j = paste0(j, "_neg")
      mortality_for_use_p[,neg_j] <- -1*mortality_for_use_p[,j]
      results <- run_cox_model(formula_neg_j, i, j, neg_j=neg_j, data = mortality_for_use_p)
    } else if (coef_i < 0 & coef_j < 0) {
      neg_i = paste0(i, "_neg")
      neg_j = paste0(j, "_neg")
      mortality_for_use_p[,neg_i] <- -1*mortality_for_use_p[,i]
      mortality_for_use_p[,neg_j] <- -1*mortality_for_use_p[,j]
      results <- run_cox_model(formula_neg_both, i, j, neg_i=neg_i, neg_j=neg_j, data = mortality_for_use_p)
    } else {
      results <- run_cox_model(formula_base, i, j, data = mortality_for_use_p)
    }
    
    # Store results in lists
    exp_results[[length(exp_results) + 1]] <- results$exp
    int_results[[length(int_results) + 1]] <- results$int
  }
}

# Combine lists into dataframes
re_exp <- do.call(rbind, exp_results)
re_int <- do.call(rbind, int_results)

# Add cohort column and format the final results
re_exp_mor <- as.data.frame(re_exp)
re_int_mor <- as.data.frame(re_int)

re_exp_mor$Outcome <- "All-cause mortality"
re_int_mor$Outcome <- "All-cause mortality"

# Check the results
head(re_exp_mor)
head(re_int_mor)

# Initialize lists to store results
int_results <- list()
exp_results <- list()

# Loop through diet and PRS variables
diet_factor_all <- c("amed_av","ahei_av","dash_av","hpdi_av","edip_av","edih_av","amed2","ahei2","dash2","hpdi2","edip2","edih2")
prs_vars_all <- c("LDpred2_Auto_prs_scaled_Lifespan","LDpred2_Auto_prs_scaled_Healthspan","LDpred2_Auto_prs_scaled_mvAge","LDpred2_Auto_prs_scaled_PhenoAge")

aging_for_use_p[diet_factor_all] <- apply(aging_for_use_p[diet_factor_all],2,inormal)
aging_for_use_p[prs_vars_all] <- apply(aging_for_use_p[prs_vars_all],2,inormal)

for (i in diet_factor_all) {
  for (j in prs_vars_all) {
    # Generate formulas
    formula_base <- as.formula(paste0("healthy_ager_full ~",
                                      i, "*", j, covariates))
    formula_neg_i <- as.formula(paste0("healthy_ager_full ~", 
                                       i, "_neg*", j, covariates))
    formula_neg_j <- as.formula(paste0("healthy_ager_full ~", 
                                       i, "*", j, "_neg", covariates))
    formula_neg_both <- as.formula(paste0("healthy_ager_full ~", 
                                          i, "_neg*", j, "_neg", covariates))
    
    # Fit the base model and get coefficients
    base_model <- glm(formula_base, family = binomial(link = "logit"), data = aging_for_use_p)
    coef_i <- coef(summary(base_model))[i, "Estimate"]
    coef_j <- coef(summary(base_model))[j, "Estimate"]
    
    # Decide which model to run based on coefficients
    if (coef_i > 0 & coef_j < 0) {
      neg_i = paste0(i, "_neg")
      aging_for_use_p[,neg_i] <- -1*aging_for_use_p[,i]
      results <- run_log_model(formula_neg_i, i, j, neg_i=neg_i, data = aging_for_use_p)
    } else if (coef_i < 0 & coef_j > 0) {
      neg_j = paste0(j, "_neg")
      aging_for_use_p[,neg_j] <- -1*aging_for_use_p[,j]
      results <- run_log_model(formula_neg_j, i, j, neg_j=neg_j, data = aging_for_use_p)
    } else if (coef_i > 0 & coef_j > 0) {
      neg_i = paste0(i, "_neg")
      neg_j = paste0(j, "_neg")
      aging_for_use_p[,neg_i] <- -1*aging_for_use_p[,i]
      aging_for_use_p[,neg_j] <- -1*aging_for_use_p[,j]
      results <- run_log_model(formula_neg_both, i, j, neg_i=neg_i, neg_j=neg_j, data = aging_for_use_p)
    } else {
      results <- run_log_model(formula_base, i, j, data = aging_for_use_p)
    }
    
    # Store results in lists
    exp_results[[length(exp_results) + 1]] <- results$exp
    int_results[[length(int_results) + 1]] <- results$int
  }
}

# Combine lists into dataframes
re_exp <- do.call(rbind, exp_results)
re_int <- do.call(rbind, int_results)

# Add cohort column and format the final results
re_exp_age <- as.data.frame(re_exp)
re_int_age <- as.data.frame(re_int)

re_exp_age$Outcome <- "Healthy aging"
re_int_age$Outcome <- "Healthy aging"

# Check the results
head(re_exp_hea)
head(re_int_hea)

re_exp_mor <- re_exp_mor[,-3]
re_exp_hea <- re_exp_hea[,-3]

names(re_exp_mor)  <- names(re_exp_hea) <- names(re_exp_age) <- c("Name","Est","SE","Z","Outcome")

re_exp <- rbind(re_exp_mor,re_exp_hea,re_exp_age)
re_int <- rbind(re_int_mor,re_int_hea,re_int_age)

#get pruned results 
re_int_mor2 <- re_int_mor[which(re_int_mor$PRS %in% c("LDpred2_Auto_prs_scaled_Lifespan_neg","LDpred2_Auto_prs_scaled_PhenoAge")),]
re_int_hea2 <- re_int_hea[which(re_int_hea$PRS %in% c("LDpred2_Auto_prs_scaled_Healthspan","LDpred2_Auto_prs_scaled_PhenoAge")),]
re_int_age2 <- re_int_age[which(re_int_age$PRS %in% c("LDpred2_Auto_prs_scaled_mvAge_neg","LDpred2_Auto_prs_scaled_PhenoAge")),]

re_int2 <- rbind(re_int_mor2,re_int_hea2,re_int_age2)
write.csv(re_int2,file="Res_DP_PRS_additive.csv")

#save results
write.xlsx(list("Res_exp"=re_exp,"Res_Int"=re_int,"Res_int_organized"=re_int2),file = "Res_DP_PRS_Int.xlsx")

#--------------------------------------------------------------------------------------------
#
#            step 6 - Organize and plot interaction results
#
#--------------------------------------------------------------------------------------------
#read general results
g11 <- fread("PRS_Diet_Mortality_median.csv") %>% as.data.frame()
g21 <- fread("PRS_Diet_Healthspan_median.csv") %>% as.data.frame()
g31 <- fread("PRS_Diet_Healthy_aging_median.csv") %>% as.data.frame()

#read additive results
a11 <- fread("PRS_Diet_Mortality_Add_median.csv") %>% as.data.frame()
a21 <- fread("PRS_Diet_Healthspan_Add_median.csv") %>% as.data.frame()
a31 <- fread("PRS_Diet_Healthy_aging_Add_median.csv") %>% as.data.frame()

#define type
g11$Type  <- g21$Type  <- g31$Type  <- a11$Type  <- a21$Type  <- a31$Type  <- "By median"

#define outcome
g11$Outcome <- a11$Outcome <- "All-cause mortality"
g21$Outcome <- a21$Outcome <- "Healthspan"
g31$Outcome <- a31$Outcome <- "Healthy aging"

res1 <- rbind(g11,g21,g31)
res1 <- res1[,-1]

res2 <- rbind(a11,a21,a31)
res2 <- res2[,-1]

#unify name
res1$PRS <- gsub("LDpred2_Auto_prs_scaled_", "", res1$PRS)
res2$PRS <- gsub("LDpred2_Auto_prs_scaled_", "", res2$PRS)

res2$Risk <- rep(c(rep("Low genetic risk",times=3),rep("High genetic risk",times=3)),times=72)
res2$Quality <- rep(c("High quality diet","Intermediate quality diet","Low quality diet"),times=144)
res2$Index <- rep(c(rep("DP",times=36),rep("MS",times=36)),times=6)
res2$Trait <- rep(rep(c("AMED","AHEI","DASH","hPDI","rEDIP","rEDIH"),each=6),times=12)

#read interR results
res3 <- fread("Res_DP_PRS_additive.csv") %>% as.data.frame()
res3 <- res3[,-1]

res3$PRS <- gsub("LDpred2_Auto_prs_scaled_", "", res3$PRS)
res3$PRS <- gsub("_neg", "", res3$PRS)

res3$Index <- rep(c(rep("DP",times=48),rep("MS",times=48)),times=3)
res3$Trait <- rep(rep(c("AMED","AHEI","DASH","hPDI","rEDIP","rEDIH"),each=8),times=6)

res3 <- res3[,c("Outcome","PRS","Index","Trait","Measures","Beta","CI_lower","CI_upper","P_int")]

res3_1 <- res3[which(res3$Measures=="Multiplicative scale"),]
res3_2 <- res3[which(res3$Measures=="RERI"),]

names(res3_1)[6:9] <- c("Est_Multiplicative","LCI_Multiplicative","UCI_Multiplicative","Pinter_Multiplicative")
names(res3_2)[6:9] <- c("Est_RERI","LCI_RERI","UCI_RERI","Pinter_RERI")

#combine results
res_use <- left_join(res2,res3_1[,-5],by=c("Outcome","PRS","Index","Trait")) %>% left_join(res3_2[,-5],by=c("Outcome","PRS","Index","Trait"))

res_use <- res_use[,c("Outcome","category","PRS","Type","Risk","Index","Trait","Quality","N","Est","se","P","Est_Multiplicative","LCI_Multiplicative","UCI_Multiplicative","Pinter_Multiplicative",
                      "Est_RERI","LCI_RERI","UCI_RERI","Pinter_RERI")]

res_use$sig1 <- ifelse(res_use$Pinter_Multiplicative<=0.05,"#","")
res_use$sig2 <- ifelse(res_use$Pinter_RERI<=0.05,"*","")

res_use$Quality <- factor(res_use$Quality,levels=c("High quality diet","Intermediate quality diet","Low quality diet"))
res_use$Risk <- factor(res_use$Risk,levels=c("Low genetic risk","High genetic risk"))
res_use$Trait <- factor(res_use$Trait,levels=unique(res_use$Trait))
res_use$category <- factor(res_use$category,levels=unique(res_use$category))

#plot results-mortality&lifespan
data <- res_use[which(res_use$Outcome=="All-cause mortality"&res_use$PRS=="Lifespan"),]
data$test <- rep(rep(c("1","2","3","4","5","6"),each=6),times=2)
data$test <- as.numeric(data$test)

data$test2 <- rep(rep(c("1.1","2.1","3.1","4.1","5.1","6.1"),each=6),times=2)
data$test2 <- as.numeric(data$test2)

data_use <- data
p <- ggplot(data_use, aes(x =exp(Est), y = Trait, color=category,shape=Quality)) +
    geom_point(size = 4.5, stat = "identity", position = position_dodge(width = 0.75)) +
    geom_errorbarh(aes(xmin = exp(Est-1.96*se), xmax = exp(Est+1.96*se)), height = 0, stat = "identity", position = position_dodge(width = 0.75)) +
    #scale_x_continuous(limits = c(0.5,1.5))+
    geom_text(aes(label = sig1, x = max(exp(data_use$Est)), y=test), size = 3, family = "Calibri",color="black") +
    geom_text(aes(label = sig2, x = max(exp(data_use$Est)), y=test2), size = 3, family = "Calibri",color="black") +
    scale_colour_manual(values = c("#006EBE","#006EBE","#006EBE","#FA5555","#FA5555","#FA5555")) +
    scale_shape_manual(values = c(15,19,18)) +
    geom_vline(aes(xintercept = 1.0),colour="black", size=0.3) +
    geom_hline(aes(yintercept = 1.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 2.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 3.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 4.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 5.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 6.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 7.5),colour="grey50", linetype="dashed",size=0.3) +
    xlab('Estimated risk, HR (95% CI)') + ylab('') +
    facet_wrap(~Index,scales="free",nrow=2) +
    theme_classic2()+
    theme(strip.text.x =element_blank(),
          legend.position='none',
          panel.grid = element_blank(),
          axis.text.y = element_text(color = "black",family = "Calibri",size=10),
          axis.text.x = element_text(color = "black",family = "Calibri",size=10,angle=45,hjust=1),
          legend.title = element_blank(),
          legend.text = element_blank(),)+
    coord_flip()

#plot results-mortality&lifespan
data <- res_use[which(res_use$Outcome=="All-cause mortality"&res_use$PRS=="PhenoAge"),]
data$test <- rep(rep(c("1","2","3","4","5","6"),each=6),times=2)
data$test <- as.numeric(data$test)

data$test2 <- rep(rep(c("1.1","2.1","3.1","4.1","5.1","6.1"),each=6),times=2)
data$test2 <- as.numeric(data$test2)

data_use <- data
p <- ggplot(data_use, aes(x =exp(Est), y = Trait, color=category,shape=Quality)) +
    geom_point(size = 4.5, stat = "identity", position = position_dodge(width = 0.75)) +
    geom_errorbarh(aes(xmin = exp(Est-1.96*se), xmax = exp(Est+1.96*se)), height = 0, stat = "identity", position = position_dodge(width = 0.75)) +
    #scale_x_continuous(limits = c(0.5,1.5))+
    geom_text(aes(label = sig1, x = max(exp(data_use$Est)), y=test), size = 3, family = "Calibri",color="black") +
    geom_text(aes(label = sig2, x = max(exp(data_use$Est)), y=test2), size = 3, family = "Calibri",color="black") +
    scale_colour_manual(values = c("#006EBE","#006EBE","#006EBE","#FA5555","#FA5555","#FA5555")) +
    scale_shape_manual(values = c(15,19,18)) +
    geom_vline(aes(xintercept = 1.0),colour="black", size=0.3) +
    geom_hline(aes(yintercept = 1.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 2.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 3.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 4.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 5.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 6.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 7.5),colour="grey50", linetype="dashed",size=0.3) +
    xlab('Estimated risk, HR (95% CI)') + ylab('') +
    facet_wrap(~Index,scales="free",nrow=2) +
    theme_classic2()+
    theme(strip.text.x =element_blank(),
          legend.position='none',
          panel.grid = element_blank(),
          axis.text.y = element_text(color = "black",family = "Calibri",size=10),
          axis.text.x = element_text(color = "black",family = "Calibri",size=10,angle=45,hjust=1),
          legend.title = element_blank(),
          legend.text = element_blank(),)+
    coord_flip()

#plot results-healthspan&healthspan
data <- res_use[which(res_use$Outcome=="Healthspan"&res_use$PRS=="Healthspan"),]
data$test <- rep(rep(c("1","2","3","4","5","6"),each=6),times=2)
data$test <- as.numeric(data$test)

data$test2 <- rep(rep(c("1.1","2.1","3.1","4.1","5.1","6.1"),each=6),times=2)
data$test2 <- as.numeric(data$test2)

data_use <- data
p <- ggplot(data_use, aes(x =exp(Est), y = Trait, color=category,shape=Quality)) +
    geom_point(size = 4.5, stat = "identity", position = position_dodge(width = 0.75)) +
    geom_errorbarh(aes(xmin = exp(Est-1.96*se), xmax = exp(Est+1.96*se)), height = 0, stat = "identity", position = position_dodge(width = 0.75)) +
    #scale_x_continuous(limits = c(0.5,1.5))+
    geom_text(aes(label = sig1, x = max(exp(data_use$Est)), y=test), size = 3, family = "Calibri",color="black") +
    geom_text(aes(label = sig2, x = max(exp(data_use$Est)), y=test2), size = 3, family = "Calibri",color="black") +
    scale_colour_manual(values = c("#006EBE","#006EBE","#006EBE","#FA5555","#FA5555","#FA5555")) +
    scale_shape_manual(values = c(15,19,18)) +
    geom_vline(aes(xintercept = 1.0),colour="black", size=0.3) +
    geom_hline(aes(yintercept = 1.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 2.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 3.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 4.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 5.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 6.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 7.5),colour="grey50", linetype="dashed",size=0.3) +
    xlab('Estimated risk, HR (95% CI)') + ylab('') +
    facet_wrap(~Index,scales="free",nrow=2) +
    theme_classic2()+
    theme(strip.text.x =element_blank(),
          legend.position='none',
          panel.grid = element_blank(),
          axis.text.y = element_text(color = "black",family = "Calibri",size=10),
          axis.text.x = element_text(color = "black",family = "Calibri",size=10,angle=45,hjust=1),
          legend.title = element_blank(),
          legend.text = element_blank(),)+
    coord_flip()

#plot results-healthspan&healthspan
data <- res_use[which(res_use$Outcome=="Healthspan"&res_use$PRS=="PhenoAge"),]
data$test <- rep(rep(c("1","2","3","4","5","6"),each=6),times=2)
data$test <- as.numeric(data$test)

data$test2 <- rep(rep(c("1.1","2.1","3.1","4.1","5.1","6.1"),each=6),times=2)
data$test2 <- as.numeric(data$test2)

data_use <- data
p <- ggplot(data_use, aes(x =exp(Est), y = Trait, color=category,shape=Quality)) +
    geom_point(size = 4.5, stat = "identity", position = position_dodge(width = 0.75)) +
    geom_errorbarh(aes(xmin = exp(Est-1.96*se), xmax = exp(Est+1.96*se)), height = 0, stat = "identity", position = position_dodge(width = 0.75)) +
    #scale_x_continuous(limits = c(0.5,1.5))+
    geom_text(aes(label = sig1, x = max(exp(data_use$Est)), y=test), size = 3, family = "Calibri",color="black") +
    geom_text(aes(label = sig2, x = max(exp(data_use$Est)), y=test2), size = 3, family = "Calibri",color="black") +
    scale_colour_manual(values = c("#006EBE","#006EBE","#006EBE","#FA5555","#FA5555","#FA5555")) +
    scale_shape_manual(values = c(15,19,18)) +
    geom_vline(aes(xintercept = 1.0),colour="black", size=0.3) +
    geom_hline(aes(yintercept = 1.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 2.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 3.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 4.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 5.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 6.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 7.5),colour="grey50", linetype="dashed",size=0.3) +
    xlab('Estimated risk, HR (95% CI)') + ylab('') +
    facet_wrap(~Index,scales="free",nrow=2) +
    theme_classic2()+
    theme(strip.text.x =element_blank(),
          legend.position='none',
          panel.grid = element_blank(),
          axis.text.y = element_text(color = "black",family = "Calibri",size=10),
          axis.text.x = element_text(color = "black",family = "Calibri",size=10,angle=45,hjust=1),
          legend.title = element_blank(),
          legend.text = element_blank(),)+
    coord_flip()

#plot results-mvAge&mvAge
data <- res_use[which(res_use$Outcome=="Healthy aging"&res_use$PRS=="mvAge"),]
data$test <- rep(rep(c("1","2","3","4","5","6"),each=6),times=2)
data$test <- as.numeric(data$test)

data$test2 <- rep(rep(c("1.1","2.1","3.1","4.1","5.1","6.1"),each=6),times=2)
data$test2 <- as.numeric(data$test2)

data$category <- factor(data$category,levels=unique(data$category))

data_use <- data
p <- ggplot(data_use, aes(x =exp(Est), y = Trait, color=category,shape=Quality)) +
    geom_point(size = 4.5, stat = "identity", position = position_dodge(width = 0.75)) +
    geom_errorbarh(aes(xmin = exp(Est-1.96*se), xmax = exp(Est+1.96*se)), height = 0, stat = "identity", position = position_dodge(width = 0.75)) +
    #scale_x_continuous(limits = c(0.5,1.5))+
    geom_text(aes(label = sig1, x = max(exp(data_use$Est)), y=test), size = 3, family = "Calibri",color="black") +
    geom_text(aes(label = sig2, x = max(exp(data_use$Est)), y=test2), size = 3, family = "Calibri",color="black") +
    scale_colour_manual(values = c("#006EBE","#006EBE","#006EBE","#FA5555","#FA5555","#FA5555")) +
    scale_shape_manual(values = c(15,19,18)) +
    geom_vline(aes(xintercept = 1.0),colour="black", size=0.3) +
    geom_hline(aes(yintercept = 1.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 2.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 3.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 4.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 5.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 6.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 7.5),colour="grey50", linetype="dashed",size=0.3) +
    xlab('Estimated risk, HR (95% CI)') + ylab('') +
    facet_wrap(~Index,scales="free",nrow=2) +
    theme_classic2()+
    theme(strip.text.x =element_blank(),
          legend.position='none',
          panel.grid = element_blank(),
          axis.text.y = element_text(color = "black",family = "Calibri",size=10),
          axis.text.x = element_text(color = "black",family = "Calibri",size=10,angle=45,hjust=1),
          legend.title = element_blank(),
          legend.text = element_blank(),)+
    coord_flip()

#plot results-healthspan&healthspan
data <- res_use[which(res_use$Outcome=="Healthy aging"&res_use$PRS=="PhenoAge"),]
data$test <- rep(rep(c("1","2","3","4","5","6"),each=6),times=2)
data$test <- as.numeric(data$test)

data$test2 <- rep(rep(c("1.1","2.1","3.1","4.1","5.1","6.1"),each=6),times=2)
data$test2 <- as.numeric(data$test2)

data$category <- factor(data$category,levels=unique(data$category))

data_use <- data
p <- ggplot(data_use, aes(x =exp(Est), y = Trait, color=category,shape=Quality)) +
    geom_point(size = 4.5, stat = "identity", position = position_dodge(width = 0.75)) +
    geom_errorbarh(aes(xmin = exp(Est-1.96*se), xmax = exp(Est+1.96*se)), height = 0, stat = "identity", position = position_dodge(width = 0.75)) +
    #scale_x_continuous(limits = c(0.5,1.5))+
    geom_text(aes(label = sig1, x = max(exp(data_use$Est)), y=test), size = 3, family = "Calibri",color="black") +
    geom_text(aes(label = sig2, x = max(exp(data_use$Est)), y=test2), size = 3, family = "Calibri",color="black") +
    scale_colour_manual(values = c("#006EBE","#006EBE","#006EBE","#FA5555","#FA5555","#FA5555")) +
    scale_shape_manual(values = c(15,19,18)) +
    geom_vline(aes(xintercept = 1.0),colour="black", size=0.3) +
    geom_hline(aes(yintercept = 1.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 2.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 3.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 4.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 5.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 6.5),colour="grey50", linetype="dashed",size=0.3) +
    geom_hline(aes(yintercept = 7.5),colour="grey50", linetype="dashed",size=0.3) +
    xlab('Estimated risk, HR (95% CI)') + ylab('') +
    facet_wrap(~Index,scales="free",nrow=2) +
    theme_classic2()+
    theme(strip.text.x =element_blank(),
          legend.position='none',
          panel.grid = element_blank(),
          axis.text.y = element_text(color = "black",family = "Calibri",size=10),
          axis.text.x = element_text(color = "black",family = "Calibri",size=10,angle=45,hjust=1),
          legend.title = element_blank(),
          legend.text = element_blank(),)+
    coord_flip()

#save results
setwd("/udd/nhhyu/DP_Aging/FinalOutput")

write.csv(res,file="Assoc_PRS_Aging.csv")
write.csv(data,file="Assoc_PRS_Aging_organized.csv")
write.csv(res_use,file="DP_PRS_Aging_Organized.csv")