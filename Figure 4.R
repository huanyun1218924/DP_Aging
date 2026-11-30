#--------------------------------------------------------------------------------------------------
# Purpose: Individual metabolites with all aging components
# mortality: all-cause mortality, CVD mortality, cancer mortality, CNS mortality, other death
# healthspan: diabetes, CHD, stroke, cancer, death, cns
# healthy aging: healthy aging, intact physical function, intact cognitive function, intact mental health, no chronic disease
# On: channing
# By: nhhyu
# Date: 20250120
#--------------------------------------------------------------------------------------------------

#load packages
library(data.table)
library(dplyr)
library(coxme)
library(survival)

#inverse normal transformation
inormal <- function(x){
  qnorm((rank(x, na.last = "keep") - 0.5) / sum(!is.na(x)))
}

#cox and logistic models
calcox <- function(data, y, timevar, metvar, covar, iflog=T, ifscale=T){
  data2 <- data[, c(timevar,y,covar)]
  names(data2)[1:2] <- c("time","outcome")
  RRfunc2 <- function(x){
    data3 <- cbind(x, data2)
    names(data3)[1] <- "score"
    data3 <- data3[complete.cases(data3),]
    res <- coef(summary(coxph(as.formula(paste("Surv(time, outcome) ~ score + ", paste(covar, collapse=" + "),sep='')), data3)))["score",c(1,3,5)]
    round(res,digit=50)
    res
  }
  datamet <-data[,metvar]
  if(iflog){
    zeroplace <- which(apply(datamet, 2, min, na.rm=T)==0)
    datamet[,zeroplace] <- apply(datamet[,zeroplace], 2, function(x)x+mean(x, na.rm=T)/10000)
    datamet <- log(datamet)
  }
  if(ifscale){
    if(!iflog) warning("No log before scale?")
    datamet <- scale(datamet)
  }
  if (is.null(datamet) || nrow(datamet) == 0 || ncol(datamet) == 0) {
    cat("The dataset is blank. Model will not run.\n")
  } else {apply(datamet, 2, RRfunc2)}
}

callog <- function(data, y, metvar, covar, iflog=T, ifscale=T){
  data2 <- data[, c(y,covar)]
  RRfunc2 <- function(x){
    data3 <- cbind(x, data2)
    names(data3)[1] <- "score"
    data3 <- data3[complete.cases(data3),]
    res <- coef(summary(glm(paste(y, "~.",sep = ""), family="binomial"('logit'),  data=data3)))["score",c(1,2,4)]
    round(res,digit=50)
    res
  }
  datamet <-data[,metvar]
  if(iflog){
    zeroplace <- which(apply(datamet, 2, min, na.rm=T)==0)
    datamet[,zeroplace] <- apply(datamet[,zeroplace], 2, function(x)x+mean(x, na.rm=T)/10000)
    datamet <- log(datamet)
  }
  if(ifscale){
    if(!iflog) warning("No log before scale?")
    datamet <- scale(datamet)
  }
  if (is.null(datamet) || nrow(datamet) == 0 || ncol(datamet) == 0) {
    cat("The dataset is blank. Model will not run.\n")
  } else {apply(datamet, 2, RRfunc2)}
}

#read data
load("~/Data_For_Use.RData")

#--------------------------------------------------------------------------------------------
#
#            step1 - Individual metabolites with mortality components
#
#--------------------------------------------------------------------------------------------
#obtain dataset for mortality analysis
data <- mortality_for_use

var_use <- exp_use[c(1:16,18:94,96:112)]

covar <- c("ageyr","cohort","study","aspirinuse","multivtuse","antihluse","smoking","actcont","phxchol","phxhbp","totenergy_av","BMIcont")

#inverse-normal transformation
data[var_use] <- apply(data[var_use],2,inormal)

#impute missing values
data[which(is.na(data$ageyr)),"ageyr"] <- median(data$ageyr,na.rm=T)
data[which(is.na(data$actcont)),"actcont"] <- median(data$actcont,na.rm=T)
data[which(is.na(data$totenergy_av)),"totenergy_av"] <- median(data$totenergy_av,na.rm=T)
data[which(is.na(data$BMIcont)),"BMIcont"] <- median(data$BMIcont,na.rm=T)

data$fast[is.na(data$fast)] <- 0
data$aspirinuse[is.na(data$aspirinuse)] <- 0
data$multivtuse[is.na(data$multivtuse)] <- 0
data$antihluse[is.na(data$antihluse)] <- 0
data$smoking[is.na(data$smoking)] <- 0
data$phxchol[is.na(data$phxchol)] <- 0
data$phxhbp[is.na(data$phxhbp)] <- 0

#run cox model
res_all <- calcox(data,"dead_all","ptime_death",var_use,covar,iflog=F,ifscale=F) %>% t() %>% as.data.frame()
res_cvd <- calcox(data,"dead_cvd","ptime_death",var_use,covar,iflog=F,ifscale=F) %>% t() %>% as.data.frame()
res_can <- calcox(data,"dead_cancer","ptime_death",var_use,covar,iflog=F,ifscale=F) %>% t() %>% as.data.frame()
res_cns <- calcox(data,"dead_neuro","ptime_death",var_use,covar,iflog=F,ifscale=F) %>% t() %>% as.data.frame()
res_oth <- calcox(data,"dead_other","ptime_death",var_use,covar,iflog=F,ifscale=F) %>% t() %>% as.data.frame()

res_all$Outcome <- "All-cause mortality"
res_cvd$Outcome <- "CVD mortality"
res_can$Outcome <- "Cancer mortality"
res_cns$Outcome <- "Death from CNS"
res_oth$Outcome <- "Other deaths"

res_mortality_all <- rbind(res_all,res_cvd,res_can,res_cns,res_oth)
res_mortality_all$Type <- "Mortality"

#--------------------------------------------------------------------------------------------
#
#            step2 - Individual metabolites with healthspan components
#
#--------------------------------------------------------------------------------------------
#obtain dataset for healthspan analysis
data <- heaspan_for_use

covar <- c("ageyr","cohort","study","aspirinuse","multivtuse","antihluse","smoking","actcont","phxchol","phxhbp","totenergy_av","BMIcont")

#inverse-normal transformation
data[var_use] <- apply(data[var_use],2,inormal)

#impute missing values
data[which(is.na(data$ageyr)),"ageyr"] <- median(data$ageyr,na.rm=T)
data[which(is.na(data$actcont)),"actcont"] <- median(data$actcont,na.rm=T)
data[which(is.na(data$totenergy_av)),"totenergy_av"] <- median(data$totenergy_av,na.rm=T)
data[which(is.na(data$BMIcont)),"BMIcont"] <- median(data$BMIcont,na.rm=T)

data$fast[is.na(data$fast)] <- 0
data$aspirinuse[is.na(data$aspirinuse)] <- 0
data$multivtuse[is.na(data$multivtuse)] <- 0
data$antihluse[is.na(data$antihluse)] <- 0
data$smoking[is.na(data$smoking)] <- 0
data$phxchol[is.na(data$phxchol)] <- 0
data$phxhbp[is.na(data$phxhbp)] <- 0

#run cox model
res_span <- calcox(data,"healthspan","ptime_healthspan",var_use,covar,iflog=F,ifscale=F) %>% t() %>% as.data.frame()
res_dead <- calcox(data,"hea_dead","ptime_hea_dead",var_use,covar,iflog=F,ifscale=F) %>% t() %>% as.data.frame()
res_chd <- calcox(data,"hea_chd","ptime_hea_chd",var_use,covar,iflog=F,ifscale=F) %>% t() %>% as.data.frame()
res_str <- calcox(data,"hea_str","ptime_hea_str",var_use,covar,iflog=F,ifscale=F) %>% t() %>% as.data.frame()
res_t2d <- calcox(data,"hea_diab","ptime_hea_diab",var_use,covar,iflog=F,ifscale=F) %>% t() %>% as.data.frame()
res_can <- calcox(data,"hea_can","ptime_hea_can",var_use,covar,iflog=F,ifscale=F) %>% t() %>% as.data.frame()
res_neuro <- calcox(data,"hea_cns","ptime_hea_cns",var_use,covar,iflog=F,ifscale=F) %>% t() %>% as.data.frame()

res_span$Outcome <- "Healthspan"
res_dead$Outcome <- "Any death"
res_chd$Outcome <- "CHD"
res_str$Outcome <- "Stroke"
res_t2d$Outcome <- "Diabetes"
res_can$Outcome <- "Cancer"
res_neuro$Outcome <- "CNS"

res_healthspan_all <- rbind(res_span,res_dead,res_chd,res_str,res_t2d,res_can,res_neuro)
res_healthspan_all$Type <- "Healthspan"

#--------------------------------------------------------------------------------------------
#
#            step3 - Individual metabolites with healthy aging components
#
#--------------------------------------------------------------------------------------------
#obtain dataset for healthy aging analysis
data <- aging_for_use

#inverse-normal transformation
data[var_use] <- apply(data[var_use],2,inormal)

#impute missing values
data[which(is.na(data$ageyr)),"ageyr"] <- median(data$ageyr,na.rm=T)
data[which(is.na(data$actcont)),"actcont"] <- median(data$actcont,na.rm=T)
data[which(is.na(data$totenergy_av)),"totenergy_av"] <- median(data$totenergy_av,na.rm=T)
data[which(is.na(data$BMIcont)),"BMIcont"] <- median(data$BMIcont,na.rm=T)

data$fast[is.na(data$fast)] <- 0
data$aspirinuse[is.na(data$aspirinuse)] <- 0
data$multivtuse[is.na(data$multivtuse)] <- 0
data$antihluse[is.na(data$antihluse)] <- 0
data$smoking[is.na(data$smoking)] <- 0
data$phxchol[is.na(data$phxchol)] <- 0
data$phxhbp[is.na(data$phxhbp)] <- 0
data$study[is.na(data$study)] <- "unknown"

data$ifdm <- ifelse(data$study=="DM",1,0)
data$ifra <- ifelse(data$study=="RA",1,0)
data$ifibd <- ifelse(data$study=="IBD",1,0)
data$ifcc <- ifelse(data$study=="CC",1,0)
data$ifoc <- ifelse(data$study=="OC",1,0)
data$ifbc <- ifelse(data$study=="BC",1,0)
data$ifsd <- ifelse(data$study=="SD",1,0)
data$ifpd <- ifelse(data$study=="PD",1,0)
data$ifrd <- ifelse(data$study=="RD",1,0)
data$ifals <- ifelse(data$study=="ALS",1,0)
data$ifpoag <- ifelse(data$study=="POAG",1,0)
data$ifeg <- ifelse(data$study=="EG",1,0)

covar <- c("ageyr","cohort","ifdm","ifra","ifibd","ifcc","ifoc","ifbc","ifsd","ifpd","ifrd","ifals","ifpoag","ifeg","aspirinuse","multivtuse","antihluse","smoking","actcont","phxchol","phxhbp","totenergy_av","BMIcont")

#run cox model
res_aging <- callog(data,"healthy_ager_full",var_use,covar,iflog=F,ifscale=F) %>% t() %>% as.data.frame()
res_imp <- callog(data,"imp_mental",var_use,covar,iflog=F,ifscale=F) %>% t() %>% as.data.frame()
res_cog <- callog(data,"imp_cog_func",var_use,covar,iflog=F,ifscale=F) %>% t() %>% as.data.frame()
res_phy <- callog(data,"imp_phys_func",var_use,covar,iflog=F,ifscale=F) %>% t() %>% as.data.frame()
res_dis <- callog(data,"alldisease_2016",var_use,covar,iflog=F,ifscale=F) %>% t() %>% as.data.frame()

res_aging$Outcome <- "Healthy aging"
res_imp$Outcome <- "Intact mental health"
res_cog$Outcome <- "Intact cognitive function"
res_phy$Outcome <- "Intact physical function"
res_dis$Outcome <- "No chronic diseases"

res_healthyaging_all <- rbind(res_aging,res_imp,res_cog,res_phy,res_dis)
res_healthyaging_all$Type <- "Healthy aging"

#--------------------------------------------------------------------------------------------
#
#            step4 - Organize results
#
#--------------------------------------------------------------------------------------------
names(res_mortality_all)[1:3] <- names(res_healthspan_all)[1:3] <- names(res_healthyaging_all)[1:3] <- c("Est","sem","P")

res_ind <- rbind(res_mortality_all,res_healthspan_all,res_healthyaging_all)
res_ind$HMDB_ID <- rep(var_use,times=17)
res_ind$Cohort <- "NHS"

#read annotation file
anno_nhs <- fread("/udd/nhhyu/DP_Aging/data/WHI/Annotation_Broad.csv") %>% as.data.frame()
names(anno_nhs)[1] <- "HMDB_ID"
names(anno_nhs)[3] <- "Metabolite"

#match metabolite name
res_ind <- left_join(res_ind,anno_nhs[,c("HMDB_ID","Metabolite")],by = join_by(HMDB_ID))
res_ind <- res_ind[,c("Type","Cohort","Outcome","HMDB_ID","Metabolite","Est","sem","P")]
write.csv(res_ind,file="Res_Ind_NHS.csv")