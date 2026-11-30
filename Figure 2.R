#--------------------------------------------------------------------------------------------------
# Purpose: Examine association between dietary patterns and corresponding metabolomic signatures and three aging outcomes
# Outcome: all-cause mortality, healthspan, healthy aging
# Exposure: 6 dietary patterns and 6 corresponding metabolomic scores
# On: channing
# By: nhhyu
# Date: 20250120
#--------------------------------------------------------------------------------------------------

#load packages
library(data.table)
library(dplyr)
library(stringr)
library(ggplot2)
library(circlize)
library(compareGroups)
library(coxme)
library(lmtest)

#inverse normal transformation
inormal <- function(x){
  qnorm((rank(x, na.last = "keep") - 0.5) / sum(!is.na(x)))
}

#cox and logistic models
singlefun0 = function(exposure,outcome,dataframe){
  
  d = dataframe[,c(exposure,outcome,"ageyr","cohort","study","studycaco","fast","aspirinuse","multivtuse","antihluse","smoking","alco","actcont","fhxpremi","phxchol","phxhbp","dbbase","totenergy_av","BMIcont","eGFR","adj_LDLC","adj_HDLC","adj_Trig")]
  names(d)[1:2] = c("Score","y")
  
  # association
  res = rbind(
    
    coef(summary(glm(y ~ Score + ageyr + cohort + study, family="binomial"('logit'), data = d)))["Score",c(1,2,4)],
    coef(summary(glm(y ~ Score + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av, family="binomial"('logit'), data = d)))["Score",c(1,2,4)],
    coef(summary(glm(y ~ Score + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av + BMIcont, family="binomial"('logit'), data = d)))["Score",c(1,2,4)],
    coef(summary(glm(y ~ Score + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + alco + actcont + phxchol + phxhbp + totenergy_av + BMIcont, family="binomial"('logit'), data = d)))["Score",c(1,2,4)],
    coef(summary(glm(y ~ Score + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av + BMIcont + eGFR, family="binomial"('logit'), data = d)))["Score",c(1,2,4)],
    coef(summary(glm(y ~ Score + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av + BMIcont + adj_LDLC + adj_HDLC + adj_Trig, family="binomial"('logit'), data = d)))["Score",c(1,2,4)],
    coef(summary(glm(y ~ Score + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av + BMIcont + fhxpremi, family="binomial"('logit'), data = d)))["Score",c(1,2,4)]
    
  )
  
  rownames(res) = c("Age-adj","MV","MV+BMI","MV-noalcohol","MV-eGFR","MV-lipids","MV-FH")
  colnames(res) = c("Est","sem","P")
  round(res,digit=50)
  
} #logistic regression

twofun0 = function(exposure1,exposure2,outcome,dataframe){
  
  d = dataframe[,c(exposure1,exposure2,outcome,"ageyr","cohort","study","studycaco","fast","aspirinuse","multivtuse","antihluse","smoking","alco","actcont","fhxpremi","phxchol","phxhbp","dbbase","totenergy_av","BMIcont","eGFR","adj_LDLC","adj_HDLC","adj_Trig")]
  names(d)[1:3] = c("Score1","Score2","y")
  
  # association
  fit1 = coef(summary(glm(y ~ Score1 + Score2 + ageyr + cohort + study, family="binomial"('logit'), data = d)))
  fit2 = coef(summary(glm(y ~ Score1 + Score2 + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av, family="binomial"('logit'), data = d)))
  fit3 = coef(summary(glm(y ~ Score1 + Score2 + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av + BMIcont, family="binomial"('logit'), data = d)))
  fit4 = coef(summary(glm(y ~ Score1 + Score2 + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + alco + actcont + phxchol + phxhbp + totenergy_av + BMIcont, family="binomial"('logit'), data = d)))
  fit5 = coef(summary(glm(y ~ Score1 + Score2 + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av + BMIcont + eGFR, family="binomial"('logit'), data = d)))
  fit6 = coef(summary(glm(y ~ Score1 + Score2 + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av + BMIcont + adj_LDLC + adj_HDLC + adj_Trig, family="binomial"('logit'), data = d)))
  fit7 = coef(summary(glm(y ~ Score1 + Score2 + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av + BMIcont + fhxpremi, family="binomial"('logit'), data = d)))
  
  res = rbind( c(fit1["Score1",c(1,2,4)],fit1["Score2",c(1,2,4)]),
               c(fit2["Score1",c(1,2,4)],fit2["Score2",c(1,2,4)]),
               c(fit3["Score1",c(1,2,4)],fit3["Score2",c(1,2,4)]),
               c(fit4["Score1",c(1,2,4)],fit4["Score2",c(1,2,4)]),
               c(fit5["Score1",c(1,2,4)],fit5["Score2",c(1,2,4)]),
               c(fit6["Score1",c(1,2,4)],fit6["Score2",c(1,2,4)]),
               c(fit7["Score1",c(1,2,4)],fit7["Score2",c(1,2,4)]))
  
  rownames(res) = c("Age-adj","MV","MV+BMI","MV-noalcohol","MV-eGFR","MV-lipids","MV-FH")
  colnames(res) = c("Score1_Est","Score1_sem","Score1_P","Score2_Est","Score2_sem","Score2_P")
  round(res,digit=50)
  
} #logistic regression

singlefun = function(exposure,outcome,time,dataframe){
  
  d = dataframe[,c(exposure,outcome,time,"id","ageyr","cohort","study","studycaco","fast","aspirinuse","multivtuse","antihluse","smoking","alco","actcont","fhxpremi","phxchol","phxhbp","dbbase","totenergy_av","BMIcont","eGFR","adj_LDLC","adj_HDLC","adj_Trig")]
  names(d)[1:3] = c("Score","Outcome","Time")
  
  # association
  res = rbind(
    
    coef(summary(coxph(Surv(Time, Outcome) ~ Score + ageyr + cohort + study, data = d)))["Score",c(1,3,5)],
    coef(summary(coxph(Surv(Time, Outcome) ~ Score + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av, data = d)))["Score",c(1,3,5)],
    coef(summary(coxph(Surv(Time, Outcome) ~ Score + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av + BMIcont, data = d)))["Score",c(1,3,5)],
    coef(summary(coxph(Surv(Time, Outcome) ~ Score + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + alco + actcont + phxchol + phxhbp + totenergy_av + BMIcont, data = d)))["Score",c(1,3,5)],
    coef(summary(coxph(Surv(Time, Outcome) ~ Score + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av + BMIcont + eGFR, data = d)))["Score",c(1,3,5)],
    coef(summary(coxph(Surv(Time, Outcome) ~ Score + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av + BMIcont + adj_LDLC + adj_HDLC + adj_Trig, data = d)))["Score",c(1,3,5)],
    coef(summary(coxph(Surv(Time, Outcome) ~ Score + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av + BMIcont + fhxpremi, data = d)))["Score",c(1,3,5)]
    
  )
  
  rownames(res) = c("Age-adj","MV","MV+BMI","MV-noalcohol","MV-eGFR","MV-lipids","MV-FH")
  colnames(res) = c("Est","sem","P")
  round(res,digit=50)
  
}

twofun = function(exposure1,exposure2,outcome,time,dataframe){
  
  d = dataframe[,c(exposure1,exposure2,outcome,time,"id","ageyr","cohort","study","studycaco","fast","aspirinuse","multivtuse","antihluse","smoking","alco","actcont","fhxpremi","phxchol","phxhbp","dbbase","totenergy_av","BMIcont","eGFR","adj_LDLC","adj_HDLC","adj_Trig")]
  names(d)[1:4] = c("Score1","Score2","Outcome","Time")
  
  # association
  fit1 = coef(summary(coxph(Surv(Time, Outcome) ~ Score1 + Score2 + ageyr + cohort + study, data = d)))
  fit2 = coef(summary(coxph(Surv(Time, Outcome) ~ Score1 + Score2 + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av, data = d)))
  fit3 = coef(summary(coxph(Surv(Time, Outcome) ~ Score1 + Score2 + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av + BMIcont, data = d)))
  fit4 = coef(summary(coxph(Surv(Time, Outcome) ~ Score1 + Score2 + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + alco + actcont + phxchol + phxhbp + totenergy_av + BMIcont, data = d)))
  fit5 = coef(summary(coxph(Surv(Time, Outcome) ~ Score1 + Score2 + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av + BMIcont + eGFR, data = d)))
  fit6 = coef(summary(coxph(Surv(Time, Outcome) ~ Score1 + Score2 + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av + BMIcont + adj_LDLC + adj_HDLC + adj_Trig, data = d)))
  fit7 = coef(summary(coxph(Surv(Time, Outcome) ~ Score1 + Score2 + ageyr + cohort + study + fast + aspirinuse + multivtuse + antihluse + smoking + actcont + phxchol + phxhbp + totenergy_av + BMIcont + fhxpremi, data = d)))
  
  res = rbind( c(fit1["Score1",c(1,3,5)],fit1["Score2",c(1,3,5)]),
               c(fit2["Score1",c(1,3,5)],fit2["Score2",c(1,3,5)]),
               c(fit3["Score1",c(1,3,5)],fit3["Score2",c(1,3,5)]),
               c(fit4["Score1",c(1,3,5)],fit4["Score2",c(1,3,5)]),
               c(fit5["Score1",c(1,3,5)],fit5["Score2",c(1,3,5)]),
               c(fit6["Score1",c(1,3,5)],fit6["Score2",c(1,3,5)]),
               c(fit7["Score1",c(1,3,5)],fit7["Score2",c(1,3,5)]))
  
  rownames(res) = c("Age-adj","MV","MV+BMI","MV-noalcohol","MV-eGFR","MV-lipids","MV-FH")
  colnames(res) = c("Score1_Est","Score1_sem","Score1_P","Score2_Est","Score2_sem","Score2_P")
  round(res,digit=50)
  
} 

#load data
load("~/Data_For_Use.RData")

#--------------------------------------------------------------------------------------------
#
#            step1 - Association with three main aging outcomes in NHS1
#
#--------------------------------------------------------------------------------------------
#with mortality
data <- mortality_for_use[which(mortality_for_use$cohort=="1"),]
data[intvar] <- apply(data[intvar],2,inormal)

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

#run model
t11<-singlefun("amed_av","dead_all","ptime_death",data) %>% as.data.frame()    
t21<-singlefun("ahei_av","dead_all","ptime_death",data) %>% as.data.frame() 
t31<-singlefun("dash_av","dead_all","ptime_death",data) %>% as.data.frame()      
t51<-singlefun("hpdi_av","dead_all","ptime_death",data) %>% as.data.frame()    
t71<-singlefun("edip_av","dead_all","ptime_death",data) %>% as.data.frame()      
t81<-singlefun("edih_av","dead_all","ptime_death",data) %>% as.data.frame()     

t12<-singlefun("amed2","dead_all","ptime_death",data) %>% as.data.frame()      
t22<-singlefun("ahei2","dead_all","ptime_death",data) %>% as.data.frame()      
t32<-singlefun("dash2","dead_all","ptime_death",data) %>% as.data.frame()      
t52<-singlefun("hpdi2","dead_all","ptime_death",data) %>% as.data.frame()      
t72<-singlefun("edip2","dead_all","ptime_death",data) %>% as.data.frame()      
t82<-singlefun("edih2","dead_all","ptime_death",data) %>% as.data.frame()      

t13<-twofun("amed_av","amed2","dead_all","ptime_death",data) %>% as.data.frame()
t23<-twofun("ahei_av","ahei2","dead_all","ptime_death",data) %>% as.data.frame()
t33<-twofun("dash_av","dash2","dead_all","ptime_death",data) %>% as.data.frame()
t53<-twofun("hpdi_av","hpdi2","dead_all","ptime_death",data) %>% as.data.frame()
t73<-twofun("edip_av","edip2","dead_all","ptime_death",data) %>% as.data.frame()
t83<-twofun("edih_av","edih2","dead_all","ptime_death",data) %>% as.data.frame()

names(t13) <- names(t23) <- names(t33) <- names(t53) <- names(t73) <- names(t83) <- c("Est","sem","P","Est","sem","P")

m <- rbind(rbind(cbind(t11,t12),t13[2:3,]),
           rbind(cbind(t21,t22),t23[2:3,]),
           rbind(cbind(t31,t32),t33[2:3,]),
           rbind(cbind(t51,t52),t53[2:3,]),
           rbind(cbind(t71,t72),t73[2:3,]),
           rbind(cbind(t81,t82),t83[2:3,])) %>% as.data.frame()  

m_dead <- m %>% as.data.frame()
m_dead$Outcome <- "All-cause mortality"

#healthspan
data <- heaspan_for_use[which(heaspan_for_use$cohort==1),]
data[intvar] <- apply(data[intvar],2,inormal)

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

#run model
t11<-singlefun("amed_av","healthspan","ptime_healthspan",data) %>% as.data.frame()    
t21<-singlefun("ahei_av","healthspan","ptime_healthspan",data) %>% as.data.frame() 
t31<-singlefun("dash_av","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t51<-singlefun("hpdi_av","healthspan","ptime_healthspan",data) %>% as.data.frame()    
t71<-singlefun("edip_av","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t81<-singlefun("edih_av","healthspan","ptime_healthspan",data) %>% as.data.frame()     

t12<-singlefun("amed2","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t22<-singlefun("ahei2","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t32<-singlefun("dash2","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t52<-singlefun("hpdi2","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t72<-singlefun("edip2","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t82<-singlefun("edih2","healthspan","ptime_healthspan",data) %>% as.data.frame()  

t13<-twofun("amed_av","amed2","healthspan","ptime_healthspan",data) %>% as.data.frame()
t23<-twofun("ahei_av","ahei2","healthspan","ptime_healthspan",data) %>% as.data.frame()
t33<-twofun("dash_av","dash2","healthspan","ptime_healthspan",data) %>% as.data.frame()
t53<-twofun("hpdi_av","hpdi2","healthspan","ptime_healthspan",data) %>% as.data.frame()
t73<-twofun("edip_av","edip2","healthspan","ptime_healthspan",data) %>% as.data.frame()
t83<-twofun("edih_av","edih2","healthspan","ptime_healthspan",data) %>% as.data.frame()

names(t13) <- names(t23) <- names(t33) <- names(t53) <- names(t73) <- names(t83) <- c("Est","sem","P","Est","sem","P")

m <- rbind(rbind(cbind(t11,t12),t13[2:3,]),
           rbind(cbind(t21,t22),t23[2:3,]),
           rbind(cbind(t31,t32),t33[2:3,]),
           rbind(cbind(t51,t52),t53[2:3,]),
           rbind(cbind(t71,t72),t73[2:3,]),
           rbind(cbind(t81,t82),t83[2:3,])) %>% as.data.frame()  

m_healthspan <- m %>% as.data.frame()
m_healthspan$Outcome <- "Healthspan"

#with healthy aging
data <- aging_for_use[which(aging_for_use$cohort==1),]
data[intvar] <- apply(data[intvar],2,inormal)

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

#run model
t11<-singlefun0("amed_av","healthy_ager_full",data) %>% as.data.frame()    
t21<-singlefun0("ahei_av","healthy_ager_full",data) %>% as.data.frame() 
t31<-singlefun0("dash_av","healthy_ager_full",data) %>% as.data.frame()      
t51<-singlefun0("hpdi_av","healthy_ager_full",data) %>% as.data.frame()    
t71<-singlefun0("edip_av","healthy_ager_full",data) %>% as.data.frame()      
t81<-singlefun0("edih_av","healthy_ager_full",data) %>% as.data.frame()     

t12<-singlefun0("amed2","healthy_ager_full",data) %>% as.data.frame()      
t22<-singlefun0("ahei2","healthy_ager_full",data) %>% as.data.frame()      
t32<-singlefun0("dash2","healthy_ager_full",data) %>% as.data.frame()      
t52<-singlefun0("hpdi2","healthy_ager_full",data) %>% as.data.frame()      
t72<-singlefun0("edip2","healthy_ager_full",data) %>% as.data.frame()      
t82<-singlefun0("edih2","healthy_ager_full",data) %>% as.data.frame()      

t13<-twofun0("amed_av","amed2","healthy_ager_full",data) %>% as.data.frame()
t23<-twofun0("ahei_av","ahei2","healthy_ager_full",data) %>% as.data.frame()
t33<-twofun0("dash_av","dash2","healthy_ager_full",data) %>% as.data.frame()
t53<-twofun0("hpdi_av","hpdi2","healthy_ager_full",data) %>% as.data.frame()
t73<-twofun0("edip_av","edip2","healthy_ager_full",data) %>% as.data.frame()
t83<-twofun0("edih_av","edih2","healthy_ager_full",data) %>% as.data.frame()

names(t13) <- names(t23) <- names(t33) <- names(t53) <- names(t73) <- names(t83) <- c("Est","sem","P","Est","sem","P")

m <- rbind(rbind(cbind(t11,t12),t13[2:3,]),
           rbind(cbind(t21,t22),t23[2:3,]),
           rbind(cbind(t31,t32),t33[2:3,]),
           rbind(cbind(t51,t52),t53[2:3,]),
           rbind(cbind(t71,t72),t73[2:3,]),
           rbind(cbind(t81,t82),t83[2:3,])) %>% as.data.frame() 

m_healthyager <- m %>% as.data.frame()
m_healthyager$Outcome <- "Healthy aging"

res_n1 <- rbind(m_dead,m_healthspan,m_healthyager) %>% as.data.frame()
res_n1$Cohort <- "NHS1"

#--------------------------------------------------------------------------------------------
#
#            step2 - Association with three main aging outcomes in NHS2
#
#--------------------------------------------------------------------------------------------
#with mortality
data <- mortality_for_use[which(mortality_for_use$cohort=="2"),]
data[intvar] <- apply(data[intvar],2,inormal)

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

#run model
t11<-singlefun("amed_av","dead_all","ptime_death",data) %>% as.data.frame()    
t21<-singlefun("ahei_av","dead_all","ptime_death",data) %>% as.data.frame() 
t31<-singlefun("dash_av","dead_all","ptime_death",data) %>% as.data.frame()      
t51<-singlefun("hpdi_av","dead_all","ptime_death",data) %>% as.data.frame()    
t71<-singlefun("edip_av","dead_all","ptime_death",data) %>% as.data.frame()      
t81<-singlefun("edih_av","dead_all","ptime_death",data) %>% as.data.frame()     

t12<-singlefun("amed2","dead_all","ptime_death",data) %>% as.data.frame()      
t22<-singlefun("ahei2","dead_all","ptime_death",data) %>% as.data.frame()      
t32<-singlefun("dash2","dead_all","ptime_death",data) %>% as.data.frame()      
t52<-singlefun("hpdi2","dead_all","ptime_death",data) %>% as.data.frame()      
t72<-singlefun("edip2","dead_all","ptime_death",data) %>% as.data.frame()      
t82<-singlefun("edih2","dead_all","ptime_death",data) %>% as.data.frame()      

t13<-twofun("amed_av","amed2","dead_all","ptime_death",data) %>% as.data.frame()
t23<-twofun("ahei_av","ahei2","dead_all","ptime_death",data) %>% as.data.frame()
t33<-twofun("dash_av","dash2","dead_all","ptime_death",data) %>% as.data.frame()
t53<-twofun("hpdi_av","hpdi2","dead_all","ptime_death",data) %>% as.data.frame()
t73<-twofun("edip_av","edip2","dead_all","ptime_death",data) %>% as.data.frame()
t83<-twofun("edih_av","edih2","dead_all","ptime_death",data) %>% as.data.frame()

names(t13) <- names(t23) <- names(t33) <- names(t53) <- names(t73) <- names(t83) <- c("Est","sem","P","Est","sem","P")

m <- rbind(rbind(cbind(t11,t12),t13[2:3,]),
           rbind(cbind(t21,t22),t23[2:3,]),
           rbind(cbind(t31,t32),t33[2:3,]),
           rbind(cbind(t51,t52),t53[2:3,]),
           rbind(cbind(t71,t72),t73[2:3,]),
           rbind(cbind(t81,t82),t83[2:3,])) %>% as.data.frame()  

m_dead <- m %>% as.data.frame()
m_dead$Outcome <- "All-cause mortality"

#healthspan
data <- heaspan_for_use[which(heaspan_for_use$cohort==2),]
data[intvar] <- apply(data[intvar],2,inormal)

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

#run model
t11<-singlefun("amed_av","healthspan","ptime_healthspan",data) %>% as.data.frame()    
t21<-singlefun("ahei_av","healthspan","ptime_healthspan",data) %>% as.data.frame() 
t31<-singlefun("dash_av","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t51<-singlefun("hpdi_av","healthspan","ptime_healthspan",data) %>% as.data.frame()    
t71<-singlefun("edip_av","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t81<-singlefun("edih_av","healthspan","ptime_healthspan",data) %>% as.data.frame()     

t12<-singlefun("amed2","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t22<-singlefun("ahei2","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t32<-singlefun("dash2","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t52<-singlefun("hpdi2","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t72<-singlefun("edip2","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t82<-singlefun("edih2","healthspan","ptime_healthspan",data) %>% as.data.frame()  

t13<-twofun("amed_av","amed2","healthspan","ptime_healthspan",data) %>% as.data.frame()
t23<-twofun("ahei_av","ahei2","healthspan","ptime_healthspan",data) %>% as.data.frame()
t33<-twofun("dash_av","dash2","healthspan","ptime_healthspan",data) %>% as.data.frame()
t53<-twofun("hpdi_av","hpdi2","healthspan","ptime_healthspan",data) %>% as.data.frame()
t73<-twofun("edip_av","edip2","healthspan","ptime_healthspan",data) %>% as.data.frame()
t83<-twofun("edih_av","edih2","healthspan","ptime_healthspan",data) %>% as.data.frame()

names(t13) <- names(t23) <- names(t33) <- names(t53) <- names(t73) <- names(t83) <- c("Est","sem","P","Est","sem","P")

m <- rbind(rbind(cbind(t11,t12),t13[2:3,]),
           rbind(cbind(t21,t22),t23[2:3,]),
           rbind(cbind(t31,t32),t33[2:3,]),
           rbind(cbind(t51,t52),t53[2:3,]),
           rbind(cbind(t71,t72),t73[2:3,]),
           rbind(cbind(t81,t82),t83[2:3,])) %>% as.data.frame()  

m_healthspan <- m %>% as.data.frame()
m_healthspan$Outcome <- "Healthspan"

res_n2 <- rbind(m_dead,m_healthspan) %>% as.data.frame()
res_n2$Cohort <- "NHS2"

#--------------------------------------------------------------------------------------------
#
#            step3 - Association with three main aging outcomes in HPFS
#
#--------------------------------------------------------------------------------------------
#with mortality
data <- mortality_for_use[which(mortality_for_use$cohort=="3"),]
data[intvar] <- apply(data[intvar],2,inormal)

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

#run model
t11<-singlefun("amed_av","dead_all","ptime_death",data) %>% as.data.frame()    
t21<-singlefun("ahei_av","dead_all","ptime_death",data) %>% as.data.frame() 
t31<-singlefun("dash_av","dead_all","ptime_death",data) %>% as.data.frame()      
t51<-singlefun("hpdi_av","dead_all","ptime_death",data) %>% as.data.frame()    
t71<-singlefun("edip_av","dead_all","ptime_death",data) %>% as.data.frame()      
t81<-singlefun("edih_av","dead_all","ptime_death",data) %>% as.data.frame()     

t12<-singlefun("amed2","dead_all","ptime_death",data) %>% as.data.frame()      
t22<-singlefun("ahei2","dead_all","ptime_death",data) %>% as.data.frame()      
t32<-singlefun("dash2","dead_all","ptime_death",data) %>% as.data.frame()      
t52<-singlefun("hpdi2","dead_all","ptime_death",data) %>% as.data.frame()      
t72<-singlefun("edip2","dead_all","ptime_death",data) %>% as.data.frame()      
t82<-singlefun("edih2","dead_all","ptime_death",data) %>% as.data.frame()      

t13<-twofun("amed_av","amed2","dead_all","ptime_death",data) %>% as.data.frame()
t23<-twofun("ahei_av","ahei2","dead_all","ptime_death",data) %>% as.data.frame()
t33<-twofun("dash_av","dash2","dead_all","ptime_death",data) %>% as.data.frame()
t53<-twofun("hpdi_av","hpdi2","dead_all","ptime_death",data) %>% as.data.frame()
t73<-twofun("edip_av","edip2","dead_all","ptime_death",data) %>% as.data.frame()
t83<-twofun("edih_av","edih2","dead_all","ptime_death",data) %>% as.data.frame()

names(t13) <- names(t23) <- names(t33) <- names(t53) <- names(t73) <- names(t83) <- c("Est","sem","P","Est","sem","P")

m <- rbind(rbind(cbind(t11,t12),t13[2:3,]),
           rbind(cbind(t21,t22),t23[2:3,]),
           rbind(cbind(t31,t32),t33[2:3,]),
           rbind(cbind(t51,t52),t53[2:3,]),
           rbind(cbind(t71,t72),t73[2:3,]),
           rbind(cbind(t81,t82),t83[2:3,])) %>% as.data.frame()  

m_dead <- m %>% as.data.frame()
m_dead$Outcome <- "All-cause mortality"

#healthspan
data <- heaspan_for_use[which(heaspan_for_use$cohort==3),]
data[intvar] <- apply(data[intvar],2,inormal)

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

#run model
t11<-singlefun("amed_av","healthspan","ptime_healthspan",data) %>% as.data.frame()    
t21<-singlefun("ahei_av","healthspan","ptime_healthspan",data) %>% as.data.frame() 
t31<-singlefun("dash_av","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t51<-singlefun("hpdi_av","healthspan","ptime_healthspan",data) %>% as.data.frame()    
t71<-singlefun("edip_av","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t81<-singlefun("edih_av","healthspan","ptime_healthspan",data) %>% as.data.frame()     

t12<-singlefun("amed2","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t22<-singlefun("ahei2","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t32<-singlefun("dash2","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t52<-singlefun("hpdi2","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t72<-singlefun("edip2","healthspan","ptime_healthspan",data) %>% as.data.frame()      
t82<-singlefun("edih2","healthspan","ptime_healthspan",data) %>% as.data.frame()  

t13<-twofun("amed_av","amed2","healthspan","ptime_healthspan",data) %>% as.data.frame()
t23<-twofun("ahei_av","ahei2","healthspan","ptime_healthspan",data) %>% as.data.frame()
t33<-twofun("dash_av","dash2","healthspan","ptime_healthspan",data) %>% as.data.frame()
t53<-twofun("hpdi_av","hpdi2","healthspan","ptime_healthspan",data) %>% as.data.frame()
t73<-twofun("edip_av","edip2","healthspan","ptime_healthspan",data) %>% as.data.frame()
t83<-twofun("edih_av","edih2","healthspan","ptime_healthspan",data) %>% as.data.frame()

names(t13) <- names(t23) <- names(t33) <- names(t53) <- names(t73) <- names(t83) <- c("Est","sem","P","Est","sem","P")

m <- rbind(rbind(cbind(t11,t12),t13[2:3,]),
           rbind(cbind(t21,t22),t23[2:3,]),
           rbind(cbind(t31,t32),t33[2:3,]),
           rbind(cbind(t51,t52),t53[2:3,]),
           rbind(cbind(t71,t72),t73[2:3,]),
           rbind(cbind(t81,t82),t83[2:3,])) %>% as.data.frame()  

m_healthspan <- m %>% as.data.frame()
m_healthspan$Outcome <- "Healthspan"

#with healthy aging
data <- aging_for_use[which(aging_for_use$cohort==3),]
data[intvar] <- apply(data[intvar],2,inormal)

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

#run model
t11<-singlefun0("amed_av","healthy_ager_full",data) %>% as.data.frame()    
t21<-singlefun0("ahei_av","healthy_ager_full",data) %>% as.data.frame() 
t31<-singlefun0("dash_av","healthy_ager_full",data) %>% as.data.frame()      
t51<-singlefun0("hpdi_av","healthy_ager_full",data) %>% as.data.frame()    
t71<-singlefun0("edip_av","healthy_ager_full",data) %>% as.data.frame()      
t81<-singlefun0("edih_av","healthy_ager_full",data) %>% as.data.frame()     

t12<-singlefun0("amed2","healthy_ager_full",data) %>% as.data.frame()      
t22<-singlefun0("ahei2","healthy_ager_full",data) %>% as.data.frame()      
t32<-singlefun0("dash2","healthy_ager_full",data) %>% as.data.frame()      
t52<-singlefun0("hpdi2","healthy_ager_full",data) %>% as.data.frame()      
t72<-singlefun0("edip2","healthy_ager_full",data) %>% as.data.frame()      
t82<-singlefun0("edih2","healthy_ager_full",data) %>% as.data.frame()      

t13<-twofun0("amed_av","amed2","healthy_ager_full",data) %>% as.data.frame()
t23<-twofun0("ahei_av","ahei2","healthy_ager_full",data) %>% as.data.frame()
t33<-twofun0("dash_av","dash2","healthy_ager_full",data) %>% as.data.frame()
t53<-twofun0("hpdi_av","hpdi2","healthy_ager_full",data) %>% as.data.frame()
t73<-twofun0("edip_av","edip2","healthy_ager_full",data) %>% as.data.frame()
t83<-twofun0("edih_av","edih2","healthy_ager_full",data) %>% as.data.frame()

names(t13) <- names(t23) <- names(t33) <- names(t53) <- names(t73) <- names(t83) <- c("Est","sem","P","Est","sem","P")

m <- rbind(rbind(cbind(t11,t12),t13[2:3,]),
           rbind(cbind(t21,t22),t23[2:3,]),
           rbind(cbind(t31,t32),t33[2:3,]),
           rbind(cbind(t51,t52),t53[2:3,]),
           rbind(cbind(t71,t72),t73[2:3,]),
           rbind(cbind(t81,t82),t83[2:3,])) %>% as.data.frame() 

m_healthyager <- m %>% as.data.frame()
m_healthyager$Outcome <- "Healthy aging"

res_hp <- rbind(m_dead,m_healthspan,m_healthyager) %>% as.data.frame()
res_hp$Cohort <- "HPFS"

#combine and save results
res_study <- rbind(res_n1,res_n2,res_hp) %>% as.data.frame()

setwd("/udd/nhhyu/DP_Aging/FinalOutput")

write.csv(res_study,file="Res_Assoc_cohort.csv")