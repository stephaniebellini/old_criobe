################################################################################
########              Analysis_Examining_Diversity_impacts              ########
################################################################################

################################################################################
# Examining species diversity impacts with structural equantion models (SEMs) 
# and general linear models (GLMs).
# Only all-species estiamtes were used in these analyses.
# These results were summarized and showed in Summary file 3.
################################################################################

options(max.print=50000)

library(AICcmodavg)
# install.packages("Rcpp")

f_path = "/Users/yh_wang/Documents/Work_Code/R_Works/R_Meta_Com_191201/Manu_meta_Community/V07.6_Manu/V07_Dataset_and_R_codes"
setwd(f_path)

mccv = read.csv("Meta_Community_CV_Dataset_P2_P3.csv", header=T)
names(mccv)

################################################################################
# This function (PRO_FUN) is used to calculte "P value".

PRO_FUN = function(x) {
    if (mean(x)<=0) {return(sum(x>0)/length(x))}
    else {return(sum(x<0)/length(x))}
}

mcda = mccv[, c(1:51)]; length(names(mcda))

################################################################################
# Examining species diversity impacts with structural equantion models (SEMs).
# Only all-species estiamtes were used in these analyses.
################################################################################

########
# Model 3.1A in Summary file 3.
# raw_Model 3.1:
# Regional community CV in relation to gamma species richness, local community CV and regional community synchrony.
# Regional community synchrony in relation to beta species richness.
# Local community CV in relation to alpha species richness, local population and local species synchrony.
# Local species synchrony in relation to alpha species richness.
# local population CV in relation to alpha species richness.

tab_3.1 = NULL
rsq_3.1 = NULL

for (i in 1:1000) {
  tempda1 = subset(mcda, PatchNum == 2 & Group == i)
  tempda = tempda1
  for (j in 6:51) {
    tempda[, j] = scale(tempda1[,j ])[, 1]
  }
  
  m3.1 = psem(
    lm(CV_C_R   ~PHY_C_L2R +CV_C_L +C_SR,                    data=tempda),
    lm(PHY_C_L2R~B_SR,                                       data=tempda),
    lm(CV_C_L   ~PHY_S2C_L +CV_S_L +A_SR,                    data=tempda),
    lm(PHY_S2C_L~A_SR,                                       data=tempda),
    lm(CV_S_L   ~A_SR,                                       data=tempda)
  )
  rsq_3.1.t = summary(m3.1, .progressBar=F)[[7]][, c(1, 5)]
  rsq_3.1 = rbind(rsq_3.1, rsq_3.1.t)
  
  tab_3.1.t = summary(m3.1, .progressBar=F)[[6]][, c(1, 2, 8)]
  tab_3.1.t$AICc = AIC(m3.1, aicc=T)
  tab_3.1.t$FC = summary(m3.1, .progressBar=F)[[4]][[1]]
  tab_3.1.t$DF = summary(m3.1, .progressBar=F)[[4]][[2]]
  
  tab_3.1.t$label = paste0("m", i)
  
  ########
  tab_3.1 = rbind(tab_3.1, tab_3.1.t)
}

# write.csv(tab_3.1, "tab_3.1.csv", row.names=F)
# tab_3.1 = read.csv("tab_3.1.csv", header=T)

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_3.1$Std.Estimate, list(tab_3.1$Response, tab_3.1$Predictor), mean, na.rm=T)
#                 A_SR       B_SR       C_SR    CV_C_L    CV_S_L PHY_C_L2R PHY_S2C_L
# CV_C_L     0.0027855         NA         NA        NA 0.7357086        NA 0.6419271
# CV_C_R            NA         NA -0.0072851 0.7893244        NA 0.5858767        NA
# CV_S_L     0.0107576         NA         NA        NA        NA        NA        NA
# PHY_C_L2R         NA -0.0467733         NA        NA        NA        NA        NA
# PHY_S2C_L -0.0379068         NA         NA        NA        NA        NA        NA

tapply(tab_3.1$Std.Estimate, list(tab_3.1$Response, tab_3.1$Predictor), function(x)quantile(x, 0.1))
#               A_SR    B_SR     C_SR CV_C_L  CV_S_L PHY_C_L2R PHY_S2C_L
# CV_C_L    -0.04121      NA       NA     NA 0.58816        NA   0.48996
# CV_C_R          NA      NA -0.07551 0.5802      NA   0.35616        NA
# CV_S_L    -0.35422      NA       NA     NA      NA        NA        NA
# PHY_C_L2R       NA -0.4068       NA     NA      NA        NA        NA
# PHY_S2C_L -0.37012      NA       NA     NA      NA        NA        NA

tapply(tab_3.1$Std.Estimate, list(tab_3.1$Response, tab_3.1$Predictor), function(x)quantile(x, 0.9))
#              A_SR    B_SR    C_SR  CV_C_L  CV_S_L PHY_C_L2R PHY_S2C_L
# CV_C_L    0.04641      NA      NA      NA 0.89958        NA    0.8121
# CV_C_R         NA      NA 0.05461 1.02723      NA   0.83823        NA
# CV_S_L    0.37421      NA      NA      NA      NA        NA        NA
# PHY_C_L2R      NA 0.31029      NA      NA      NA        NA        NA
# PHY_S2C_L 0.29852      NA      NA      NA      NA        NA        NA

# p value
tapply(tab_3.1$Std.Estimate, list(tab_3.1$Response, tab_3.1$Predictor), PRO_FUN)
#            A_SR  B_SR  C_SR CV_C_L CV_S_L PHY_C_L2R PHY_S2C_L
# CV_C_L    0.454    NA    NA     NA      0        NA         0
# CV_C_R       NA    NA 0.446      0     NA         0        NA
# CV_S_L    0.502    NA    NA     NA     NA        NA        NA
# PHY_C_L2R    NA 0.424    NA     NA     NA        NA        NA
# PHY_S2C_L 0.450    NA    NA     NA     NA        NA        NA

# Fisher's C
tapply(tab_3.1$FC,           list(tab_3.1$Response, tab_3.1$Predictor), mean)
# 29.388

# DF
tapply(tab_3.1$DF,           list(tab_3.1$Response, tab_3.1$Predictor), mean)
# 32

# AICc
tapply(tab_3.1$AICc,         list(tab_3.1$Response, tab_3.1$Predictor), mean)
# -67.3880

# test
pchisq(29.39, 32, lower.tail=F)
# 0.5993

# R2
tapply(rsq_3.1$R.squared, rsq_3.1$Response, mean)
#    CV_C_L    CV_C_R    CV_S_L PHY_C_L2R PHY_S2C_L 
#   0.99175   0.98520   0.07500   0.07733   0.06555

########
# Model 3.1B in Summary file 3, examined paths are listed in psem() function.
# raw_Model 3.2:
# Regional community CV in relation to gamma species richness, regional population CV and regional species synchrony.
# Regional species synchrony in relation to gamma species richness.
# Regional population CV in relation to gamma species richness, local population CV and regional population synchrony.
# Local population CV in relation to alpha speices richness.

tab_3.2 = NULL
rsq_3.2 = NULL

for (i in 1:1000) {
  tempda1 = subset(mcda, PatchNum == 2 & Group == i)
  tempda = tempda1
  for (j in 6:51) {
    tempda[, j] = scale(tempda1[,j ])[, 1]
  }
  
  m3.2 = psem(
    lm(CV_C_R   ~PHY_S2C_R +CV_S_R +C_SR,                    data=tempda),
    lm(PHY_S2C_R~C_SR,                                       data=tempda),
    lm(CV_S_R   ~PHY_S_L2R +CV_S_L +C_SR,                    data=tempda),
    lm(CV_S_L   ~A_SR,                                       data=tempda)
  )
  rsq_3.2.t = summary(m3.2, .progressBar=F)[[7]][, c(1, 5)]
  rsq_3.2 = rbind(rsq_3.2, rsq_3.2.t)
  
  tab_3.2.t = summary(m3.2, .progressBar=F)[[6]][, c(1, 2, 8)]
  tab_3.2.t$AICc = AIC(m3.2, aicc=T)
  tab_3.2.t$FC = summary(m3.2, .progressBar=F)[[4]][[1]]
  tab_3.2.t$DF = summary(m3.2, .progressBar=F)[[4]][[2]]
  
  tab_3.2.t$label = paste0("m", i)
  
  ########
  tab_3.2 = rbind(tab_3.2, tab_3.2.t)
}

# write.csv(tab_3.2, "tab_3.2.csv", row.names=F)
# tab_3.2 = read.csv("tab_3.2.csv", header=T)

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_3.2$Std.Estimate, list(tab_3.2$Response, tab_3.2$Predictor), mean, na.rm=T)
#                A_SR       C_SR    CV_S_L    CV_S_R PHY_S_L2R PHY_S2C_R
# CV_C_R           NA -0.0036168        NA 0.5770309        NA 0.7760991
# CV_S_L    0.0107576         NA        NA        NA        NA        NA
# CV_S_R           NA -0.0002935 0.9742936        NA  0.253431        NA
# PHY_S2C_R        NA  0.0175945        NA        NA        NA        NA

tapply(tab_3.2$Std.Estimate, list(tab_3.2$Response, tab_3.2$Predictor), function(x)quantile(x, 0.1))
#               A_SR     C_SR  CV_S_L  CV_S_R PHY_S_L2R PHY_S2C_R
# CV_C_R          NA -0.06503      NA 0.38286        NA   0.59282
# CV_S_L    -0.35422       NA      NA      NA        NA        NA
# CV_S_R          NA -0.01412 0.86909      NA   0.13602        NA
# PHY_S2C_R       NA -0.35066      NA      NA        NA        NA

tapply(tab_3.2$Std.Estimate, list(tab_3.2$Response, tab_3.2$Predictor), function(x)quantile(x, 0.9))
#              A_SR    C_SR  CV_S_L  CV_S_R PHY_S_L2R PHY_S2C_R
# CV_C_R         NA 0.06601      NA 0.79307        NA   0.99152
# CV_S_L    0.37421      NA      NA      NA        NA        NA
# CV_S_R         NA 0.01390 1.08272      NA   0.38847        NA
# PHY_S2C_R      NA 0.39209      NA      NA        NA        NA

# p value
tapply(tab_3.2$Std.Estimate, list(tab_3.2$Response, tab_3.2$Predictor), PRO_FUN)
#            A_SR  C_SR CV_S_L CV_S_R PHY_S_L2R PHY_S2C_R
# CV_C_R       NA 0.450     NA      0        NA         0
# CV_S_L    0.502    NA     NA     NA        NA        NA
# CV_S_R       NA 0.489      0     NA         0        NA
# PHY_S2C_R    NA 0.473     NA     NA        NA        NA

# Fisher's C
tapply(tab_3.2$FC,           list(tab_3.2$Response, tab_3.2$Predictor), mean)
# 19.6647

# DF
tapply(tab_3.2$DF,           list(tab_3.2$Response, tab_3.2$Predictor), mean)
# 20

# AICc
tapply(tab_3.2$AICc,         list(tab_3.2$Response, tab_3.2$Predictor), mean)
# -73.8067

# test
pchisq(19.66, 20, lower.tail=F)
# 0.4794

# R2
tapply(rsq_3.2$R.squared, rsq_3.2$Response, mean)
#    CV_C_R    CV_S_L    CV_S_R PHY_S2C_R 
#   0.98564   0.07500   0.99984   0.07950 

########
# Model 3.1C in Summary file 3.
# raw_Model 3.3:
# Regional community CV in relation to gamma effective species richness, local community CV and regional community synchrony.
# Regional community synchrony in relation to beta effective species richness.
# Local community CV in relation to alpha effective species richness, local population and local species synchrony.
# Local species synchrony in relation to alpha effective species richness.
# local population CV in relation to alpha effective species richness.

tab_3.3 = NULL
rsq_3.3 = NULL

for (i in 1:1000) {
  tempda1 = subset(mcda, PatchNum == 2 & Group == i)
  tempda = tempda1
  for (j in 6:51) {
    tempda[, j] = scale(tempda1[,j ])[, 1]
  }
  
  m3.3 = psem(
    lm(CV_C_R   ~PHY_C_L2R +CV_C_L +C_ER,                    data=tempda),
    lm(PHY_C_L2R~B_ER,                                       data=tempda),
    lm(CV_C_L   ~PHY_S2C_L +CV_S_L +A_ER,                    data=tempda),
    lm(PHY_S2C_L~A_ER,                                       data=tempda),
    lm(CV_S_L   ~A_ER,                                       data=tempda)
  )
  rsq_3.3.t = summary(m3.3, .progressBar=F)[[7]][, c(1, 5)]
  rsq_3.3 = rbind(rsq_3.3, rsq_3.3.t)
  
  tab_3.3.t = summary(m3.3, .progressBar=F)[[6]][, c(1, 2, 8)]
  tab_3.3.t$AICc = AIC(m3.3, aicc=T)
  tab_3.3.t$FC = summary(m3.3, .progressBar=F)[[4]][[1]]
  tab_3.3.t$DF = summary(m3.3, .progressBar=F)[[4]][[2]]
  
  tab_3.3.t$label = paste0("m", i)
  
  ########
  tab_3.3 = rbind(tab_3.3, tab_3.3.t)
}

# write.csv(tab_3.3, "tab_3.3.csv", row.names=F)
# tab_3.3 = read.csv("tab_3.3.csv", header=T)

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_3.3$Std.Estimate, list(tab_3.3$Response, tab_3.3$Predictor), mean, na.rm=T)
#                 A_ER      B_ER      C_ER    CV_C_L    CV_S_L PHY_C_L2R PHY_S2C_L
# CV_C_L    -0.0155555        NA        NA        NA 0.7464943        NA 0.6321939
# CV_C_R            NA        NA -0.004315 0.7898511        NA 0.5986776        NA
# CV_S_L     0.4060100        NA        NA        NA        NA        NA        NA
# PHY_C_L2R         NA 0.0116236        NA        NA        NA        NA        NA
# PHY_S2C_L -0.4368610        NA        NA        NA        NA        NA        NA

tapply(tab_3.3$Std.Estimate, list(tab_3.3$Response, tab_3.3$Predictor), function(x)quantile(x, 0.1))
#               A_ER     B_ER     C_ER  CV_C_L  CV_S_L PHY_C_L2R PHY_S2C_L
# CV_C_L    -0.08461       NA       NA      NA 0.59269        NA   0.46914
# CV_C_R          NA       NA -0.07144 0.58763      NA   0.36465        NA
# CV_S_L     0.10546       NA       NA      NA      NA        NA        NA
# PHY_C_L2R       NA -0.48269       NA      NA      NA        NA        NA
# PHY_S2C_L -0.71408       NA       NA      NA      NA        NA        NA

tapply(tab_3.3$Std.Estimate, list(tab_3.3$Response, tab_3.3$Predictor), function(x)quantile(x, 0.9))
#               A_ER   B_ER  C_ER  CV_C_L  CV_S_L PHY_C_L2R PHY_S2C_L
# CV_C_L     0.05241     NA    NA      NA 0.90853        NA   0.80728
# CV_C_R          NA     NA 0.066 1.02268      NA   0.85301        NA
# CV_S_L     0.71443     NA    NA      NA      NA        NA        NA
# PHY_C_L2R       NA 0.4534    NA      NA      NA        NA        NA
# PHY_S2C_L -0.13870     NA    NA      NA      NA        NA        NA

# p value
tapply(tab_3.3$Std.Estimate, list(tab_3.3$Response, tab_3.3$Predictor), PRO_FUN)
#            A_ER  B_ER  C_ER CV_C_L CV_S_L PHY_C_L2R PHY_S2C_L
# CV_C_L    0.381    NA    NA     NA      0        NA         0
# CV_C_R       NA    NA 0.443      0     NA         0        NA
# CV_S_L    0.050    NA    NA     NA     NA        NA        NA
# PHY_C_L2R    NA 0.477    NA     NA     NA        NA        NA
# PHY_S2C_L 0.039    NA    NA     NA     NA        NA        NA

# Fisher's C
tapply(tab_3.3$FC,           list(tab_3.3$Response, tab_3.3$Predictor), mean)
# 31.7248

# DF
tapply(tab_3.3$DF,           list(tab_3.3$Response, tab_3.3$Predictor), mean)
# 32

# AICc
tapply(tab_3.3$AICc,         list(tab_3.3$Response, tab_3.3$Predictor), mean)
# -69.7248

# test
pchisq(31.72, 32, lower.tail=F)
# 0.4807

# R2
tapply(rsq_3.3$R.squared, rsq_3.3$Response, mean)
#    CV_C_L    CV_C_R    CV_S_L PHY_C_L2R PHY_S2C_L 
#   0.99223   0.98549   0.22031   0.11405   0.24167

########
# Model 3.1D in Summary file 3.
# raw_Model 3.4:
# Regional community CV in relation to gamma effective species richness, regional population CV and regional species synchrony.
# Regional species synchrony in relation to gamma effective species richness.
# Regional population CV in relation to gamma effective species richness, local population CV and regional population synchrony.
# Local population CV in relation to alpha effective speices richness.

tab_3.4 = NULL
rsq_3.4 = NULL

for (i in 1:1000) {
  tempda1 = subset(mcda, PatchNum == 2 & Group == i)
  tempda = tempda1
  for (j in 6:51) {
    tempda[, j] = scale(tempda1[,j ])[, 1]
  }
  
  m3.4 = psem(
    lm(CV_C_R   ~PHY_S2C_R +CV_S_R +C_ER,                    data=tempda),
    lm(PHY_S2C_R~C_ER,                                       data=tempda),
    lm(CV_S_R   ~PHY_S_L2R +CV_S_L +C_ER,                    data=tempda),
    lm(CV_S_L   ~A_ER,                                       data=tempda)
  )
  rsq_3.4.t = summary(m3.4, .progressBar=F)[[7]][, c(1, 5)]
  rsq_3.4 = rbind(rsq_3.4, rsq_3.4.t)
  
  tab_3.4.t = summary(m3.4, .progressBar=F)[[6]][, c(1, 2, 8)]
  tab_3.4.t$AICc = AIC(m3.4, aicc=T)
  tab_3.4.t$FC = summary(m3.4, .progressBar=F)[[4]][[1]]
  tab_3.4.t$DF = summary(m3.4, .progressBar=F)[[4]][[2]]
  
  tab_3.4.t$label = paste0("m", i)
  
  ########
  tab_3.4 = rbind(tab_3.4, tab_3.4.t)
}

# write.csv(tab_3.4, "tab_3.4.csv", row.names=F)
# tab_3.4 = read.csv("tab_3.4.csv", header=T)

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_3.4$Std.Estimate, list(tab_3.4$Response, tab_3.4$Predictor), mean, na.rm=T)
#              A_ER       C_ER    CV_S_L   CV_S_R PHY_S_L2R PHY_S2C_R
# CV_C_R         NA -0.0130123        NA 0.590672        NA 0.7745129
# CV_S_L    0.40601         NA        NA       NA        NA        NA
# CV_S_R         NA  0.0018307 0.9740428       NA 0.2530422        NA
# PHY_S2C_R      NA -0.2860755        NA       NA        NA        NA

tapply(tab_3.4$Std.Estimate, list(tab_3.4$Response, tab_3.4$Predictor), function(x)quantile(x, 0.1))
#              A_ER     C_ER  CV_S_L  CV_S_R PHY_S_L2R PHY_S2C_R
# CV_C_R         NA -0.09450      NA 0.40084        NA   0.57773
# CV_S_L    0.10546       NA      NA      NA        NA        NA
# CV_S_R         NA -0.01541 0.87288      NA   0.13393        NA
# PHY_S2C_R      NA -0.66107      NA      NA        NA        NA

tapply(tab_3.4$Std.Estimate, list(tab_3.4$Response, tab_3.4$Predictor), function(x)quantile(x, 0.9))
#              A_ER    C_ER  CV_S_L  CV_S_R PHY_S_L2R PHY_S2C_R
# CV_C_R         NA 0.07195      NA 0.79731        NA   0.99974
# CV_S_L    0.71443      NA      NA      NA        NA        NA
# CV_S_R         NA 0.01952 1.07942      NA   0.38505        NA
# PHY_S2C_R      NA 0.11876      NA      NA        NA        NA

# p value
tapply(tab_3.4$Std.Estimate, list(tab_3.4$Response, tab_3.4$Predictor), PRO_FUN)
#           A_ER  C_ER CV_S_L CV_S_R PHY_S_L2R PHY_S2C_R
# CV_C_R      NA 0.385     NA      0        NA         0
# CV_S_L    0.05    NA     NA     NA        NA        NA
# CV_S_R      NA 0.453      0     NA         0        NA
# PHY_S2C_R   NA 0.194     NA     NA        NA        NA

# Fisher's C
tapply(tab_3.4$FC,           list(tab_3.4$Response, tab_3.4$Predictor), mean)
# 19.4884

# DF
tapply(tab_3.4$DF,           list(tab_3.4$Response, tab_3.4$Predictor), mean)
# 20

# AICc
tapply(tab_3.4$AICc,         list(tab_3.4$Response, tab_3.4$Predictor), mean)
# -73.5489

# test
pchisq(19.49, 20, lower.tail=F)
# 0.4902

# R2
tapply(rsq_3.4$R.squared, rsq_3.4$Response, mean)
#    CV_C_R    CV_S_L    CV_S_R PHY_S2C_R 
#   0.98613   0.22031   0.99985   0.17204

################################################################################
# Examining species diversity impacts with general linear models (GLMs).
# Only all-species estiamtes were used in these analyses.
################################################################################

########
# Model 3.2A in Summary file 3
# raw_Model 1: Regional community CV in relation to regional community synchrony, 
# local community CV and gamma species richness.

model_1_PR_AS_SR = matrix(NA, ncol=3, nrow=1000)
model_1_SS_AS_SR = matrix(NA, ncol=4, nrow=1000)
model_1_PR_AS_SR_names = c("CV_C_R_v_PHY_C_L2R", "CV_C_R_v_CV_C_L", "CV_C_R_v_C_SR")
colnames(model_1_PR_AS_SR) =          model_1_PR_AS_SR_names
colnames(model_1_SS_AS_SR) = c("SSY", model_1_PR_AS_SR_names)
model_1_AS_SR_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    model_1 = lm(tempda$CV_C_R~tempda$PHY_C_L2R+tempda$CV_C_L+tempda$C_SR)
    model_1_PR_AS_SR[i, 1:3] = summary(model_1)[[4]][2:4, 1]
    model_1_SS_AS_SR[i, 1] = sum(anova(model_1)[2])
    model_1_SS_AS_SR[i, 2:4] =   anova(model_1)[2][1:3, ]
    model_1_AS_SR_AICc[i]    =    AICc(model_1)
}

cmodel_1 = cbind(apply(model_1_PR_AS_SR, 2, mean),
      apply(model_1_PR_AS_SR, 2, function(x) quantile(x, 0.1)),
      apply(model_1_PR_AS_SR, 2, function(x) quantile(x, 0.9)),
      apply(model_1_PR_AS_SR, 2, PRO_FUN))

smodel_1 = rep(NA, 3)
for (i in 2:4) {
    SSper = mean(model_1_SS_AS_SR[, i]
                     /model_1_SS_AS_SR[, 1])
    smodel_1[i-1] = SSper
    print(paste("SS", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

rmodel_1 = cbind(cmodel_1, smodel_1)
colnames(rmodel_1) = c("mean", "Q10", "Q90", "P-value", "SS")
rmodel_1
#                            mean         Q10        Q90 P-value          SS
# CV_C_R_v_PHY_C_L2R  0.585875594  0.35613966 0.83821130   0.000 0.417353718
# CV_C_R_v_CV_C_L     0.789323283  0.58022438 1.02726483   0.000 0.565224545
# CV_C_R_v_C_SR      -0.007285321 -0.07555468 0.05460755   0.447 0.002454448

# R-squared
mean(apply(as.matrix(model_1_SS_AS_SR[, 2:4]), 1, sum)/model_1_SS_AS_SR[, 1])
# 0.9850327

# AICc
mean(model_1_AS_SR_AICc)
# 6.309917

########
# Model 3.2B in Summary file 3
# raw_Model 2: Regional community CV in relation to regional community synchrony,
# local community CV and gamma effective species richness.

model_2_PR_AS_ER = matrix(NA, ncol=3, nrow=1000)
model_2_SS_AS_ER = matrix(NA, ncol=4, nrow=1000)
model_2_PR_AS_ER_names = c("CV_C_R_v_PHY_C_L2R", "CV_C_R_v_CV_C_L", "CV_C_R_v_C_ER")
colnames(model_2_PR_AS_ER) =          model_2_PR_AS_ER_names
colnames(model_2_SS_AS_ER) = c("SSY", model_2_PR_AS_ER_names)
model_2_AS_SR_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    model_2 = lm(tempda$CV_C_R~tempda$PHY_C_L2R+tempda$CV_C_L+tempda$C_ER)
    model_2_PR_AS_ER[i, 1:3] = summary(model_2)[[4]][2:4, 1]
    model_2_SS_AS_ER[i, 1] = sum(anova(model_2)[2])
    model_2_SS_AS_ER[i, 2:4] =   anova(model_2)[2][1:3, ]
    model_2_AS_SR_AICc[i]    =    AICc(model_2)
}

cmodel_2 = cbind(apply(model_2_PR_AS_ER, 2, mean),
      apply(model_2_PR_AS_ER, 2, function(x) quantile(x, 0.1)),
      apply(model_2_PR_AS_ER, 2, function(x) quantile(x, 0.9)),
      apply(model_2_PR_AS_ER, 2, PRO_FUN))

smodel_2 = rep(NA, 3)
for (i in 2:4) {
    SSper = mean(model_2_SS_AS_ER[, i]
                     /model_2_SS_AS_ER[, 1])
    smodel_2[i-1] = SSper
    print(paste("SS", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

rmodel_2 = cbind(cmodel_2, smodel_2)
colnames(rmodel_2) = c("mean", "Q10", "Q90", "P-value", "SS")
rmodel_2
#                            mean         Q10        Q90 P-value          SS
# CV_C_R_v_PHY_C_L2R  0.598678015  0.36465791 0.85299179   0.000 0.417353718
# CV_C_R_v_CV_C_L     0.789851273  0.58763840 1.02264333   0.000 0.565224545
# CV_C_R_v_C_ER      -0.004315291 -0.07142146 0.06599694   0.443 0.002643184

# R-squared
mean(apply(as.matrix(model_2_SS_AS_ER[, 2:4]), 1, sum)/model_2_SS_AS_ER[, 1])
# 0.9852214

# AICc
mean(model_2_AS_SR_AICc)
# 6.342045

########
# Model 3.2C in Summary file 3
# raw_Model 3: Rregional community CV in relation to regional community synchrony,
# local community CV and beta species richness.

model_3_PR_AS_SR = matrix(NA, ncol=3, nrow=1000)
model_3_SS_AS_SR = matrix(NA, ncol=4, nrow=1000)
model_3_PR_AS_SR_names = c("CV_C_R_v_PHY_C_L2R", "CV_C_R_v_CV_C_L", "CV_C_R_v_B_SR")
colnames(model_3_PR_AS_SR) =          model_3_PR_AS_SR_names
colnames(model_3_SS_AS_SR) = c("SSY", model_3_PR_AS_SR_names)
model_3_AS_SR_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    model_3 = lm(tempda$CV_C_R~tempda$PHY_C_L2R+tempda$CV_C_L+tempda$B_SR)
    model_3_PR_AS_SR[i, 1:3] = summary(model_3)[[4]][2:4, 1]
    model_3_SS_AS_SR[i, 1] = sum(anova(model_3)[2])
    model_3_SS_AS_SR[i, 2:4] =   anova(model_3)[2][1:3, ]
    model_3_AS_SR_AICc[i]    =    AICc(model_3)
}

cmodel_3 = cbind(apply(model_3_PR_AS_SR, 2, mean),
      apply(model_3_PR_AS_SR, 2, function(x) quantile(x, 0.1)),
      apply(model_3_PR_AS_SR, 2, function(x) quantile(x, 0.9)),
      apply(model_3_PR_AS_SR, 2, PRO_FUN))

smodel_3 = rep(NA, 3)
for (i in 2:4) {
    SSper = mean(model_3_SS_AS_SR[, i]
                     /model_3_SS_AS_SR[, 1])
    smodel_3[i-1] = SSper
    print(paste("SS", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

rmodel_3 = cbind(cmodel_3, smodel_3)
colnames(rmodel_3) = c("mean", "Q10", "Q90", "P-value", "SS")
rmodel_3
#                           mean         Q10        Q90 P-value          SS
# CV_C_R_v_PHY_C_L2R 0.588135391  0.35801828 0.84841544   0.000 0.417353718
# CV_C_R_v_CV_C_L    0.787803189  0.58439808 1.02832776   0.000 0.565224545
# CV_C_R_v_B_SR      0.004139634 -0.05724032 0.06675738   0.464 0.002128127

# R-squared
mean(apply(as.matrix(model_3_SS_AS_SR[, 2:4]), 1, sum)/model_3_SS_AS_SR[, 1])
# 0.9847064

# AICc
mean(model_3_AS_SR_AICc)
# 6.62514

########
# Model 3.2D in Summary file 3
# raw_Model 4: Regional community CV in relation to regional community synchrony,
# local community CV and beta effective species richness.

model_4_PR_AS_ER = matrix(NA, ncol=3, nrow=1000)
model_4_SS_AS_ER = matrix(NA, ncol=4, nrow=1000)
model_4_PR_AS_ER_names = c("CV_C_R_v_PHY_C_L2R", "CV_C_R_v_CV_C_LR", "CV_C_R_v_B_ER")
colnames(model_4_PR_AS_ER) =          model_4_PR_AS_ER_names
colnames(model_4_SS_AS_ER) = c("SSY", model_4_PR_AS_ER_names)
model_4_AS_SR_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    model_4 = lm(tempda$CV_C_R~tempda$PHY_C_L2R+tempda$CV_C_L+tempda$B_ER)
    model_4_PR_AS_ER[i, 1:3] = summary(model_4)[[4]][2:4, 1]
    model_4_SS_AS_ER[i, 1] = sum(anova(model_4)[2])
    model_4_SS_AS_ER[i, 2:4] =   anova(model_4)[2][1:3, ]
    model_4_AS_SR_AICc[i]    =    AICc(model_4)
}

cmodel_4 = cbind(apply(model_4_PR_AS_ER, 2, mean),
      apply(model_4_PR_AS_ER, 2, function(x) quantile(x, 0.1)),
      apply(model_4_PR_AS_ER, 2, function(x) quantile(x, 0.9)),
      apply(model_4_PR_AS_ER, 2, PRO_FUN))

smodel_4 = rep(NA, 3)
for (i in 2:4) {
    SSper = mean(model_4_SS_AS_ER[, i]
                     /model_4_SS_AS_ER[, 1])
    smodel_4[i-1] = SSper
    print(paste("SS", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

rmodel_4 = cbind(cmodel_4, smodel_4)
colnames(rmodel_4) = c("mean", "Q10", "Q90", "P-value", "SS")
rmodel_4
#                           mean        Q10       Q90 P-value          SS
# CV_C_R_v_PHY_C_L2R 0.593367152  0.3592173 0.8502553   0.000 0.417353718
# CV_C_R_v_CV_C_LR   0.791950403  0.5841273 1.0278224   0.000 0.565224545
# CV_C_R_v_B_ER      0.007530023 -0.0598661 0.0731606   0.417 0.002406032

# R-squared
mean(apply(as.matrix(model_4_SS_AS_ER[, 2:4]), 1, sum)/model_4_SS_AS_ER[, 1])
# 0.9849843

# AICc
mean(model_4_AS_SR_AICc)
# 6.446469

########
# Model 3.2E in Summary file 3
# raw_Model 5: Regional community CV in relation to local species synchrony,
# local population CV and gamma species richness.

model_5_PR_AS_SR = matrix(NA, ncol=3, nrow=1000)
model_5_SS_AS_SR = matrix(NA, ncol=4, nrow=1000)
model_5_PR_AS_SR_names = c("CV_C_R_v_PHY_S2C_L", "CV_C_R_v_CV_S_L", "CV_C_R_v_C_SR")
colnames(model_5_PR_AS_SR) =          model_5_PR_AS_SR_names
colnames(model_5_SS_AS_SR) = c("SSY", model_5_PR_AS_SR_names)
model_5_AS_SR_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    model_5 = lm(tempda$CV_C_R~tempda$PHY_S2C_L+tempda$CV_S_L+tempda$C_SR)
    model_5_PR_AS_SR[i, 1:3] = summary(model_5)[[4]][2:4, 1]
    model_5_SS_AS_SR[i, 1] = sum(anova(model_5)[2])
    model_5_SS_AS_SR[i, 2:4] =   anova(model_5)[2][1:3, ]
    model_5_AS_SR_AICc[i]    =    AICc(model_5)
}

cmodel_5 = cbind(apply(model_5_PR_AS_SR, 2, mean),
      apply(model_5_PR_AS_SR, 2, function(x) quantile(x, 0.1)),
      apply(model_5_PR_AS_SR, 2, function(x) quantile(x, 0.9)),
      apply(model_5_PR_AS_SR, 2, PRO_FUN))

smodel_5 = rep(NA, 3)
for (i in 2:4) {
    SSper = mean(model_5_SS_AS_SR[, i]
                     /model_5_SS_AS_SR[, 1])
    smodel_5[i-1] = SSper
    print(paste("SS", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

rmodel_5 = cbind(cmodel_5, smodel_5)
colnames(rmodel_5) = c("mean", "Q10", "Q90", "P-value", "SS")
rmodel_5
#                          mean        Q10       Q90 P-value         SS
# CV_C_R_v_PHY_S2C_L 0.49963121  0.2109689 0.7560941   0.014 0.33664073
# CV_C_R_v_CV_S_L    0.56821805  0.2610156 0.8266738   0.022 0.34535220
# CV_C_R_v_C_SR      0.01682536 -0.2301239 0.2692187   0.458 0.03765067

# R-squared
mean(apply(as.matrix(model_5_SS_AS_SR[, 2:4]), 1, sum)/model_5_SS_AS_SR[, 1])
# 0.7196436

# AICc
mean(model_5_AS_SR_AICc)
# 37.27581

########
# Model 3.2F in Summary file 3
# raw_Model 6: Regional community CV in relation to local species synchrony
# local population CV and gamma effective species richness.

model_6_PR_AS_ER = matrix(NA, ncol=3, nrow=1000)
model_6_SS_AS_ER = matrix(NA, ncol=4, nrow=1000)
model_6_PR_AS_ER_names = c("CV_C_R_v_PHY_S2C_L", "CV_C_R_v_CV_S_L", "CV_C_R_v_C_ER")
colnames(model_6_PR_AS_ER) =          model_6_PR_AS_ER_names
colnames(model_6_SS_AS_ER) = c("SSY", model_6_PR_AS_ER_names)
model_6_AS_SR_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    model_6 = lm(tempda$CV_C_R~tempda$PHY_S2C_L+tempda$CV_S_L+tempda$C_ER)
    model_6_PR_AS_ER[i, 1:3] = summary(model_6)[[4]][2:4, 1]
    model_6_SS_AS_ER[i, 1] = sum(anova(model_6)[2])
    model_6_SS_AS_ER[i, 2:4] =   anova(model_6)[2][1:3, ]
    model_6_AS_SR_AICc[i]    =    AICc(model_6)
}

cmodel_6 = cbind(apply(model_6_PR_AS_ER, 2, mean),
      apply(model_6_PR_AS_ER, 2, function(x) quantile(x, 0.1)),
      apply(model_6_PR_AS_ER, 2, function(x) quantile(x, 0.9)),
      apply(model_6_PR_AS_ER, 2, PRO_FUN))

smodel_6 = rep(NA, 3)
for (i in 2:4) {
    SSper = mean(model_6_SS_AS_ER[, i]
                     /model_6_SS_AS_ER[, 1])
    smodel_6[i-1] = SSper
    print(paste("SS", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

rmodel_6 = cbind(cmodel_6, smodel_6)
colnames(rmodel_6) = c("mean", "Q10", "Q90", "P-value", "SS")
rmodel_6
#                          mean        Q10       Q90 P-value         SS
# CV_C_R_v_PHY_S2C_L 0.50999263  0.1795082 0.8263493   0.035 0.33664073
# CV_C_R_v_CV_S_L    0.56372038  0.2155062 0.8668220   0.040 0.34535220
# CV_C_R_v_C_ER      0.02077401 -0.3409577 0.4014984   0.487 0.04112234

# R-squared
mean(apply(as.matrix(model_6_SS_AS_ER[, 2:4]), 1, sum)/model_6_SS_AS_ER[, 1])
# 0.7231153

# AICc
mean(model_6_AS_SR_AICc)
# 37.9682

########
# Model 3.2G in Summary file 3
# raw_Model 7: Regional community CV in relation to local species synchrony,
# local population CV and beta species richness.

model_7_PR_AS_SR = matrix(NA, ncol=3, nrow=1000)
model_7_SS_AS_SR = matrix(NA, ncol=4, nrow=1000)
model_7_PR_AS_SR_names = c("CV_C_R_v_PHY_S2C_L", "CV_C_R_v_CV_S_L", "CV_C_R_v_B_SR")
colnames(model_7_PR_AS_SR) =          model_7_PR_AS_SR_names
colnames(model_7_SS_AS_SR) = c("SSY", model_7_PR_AS_SR_names)
model_7_AS_SR_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    model_7 = lm(tempda$CV_C_R~tempda$PHY_S2C_L+tempda$CV_S_L+tempda$B_SR)
    model_7_PR_AS_SR[i, 1:3] = summary(model_7)[[4]][2:4, 1]
    model_7_SS_AS_SR[i, 1] = sum(anova(model_7)[2])
    model_7_SS_AS_SR[i, 2:4] =   anova(model_7)[2][1:3, ]
    model_7_AS_SR_AICc[i]    =    AICc(model_7)
}

cmodel_7 = cbind(apply(model_7_PR_AS_SR, 2, mean),
      apply(model_7_PR_AS_SR, 2, function(x) quantile(x, 0.1)),
      apply(model_7_PR_AS_SR, 2, function(x) quantile(x, 0.9)),
      apply(model_7_PR_AS_SR, 2, PRO_FUN))

smodel_7 = rep(NA, 3)
for (i in 2:4) {
    SSper = mean(model_7_SS_AS_SR[, i]
                     /model_7_SS_AS_SR[, 1])
    smodel_7[i-1] = SSper
    print(paste("SS", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

rmodel_7 = cbind(cmodel_7, smodel_7)
colnames(rmodel_7) = c("mean", "Q10", "Q90", "P-value", "SS")
rmodel_7
#                           mean        Q10       Q90 P-value         SS
# CV_C_R_v_PHY_S2C_L  0.50267988  0.2094294 0.7858354   0.023 0.33664073
# CV_C_R_v_CV_S_L     0.57414574  0.2713365 0.8357560   0.017 0.34535220
# CV_C_R_v_B_SR      -0.02126499 -0.2739631 0.2766569   0.441 0.03574156

# R-squared
mean(apply(as.matrix(model_7_SS_AS_SR[, 2:4]), 1, sum)/model_7_SS_AS_SR[, 1])
# 0.7177345

# AICc
mean(model_7_AS_SR_AICc)
# 37.28596

########
# Model 3.2H in Summary file 3
# raw_Model 8: Regional community CV in relation to local species synchrony,
# local population CV and beta effective species richness.

model_8_PR_AS_ER = matrix(NA, ncol=3, nrow=1000)
model_8_SS_AS_ER = matrix(NA, ncol=4, nrow=1000)
model_8_PR_AS_ER_names = c("CV_C_R_v_PHY_S2C_L", "CV_C_R_v_CV_S_L", "CV_C_R_v_B_ER")
colnames(model_8_PR_AS_ER) =          model_8_PR_AS_ER_names
colnames(model_8_SS_AS_ER) = c("SSY", model_8_PR_AS_ER_names)
model_8_AS_SR_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    model_8 = lm(tempda$CV_C_R~tempda$PHY_S2C_L+tempda$CV_S_L+tempda$B_ER)
    model_8_PR_AS_ER[i, 1:3] = summary(model_8)[[4]][2:4, 1]
    model_8_SS_AS_ER[i, 1] = sum(anova(model_8)[2])
    model_8_SS_AS_ER[i, 2:4] =   anova(model_8)[2][1:3, ]
    model_8_AS_SR_AICc[i]    =    AICc(model_8)
}

cmodel_8 = cbind(apply(model_8_PR_AS_ER, 2, mean),
      apply(model_8_PR_AS_ER, 2, function(x) quantile(x, 0.1)),
      apply(model_8_PR_AS_ER, 2, function(x) quantile(x, 0.9)),
      apply(model_8_PR_AS_ER, 2, PRO_FUN))

smodel_8 = rep(NA, 3)
for (i in 2:4) {
    SSper = mean(model_8_SS_AS_ER[, i]
                     /model_8_SS_AS_ER[, 1])
    smodel_8[i-1] = SSper
    print(paste("SS", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

rmodel_8 = cbind(cmodel_8, smodel_8)
colnames(rmodel_8) = c("mean", "Q10", "Q90", "P-value", "SS")
rmodel_8
#                         mean        Q10       Q90 P-value         SS
# CV_C_R_v_PHY_S2C_L 0.5095702  0.2169352 0.7853130   0.017 0.33664073
# CV_C_R_v_CV_S_L    0.5735725  0.2611540 0.8418292   0.018 0.34535220
# CV_C_R_v_B_ER      0.0337979 -0.2614803 0.3518784   0.449 0.04103286

# R-squared
mean(apply(as.matrix(model_8_SS_AS_ER[, 2:4]), 1, sum)/model_8_SS_AS_ER[, 1])
# 0.7230258

# AICc
mean(model_8_AS_SR_AICc)
# 37.06807

########
# Model 3.2I in Summary file 3
# raw_Model 9: Local community CV in relation to local species synchrony,
# local population CV and alpha species richness.

model_9_PR_AS_SR = matrix(NA, ncol=3, nrow=1000)
model_9_SS_AS_SR = matrix(NA, ncol=4, nrow=1000)
model_9_PR_AS_SR_names = c("CV_C_L_v_PHY_S2C_L", "CV_C_L_v_CV_S_L", "CV_C_L_v_A_SR")
colnames(model_9_PR_AS_SR) =          model_9_PR_AS_SR_names
colnames(model_9_SS_AS_SR) = c("SSY", model_9_PR_AS_SR_names)
model_9_AS_SR_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    model_9 = lm(tempda$CV_C_L~tempda$PHY_S2C_L+tempda$CV_S_L+tempda$A_SR)
    model_9_PR_AS_SR[i, 1:3] = summary(model_9)[[4]][2:4, 1]
    model_9_SS_AS_SR[i, 1] = sum(anova(model_9)[2])
    model_9_SS_AS_SR[i, 2:4] =   anova(model_9)[2][1:3, ]
    model_9_AS_SR_AICc[i]    =    AICc(model_9)
}

cmodel_9 = cbind(apply(model_9_PR_AS_SR, 2, mean),
      apply(model_9_PR_AS_SR, 2, function(x) quantile(x, 0.1)),
      apply(model_9_PR_AS_SR, 2, function(x) quantile(x, 0.9)),
      apply(model_9_PR_AS_SR, 2, PRO_FUN))

smodel_9 = rep(NA, 3)
for (i in 2:4) {
    SSper = mean(model_9_SS_AS_SR[, i]
                     /model_9_SS_AS_SR[, 1])
    smodel_9[i-1] = SSper
    print(paste("SS", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

rmodel_9 = cbind(cmodel_9, smodel_9)
colnames(rmodel_9) = c("mean", "Q10", "Q90", "P-value", "SS")
rmodel_9
#                           mean         Q10        Q90 P-value          SS
# CV_C_L_v_PHY_S2C_L 0.641925963  0.48999527 0.81212584   0.000 0.472714101
# CV_C_L_v_CV_S_L    0.735707243  0.58814599 0.89958914   0.000 0.518087700
# CV_C_L_v_A_SR      0.002786377 -0.04118557 0.04642831   0.454 0.001059731

# R-squared
mean(apply(as.matrix(model_9_SS_AS_SR[, 2:4]), 1, sum)/model_9_SS_AS_SR[, 1])
# 0.9918615

# AICc
mean(model_9_AS_SR_AICc)
# 2.543356

########
# Model 3.2J in Summary file 3
# raw_Model 10: Local community CV in relation to local species synchrony,
# local population CV and alpha effective species richness.

model_10_PR_AS_ER = matrix(NA, ncol=3, nrow=1000)
model_10_SS_AS_ER = matrix(NA, ncol=4, nrow=1000)
model_10_PR_AS_ER_names = c("CV_C_L_v_PHY_S2C_L", "CV_C_L_v_CV_S_L", "CV_C_L_v_A_ER")
colnames(model_10_PR_AS_ER) =          model_10_PR_AS_ER_names
colnames(model_10_SS_AS_ER) = c("SSY", model_10_PR_AS_ER_names)
model_10_AS_SR_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    model_10 = lm(tempda$CV_C_L~tempda$PHY_S2C_L+tempda$CV_S_L+tempda$A_ER)
    model_10_PR_AS_ER[i, 1:3] = summary(model_10)[[4]][2:4, 1]
    model_10_SS_AS_ER[i, 1] = sum(anova(model_10)[2])
    model_10_SS_AS_ER[i, 2:4] =   anova(model_10)[2][1:3, ]
    model_10_AS_SR_AICc[i]    =    AICc(model_10)
}

cmodel_10 = cbind(apply(model_10_PR_AS_ER, 2, mean),
      apply(model_10_PR_AS_ER, 2, function(x) quantile(x, 0.1)),
      apply(model_10_PR_AS_ER, 2, function(x) quantile(x, 0.9)),
      apply(model_10_PR_AS_ER, 2, PRO_FUN))

smodel_10 = rep(NA, 3)
for (i in 2:4) {
    SSper = mean(model_10_SS_AS_ER[, i]
                     /model_10_SS_AS_ER[, 1])
    smodel_10[i-1] = SSper
    print(paste("SS", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

rmodel_10 = cbind(cmodel_10, smodel_10)
colnames(rmodel_10) = c("mean", "Q10", "Q90", "P-value", "SS")
rmodel_10
#                           mean         Q10        Q90 P-value          SS
# CV_C_L_v_PHY_S2C_L  0.63219423  0.46914437 0.80729210   0.000 0.472714101
# CV_C_L_v_CV_S_L     0.74649320  0.59270175 0.90856278   0.000 0.518087700
# CV_C_L_v_A_ER      -0.01555482 -0.08458287 0.05244745   0.381 0.001398409

# R-squared
mean(apply(as.matrix(model_10_SS_AS_ER[, 2:4]), 1, sum)/model_10_SS_AS_ER[, 1])
# 0.9922002

# AICc
mean(model_10_AS_SR_AICc)
# 2.065069
