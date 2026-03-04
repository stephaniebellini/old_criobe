################################################################################
########                    Analysis_Path_Analysis                      ########
################################################################################

################################################################################
# Path analyses use to examine paths relating regional community CV to its hierarchical components and
# species diversity indices estimated with all and only dominant species as well as climatic factors
# with structural equantion models (SEMs) and general linear models (GLMs).
# These analyses considered only the 2-local-community scenario.
#
# These initial path analyses models were conducted based on correlation analyses (showed in Appendix 1-Figure 2-3)
# and were showed in Appendix 1-Figure 4-5.
#
# This R script contains all SEMs and GLMS used to analyze paths.
# The relevant results were summarized and showed in Summary file 2.
#
# The results of final path analyses models were showed in Figure 3.
################################################################################

rm(list=ls())
options(max.print=50000)
library(piecewiseSEM)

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
# Calculating mean values of all-species esitmates of temporal CVs and synchronies
# across ecological hierarchies.
################################################################################

avg_CV_S_L = mean(mcda$CV_S_L[mcda$PatchNum==2], na.rm=T); avg_CV_S_L
avg_PHY_S2C_L = mean(mcda$PHY_S2C_L[mcda$PatchNum==2], na.rm=T); avg_PHY_S2C_L
avg_CV_C_L = mean(mcda$CV_C_L[mcda$PatchNum==2], na.rm=T); avg_CV_C_L
avg_PHY_C_L2R = mean(mcda$PHY_C_L2R[mcda$PatchNum==2], na.rm=T); avg_PHY_C_L2R
avg_CV_C_R = mean(mcda$CV_C_R[mcda$PatchNum==2], na.rm=T); avg_CV_C_R

avg_PHY_S_L2R = mean(mcda$PHY_S_L2R[mcda$PatchNum==2], na.rm=T); avg_PHY_S_L2R
avg_CV_S_R = mean(mcda$CV_S_R[mcda$PatchNum==2], na.rm=T); avg_CV_S_R
avg_PHY_S2C_R = mean(mcda$PHY_S2C_R[mcda$PatchNum==2], na.rm=T); avg_PHY_S2C_R

avg_PHYP_L2R = mean(mcda$PHYP_L2R[mcda$PatchNum==2], na.rm=T); avg_PHYP_L2R
range(mcda$PHYP_L2R[mcda$PatchNum==2], na.rm=T)

################################################################################
# Analyzing paths with structual equation models (SEMs).
################################################################################

################################################################################
# Upscaling local population to regional community via local community: pathway I.
# The following analyses were conducted with using all-species measures.
################################################################################

#########
# Model 1A.1.1 in Summary file 2.
# raw_Model 2.1.1:
# Regional community CV in relation to local community CV and regional community synchrony.
# Local community CV in relation to local population CV, local species synchrony and precipiation.
# Local species synchrony in relation to alpha effective species richness and local precipiation variability.
# Local population CV in relation to alpha effective species richness and local temperature variability.

tab_2.1.1 = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.1.1 = psem(
        lm(CV_C_R   ~PHY_C_L2R+CV_C_L,     data=tempda),
        lm(CV_C_L   ~PHY_S2C_L+CV_S_L+MGP, data=tempda),
        lm(PHY_S2C_L~A_ER     +CVP_L,      data=tempda),
        lm(CV_S_L   ~A_ER     +CVT_L,      data=tempda)
    )
    
    tab_2.1.1.t = summary(m2.1.1, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.1.1.t$AICc = AIC(m2.1.1, aicc=T)
    tab_2.1.1.t$FC = summary(m2.1.1, .progressBar=F)[[4]][[1]]
    tab_2.1.1.t$DF = summary(m2.1.1, .progressBar=F)[[4]][[2]]
    
    tab_2.1.1.t$label = paste0("m", i)
    
    ########
    
    tab_2.1.1 = rbind(tab_2.1.1, tab_2.1.1.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.1.1$Std.Estimate, list(tab_2.1.1$Response, tab_2.1.1$Predictor), mean, na.rm=T)
#                 A_ER    CV_C_L    CV_S_L     CVP_L     CVT_L       MGP PHY_C_L2R PHY_S2C_L
# CV_C_L            NA        NA 0.7418499        NA        NA 0.0192569        NA 0.6455519
# CV_C_R            NA 0.7916057        NA        NA        NA        NA 0.5886778        NA
# CV_S_L     0.3022730        NA        NA        NA 0.2514403        NA        NA        NA
# PHY_S2C_L -0.5703786        NA        NA 0.4955688        NA        NA        NA        NA

tapply(tab_2.1.1$Std.Estimate, list(tab_2.1.1$Response, tab_2.1.1$Predictor), function(x)quantile(x, 0.1))
#               A_ER  CV_C_L  CV_S_L   CVP_L   CVT_L      MGP PHY_C_L2R PHY_S2C_L
# CV_C_L          NA      NA 0.58477      NA      NA -0.03444        NA   0.48757
# CV_C_R          NA 0.59395      NA      NA      NA       NA   0.35986        NA
# CV_S_L    -0.11303      NA      NA      NA -0.1246       NA        NA        NA
# PHY_S2C_L -0.80305      NA      NA 0.19866      NA       NA        NA        NA

tapply(tab_2.1.1$Std.Estimate, list(tab_2.1.1$Response, tab_2.1.1$Predictor), function(x)quantile(x, 0.9))
#               A_ER CV_C_L  CV_S_L   CVP_L   CVT_L     MGP PHY_C_L2R PHY_S2C_L
# CV_C_L          NA     NA 0.90894      NA      NA 0.06868        NA   0.81678
# CV_C_R          NA 1.0264      NA      NA      NA      NA   0.84291        NA
# CV_S_L     0.69683     NA      NA      NA 0.61859      NA        NA        NA
# PHY_S2C_L -0.29375     NA      NA 0.76931      NA      NA        NA        NA

# p value
tapply(tab_2.1.1$Std.Estimate, list(tab_2.1.1$Response, tab_2.1.1$Predictor), PRO_FUN)
#            A_ER CV_C_L CV_S_L CVP_L CVT_L   MGP PHY_C_L2R PHY_S2C_L
# CV_C_L       NA     NA      0    NA    NA 0.295        NA         0
# CV_C_R       NA      0     NA    NA    NA    NA         0        NA
# CV_S_L    0.166     NA     NA    NA 0.176    NA        NA        NA
# PHY_S2C_L 0.008     NA     NA 0.023    NA    NA        NA        NA

# Fisher's C
tapply(tab_2.1.1$FC,           list(tab_2.1.1$Response, tab_2.1.1$Predictor), mean)
# 37.225

# DF
tapply(tab_2.1.1$DF,           list(tab_2.1.1$Response, tab_2.1.1$Predictor), mean)
# 34

# AICc
tapply(tab_2.1.1$AICc,         list(tab_2.1.1$Response, tab_2.1.1$Predictor), mean)
# -89.0317

# test
pchisq(37.23, 34, lower.tail=F)
# 0.3226

#########
# Model 1A.1.2a in Summary file 2.
# raw_Model 2.1.1.a:
# Regional community CV in relation to local community CV and regional community synchrony.
# Local community CV in relation to local population CV and local species synchrony.
# Local species synchrony in relation to alpha effective species richness and local precipiation variability.
# Local population CV in relation to alpha effective species richness and local temperature variability.

tab_2.1.1.a = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.1.1.a = psem(
        lm(CV_C_R   ~PHY_C_L2R+CV_C_L,     data=tempda),
        lm(CV_C_L   ~PHY_S2C_L+CV_S_L,     data=tempda),
        formula(MGP~1, data=tempda),
        lm(PHY_S2C_L~A_ER     +CVP_L,      data=tempda),
        lm(CV_S_L   ~A_ER     +CVT_L,      data=tempda)
    )
    
    tab_2.1.1.a.t = summary(m2.1.1.a, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.1.1.a.t$AICc = AIC(m2.1.1.a, aicc=T)
    tab_2.1.1.a.t$FC = summary(m2.1.1.a, .progressBar=F)[[4]][[1]]
    tab_2.1.1.a.t$DF = summary(m2.1.1.a, .progressBar=F)[[4]][[2]]
    
    tab_2.1.1.a.t$label = paste0("m", i)
    
    ########
    
    tab_2.1.1.a = rbind(tab_2.1.1.a, tab_2.1.1.a.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.1.1.a$Std.Estimate, list(tab_2.1.1.a$Response, tab_2.1.1.a$Predictor), mean, na.rm=T)
#                 A_ER    CV_C_L  CV_S_L     CVP_L     CVT_L PHY_C_L2R PHY_S2C_L
# CV_C_L            NA        NA 0.73802        NA        NA        NA  0.641809
# CV_C_R            NA 0.7916057      NA        NA        NA 0.5886778        NA
# CV_S_L     0.3022730        NA      NA        NA 0.2514403        NA        NA
# PHY_S2C_L -0.5703786        NA      NA 0.4955688        NA        NA        NA

tapply(tab_2.1.1.a$Std.Estimate, list(tab_2.1.1.a$Response, tab_2.1.1.a$Predictor), function(x)quantile(x, 0.1))
#               A_ER  CV_C_L  CV_S_L   CVP_L   CVT_L PHY_C_L2R PHY_S2C_L
# CV_C_L          NA      NA 0.59057      NA      NA        NA   0.48764
# CV_C_R          NA 0.59395      NA      NA      NA   0.35986        NA
# CV_S_L    -0.11303      NA      NA      NA -0.1246        NA        NA
# PHY_S2C_L -0.80305      NA      NA 0.19866      NA        NA        NA

tapply(tab_2.1.1.a$Std.Estimate, list(tab_2.1.1.a$Response, tab_2.1.1.a$Predictor), function(x)quantile(x, 0.9))
#               A_ER CV_C_L  CV_S_L   CVP_L   CVT_L PHY_C_L2R PHY_S2C_L
# CV_C_L          NA     NA 0.90125      NA      NA        NA   0.80983
# CV_C_R          NA 1.0264      NA      NA      NA   0.84291        NA
# CV_S_L     0.69683     NA      NA      NA 0.61859        NA        NA
# PHY_S2C_L -0.29375     NA      NA 0.76931      NA        NA        NA

# p value
tapply(tab_2.1.1.a$Std.Estimate, list(tab_2.1.1.a$Response, tab_2.1.1.a$Predictor), PRO_FUN)
#            A_ER CV_C_L CV_S_L CVP_L CVT_L PHY_C_L2R PHY_S2C_L
# CV_C_L       NA     NA      0    NA    NA        NA         0
# CV_C_R       NA      0     NA    NA    NA         0        NA
# CV_S_L    0.166     NA     NA    NA 0.176        NA        NA
# PHY_S2C_L 0.008     NA     NA 0.023    NA        NA        NA

# Fisher's C
tapply(tab_2.1.1.a$FC,           list(tab_2.1.1.a$Response, tab_2.1.1.a$Predictor), mean)
# 38.936

# DF
tapply(tab_2.1.1.a$DF,           list(tab_2.1.1.a$Response, tab_2.1.1.a$Predictor), mean)
# 36

# AICc
tapply(tab_2.1.1.a$AICc,         list(tab_2.1.1.a$Response, tab_2.1.1.a$Predictor), mean)
# -101.337

# delta_AICc 
(-101.337 - -89.0317)
# -12.3053

# test
pchisq(38.94, 36, lower.tail=F)
# 0.3388

#########
# Model 1A.1.2b in Summary file 2.
# raw_Model 2.1.1.b:
# Regional community CV in relation to local community CV and regional community synchrony.
# Local community CV in relation to local population CV, local species synchrony and precipiation.
# Local species synchrony in relation to alpha effective species richness and local precipiation variability.
# Local population CV in relation to local temperature variability.

tab_2.1.1.b = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.1.1.b = psem(
        lm(CV_C_R   ~PHY_C_L2R+CV_C_L,     data=tempda),
        lm(CV_C_L   ~PHY_S2C_L+CV_S_L+MGP, data=tempda),
        lm(PHY_S2C_L~A_ER     +CVP_L,      data=tempda),
        lm(CV_S_L   ~CVT_L,      data=tempda)
    )
    
    tab_2.1.1.b.t = summary(m2.1.1.b, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.1.1.b.t$AICc = AIC(m2.1.1.b, aicc=T)
    tab_2.1.1.b.t$FC = summary(m2.1.1.b, .progressBar=F)[[4]][[1]]
    tab_2.1.1.b.t$DF = summary(m2.1.1.b, .progressBar=F)[[4]][[2]]
    
    tab_2.1.1.b.t$label = paste0("m", i)
    
    ########
    
    tab_2.1.1.b = rbind(tab_2.1.1.b, tab_2.1.1.b.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.1.1.b$Std.Estimate, list(tab_2.1.1.b$Response, tab_2.1.1.b$Predictor), mean, na.rm=T)
#                 A_ER    CV_C_L    CV_S_L     CVP_L     CVT_L       MGP PHY_C_L2R PHY_S2C_L
# CV_C_L            NA        NA 0.7418499        NA        NA 0.0192569        NA 0.6455519
# CV_C_R            NA 0.7916057        NA        NA        NA        NA 0.5886778        NA
# CV_S_L            NA        NA        NA        NA 0.3480121        NA        NA        NA
# PHY_S2C_L -0.5703786        NA        NA 0.4955688        NA        NA        NA        NA

tapply(tab_2.1.1.b$Std.Estimate, list(tab_2.1.1.b$Response, tab_2.1.1.b$Predictor), function(x)quantile(x, 0.1))
#               A_ER  CV_C_L  CV_S_L   CVP_L   CVT_L      MGP PHY_C_L2R PHY_S2C_L
# CV_C_L          NA      NA 0.58477      NA      NA -0.03444        NA   0.48757
# CV_C_R          NA 0.59395      NA      NA      NA       NA   0.35986        NA
# CV_S_L          NA      NA      NA      NA 0.04073       NA        NA        NA
# PHY_S2C_L -0.80305      NA      NA 0.19866      NA       NA        NA        NA

tapply(tab_2.1.1.b$Std.Estimate, list(tab_2.1.1.b$Response, tab_2.1.1.b$Predictor), function(x)quantile(x, 0.9))
#               A_ER CV_C_L  CV_S_L   CVP_L   CVT_L     MGP PHY_C_L2R PHY_S2C_L
# CV_C_L          NA     NA 0.90894      NA      NA 0.06868        NA   0.81678
# CV_C_R          NA 1.0264      NA      NA      NA      NA   0.84291        NA
# CV_S_L          NA     NA      NA      NA 0.63683      NA        NA        NA
# PHY_S2C_L -0.29375     NA      NA 0.76931      NA      NA        NA        NA

# p value
tapply(tab_2.1.1.b$Std.Estimate, list(tab_2.1.1.b$Response, tab_2.1.1.b$Predictor), PRO_FUN)
#            A_ER CV_C_L CV_S_L CVP_L CVT_L   MGP PHY_C_L2R PHY_S2C_L
# CV_C_L       NA     NA      0    NA    NA 0.295        NA         0
# CV_C_R       NA      0     NA    NA    NA    NA         0        NA
# CV_S_L       NA     NA     NA    NA 0.083    NA        NA        NA
# PHY_S2C_L 0.008     NA     NA 0.023    NA    NA        NA        NA

# Fisher's C
tapply(tab_2.1.1.b$FC,           list(tab_2.1.1.b$Response, tab_2.1.1.b$Predictor), mean)
# 38.5756

# DF
tapply(tab_2.1.1.b$DF,           list(tab_2.1.1.b$Response, tab_2.1.1.b$Predictor), mean)
# 36

# AICc
tapply(tab_2.1.1.b$AICc,         list(tab_2.1.1.b$Response, tab_2.1.1.b$Predictor), mean)
# -100.822

# delta_AICc 
(-100.822 - -89.0317)
# -11.7903

# test
pchisq(38.58, 36, lower.tail=F)
# 0.3537

#########
# Model 1A.1.2c in Summary file 2.
# raw_Model 2.1.1.c:
# Regional community CV in relation to local community CV and regional community synchrony.
# Local community CV in relation to local population CV, local species synchrony and precipiation.
# Local species synchrony in relation to alpha effective species richness and local precipiation variability.
# Local population CV in relation to alpha effective species richness.

tab_2.1.1.c = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.1.1.c = psem(
        lm(CV_C_R   ~PHY_C_L2R+CV_C_L,     data=tempda),
        lm(CV_C_L   ~PHY_S2C_L+CV_S_L+MGP, data=tempda),
        lm(PHY_S2C_L~A_ER     +CVP_L,      data=tempda),
        lm(CV_S_L   ~A_ER,                 data=tempda),
        formula(CVT_L~1,                   data=tempda)
    )
    
    tab_2.1.1.c.t = summary(m2.1.1.c, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.1.1.c.t$AICc = AIC(m2.1.1.c, aicc=T)
    tab_2.1.1.c.t$FC = summary(m2.1.1.c, .progressBar=F)[[4]][[1]]
    tab_2.1.1.c.t$DF = summary(m2.1.1.c, .progressBar=F)[[4]][[2]]
    
    tab_2.1.1.c.t$label = paste0("m", i)
    
    ########
    
    tab_2.1.1.c = rbind(tab_2.1.1.c, tab_2.1.1.c.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.1.1.c$Std.Estimate, list(tab_2.1.1.c$Response, tab_2.1.1.c$Predictor), mean, na.rm=T)
#                 A_ER    CV_C_L    CV_S_L     CVP_L       MGP PHY_C_L2R PHY_S2C_L
# CV_C_L            NA        NA 0.7418499        NA 0.0192569        NA 0.6455519
# CV_C_R            NA 0.7916057        NA        NA        NA 0.5886778        NA
# CV_S_L     0.4060100        NA        NA        NA        NA        NA        NA
# PHY_S2C_L -0.5703786        NA        NA 0.4955688        NA        NA        NA

tapply(tab_2.1.1.c$Std.Estimate, list(tab_2.1.1.c$Response, tab_2.1.1.c$Predictor), function(x)quantile(x, 0.1))
#               A_ER  CV_C_L  CV_S_L   CVP_L      MGP PHY_C_L2R PHY_S2C_L
# CV_C_L          NA      NA 0.58477      NA -0.03444        NA   0.48757
# CV_C_R          NA 0.59395      NA      NA       NA   0.35986        NA
# CV_S_L     0.10546      NA      NA      NA       NA        NA        NA
# PHY_S2C_L -0.80305      NA      NA 0.19866       NA        NA        NA

tapply(tab_2.1.1.c$Std.Estimate, list(tab_2.1.1.c$Response, tab_2.1.1.c$Predictor), function(x)quantile(x, 0.9))
#               A_ER CV_C_L  CV_S_L   CVP_L     MGP PHY_C_L2R PHY_S2C_L
# CV_C_L          NA     NA 0.90894      NA 0.06868        NA   0.81678
# CV_C_R          NA 1.0264      NA      NA      NA   0.84291        NA
# CV_S_L     0.71443     NA      NA      NA      NA        NA        NA
# PHY_S2C_L -0.29375     NA      NA 0.76931      NA        NA        NA

# p value
tapply(tab_2.1.1.c$Std.Estimate, list(tab_2.1.1.c$Response, tab_2.1.1.c$Predictor), PRO_FUN)
#            A_ER CV_C_L CV_S_L CVP_L   MGP PHY_C_L2R PHY_S2C_L
# CV_C_L       NA     NA      0    NA 0.295        NA         0
# CV_C_R       NA      0     NA    NA    NA         0        NA
# CV_S_L    0.050     NA     NA    NA    NA        NA        NA
# PHY_S2C_L 0.008     NA     NA 0.023    NA        NA        NA

# Fisher's C
tapply(tab_2.1.1.c$FC,           list(tab_2.1.1.c$Response, tab_2.1.1.c$Predictor), mean)
# 39.9344

# DF
tapply(tab_2.1.1.c$DF,           list(tab_2.1.1.c$Response, tab_2.1.1.c$Predictor), mean)
# 36

# AICc
tapply(tab_2.1.1.c$AICc,         list(tab_2.1.1.c$Response, tab_2.1.1.c$Predictor), mean)
# -102.7635

# delta_AICc 
(-102.7635 - -89.0317)
# -13.7318

# test
pchisq(39.93, 36, lower.tail=F)
# 0.2997

########
# Model 1A.1.3a in Summary file 2.
# raw_Model 2.1.2.a:
# Regional community CV in relation to local community CV and regional community synchrony.
# Local community CV in relation to local population CV and local species synchrony.
# Local species synchrony in relation to alpha effective species richness and local precipiation variability.
# Local population CV in relation to local temperature variability.

tab_2.1.2.a = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.1.2.a = psem(
        lm(CV_C_R   ~PHY_C_L2R+CV_C_L,     data=tempda),
        lm(CV_C_L   ~PHY_S2C_L+CV_S_L,     data=tempda),
        formula(MGP~1,                     data=tempda),
        lm(PHY_S2C_L~A_ER     +CVP_L,      data=tempda),
        lm(CV_S_L   ~CVT_L,                data=tempda)
    )
    
    tab_2.1.2.a.t = summary(m2.1.2.a, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.1.2.a.t$AICc = AIC(m2.1.2.a, aicc=T)
    tab_2.1.2.a.t$FC = summary(m2.1.2.a, .progressBar=F)[[4]][[1]]
    tab_2.1.2.a.t$DF = summary(m2.1.2.a, .progressBar=F)[[4]][[2]]
    
    tab_2.1.2.a.t$label = paste0("m", i)
    
    ########
    
    tab_2.1.2.a = rbind(tab_2.1.2.a, tab_2.1.2.a.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.1.2.a$Std.Estimate, list(tab_2.1.2.a$Response, tab_2.1.2.a$Predictor), mean, na.rm=T)
#                 A_ER    CV_C_L  CV_S_L     CVP_L     CVT_L PHY_C_L2R PHY_S2C_L
# CV_C_L            NA        NA 0.73802        NA        NA        NA  0.641809
# CV_C_R            NA 0.7916057      NA        NA        NA 0.5886778        NA
# CV_S_L            NA        NA      NA        NA 0.3480121        NA        NA
# PHY_S2C_L -0.5703786        NA      NA 0.4955688        NA        NA        NA

tapply(tab_2.1.2.a$Std.Estimate, list(tab_2.1.2.a$Response, tab_2.1.2.a$Predictor), function(x)quantile(x, 0.1))
#               A_ER  CV_C_L  CV_S_L   CVP_L   CVT_L PHY_C_L2R PHY_S2C_L
# CV_C_L          NA      NA 0.59057      NA      NA        NA   0.48764
# CV_C_R          NA 0.59395      NA      NA      NA   0.35986        NA
# CV_S_L          NA      NA      NA      NA 0.04073        NA        NA
# PHY_S2C_L -0.80305      NA      NA 0.19866      NA        NA        NA

tapply(tab_2.1.2.a$Std.Estimate, list(tab_2.1.2.a$Response, tab_2.1.2.a$Predictor), function(x)quantile(x, 0.9))
#               A_ER CV_C_L  CV_S_L   CVP_L   CVT_L PHY_C_L2R PHY_S2C_L
# CV_C_L          NA     NA 0.90125      NA      NA        NA   0.80983
# CV_C_R          NA 1.0264      NA      NA      NA   0.84291        NA
# CV_S_L          NA     NA      NA      NA 0.63683        NA        NA
# PHY_S2C_L -0.29375     NA      NA 0.76931      NA        NA        NA

# p value
tapply(tab_2.1.2.a$Std.Estimate, list(tab_2.1.2.a$Response, tab_2.1.2.a$Predictor), PRO_FUN)
#            A_ER CV_C_L CV_S_L CVP_L CVT_L PHY_C_L2R PHY_S2C_L
# CV_C_L       NA     NA      0    NA    NA        NA         0
# CV_C_R       NA      0     NA    NA    NA         0        NA
# CV_S_L       NA     NA     NA    NA 0.083        NA        NA
# PHY_S2C_L 0.008     NA     NA 0.023    NA        NA        NA

# Fisher's C
tapply(tab_2.1.2.a$FC,           list(tab_2.1.2.a$Response, tab_2.1.2.a$Predictor), mean)
# 40.286

# DF
tapply(tab_2.1.2.a$DF,           list(tab_2.1.2.a$Response, tab_2.1.2.a$Predictor), mean)
# 38

# AICc
tapply(tab_2.1.2.a$AICc,         list(tab_2.1.2.a$Response, tab_2.1.2.a$Predictor), mean)
# -117.144

# delta_AICc 
(-117.144 - -89.0317)
# -28.1123

# test
pchisq(40.29, 38, lower.tail=F)
# 0.3693

########
# Model 1A.1.3b in Summary file 2.
# raw_Model 2.1.2.b:
# Regional community CV in relation to local community CV and regional community synchrony.
# Local community CV in relation to local population CV and local species synchrony.
# Local species synchrony in relation to alpha effective species richness and local precipiation variability.
# Local population CV in relation to alpha effective species richness.

tab_2.1.2.b = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.1.2.b = psem(
        lm(CV_C_R   ~PHY_C_L2R+CV_C_L,     data=tempda),
        lm(CV_C_L   ~PHY_S2C_L+CV_S_L,     data=tempda),
        formula(MGP~1,                     data=tempda),
        lm(PHY_S2C_L~A_ER     +CVP_L,      data=tempda),
        lm(CV_S_L   ~A_ER,                 data=tempda),
        formula(CVT_L~1,                   data=tempda)
    )
    
    tab_2.1.2.b.t = summary(m2.1.2.b, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.1.2.b.t$AICc = AIC(m2.1.2.b, aicc=T)
    tab_2.1.2.b.t$FC = summary(m2.1.2.b, .progressBar=F)[[4]][[1]]
    tab_2.1.2.b.t$DF = summary(m2.1.2.b, .progressBar=F)[[4]][[2]]
    
    tab_2.1.2.b.t$label = paste0("m", i)
    
    ########
    
    tab_2.1.2.b = rbind(tab_2.1.2.b, tab_2.1.2.b.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.1.2.b$Std.Estimate, list(tab_2.1.2.b$Response, tab_2.1.2.b$Predictor), mean, na.rm=T)
#                 A_ER    CV_C_L  CV_S_L     CVP_L PHY_C_L2R PHY_S2C_L
# CV_C_L            NA        NA 0.73802        NA        NA  0.641809
# CV_C_R            NA 0.7916057      NA        NA 0.5886778        NA
# CV_S_L     0.4060100        NA      NA        NA        NA        NA
# PHY_S2C_L -0.5703786        NA      NA 0.4955688        NA        NA

tapply(tab_2.1.2.b$Std.Estimate, list(tab_2.1.2.b$Response, tab_2.1.2.b$Predictor), function(x)quantile(x, 0.1))
#               A_ER  CV_C_L  CV_S_L   CVP_L PHY_C_L2R PHY_S2C_L
# CV_C_L          NA      NA 0.59057      NA        NA   0.48764
# CV_C_R          NA 0.59395      NA      NA   0.35986        NA
# CV_S_L     0.10546      NA      NA      NA        NA        NA
# PHY_S2C_L -0.80305      NA      NA 0.19866        NA        NA

tapply(tab_2.1.2.b$Std.Estimate, list(tab_2.1.2.b$Response, tab_2.1.2.b$Predictor), function(x)quantile(x, 0.9))
#               A_ER CV_C_L  CV_S_L   CVP_L PHY_C_L2R PHY_S2C_L
# CV_C_L          NA     NA 0.90125      NA        NA   0.80983
# CV_C_R          NA 1.0264      NA      NA   0.84291        NA
# CV_S_L     0.71443     NA      NA      NA        NA        NA
# PHY_S2C_L -0.29375     NA      NA 0.76931        NA        NA

# p value
tapply(tab_2.1.2.b$Std.Estimate, list(tab_2.1.2.b$Response, tab_2.1.2.b$Predictor), PRO_FUN)
#            A_ER CV_C_L CV_S_L CVP_L PHY_C_L2R PHY_S2C_L
# CV_C_L       NA     NA      0    NA        NA         0
# CV_C_R       NA      0     NA    NA         0        NA
# CV_S_L    0.050     NA     NA    NA        NA        NA
# PHY_S2C_L 0.008     NA     NA 0.023        NA        NA

# Fisher's C
tapply(tab_2.1.2.b$FC,           list(tab_2.1.2.b$Response, tab_2.1.2.b$Predictor), mean)
# 41.645

# DF
tapply(tab_2.1.2.b$DF,           list(tab_2.1.2.b$Response, tab_2.1.2.b$Predictor), mean)
# 38

# AICc
tapply(tab_2.1.2.b$AICc,         list(tab_2.1.2.b$Response, tab_2.1.2.b$Predictor), mean)
# -119.408

# delta_AICc 
(-119.408 - -89.0317)
# -30.3763

# test
pchisq(41.65, 38, lower.tail=F)
# 0.3149

########
# Model 1A.1.4a in Summary file 2.
# raw_Model 2.1.3.a:
# Regional community CV in relation to local community CV and regional community synchrony.
# Local community CV in relation to local population CV and local species synchrony.
# Local species synchrony in relation to alpha effective species richness and local precipiation variability.
# Local population CV in relation to local temperature variability.

tab_2.1.3.a = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.1.3.a = psem(
        lm(CV_C_R   ~PHY_C_L2R+CV_C_L,     data=tempda),
        lm(CV_C_L   ~PHY_S2C_L+CV_S_L,     data=tempda),
        lm(PHY_S2C_L~A_ER     +CVP_L,      data=tempda),
        lm(CV_S_L   ~CVT_L,                data=tempda)
    )
    
    tab_2.1.3.a.t = summary(m2.1.3.a, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.1.3.a.t$AICc = AIC(m2.1.3.a, aicc=T)
    tab_2.1.3.a.t$FC = summary(m2.1.3.a, .progressBar=F)[[4]][[1]]
    tab_2.1.3.a.t$DF = summary(m2.1.3.a, .progressBar=F)[[4]][[2]]
    
    tab_2.1.3.a.t$label = paste0("m", i)
    
    ########
    
    tab_2.1.3.a = rbind(tab_2.1.3.a, tab_2.1.3.a.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.1.3.a$Std.Estimate, list(tab_2.1.3.a$Response, tab_2.1.3.a$Predictor), mean, na.rm=T)
#                 A_ER    CV_C_L  CV_S_L     CVP_L     CVT_L PHY_C_L2R PHY_S2C_L
# CV_C_L            NA        NA 0.73802        NA        NA        NA  0.641809
# CV_C_R            NA 0.7916057      NA        NA        NA 0.5886778        NA
# CV_S_L            NA        NA      NA        NA 0.3480121        NA        NA
# PHY_S2C_L -0.5703786        NA      NA 0.4955688        NA        NA        NA

tapply(tab_2.1.3.a$Std.Estimate, list(tab_2.1.3.a$Response, tab_2.1.3.a$Predictor), function(x)quantile(x, 0.1))
#               A_ER  CV_C_L  CV_S_L   CVP_L   CVT_L PHY_C_L2R PHY_S2C_L
# CV_C_L          NA      NA 0.59057      NA      NA        NA   0.48764
# CV_C_R          NA 0.59395      NA      NA      NA   0.35986        NA
# CV_S_L          NA      NA      NA      NA 0.04073        NA        NA
# PHY_S2C_L -0.80305      NA      NA 0.19866      NA        NA        NA

tapply(tab_2.1.3.a$Std.Estimate, list(tab_2.1.3.a$Response, tab_2.1.3.a$Predictor), function(x)quantile(x, 0.9))
#               A_ER CV_C_L  CV_S_L   CVP_L   CVT_L PHY_C_L2R PHY_S2C_L
# CV_C_L          NA     NA 0.90125      NA      NA        NA   0.80983
# CV_C_R          NA 1.0264      NA      NA      NA   0.84291        NA
# CV_S_L          NA     NA      NA      NA 0.63683        NA        NA
# PHY_S2C_L -0.29375     NA      NA 0.76931      NA        NA        NA

# p value
tapply(tab_2.1.3.a$Std.Estimate, list(tab_2.1.3.a$Response, tab_2.1.3.a$Predictor), PRO_FUN)
#            A_ER CV_C_L CV_S_L CVP_L CVT_L PHY_C_L2R PHY_S2C_L
# CV_C_L       NA     NA      0    NA    NA        NA         0
# CV_C_R       NA      0     NA    NA    NA         0        NA
# CV_S_L       NA     NA     NA    NA 0.083        NA        NA
# PHY_S2C_L 0.008     NA     NA 0.023    NA        NA        NA

# Fisher's C
tapply(tab_2.1.3.a$FC,           list(tab_2.1.3.a$Response, tab_2.1.3.a$Predictor), mean)
# 31.165

# DF
tapply(tab_2.1.3.a$DF,           list(tab_2.1.3.a$Response, tab_2.1.3.a$Predictor), mean)
# 30

# AICc
tapply(tab_2.1.3.a$AICc,         list(tab_2.1.3.a$Response, tab_2.1.3.a$Predictor), mean)
# -101.942

# test
pchisq(31.17, 30, lower.tail=F)
# 0.4071

########
# Model 1A.1.4b in Summary file 2.
# raw_Model 2.1.3.b:
# Regional community CV in relation to local community CV and regional community synchrony.
# Local community CV in relation to local population CV and local species synchrony.
# Local species synchrony in relation to alpha effective species richness and local precipiation variability.
# Local population CV in relation to alpha effective species richness.

tab_2.1.3.b = NULL
rsq_2.1.3.b = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.1.3.b = psem(
        lm(CV_C_R   ~PHY_C_L2R+CV_C_L,     data=tempda),
        lm(CV_C_L   ~PHY_S2C_L+CV_S_L,     data=tempda),
        lm(PHY_S2C_L~A_ER     +CVP_L,      data=tempda),
        lm(CV_S_L   ~A_ER,                 data=tempda)
    )

    rsq_2.1.3.b.t = summary(m2.1.3.b, .progressBar=F)[[7]][, c(1, 5)]
    rsq_2.1.3.b = rbind(rsq_2.1.3.b, rsq_2.1.3.b.t)
    
    tab_2.1.3.b.t = summary(m2.1.3.b, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.1.3.b.t$AICc = AIC(m2.1.3.b, aicc=T)
    tab_2.1.3.b.t$FC = summary(m2.1.3.b, .progressBar=F)[[4]][[1]]
    tab_2.1.3.b.t$DF = summary(m2.1.3.b, .progressBar=F)[[4]][[2]]
    
    tab_2.1.3.b.t$label = paste0("m", i)
    
    ########
    
    tab_2.1.3.b = rbind(tab_2.1.3.b, tab_2.1.3.b.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.1.3.b$Std.Estimate, list(tab_2.1.3.b$Response, tab_2.1.3.b$Predictor), mean, na.rm=T)
#                 A_ER    CV_C_L  CV_S_L     CVP_L PHY_C_L2R PHY_S2C_L
# CV_C_L            NA        NA 0.73802        NA        NA  0.641809
# CV_C_R            NA 0.7916057      NA        NA 0.5886778        NA
# CV_S_L     0.4060100        NA      NA        NA        NA        NA
# PHY_S2C_L -0.5703786        NA      NA 0.4955688        NA        NA

tapply(tab_2.1.3.b$Std.Estimate, list(tab_2.1.3.b$Response, tab_2.1.3.b$Predictor), function(x)quantile(x, 0.1))
#               A_ER  CV_C_L  CV_S_L   CVP_L PHY_C_L2R PHY_S2C_L
# CV_C_L          NA      NA 0.59057      NA        NA   0.48764
# CV_C_R          NA 0.59395      NA      NA   0.35986        NA
# CV_S_L     0.10546      NA      NA      NA        NA        NA
# PHY_S2C_L -0.80305      NA      NA 0.19866        NA        NA

tapply(tab_2.1.3.b$Std.Estimate, list(tab_2.1.3.b$Response, tab_2.1.3.b$Predictor), function(x)quantile(x, 0.9))
#               A_ER CV_C_L  CV_S_L   CVP_L PHY_C_L2R PHY_S2C_L
# CV_C_L          NA     NA 0.90125      NA        NA   0.80983
# CV_C_R          NA 1.0264      NA      NA   0.84291        NA
# CV_S_L     0.71443     NA      NA      NA        NA        NA
# PHY_S2C_L -0.29375     NA      NA 0.76931        NA        NA

# p value
tapply(tab_2.1.3.b$Std.Estimate, list(tab_2.1.3.b$Response, tab_2.1.3.b$Predictor), PRO_FUN)
#            A_ER CV_C_L CV_S_L CVP_L PHY_C_L2R PHY_S2C_L
# CV_C_L       NA     NA      0    NA        NA         0
# CV_C_R       NA      0     NA    NA         0        NA
# CV_S_L    0.050     NA     NA    NA        NA        NA
# PHY_S2C_L 0.008     NA     NA 0.023        NA        NA

# Fisher's C
tapply(tab_2.1.3.b$FC,           list(tab_2.1.3.b$Response, tab_2.1.3.b$Predictor), mean)
# 22.081

# DF
tapply(tab_2.1.3.b$DF,           list(tab_2.1.3.b$Response, tab_2.1.3.b$Predictor), mean)
# 22

# AICc
tapply(tab_2.1.3.b$AICc,         list(tab_2.1.3.b$Response, tab_2.1.3.b$Predictor), mean)
# -86.801

# test
pchisq(22.08, 22, lower.tail=F)
# 0.4551

# R-squared
tapply(rsq_2.1.3.b$R.squared, rsq_2.1.3.b$Response, mean)
#    CV_C_L    CV_C_R    CV_S_L PHY_S2C_L 
#   0.99059   0.98283   0.22031   0.49395 

################################################################################
# Analyzing paths with structual equation models (SEMs).
################################################################################

################################################################################
# Upscaling local population to regional community via regional population: pathway II.
# The following analyses were conducted with using all-species measures.
################################################################################

#########
# Model 1A.2.1 in Summary file 2.
# raw_Model 2.3.1:
# Regional community CV in relation to regional population CV and regional species synchrony.
# Regiona population CV in relation to gamma effective species richness, local population CV,
#     regional population synchrony, local temperature variability and precipitation.
# Gamma effective species richness in relation to beta effective species richness and alpha effective species richness.
# Local population CV in relation to alpha effective species richness and local temprature variability.

tab_2.3.1 = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.3.1 = psem(
        lm(CV_C_R   ~PHY_S2C_R+CV_S_R,                        data=tempda),
        lm(CV_S_R   ~C_ER     +PHY_S_L2R +CV_S_L +CVT_L +MGP, data=tempda),
        lm(C_ER     ~B_ER     +A_ER,                          data=tempda),
        lm(CV_S_L   ~A_ER     +CVT_L,                         data=tempda)
    )
    tab_2.3.1.t = summary(m2.3.1, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.3.1.t$AICc = AIC(m2.3.1, aicc=T)
    tab_2.3.1.t$FC = summary(m2.3.1, .progressBar=F)[[4]][[1]]
    tab_2.3.1.t$DF = summary(m2.3.1, .progressBar=F)[[4]][[2]]
    
    tab_2.3.1.t$label = paste0("m", i)
    
    ########
    
    tab_2.3.1 = rbind(tab_2.3.1, tab_2.3.1.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.3.1$Std.Estimate, list(tab_2.3.1$Response, tab_2.3.1$Predictor), mean, na.rm=T)
#             A_ER      B_ER      C_ER   CV_S_L    CV_S_R     CVT_L       MGP PHY_S_L2R PHY_S2C_R
# C_ER   0.8603543 0.4279026        NA       NA        NA        NA        NA        NA        NA
# CV_C_R        NA        NA        NA       NA 0.5814163        NA        NA        NA 0.7787325
# CV_S_L 0.3022730        NA        NA       NA        NA 0.2514403        NA        NA        NA
# CV_S_R        NA        NA 0.0012472 0.974377        NA 0.0022045 0.0023358 0.2521866        NA

tapply(tab_2.3.1$Std.Estimate, list(tab_2.3.1$Response, tab_2.3.1$Predictor), function(x)quantile(x, 0.1))
#            A_ER   B_ER     C_ER  CV_S_L  CV_S_R    CVT_L      MGP PHY_S_L2R PHY_S2C_R
# C_ER    0.69406 0.2809       NA      NA      NA       NA       NA        NA        NA
# CV_C_R       NA     NA       NA      NA 0.38974       NA       NA        NA   0.59234
# CV_S_L -0.11303     NA       NA      NA      NA -0.12460       NA        NA        NA
# CV_S_R       NA     NA -0.02441 0.86438      NA -0.02162 -0.02581   0.13237        NA

tapply(tab_2.3.1$Std.Estimate, list(tab_2.3.1$Response, tab_2.3.1$Predictor), function(x)quantile(x, 0.9))
#           A_ER    B_ER    C_ER  CV_S_L  CV_S_R   CVT_L     MGP PHY_S_L2R PHY_S2C_R
# C_ER   1.02555 0.59991      NA      NA      NA      NA      NA        NA        NA
# CV_C_R      NA      NA      NA      NA 0.79993      NA      NA        NA    0.9911
# CV_S_L 0.69683      NA      NA      NA      NA 0.61859      NA        NA        NA
# CV_S_R      NA      NA 0.02852 1.08329      NA 0.02601 0.03053   0.38503        NA

# p value
tapply(tab_2.3.1$Std.Estimate, list(tab_2.3.1$Response, tab_2.3.1$Predictor), PRO_FUN)
#         A_ER B_ER  C_ER CV_S_L CV_S_R CVT_L   MGP PHY_S_L2R PHY_S2C_R
# C_ER   0.000    0    NA     NA     NA    NA    NA        NA        NA
# CV_C_R    NA   NA    NA     NA      0    NA    NA        NA         0
# CV_S_L 0.166   NA    NA     NA     NA 0.176    NA        NA        NA
# CV_S_R    NA   NA 0.501      0     NA 0.446 0.433         0        NA

# Fisher's C
tapply(tab_2.3.1$FC,           list(tab_2.3.1$Response, tab_2.3.1$Predictor), mean)
# 40.829

# DF
tapply(tab_2.3.1$DF,           list(tab_2.3.1$Response, tab_2.3.1$Predictor), mean)
# 38

# AICc
tapply(tab_2.3.1$AICc,         list(tab_2.3.1$Response, tab_2.3.1$Predictor), mean)
# -78.829

# test
pchisq(40.83, 38, lower.tail=F)
# 0.3472

#########
# Model 1A.2.2a in Sumamry file 2.
# raw_Model 2.3.1.a:
# Regional community CV in relation to regional population CV and regional species synchrony.
# Regiona population CV in relation to local population CV,
#     regional population synchrony, local temperature variability and precipitation.
# Gamma effective species richness in relation to beta effective species richness and alpha effective species richness.
# Local population CV in relation to alpha effective species richness and local temprature variability.


tab_2.3.1.a = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.3.1.a = psem(
        lm(CV_C_R   ~PHY_S2C_R+CV_S_R,                        data=tempda),
        lm(CV_S_R   ~PHY_S_L2R +CV_S_L +CVT_L +MGP,           data=tempda),
        lm(C_ER     ~B_ER     +A_ER,                          data=tempda),
        lm(CV_S_L   ~A_ER     +CVT_L,                         data=tempda)
    )
    tab_2.3.1.a.t = summary(m2.3.1.a, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.3.1.a.t$AICc = AIC(m2.3.1.a, aicc=T)
    tab_2.3.1.a.t$FC = summary(m2.3.1.a, .progressBar=F)[[4]][[1]]
    tab_2.3.1.a.t$DF = summary(m2.3.1.a, .progressBar=F)[[4]][[2]]
    
    tab_2.3.1.a.t$label = paste0("m", i)
    
    ########
    
    tab_2.3.1.a = rbind(tab_2.3.1.a, tab_2.3.1.a.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.3.1.a$Std.Estimate, list(tab_2.3.1.a$Response, tab_2.3.1.a$Predictor), mean, na.rm=T)
#             A_ER      B_ER    CV_S_L    CV_S_R     CVT_L       MGP PHY_S_L2R PHY_S2C_R
# C_ER   0.8603543 0.4279026        NA        NA        NA        NA        NA        NA
# CV_C_R        NA        NA        NA 0.5814163        NA        NA        NA 0.7787325
# CV_S_L 0.3022730        NA        NA        NA 0.2514403        NA        NA        NA
# CV_S_R        NA        NA 0.9749975        NA 0.0025581 0.0025664 0.2536396        NA

tapply(tab_2.3.1.a$Std.Estimate, list(tab_2.3.1.a$Response, tab_2.3.1.a$Predictor), function(x)quantile(x, 0.1))
#            A_ER   B_ER  CV_S_L  CV_S_R   CVT_L      MGP PHY_S_L2R PHY_S2C_R
# C_ER    0.69406 0.2809      NA      NA      NA       NA        NA        NA
# CV_C_R       NA     NA      NA 0.38974      NA       NA        NA   0.59234
# CV_S_L -0.11303     NA      NA      NA -0.1246       NA        NA        NA
# CV_S_R       NA     NA 0.86549      NA -0.0176 -0.01821    0.1345        NA

tapply(tab_2.3.1.a$Std.Estimate, list(tab_2.3.1.a$Response, tab_2.3.1.a$Predictor), function(x)quantile(x, 0.9))
#           A_ER    B_ER  CV_S_L  CV_S_R   CVT_L     MGP PHY_S_L2R PHY_S2C_R
# C_ER   1.02555 0.59991      NA      NA      NA      NA        NA        NA
# CV_C_R      NA      NA      NA 0.79993      NA      NA        NA    0.9911
# CV_S_L 0.69683      NA      NA      NA 0.61859      NA        NA        NA
# CV_S_R      NA      NA 1.08862      NA 0.02352 0.02452   0.39184        NA

# p value
tapply(tab_2.3.1.a$Std.Estimate, list(tab_2.3.1.a$Response, tab_2.3.1.a$Predictor), PRO_FUN)
#         A_ER B_ER CV_S_L CV_S_R CVT_L   MGP PHY_S_L2R PHY_S2C_R
# C_ER   0.000    0     NA     NA    NA    NA        NA        NA
# CV_C_R    NA   NA     NA      0    NA    NA        NA         0
# CV_S_L 0.166   NA     NA     NA 0.176    NA        NA        NA
# CV_S_R    NA   NA      0     NA 0.442 0.422         0        NA

# Fisher's C
tapply(tab_2.3.1.a$FC,           list(tab_2.3.1.a$Response, tab_2.3.1.a$Predictor), mean)
# 43.127

# DF
tapply(tab_2.3.1.a$DF,           list(tab_2.3.1.a$Response, tab_2.3.1.a$Predictor), mean)
# 40

# AICc
tapply(tab_2.3.1.a$AICc,         list(tab_2.3.1.a$Response, tab_2.3.1.a$Predictor), mean)
# -87.919

# delta_AICc
(-87.919 - -78.829)
# -9.09

pchisq(43.13, 40, lower.tail=F)
# 0.3389

#########
# Model 1A.2.2b in Summary file 2.
# raw_Model 2.3.1.b:
# Regional community CV in relation to regional population CV and regional species synchrony.
# Regiona population CV in relation to gamma effective species richness, local population CV,
#     regional population synchrony and precipitation.
# Gamma effective species richness in relation to beta effective species richness and alpha effective species richness.
# Local population CV in relation to alpha effective species richness and local temprature variability.


tab_2.3.1.b = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.3.1.b = psem(
        lm(CV_C_R   ~PHY_S2C_R+CV_S_R,                        data=tempda),
        lm(CV_S_R   ~C_ER     +PHY_S_L2R +CV_S_L +MGP,        data=tempda),
        lm(C_ER     ~B_ER     +A_ER,                          data=tempda),
        lm(CV_S_L   ~A_ER     +CVT_L,                         data=tempda)
    )
    tab_2.3.1.b.t = summary(m2.3.1.b, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.3.1.b.t$AICc = AIC(m2.3.1.b, aicc=T)
    tab_2.3.1.b.t$FC = summary(m2.3.1.b, .progressBar=F)[[4]][[1]]
    tab_2.3.1.b.t$DF = summary(m2.3.1.b, .progressBar=F)[[4]][[2]]
    
    tab_2.3.1.b.t$label = paste0("m", i)
    
    ########
    
    tab_2.3.1.b = rbind(tab_2.3.1.b, tab_2.3.1.b.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.3.1.b$Std.Estimate, list(tab_2.3.1.b$Response, tab_2.3.1.b$Predictor), mean, na.rm=T)
#             A_ER      B_ER      C_ER    CV_S_L    CV_S_R     CVT_L      MGP PHY_S_L2R PHY_S2C_R
# C_ER   0.8603543 0.4279026        NA        NA        NA        NA       NA        NA        NA
# CV_C_R        NA        NA        NA        NA 0.5814163        NA       NA        NA 0.7787325
# CV_S_L 0.3022730        NA        NA        NA        NA 0.2514403       NA        NA        NA
# CV_S_R        NA        NA 0.0010556 0.9743289        NA        NA 0.001202 0.2529589        NA

tapply(tab_2.3.1.b$Std.Estimate, list(tab_2.3.1.b$Response, tab_2.3.1.b$Predictor), function(x)quantile(x, 0.1))
#            A_ER   B_ER     C_ER  CV_S_L  CV_S_R   CVT_L      MGP PHY_S_L2R PHY_S2C_R
# C_ER    0.69406 0.2809       NA      NA      NA      NA       NA        NA        NA
# CV_C_R       NA     NA       NA      NA 0.38974      NA       NA        NA   0.59234
# CV_S_L -0.11303     NA       NA      NA      NA -0.1246       NA        NA        NA
# CV_S_R       NA     NA -0.02171 0.86553      NA      NA -0.02431   0.13417        NA

tapply(tab_2.3.1.b$Std.Estimate, list(tab_2.3.1.b$Response, tab_2.3.1.b$Predictor), function(x)quantile(x, 0.9))
#           A_ER    B_ER   C_ER  CV_S_L  CV_S_R   CVT_L     MGP PHY_S_L2R PHY_S2C_R
# C_ER   1.02555 0.59991     NA      NA      NA      NA      NA        NA        NA
# CV_C_R      NA      NA     NA      NA 0.79993      NA      NA        NA    0.9911
# CV_S_L 0.69683      NA     NA      NA      NA 0.61859      NA        NA        NA
# CV_S_R      NA      NA 0.0234 1.08232      NA      NA 0.02563   0.38472        NA

# p value
tapply(tab_2.3.1.b$Std.Estimate, list(tab_2.3.1.b$Response, tab_2.3.1.b$Predictor), PRO_FUN)
#         A_ER B_ER  C_ER CV_S_L CV_S_R CVT_L   MGP PHY_S_L2R PHY_S2C_R
# C_ER   0.000    0    NA     NA     NA    NA    NA        NA        NA
# CV_C_R    NA   NA    NA     NA      0    NA    NA        NA         0
# CV_S_L 0.166   NA    NA     NA     NA 0.176    NA        NA        NA
# CV_S_R    NA   NA 0.513      0     NA    NA 0.441         0        NA

# Fisher's C
tapply(tab_2.3.1.b$FC,           list(tab_2.3.1.b$Response, tab_2.3.1.b$Predictor), mean)
# 42.976

# DF
tapply(tab_2.3.1.b$DF,           list(tab_2.3.1.b$Response, tab_2.3.1.b$Predictor), mean)
# 40

# AICc
tapply(tab_2.3.1.b$AICc,         list(tab_2.3.1.b$Response, tab_2.3.1.b$Predictor), mean)
# -87.753

# delta_AICc
(-87.753 - -78.829)
# -8.924

# test
pchisq(42.98, 40, lower.tail=F)
# 0.3447

#########
# Model 1A.2.2c in Summary file 2.
# raw_Model 2.3.1.c:
# Regional community CV in relation to regional population CV and regional species synchrony.
# Regiona population CV in relation to gamma effective species richness, local population CV,
#     regional population synchrony and local temperature variability.
# Gamma effective species richness in relation to beta effective species richness and alpha effective species richness.
# Local population CV in relation to alpha effective species richness and local temprature variability.

tab_2.3.1.c = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.3.1.c = psem(
        lm(CV_C_R   ~PHY_S2C_R+CV_S_R,                        data=tempda),
        lm(CV_S_R   ~C_ER     +PHY_S_L2R +CV_S_L +CVT_L,      data=tempda),
        formula(MGP~1,                                        data=tempda),
        lm(C_ER     ~B_ER     +A_ER,                          data=tempda),
        lm(CV_S_L   ~A_ER     +CVT_L,                         data=tempda)
    )
    tab_2.3.1.c.t = summary(m2.3.1.c, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.3.1.c.t$AICc = AIC(m2.3.1.c, aicc=T)
    tab_2.3.1.c.t$FC = summary(m2.3.1.c, .progressBar=F)[[4]][[1]]
    tab_2.3.1.c.t$DF = summary(m2.3.1.c, .progressBar=F)[[4]][[2]]
    
    tab_2.3.1.c.t$label = paste0("m", i)
    
    ########
    
    tab_2.3.1.c = rbind(tab_2.3.1.c, tab_2.3.1.c.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.3.1.c$Std.Estimate, list(tab_2.3.1.c$Response, tab_2.3.1.c$Predictor), mean, na.rm=T)
#             A_ER      B_ER      C_ER    CV_S_L    CV_S_R     CVT_L PHY_S_L2R PHY_S2C_R
# C_ER   0.8603543 0.4279026        NA        NA        NA        NA        NA        NA
# CV_C_R        NA        NA        NA        NA 0.5814163        NA        NA 0.7787325
# CV_S_L 0.3022730        NA        NA        NA        NA 0.2514403        NA        NA
# CV_S_R        NA        NA 0.0026393 0.9735195        NA 0.0015737 0.2525091        NA

tapply(tab_2.3.1.c$Std.Estimate, list(tab_2.3.1.c$Response, tab_2.3.1.c$Predictor), function(x)quantile(x, 0.1))
#            A_ER   B_ER     C_ER  CV_S_L  CV_S_R    CVT_L PHY_S_L2R PHY_S2C_R
# C_ER    0.69406 0.2809       NA      NA      NA       NA        NA        NA
# CV_C_R       NA     NA       NA      NA 0.38974       NA        NA   0.59234
# CV_S_L -0.11303     NA       NA      NA      NA -0.12460        NA        NA
# CV_S_R       NA     NA -0.01732 0.87004      NA -0.02081    0.1337        NA

tapply(tab_2.3.1.c$Std.Estimate, list(tab_2.3.1.c$Response, tab_2.3.1.c$Predictor), function(x)quantile(x, 0.9))
#           A_ER    B_ER    C_ER  CV_S_L  CV_S_R   CVT_L PHY_S_L2R PHY_S2C_R
# C_ER   1.02555 0.59991      NA      NA      NA      NA        NA        NA
# CV_C_R      NA      NA      NA      NA 0.79993      NA        NA    0.9911
# CV_S_L 0.69683      NA      NA      NA      NA 0.61859        NA        NA
# CV_S_R      NA      NA 0.02315 1.07946      NA 0.02333   0.38345        NA

# p value
tapply(tab_2.3.1.c$Std.Estimate, list(tab_2.3.1.c$Response, tab_2.3.1.c$Predictor), PRO_FUN)
#         A_ER B_ER  C_ER CV_S_L CV_S_R CVT_L PHY_S_L2R PHY_S2C_R
# C_ER   0.000    0    NA     NA     NA    NA        NA        NA
# CV_C_R    NA   NA    NA     NA      0    NA        NA         0
# CV_S_L 0.166   NA    NA     NA     NA 0.176        NA        NA
# CV_S_R    NA   NA 0.448      0     NA 0.460         0        NA

# Fisher's C
tapply(tab_2.3.1.c$FC,           list(tab_2.3.1.c$Response, tab_2.3.1.c$Predictor), mean)
# 42.670

# DF
tapply(tab_2.3.1.c$DF,           list(tab_2.3.1.c$Response, tab_2.3.1.c$Predictor), mean)
# 40

# AICc
tapply(tab_2.3.1.c$AICc,         list(tab_2.3.1.c$Response, tab_2.3.1.c$Predictor), mean)
# -87.412

# delta_AICc
(-87.412 - -78.829)
# -8.583

# test
pchisq(42.67, 40, lower.tail=F)
# 0.3571

#########
# Model 1A.2.2d in Summary file 2.
# raw_Model 2.3.1.d:
# Regional community CV in relation to regional population CV and regional species synchrony.
# Regiona population CV in relation to gamma effective species richness, local population CV,
#     regional population synchrony, local temperature variability and precipitation.
# Gamma effective species richness in relation to beta effective species richness and alpha effective species richness.
# Local population CV in relation to local temprature variability.


tab_2.3.1.d = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.3.1.d = psem(
        lm(CV_C_R   ~PHY_S2C_R+CV_S_R,                        data=tempda),
        lm(CV_S_R   ~C_ER     +PHY_S_L2R +CV_S_L +CVT_L +MGP, data=tempda),
        lm(C_ER     ~B_ER     +A_ER,                          data=tempda),
        lm(CV_S_L   ~CVT_L,                                   data=tempda)
    )
    tab_2.3.1.d.t = summary(m2.3.1.d, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.3.1.d.t$AICc = AIC(m2.3.1.d, aicc=T)
    tab_2.3.1.d.t$FC = summary(m2.3.1.d, .progressBar=F)[[4]][[1]]
    tab_2.3.1.d.t$DF = summary(m2.3.1.d, .progressBar=F)[[4]][[2]]
    
    tab_2.3.1.d.t$label = paste0("m", i)
    
    ########
    
    tab_2.3.1.d = rbind(tab_2.3.1.d, tab_2.3.1.d.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.3.1.d$Std.Estimate, list(tab_2.3.1.d$Response, tab_2.3.1.d$Predictor), mean, na.rm=T)
#             A_ER      B_ER      C_ER   CV_S_L    CV_S_R     CVT_L       MGP PHY_S_L2R PHY_S2C_R
# C_ER   0.8603543 0.4279026        NA       NA        NA        NA        NA        NA        NA
# CV_C_R        NA        NA        NA       NA 0.5814163        NA        NA        NA 0.7787325
# CV_S_L        NA        NA        NA       NA        NA 0.3480121        NA        NA        NA
# CV_S_R        NA        NA 0.0012472 0.974377        NA 0.0022045 0.0023358 0.2521866        NA

tapply(tab_2.3.1.d$Std.Estimate, list(tab_2.3.1.d$Response, tab_2.3.1.d$Predictor), function(x)quantile(x, 0.1))
#           A_ER   B_ER     C_ER  CV_S_L  CV_S_R    CVT_L      MGP PHY_S_L2R PHY_S2C_R
# C_ER   0.69406 0.2809       NA      NA      NA       NA       NA        NA        NA
# CV_C_R      NA     NA       NA      NA 0.38974       NA       NA        NA   0.59234
# CV_S_L      NA     NA       NA      NA      NA  0.04073       NA        NA        NA
# CV_S_R      NA     NA -0.02441 0.86438      NA -0.02162 -0.02581   0.13237        NA

tapply(tab_2.3.1.d$Std.Estimate, list(tab_2.3.1.d$Response, tab_2.3.1.d$Predictor), function(x)quantile(x, 0.9))
#           A_ER    B_ER    C_ER  CV_S_L  CV_S_R   CVT_L     MGP PHY_S_L2R PHY_S2C_R
# C_ER   1.02555 0.59991      NA      NA      NA      NA      NA        NA        NA
# CV_C_R      NA      NA      NA      NA 0.79993      NA      NA        NA    0.9911
# CV_S_L      NA      NA      NA      NA      NA 0.63683      NA        NA        NA
# CV_S_R      NA      NA 0.02852 1.08329      NA 0.02601 0.03053   0.38503        NA

# p value 
tapply(tab_2.3.1.d$Std.Estimate, list(tab_2.3.1.d$Response, tab_2.3.1.d$Predictor), PRO_FUN)
#        A_ER B_ER  C_ER CV_S_L CV_S_R CVT_L   MGP PHY_S_L2R PHY_S2C_R
# C_ER      0    0    NA     NA     NA    NA    NA        NA        NA
# CV_C_R   NA   NA    NA     NA      0    NA    NA        NA         0
# CV_S_L   NA   NA    NA     NA     NA 0.083    NA        NA        NA
# CV_S_R   NA   NA 0.501      0     NA 0.446 0.433         0        NA

# Fisher's C
tapply(tab_2.3.1.d$FC,           list(tab_2.3.1.d$Response, tab_2.3.1.d$Predictor), mean)
# 42.517

# DF
tapply(tab_2.3.1.d$DF,           list(tab_2.3.1.d$Response, tab_2.3.1.d$Predictor), mean)
# 40

# AICc
tapply(tab_2.3.1.d$AICc,         list(tab_2.3.1.d$Response, tab_2.3.1.d$Predictor), mean)
# -87.241

# delta_AICc
(-87.241 - -78.829)
# -8.412

# test
pchisq(42.52, 40, lower.tail=F)
# 0.3631

#########
# Model 1A.2.2e in Summary file 2.
# raw_Model 2.3.1.e:
# Regional community CV in relation to regional population CV and regional species synchrony.
# Regiona population CV in relation to gamma effective species richness, local population CV,
#     regional population synchrony, local temperature variability and precipitation.
# Gamma effective species richness in relation to beta effective species richness and alpha effective species richness.
# Local population CV in relation to alpha effective species richness.

tab_2.3.1.e = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.3.1.e = psem(
        lm(CV_C_R   ~PHY_S2C_R+CV_S_R,                        data=tempda),
        lm(CV_S_R   ~C_ER     +PHY_S_L2R +CV_S_L +CVT_L +MGP, data=tempda),
        lm(C_ER     ~B_ER     +A_ER,                          data=tempda),
        lm(CV_S_L   ~A_ER,                                    data=tempda)
    )
    tab_2.3.1.e.t = summary(m2.3.1.e, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.3.1.e.t$AICc = AIC(m2.3.1.e, aicc=T)
    tab_2.3.1.e.t$FC = summary(m2.3.1.e, .progressBar=F)[[4]][[1]]
    tab_2.3.1.e.t$DF = summary(m2.3.1.e, .progressBar=F)[[4]][[2]]
    
    tab_2.3.1.e.t$label = paste0("m", i)
    
    ########
    
    tab_2.3.1.e = rbind(tab_2.3.1.e, tab_2.3.1.e.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.3.1.e$Std.Estimate, list(tab_2.3.1.e$Response, tab_2.3.1.e$Predictor), mean, na.rm=T)
#             A_ER      B_ER      C_ER   CV_S_L    CV_S_R     CVT_L       MGP PHY_S_L2R PHY_S2C_R
# C_ER   0.8603543 0.4279026        NA       NA        NA        NA        NA        NA        NA
# CV_C_R        NA        NA        NA       NA 0.5814163        NA        NA        NA 0.7787325
# CV_S_L 0.4060100        NA        NA       NA        NA        NA        NA        NA        NA
# CV_S_R        NA        NA 0.0012472 0.974377        NA 0.0022045 0.0023358 0.2521866        NA

tapply(tab_2.3.1.e$Std.Estimate, list(tab_2.3.1.e$Response, tab_2.3.1.e$Predictor), function(x)quantile(x, 0.1))
#           A_ER   B_ER     C_ER  CV_S_L  CV_S_R    CVT_L      MGP PHY_S_L2R PHY_S2C_R
# C_ER   0.69406 0.2809       NA      NA      NA       NA       NA        NA        NA
# CV_C_R      NA     NA       NA      NA 0.38974       NA       NA        NA   0.59234
# CV_S_L 0.10546     NA       NA      NA      NA       NA       NA        NA        NA
# CV_S_R      NA     NA -0.02441 0.86438      NA -0.02162 -0.02581   0.13237        NA

tapply(tab_2.3.1.e$Std.Estimate, list(tab_2.3.1.e$Response, tab_2.3.1.e$Predictor), function(x)quantile(x, 0.9))
#           A_ER    B_ER    C_ER  CV_S_L  CV_S_R   CVT_L     MGP PHY_S_L2R PHY_S2C_R
# C_ER   1.02555 0.59991      NA      NA      NA      NA      NA        NA        NA
# CV_C_R      NA      NA      NA      NA 0.79993      NA      NA        NA    0.9911
# CV_S_L 0.71443      NA      NA      NA      NA      NA      NA        NA        NA
# CV_S_R      NA      NA 0.02852 1.08329      NA 0.02601 0.03053   0.38503        NA

# p value
tapply(tab_2.3.1.e$Std.Estimate, list(tab_2.3.1.e$Response, tab_2.3.1.e$Predictor), PRO_FUN)
#        A_ER B_ER  C_ER CV_S_L CV_S_R CVT_L   MGP PHY_S_L2R PHY_S2C_R
# C_ER   0.00    0    NA     NA     NA    NA    NA        NA        NA
# CV_C_R   NA   NA    NA     NA      0    NA    NA        NA         0
# CV_S_L 0.05   NA    NA     NA     NA    NA    NA        NA        NA
# CV_S_R   NA   NA 0.501      0     NA 0.446 0.433         0        NA

# Fisher's C
tapply(tab_2.3.1.e$FC,           list(tab_2.3.1.e$Response, tab_2.3.1.e$Predictor), mean)
# 43.899

# DF
tapply(tab_2.3.1.e$DF,           list(tab_2.3.1.e$Response, tab_2.3.1.e$Predictor), mean)
# 40

# AICc
tapply(tab_2.3.1.e$AICc,         list(tab_2.3.1.e$Response, tab_2.3.1.e$Predictor), mean)
# -88.777

# delta_AICc
(-88.777 - -78.829)
# -9.95

# test
pchisq(43.90, 40, lower.tail=F)
# 0.3097

########
# Model 1A.2.3a in Summary file 2.
# raw_Model 2.3.2.a:
# Regional community CV in relation to regional population CV and regional species synchrony.
# Regiona population CV in relation to local population CV and regional population synchrony.
# Gamma effective species richness in relation to beta effective species richness and alpha effective species richness.
# Local population CV in relation to local temprature variability.

tab_2.3.2.a = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.3.2.a = psem(
        lm(CV_C_R   ~PHY_S2C_R+CV_S_R,                        data=tempda),
        lm(CV_S_R   ~PHY_S_L2R+CV_S_L,                        data=tempda),
        formula(MGP ~1,                                       data=tempda),
        lm(C_ER     ~A_ER+B_ER,                               data=tempda),
        lm(CV_S_L   ~CVT_L,                                   data=tempda)
    )
    tab_2.3.2.a.t = summary(m2.3.2.a, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.3.2.a.t$AICc = AIC(m2.3.2.a, aicc=T)
    tab_2.3.2.a.t$FC = summary(m2.3.2.a, .progressBar=F)[[4]][[1]]
    tab_2.3.2.a.t$DF = summary(m2.3.2.a, .progressBar=F)[[4]][[2]]
    
    tab_2.3.2.a.t$label = paste0("m", i)
    
    ########
    
    tab_2.3.2.a = rbind(tab_2.3.2.a, tab_2.3.2.a.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.3.2.a$Std.Estimate, list(tab_2.3.2.a$Response, tab_2.3.2.a$Predictor), mean, na.rm=T)
#             A_ER      B_ER    CV_S_L    CV_S_R     CVT_L PHY_S_L2R PHY_S2C_R
# C_ER   0.8603543 0.4279026        NA        NA        NA        NA        NA
# CV_C_R        NA        NA        NA 0.5814163        NA        NA 0.7787325
# CV_S_L        NA        NA        NA        NA 0.3480121        NA        NA
# CV_S_R        NA        NA 0.9750482        NA        NA 0.2535687        NA

tapply(tab_2.3.2.a$Std.Estimate, list(tab_2.3.2.a$Response, tab_2.3.2.a$Predictor), function(x)quantile(x, 0.1))
#           A_ER   B_ER  CV_S_L  CV_S_R   CVT_L PHY_S_L2R PHY_S2C_R
# C_ER   0.69406 0.2809      NA      NA      NA        NA        NA
# CV_C_R      NA     NA      NA 0.38974      NA        NA   0.59234
# CV_S_L      NA     NA      NA      NA 0.04073        NA        NA
# CV_S_R      NA     NA 0.87069      NA      NA   0.13591        NA

tapply(tab_2.3.2.a$Std.Estimate, list(tab_2.3.2.a$Response, tab_2.3.2.a$Predictor), function(x)quantile(x, 0.9))
#           A_ER    B_ER CV_S_L  CV_S_R   CVT_L PHY_S_L2R PHY_S2C_R
# C_ER   1.02555 0.59991     NA      NA      NA        NA        NA
# CV_C_R      NA      NA     NA 0.79993      NA        NA    0.9911
# CV_S_L      NA      NA     NA      NA 0.63683        NA        NA
# CV_S_R      NA      NA 1.0836      NA      NA   0.38789        NA

# p value
tapply(tab_2.3.2.a$Std.Estimate, list(tab_2.3.2.a$Response, tab_2.3.2.a$Predictor), PRO_FUN)
#        A_ER B_ER CV_S_L CV_S_R CVT_L PHY_S_L2R PHY_S2C_R
# C_ER      0    0     NA     NA    NA        NA        NA
# CV_C_R   NA   NA     NA      0    NA        NA         0
# CV_S_L   NA   NA     NA     NA 0.083        NA        NA
# CV_S_R   NA   NA      0     NA    NA         0        NA

# Fisher's C
tapply(tab_2.3.2.a$FC,           list(tab_2.3.2.a$Response, tab_2.3.2.a$Predictor), mean)
# 49.229

# DF
tapply(tab_2.3.2.a$DF,           list(tab_2.3.2.a$Response, tab_2.3.2.a$Predictor), mean)
# 46

# AICc
tapply(tab_2.3.2.a$AICc,         list(tab_2.3.2.a$Response, tab_2.3.2.a$Predictor), mean)
# -132.048

# delta_AICc
(-132.048 - -78.829)
# -53.219

# test
pchisq(49.23, 46, lower.tail=F)
# 0.3452

########
# Model 1A.2.3b in Summary file 2.
# raw_Model 2.3.2.b:
# Regional community CV in relation to regional population CV and regional species synchrony.
# Regiona population CV in relation to local population CV and regional population synchrony.
# Gamma effective species richness in relation to beta effective species richness and alpha effective species richness.
# Local population CV in relation to alpha effective species richness.

tab_2.3.2.b = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.3.2.b = psem(
        lm(CV_C_R   ~PHY_S2C_R+CV_S_R,                        data=tempda),
        lm(CV_S_R   ~PHY_S_L2R+CV_S_L,                        data=tempda),
        formula(MGP ~1,                                       data=tempda),
        lm(C_ER     ~A_ER+B_ER,                               data=tempda),
        lm(CV_S_L   ~A_ER,                                    data=tempda),
        formula(CVT_L~1,                                      data=tempda)
    )
    tab_2.3.2.b.t = summary(m2.3.2.b, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.3.2.b.t$AICc = AIC(m2.3.2.b, aicc=T)
    tab_2.3.2.b.t$FC = summary(m2.3.2.b, .progressBar=F)[[4]][[1]]
    tab_2.3.2.b.t$DF = summary(m2.3.2.b, .progressBar=F)[[4]][[2]]
    
    tab_2.3.2.b.t$label = paste0("m", i)
    
    ########
    
    tab_2.3.2.b = rbind(tab_2.3.2.b, tab_2.3.2.b.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.3.2.b$Std.Estimate, list(tab_2.3.2.b$Response, tab_2.3.2.b$Predictor), mean, na.rm=T)
#             A_ER      B_ER    CV_S_L    CV_S_R PHY_S_L2R PHY_S2C_R
# C_ER   0.8603543 0.4279026        NA        NA        NA        NA
# CV_C_R        NA        NA        NA 0.5814163        NA 0.7787325
# CV_S_L 0.4060100        NA        NA        NA        NA        NA
# CV_S_R        NA        NA 0.9750482        NA 0.2535687        NA

tapply(tab_2.3.2.b$Std.Estimate, list(tab_2.3.2.b$Response, tab_2.3.2.b$Predictor), function(x)quantile(x, 0.1))
#           A_ER   B_ER  CV_S_L  CV_S_R PHY_S_L2R PHY_S2C_R
# C_ER   0.69406 0.2809      NA      NA        NA        NA
# CV_C_R      NA     NA      NA 0.38974        NA   0.59234
# CV_S_L 0.10546     NA      NA      NA        NA        NA
# CV_S_R      NA     NA 0.87069      NA   0.13591        NA

tapply(tab_2.3.2.b$Std.Estimate, list(tab_2.3.2.b$Response, tab_2.3.2.b$Predictor), function(x)quantile(x, 0.9))
#           A_ER    B_ER CV_S_L  CV_S_R PHY_S_L2R PHY_S2C_R
# C_ER   1.02555 0.59991     NA      NA        NA        NA
# CV_C_R      NA      NA     NA 0.79993        NA    0.9911
# CV_S_L 0.71443      NA     NA      NA        NA        NA
# CV_S_R      NA      NA 1.0836      NA   0.38789        NA

# p value
tapply(tab_2.3.2.b$Std.Estimate, list(tab_2.3.2.b$Response, tab_2.3.2.b$Predictor), PRO_FUN)
#        A_ER B_ER CV_S_L CV_S_R PHY_S_L2R PHY_S2C_R
# C_ER   0.00    0     NA     NA        NA        NA
# CV_C_R   NA   NA     NA      0        NA         0
# CV_S_L 0.05   NA     NA     NA        NA        NA
# CV_S_R   NA   NA      0     NA         0        NA

# Fisher's C
tapply(tab_2.3.2.b$FC,           list(tab_2.3.2.b$Response, tab_2.3.2.b$Predictor), mean)
# 50.611

# DF
tapply(tab_2.3.2.b$DF,           list(tab_2.3.2.b$Response, tab_2.3.2.b$Predictor), mean)
# 46

# AICc
tapply(tab_2.3.2.b$AICc,         list(tab_2.3.2.b$Response, tab_2.3.2.b$Predictor), mean)
# -134.351

# delta_AICc
(-134.351 - -78.829)
# -55.522

# test
pchisq(50.61, 46, lower.tail=F)
# 0.2965

########
# Model 1A.2.4a in summary file 2.
# raw_Model 2.3.3.a:
# Regional community CV in relation to regional population CV and regional species synchrony.
# Regiona population CV in relation to local population CV and regional population synchrony.
# Local population CV in relation to local temprature variability.

tab_2.3.3.a = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.3.3.a = psem(
        lm(CV_C_R   ~PHY_S2C_R+CV_S_R,                        data=tempda),
        lm(CV_S_R   ~PHY_S_L2R+CV_S_L,                    data=tempda),
        lm(CV_S_L   ~CVT_L,                                   data=tempda)
    )
    tab_2.3.3.a.t = summary(m2.3.3.a, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.3.3.a.t$AICc = AIC(m2.3.3.a, aicc=T)
    tab_2.3.3.a.t$FC = summary(m2.3.3.a, .progressBar=F)[[4]][[1]]
    tab_2.3.3.a.t$DF = summary(m2.3.3.a, .progressBar=F)[[4]][[2]]
    
    tab_2.3.3.a.t$label = paste0("m", i)
    
    ########
    
    tab_2.3.3.a = rbind(tab_2.3.3.a, tab_2.3.3.a.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.3.3.a$Std.Estimate, list(tab_2.3.3.a$Response, tab_2.3.3.a$Predictor), mean, na.rm=T)
#           CV_S_L    CV_S_R     CVT_L PHY_S_L2R PHY_S2C_R
# CV_C_R        NA 0.5814163        NA        NA 0.7787325
# CV_S_L        NA        NA 0.3480121        NA        NA
# CV_S_R 0.9750482        NA        NA 0.2535687        NA

tapply(tab_2.3.3.a$Std.Estimate, list(tab_2.3.3.a$Response, tab_2.3.3.a$Predictor), function(x)quantile(x, 0.1))
#         CV_S_L  CV_S_R   CVT_L PHY_S_L2R PHY_S2C_R
# CV_C_R      NA 0.38974      NA        NA   0.59234
# CV_S_L      NA      NA 0.04073        NA        NA
# CV_S_R 0.87069      NA      NA   0.13591        NA

tapply(tab_2.3.3.a$Std.Estimate, list(tab_2.3.3.a$Response, tab_2.3.3.a$Predictor), function(x)quantile(x, 0.9))
#        CV_S_L  CV_S_R   CVT_L PHY_S_L2R PHY_S2C_R
# CV_C_R     NA 0.79993      NA        NA    0.9911
# CV_S_L     NA      NA 0.63683        NA        NA
# CV_S_R 1.0836      NA      NA   0.38789        NA

# p value
tapply(tab_2.3.3.a$Std.Estimate, list(tab_2.3.3.a$Response, tab_2.3.3.a$Predictor), PRO_FUN)
#        CV_S_L CV_S_R CVT_L PHY_S_L2R PHY_S2C_R
# CV_C_R     NA      0    NA        NA         0
# CV_S_L     NA     NA 0.083        NA        NA
# CV_S_R      0     NA    NA         0        NA

# Fisher's C
tapply(tab_2.3.3.a$FC,           list(tab_2.3.3.a$Response, tab_2.3.3.a$Predictor), mean)
# 14.481

# DF
tapply(tab_2.3.3.a$DF,           list(tab_2.3.3.a$Response, tab_2.3.3.a$Predictor), mean)
# 14

# AICc
tapply(tab_2.3.3.a$AICc,         list(tab_2.3.3.a$Response, tab_2.3.3.a$Predictor), mean)
# -182.403

# test
pchisq(14.48, 14, lower.tail=F)
# 0.4145

########
# Model 1A.2.4b in Summary file 2.
# raw_Model 2.3.3.b:
# Regional community CV in relation to regional population CV and regional species synchrony.
# Regiona population CV in relation to local population CV and regional population synchrony.
# Local population CV in relation to alpha effective species richness.

tab_2.3.3.b = NULL
rsq_2.3.3.b = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.3.3.b = psem(
        lm(CV_C_R   ~PHY_S2C_R+CV_S_R,                        data=tempda),
        lm(CV_S_R   ~PHY_S_L2R+CV_S_L,                        data=tempda),
        lm(CV_S_L   ~A_ER,                                    data=tempda)
    )
    rsq_2.3.3.b.t = summary(m2.3.3.b, .progressBar=F)[[7]][, c(1, 5)]
    rsq_2.3.3.b = rbind(rsq_2.3.3.b, rsq_2.3.3.b.t)
    
    tab_2.3.3.b.t = summary(m2.3.3.b, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.3.3.b.t$AICc = AIC(m2.3.3.b, aicc=T)
    tab_2.3.3.b.t$FC = summary(m2.3.3.b, .progressBar=F)[[4]][[1]]
    tab_2.3.3.b.t$DF = summary(m2.3.3.b, .progressBar=F)[[4]][[2]]
    
    tab_2.3.3.b.t$label = paste0("m", i)
    
    ########
    tab_2.3.3.b = rbind(tab_2.3.3.b, tab_2.3.3.b.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.3.3.b$Std.Estimate, list(tab_2.3.3.b$Response, tab_2.3.3.b$Predictor), mean, na.rm=T)
#           A_ER    CV_S_L    CV_S_R PHY_S_L2R PHY_S2C_R
# CV_C_R      NA        NA 0.5814163        NA 0.7787325
# CV_S_L 0.40601        NA        NA        NA        NA
# CV_S_R      NA 0.9750482        NA 0.2535687        NA

tapply(tab_2.3.3.b$Std.Estimate, list(tab_2.3.3.b$Response, tab_2.3.3.b$Predictor), function(x)quantile(x, 0.1))
#           A_ER  CV_S_L  CV_S_R PHY_S_L2R PHY_S2C_R
# CV_C_R      NA      NA 0.38974        NA   0.59234
# CV_S_L 0.10546      NA      NA        NA        NA
# CV_S_R      NA 0.87069      NA   0.13591        NA

tapply(tab_2.3.3.b$Std.Estimate, list(tab_2.3.3.b$Response, tab_2.3.3.b$Predictor), function(x)quantile(x, 0.9))
#           A_ER CV_S_L  CV_S_R PHY_S_L2R PHY_S2C_R
# CV_C_R      NA     NA 0.79993        NA    0.9911
# CV_S_L 0.71443     NA      NA        NA        NA
# CV_S_R      NA 1.0836      NA   0.38789        NA

# p value
tapply(tab_2.3.3.b$Std.Estimate, list(tab_2.3.3.b$Response, tab_2.3.3.b$Predictor), PRO_FUN)
#        A_ER CV_S_L CV_S_R PHY_S_L2R PHY_S2C_R
# CV_C_R   NA     NA      0        NA         0
# CV_S_L 0.05     NA     NA        NA        NA
# CV_S_R   NA      0     NA         0        NA

# Fisher's C
tapply(tab_2.3.3.b$FC,           list(tab_2.3.3.b$Response, tab_2.3.3.b$Predictor), mean)
# 14.884

# DF
tapply(tab_2.3.3.b$DF,           list(tab_2.3.3.b$Response, tab_2.3.3.b$Predictor), mean)
# 14

# AICc
tapply(tab_2.3.3.b$AICc,         list(tab_2.3.3.b$Response, tab_2.3.3.b$Predictor), mean)
# -184.420

# test
pchisq(14.88, 14, lower.tail=F)
# 0.3864

# R-squared
tapply(rsq_2.3.3.b$R.squared, rsq_2.3.3.b$Response, mean)
#  CV_C_R  CV_S_L  CV_S_R 
# 0.98358 0.22031 0.99980

################################################################################
# Analyzing paths with structual equation models (SEMs).
################################################################################

################################################################################
# Upscaling local population to regional community via local community: pathway I.
# The following analyses were conducted with using dominant-species measures.
################################################################################

#########
# Model 1B.1.1 in Summary file 2.
# raw_Model 2.2.1:
# Regional community CV estimated with all species in relation to 
#     dominant-species estimates of local community CV and regional community synchrony.
# Local community CV in relation to local population CV and local species synchrony
#     with all using dominant-species estimates.
# Local population CV estimated with dominant species in relation to alpha dominant species richness
#     and precipitation.

tab_2.2.1 = NULL
rsq_2.2.1 = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.2.1 = psem(
        lm(CV_C_R   ~PHY_C_L2R_DD+CV_C_L_D,     data=tempda),
        lm(CV_C_L_D ~PHY_S2C_L_DD+CV_S_L_D,     data=tempda),
        lm(CV_S_L_D ~A_SR_D      +MGP,          data=tempda)
    )

    rsq_2.2.1.t = summary(m2.2.1, .progressBar=F)[[7]][, c(1, 5)]
    rsq_2.2.1 = rbind(rsq_2.2.1, rsq_2.2.1.t)
    
    tab_2.2.1.t = summary(m2.2.1, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.2.1.t$AICc = AIC(m2.2.1, aicc=T)
    tab_2.2.1.t$FC = summary(m2.2.1, .progressBar=F)[[4]][[1]]
    tab_2.2.1.t$DF = summary(m2.2.1, .progressBar=F)[[4]][[2]]
    
    tab_2.2.1.t$label = paste0("m", i)
    
    ########
    
    tab_2.2.1 = rbind(tab_2.2.1, tab_2.2.1.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.2.1$Std.Estimate, list(tab_2.2.1$Response, tab_2.2.1$Predictor), mean, na.rm=T)
#             A_SR_D  CV_C_L_D  CV_S_L_D        MGP PHY_C_L2R_DD PHY_S2C_L_DD
# CV_C_L_D        NA        NA 0.5632144         NA           NA    0.5078372
# CV_C_R          NA 0.6600401        NA         NA    0.3460949           NA
# CV_S_L_D 0.3680272        NA        NA -0.3984709           NA           NA

tapply(tab_2.2.1$Std.Estimate, list(tab_2.2.1$Response, tab_2.2.1$Predictor), function(x)quantile(x, 0.1))
#           A_SR_D CV_C_L_D CV_S_L_D      MGP PHY_C_L2R_DD PHY_S2C_L_DD
# CV_C_L_D      NA       NA  0.37767       NA           NA      0.30189
# CV_C_R        NA  0.38096       NA       NA      0.00455           NA
# CV_S_L_D 0.04988       NA       NA -0.70895           NA           NA

tapply(tab_2.2.1$Std.Estimate, list(tab_2.2.1$Response, tab_2.2.1$Predictor), function(x)quantile(x, 0.9))
#           A_SR_D CV_C_L_D CV_S_L_D      MGP PHY_C_L2R_DD PHY_S2C_L_DD
# CV_C_L_D      NA       NA  0.74691       NA           NA      0.69521
# CV_C_R        NA  0.89752       NA       NA      0.67026           NA
# CV_S_L_D 0.66179       NA       NA -0.03537           NA           NA

# p value
tapply(tab_2.2.1$Std.Estimate, list(tab_2.2.1$Response, tab_2.2.1$Predictor), PRO_FUN)
#          A_SR_D CV_C_L_D CV_S_L_D   MGP PHY_C_L2R_DD PHY_S2C_L_DD
# CV_C_L_D     NA       NA    0.001    NA           NA        0.002
# CV_C_R       NA    0.006       NA    NA        0.098           NA
# CV_S_L_D  0.073       NA       NA 0.078           NA           NA

# Fisher's C
tapply(tab_2.2.1$FC,           list(tab_2.2.1$Response, tab_2.2.1$Predictor), mean)
# 22.612

# DF
tapply(tab_2.2.1$DF,           list(tab_2.2.1$Response, tab_2.2.1$Predictor), mean)
# 18

# AICc
tapply(tab_2.2.1$AICc,         list(tab_2.2.1$Response, tab_2.2.1$Predictor), mean)
# -155.373

# test
pchisq(22.61, 18, lower.tail=F)
# 0.2060

# R2
tapply(rsq_2.2.1$R.squared, rsq_2.2.1$Response, mean)
# CV_C_L_D   CV_C_R CV_S_L_D 
#  0.81784  0.70553  0.42552

################################################################################
# Analyzing paths with structual equation models (SEMs).
################################################################################

################################################################################
# Upscaling local population to regional community via regional population: pathway II.
# The following analyses were conducted with using dominant-species measures.
################################################################################

#########
# Model 1B.2.1 in Summary file 2.
# raw_Model 2.4.1:
# Regional community CV estimated with all species in relation to 
#     dominant-species estimates of local community CV and regional community synchrony.
# Local community CV in relation to gamma species richness, local population CV and local species synchrony
#     with all using dominant-species estimates as well as precipiation and temperature.
# Gamma species richness in relation to alpha species richness with all using dominant-species estimates.
# Local population CV estimated with dominant species in relation to alpha dominant species richness
#     and precipitation.

tab_2.4.1 = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.4.1 = psem(
        lm(CV_C_R   ~PHY_S2C_R_DD+CV_S_R_D,                      data=tempda),
        lm(CV_S_R_D ~C_SR_D      +PHY_S_L2R_DD+CV_S_L_D+MGP+MGT, data=tempda),
        lm(C_SR_D   ~A_SR_D,                                     data=tempda),
        lm(CV_S_L_D ~A_SR_D +MGP,                                data=tempda)
    )
    tab_2.4.1.t = summary(m2.4.1, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.4.1.t$AICc = AIC(m2.4.1, aicc=T)
    tab_2.4.1.t$FC = summary(m2.4.1, .progressBar=F)[[4]][[1]]
    tab_2.4.1.t$DF = summary(m2.4.1, .progressBar=F)[[4]][[2]]
    
    tab_2.4.1.t$label = paste0("m", i)
    
    ########
    
    tab_2.4.1 = rbind(tab_2.4.1, tab_2.4.1.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.4.1$Std.Estimate, list(tab_2.4.1$Response, tab_2.4.1$Predictor), mean, na.rm=T)
#             A_SR_D    C_SR_D  CV_S_L_D CV_S_R_D        MGP       MGT PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D   0.8039223        NA        NA       NA         NA        NA           NA           NA
# CV_C_R          NA        NA        NA 0.379564         NA        NA           NA    0.5931879
# CV_S_L_D 0.3680272        NA        NA       NA -0.3984709        NA           NA           NA
# CV_S_R_D        NA 0.0059237 0.8568445       NA -0.0071786 0.0284699    0.1523056           NA

tapply(tab_2.4.1$Std.Estimate, list(tab_2.4.1$Response, tab_2.4.1$Predictor), function(x)quantile(x, 0.1))
#           A_SR_D  C_SR_D CV_S_L_D CV_S_R_D      MGP     MGT PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D   0.65676      NA       NA       NA       NA      NA           NA           NA
# CV_C_R        NA      NA       NA  0.07124       NA      NA           NA      0.35669
# CV_S_L_D 0.04988      NA       NA       NA -0.70895      NA           NA           NA
# CV_S_R_D      NA -0.1558  0.67698       NA -0.25279 -0.2059      0.00016           NA

tapply(tab_2.4.1$Std.Estimate, list(tab_2.4.1$Response, tab_2.4.1$Predictor), function(x)quantile(x, 0.9))
#           A_SR_D  C_SR_D CV_S_L_D CV_S_R_D      MGP     MGT PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D   0.91761      NA       NA       NA       NA      NA           NA           NA
# CV_C_R        NA      NA       NA  0.65705       NA      NA           NA      0.80844
# CV_S_L_D 0.66179      NA       NA       NA -0.03537      NA           NA           NA
# CV_S_R_D      NA 0.17521  1.01791       NA  0.23777 0.27708      0.33235           NA

# p value
tapply(tab_2.4.1$Std.Estimate, list(tab_2.4.1$Response, tab_2.4.1$Predictor), PRO_FUN)
#          A_SR_D C_SR_D CV_S_L_D CV_S_R_D   MGP   MGT PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D    0.000     NA       NA       NA    NA    NA           NA           NA
# CV_C_R       NA     NA       NA    0.062    NA    NA           NA        0.006
# CV_S_L_D  0.073     NA       NA       NA 0.078    NA           NA           NA
# CV_S_R_D     NA  0.474        0       NA 0.474 0.438          0.1           NA

# Fisher's C
tapply(tab_2.4.1$FC,           list(tab_2.4.1$Response, tab_2.4.1$Predictor), mean)
# 43.82187

# DF
tapply(tab_2.4.1$DF,           list(tab_2.4.1$Response, tab_2.4.1$Predictor), mean)
# 32

# AICc
tapply(tab_2.4.1$AICc,         list(tab_2.4.1$Response, tab_2.4.1$Predictor), mean)
# -88.6910

# test
pchisq(43.82, 32, lower.tail=F)
# 0.0796

#########
# Model 1B.2.2a in Summary file 2.
# Model 2.4.1.a:
# Regional community CV estimated with all species in relation to 
#     dominant-species estimates of local community CV and regional community synchrony.
# Local community CV in relation to local population CV and local species synchrony
#     with all using dominant-species estimates as well as precipiation and temperature.
# Gamma species richness in relation to alpha species richness with all using dominant-species estimates.
# Local population CV estimated with dominant species in relation to alpha dominant species richness
#     and precipitation.


tab_2.4.1.a = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.4.1.a = psem(
        lm(CV_C_R   ~PHY_S2C_R_DD+CV_S_R_D,                      data=tempda),
        lm(CV_S_R_D ~PHY_S_L2R_DD+CV_S_L_D+MGP+MGT,              data=tempda),
        lm(C_SR_D   ~A_SR_D,                                     data=tempda),
        lm(CV_S_L_D ~A_SR_D +MGP,                                data=tempda)
    )
    tab_2.4.1.a.t = summary(m2.4.1.a, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.4.1.a.t$AICc = AIC(m2.4.1.a, aicc=T)
    tab_2.4.1.a.t$FC = summary(m2.4.1.a, .progressBar=F)[[4]][[1]]
    tab_2.4.1.a.t$DF = summary(m2.4.1.a, .progressBar=F)[[4]][[2]]
    
    tab_2.4.1.a.t$label = paste0("m", i)
    
    ########
    
    tab_2.4.1.a = rbind(tab_2.4.1.a, tab_2.4.1.a.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.4.1.a$Std.Estimate, list(tab_2.4.1.a$Response, tab_2.4.1.a$Predictor), mean, na.rm=T)
#             A_SR_D  CV_S_L_D CV_S_R_D        MGP       MGT PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D   0.8039223        NA       NA         NA        NA           NA           NA
# CV_C_R          NA        NA 0.379564         NA        NA           NA    0.5931879
# CV_S_L_D 0.3680272        NA       NA -0.3984709        NA           NA           NA
# CV_S_R_D        NA 0.8553217       NA -0.0040424 0.0355916    0.1519245           NA

tapply(tab_2.4.1.a$Std.Estimate, list(tab_2.4.1.a$Response, tab_2.4.1.a$Predictor), function(x)quantile(x, 0.1))
#           A_SR_D CV_S_L_D CV_S_R_D      MGP      MGT PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D   0.65676       NA       NA       NA       NA           NA           NA
# CV_C_R        NA       NA  0.07124       NA       NA           NA      0.35669
# CV_S_L_D 0.04988       NA       NA -0.70895       NA           NA           NA
# CV_S_R_D      NA  0.70196       NA -0.19135 -0.16002      0.01537           NA

tapply(tab_2.4.1.a$Std.Estimate, list(tab_2.4.1.a$Response, tab_2.4.1.a$Predictor), function(x)quantile(x, 0.9))
#           A_SR_D CV_S_L_D CV_S_R_D      MGP     MGT PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D   0.91761       NA       NA       NA      NA           NA           NA
# CV_C_R        NA       NA  0.65705       NA      NA           NA      0.80844
# CV_S_L_D 0.66179       NA       NA -0.03537      NA           NA           NA
# CV_S_R_D      NA  0.98104       NA  0.21050 0.24071      0.32329           NA

# p value
tapply(tab_2.4.1.a$Std.Estimate, list(tab_2.4.1.a$Response, tab_2.4.1.a$Predictor), PRO_FUN)
#          A_SR_D CV_S_L_D CV_S_R_D   MGP   MGT PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D    0.000       NA       NA    NA    NA           NA           NA
# CV_C_R       NA       NA    0.062    NA    NA           NA        0.006
# CV_S_L_D  0.073       NA       NA 0.078    NA           NA           NA
# CV_S_R_D     NA        0       NA 0.447 0.414        0.084           NA

# Fisher's C
tapply(tab_2.4.1.a$FC,           list(tab_2.4.1.a$Response, tab_2.4.1.a$Predictor), mean)
# 46.2168

# DF
tapply(tab_2.4.1.a$DF,           list(tab_2.4.1.a$Response, tab_2.4.1.a$Predictor), mean)
# 34

# AICc
tapply(tab_2.4.1.a$AICc,         list(tab_2.4.1.a$Response, tab_2.4.1.a$Predictor), mean)
# -100.271

# delta_AICc
(-100.271 - -88.6910)
# -11.58

# test
pchisq(46.22, 34, lower.tail=F)
# 0.0788

#########
# Model 1B.2.2b in Summary file 2.
# raw_Model 2.4.1.b:
# Regional community CV estimated with all species in relation to 
#     dominant-species estimates of local community CV and regional community synchrony.
# Local community CV in relation to gamma species richness, local population CV and local species synchrony
#     with all using dominant-species estimates as well as temperature.
# Gamma species richness in relation to alpha species richness with all using dominant-species estimates.
# Local population CV estimated with dominant species in relation to alpha dominant species richness
#     and precipitation.


tab_2.4.1.b = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.4.1.b = psem(
        lm(CV_C_R   ~PHY_S2C_R_DD+CV_S_R_D,                      data=tempda),
        lm(CV_S_R_D ~C_SR_D      +PHY_S_L2R_DD+CV_S_L_D+MGT,     data=tempda),
        lm(C_SR_D   ~A_SR_D,                                     data=tempda),
        lm(CV_S_L_D ~A_SR_D +MGP,                                data=tempda)
    )
    tab_2.4.1.b.t = summary(m2.4.1.b, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.4.1.b.t$AICc = AIC(m2.4.1.b, aicc=T)
    tab_2.4.1.b.t$FC = summary(m2.4.1.b, .progressBar=F)[[4]][[1]]
    tab_2.4.1.b.t$DF = summary(m2.4.1.b, .progressBar=F)[[4]][[2]]
    
    tab_2.4.1.b.t$label = paste0("m", i)
    
    ########
    
    tab_2.4.1.b = rbind(tab_2.4.1.b, tab_2.4.1.b.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.4.1.b$Std.Estimate, list(tab_2.4.1.b$Response, tab_2.4.1.b$Predictor), mean, na.rm=T)
#             A_SR_D   C_SR_D  CV_S_L_D CV_S_R_D        MGP       MGT PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D   0.8039223       NA        NA       NA         NA        NA           NA           NA
# CV_C_R          NA       NA        NA 0.379564         NA        NA           NA    0.5931879
# CV_S_L_D 0.3680272       NA        NA       NA -0.3984709        NA           NA           NA
# CV_S_R_D        NA 0.003399 0.8591104       NA         NA 0.0326838    0.1485457           NA

tapply(tab_2.4.1.b$Std.Estimate, list(tab_2.4.1.b$Response, tab_2.4.1.b$Predictor), function(x)quantile(x, 0.1))
#           A_SR_D   C_SR_D CV_S_L_D CV_S_R_D      MGP      MGT PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D   0.65676       NA       NA       NA       NA       NA           NA           NA
# CV_C_R        NA       NA       NA  0.07124       NA       NA           NA      0.35669
# CV_S_L_D 0.04988       NA       NA       NA -0.70895       NA           NA           NA
# CV_S_R_D      NA -0.13444  0.69553       NA       NA -0.07896       0.0063           NA

tapply(tab_2.4.1.b$Std.Estimate, list(tab_2.4.1.b$Response, tab_2.4.1.b$Predictor), function(x)quantile(x, 0.9))
#           A_SR_D  C_SR_D CV_S_L_D CV_S_R_D      MGP     MGT PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D   0.91761      NA       NA       NA       NA      NA           NA           NA
# CV_C_R        NA      NA       NA  0.65705       NA      NA           NA      0.80844
# CV_S_L_D 0.66179      NA       NA       NA -0.03537      NA           NA           NA
# CV_S_R_D      NA 0.14534  0.99303       NA       NA 0.15225      0.30953           NA

# p value
tapply(tab_2.4.1.b$Std.Estimate, list(tab_2.4.1.b$Response, tab_2.4.1.b$Predictor), PRO_FUN)
#          A_SR_D C_SR_D CV_S_L_D CV_S_R_D   MGP   MGT PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D    0.000     NA       NA       NA    NA    NA           NA           NA
# CV_C_R       NA     NA       NA    0.062    NA    NA           NA        0.006
# CV_S_L_D  0.073     NA       NA       NA 0.078    NA           NA           NA
# CV_S_R_D     NA  0.477        0       NA    NA 0.348        0.084           NA

# Fisher's C
tapply(tab_2.4.1.b$FC,           list(tab_2.4.1.b$Response, tab_2.4.1.b$Predictor), mean)
# 46.1338

# DF
tapply(tab_2.4.1.b$DF,           list(tab_2.4.1.b$Response, tab_2.4.1.b$Predictor), mean)
# 34

# AICc
tapply(tab_2.4.1.b$AICc,         list(tab_2.4.1.b$Response, tab_2.4.1.b$Predictor), mean)
# -100.1672

# delta_AICc
(-100.1672 - -88.6910)
# -11.4762

# test
pchisq(46.13, 34, lower.tail=F)
# 0.0801

#########
# Model 1B.2.2c in Summary file 2.
# raw_Model 2.4.1.c:
# Regional community CV estimated with all species in relation to 
#     dominant-species estimates of local community CV and regional community synchrony.
# Local community CV in relation to gamma species richness, local population CV and local species synchrony
#     with all using dominant-species estimates as well as precipiation.
# Gamma species richness in relation to alpha species richness with all using dominant-species estimates.
# Local population CV estimated with dominant species in relation to alpha dominant species richness
#     and precipitation.


tab_2.4.1.c = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.4.1.c = psem(
        lm(CV_C_R   ~PHY_S2C_R_DD+CV_S_R_D,                      data=tempda),
        lm(CV_S_R_D ~C_SR_D      +PHY_S_L2R_DD+CV_S_L_D+MGP,     data=tempda),
        formula(MGT~1,                                           data=tempda),
        lm(C_SR_D   ~A_SR_D,                                     data=tempda),
        lm(CV_S_L_D ~A_SR_D +MGP,                                data=tempda)
    )
    
    tab_2.4.1.c.t = summary(m2.4.1.c, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.4.1.c.t$AICc = AIC(m2.4.1.c, aicc=T)
    tab_2.4.1.c.t$FC = summary(m2.4.1.c, .progressBar=F)[[4]][[1]]
    tab_2.4.1.c.t$DF = summary(m2.4.1.c, .progressBar=F)[[4]][[2]]
    
    tab_2.4.1.c.t$label = paste0("m", i)
    
    ########
    
    tab_2.4.1.c = rbind(tab_2.4.1.c, tab_2.4.1.c.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.4.1.c$Std.Estimate, list(tab_2.4.1.c$Response, tab_2.4.1.c$Predictor), mean, na.rm=T)
#             A_SR_D    C_SR_D  CV_S_L_D CV_S_R_D        MGP PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D   0.8039223        NA        NA       NA         NA           NA           NA
# CV_C_R          NA        NA        NA 0.379564         NA           NA    0.5931879
# CV_S_L_D 0.3680272        NA        NA       NA -0.3984709           NA           NA
# CV_S_R_D        NA 0.0147354 0.8515261       NA -0.0286040    0.1532611           NA

tapply(tab_2.4.1.c$Std.Estimate, list(tab_2.4.1.c$Response, tab_2.4.1.c$Predictor), function(x)quantile(x, 0.1))
#           A_SR_D   C_SR_D CV_S_L_D CV_S_R_D      MGP PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D   0.65676       NA       NA       NA       NA           NA           NA
# CV_C_R        NA       NA       NA  0.07124       NA           NA      0.35669
# CV_S_L_D 0.04988       NA       NA       NA -0.70895           NA           NA
# CV_S_R_D      NA -0.11923  0.68297       NA -0.13680      0.01909           NA

tapply(tab_2.4.1.c$Std.Estimate, list(tab_2.4.1.c$Response, tab_2.4.1.c$Predictor), function(x)quantile(x, 0.9))
#           A_SR_D  C_SR_D CV_S_L_D CV_S_R_D      MGP PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D   0.91761      NA       NA       NA       NA           NA           NA
# CV_C_R        NA      NA       NA  0.65705       NA           NA      0.80844
# CV_S_L_D 0.66179      NA       NA       NA -0.03537           NA           NA
# CV_S_R_D      NA 0.15124    0.992       NA  0.08361      0.32001           NA

# p value
tapply(tab_2.4.1.c$Std.Estimate, list(tab_2.4.1.c$Response, tab_2.4.1.c$Predictor), PRO_FUN)
#          A_SR_D C_SR_D CV_S_L_D CV_S_R_D   MGP PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D    0.000     NA       NA       NA    NA           NA           NA
# CV_C_R       NA     NA       NA    0.062    NA           NA        0.006
# CV_S_L_D  0.073     NA       NA       NA 0.078           NA           NA
# CV_S_R_D     NA  0.438        0       NA 0.339        0.077           NA

# Fisher's C
tapply(tab_2.4.1.c$FC,           list(tab_2.4.1.c$Response, tab_2.4.1.c$Predictor), mean)
# 46.2981

# DF
tapply(tab_2.4.1.c$DF,           list(tab_2.4.1.c$Response, tab_2.4.1.c$Predictor), mean)
# 34

# AICc
tapply(tab_2.4.1.c$AICc,         list(tab_2.4.1.c$Response, tab_2.4.1.c$Predictor), mean)
# -100.3726

# delta_AICc
(-100.3726 - -88.6910)
# -11.6816

# test
pchisq(46.30, 34, lower.tail=F)
# 0.0776

#########
# Model 1B.2.3 in Summary file 2.
# raw_Model 2.4.2:
# Regional community CV estimated with all species in relation to 
#     dominant-species estimates of local community CV and regional community synchrony.
# Local community CV in relation to local population CV and local species synchrony
#     with all using dominant-species estimates.
# Gamma species richness in relation to alpha species richness with all using dominant-species estimates.
# Local population CV estimated with dominant species in relation to alpha dominant species richness
#     and precipitation.

tab_2.4.2 = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.4.2 = psem(
        lm(CV_C_R   ~PHY_S2C_R_DD+CV_S_R_D,                      data=tempda),
        lm(CV_S_R_D ~PHY_S_L2R_DD+CV_S_L_D,                      data=tempda),
        formula(MGT ~1,                                          data=tempda),
        lm(C_SR_D   ~A_SR_D,                                     data=tempda),
        lm(CV_S_L_D ~A_SR_D +MGP,                                data=tempda)
    )
    
    tab_2.4.2.t = summary(m2.4.2, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.4.2.t$AICc = AIC(m2.4.2, aicc=T)
    tab_2.4.2.t$FC = summary(m2.4.2, .progressBar=F)[[4]][[1]]
    tab_2.4.2.t$DF = summary(m2.4.2, .progressBar=F)[[4]][[2]]
    
    tab_2.4.2.t$label = paste0("m", i)
    
    ########
    
    tab_2.4.2 = rbind(tab_2.4.2, tab_2.4.2.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.4.2$Std.Estimate, list(tab_2.4.2$Response, tab_2.4.2$Predictor), mean, na.rm=T)
#             A_SR_D  CV_S_L_D CV_S_R_D        MGP PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D   0.8039223        NA       NA         NA           NA           NA
# CV_C_R          NA        NA 0.379564         NA           NA    0.5931879
# CV_S_L_D 0.3680272        NA       NA -0.3984709           NA           NA
# CV_S_R_D        NA 0.8663537       NA         NA    0.1557221           NA

tapply(tab_2.4.2$Std.Estimate, list(tab_2.4.2$Response, tab_2.4.2$Predictor), function(x)quantile(x, 0.1))
#           A_SR_D CV_S_L_D CV_S_R_D      MGP PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D   0.65676       NA       NA       NA           NA           NA
# CV_C_R        NA       NA  0.07124       NA           NA      0.35669
# CV_S_L_D 0.04988       NA       NA -0.70895           NA           NA
# CV_S_R_D      NA  0.73175       NA       NA      0.02994           NA

tapply(tab_2.4.2$Std.Estimate, list(tab_2.4.2$Response, tab_2.4.2$Predictor), function(x)quantile(x, 0.9))
#           A_SR_D CV_S_L_D CV_S_R_D      MGP PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D   0.91761       NA       NA       NA           NA           NA
# CV_C_R        NA       NA  0.65705       NA           NA      0.80844
# CV_S_L_D 0.66179       NA       NA -0.03537           NA           NA
# CV_S_R_D      NA  0.96998       NA       NA      0.31108           NA

# p value
tapply(tab_2.4.2$Std.Estimate, list(tab_2.4.2$Response, tab_2.4.2$Predictor), PRO_FUN)
#          A_SR_D CV_S_L_D CV_S_R_D   MGP PHY_S_L2R_DD PHY_S2C_R_DD
# C_SR_D    0.000       NA       NA    NA           NA           NA
# CV_C_R       NA       NA    0.062    NA           NA        0.006
# CV_S_L_D  0.073       NA       NA 0.078           NA           NA
# CV_S_R_D     NA        0       NA    NA        0.044           NA

# Fisher's C
tapply(tab_2.4.2$FC,           list(tab_2.4.2$Response, tab_2.4.2$Predictor), mean)
# 51.0775

# DF
tapply(tab_2.4.2$DF,           list(tab_2.4.2$Response, tab_2.4.2$Predictor), mean)
# 38

# AICc
tapply(tab_2.4.2$AICc,         list(tab_2.4.2$Response, tab_2.4.2$Predictor), mean)
# -135.1291

# delta_AICc
(-135.1291 - -88.6910)
# -46.4381

# test
pchisq(51.08, 38, lower.tail=F)
# 0.0762

#########
# Model 1B.2.4 in Summary file 2.
# Model 2.4.3:
# Regional community CV estimated with all species in relation to 
#     dominant-species estimates of local community CV and regional community synchrony.
# Local community CV in relation to local population CV and local species synchrony
#     with all using dominant-species estimates.
# Local population CV estimated with dominant species in relation to alpha dominant species richness
#     and precipitation.

tab_2.4.3 = NULL
rsq_2.4.3 = NULL

for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m2.4.3 = psem(
        lm(CV_C_R   ~PHY_S2C_R_DD+CV_S_R_D,                      data=tempda),
        lm(CV_S_R_D ~PHY_S_L2R_DD+CV_S_L_D,                      data=tempda),
        lm(CV_S_L_D ~A_SR_D +MGP,                                data=tempda)
    )
    rsq_2.4.3.t = summary(m2.4.3, .progressBar=F)[[7]][, c(1, 5)]
    rsq_2.4.3 = rbind(rsq_2.4.3, rsq_2.4.3.t)
    
    tab_2.4.3.t = summary(m2.4.3, .progressBar=F)[[6]][, c(1, 2, 8)]
    tab_2.4.3.t$AICc = AIC(m2.4.3, aicc=T)
    tab_2.4.3.t$FC = summary(m2.4.3, .progressBar=F)[[4]][[1]]
    tab_2.4.3.t$DF = summary(m2.4.3, .progressBar=F)[[4]][[2]]
    
    tab_2.4.3.t$label = paste0("m", i)
    
    ########
    
    tab_2.4.3 = rbind(tab_2.4.3, tab_2.4.3.t)
}

########
# Mean value and 10% and 90% quantiles of estimates 
tapply(tab_2.4.3$Std.Estimate, list(tab_2.4.3$Response, tab_2.4.3$Predictor), mean, na.rm=T)
#             A_SR_D  CV_S_L_D CV_S_R_D        MGP PHY_S_L2R_DD PHY_S2C_R_DD
# CV_C_R          NA        NA 0.379564         NA           NA    0.5931879
# CV_S_L_D 0.3680272        NA       NA -0.3984709           NA           NA
# CV_S_R_D        NA 0.8663537       NA         NA    0.1557221           NA

tapply(tab_2.4.3$Std.Estimate, list(tab_2.4.3$Response, tab_2.4.3$Predictor), function(x)quantile(x, 0.1))
#           A_SR_D CV_S_L_D CV_S_R_D      MGP PHY_S_L2R_DD PHY_S2C_R_DD
# CV_C_R        NA       NA  0.07124       NA           NA      0.35669
# CV_S_L_D 0.04988       NA       NA -0.70895           NA           NA
# CV_S_R_D      NA  0.73175       NA       NA      0.02994           NA

tapply(tab_2.4.3$Std.Estimate, list(tab_2.4.3$Response, tab_2.4.3$Predictor), function(x)quantile(x, 0.9))
#           A_SR_D CV_S_L_D CV_S_R_D      MGP PHY_S_L2R_DD PHY_S2C_R_DD
# CV_C_R        NA       NA  0.65705       NA           NA      0.80844
# CV_S_L_D 0.66179       NA       NA -0.03537           NA           NA
# CV_S_R_D      NA  0.96998       NA       NA      0.31108           NA

# p value
tapply(tab_2.4.3$Std.Estimate, list(tab_2.4.3$Response, tab_2.4.3$Predictor), PRO_FUN)
#          A_SR_D CV_S_L_D CV_S_R_D   MGP PHY_S_L2R_DD PHY_S2C_R_DD
# CV_C_R       NA       NA    0.062    NA           NA        0.006
# CV_S_L_D  0.073       NA       NA 0.078           NA           NA
# CV_S_R_D     NA        0       NA    NA        0.044           NA

# Fisher's C
tapply(tab_2.4.3$FC,           list(tab_2.4.3$Response, tab_2.4.3$Predictor), mean)
# 27.7809

# DF
tapply(tab_2.4.3$DF,           list(tab_2.4.3$Response, tab_2.4.3$Predictor), mean)
# 18

# AICc
tapply(tab_2.4.3$AICc,         list(tab_2.4.3$Response, tab_2.4.3$Predictor), mean)
# -172.603

# delta_AICc
(-172.603 - -88.6910)
# -83.912

# test
pchisq(27.78, 18, lower.tail=F)
# 0.0655

# R-squared
tapply(rsq_2.4.3$R.squared, rsq_2.4.3$Response, mean)
#   CV_C_R CV_S_L_D CV_S_R_D 
#  0.68855  0.42552  0.95671

################################################################################
# Analyzing paths with general linear models (GLMs).
################################################################################

################################################################################
# Upscaling local population to regional community via local community: pathway I.
# The following analyses were conducted with using all-species measures.
################################################################################

#########
# Model 2A.1.1 of Summary file 2
# raw_Model 3.1.1: Regional community CV in relation to local community CV
#     and regional community synchrony.

m3.1.1_PR_AS_SR = matrix(NA, ncol=2, nrow=1000)
m3.1.1_SS_AS_SR = matrix(NA, ncol=3, nrow=1000)
m3.1.1_PR_AS_SR_names = c("CV_C_R_v_PHY_C_L2R", "CV_C_R_v_CV_C_L")
colnames(m3.1.1_PR_AS_SR) =          m3.1.1_PR_AS_SR_names
colnames(m3.1.1_SS_AS_SR) = c("SSY", m3.1.1_PR_AS_SR_names)
m3.1.1_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.1.1 = lm(tempda$CV_C_R~tempda$PHY_C_L2R+tempda$CV_C_L)
    m3.1.1_PR_AS_SR[i, 1:2] =   summary(m3.1.1)[[4]][2:3, 1]
    m3.1.1_SS_AS_SR[i, 1]   = sum(anova(m3.1.1)[2])
    m3.1.1_SS_AS_SR[i, 2:3] =     anova(m3.1.1)[2][1:2, ]
    m3.1.1_AICc[i]          =      AICc(m3.1.1)
}

c3.1.1 = cbind(apply(m3.1.1_PR_AS_SR, 2, mean),
               apply(m3.1.1_PR_AS_SR, 2, function(x) quantile(x, 0.1)),
               apply(m3.1.1_PR_AS_SR, 2, function(x) quantile(x, 0.9)),
               apply(m3.1.1_PR_AS_SR, 2, PRO_FUN))

s3.1.1 = rep(NA, 2)
for (i in 2:3) {
    SSper = mean(m3.1.1_SS_AS_SR[, i]
                 /m3.1.1_SS_AS_SR[, 1])
    s3.1.1[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.1.1 = cbind(c3.1.1, s3.1.1)
colnames(r3.1.1) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.1.1
#                         mean       Q10       Q90 P-value        SS
# CV_C_R_v_PHY_C_L2R 0.5886787 0.3598602 0.8429511       0 0.4173537
# CV_C_R_v_CV_C_L    0.7916076 0.5939385 1.0263559       0 0.5652245

# R-squared
mean(apply(as.matrix(m3.1.1_SS_AS_SR[, 2:3]), 1, sum)/m3.1.1_SS_AS_SR[, 1])
# 0.9825783

# AICc
mean(m3.1.1_AICc)
# -0.8396365

#########
# Model 2A.1.2 of Summary file 2
# raw_Model 3.1.2: Local community CV in relation to local population CV,
#     local species synchrony and precipitation.

m3.1.2_PR_AS_SR = matrix(NA, ncol=3, nrow=1000)
m3.1.2_SS_AS_SR = matrix(NA, ncol=4, nrow=1000)
m3.1.2_PR_AS_SR_names = c("CV_C_L_v_PHY_S2C_L", "CV_C_L_v_CV_S_L", "CV_C_L_v_MGP")
colnames(m3.1.2_PR_AS_SR) =          m3.1.2_PR_AS_SR_names
colnames(m3.1.2_SS_AS_SR) = c("SSY", m3.1.2_PR_AS_SR_names)
m3.1.2_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.1.2 = lm(tempda$CV_C_L~tempda$PHY_S2C_L+tempda$CV_S_L+tempda$MGP)
    m3.1.2_PR_AS_SR[i, 1:3] = summary(m3.1.2)[[4]][2:4, 1]
    m3.1.2_SS_AS_SR[i, 1] = sum(anova(m3.1.2)[2])
    m3.1.2_SS_AS_SR[i, 2:4] =   anova(m3.1.2)[2][1:3, ]
    m3.1.2_AICc[i]          =    AICc(m3.1.2)
}

c3.1.2 = cbind(apply(m3.1.2_PR_AS_SR, 2, mean),
               apply(m3.1.2_PR_AS_SR, 2, function(x) quantile(x, 0.1)),
               apply(m3.1.2_PR_AS_SR, 2, function(x) quantile(x, 0.9)),
               apply(m3.1.2_PR_AS_SR, 2, PRO_FUN))

s3.1.2 = rep(NA, 3)
for (i in 2:4) {
    SSper = mean(m3.1.2_SS_AS_SR[, i]
                 /m3.1.2_SS_AS_SR[, 1])
    s3.1.2[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.1.2 = cbind(c3.1.2, s3.1.2)
colnames(r3.1.2) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.1.2
#                          mean         Q10       Q90 P-value         SS
# CV_C_L_v_PHY_S2C_L 0.64555074  0.48755711 0.8167497   0.000 0.47271410
# CV_C_L_v_CV_S_L    0.74184986  0.58479515 0.9089550   0.000 0.51808770
# CV_C_L_v_MGP       0.01925709 -0.03442742 0.0687012   0.295 0.00138892

# R-squared
mean(apply(as.matrix(m3.1.2_SS_AS_SR[, 2:4]), 1, sum)/m3.1.2_SS_AS_SR[, 1])
# 0.9921907

# AICc
mean(m3.1.2_AICc)
# 2.001928

########
# Model 2A.1.3 of Summary file 2.
# raw_Model 3.1.3: Local community CV in relation to local population CV
#     and local species synchrony.

m3.1.3_PR_AS_SR = matrix(NA, ncol=2, nrow=1000)
m3.1.3_SS_AS_SR = matrix(NA, ncol=3, nrow=1000)
m3.1.3_PR_AS_SR_names = c("CV_C_L_v_PHY_S2C_L", "CV_C_L_v_CV_S_L")
colnames(m3.1.3_PR_AS_SR) =          m3.1.3_PR_AS_SR_names
colnames(m3.1.3_SS_AS_SR) = c("SSY", m3.1.3_PR_AS_SR_names)
m3.1.3_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.1.3 = lm(tempda$CV_C_L~tempda$PHY_S2C_L+tempda$CV_S_L)
    m3.1.3_PR_AS_SR[i, 1:2] = summary(m3.1.3)[[4]][2:3, 1]
    m3.1.3_SS_AS_SR[i, 1] = sum(anova(m3.1.3)[2])
    m3.1.3_SS_AS_SR[i, 2:3] =   anova(m3.1.3)[2][1:2, ]
    m3.1.3_AICc[i]          =    AICc(m3.1.3)
}

c3.1.3 = cbind(apply(m3.1.3_PR_AS_SR, 2, mean),
               apply(m3.1.3_PR_AS_SR, 2, function(x) quantile(x, 0.1)),
               apply(m3.1.3_PR_AS_SR, 2, function(x) quantile(x, 0.9)),
               apply(m3.1.3_PR_AS_SR, 2, PRO_FUN))

s3.1.3 = rep(NA, 2)
for (i in 2:3) {
    SSper = mean(m3.1.3_SS_AS_SR[, i]
                 /m3.1.3_SS_AS_SR[, 1])
    s3.1.3[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.1.3 = cbind(c3.1.3, s3.1.3)
colnames(r3.1.3) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.1.3
#                         mean       Q10       Q90 P-value        SS
# CV_C_L_v_PHY_S2C_L 0.6418092 0.4876694 0.8098563       0 0.4727141
# CV_C_L_v_CV_S_L    0.7380202 0.5905696 0.9012767       0 0.5180877

# R-squared
mean(apply(as.matrix(m3.1.3_SS_AS_SR[, 2:3]), 1, sum)/m3.1.3_SS_AS_SR[, 1])
# 0.9908018

# AICc
mean(m3.1.3_AICc)
# -4.977669

# delta_AICc
(-4.977669 - 2.001928)
# -6.979597

########
# Model 2A.1.4 of Summary file 2.
# raw_Model 3.1.4: Local species synchrony in relation to alpha effective species richness
#     and local precipiation variability.

m3.1.4_PR_AS_ER = matrix(NA, ncol=2, nrow=1000)
m3.1.4_SS_AS_ER = matrix(NA, ncol=3, nrow=1000)
m3.1.4_PR_AS_ER_names = c("PHY_S2C_L_v_A_ER", "PHY_S2C_L_v_CVP_L")
colnames(m3.1.4_PR_AS_ER) =          m3.1.4_PR_AS_ER_names
colnames(m3.1.4_SS_AS_ER) = c("SSY", m3.1.4_PR_AS_ER_names)
m3.1.4_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.1.4 = lm(tempda$PHY_S2C_L~tempda$A_ER+tempda$CVP_L)
    m3.1.4_PR_AS_ER[i, 1:2] =   summary(m3.1.4)[[4]][2:3, 1]
    m3.1.4_SS_AS_ER[i, 1]   = sum(anova(m3.1.4)[2])
    m3.1.4_SS_AS_ER[i, 2:3] =     anova(m3.1.4)[2][1:2, ]
    m3.1.4_AICc[i]          =      AICc(m3.1.4)
}

c3.1.4 = cbind(apply(m3.1.4_PR_AS_ER, 2, mean),
               apply(m3.1.4_PR_AS_ER, 2, function(x) quantile(x, 0.1)),
               apply(m3.1.4_PR_AS_ER, 2, function(x) quantile(x, 0.9)),
               apply(m3.1.4_PR_AS_ER, 2, PRO_FUN))

s3.1.4 = rep(NA, 2)
for (i in 2:3) {
    SSper = mean(m3.1.4_SS_AS_ER[, i]
                 /m3.1.4_SS_AS_ER[, 1])
    s3.1.4[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.1.4 = cbind(c3.1.4, s3.1.4)
colnames(r3.1.4) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.1.4
#                         mean        Q10        Q90 P-value        SS
# PHY_S2C_L_v_A_ER  -0.5703786 -0.8030102 -0.2937028   0.008 0.2417266
# PHY_S2C_L_v_CVP_L  0.4955695  0.1986540  0.7693491   0.023 0.2522369

# R-squared
mean(apply(as.matrix(m3.1.4_SS_AS_ER[, 2:3]), 1, sum)/m3.1.4_SS_AS_ER[, 1])
# 0.4939635

# AICc
mean(m3.1.4_AICc)
# 35.72871

########
# Model 2A.1.5 of Summary file 2.
# raw_Model 3.1.5: Local population CV in relation to alpha effective species richness
#     and local temperature variability.

m3.1.5_PR_AS_ER = matrix(NA, ncol=2, nrow=1000)
m3.1.5_SS_AS_ER = matrix(NA, ncol=3, nrow=1000)
m3.1.5_PR_AS_ER_names = c("CV_S_L_v_A_ER", "CV_S_L_v_CVT_L")
colnames(m3.1.5_PR_AS_ER) =          m3.1.5_PR_AS_ER_names
colnames(m3.1.5_SS_AS_ER) = c("SSY", m3.1.5_PR_AS_ER_names)
m3.1.5_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.1.5 = lm(tempda$CV_S_L~tempda$A_ER+tempda$CVT_L)
    m3.1.5_PR_AS_ER[i, 1:2] =   summary(m3.1.5)[[4]][2:3, 1]
    m3.1.5_SS_AS_ER[i, 1]   = sum(anova(m3.1.5)[2])
    m3.1.5_SS_AS_ER[i, 2:3] =     anova(m3.1.5)[2][1:2, ]
    m3.1.5_AICc[i]          =      AICc(m3.1.5)
}

c3.1.5 = cbind(apply(m3.1.5_PR_AS_ER, 2, mean),
               apply(m3.1.5_PR_AS_ER, 2, function(x) quantile(x, 0.1)),
               apply(m3.1.5_PR_AS_ER, 2, function(x) quantile(x, 0.9)),
               apply(m3.1.5_PR_AS_ER, 2, PRO_FUN))

s3.1.5 = rep(NA, 2)
for (i in 2:3) {
    SSper = mean(m3.1.5_SS_AS_ER[, i]
                 /m3.1.5_SS_AS_ER[, 1])
    s3.1.5[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.1.5 = cbind(c3.1.5, s3.1.5)
colnames(r3.1.5) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.1.5
#                     mean        Q10       Q90 P-value        SS
# CV_S_L_v_A_ER  0.3022723 -0.1130660 0.6968509   0.166 0.2202537
# CV_S_L_v_CVT_L 0.2514411 -0.1245834 0.6185935   0.176 0.1071852

# R-squared
mean(apply(as.matrix(m3.1.5_SS_AS_ER[, 2:3]), 1, sum)/m3.1.5_SS_AS_ER[, 1])
# 0.3274389

# AICc
mean(m3.1.5_AICc)
# 38.74745

########
# Model 2A.1.6a of Summary file 2.
# raw_Model 3.1.6.a: Local population CV in relation to local temperature variability.

m3.1.6.a_PR_AS_ER = matrix(NA, ncol=1, nrow=1000)
m3.1.6.a_SS_AS_ER = matrix(NA, ncol=2, nrow=1000)
m3.1.6.a_PR_AS_ER_names = c("CV_S_L_v_CVT_L")
colnames(m3.1.6.a_PR_AS_ER) =          m3.1.6.a_PR_AS_ER_names
colnames(m3.1.6.a_SS_AS_ER) = c("SSY", m3.1.6.a_PR_AS_ER_names)
m3.1.6.a_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.1.6.a = lm(tempda$CV_S_L~tempda$CVT_L)
    m3.1.6.a_PR_AS_ER[i, 1:1] =   summary(m3.1.6.a)[[4]][2:2, 1]
    m3.1.6.a_SS_AS_ER[i, 1]   = sum(anova(m3.1.6.a)[2])
    m3.1.6.a_SS_AS_ER[i, 2:2] =     anova(m3.1.6.a)[2][1:1, ]
    m3.1.6.a_AICc[i]          =      AICc(m3.1.6.a)
}

c3.1.6.a = cbind(apply(m3.1.6.a_PR_AS_ER, 2, mean),
                 apply(m3.1.6.a_PR_AS_ER, 2, function(x) quantile(x, 0.1)),
                 apply(m3.1.6.a_PR_AS_ER, 2, function(x) quantile(x, 0.9)),
                 apply(m3.1.6.a_PR_AS_ER, 2, PRO_FUN))

s3.1.6.a = NA
for (i in 2:2) {
    SSper = mean(m3.1.6.a_SS_AS_ER[, i]
                 /m3.1.6.a_SS_AS_ER[, 1])
    s3.1.6.a = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.1.6.a = cbind(c3.1.6.a, s3.1.6.a)
colnames(r3.1.6.a) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.1.6.a
#                     mean        Q10       Q90 P-value        SS
# CV_S_L_v_CVT_L 0.3480117 0.04076604 0.6368227   0.083 0.1739711

# R-squared
mean(apply(as.matrix(m3.1.6.a_SS_AS_ER[, 2:2]), 1, sum)/m3.1.6.a_SS_AS_ER[, 1])
# 0.1739711

# AICc
mean(m3.1.6.a_AICc)
# 35.21815

# delta_AICc
(35.21815 - 38.74745)
# -3.5293

########
# Model 2A.1.6b of Summary file 2.
# raw_Model 3.1.6.b: Local population CV in relation to alpha effective species richness.

m3.1.6.b_PR_AS_ER = matrix(NA, ncol=1, nrow=1000)
m3.1.6.b_SS_AS_ER = matrix(NA, ncol=2, nrow=1000)
m3.1.6.b_PR_AS_ER_names = c("CV_S_L_v_A_ER")
colnames(m3.1.6.b_PR_AS_ER) =          m3.1.6.b_PR_AS_ER_names
colnames(m3.1.6.b_SS_AS_ER) = c("SSY", m3.1.6.b_PR_AS_ER_names)
m3.1.6.b_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.1.6.b = lm(tempda$CV_S_L~tempda$A_ER)
    m3.1.6.b_PR_AS_ER[i, 1:1] =   summary(m3.1.6.b)[[4]][2:2, 1]
    m3.1.6.b_SS_AS_ER[i, 1]   = sum(anova(m3.1.6.b)[2])
    m3.1.6.b_SS_AS_ER[i, 2:2] =     anova(m3.1.6.b)[2][1:1, ]
    m3.1.6.b_AICc[i]          =      AICc(m3.1.6.b)
}

c3.1.6.b = cbind(apply(m3.1.6.b_PR_AS_ER, 2, mean),
                 apply(m3.1.6.b_PR_AS_ER, 2, function(x) quantile(x, 0.1)),
                 apply(m3.1.6.b_PR_AS_ER, 2, function(x) quantile(x, 0.9)),
                 apply(m3.1.6.b_PR_AS_ER, 2, PRO_FUN))

s3.1.6.b = NA
for (i in 2:2) {
    SSper = mean(m3.1.6.b_SS_AS_ER[, i]
                 /m3.1.6.b_SS_AS_ER[, 1])
    s3.1.6.b = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.1.6.b = cbind(c3.1.6.b, s3.1.6.b)
colnames(r3.1.6.b) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.1.6.b
#                    mean      Q10       Q90 P-value        SS
# CV_S_L_v_A_ER 0.4060108 0.105463 0.7143888    0.05 0.2202537

# R-squared
mean(apply(as.matrix(m3.1.6.b_SS_AS_ER[, 2:2]), 1, sum)/m3.1.6.b_SS_AS_ER[, 1])
# 0.2202537

# AICc
mean(m3.1.6.b_AICc)
# 34.44678

# delta_AICc
(34.44678 - 38.74745)
# -4.30067

################################################################################
# Analyzing paths with general linear models (GLMs).
################################################################################

################################################################################
# Upscaling local population to regional community via regional population: pathway II.
# The following analyses were conducted with using all-species measures.
################################################################################

########
# Model 2A.2.1 of Summary file 2.
# raw_Model 3.3.1: Regional community CV in relation to regional population CV
#     and regional species synchrony.

m3.3.1_PR_AS_SR = matrix(NA, ncol=2, nrow=1000)
m3.3.1_SS_AS_SR = matrix(NA, ncol=3, nrow=1000)
m3.3.1_PR_AS_SR_names = c("CV_C_R_v_PHY_S2C_R","CV_C_R_v_CV_S_R")
colnames(m3.3.1_PR_AS_SR) =          m3.3.1_PR_AS_SR_names
colnames(m3.3.1_SS_AS_SR) = c("SSY", m3.3.1_PR_AS_SR_names)
m3.3.1_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.3.1 = lm(tempda$CV_C_R~tempda$PHY_S2C_R+tempda$CV_S_R)
    m3.3.1_PR_AS_SR[i, 1:2] =   summary(m3.3.1)[[4]][2:3, 1]
    m3.3.1_SS_AS_SR[i, 1]   = sum(anova(m3.3.1)[2])
    m3.3.1_SS_AS_SR[i, 2:3] =     anova(m3.3.1)[2][1:2, ]
    m3.3.1_AICc[i]          =      AICc(m3.3.1)
}

c3.3.1 = cbind(apply(m3.3.1_PR_AS_SR, 2, mean),
               apply(m3.3.1_PR_AS_SR, 2, function(x) quantile(x, 0.1)),
               apply(m3.3.1_PR_AS_SR, 2, function(x) quantile(x, 0.9)),
               apply(m3.3.1_PR_AS_SR, 2, PRO_FUN))

s3.3.1 = rep(NA, 2)
for (i in 2:3) {
    SSper = mean(m3.3.1_SS_AS_SR[, i]
                 /m3.3.1_SS_AS_SR[, 1])
    s3.3.1[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.3.1 = cbind(c3.3.1, s3.3.1)
colnames(r3.3.1) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.3.1
#                         mean       Q10       Q90 P-value        SS
# CV_C_R_v_PHY_S2C_R 0.7787331 0.5923758 0.9911164       0 0.6621612
# CV_C_R_v_CV_S_R    0.5814170 0.3897711 0.7998893       0 0.3215120

# R-squared
mean(apply(as.matrix(m3.3.1_SS_AS_SR[, 2:3]), 1, sum)/m3.3.1_SS_AS_SR[, 1])
# 0.9836732

# AICc
mean(m3.3.1_AICc)
# 0.4466589

########
# Model 2A.2.2 of Summary file 2.
# raw_Model 3.3.2: Regional population CV in relation to gamma effective species richness,
#     local population CV, regional population synchrony, local temperature variability
#     and precipitaion.

m3.3.2_PR_AS_ER = matrix(NA, ncol=5, nrow=1000)
m3.3.2_SS_AS_ER = matrix(NA, ncol=6, nrow=1000)
m3.3.2_PR_AS_ER_names = c("CV_S_R_v_C_ER", "CV_S_R_v_PHY_S_L2R", "CV_S_R_v_CV_S_L",
                          "CV_S_R_v_CVT_L", "CV_S_R_v_MGP")
colnames(m3.3.2_PR_AS_ER) =          m3.3.2_PR_AS_ER_names
colnames(m3.3.2_SS_AS_ER) = c("SSY", m3.3.2_PR_AS_ER_names)
m3.3.2_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.3.2 = lm(tempda$CV_S_R~tempda$C_ER+tempda$PHY_S_L2R+tempda$CV_S_L+tempda$CVT_L+tempda$MGP)
    m3.3.2_PR_AS_ER[i, 1:5] =   summary(m3.3.2)[[4]][2:6, 1]
    m3.3.2_SS_AS_ER[i, 1]   = sum(anova(m3.3.2)[2])
    m3.3.2_SS_AS_ER[i, 2:6] =     anova(m3.3.2)[2][1:5, ]
    m3.3.2_AICc[i]          =      AICc(m3.3.2)
}

c3.3.2 = cbind(apply(m3.3.2_PR_AS_ER, 2, mean),
               apply(m3.3.2_PR_AS_ER, 2, function(x) quantile(x, 0.1)),
               apply(m3.3.2_PR_AS_ER, 2, function(x) quantile(x, 0.9)),
               apply(m3.3.2_PR_AS_ER, 2, PRO_FUN))

s3.3.2 = rep(NA, 5)
for (i in 2:6) {
    SSper = mean(m3.3.2_SS_AS_ER[, i]
                 /m3.3.2_SS_AS_ER[, 1])
    s3.3.2[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.3.2 = cbind(c3.3.2, s3.3.2)
colnames(r3.3.2) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.3.2
#                           mean         Q10        Q90 P-value          SS
# CV_S_R_v_C_ER      0.001246917 -0.02437153 0.02848526   0.503 0.194110435
# CV_S_R_v_PHY_S_L2R 0.252184781  0.13237710 0.38506063   0.000 0.113145728
# CV_S_R_v_CV_S_L    0.974375469  0.86440808 1.08329201   0.000 0.691577624
# CV_S_R_v_CVT_L     0.002205750 -0.02164970 0.02601202   0.446 0.000185223
# CV_S_R_v_MGP       0.002336542 -0.02582567 0.03052925   0.435 0.000181591

# R-squared
mean(apply(as.matrix(m3.3.2_SS_AS_ER[, 2:6]), 1, sum)/m3.3.2_SS_AS_ER[, 1])
# 0.9992006

# AICc
mean(m3.3.2_AICc)
# 20.15735

########
# Model 2A.2.3 of Summary file 2.
# raw_Model 3.3.3: Regional population CV in relation to gamma effective species richness,
#     local population CV, regional population synchrony and precipitaion.

m3.3.3_PR_AS_ER = matrix(NA, ncol=4, nrow=1000)
m3.3.3_SS_AS_ER = matrix(NA, ncol=5, nrow=1000)
m3.3.3_PR_AS_ER_names = c("CV_S_R_v_C_ER", "CV_S_R_v_PHY_S_L2R",
                          "CV_S_R_v_CV_S_L", "CV_S_R_v_MGP")
colnames(m3.3.3_PR_AS_ER) =          m3.3.3_PR_AS_ER_names
colnames(m3.3.3_SS_AS_ER) = c("SSY", m3.3.3_PR_AS_ER_names)
m3.3.3_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.3.3 = lm(tempda$CV_S_R~tempda$C_ER+tempda$PHY_S_L2R+tempda$CV_S_L+tempda$MGP)
    m3.3.3_PR_AS_ER[i, 1:4] =   summary(m3.3.3)[[4]][2:5, 1]
    m3.3.3_SS_AS_ER[i, 1]   = sum(anova(m3.3.3)[2])
    m3.3.3_SS_AS_ER[i, 2:5] =     anova(m3.3.3)[2][1:4, ]
    m3.3.3_AICc[i]          =      AICc(m3.3.3)
}

c3.3.3 = cbind(apply(m3.3.3_PR_AS_ER, 2, mean),
               apply(m3.3.3_PR_AS_ER, 2, function(x) quantile(x, 0.1)),
               apply(m3.3.3_PR_AS_ER, 2, function(x) quantile(x, 0.9)),
               apply(m3.3.3_PR_AS_ER, 2, PRO_FUN))

s3.3.3 = rep(NA, 4)
for (i in 2:5) {
    SSper = mean(m3.3.3_SS_AS_ER[, i]
                 /m3.3.3_SS_AS_ER[, 1])
    s3.3.3[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.3.3 = cbind(c3.3.3, s3.3.3)
colnames(r3.3.3) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.3.3
#                           mean         Q10        Q90 P-value          SS
# CV_S_R_v_C_ER      0.001056054 -0.02173274 0.02335861   0.513 0.194110435
# CV_S_R_v_PHY_S_L2R 0.252958618  0.13417389 0.38475414   0.000 0.113145728
# CV_S_R_v_CV_S_L    0.974329108  0.86553466 1.08231476   0.000 0.691577624
# CV_S_R_v_MGP       0.001200578 -0.02429956 0.02566232   0.442 0.000179691

# R-squared
mean(apply(as.matrix(m3.3.3_SS_AS_ER[, 2:5]), 1, sum)/m3.3.3_SS_AS_ER[, 1])
# 0.9990135

# AICc
mean(m3.3.3_AICc)
# -7.023821

# delta_AICc
(-7.023821 - 20.15735)
# -27.18117

########
# Model 2A.2.4 of Summary file 2.
# raw_Model 3.3.4: Regional population CV in relation to local population CV,
#     regional population synchrony and precipitaion.

m3.3.4_PR_AS_ER = matrix(NA, ncol=3, nrow=1000)
m3.3.4_SS_AS_ER = matrix(NA, ncol=4, nrow=1000)
m3.3.4_PR_AS_ER_names = c("CV_S_R_v_PHY_S_L2R", "CV_S_R_v_CV_S_L", "CV_S_R_v_MGP")
colnames(m3.3.4_PR_AS_ER) =          m3.3.4_PR_AS_ER_names
colnames(m3.3.4_SS_AS_ER) = c("SSY", m3.3.4_PR_AS_ER_names)
m3.3.4_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.3.4 = lm(tempda$CV_S_R~tempda$PHY_S_L2R+tempda$CV_S_L+tempda$MGP)
    m3.3.4_PR_AS_ER[i, 1:3] =   summary(m3.3.4)[[4]][2:4, 1]
    m3.3.4_SS_AS_ER[i, 1]   = sum(anova(m3.3.4)[2])
    m3.3.4_SS_AS_ER[i, 2:4] =     anova(m3.3.4)[2][1:3, ]
    m3.3.4_AICc[i]          =      AICc(m3.3.4)
}

c3.3.4 = cbind(apply(m3.3.4_PR_AS_ER, 2, mean),
               apply(m3.3.4_PR_AS_ER, 2, function(x) quantile(x, 0.1)),
               apply(m3.3.4_PR_AS_ER, 2, function(x) quantile(x, 0.9)),
               apply(m3.3.4_PR_AS_ER, 2, PRO_FUN))

s3.3.4 = rep(NA, 3)
for (i in 2:4) {
    SSper = mean(m3.3.4_SS_AS_ER[, i]
                 /m3.3.4_SS_AS_ER[, 1])
    s3.3.4[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.3.4 = cbind(c3.3.4, s3.3.4)
colnames(r3.3.4) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.3.4
#                           mean         Q10        Q90 P-value           SS
# CV_S_R_v_PHY_S_L2R 0.253905283  0.13530400 0.39084722   0.000 0.1420327212
# CV_S_R_v_CV_S_L    0.975263598  0.86410183 1.08711219   0.000 0.8566425638
# CV_S_R_v_MGP       0.001537483 -0.01814679 0.02061244   0.422 0.0001846673

# R-squared
mean(apply(as.matrix(m3.3.4_SS_AS_ER[, 2:4]), 1, sum)/m3.3.4_SS_AS_ER[, 1])
# 0.99886

# AICc
mean(m3.3.4_AICc)
# -20.07322

# delta_AICc
(-20.07322 - 20.15735)
# -40.23057

########
# Model 2A.2.5 of Summary file 2.
# raw_Model 3.3.5: Regional population CV in relation to local population CV
#     and regional population synchrony.

m3.3.5_PR_AS_ER = matrix(NA, ncol=2, nrow=1000)
m3.3.5_SS_AS_ER = matrix(NA, ncol=3, nrow=1000)
m3.3.5_PR_AS_ER_names = c("CV_S_R_v_PHY_S_L2R", "CV_S_R_v_CV_S_L")
colnames(m3.3.5_PR_AS_ER) =          m3.3.5_PR_AS_ER_names
colnames(m3.3.5_SS_AS_ER) = c("SSY", m3.3.5_PR_AS_ER_names)
m3.3.5_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.3.5 = lm(tempda$CV_S_R~tempda$PHY_S_L2R+tempda$CV_S_L)
    m3.3.5_PR_AS_ER[i, 1:2] =   summary(m3.3.5)[[4]][2:3, 1]
    m3.3.5_SS_AS_ER[i, 1]   = sum(anova(m3.3.5)[2])
    m3.3.5_SS_AS_ER[i, 2:3] =     anova(m3.3.5)[2][1:2, ]
    m3.3.5_AICc[i]          =      AICc(m3.3.5)
}

c3.3.5 = cbind(apply(m3.3.5_PR_AS_ER, 2, mean),
               apply(m3.3.5_PR_AS_ER, 2, function(x) quantile(x, 0.1)),
               apply(m3.3.5_PR_AS_ER, 2, function(x) quantile(x, 0.9)),
               apply(m3.3.5_PR_AS_ER, 2, PRO_FUN))

s3.3.5 = rep(NA, 2)
for (i in 2:3) {
    SSper = mean(m3.3.5_SS_AS_ER[, i]
                 /m3.3.5_SS_AS_ER[, 1])
    s3.3.5[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.3.5 = cbind(c3.3.5, s3.3.5)
colnames(r3.3.5) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.3.5
#                         mean       Q10       Q90 P-value        SS
# CV_S_R_v_PHY_S_L2R 0.2535688 0.1359233 0.3878929       0 0.1420327
# CV_S_R_v_CV_S_L    0.9750483 0.8706551 1.0835924       0 0.8566426

# R-squared
mean(apply(as.matrix(m3.3.5_SS_AS_ER[, 2:3]), 1, sum)/m3.3.5_SS_AS_ER[, 1])
# 0.9986753

# AICc
mean(m3.3.5_AICc)
# -27.29357

# delta_AICc
(-27.29357 - 20.15735)
# -47.45092

########
# Model 2A.2.6 of Summary file 2.
# raw_Model 3.3.6: Local population CV in relation to alpha effective species richness
#     and local temperature variability.

m3.3.6_PR_AS_ER = matrix(NA, ncol=2, nrow=1000)
m3.3.6_SS_AS_ER = matrix(NA, ncol=3, nrow=1000)
m3.3.6_PR_AS_ER_names = c("CV_S_L_v_A_ER", "CV_S_L_v_CVT_L")
colnames(m3.3.6_PR_AS_ER) =          m3.3.6_PR_AS_ER_names
colnames(m3.3.6_SS_AS_ER) = c("SSY", m3.3.6_PR_AS_ER_names)
m3.3.6_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.3.6 = lm(tempda$CV_S_L~tempda$A_ER+tempda$CVT_L)
    m3.3.6_PR_AS_ER[i, 1:2] =   summary(m3.3.6)[[4]][2:3, 1]
    m3.3.6_SS_AS_ER[i, 1]   = sum(anova(m3.3.6)[2])
    m3.3.6_SS_AS_ER[i, 2:3] =     anova(m3.3.6)[2][1:2, ]
    m3.3.6_AICc[i]          =      AICc(m3.3.6)
}

c3.3.6 = cbind(apply(m3.3.6_PR_AS_ER, 2, mean),
               apply(m3.3.6_PR_AS_ER, 2, function(x) quantile(x, 0.1)),
               apply(m3.3.6_PR_AS_ER, 2, function(x) quantile(x, 0.9)),
               apply(m3.3.6_PR_AS_ER, 2, PRO_FUN))

s3.3.6 = rep(NA, 2)
for (i in 2:3) {
    SSper = mean(m3.3.6_SS_AS_ER[, i]
                 /m3.3.6_SS_AS_ER[, 1])
    s3.3.6[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.3.6 = cbind(c3.3.6, s3.3.6)
colnames(r3.3.6) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.3.6
#                     mean        Q10       Q90 P-value        SS
# CV_S_L_v_A_ER  0.3022723 -0.1130660 0.6968509   0.166 0.2202537
# CV_S_L_v_CVT_L 0.2514411 -0.1245834 0.6185935   0.176 0.1071852

# R-squared
mean(apply(as.matrix(m3.3.6_SS_AS_ER[, 2:3]), 1, sum)/m3.3.6_SS_AS_ER[, 1])
# 0.3274389

# AICc
mean(m3.3.6_AICc)
# 38.74745

########
# Model 2A.2.7a of Summary file 2.
# raw_Model 3.3.7.a: Local population CV in relation to local temperature variability.

m3.3.7.a_PR_AS_ER = matrix(NA, ncol=1, nrow=1000)
m3.3.7.a_SS_AS_ER = matrix(NA, ncol=2, nrow=1000)
m3.3.7.a_PR_AS_ER_names = c("CV_S_L_v_CVT_L")
colnames(m3.3.7.a_PR_AS_ER) =          m3.3.7.a_PR_AS_ER_names
colnames(m3.3.7.a_SS_AS_ER) = c("SSY", m3.3.7.a_PR_AS_ER_names)
m3.3.7.a_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.3.7.a = lm(tempda$CV_S_L~tempda$CVT_L)
    m3.3.7.a_PR_AS_ER[i, 1:1] =   summary(m3.3.7.a)[[4]][2:2, 1]
    m3.3.7.a_SS_AS_ER[i, 1]   = sum(anova(m3.3.7.a)[2])
    m3.3.7.a_SS_AS_ER[i, 2:2] =     anova(m3.3.7.a)[2][1:1, ]
    m3.3.7.a_AICc[i]          =      AICc(m3.3.7.a)
}

c3.3.7.a = cbind(apply(m3.3.7.a_PR_AS_ER, 2, mean),
                 apply(m3.3.7.a_PR_AS_ER, 2, function(x) quantile(x, 0.1)),
                 apply(m3.3.7.a_PR_AS_ER, 2, function(x) quantile(x, 0.9)),
                 apply(m3.3.7.a_PR_AS_ER, 2, PRO_FUN))

s3.3.7.a = NA
for (i in 2:2) {
    SSper = mean(m3.3.7.a_SS_AS_ER[, i]
                 /m3.3.7.a_SS_AS_ER[, 1])
    s3.3.7.a = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.3.7.a = cbind(c3.3.7.a, s3.3.7.a)
colnames(r3.3.7.a) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.3.7.a
#                     mean        Q10       Q90 P-value        SS
# CV_S_L_v_CVT_L 0.3480117 0.04076604 0.6368227   0.083 0.1739711

# R-squared
mean(apply(as.matrix(m3.3.7.a_SS_AS_ER[, 2:2]), 1, sum)/m3.3.7.a_SS_AS_ER[, 1])
# 0.1739711

# AICc
mean(m3.3.7.a_AICc)
# 35.21815

# delta_AICc
(35.21815 - 38.74745)
# -3.5293

########
# Model 2A.2.7b of Summary file 2.
# raw_Model 3.3.7.b: Local population CV in relation to alpha effective species richness.

m3.3.7.b_PR_AS_ER = matrix(NA, ncol=1, nrow=1000)
m3.3.7.b_SS_AS_ER = matrix(NA, ncol=2, nrow=1000)
m3.3.7.b_PR_AS_ER_names = c("CV_S_L_v_A_ER")
colnames(m3.3.7.b_PR_AS_ER) =          m3.3.7.b_PR_AS_ER_names
colnames(m3.3.7.b_SS_AS_ER) = c("SSY", m3.3.7.b_PR_AS_ER_names)
m3.3.7.b_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.3.7.b = lm(tempda$CV_S_L~tempda$A_ER)
    m3.3.7.b_PR_AS_ER[i, 1:1] =   summary(m3.3.7.b)[[4]][2:2, 1]
    m3.3.7.b_SS_AS_ER[i, 1]   = sum(anova(m3.3.7.b)[2])
    m3.3.7.b_SS_AS_ER[i, 2:2] =     anova(m3.3.7.b)[2][1:1, ]
    m3.3.7.b_AICc[i]          =      AICc(m3.3.7.b)
}

c3.3.7.b = cbind(apply(m3.3.7.b_PR_AS_ER, 2, mean),
                 apply(m3.3.7.b_PR_AS_ER, 2, function(x) quantile(x, 0.1)),
                 apply(m3.3.7.b_PR_AS_ER, 2, function(x) quantile(x, 0.9)),
                 apply(m3.3.7.b_PR_AS_ER, 2, PRO_FUN))

s3.3.7.b = NA
for (i in 2:2) {
    SSper = mean(m3.3.7.b_SS_AS_ER[, i]
                 /m3.3.7.b_SS_AS_ER[, 1])
    s3.3.7.b = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.3.7.b = cbind(c3.3.7.b, s3.3.7.b)
colnames(r3.3.7.b) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.3.7.b
#                    mean      Q10       Q90 P-value        SS
# CV_S_L_v_A_ER 0.4060108 0.105463 0.7143888    0.05 0.2202537

# R-squared
mean(apply(as.matrix(m3.3.7.b_SS_AS_ER[, 2:2]), 1, sum)/m3.3.7.b_SS_AS_ER[, 1])
# 0.2202537

# AICc
mean(m3.3.7.b_AICc)
# 34.44678

# delta_AICc
(34.44678 - 38.74745)
# -4.30067

################################################################################
# Analyzing paths with general linear models (GLMs).
################################################################################

################################################################################
# Upscaling local population to regional community via local community: pathway I.
# The following analyses were conducted with using dominant-species measures.
################################################################################

########
# Model 2B.1.1 of Summary file 2.
# raw_Model 3.2.1: Regional community CV estimated with all species in relation to 
#     dominant-species estimates of local community CV and regional community synchrony.

m3.2.1_PR_DS_SR = matrix(NA, ncol=2, nrow=1000)
m3.2.1_SS_DS_SR = matrix(NA, ncol=3, nrow=1000)
m3.2.1_PR_DS_SR_names = c("CV_C_R_v_PHY_C_L2R_DD", "CV_C_R_v_CV_C_L_D")
colnames(m3.2.1_PR_DS_SR) =          m3.2.1_PR_DS_SR_names
colnames(m3.2.1_SS_DS_SR) = c("SSY", m3.2.1_PR_DS_SR_names)
m3.2.1_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.2.1 = lm(tempda$CV_C_R~tempda$PHY_C_L2R_DD+tempda$CV_C_L_D)
    m3.2.1_PR_DS_SR[i, 1:2] =   summary(m3.2.1)[[4]][2:3, 1]
    m3.2.1_SS_DS_SR[i, 1]   = sum(anova(m3.2.1)[2])
    m3.2.1_SS_DS_SR[i, 2:3] =     anova(m3.2.1)[2][1:2, ]
    m3.2.1_AICc[i]          =      AICc(m3.2.1)
}

c3.2.1 = cbind(apply(m3.2.1_PR_DS_SR, 2, mean),
               apply(m3.2.1_PR_DS_SR, 2, function(x) quantile(x, 0.1)),
               apply(m3.2.1_PR_DS_SR, 2, function(x) quantile(x, 0.9)),
               apply(m3.2.1_PR_DS_SR, 2, PRO_FUN))

s3.2.1 = rep(NA, 2)
for (i in 2:3) {
    SSper = mean(m3.2.1_SS_DS_SR[, i]
                 /m3.2.1_SS_DS_SR[, 1])
    s3.2.1[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.2.1 = cbind(c3.2.1, s3.2.1)
colnames(r3.2.1) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.2.1
#                            mean         Q10       Q90 P-value        SS
# CV_C_R_v_PHY_C_L2R_DD 0.3460962 0.004543067 0.6702396   0.098 0.2935121
# CV_C_R_v_CV_C_L_D     0.6600404 0.380972789 0.8975325   0.006 0.4119604

# R-squared
mean(apply(as.matrix(m3.2.1_SS_DS_SR[, 2:3]), 1, sum)/m3.2.1_SS_DS_SR[, 1])
# 0.7054725

# AICc
mean(m3.2.1_AICc)
# 29.37603

########
# Model 2B.1.2 of Summary file 2.
# raw_Model 3.2.2: Local community CV in relation to local population CV
#     and local species synchrony with all using dominant-species estimates.

m3.2.2_PR_DS_SR = matrix(NA, ncol=2, nrow=1000)
m3.2.2_SS_DS_SR = matrix(NA, ncol=3, nrow=1000)
m3.2.2_PR_DS_SR_names = c("CV_C_L_D_v_PHY_S2C_L_DD", "CV_C_L_D_v_CV_S_L_D")
colnames(m3.2.2_PR_DS_SR) =          m3.2.2_PR_DS_SR_names
colnames(m3.2.2_SS_DS_SR) = c("SSY", m3.2.2_PR_DS_SR_names)
m3.2.2_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.2.2 = lm(tempda$CV_C_L_D~tempda$PHY_S2C_L_DD+tempda$CV_S_L_D)
    m3.2.2_PR_DS_SR[i, 1:2] =   summary(m3.2.2)[[4]][2:3, 1]
    m3.2.2_SS_DS_SR[i, 1]   = sum(anova(m3.2.2)[2])
    m3.2.2_SS_DS_SR[i, 2:3] =     anova(m3.2.2)[2][1:2, ]
    m3.2.2_AICc[i]          =      AICc(m3.2.2)
}

c3.2.2 = cbind(apply(m3.2.2_PR_DS_SR, 2, mean),
               apply(m3.2.2_PR_DS_SR, 2, function(x) quantile(x, 0.1)),
               apply(m3.2.2_PR_DS_SR, 2, function(x) quantile(x, 0.9)),
               apply(m3.2.2_PR_DS_SR, 2, PRO_FUN))

s3.2.2 = rep(NA, 2)
for (i in 2:3) {
    SSper = mean(m3.2.2_SS_DS_SR[, i]
                 /m3.2.2_SS_DS_SR[, 1])
    s3.2.2[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.2.2 = cbind(c3.2.2, s3.2.2)
colnames(r3.2.2) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.2.2
#                              mean       Q10       Q90 P-value        SS
# CV_C_L_D_v_PHY_S2C_L_DD 0.5078383 0.3018854 0.6951851   0.002 0.5464168
# CV_C_L_D_v_CV_S_L_D     0.5632144 0.3776577 0.7468774   0.001 0.2713864

# R-squared
mean(apply(as.matrix(m3.2.2_SS_DS_SR[, 2:3]), 1, sum)/m3.2.2_SS_DS_SR[, 1])
# 0.8178032

# AICc
mean(m3.2.2_AICc)
# 24.89504

########
# Model 2B.1.3 of Summary file 2.
# raw_Model 3.2.3: Local population CV estimated with dominant-species in relation to 
#     alpha dominant species richness and precipitation.

m3.2.3_PR_DS_SR = matrix(NA, ncol=2, nrow=1000)
m3.2.3_SS_DS_SR = matrix(NA, ncol=3, nrow=1000)
m3.2.3_PR_DS_SR_names = c("CV_S_L_D_v_A_SR_D", "CV_S_L_D_v_MGP")
colnames(m3.2.3_PR_DS_SR) =          m3.2.3_PR_DS_SR_names
colnames(m3.2.3_SS_DS_SR) = c("SSY", m3.2.3_PR_DS_SR_names)
m3.2.3_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.2.3 = lm(tempda$CV_S_L_D~tempda$A_SR_D+tempda$MGP)
    m3.2.3_PR_DS_SR[i, 1:2] =   summary(m3.2.3)[[4]][2:3, 1]
    m3.2.3_SS_DS_SR[i, 1]   = sum(anova(m3.2.3)[2])
    m3.2.3_SS_DS_SR[i, 2:3] =     anova(m3.2.3)[2][1:2, ]
    m3.2.3_AICc[i]          =      AICc(m3.2.3)
}

c3.2.3 = cbind(apply(m3.2.3_PR_DS_SR, 2, mean),
               apply(m3.2.3_PR_DS_SR, 2, function(x) quantile(x, 0.1)),
               apply(m3.2.3_PR_DS_SR, 2, function(x) quantile(x, 0.9)),
               apply(m3.2.3_PR_DS_SR, 2, PRO_FUN))

s3.2.3 = rep(NA, 2)
for (i in 2:3) {
    SSper = mean(m3.2.3_SS_DS_SR[, i]
                 /m3.2.3_SS_DS_SR[, 1])
    s3.2.3[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.2.3 = cbind(c3.2.3, s3.2.3)
colnames(r3.2.3) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.2.3
#                         mean        Q10         Q90 P-value        SS
# CV_S_L_D_v_A_SR_D  0.3680261  0.0498576  0.66179635   0.073 0.2240672
# CV_S_L_D_v_MGP    -0.3984710 -0.7089344 -0.03540086   0.078 0.2014151

# R-squared
mean(apply(as.matrix(m3.2.3_SS_DS_SR[, 2:3]), 1, sum)/m3.2.3_SS_DS_SR[, 1])
# 0.4254823

# AICc
mean(m3.2.3_AICc)
# 37.02785

################################################################################
# Analyzing paths with general linear models (GLMs).
################################################################################

################################################################################
# Upscaling local population to regional community via regional population: pathway II.
# The following analyses were conducted with using dominant-species measures.
################################################################################

########
# Model 2B.2.1 of Summary file 2.
# raw_Model 3.4.1: Regional community CV estimated with all species in relation to
#     dominant-species estimates of regional population CV and regional species synchrony.

m3.4.1_PR_DS_SR = matrix(NA, ncol=2, nrow=1000)
m3.4.1_SS_DS_SR = matrix(NA, ncol=3, nrow=1000)
m3.4.1_PR_DS_SR_names = c("CV_C_R_v_PHY_S2C_R_DD", "CV_C_R_v_CV_S_R_D")
colnames(m3.4.1_PR_DS_SR) =          m3.4.1_PR_DS_SR_names
colnames(m3.4.1_SS_DS_SR) = c("SSY", m3.4.1_PR_DS_SR_names)
m3.4.1_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.4.1 = lm(tempda$CV_C_R~tempda$PHY_S2C_R_DD+tempda$CV_S_R_D)
    m3.4.1_PR_DS_SR[i, 1:2] =   summary(m3.4.1)[[4]][2:3, 1]
    m3.4.1_SS_DS_SR[i, 1]   = sum(anova(m3.4.1)[2])
    m3.4.1_SS_DS_SR[i, 2:3] =     anova(m3.4.1)[2][1:2, ]
    m3.4.1_AICc[i]          =      AICc(m3.4.1)
}

c3.4.1 = cbind(apply(m3.4.1_PR_DS_SR, 2, mean),
               apply(m3.4.1_PR_DS_SR, 2, function(x) quantile(x, 0.1)),
               apply(m3.4.1_PR_DS_SR, 2, function(x) quantile(x, 0.9)),
               apply(m3.4.1_PR_DS_SR, 2, PRO_FUN))

s3.4.1 = rep(NA, 2)
for (i in 2:3) {
    SSper = mean(m3.4.1_SS_DS_SR[, i]
                 /m3.4.1_SS_DS_SR[, 1])
    s3.4.1[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.4.1 = cbind(c3.4.1, s3.4.1)
colnames(r3.4.1) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.4.1
#                            mean       Q10       Q90 P-value        SS
# CV_C_R_v_PHY_S2C_R_DD 0.5931872 0.3566538 0.8084182   0.006 0.5239472
# CV_C_R_v_CV_S_R_D     0.3795639 0.0712059 0.6570829   0.062 0.1645287

# R-squared
mean(apply(as.matrix(m3.4.1_SS_DS_SR[, 2:3]), 1, sum)/m3.4.1_SS_DS_SR[, 1])
# 0.688476

# AICc
mean(m3.4.1_AICc)
# 30.13011

########
# Model 2B.2.2 of Summary file 2.
# raw_Model 3.4.2: Regional population CV in relation to gamma species richness,
#     local population CV and regional population synchrony with all using dominant-species estimates,
#     as well as temperature and precipitation.

m3.4.2_PR_DS_SR = matrix(NA, ncol=5, nrow=1000)
m3.4.2_SS_DS_SR = matrix(NA, ncol=6, nrow=1000)
m3.4.2_PR_DS_SR_names = c("CV_S_R_D_v_C_SR_D", "CV_S_R_D_v_PHY_S_L2R_DD",
                          "CV_S_R_D_v_CV_S_L_D", "CV_S_R_D_v_MGP", "CV_S_R_D_v_MGT")
colnames(m3.4.2_PR_DS_SR) =          m3.4.2_PR_DS_SR_names
colnames(m3.4.2_SS_DS_SR) = c("SSY", m3.4.2_PR_DS_SR_names)
m3.4.2_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.4.2 = lm(tempda$CV_S_R_D~tempda$C_SR_D+tempda$PHY_S_L2R_DD+tempda$CV_S_L_D+tempda$MGP+tempda$MGT)
    m3.4.2_PR_DS_SR[i, 1:5] =   summary(m3.4.2)[[4]][2:6, 1]
    m3.4.2_SS_DS_SR[i, 1]   = sum(anova(m3.4.2)[2])
    m3.4.2_SS_DS_SR[i, 2:6] =     anova(m3.4.2)[2][1:5, ]
    m3.4.2_AICc[i]          =      AICc(m3.4.2)
}

c3.4.2 = cbind(apply(m3.4.2_PR_DS_SR, 2, mean),
               apply(m3.4.2_PR_DS_SR, 2, function(x) quantile(x, 0.1)),
               apply(m3.4.2_PR_DS_SR, 2, function(x) quantile(x, 0.9)),
               apply(m3.4.2_PR_DS_SR, 2, PRO_FUN))

s3.4.2 = rep(NA, 5)
for (i in 2:6) {
    SSper = mean(m3.4.2_SS_DS_SR[, i]
                 /m3.4.2_SS_DS_SR[, 1])
    s3.4.2[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.4.2 = cbind(c3.4.2, s3.4.2)
colnames(r3.4.2) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.4.2
#                                 mean           Q10       Q90 P-value          SS
# CV_S_R_D_v_C_SR_D        0.005922554 -0.1557801249 0.1751827   0.474 0.206399931
# CV_S_R_D_v_PHY_S_L2R_DD  0.152304736  0.0001244777 0.3323480   0.100 0.398857526
# CV_S_R_D_v_CV_S_L_D      0.856845642  0.6769545265 1.0179472   0.000 0.358417028
# CV_S_R_D_v_MGP          -0.007178573 -0.2527881297 0.2377477   0.474 0.004505307
# CV_S_R_D_v_MGT           0.028470375 -0.2059225124 0.2770874   0.438 0.005178154

# R-squared
mean(apply(as.matrix(m3.4.2_SS_DS_SR[, 2:6]), 1, sum)/m3.4.2_SS_DS_SR[, 1])
# 0.9733579

# AICc
mean(m3.4.2_AICc)
# 56.15801

########
# Model 2B.2.3 of Summary file 2.
# raw_Model 3.4.3: Regional population CV in relation to gamma species richness,
#     local population CV and regional population synchrony with all using dominant-species estimates,
#     as well as temperature.

m3.4.3_PR_DS_SR = matrix(NA, ncol=4, nrow=1000)
m3.4.3_SS_DS_SR = matrix(NA, ncol=5, nrow=1000)
m3.4.3_PR_DS_SR_names = c("CV_S_R_D_v_C_SR_D", "CV_S_R_D_v_PHY_S_L2R_DD", "CV_S_R_D_v_CV_S_L_D", "CV_S_R_D_v_MGT")
colnames(m3.4.3_PR_DS_SR) =          m3.4.3_PR_DS_SR_names
colnames(m3.4.3_SS_DS_SR) = c("SSY", m3.4.3_PR_DS_SR_names)
m3.4.3_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.4.3 = lm(tempda$CV_S_R_D~tempda$C_SR_D+tempda$PHY_S_L2R_DD+tempda$CV_S_L_D+tempda$MGT)
    m3.4.3_PR_DS_SR[i, 1:4] =   summary(m3.4.3)[[4]][2:5, 1]
    m3.4.3_SS_DS_SR[i, 1]   = sum(anova(m3.4.3)[2])
    m3.4.3_SS_DS_SR[i, 2:5] =     anova(m3.4.3)[2][1:4, ]
    m3.4.3_AICc[i]          =      AICc(m3.4.3)
}

c3.4.3 = cbind(apply(m3.4.3_PR_DS_SR, 2, mean),
               apply(m3.4.3_PR_DS_SR, 2, function(x) quantile(x, 0.1)),
               apply(m3.4.3_PR_DS_SR, 2, function(x) quantile(x, 0.9)),
               apply(m3.4.3_PR_DS_SR, 2, PRO_FUN))

s3.4.3 = rep(NA, 4)
for (i in 2:5) {
    SSper = mean(m3.4.3_SS_DS_SR[, i]
                 /m3.4.3_SS_DS_SR[, 1])
    s3.4.3[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.4.3 = cbind(c3.4.3, s3.4.3)
colnames(r3.4.3) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.4.3
#                                mean          Q10       Q90 P-value          SS
# CV_S_R_D_v_C_SR_D       0.003398871 -0.134433741 0.1453558   0.477 0.206399931
# CV_S_R_D_v_PHY_S_L2R_DD 0.148544113  0.006255984 0.3095084   0.085 0.398857526
# CV_S_R_D_v_CV_S_L_D     0.859109307  0.695503514 0.9930114   0.000 0.358417028
# CV_S_R_D_v_MGT          0.032683446 -0.078943406 0.1522888   0.348 0.004926919

# R-squared
mean(apply(as.matrix(m3.4.3_SS_DS_SR[, 2:5]), 1, sum)/m3.4.3_SS_DS_SR[, 1])
# 0.9686014

# AICc
mean(m3.4.3_AICc)
# 28.68566

# delta_AICc
(28.68566 - 56.15801)
# -27.47235

########
# Model 2B.2.4 of Summary file 2.
# raw_Model 3.4.4: Regional population CV in relation to gamma species richness,
#     local population CV and regional population synchrony with all using dominant-species estimates.

m3.4.4_PR_DS_SR = matrix(NA, ncol=3, nrow=1000)
m3.4.4_SS_DS_SR = matrix(NA, ncol=4, nrow=1000)
m3.4.4_PR_DS_SR_names = c("CV_S_R_D_v_C_SR_D", "CV_S_R_D_v_PHY_S_L2R_DD", "CV_S_R_D_v_CV_S_L_D")
colnames(m3.4.4_PR_DS_SR) =          m3.4.4_PR_DS_SR_names
colnames(m3.4.4_SS_DS_SR) = c("SSY", m3.4.4_PR_DS_SR_names)
m3.4.4_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.4.4 = lm(tempda$CV_S_R_D~tempda$C_SR_D+tempda$PHY_S_L2R_DD+tempda$CV_S_L_D)
    m3.4.4_PR_DS_SR[i, 1:3] =   summary(m3.4.4)[[4]][2:4, 1]
    m3.4.4_SS_DS_SR[i, 1]   = sum(anova(m3.4.4)[2])
    m3.4.4_SS_DS_SR[i, 2:4] =     anova(m3.4.4)[2][1:3, ]
    m3.4.4_AICc[i]          =      AICc(m3.4.4)
}

c3.4.4 = cbind(apply(m3.4.4_PR_DS_SR, 2, mean),
               apply(m3.4.4_PR_DS_SR, 2, function(x) quantile(x, 0.1)),
               apply(m3.4.4_PR_DS_SR, 2, function(x) quantile(x, 0.9)),
               apply(m3.4.4_PR_DS_SR, 2, PRO_FUN))

s3.4.4 = rep(NA, 3)
for (i in 2:4) {
    SSper = mean(m3.4.4_SS_DS_SR[, i]
                 /m3.4.4_SS_DS_SR[, 1])
    s3.4.4[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.4.4 = cbind(c3.4.4, s3.4.4)
colnames(r3.4.4) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.4.4
#                               mean         Q10       Q90 P-value        SS
# CV_S_R_D_v_C_SR_D       0.01349308 -0.10905406 0.1389250   0.440 0.2063999
# CV_S_R_D_v_PHY_S_L2R_DD 0.15337180  0.02400091 0.3015812   0.057 0.3988575
# CV_S_R_D_v_CV_S_L_D     0.86290160  0.71136406 0.9847833   0.000 0.3584170

# R-squared
mean(apply(as.matrix(m3.4.4_SS_DS_SR[, 2:4]), 1, sum)/m3.4.4_SS_DS_SR[, 1])
# 0.9636745

# AICc
mean(m3.4.4_AICc)
# 15.56827

# delta_AICc
(15.56827 - 56.15801)
# -40.58974

########
# Model 2B.2.5 of Summary file 2.
# raw_Model 3.4.5: Regional population CV in relation to local population CV
#     and regional population synchrony with all using dominant-species estimates.

m3.4.5_PR_DS_SR = matrix(NA, ncol=2, nrow=1000)
m3.4.5_SS_DS_SR = matrix(NA, ncol=3, nrow=1000)
m3.4.5_PR_DS_SR_names = c("CV_S_R_D_v_PHY_S_L2R_DD", "CV_S_R_D_v_CV_S_L_D")
colnames(m3.4.5_PR_DS_SR) =          m3.4.5_PR_DS_SR_names
colnames(m3.4.5_SS_DS_SR) = c("SSY", m3.4.5_PR_DS_SR_names)
m3.4.5_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.4.5 = lm(tempda$CV_S_R_D~tempda$PHY_S_L2R_DD+tempda$CV_S_L_D)
    m3.4.5_PR_DS_SR[i, 1:2] =   summary(m3.4.5)[[4]][2:3, 1]
    m3.4.5_SS_DS_SR[i, 1]   = sum(anova(m3.4.5)[2])
    m3.4.5_SS_DS_SR[i, 2:3] =     anova(m3.4.5)[2][1:2, ]
    m3.4.5_AICc[i]          =      AICc(m3.4.5)
}

c3.4.5 = cbind(apply(m3.4.5_PR_DS_SR, 2, mean),
               apply(m3.4.5_PR_DS_SR, 2, function(x) quantile(x, 0.1)),
               apply(m3.4.5_PR_DS_SR, 2, function(x) quantile(x, 0.9)),
               apply(m3.4.5_PR_DS_SR, 2, PRO_FUN))

s3.4.5 = rep(NA, 2)
for (i in 2:3) {
    SSper = mean(m3.4.5_SS_DS_SR[, i]
                 /m3.4.5_SS_DS_SR[, 1])
    s3.4.5[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.4.5 = cbind(c3.4.5, s3.4.5)
colnames(r3.4.5) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.4.5
#                              mean        Q10       Q90 P-value        SS 
# CV_S_R_D_v_PHY_S_L2R_DD 0.1557220 0.02990628 0.3110633   0.044 0.5334051 
# CV_S_R_D_v_CV_S_L_D     0.8663531 0.73176593 0.9700122   0.000 0.4234015 

# R-squared
mean(apply(as.matrix(m3.4.5_SS_DS_SR[, 2:3]), 1, sum)/m3.4.5_SS_DS_SR[, 1])
# 0.9568066

# AICc
mean(m3.4.5_AICc)
# 8.683534

# delta_AICc
(8.683534 - 56.15801)
# -47.47448

########
# Model 2B.2.6 of Summary file 2.
# raw_Model 3.4.6: Local population CV estimated with dominant species 
#     in relation to alpha dominant species richness and precipitation.

m3.4.6_PR_DS_SR = matrix(NA, ncol=2, nrow=1000)
m3.4.6_SS_DS_SR = matrix(NA, ncol=3, nrow=1000)
m3.4.6_PR_DS_SR_names = c("CV_S_L_D_v_A_SR_D", "CV_S_L_D_v_MGP")
colnames(m3.4.6_PR_DS_SR) =          m3.4.6_PR_DS_SR_names
colnames(m3.4.6_SS_DS_SR) = c("SSY", m3.4.6_PR_DS_SR_names)
m3.4.6_AICc = rep(NA, 1000)
for (i in 1:1000) {
    tempda1 = subset(mcda, PatchNum == 2 & Group == i)
    tempda = tempda1
    for (j in 6:51) {
        tempda[, j] = scale(tempda1[,j ])[, 1]
    }
    
    m3.4.6 = lm(tempda$CV_S_L_D~tempda$A_SR_D+tempda$MGP)
    m3.4.6_PR_DS_SR[i, 1:2] =   summary(m3.4.6)[[4]][2:3, 1]
    m3.4.6_SS_DS_SR[i, 1]   = sum(anova(m3.4.6)[2])
    m3.4.6_SS_DS_SR[i, 2:3] =     anova(m3.4.6)[2][1:2, ]
    m3.4.6_AICc[i]          =      AICc(m3.4.6)
}

c3.4.6 = cbind(apply(m3.4.6_PR_DS_SR, 2, mean),
               apply(m3.4.6_PR_DS_SR, 2, function(x) quantile(x, 0.1)),
               apply(m3.4.6_PR_DS_SR, 2, function(x) quantile(x, 0.9)),
               apply(m3.4.6_PR_DS_SR, 2, PRO_FUN))

s3.4.6 = rep(NA, 2)
for (i in 2:3) {
    SSper = mean(m3.4.6_SS_DS_SR[, i]
                 /m3.4.6_SS_DS_SR[, 1])
    s3.4.6[i-1] = SSper
    print(paste("SS, ", SSper))
}

########
# Mean value and 10% and 90% quantiles of estimates, as well as P value and the propotion
# of variance explained by independent variables (SS).

r3.4.6 = cbind(c3.4.6, s3.4.6)
colnames(r3.4.6) = c("mean", "Q10", "Q90", "P-value", "SS")
r3.4.6
#                         mean        Q10         Q90 P-value        SS
# CV_S_L_D_v_A_SR_D  0.3680261  0.0498576  0.66179635   0.073 0.2240672
# CV_S_L_D_v_MGP    -0.3984710 -0.7089344 -0.03540086   0.078 0.2014151

# R-squared
mean(apply(as.matrix(m3.4.6_SS_DS_SR[, 2:3]), 1, sum)/m3.4.6_SS_DS_SR[, 1])
# 0.4254823

# AICc
mean(m3.4.6_AICc)
# 37.02785

