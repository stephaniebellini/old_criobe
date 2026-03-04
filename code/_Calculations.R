################################################################################
########                         _Calculations                          ########
################################################################################

################################################################################
# Codes in this R script is used to calculate CVs, synchronies and species diveristy indices 
# across spatial scales as well as spatial distance between localities.
################################################################################

options(max.print=100000)

library(psych)
library(parallel)
library(snowfall)

f_path = "/Users/yh_wang/Documents/Work_Code/R_Works/R_Meta_Com_191201/Manu_meta_Community/V07.6_Manu/V07_Dataset_and_R_codes"
setwd(f_path)

mcda = read.csv("Community_Data_21_Sites.csv", header=T, fileEncoding="GBK")
mlabel = read.csv("Meta_Community_CV_Dataset_P2_P3.csv", header=T)[, 1:5]
mlab = as.data.frame(t(as.matrix(mlabel[1:length(mlabel[, 1]), 3:5])), row.names=F, colnames=F)

################################################################################
# raw Site Number in comparsion to Site number showed in Figure 1a
# raw Site Numer:
# 1  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21 22
# Site number showed in Figure 1a
# 1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21
################################################################################

################################################################################
# The following codes are used to calculate regional community CV and its components.
# The regional communities are constructed via randomly resampling local communities (surveyed sites)
# and the included local communities (surveyed sites) are listed in Patch1, Patch2 and Patch3.
# Patch3 is only used for the 3-local-community scenario
################################################################################

mcom_function = function(x) {
    temp_label = x[which(x!=0)]
    temp_data = mcda[!is.na(match(mcda$Site, temp_label)), ]
    
    temp_at1 = NULL
    temp_pr1 = NULL
    temp_mcom1 = NULL
    
    temp_comu1 = NULL
    temp_mpop1 = NULL
    
    temp_rsb = apply(temp_data[, 9:253], 2, sum, na.rm=T)/sum(temp_data[, 9:253], na.rm=T)
    temp_domi0 = ifelse(temp_rsb>=0.05, 1, 0)
    temp_udom0 = ifelse(temp_rsb>0.00 & temp_rsb<0.05, 1, 0)
    
    temp_domi1 = NULL
    temp_udom1 = NULL
    
    spe_tab0 = NULL
    com_tab0 = vector("list", length(unique(temp_label)))
    
    for (i in 1:length(unique(temp_label))) {
        temp_mcom1 = cbind(temp_mcom1, as.matrix(temp_data[!is.na(match(temp_data$Site, unique(temp_label)[i])), 9:253]))
        temp_at1 = cbind(temp_at1, as.matrix(temp_data[!is.na(match(temp_data$Site, unique(temp_label)[i])), 6]))
        temp_pr1 = cbind(temp_pr1, as.matrix(temp_data[!is.na(match(temp_data$Site, unique(temp_label)[i])), 7]))
        
        temp_comu0 = matrix(0, ncol=length(unique(temp_label)), nrow=245)
        temp_comu0[, i] = 1
        temp_comu1 = rbind(temp_comu1, temp_comu0)
        
        temp_mpop0 = diag(245)
        temp_mpop1 = rbind(temp_mpop1, temp_mpop0)
        
        temp_domi1 = c(temp_domi1, temp_domi0)
        temp_udom1 = c(temp_udom1, temp_udom0)
        
        spe_tab0 = rbind(spe_tab0, diag(1:245))
        com_tab0[[i]] = matrix(i, ncol=245, nrow=245)
    }
    
    spe_tab1 = NULL
    com_tab1 = superMatrix(com_tab0)
    for (i in 1:length(unique(temp_label))) {
        spe_tab1 = cbind(spe_tab1, spe_tab0)
    }
    
    temp_at1 = temp_at1[which(apply(temp_mcom1, 1, function(x)all(!is.na(x)))),]
    temp_pr1 = temp_pr1[which(apply(temp_mcom1, 1, function(x)all(!is.na(x)))),]
    temp_mcom1 = temp_mcom1[which(apply(temp_mcom1, 1, function(x)all(!is.na(x)))),]
    
    GST1 = apply(temp_at1, 2, mean)
    GSP1 = apply(temp_pr1, 2, mean)
    
    GST = mean(GST1)
    GSP = mean(GSP1)
    
    MCV_GST = sqrt(sum(cov(temp_at1)))/sum(GST1)
    MCV_GSP = sqrt(sum(cov(temp_pr1)))/sum(GSP1)
    
    PHY_GST = sqrt(sum(cov(temp_at1)))/sum(sqrt(diag(cov(temp_at1))))
    PHY_GSP = sqrt(sum(cov(temp_pr1)))/sum(sqrt(diag(cov(temp_pr1))))
    
    WCV_GST = sum(sqrt(diag(cov(temp_at1)))/sum(GST1))
    WCV_GSP = sum(sqrt(diag(cov(temp_pr1)))/sum(GSP1))
    
    CBM_MCOM = mean(apply(temp_mcom1, 1, sum))
    cov_mcom = var(temp_mcom1)
    
    matrix_com = temp_comu1%*%t(temp_comu1)
    matrix_pop = temp_mpop1%*%t(temp_mpop1)
    
    matrix_dd = temp_domi1%*%t(temp_domi1)
    matrix_du = temp_domi1%*%t(temp_udom1)
    matrix_uu = temp_udom1%*%t(temp_udom1)
    
    cov_comu = tapply(cov_mcom*matrix_com, list(com_tab1), sum)
    cov_mpop = tapply(cov_mcom*matrix_pop, list(spe_tab1), sum)
    
    CV_MCOM = sqrt(sum(cov_mcom)) / CBM_MCOM
    
    PHY_C_L2R = sqrt(sum(cov_mcom)) / sum(sqrt(cov_comu))
    PHY_S2C_R = sqrt(sum(cov_mcom)) / sum(sqrt(cov_mpop))
    
    
    WPHY_S2C_L = sum(sqrt(cov_comu)) / sum(sqrt(diag(cov_mcom)))
    WPHY_P_L2R = sum(sqrt(cov_mpop)) / sum(sqrt(diag(cov_mcom)))
    
    WCV_SSPE = sum(sqrt(diag(cov_mcom))/CBM_MCOM)
    WCV_COMU = WCV_SSPE * WPHY_S2C_L
    WCV_MPOP = WCV_SSPE * WPHY_P_L2R

    PHY_C_L2R_DD = sqrt(sum(cov_mcom*matrix_dd)) / sum(sqrt(cov_comu))
    PHY_C_L2R_DU = sqrt(sum(cov_mcom*matrix_du)) / sum(sqrt(cov_comu))
    PHY_C_L2R_UU = sqrt(sum(cov_mcom*matrix_uu)) / sum(sqrt(cov_comu))

    PHY_S2C_R_DD = sqrt(sum(cov_mcom*matrix_dd)) / sum(sqrt(cov_mpop))
    PHY_S2C_R_DU = sqrt(sum(cov_mcom*matrix_du)) / sum(sqrt(cov_mpop))
    PHY_S2C_R_UU = sqrt(sum(cov_mcom*matrix_uu)) / sum(sqrt(cov_mpop))

    WPHY_S2C_L_DD = sum(sqrt(tapply(cov_mcom*matrix_com*matrix_dd, list(com_tab1), sum))) / sum(sqrt(diag(cov_mcom)))
    WPHY_S2C_L_DU = sum(sqrt(tapply(cov_mcom*matrix_com*matrix_du, list(com_tab1), sum))) / sum(sqrt(diag(cov_mcom)))
    WPHY_S2C_L_UU = sum(sqrt(tapply(cov_mcom*matrix_com*matrix_uu, list(com_tab1), sum))) / sum(sqrt(diag(cov_mcom)))

    WPHY_P_L2R_DD = sum(sqrt(tapply(cov_mcom*matrix_pop*matrix_dd, list(spe_tab1), sum))) / sum(sqrt(diag(cov_mcom)))
    WPHY_P_L2R_DU = sum(sqrt(tapply(cov_mcom*matrix_pop*matrix_du, list(spe_tab1), sum))) / sum(sqrt(diag(cov_mcom)))
    WPHY_P_L2R_UU = sum(sqrt(tapply(cov_mcom*matrix_pop*matrix_uu, list(spe_tab1), sum))) / sum(sqrt(diag(cov_mcom)))

    WCV_COMU_DOMI = sum(sqrt(tapply(cov_mcom*matrix_com*matrix_dd, list(com_tab1), sum))) / CBM_MCOM
    WCV_COMU_UDOM = sum(sqrt(tapply(cov_mcom*matrix_com*matrix_uu, list(com_tab1), sum))) / CBM_MCOM

    WCV_MPOP_DOMI = sum(sqrt(tapply(cov_mcom*matrix_pop*matrix_dd, list(spe_tab1), sum))) / CBM_MCOM
    WCV_MPOP_UDOM = sum(sqrt(tapply(cov_mcom*matrix_pop*matrix_uu, list(spe_tab1), sum))) / CBM_MCOM
    
    WCV_SSPE_DOMI = sum(sqrt(diag(cov_mcom)*diag(matrix_dd)))/CBM_MCOM
    WCV_SSPE_UDOM = sum(sqrt(diag(cov_mcom)*diag(matrix_uu)))/CBM_MCOM

    return(as.data.frame(cbind(GST, GSP, MCV_GST, MCV_GSP, PHY_GST, PHY_GSP, WCV_GST, WCV_GSP, CBM_MCOM,
                               CV_MCOM, PHY_C_L2R, PHY_S2C_R, WPHY_S2C_L, WPHY_P_L2R, WCV_SSPE, WCV_COMU, WCV_MPOP,
                               PHY_C_L2R_DD, PHY_C_L2R_DU, PHY_C_L2R_UU, PHY_S2C_R_DD, PHY_S2C_R_DU, PHY_S2C_R_UU,
                               WPHY_S2C_L_DD, WPHY_S2C_L_DU, WPHY_S2C_L_UU, WPHY_P_L2R_DD,  WPHY_P_L2R_DU, WPHY_P_L2R_UU, 
                               WCV_COMU_DOMI, WCV_COMU_UDOM, WCV_MPOP_DOMI, 
                               WCV_MPOP_UDOM,  WCV_SSPE_DOMI,  WCV_SSPE_UDOM)))
}

sfInit(parallel=T, cpus=detectCores(), type="SOCK")

sfExport("mlab")
sfExport("mcda")
sfLibrary(psych)

result_mcv = sfLapply(mlab, mcom_function)

output_mcv = as.data.frame(matrix(NA, nrow=length(result_mcv), ncol=length(result_mcv[[1]]))) 
for (i in 1:length(result_mcv)) {
    output_mcv[i, ] = result_mcv[[i]]
}

colnames(output_mcv) = c("GST", "GSP", "MCV_GST", "MCV_GSP", "PHY_GST", "PHY_GSP", "WCV_GST", "WCV_GSP", "CBM_MCOM",
                         "CV_MCOM", "PHY_C_L2R", "PHY_S2C_R", "WPHY_S2C_L", "WPHY_P_L2R", "WCV_SSPE", "WCV_COMU", "WCV_MPOP",
                         "PHY_C_L2R_DD", "PHY_C_L2R_DU", "PHY_C_L2R_UU", "PHY_S2C_R_DD", "PHY_S2C_R_DU", "PHY_S2C_R_UU",
                         "WPHY_S2C_L_DD", "WPHY_S2C_L_DU", "WPHY_S2C_L_UU", "WPHY_P_L2R_DD", "WPHY_P_L2R_DU", "WPHY_P_L2R_UU", 
                         "WCV_COMU_DOMI", "WCV_COMU_UDOM", "WCV_MPOP_DOMI", 
                         "WCV_MPOP_UDOM",  "WCV_SSPE_DOMI",  "WCV_SSPE_UDOM")
# write.csv(output_mcv, "mcv.csv", row.names=F)

sfStop()

################################################################################
# The following code used to calculate species diversity indices across spatial scales
################################################################################

bds_function = function(x) {
    temp_label = x[which(x!=0)]
    temp_data = mcda[!is.na(match(mcda$Site, temp_label)), ]
    
    temp_mcom1 = array(NA, c(5, 245, length(temp_label)))
    for (i in 1:length(temp_label)) {
        temp_mcom1[,,i] = as.matrix(temp_data[which(temp_data$Site==temp_label[i]), 9:253])
    }
    
    if (any(which(is.na(apply(apply(temp_mcom1, c(1, 2), sum), 1, sum))))){
        temp_mcom2 = temp_mcom1[-which(is.na(apply(apply(temp_mcom1, c(1, 2), sum), 1, sum))),,]
    } else {
        temp_mcom2 = temp_mcom1
    }
    
    mcom_rsb0 = apply(temp_mcom2, 2, sum)/sum(apply(temp_mcom2, 2, sum))
    mcom_dom0 = ifelse(mcom_rsb0>=0.05, 1, 0)
    mcom_udm0 = ifelse(mcom_rsb0<0.05 & mcom_rsb0>0.00, 1, 0)
    
    comu_cbm0 = ifelse(temp_mcom2>=0, NA, NA)
    for (i in 1:245) {
        comu_cbm0[,i,] = apply(temp_mcom2, c(1, 3), sum)
    }
    
    mcom_rsb1 = temp_mcom2/comu_cbm0
    mcom_dom1 =  ifelse(temp_mcom2>=0, NA, NA)
    mcom_udm1 =  ifelse(temp_mcom2>=0, NA, NA)
    for (i in 1:length(temp_mcom2[, 1, 1])) {
        for (j in 1:length(temp_mcom2[1, 1, ])) {
            mcom_dom1[i, , j] = mcom_dom0
            mcom_udm1[i, , j] = mcom_udm0
        }
    }
    
    alpha_rich = mean(apply(apply(temp_mcom2>0, c(1, 3), sum), 1, mean))
    gamma_rich = mean(apply(apply(temp_mcom2, c(1, 2), sum)>0, 1, sum))
    beta_rich = gamma_rich/alpha_rich
    
    alpha_rich_dom = mean(apply(apply(mcom_rsb1*mcom_dom1>0, c(1,3), sum), 1, mean))
    gamma_rich_dom = mean(apply(apply(mcom_rsb1*mcom_dom1, c(1, 2), sum)>0, 1, sum))
    beta_rich_dom = gamma_rich_dom/alpha_rich_dom
    
    alpha_rich_udm = mean(apply(apply(mcom_rsb1*mcom_udm1>0, c(1,3), sum), 1, mean))
    gamma_rich_udm = mean(apply(apply(mcom_rsb1*mcom_udm1, c(1, 2), sum)>0, 1, sum))
    beta_rich_udm = alpha_rich_udm/gamma_rich_udm
    
    alpha_shwe = mean(apply(-apply(mcom_rsb1*log(mcom_rsb1), c(1, 3), sum, na.rm=T), 1, mean))
    alpha_shwe_dom = mean(apply(-apply((mcom_rsb1*mcom_dom1)*log(mcom_rsb1*mcom_dom1), c(1, 3), sum, na.rm=T), 1, mean))
    alpha_shwe_udm = mean(apply(-apply((mcom_rsb1*mcom_udm1)*log(mcom_rsb1*mcom_udm1), c(1, 3), sum, na.rm=T), 1, mean))
    
    mcom_rsb2 = apply(temp_mcom2, c(1, 2), sum)/apply(apply(temp_mcom2, c(1, 2), sum), 1, sum)
    gamma_shwe = mean(-apply(mcom_rsb2*log(mcom_rsb2), 1, sum, na.rm=T))
    gamma_shwe_dom = mean(-apply((mcom_rsb2*mcom_dom1[, , 1])*log(mcom_rsb2*mcom_dom1[, , 1]), 1, sum, na.rm=T))
    gamma_shwe_udm = mean(-apply((mcom_rsb2*mcom_udm1[, , 1])*log(mcom_rsb2*mcom_udm1[, , 1]), 1, sum, na.rm=T))
    
    beta_shwe = gamma_shwe/alpha_shwe
    beta_shwe_dom = gamma_shwe_dom/alpha_shwe_dom
    beta_shwe_udm = gamma_shwe_udm/alpha_shwe_udm
    
    alpha_efds = exp(alpha_shwe)
    alpha_efds_dom = exp(alpha_shwe_dom)
    alpha_efds_udm = exp(alpha_shwe_udm)
    
    gamma_efds = exp(gamma_shwe)
    gamma_efds_dom = exp(gamma_shwe_dom)
    gamma_efds_udm = exp(gamma_shwe_udm)
    
    beta_efds = gamma_efds/alpha_efds
    beta_efds_dom = gamma_efds_dom/alpha_efds_dom
    beta_efds_udm = gamma_efds_udm/alpha_efds_udm
    
    return(as.data.frame(cbind(alpha_rich, gamma_rich, beta_rich,
                               alpha_rich_dom, gamma_rich_dom, beta_rich_dom, 
                               alpha_rich_udm, gamma_rich_udm, beta_rich_udm,
                               alpha_shwe, alpha_shwe_dom, alpha_shwe_udm,
                               gamma_shwe, gamma_shwe_dom, gamma_shwe_udm,
                               beta_shwe, beta_shwe_dom, beta_shwe_udm,
                               alpha_efds, alpha_efds_dom, alpha_efds_udm,
                               gamma_efds, gamma_efds_dom, gamma_efds_udm,
                               beta_efds, beta_efds_dom, beta_efds_udm)))
}

sfInit(parallel=T, cpus=detectCores(), type="SOCK")

sfExport("mlab")
sfExport("mcda")

result_bds = sfLapply(mlab, bds_function)

output_bds = as.data.frame(matrix(NA, nrow=length(result_bds), ncol=length(result_bds[[1]]))) 
for (i in 1:length(result_bds)) {
    output_bds[i, ] = result_bds[[i]]
}

colnames(output_bds) = c("alpha_rich", "gamma_rich", "beta_rich",
                         "alpha_rich_dom", "gamma_rich_dom", "beta_rich_dom", 
                         "alpha_rich_udm", "gamma_rich_udm", "beta_rich_udm",
                         "alpha_shwe", "alpha_shwe_dom"," alpha_shwe_udm",
                         "gamma_shwe", "gamma_shwe_dom", "gamma_shwe_udm",
                         "beta_shwe", "beta_shwe_dom", "beta_shwe_udm",
                         "alpha_efds", "alpha_efds_dom", "alpha_efds_udm",
                         "gamma_efds", "gamma_efds_dom", "gamma_efds_udm",
                         "beta_efds", "beta_efds_dom", "beta_efds_udm")
# write.csv(output_bds, "bds.csv", row.names=F)

sfStop()

################################################################################
# The following code used to calculate the distance between sites
################################################################################

mlabel_1 = as.matrix(mlabel[, 3:5])
mlabel_2 = matrix(NA, ncol=3, nrow=17000)
for (i in 1:17000) { mlabel_2[i, ] = sort(mlabel_1[i, ])}
colnames(mlabel_2) = c("Patch1", "Patch2", "Patch3")

mlabel_2 = as.data.frame(mlabel_2)
for (i in 1:3) {mlabel_2[, i] = ifelse(mlabel_2[, i]==0, NA, mlabel_2[, i])}

Site_Lats = matrix(NA, ncol=3, nrow=17000)
Site_Lons = matrix(NA, ncol=3, nrow=17000)
Site_Dis  = matrix(NA, ncol=3, nrow=17000)

for (i in 1:21) {
    Site_Lats[which(mlabel_2[, 1] == unique(mcda$Site)[i]), 1] = unique(mcda$Lat[mcda$Site == unique(mcda$Site)[i]])*pi/180
    Site_Lats[which(mlabel_2[, 2] == unique(mcda$Site)[i]), 2] = unique(mcda$Lat[mcda$Site == unique(mcda$Site)[i]])*pi/180
    Site_Lats[which(mlabel_2[, 3] == unique(mcda$Site)[i]), 3] = unique(mcda$Lat[mcda$Site == unique(mcda$Site)[i]])*pi/180
    
    Site_Lons[which(mlabel_2[, 1] == unique(mcda$Site)[i]), 1] = unique(mcda$Lon[mcda$Site == unique(mcda$Site)[i]])*pi/180
    Site_Lons[which(mlabel_2[, 2] == unique(mcda$Site)[i]), 2] = unique(mcda$Lon[mcda$Site == unique(mcda$Site)[i]])*pi/180
    Site_Lons[which(mlabel_2[, 3] == unique(mcda$Site)[i]), 3] = unique(mcda$Lon[mcda$Site == unique(mcda$Site)[i]])*pi/180
}

Site_Dis[, 1] = 6371.0 * acos(cos(Site_Lons[,1])*cos(Site_Lons[,2])*cos(Site_Lats[, 1]-Site_Lats[, 2])+sin(Site_Lons[, 1])*sin(Site_Lons[, 2]))
Site_Dis[, 2] = 6371.0 * acos(cos(Site_Lons[,1])*cos(Site_Lons[,3])*cos(Site_Lats[, 1]-Site_Lats[, 3])+sin(Site_Lons[, 1])*sin(Site_Lons[, 3]))
Site_Dis[, 3] = 6371.0 * acos(cos(Site_Lons[,2])*cos(Site_Lons[,3])*cos(Site_Lats[, 2]-Site_Lats[, 3])+sin(Site_Lons[, 2])*sin(Site_Lons[, 3]))

DIS_AVG = apply(Site_Dis, 1, mean, na.rm=T)

################################################################################
# The following code used to output results
################################################################################

meta_cv_dataset = NULL
meta_cv_dataset$PatchNum     = mlabel$PatchNum # Number of surveyed sites
meta_cv_dataset$Group        = mlabel$Group # Randomly resampled groups of regional commnities. Each group contains 10 or 7 resampled regional communities for 2-local-community or 3-local-community scenarios, repectively.
meta_cv_dataset$Patch1       = mlabel$Patch1 # Resampled sites used to construct regional communities. Only Patch1 and Patch2 used in the 2-local-community scenario.
meta_cv_dataset$Patch2       = mlabel$Patch2
meta_cv_dataset$Patch3       = mlabel$Patch3
meta_cv_dataset$MGT          = output_mcv$GST # mean annual (only data from May to Oct were used) temperature 
meta_cv_dataset$MGP          = output_mcv$GSP # mean annual (only data from May to Oct were used) precipitation
meta_cv_dataset$CVT_L        = output_mcv$WCV_GST # local CV of annual temperature
meta_cv_dataset$CVP_L        = output_mcv$WCV_GSP # local CV of annual precipitation
meta_cv_dataset$PHYT_L2R     = output_mcv$PHY_GST # regional synchrony of annual temperature
meta_cv_dataset$PHYP_L2R     = output_mcv$PHY_GSP # regional synchrony of annual precipitation
meta_cv_dataset$CVT_R        = output_mcv$MCV_GST # regional CV of annual temperature
meta_cv_dataset$CVP_R        = output_mcv$MCV_GSP # regional CV of annual precipitation
meta_cv_dataset$A_SR         = output_bds$alpha_rich # alpha species richness
meta_cv_dataset$A_ER         = output_bds$alpha_efds # alpha effective species richness
meta_cv_dataset$B_SR         = output_bds$beta_rich # beta species richness
meta_cv_dataset$B_ER         = output_bds$beta_efds # beta effective species richness
meta_cv_dataset$C_SR         = output_bds$gamma_rich # gamma species richness
meta_cv_dataset$C_ER         = output_bds$gamma_efds # gamma effective species richness
meta_cv_dataset$A_SR_D       = output_bds$alpha_rich_dom # alpha dominant species richness
meta_cv_dataset$A_ER_D       = output_bds$alpha_efds_dom # alpha dominant effectvie species richness
meta_cv_dataset$B_SR_D       = output_bds$beta_rich_dom # beta dominant species richness
meta_cv_dataset$B_ER_D       = output_bds$beta_efds_dom # beta dominant effectvie species richness
meta_cv_dataset$C_SR_D       = output_bds$gamma_rich_dom # gamma dominant species richness
meta_cv_dataset$C_ER_D       = output_bds$gamma_efds_dom # gamma dominant effectvie species richness
meta_cv_dataset$CV_S_L       = output_mcv$WCV_SSPE # local population CV
meta_cv_dataset$PHY_S2C_L    = output_mcv$WPHY_S2C_L # local species synchrony
meta_cv_dataset$CV_C_L       = output_mcv$WCV_COMU # local community CV
meta_cv_dataset$PHY_C_L2R    = output_mcv$PHY_C_L2R # regional community synchrony
meta_cv_dataset$PHY_S_L2R    = output_mcv$WPHY_P_L2R # regional population synchrony
meta_cv_dataset$CV_S_R       = output_mcv$WCV_MPOP # regional population CV
meta_cv_dataset$PHY_S2C_R    = output_mcv$PHY_S2C_R # regional species synchrony
meta_cv_dataset$CV_S_L_D     = output_mcv$WCV_SSPE_DOMI # dominant-species local population CV
meta_cv_dataset$PHY_S2C_L_DD = output_mcv$WPHY_S2C_L_DD # local dominant species synchrony
meta_cv_dataset$CV_C_L_D     = output_mcv$WCV_COMU_DOMI # dominant-species local community CV
meta_cv_dataset$PHY_C_L2R_DD = output_mcv$PHY_C_L2R_DD # dominant-species regional community synchrony
meta_cv_dataset$PHY_S_L2R_DD = output_mcv$WPHY_P_L2R_DD # dominant-species regional population synchrony
meta_cv_dataset$CV_S_R_D     = output_mcv$WCV_MPOP_DOMI # dominant-species regional population CV
meta_cv_dataset$PHY_S2C_R_DD = output_mcv$PHY_S2C_R_DD # regional dominant species synchrony
meta_cv_dataset$CV_C_R       = output_mcv$CV_MCOM # regional community CV
meta_cv_dataset$PHY_C_L2R_DU = output_mcv$PHY_C_L2R_DU # regional community synchrony estimated with synchronous dynamics between dominant and subdominant species
meta_cv_dataset$PHY_C_L2R_UU = output_mcv$PHY_C_L2R_UU # subdominant-species regional community synchrony
meta_cv_dataset$PHY_S2C_R_DU = output_mcv$PHY_S2C_R_DU # regional species synchrony estimated with synchronous dynamics between dominant and subdominant species
meta_cv_dataset$PHY_S2C_R_UU = output_mcv$PHY_S2C_R_UU # regional subdominant species synchrony
meta_cv_dataset$PHY_S2C_L_DU = output_mcv$WPHY_S2C_L_DU # local species synchrony estimated with synchronous dynamics between dominant and subdominant species
meta_cv_dataset$PHY_S2C_L_UU = output_mcv$WPHY_S2C_L_UU # local subdominant species synchrony
meta_cv_dataset$PHY_S_L2R_DU = output_mcv$WPHY_P_L2R_DU # regional population synchrony estimated with synchronous dynamics between dominant and subdominant species
meta_cv_dataset$PHY_S_L2R_UU = output_mcv$WPHY_P_L2R_UU # subdominant species regional population synchrony
meta_cv_dataset$CV_C_L_U     = output_mcv$WCV_COMU_UDOM # subdominant-species local community CV
meta_cv_dataset$CV_S_R_U     = output_mcv$WCV_MPOP_UDOM # subdominant-species regional population CV
meta_cv_dataset$CV_S_L_U     = output_mcv$WCV_SSPE_UDOM # subdominant-species local population CV
meta_cv_dataset$CBM_MCOM     = output_mcv$CBM_MCOM # regional community biomass
meta_cv_dataset$DIS_AVG      = DIS_AVG # mean spatial distance

################################################################################
# Outputting calculated results
# write.csv(meta_cv_dataset, "meta_cv_dataset.csv", row.names=F)


