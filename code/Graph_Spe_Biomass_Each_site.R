################################################################################
########                  Graph_Spe_Biomass_Each_site                   ########
################################################################################

########
# The following used to conduct time series of species biomass in each surveyed site.
# This figure can be found in Appendix 1-Figure 1

options(max.print=100000)

f_path = "/Users/yh_wang/Documents/Work_Code/R_Works/R_Meta_Com_191201/Manu_meta_Community/V07.6_Manu/V07_Dataset_and_R_codes"
setwd(f_path)

################################################################################

################################################################################
# raw Site Number in comparsion to Site number showed in Figure 1a
# raw Site Numer:
# 1  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21 22
# Site number showed in Figure 1a
# 1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21
################################################################################

mcda = read.csv("Community_Data_21_Sites.csv", header=T, fileEncoding="GBK")
mlabel = subset(read.csv("Meta_Community_CV_Dataset_P2_P3.csv", header=T)[, 1:5], PatchNum==2)

################################################################################
# The following codes are used to determine dominant species and subdominant species.
# Finial results can be found in "spe_du_label.csv", in which, species defined as dominant species
# for regional communities and local communities were marked with "1" (red), species defined as
# dominant species for only local communities were marked with "2" (blue), and subdominant species
# were marked with "3" (green). These resutls were showed in Appendix 1-Figure 1.
################################################################################

dom_label = NULL
for (i in 1:1000) {
    # i = 1
    templabel1 = subset(mlabel, Group==i)
    for (j in 1:10) {
        # j = 1
        templabel2 = c(templabel1[j, ]$Patch1, templabel1[j, ]$Patch2)
        
        temp_data1_0 = mcda[which(!is.na(match(mcda$Site, templabel2[1]))), ]
        temp_data2_0 = mcda[which(!is.na(match(mcda$Site, templabel2[2]))), ]
        
        temp_lab = apply(temp_data1_0[, 9:253], 1, function(x)all(!is.na(x))) * apply(temp_data2_0[, 9:253], 1, function(x)all(!is.na(x)))
        
        temp_data1_1 = temp_data1_0[which(temp_lab==1), ]
        temp_data2_1 = temp_data2_0[which(temp_lab==1), ]
        
        ########
        
        temp_label_1 = temp_data1_1[1, ]; temp_label_1$CBM = i; names(temp_label_1)[8] = "mcom_Group"
        temp_label_2 = temp_data2_1[1, ]; temp_label_2$CBM = i; names(temp_label_2)[8] = "mcom_Group"
        
        temp_label_1[, 9:253] = ifelse(apply(temp_data1_1[, 9:253], 2, sum) / (sum(temp_data1_1[, 9:253]) + sum(temp_data2_1[, 9:253])) >= 0.05, 1, 0)
        temp_label_2[, 9:253] = ifelse(apply(temp_data2_1[, 9:253], 2, sum) / (sum(temp_data1_1[, 9:253]) + sum(temp_data2_1[, 9:253])) >= 0.05, 1, 0)
        
        dom_label = rbind(dom_label, temp_label_1, temp_label_2)
    }
}

# write.csv(dom_label, "dom_label.csv", row.names=F)
# dom_label = read.csv("dom_label.csv", header=T)

################################################################################
# domspe_lab: dominant species for regional communities, in which, species defined 
# as dominant species for at least 1 regional community were marked with "1", otherwise, "0".

domspe_lab = NULL
for (i in unique(dom_label$Site)){
    # i = 21
    temp_data = subset(dom_label, Site==i)
    
    temp_l = temp_data[1, ]

    temp_l[, 9:253] = ifelse(apply(temp_data[, 9:253], 2, sum)>0, 1, 0)
    domspe_lab = rbind(domspe_lab, temp_l)
}

# write.csv(domspe_lab, "domspe_lab.csv", row.names=F)
# domspe_lab = read.csv("domspe_lab.csv", header=T)

################################################################################
# domspe_loc: dominant species for local communities (surveyed sites), in which, species defined
# as dominant species were marked with "1", otherwise, "0".

domspe_loc = NULL
for (i in unique(mcda$Site)) {
    # i = 1
    temp_data = subset(mcda, mcda$Site == i)
    temp_l = temp_data[1, ]
    temp_l[, 9:253] = ifelse(apply(temp_data[, 9:253], 2, function(x)sum(x, na.rm=T)) / sum(temp_data[, 9:253], na.rm=T) >=0.05, 1, 0)

    domspe_loc = rbind(domspe_loc, temp_l)
}

# write.csv(domspe_loc, "domspe_loc.csv", row.names=F)
# domspe_loc = read.csv("domspe_loc.csv", header=T)

################################################################################
# spe_du_label: dominant species label, in which, species defined as dominant species
# for regional communities and local communities were marked with "1" (red), species defined as
# dominant species for only local communities were marked with "2" (blue), and subdominant species
# were marked with "3" (green).

spe_du_label = NULL
for (i in unique(domspe_lab$Site)) {
    # i = 1
    temp_da1 = subset(domspe_lab, domspe_lab$Site==i)
    temp_da2 = subset(domspe_loc, domspe_loc$Site==i)
    
    spe_l1 = temp_da1[1, ]
    
    spe_l1[, 9:253] = ifelse(temp_da1[, 9:253]==1 & temp_da2[, 9:253]==1, 1, ifelse(temp_da1[, 9:253]==0 & temp_da2[, 9:253]==1, 2, 3))
    spe_du_label = rbind(spe_du_label, spe_l1)
}

# write.csv(spe_du_label, "spe_du_label.csv", row.names=F)
# spe_du_label = read.csv("spe_du_label.csv", header=T)

################################################################################
################################################################################

spe_du_label = read.csv("spe_du_label.csv", header=T)

################################################################################
# Showing results in figure, which can be found in Supplementary file 1-Figure 1.

# quartz(width=32, height=26, pointsize=20); par(mfrow=c(6, 4))
quartz(height=11.69, width=8.27, type="pdf", family="Arial",
       file=paste0(f_path, "/Graph_Spe_Biomass_Each_site.pdf"))
par(omi=c(0.98,1.18,0.98,0.98))
layout(rbind(c(1, 2, 3, 4), c(5, 6, 7, 8), c(9, 10, 11, 12),
             c(13, 14, 15, 16), c(17, 18, 19, 20), c(21, 22, 23, 24), c(25, 25, 25, 25)),
       heights=c(1.45, 1.45, 1.45, 1.45, 1.45, 1.45, 0.99))

################################################################################
# row_1

########
# plot S01

for (h in 1:21) {
    # h = 1
    id = sort(unique(mcda$Site))[h]
    ids = seq(1,21,1)[h]
    
    temp_mcda1 = subset(mcda, Site == id)
    temp_mcda = temp_mcda1[which(apply(temp_mcda1[, 9:253], 1, function(x)!all(is.na(x)))),]
    temp_dslb = subset(spe_du_label, Site==id)

    col_id = temp_dslb; col_id[, 9:253] = ifelse(temp_dslb[, 9:253]==1, "firebrick2",
                                                 ifelse(temp_dslb[, 9:253]==2, "dodgerblue1", "darkgreen"))
    pch_id = temp_dslb; pch_id[, 9:253] = ifelse(temp_dslb[, 9:253]==1, 5, 
                                                 ifelse(temp_dslb[, 9:253]==2, 0, 1))
    which(col_id[, 9:253]=="firebrick2")
    which(pch_id[, 9:253]==5)
    
    par(mar=c(2, 2, 0, 0))
    plot(0, 0, ylim=c(0, 200), xlim=c(0, 4), ann=F, axes=F, type="n")
    box(lwd=0.75, lend="butt")
    
    if (h %% 4 == 1) {
        axis(2, at=seq(0, 200, 50), labels=seq(0, 200, 50), cex.axis=0.75, lwd=0.75, lend="butt", tcl=-0.3, las=0, xpd=T, padj=1.5)
    } else {
        axis(2, at=seq(0, 200, 50), labels=rep("", 5), cex.axis=0.75, lwd=0.75, lend="butt", tcl=-0.3, las=0, xpd=T, padj=1.5)
    }
    
    if (h < 18) {
        axis(1, at=seq(0, 4, 1), labels=rep("", 5), cex.axis=0.75, lwd=0.75, lend="butt", tcl=-0.3, las=1)
    } else {
        axis(1, at=seq(0, 4, 1), labels=seq(2012, 2016, 1), cex.axis=0.75, lwd=0.75, lend="butt", tcl=-0.3, las=1, padj=-1.5)
    }
    
    # subdominant species
    for (i in 9:253) {
        temp_year = c(temp_mcda$Year-2012)
        
        temp_clid = col_id[, i]
        temp_pcid = pch_id[, i]
        
        temp_spbm1 = temp_mcda[, i]
        if (all(is.na(temp_spbm1))) {
            temp_spbm = rep(NA, 5)
        } else {
            temp_spbm = temp_spbm1
        }
        
        if (all(is.na(temp_spbm))) {
            next
        } else if (temp_clid=="darkgreen") {
            points(temp_spbm~temp_year, col=temp_clid, pch=temp_pcid)
            lines(temp_spbm~temp_year, col=temp_clid)
        }
    }

    # local dominant species
    for (i in 9:253) {
        temp_year = c(temp_mcda$Year-2012)
        
        temp_clid = col_id[, i]
        temp_pcid = pch_id[, i]
        
        temp_spbm1 = temp_mcda[, i]
        if (all(is.na(temp_spbm1))) {
            temp_spbm = rep(NA, 5)
        } else {
            temp_spbm = temp_spbm1
        }
        
        if (all(is.na(temp_spbm))) {
            next
        } else if (temp_clid=="firebrick2") {
            points(temp_spbm~temp_year, col=temp_clid, pch=temp_pcid)
            lines(temp_spbm~temp_year, col=temp_clid)
        }
    }
    
    # regional dominant species
    for (i in 9:253) {
        temp_year = c(temp_mcda$Year-2012)
        
        temp_clid = col_id[, i]
        temp_pcid = pch_id[, i]
        
        temp_spbm1 = temp_mcda[, i]
        if (all(is.na(temp_spbm1))) {
            temp_spbm = rep(NA, 5)
        } else {
            temp_spbm = temp_spbm1
        }
        
        if (all(is.na(temp_spbm))) {
            next
        } else if (temp_clid=="dodgerblue1") {
            points(temp_spbm~temp_year, col=temp_clid, pch=temp_pcid)
            lines(temp_spbm~temp_year, col=temp_clid)
        }
    }
    
    if (ids == 4) {
        points(0.1, 160, pch=0, col="dodgerblue1"); text(0.3, 160, "Local dom. spe.", adj=0)
        points(0.1, 140, pch=5, col="firebrick2");  text(0.3, 140, "Regional dom. spe.", adj=0)
        points(0.1, 120, pch=1, col="darkgreen"); text(0.3, 120, "Subdominant spe.", adj=0)
    }
    
    if (ids < 10) {
        text(4, 190, paste0("S0", ids), adj=1, cex=1.5)
    } else {
        text(4, 190, paste0("S", ids), adj=1, cex=1.5)
    }
    
    if (h == 13) {
        mtext(side=2, expression(paste("Species biomass", italic(" (g m")^-2, ")")), line=1.6, xpd=T, adj=-1.3)
    }
    
    if (h > 17) {
        mtext(side=1, "Year", line=1.6, xpd=T)
    }
    
}

########

dev.off()



