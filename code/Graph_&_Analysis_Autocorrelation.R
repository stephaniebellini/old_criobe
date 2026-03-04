################################################################################
########                Graph_&_Analysis_Autocorrelation                ########
################################################################################

################################################################################
# The following codes used to conduct autocorrelation analysis and showed no autocorrelation
# relationship for any surveyed site.

options(max.print=100000)

f_path = "/Users/yh_wang/Documents/Work_Code/R_Works/R_Meta_Com_191201/Manu_meta_Community/V07.6_Manu/V07_Dataset_and_R_codes"
setwd(f_path)

mcda = read.csv("Community_Data_21_Sites.csv", header=T, fileEncoding="GBK")
mlabel = read.csv("Meta_Community_CV_Dataset_P2_P3.csv", header=T)[, 1:5]
mlab = as.data.frame(t(as.matrix(mlabel[1:length(mlabel[, 1]), 3:5])), row.names=F, colnames=F)

# quartz(width=15, height=12, pointsize=8); par(mfrow=c(5, 5))

annual_cbm = tapply(mcda$CBM, list(mcda$Year, mcda$Site), mean)
colnames(annual_cbm)

################################################################################

quartz(height=11.69, width=8.27, type="pdf", family="Arial",
       file=paste0(f_path, "/Graph_&_Analysis_Autocorrelation.pdf"))
par(omi=c(0.98,1.18,0.98,0.98))
layout(rbind(c(1, 2, 3, 4), c(5, 6, 7, 8), c(9, 10, 11, 12),
             c(13, 14, 15, 16), c(17, 18, 19, 20), c(21, 22, 23, 24), c(25, 25, 25, 25)),
       heights=c(1.45, 1.45, 1.45, 1.45, 1.45, 1.45, 0.99))

for (i in 1:21) {
    
    par(mar=c(2, 2, 0, 0))
    acf(ts(annual_cbm[, i]), na.action = na.omit, xlim=c(1, 4), main="", ylim=c(-1, 1.2), axes=F, ann=F, lwd=8, lend="butt", col="grey50")
    box(lwd=0.75, lend="butt")
    
    ########
    
    if (i < 18) {
        axis(1, at=seq(1, 4, 1), labels=rep("",   4), cex.axis=0.75, lwd=0.75, lend="butt", tcl=-0.3, las=1)
    } else {
        axis(1, at=seq(1, 4, 1), labels=seq(1, 4, 1), cex.axis=0.75, lwd=0.75, lend="butt", tcl=-0.3, las=1, padj=-1.5)
        mtext(side=1, "Lag (Year)", cex=0.7, line=1.2)
    }
    
    if (i %% 4 == 1) {
        axis(2, at=seq(-1, 1, 0.5), labels=c("-1.0", "-0.5", "0.0", "0.5", "1.0"), cex.axis=0.75, lwd=0.75, lend="butt", tcl=-0.3, las=0, xpd=T, padj=1.5)
        # mtext(side=2, "ACF", cex=0.8)
    } else {
        axis(2, at=seq(-1, 1, 0.5), labels=rep("",      5), cex.axis=0.75, lwd=0.75, lend="butt", tcl=-0.3, las=0, xpd=T, padj=1.5)
    }
    
    # if (i < 9) {text(4, 1.1, paste0("S0", colnames(annual_cbm)[i]), adj=1)} else {text(4, 1.1, paste0("S", colnames(annual_cbm)[i]), adj=1)}
    if (i < 10) {text(4, 1.1, paste0("S0", seq(1, 21, 1)[i]), adj=1)} else {text(4, 1.1, paste0("S", seq(1, 21, 1)[i]), adj=1)}
    
    if (i == 13) {
        mtext(side=2, "Autocorrelation coefficient", cex=0.7, line=1.5, adj=-4.5)
    }
}

########

dev.off()


