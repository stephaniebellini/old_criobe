################################################################################
########           Graph_&_Analysis_All-spe_Diversity_effects           ########
################################################################################

################################################################################
# The following codes are used to analyze the impacts of species diversity indices on CVs and synchronies
# across spatial scales with using all-species measures as well as local species synchrony estimated with all species
# in relation to local precipiation variability and local population CV estimated with all species in relation
# to precipiation.
# The following results can be found in Figure 4.

options(max.print=10000)

f_path = "/Users/yh_wang/Documents/Work_Code/R_Works/R_Meta_Com_191201/Manu_meta_Community/V07.6_Manu/V07_Dataset_and_R_codes"
setwd(f_path)

mccv = read.csv("Meta_Community_CV_Dataset_P2_P3.csv", header=T)
names(mccv)

################################################################################
# This function (PRO_FUN) is used to calculte "P value".

PRO_FUN = function(x) {
    if (mean(x, na.rm=T)<=0) {return(sum(x>0, na.rm=T)/length(which(!is.na(x))))}
    else if (mean(x, na.rm=T)>0) {return(sum(x<0, na.rm=T)/length(which(!is.na(x))))}
}

mcda = mccv[, c(1:51)]; length(names(mcda))
dcda = subset(mcda, PatchNum==2)
dcda$CV_DOM_SCM = dcda$PHY_C_L2R_DD * dcda$CV_C_L_D # dominant-species regional community CV estimated with upscaling pathway of aggregating local communities: pathway I
dcda$CV_DOM_SMM = dcda$PHY_S2C_R_DD * dcda$CV_S_R_D # dominant-species regional community CV estimated with upscaling pathway of organizing regional populations: pathway II

################################################################################
################################################################################

# quartz(height=11.69, width=8.27, type="pdf", family="Arial", pointsize=12, 
#        file=paste0(f_path, "/Graph_&_Analysis_All-spe_Diversity_effects.pdf"))
# par(omi=c(0.98,1.735,0.98,1.735))
# (8.27-0.98*2)/4; (11.69-0.98*2)/6
# layout(rbind(c(1,2,3,4), c(5,6,7,8), c(9,10,11,12),
#              c(13,14,15,16), c(17,18,19,20), c(21,22,23,24)),
#        heights=c(1.577, 1.577, 1.577, 1.577, 1.577, 1.845))
quartz(height=7.6, width=7.6, type="jpg", family="Arial", pointsize=12, dpi=1000,
       file=paste0(f_path, "/Graph_&_Analysis_All-spe_Diversity_effects.jpg"))
par(omi=c(0.2,0.2,0.2,0.2))
# layout(rbind(c(1,2),
#              c(3,4),
#              c(5,6),
#              c(7,8)),
#        heights=c(2.4, 2.4, 2.4, 2.4))
layout(rbind(c(1,2,3), c(4,5,6), c(7,8,9)), heights=c(2.4, 2.4, 2.4))

# layout.show(24)

########
# Graph_(a)_CV_C_R~C_ER: Regional community CV in relation to gamma effective species richness with both using all-species estimates

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$CV_C_R~dcda$C_ER, xlim=c(3, 16), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(4, 16, 4), labels=c("4", "8", "12", "16"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)

mtext(side=1, "Gamma effective species richness", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(all-species measures, D"^gamma, ")")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("Regional community CV")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measures, CV"^"C,R", ")")), cex=0.7, line=1.4)

points(dcda$CV_C_R~dcda$C_ER, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$C_ER), max(dcda$C_ER))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_C_R~teda$C_ER)
    tece = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 3] = summary(temd)[[8]]
    lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
          lwd=0.5, col="#00000010", lend="butt")
}

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, lend="butt", col="grey50", lty=5)
rect(0,   -1, 700, -0.01, col="white", border="white", lwd=0); box()

# R-squared
mean(PR_PLOTA[, 3])
# 0.077

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.463

text(16.0, 1.15, "(a)", adj=1, cex=1.5)
text(3.0, 1.15, expression(paste(italic("P"["+E"]), " = 0.463")), adj=0, cex=1.5)
text(3.0, 0.95, expression(paste(bar(italic("R"^2)), " = 0.08")), adj=0, cex=1.5)

########
# Graph_(b)_CV_S_R~C_ER: Regional population CV in relation to gamma effective species richness with both using all-species estimates

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$CV_S_R~dcda$C_ER, xlim=c(3, 16), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(4, 16, 4), labels=c("4", "8", "12", "16"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)

mtext(side=1, "Gamma effective species richness", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(all-species measures, D"^gamma, ")")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("Regional population CV")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measures, CV"^"P,R", ")")), cex=0.7, line=1.4)

points(dcda$CV_S_R~dcda$C_ER, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$C_ER), max(dcda$C_ER))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_S_R~teda$C_ER)
    tece = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 3] = summary(temd)[[8]]
    lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
          lwd=0.5, col="#00000010", lend="butt")
}

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, lend="butt")
rect(0,   -1, 700, -0.01, col="white", border="white", lwd=0); box()

# R-squared
mean(PR_PLOTA[, 3])
# 0.194 

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.064

text(16.0, 1.15, "(b)", adj=1, cex=1.5)
text(3.0, 0.25, expression(paste(italic("P"["-E"]), " = 0.064")), adj=0, cex=1.5)
text(3.0, 0.05, expression(paste(bar(italic("R"^2)), " = 0.19")), adj=0, cex=1.5)

########
# Graph_(c)_PHY_S2C_R~C_ER: Regional species synchrony in relation to gamma effective species richness with both using all-species estimates

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$PHY_S2C_R~dcda$C_ER, xlim=c(3, 16), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(4, 16, 4), labels=c("4", "8", "12", "16"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)

mtext(side=1, "Gamma effective species richness", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(all-species measures, D"^gamma, ")")), cex=0.7, line=2.8)
mtext(side=2, "Regional species synchrony", cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measures, ", "\U03c6"^"P\U2192", ""^"C,R", ")")), cex=0.7, line=1.4)

points(dcda$PHY_S2C_R~dcda$C_ER, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$C_ER), max(dcda$C_ER))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$PHY_S2C_R~teda$C_ER)
    tece = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 3] = summary(temd)[[8]]
    lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
          lwd=0.5, col="#00000010", lend="butt")
}

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, lend="butt", col="grey50", lty=5)
rect(0,   -1, 700, -0.01, col="white", border="white", lwd=0); box()
rect(0, 1.01, 700,     2, col="white", border="white", lwd=0); box()

# R-squared
mean(PR_PLOTA[, 3])
# 0.172

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.194

text(16.0, 1.15, "(c)", adj=1, cex=1.5)
text(3.0, 1.15, expression(paste(italic("P"["+E"]), " = 0.194")), adj=0, cex=1.5)
text(3.0, 0.95, expression(paste(bar(italic("R"^2)), " = 0.17")), adj=0, cex=1.5)

########
# Graph_(d)_PHY_C_L2R~B_ER: Regional community synchrony in relation to beta effective species richness with both using all-species estimates

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$PHY_C_L2R~dcda$B_ER, xlim=c(1, 2.5), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(1, 2.5, 0.5), labels=c("1.0", "1.5", "2.0", "2.5"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)

mtext(side=1, "Beta effective species richness", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(all-species measure, D"^beta, ")")), cex=0.7, line=2.8)
mtext(side=2, "Regional community synchrony", cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measure, ", "\U03c6"^"C,L\U2192",""^"R", ")")), cex=0.7, line=1.4)

points(dcda$PHY_C_L2R~dcda$B_ER, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$B_ER), max(dcda$B_ER))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$PHY_C_L2R~teda$B_ER)
    tece = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 3] = summary(temd)[[8]]
    lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
          lwd=0.5, col="#00000010", lend="butt")
}

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, lend="butt", col="grey50", lty=5)
rect(0,   -1, 700, -0.01, col="white", border="white", lwd=0); box()
rect(0, 1.01, 700,     2, col="white", border="white", lwd=0); box()

# R-squared
mean(PR_PLOTA[, 3])
# 0.114

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.477

text(2.5, 0.05, "(d)", adj=1, cex=1.5)
text(1.0, 0.25, expression(paste(italic("P"["-E"]), " = 0.477")), adj=0, cex=1.5)
text(1.0, 0.05, expression(paste(bar(italic("R"^2)), " = 0.11")), adj=0, cex=1.5)

########
# Graph_(e)_CV_C_L~A_ER: Local community CV in relation to alpha effective species richness with both using all-species estimates

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$CV_C_L~dcda$A_ER, xlim=c(2.0, 12), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(3, 12, 3), labels=c("3", "6", "9", "12"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)

mtext(side=1, "Alpha effective species richness", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(all-species measure, D"^alpha, ")")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("Local community CV")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measure, CV"^"C,L", ")")), cex=0.7, line=1.4)

points(dcda$CV_C_L~dcda$A_ER, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$A_ER), max(dcda$A_ER))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_C_L~teda$A_ER)
    tece = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 3] = summary(temd)[[8]]
    lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
          lwd=0.5, col="#00000010", lend="butt")
}

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, lend="butt", col="grey50", lty=5)
rect(0,   -1, 700, -0.01, col="white", border="white", lwd=0); box()

# R-squared
mean(PR_PLOTA[, 3])
# 0.070

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.482

text(12.0, 1.15, "(e)", adj=1, cex=1.5)
text(2.0, 1.15, expression(paste(italic("P"["-E"]), " = 0.482")), adj=0, cex=1.5)
text(2.0, 0.95, expression(paste(bar(italic("R"^2)), " = 0.07")), adj=0, cex=1.5)

########
# Graph_(f)_CV_S_L~A_ER: Local population CV in relation to alpha effective species richness with both using all-species estimates

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$CV_S_L~dcda$A_ER, xlim=c(2.0, 12), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(3, 12, 3), labels=c("3", "6", "9", "12"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)

mtext(side=1, "Alpha effective species richness", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(all-species measure, D"^alpha, ")")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("Local population CV ")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measure, CV"^"P,L", ")")), cex=0.7, line=1.4)

points(dcda$CV_S_L~dcda$A_ER, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$A_ER), max(dcda$A_ER))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_S_L~teda$A_ER)
    tece = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 3] = summary(temd)[[8]]
    lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
          lwd=0.5, col="#00000010", lend="butt")
}

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, lend="butt")
rect(0,   -1, 700, -0.01, col="white", border="white", lwd=0); box()

# R-squared
mean(PR_PLOTA[, 3])
# 0.220

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.050

text(12.0, 1.15, "(f)", adj=1, cex=1.5)
text(2.0, 0.25, expression(paste(italic("P"["-E"]), " = 0.050")), adj=0, cex=1.5)
text(2.0, 0.05, expression(paste(bar(italic("R"^2)), " = 0.22")), adj=0, cex=1.5)

########
# Graph_(g)_PHY_S2C_L~A_ER: Local species synchrony in relation to alpha effective species richness with both using all-species estimates

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$PHY_S2C_L~dcda$A_ER, xlim=c(2.0, 12), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(3, 12, 3), labels=c("3", "6", "9", "12"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)

mtext(side=1, "Alpha effective species richness", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(all-species measure, D"^alpha, ")")), cex=0.7, line=2.8)
mtext(side=2, "Local species synchrony", cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measure,", "\U03c6"^"P\U2192", ""^"C,L", ")")), cex=0.7, line=1.4)

points(dcda$PHY_S2C_L~dcda$A_ER, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$A_ER), max(dcda$A_ER))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$PHY_S2C_L~teda$A_ER)
    tece = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 3] = summary(temd)[[8]]
    lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
          lwd=0.5, col="#00000010", lend="butt")
}

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, lend="butt")
rect(0,   -1, 700, -0.01, col="white", border="white", lwd=0); box()

# R-squared
mean(PR_PLOTA[, 3])
# 0.242

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.039

text(12.0, 1.15, "(g)", adj=1, cex=1.5)
text(2.0, 1.15, expression(paste(italic("P"["+E"]), " = 0.039")), adj=0, cex=1.5)
text(2.0, 0.95, expression(paste(bar(italic("R"^2)), " = 0.24")), adj=0, cex=1.5)

########
# Graph_(h)_PHY_S2C_L~CVP_L: Local species synchrony estimated with all species in relation to local precipitation CV

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$PHY_S2C_L~dcda$CVP_L, xlim=c(0.1, 0.4), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0.1, 0.4, 0.1), labels=c("0.1", "0.2", "0.3", "0.4"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)

mtext(side=1, "Local precipitation variability", cex=0.7, line=1.4)
mtext(side=1, expression(paste(" (CV"["P"]^"L", ")")), cex=0.7, line=2.8)
mtext(side=2, "Local species synchrony", cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measure, ", "\U03c6"^"P\U2192", ""^"C,L", ")")), cex=0.7, line=1.4)

points(dcda$PHY_S2C_L~dcda$CVP_L, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$CVP_L), max(dcda$CVP_L))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$PHY_S2C_L~teda$CVP_L)
    tece = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 3] = summary(temd)[[8]]
    lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
          lwd=0.5, col="#00000010", lend="butt")
}

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, lend="butt")
rect(0,   -1, 700, -0.01, col="white", border="white", lwd=0); box()
# rect(0, 1.01, 700,     2, col="white", border="white", lwd=0); box()

# R-squared
mean(PR_PLOTA[, 3])
# 0.178

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.085

text(0.4, 1.15, "(h)", adj=1, cex=1.5)
text(0.1, 1.15, expression(paste(italic("P"["-E"]), " = 0.085")), adj=0, cex=1.5)
text(0.1, 0.95, expression(paste(bar(italic("R"^2)), " = 0.18")), adj=0, cex=1.5)

########
# Graph_(i)_CV_S_L~MAP: Local population CV estimated with all species in relation to local precipitation 

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$CV_S_L~dcda$MGP, xlim=c(150, 400), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(150, 400, 50), labels=c("150", "200", "250", "300", "350", "400"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)

mtext(side=1, "Precipitation", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(mm, MAP)")), cex=0.7, line=2.8)
mtext(side=2, "Local population CV", cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measure, CV"^"P,L", ")")), cex=0.7, line=1.4)

points(dcda$CV_S_L~dcda$MGP, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$MGP), max(dcda$MGP))

# regression line for each resampled set of regional community
for (i in 1:1000) {
  teda = subset(dcda, Group==i)
  temd = lm(teda$CV_S_L~teda$MGP)
  tece = summary(temd)[[4]][, 1]
  PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
  PR_PLOTA[i, 3] = summary(temd)[[8]]
  lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
        lwd=0.5, col="#00000010", lend="butt")
}

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, col="grey50", lty=5, lend="butt")
rect(0,   -1, 700, -0.01, col="white", border="white", lwd=0); box()
# rect(0, 1.01, 700,     2, col="white", border="white", lwd=0); box()

# R-squared
mean(PR_PLOTA[, 3])
# 0.188

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.111

text(400, 1.15, "(i)", adj=1, cex=1.5)
text(150, 0.25, expression(paste(italic("P"["+E"]), " = 0.111")), adj=0, cex=1.5)
text(150, 0.05, expression(paste(bar(italic("R"^2)), " = 0.19")), adj=0, cex=1.5)

########

dev.off()


