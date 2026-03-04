################################################################################
########           Graph_&_Analysis_Dom-spe_Diversity_effects           ########
################################################################################

################################################################################
# The following codes are used to analyze regional community CV estimated with all species in relation dominant species diversity and
# dominant-species estiamtes of CVs and synchronies across spatial scales in raltion to dominant species diversity as well as 
# local species synchrony estimated with only dominant species in relation to local precipiation variability and 
# local population CV estimated with only dominant species in relation to precipiation.
# The following results can be found in Figure 4-figure supplement 1.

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
#        file=paste0(f_path, "/Graph_&_Analysis_Dom-spe_Diversity_effects.pdf"))
# par(omi=c(0.98,1.735,0.98,1.735))
# (8.27-0.98*2)/4; (11.69-0.98*2)/6
# layout(rbind(c(1,2,3,4), c(5,6,7,8), c(9,10,11,12),
#              c(13,14,15,16), c(17,18,19,20), c(21,22,23,24)),
#        heights=c(1.577, 1.577, 1.577, 1.577, 1.577, 1.845))
quartz(height=7.6, width=7.6, type="jpg", family="Arial", pointsize=12, dpi=1000,
       file=paste0(f_path, "/Graph_&_Analysis_Dom-spe_Diversity_effects.jpg"))
par(omi=c(0.2,0.2,0.2,0.2))
# layout(rbind(c(1,2),
#              c(3,4),
#              c(5,6),
#              c(7,8)),
#        heights=c(2.4, 2.4, 2.4, 2.4))
layout(rbind(c(1,2,3), c(4,5,6), c(7,8,9)), heights=c(2.4, 2.4, 2.4))
# layout.show(9)

########
# Graph_(a)_CV_C_R~C_ER_D: All-species regional community CV in relation to gamma effective dominant species richness

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$CV_DOM_SCM~dcda$C_ER_D, xlim=c(1, 6), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(1, 6, 1), labels=c("1", "2", "3", "4", "5", "6"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)

mtext(side=1, "Gamma effective species richness", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measure, D"["d"]^gamma, ")")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("Regional community CV")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measure, CV"^"C,R", ")")), cex=0.7, line=1.4)

points(dcda$CV_C_R~dcda$C_ER_D, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$C_ER_D), max(dcda$C_ER_D))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_C_R~teda$C_ER_D)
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
# 0.108

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.346

text(6.0, 1.15, "(a)", adj=1, cex=1.5)
text(1.0, 1.15, expression(paste(italic("P"["+E"]), " = 0.346")), adj=0, cex=1.5)
text(1.0, 0.95, expression(paste(bar(italic("R"^2)), " = 0.11")), adj=0, cex=1.5)

########
# Graph_(b)_CV_S_R_D~C_ER_D: Regional population CV in relation to gamma effective species richness with both using dominant-species estimates

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$CV_S_R_D~dcda$C_ER_D, xlim=c(1, 6), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(1, 6, 1), labels=c("1", "2", "3", "4", "5", "6"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)

mtext(side=1, "Gamma effective species richness", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measure, D"["d"]^gamma, ")")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("Regional population CV")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("(dominant-species measure, CV"["d"]^"P,R", ")")), cex=0.7, line=1.4)

points(dcda$CV_S_R_D~dcda$C_ER_D, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$C_ER_D), max(dcda$C_ER_D))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_S_R_D~teda$C_ER_D)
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
# 0.178

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.114

text(6.0, 1.15, "(b)", adj=1, cex=1.5)
text(1.0, 1.15, expression(paste(italic("P"["-E"]), " = 0.114")), adj=0, cex=1.5)
text(1.0, 0.95, expression(paste(bar(italic("R"^2)), " = 0.18")), adj=0, cex=1.5)

########
# Graph_(c)_PHY_S2C_R_DD~C_ER_D: Regional species synchrony in relatio to gamma effective species richness with both using dominant-species estimates

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$PHY_S2C_R_DD~dcda$C_ER_D, xlim=c(1, 6), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(1, 6, 1), labels=c("1", "2", "3", "4", "5", "6"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)

mtext(side=1, "Gamma effective species richness", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measure, D"["d"]^gamma, ")")), cex=0.7, line=2.8)
mtext(side=2, "Regional species synchrony", cex=0.7, line=2.8)
mtext(side=2, expression(paste("(dominant-species measure, ", "\U03c6"["d"]^"P\U2192", ""^"C,R", ")")), cex=0.7, line=1.4)

points(dcda$PHY_S2C_R_DD~dcda$C_ER_D, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$C_ER_D), max(dcda$C_ER_D))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$PHY_S2C_R_DD~teda$C_ER_D)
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
# 0.133

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.233

text(6.0, 1.15, "(c)", adj=1, cex=1.5)
text(1.0, 1.15, expression(paste(italic("P"["+E"]), " = 0.233")), adj=0, cex=1.5)
text(1.0, 0.95, expression(paste(bar(italic("R"^2)), " = 0.13")), adj=0, cex=1.5)

########
# Graph_(d)_PHY_C_L2R_DD~B_ER_D: Regional community synchrony in relation to beta effective species richness with both using dominant-species estimates

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$PHY_C_L2R_DD~dcda$B_ER_D, xlim=c(1, 2.1), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(1, 2.5, 0.5), labels=c("1.0", "1.5", "2.0", "2.5"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)

mtext(side=1, "Beta effective species richness", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measure, D"^beta, ")")), cex=0.7, line=2.8)
mtext(side=2, "Regional community synchrony", cex=0.7, line=2.8)
mtext(side=2, expression(paste("(dominant-species measure, ", "\U03c6"^"C,L\U2192",""^"R", ")")), cex=0.7, line=1.4)

points(dcda$PHY_C_L2R_DD~dcda$B_ER_D, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$B_ER_D), max(dcda$B_ER_D))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$PHY_C_L2R_DD~teda$B_ER_D)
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
# 0.122

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.449

text(2.1, 0.05, "(d)", adj=1, cex=1.5)
text(1.0, 0.25, expression(paste(italic("P"["+E"]), " = 0.449")), adj=0, cex=1.5)
text(1.0, 0.05, expression(paste(bar(italic("R"^2)), " = 0.12")), adj=0, cex=1.5)

########
# Graph_(e)_CV_C_L_D~A_ER_D: Local community CV in relation to alpha effective species richness with both using dominant-species estimates

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$CV_C_L_D~dcda$A_ER_D, xlim=c(1, 4), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(1, 4, 1), labels=c("1", "2", "3", "4"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)

mtext(side=1, "Alpha effective species richness", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measure, D"["d"]^alpha, ")")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("Local community CV")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("(dominant-species measure, CV"["d"]^"C,L", ")")), cex=0.7, line=1.4)

points(dcda$CV_C_L_D~dcda$A_ER_D, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$A_ER_D), max(dcda$A_ER_D))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_C_L_D~teda$A_ER_D)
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
# 0.088

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.357

text(4.0, 1.15, "(e)", adj=1, cex=1.5)
text(1.0, 1.15, expression(paste(italic("P"["+E"]), " = 0.357")), adj=0, cex=1.5)
text(1.0, 0.95, expression(paste(bar(italic("R"^2)), " = 0.09")), adj=0, cex=1.5)

########
# Graph_(f)_CV_S_L_D~A_ER_D: Local population CV in relation to alpha effective species richness with both using dominant-species estimates

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$CV_S_L_D~dcda$A_ER_D, xlim=c(1, 4), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(1, 4, 1), labels=c("1", "2", "3", "4"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)

mtext(side=1, "Alpha effective species richness", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measure, D"["d"]^alpha, ")")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("Local population CV ")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("(dominant-species measure, CV"["d"]^"P,L", ")")), cex=0.7, line=1.4)

points(dcda$CV_S_L_D~dcda$A_ER_D, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$A_ER_D), max(dcda$A_ER_D))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_S_L_D~teda$A_ER_D)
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
# 0.177

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.110

text(4.0, 1.15, "(f)", adj=1, cex=1.5)
text(1.0, 1.15, expression(paste(italic("P"["-E"]), " = 0.110")), adj=0, cex=1.5)
text(1.0, 0.95, expression(paste(bar(italic("R"^2)), " = 0.18")), adj=0, cex=1.5)

########
# Graph_(g)_PHY_S2C_L_DD~A_ER_D: Local species synchrony in relation to alpha effective species richness with both using dominant-species estimates

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$PHY_S2C_L_DD~dcda$A_ER_D, xlim=c(1, 4), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(1, 4, 1), labels=c("1", "2", "3", "4"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)

mtext(side=1, "Alpha effective species richness", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measure, D"["d"]^alpha, ")")), cex=0.7, line=2.8)
mtext(side=2, "Local species synchrony", cex=0.7, line=2.8)
mtext(side=2, expression(paste("(dominant-species measure, ", "\U03c6"["d"]^"P\U2192", ""^"C,L", ")")), cex=0.7, line=1.4)

points(dcda$PHY_S2C_L_DD~dcda$A_ER_D, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$A_ER_D), max(dcda$A_ER_D))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$PHY_S2C_L_DD~teda$A_ER_D)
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
# 0.166

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.121

text(4.0, 1.15, "(g)", adj=1, cex=1.5)
text(1.0, 1.15, expression(paste(italic("P"["+E"]), " = 0.121")), adj=0, cex=1.5)
text(1.0, 0.95, expression(paste(bar(italic("R"^2)), " = 0.17")), adj=0, cex=1.5)

########
# Graph_(h)_PHY_S2C_L_DD~CVP_L: Local species synchrony estimated with only dominant species in relation to local precipitation CV

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$PHY_S2C_L_DD~dcda$CVP_L, xlim=c(0.1, 0.4), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0.1, 0.4, 0.1), labels=c("0.1", "0.2", "0.3", "0.4"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)

mtext(side=1, "Local precipitation variability", cex=0.7, line=1.4)
mtext(side=1, expression(paste(" (CV"["P"]^"L", ")")), cex=0.7, line=2.8)
mtext(side=2, "Local species synchrony", cex=0.7, line=2.8)
mtext(side=2, expression(paste("(dominant-species measure, ", "\U03c6"["d"]^"P\U2192", ""^"C,L", ")")), cex=0.7, line=1.4)

points(dcda$PHY_S2C_L_DD~dcda$CVP_L, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$CVP_L), max(dcda$CVP_L))

# regression line for each resampled set of regional community
for (i in 1:1000) {
  teda = subset(dcda, Group==i)
  temd = lm(teda$PHY_S2C_L_DD~teda$CVP_L)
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
# 0.109

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.186

text(0.4, 1.15, "(h)", adj=1, cex=1.5)
text(0.1, 1.15, expression(paste(italic("P"["-E"]), " = 0.186")), adj=0, cex=1.5)
text(0.1, 0.95, expression(paste(bar(italic("R"^2)), " = 0.11")), adj=0, cex=1.5)

########
# Graph_(i)_CV_S_L_D~MAP: Local species CV estimated with only dominant species in relation to local precipitation 

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$CV_S_L_D~dcda$MGP, xlim=c(150, 400), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(150, 400, 50), labels=c("150", "200", "250", "300", "350", "400"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)

mtext(side=1, "Precipitation", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(mm, MAP)")), cex=0.7, line=2.8)
mtext(side=2, "Local population CV", cex=0.7, line=2.8)
mtext(side=2, expression(paste("(dominant-species measure, CV"["d"]^"P,L", ")")), cex=0.7, line=1.4)

points(dcda$CV_S_L_D~dcda$MGP, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$MGP), max(dcda$MGP))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_S_L_D~teda$MGP)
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
# 0.251

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.081

text(400, 1.15, "(i)", adj=1, cex=1.5)
text(150, 1.15, expression(paste(italic("P"["+E"]), " = 0.081")), adj=0, cex=1.5)
text(150, 0.95, expression(paste(bar(italic("R"^2)), " = 0.25")), adj=0, cex=1.5)

########

dev.off()


