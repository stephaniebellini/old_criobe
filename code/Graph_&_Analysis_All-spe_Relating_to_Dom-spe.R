################################################################################
########          Graph_&_Analysis_All-spe_Relating_to_Dom-spe          ########
################################################################################

########
# The following codes are used to analyze all-species estimates of CVs and synchronies across spatial scales
# in raltion to their dominant-species counterparts. 
# The following results can be found in Figure 3-figrue supplement 1

options(max.print=100000)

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
dcda$CV_DOM_SCM = dcda$PHY_C_L2R_DD * dcda$CV_C_L_D # dominant-species Regional community CV estimated with upscaling pathway of aggregating local communities: pathway I
dcda$CV_DOM_SMM = dcda$PHY_S2C_R_DD * dcda$CV_S_R_D # dominant-species Regional community CV estimated with upscaling pathway of organizing regional populations: pathway II

################################################################################
################################################################################

quartz(height=11.69, width=8.27, type="pdf", family="Arial", pointsize=12, 
       file=paste0(f_path, "/Graph_&_Analysis_All-spe_Relating_to_Dom-spe.pdf"))
# (8.27-0.98*2)/3; (11.69-0.98*2)/6
par(omi=c(0.98,0.98,0.98,0.98))
layout(rbind(c(1,2,3), c(4,5,6), c(7,8,9), c(10,11,12)), heights=c(2.1, 2.1, 2.1, 3.43))
# layout.show(9)

########
# Graph_(a)_dcda$CV_C_R~dcda$CV_DOM_SCM: Regional community CV in relation to its dominant-species component 
# estimated with upscaling pathway of aggregating local communities: pathway I 

par(mar=c(4.5, 4.5, 0.5, 0))
plot(0, 0, xlim=c(0.0, 1.2), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)
points(dcda$CV_C_R~dcda$CV_DOM_SCM, pch=16, col="grey50", cex=0.5, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$CV_DOM_SCM), max(dcda$CV_DOM_SCM))

# regression line for each resampled set of regional community
for (i in 1:1000) {
  teda = subset(dcda, Group==i)
  temd = lm(teda$CV_C_R~teda$CV_DOM_SCM)
  tece = summary(temd)[[4]][, 1]
  PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
  PR_PLOTA[i, 3] = summary(temd)[[8]]
  lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
        lwd=0.5, col="#00000020", lend="butt")
}
rect(-0.01, -0.2, 1.21, -0.01, col="white", border="white", lwd=0); box()
text(0.00, 1.15, "(a)", adj=0)

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, lend="butt")

mtext(side=1, "Regional community CV", cex=0.7, line=1.0)
mtext(side=1, "(dominant-species measure)", cex=0.7, line=2.1)
mtext(side=1, expression(paste("(pathway I, ", "CV"["d_C"]^"C,R", ")")), cex=0.7, line=3.7)

mtext(side=2, expression(paste("Regional community CV")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measure, CV"^"C,R", ")")), cex=0.7, line=1.4)

# R-squared
mean(PR_PLOTA[, 3])
# 0.674

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.000

text(0.7, 0.20, expression(paste(italic("P"["-E"]), " = 0.000")), adj=0)
text(0.7, 0.05, expression(paste(bar(italic("R"^2)), " = 0.67")), adj=0)

########
# Graph_(b)_dcda$CV_C_R~dcda$CV_DOM_SMM: Regional community CV in relation to its dominant-species component 
# estimated with upscaling pathway of organizing regional populations: pathway II 

par(mar=c(4.5, 4.5, 0.5, 0))
plot(0, 0, xlim=c(0.0, 1.2), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)
points(dcda$CV_C_R~dcda$CV_DOM_SMM, pch=16, col="grey50", cex=0.5, lwd=0.5)

PR_PLOTB = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$CV_DOM_SMM), max(dcda$CV_DOM_SMM))

# regression line for each resampled set of regional community
for (i in 1:1000) {
  teda = subset(dcda, Group==i)
  temd = lm(teda$CV_C_R~teda$CV_DOM_SMM)
  tece = summary(temd)[[4]][, 1]
  PR_PLOTB[i, 1:2] = summary(temd)[[4]][, 1]
  PR_PLOTB[i, 3] = summary(temd)[[8]]
  lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
        lwd=0.5, col="#00000020", lend="butt")
}
rect(-0.01, -0.2, 1.21, -0.01, col="white", border="white", lwd=0); box()
text(0.00, 1.15, "(b)", adj=0)

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTB = apply(PR_PLOTB, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTB[1]+ME_PLOTB[2]*texv[1], ME_PLOTB[1]+ME_PLOTB[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTB[1]+ME_PLOTB[2]*texv[1], ME_PLOTB[1]+ME_PLOTB[2]*texv[2]),
      lwd=2, lend="butt")

mtext(side=1, "Regional community CV", cex=0.7, line=1.0)
mtext(side=1, "(dominant-species measure)", cex=0.7, line=2.1)
mtext(side=1, expression(paste("(pathway II, ", "CV"["d_P"]^"C,R", ")")), cex=0.7, line=3.7)

mtext(side=2, expression(paste("Regional community CV")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measure, CV"^"C,R", ")")), cex=0.7, line=1.4)

# R-squared
mean(PR_PLOTB[, 3])
# 0.659

# P value
PRO_FUN(PR_PLOTB[, 2])
# 0.000

text(0.7, 0.20, expression(paste(italic("P"["-E"]), " = 0.000")), adj=0)
text(0.7, 0.05, expression(paste(bar(italic("R"^2)), " = 0.66")), adj=0)

########
# Graph_(c)_dcda$PHY_C_L2R~dcda$PHY_C_L2R_DD: Regional community synchrony in relation to its dominant-species component

par(mar=c(4.5, 4.5, 0.5, 0))
plot(0, 0, xlim=c(0.0, 1.2), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)
points(dcda$PHY_C_L2R~dcda$PHY_C_L2R_DD, pch=16, col="grey50", cex=0.5, lwd=0.5)

PR_PLOTC = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$PHY_C_L2R_DD), max(dcda$PHY_C_L2R_DD))

# regression line for each resampled set of regional community
for (i in 1:1000) {
  teda = subset(dcda, Group==i)
  temd = lm(teda$PHY_C_L2R~teda$PHY_C_L2R_DD)
  tece = summary(temd)[[4]][, 1]
  PR_PLOTC[i, 1:2] = summary(temd)[[4]][, 1]
  PR_PLOTC[i, 3] = summary(temd)[[8]]
  lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
        lwd=0.5, col="#00000020", lend="butt")
}

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTC = apply(PR_PLOTC, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTC[1]+ME_PLOTC[2]*texv[1], ME_PLOTC[1]+ME_PLOTC[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTC[1]+ME_PLOTC[2]*texv[1], ME_PLOTC[1]+ME_PLOTC[2]*texv[2]),
      lwd=2, lend="butt")
rect(-0.01, -0.2, 1.21, -0.01, col="white", border="white", lwd=0); box()
rect(-0.01, 1.01, 1.21,  1.41, col="white", border="white", lwd=0); box()
text(0.00, 1.15, "(c)", adj=0)

mtext(side=1, "Regional community synchrony", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measure, ", "\U03c6"["d"]^"C,L\U2192", ""^"R", ")")), cex=0.7, line=2.8)

mtext(side=2, "Regional community synchrony", cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measure, ", "\U03c6"^"C,L\U2192",""^"R", ")")), cex=0.7, line=1.4)

# R-squared
mean(PR_PLOTC[, 3])
# 0.608

# P value
PRO_FUN(PR_PLOTC[, 2])
# 0.006

text(0.7, 0.20, expression(paste(italic("P"["-E"]), " = 0.006")), adj=0)
text(0.7, 0.05, expression(paste(bar(italic("R"^2)), " = 0.61")), adj=0)

########
# Graph_(d)_dcda$PHY_S2C_R~dcda$PHY_S2C_R_DD: Regional species synchrony in relation to its dominant-species component

par(mar=c(4.5, 4.5, 0.5, 0))
plot(0, 0, xlim=c(0.0, 1.2), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)
points(dcda$PHY_S2C_R~dcda$PHY_S2C_R_DD, pch=16, col="grey50", cex=0.5, lwd=0.5)

PR_PLOTD = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$PHY_S2C_R_DD), max(dcda$PHY_S2C_R_DD))

# regression line for each resampled set of regional community
for (i in 1:1000) {
  teda = subset(dcda, Group==i)
  temd = lm(teda$PHY_S2C_R~teda$PHY_S2C_R_DD)
  tece = summary(temd)[[4]][, 1]
  PR_PLOTD[i, 1:2] = summary(temd)[[4]][, 1]
  PR_PLOTD[i, 3] = summary(temd)[[8]]
  lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
        lwd=0.5, col="#00000020", lend="butt")
}
rect(-0.01, -0.2, 1.21, -0.01, col="white", border="white", lwd=0); box()
rect(-0.01, 1.01, 1.21,  1.41, col="white", border="white", lwd=0); box()
text(0.00, 1.15, "(d)", adj=0)

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTD = apply(PR_PLOTD, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTD[1]+ME_PLOTD[2]*texv[1], ME_PLOTD[1]+ME_PLOTD[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTD[1]+ME_PLOTD[2]*texv[1], ME_PLOTD[1]+ME_PLOTD[2]*texv[2]),
      lwd=2, lend="butt")

mtext(side=1, "Regional species synchrony", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measure, ", "\U03c6"["d"]^"P\U2192",""^"C,R", ")")), cex=0.7, line=2.8)
mtext(side=2, "Regional species synchrony", cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measure, ", "\U03c6"^"P\U2192",""^"C,R", ")")), cex=0.7, line=1.4)

# R-squared
mean(PR_PLOTD[, 3])
# 0.773

# P value
PRO_FUN(PR_PLOTD[, 2])
# 0.000

text(0.7, 0.20, expression(paste(italic("P"["-E"]), " = 0.000")), adj=0)
text(0.7, 0.05, expression(paste(bar(italic("R"^2)), " = 0.77")), adj=0)

########
# Graph_(e)_dcda$CV_C_L~dcda$CV_C_L_D: Local community CV in relation to its dominant-species component

par(mar=c(4.5, 4.5, 0.5, 0))
plot(0, 0, xlim=c(0.0, 1.2), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)
points(dcda$CV_C_L~dcda$CV_C_L_D, pch=16, col="grey50", cex=0.5, lwd=0.5)

PR_PLOTE = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$CV_C_L_D), max(dcda$CV_C_L_D))

# regression line for each resampled set of regional community
for (i in 1:1000) {
  teda = subset(dcda, Group==i)
  temd = lm(teda$CV_C_L~teda$CV_C_L_D)
  tece = summary(temd)[[4]][, 1]
  PR_PLOTE[i, 1:2] = summary(temd)[[4]][, 1]
  PR_PLOTE[i, 3] = summary(temd)[[8]]
  lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
        lwd=0.5, col="#00000020", lend="butt")
}
rect(-0.01, -0.2, 1.21, -0.01, col="white", border="white", lwd=0); box()
text(0.00, 1.15, "(e)", adj=0)

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTE = apply(PR_PLOTE, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTE[1]+ME_PLOTE[2]*texv[1], ME_PLOTE[1]+ME_PLOTE[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTE[1]+ME_PLOTE[2]*texv[1], ME_PLOTE[1]+ME_PLOTE[2]*texv[2]),
      lwd=2, lend="butt")

mtext(side=1, "Local community CV", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measure, ", "CV"["d"]^"C,L", ")")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("Local community CV")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measure, ", "CV"^"C,L", ")")), cex=0.7, line=1.4)

# R-squared
mean(PR_PLOTE[, 3])
# 0.836

# P value
PRO_FUN(PR_PLOTE[, 2])
# 0.000

text(0.7, 0.20, expression(paste(italic("P"["-E"]), " = 0.000")), adj=0)
text(0.7, 0.05, expression(paste(bar(italic("R"^2)), " = 0.84")), adj=0)

########
# Graph_(f)_dcda$CV_S_R~dcda$CV_S_R_D: Regional population CV in relation to its dominant-species component

par(mar=c(4.5, 4.5, 0.5, 0))
plot(0, 0, xlim=c(0.0, 1.2), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)
points(dcda$CV_S_R~dcda$CV_S_R_D, pch=16, col="grey50", cex=0.5, lwd=0.5)

PR_PLOTF = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$CV_S_R_D), max(dcda$CV_S_R_D))

# regression line for each resampled set of regional community
for (i in 1:1000) {
  teda = subset(dcda, Group==i)
  temd = lm(teda$CV_S_R~teda$CV_S_R_D)
  tece = summary(temd)[[4]][, 1]
  PR_PLOTF[i, 1:2] = summary(temd)[[4]][, 1]
  PR_PLOTF[i, 3] = summary(temd)[[8]]
  lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
        lwd=0.5, col="#00000020", lend="butt")
}
rect(-0.01, -0.2, 1.21, -0.01, col="white", border="white", lwd=0); box()
text(0.00, 1.15, "(f)", adj=0)

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTF = apply(PR_PLOTF, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTF[1]+ME_PLOTF[2]*texv[1], ME_PLOTF[1]+ME_PLOTF[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTF[1]+ME_PLOTF[2]*texv[1], ME_PLOTF[1]+ME_PLOTF[2]*texv[2]),
      lwd=2, lend="butt")

mtext(side=1, "Regional population CV", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measure, ", "CV"["d"]^"P,R", ")")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("Regional population CV")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measure, ", "CV"^"P,R", ")")), cex=0.7, line=1.4)

# R-squared
mean(PR_PLOTF[, 3])
# 0.516

# P value
PRO_FUN(PR_PLOTF[, 2])
# 0.008

text(0.7, 0.20, expression(paste(italic("P"["-E"]), " = 0.008")), adj=0)
text(0.7, 0.05, expression(paste(bar(italic("R"^2)), " = 0.52")), adj=0)

########
# Graph_(g)_dcda$PHY_S2C_L~dcda$PHY_S2C_L_DD: Local species synchrony in relation to its dominant-species component

par(mar=c(4.5, 4.5, 0.5, 0))
plot(0, 0, xlim=c(0.0, 1.2), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)
points(dcda$PHY_S2C_L~dcda$PHY_S2C_L_DD, pch=16, col="grey50", cex=0.5, lwd=0.5)

PR_PLOTG = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$PHY_S2C_L_DD), max(dcda$PHY_S2C_L_DD))

# regression line for each resampled set of regional community
for (i in 1:1000) {
  teda = subset(dcda, Group==i)
  temd = lm(teda$PHY_S2C_L~teda$PHY_S2C_L_DD)
  tece = summary(temd)[[4]][, 1]
  PR_PLOTG[i, 1:2] = summary(temd)[[4]][, 1]
  PR_PLOTG[i, 3] = summary(temd)[[8]]
  lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
        lwd=0.5, col="#00000020", lend="butt")
}
rect(-0.01, -0.2, 1.21, -0.01, col="white", border="white", lwd=0); box()
rect(-0.01, 1.01, 1.21,  1.41, col="white", border="white", lwd=0); box()
text(0.00, 1.15, "(g)", adj=0)

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTG = apply(PR_PLOTG, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTG[1]+ME_PLOTG[2]*texv[1], ME_PLOTG[1]+ME_PLOTG[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTG[1]+ME_PLOTG[2]*texv[1], ME_PLOTG[1]+ME_PLOTG[2]*texv[2]),
      lwd=2, lend="butt")

mtext(side=1, "Local species synchrony", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measure, ", "\U03c6"["d"]^"P\U2192",""^"C,L", ")")), cex=0.7, line=2.8)
mtext(side=2, "Local species synchrony ", cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measure, ", "\U03c6"^"P\U2192",""^"C,L", ")")), cex=0.7, line=1.4)

# R-squared
mean(PR_PLOTG[, 3])
# 0.709

# P value
PRO_FUN(PR_PLOTG[, 2])
# 0.000

text(0.7, 0.20, expression(paste(italic("P"["-E"]), " = 0.000")), adj=0)
text(0.7, 0.05, expression(paste(bar(italic("R"^2)), " = 0.71")), adj=0)

########
# Graph_(h)_dcda$PHY_S_L2R~dcda$PHY_S_L2R_DD: Regional population synchrony in relation to its dominant-species component

par(mar=c(4.5, 4.5, 0.5, 0))
plot(0, 0, xlim=c(0.0, 1.2), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)
points(dcda$PHY_S_L2R~dcda$PHY_S_L2R_DD, pch=16, col="grey50", cex=0.5, lwd=0.5)

PR_PLOTH = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$PHY_S_L2R_DD), max(dcda$PHY_S_L2R_DD))

# regression line for each resampled set of regional community
for (i in 1:1000) {
  teda = subset(dcda, Group==i)
  temd = lm(teda$PHY_S_L2R~teda$PHY_S_L2R_DD)
  tece = summary(temd)[[4]][, 1]
  PR_PLOTH[i, 1:2] = summary(temd)[[4]][, 1]
  PR_PLOTH[i, 3] = summary(temd)[[8]]
  lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
        lwd=0.5, col="#00000020", lend="butt")
}
rect(-0.01, -0.2, 1.21, -0.01, col="white", border="white", lwd=0); box()
rect(-0.01, 1.01, 1.21,  1.41, col="white", border="white", lwd=0); box()
text(0.00, 1.15, "(h)", adj=0)

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTH = apply(PR_PLOTH, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTH[1]+ME_PLOTH[2]*texv[1], ME_PLOTH[1]+ME_PLOTH[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTH[1]+ME_PLOTH[2]*texv[1], ME_PLOTH[1]+ME_PLOTH[2]*texv[2]),
      lwd=2, lend="butt", col="grey50", lty=5)

mtext(side=1, "Regional population synchrony", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measure, ", "\U03c6"["d"]^"P,L\U2192",""^"R", ")")), cex=0.7, line=2.8)
mtext(side=2, "Regional population synchrony", cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measure, ", "\U03c6"^"P,L\U2192", ""^"R", ")")), cex=0.7, line=1.4)

# R-squared
mean(PR_PLOTH[, 3])
# 0.138

# P value
PRO_FUN(PR_PLOTH[, 2])
# 0.173

text(0.7, 0.20, expression(paste(italic("P"["-E"]), " = 0.173")), adj=0)
text(0.7, 0.05, expression(paste(bar(italic("R"^2)), " = 0.14")), adj=0)

########
# Graph_(i)_dcda$CV_S_L~dcda$CV_S_L_D: Local population CV in relation to its dominant-species component

par(mar=c(4.5, 4.5, 0.5, 0))
plot(0, 0, xlim=c(0.0, 1.2), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3)
points(dcda$CV_S_L~dcda$CV_S_L_D, pch=16, col="grey50", cex=0.5, lwd=0.5)

PR_PLOTI = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$CV_S_L_D), max(dcda$CV_S_L_D))

# regression line for each resampled set of regional community
for (i in 1:1000) {
  teda = subset(dcda, Group==i)
  temd = lm(teda$CV_S_L~teda$CV_S_L_D)
  tece = summary(temd)[[4]][, 1]
  PR_PLOTI[i, 1:2] = summary(temd)[[4]][, 1]
  PR_PLOTI[i, 3] = summary(temd)[[8]]
  lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
        lwd=0.5, col="#00000020", lend="butt")
}
rect(-0.01, -0.2, 1.21, -0.01, col="white", border="white", lwd=0); box()
text(0.00, 1.15, "(i)", adj=0)

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTI = apply(PR_PLOTI, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTI[1]+ME_PLOTI[2]*texv[1], ME_PLOTI[1]+ME_PLOTI[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTI[1]+ME_PLOTI[2]*texv[1], ME_PLOTI[1]+ME_PLOTI[2]*texv[2]),
      lwd=2, lend="butt")

mtext(side=1, "Local population CV", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measure, ", "CV"["d"]^"P,L", ")")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("Local population CV")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measure, ", "CV"^"P,L", ")")), cex=0.7, line=1.4)

# R-squared
mean(PR_PLOTI[, 3])
# 0.519

# P value
PRO_FUN(PR_PLOTI[, 2])
# 0.001

text(0.7, 0.20, expression(paste(italic("P"["-E"]), " = 0.001")), adj=0)
text(0.7, 0.05, expression(paste(bar(italic("R"^2)), " = 0.52")), adj=0)

########

dev.off()

