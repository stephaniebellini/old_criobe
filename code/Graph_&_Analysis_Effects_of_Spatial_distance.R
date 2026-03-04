################################################################################
########          Graph_&_Analysis_Effects_of_Spatial_distance          ########
################################################################################

########
# The following codes are used to analyze the impacts of spatial distance on CVs and synchronies
# The following results can be found in Figure 1-figure supplement 1

options(max.print=1000000)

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

dcda = subset(mccv, PatchNum==2)
dcda$CV_DOM_SCM = dcda$PHY_C_L2R_DD * dcda$CV_C_L_D # dominant-species regional community CV estimated with upscaling pathway of aggregating local communities: pathway I
dcda$CV_DOM_SMM = dcda$PHY_S2C_R_DD * dcda$CV_S_R_D # dominant-species regional community CV estimated with upscaling pathway of organizing regional populations: pathway II

################################################################################
################################################################################

quartz(height=8.27, width=11.69, type="pdf", family="Arial",
       file=paste0(f_path, "/Graph_&_Analysis_Effects_of_Spatial_distance.pdf"))
# par(omi=c(0.98,0.98,0.98,0.98))
par(omi=c(0.98,1.98,0.98,1.98))
layout(rbind(c(1,2,3), c(4,5,6), c(7,8,9)), heights=c(2.1, 2.1, 2.1))
# layout.show(9)

########
# Graph_(a)_PHYT_L2R: Regional temperature synchrony in relation to distance

par(mar=c(3.5, 6.0, 0.5, 0.5))
plot(dcda$CV_C_R~dcda$DIS_AVG, xlim=c(0, 1000), ylim=c(0, 1.1), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1000, 200), labels=rep("", 6), las=1, tcl=-0.3, lend="butt", padj=-1); box()
axis(2, at=seq(0, 1, 0.2), labels=c("0.0", "0.2", "0.4", "0.6", "0.8", "1.0"), las=1, tcl=-0.3, lend="butt", hadj=0.6)
points(dcda$PHYT_L2R~dcda$DIS_AVG, pch=16, col="grey50", cex=0.5, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(0, 1000)

# regression line for each resampled set of regional community
for (i in 1:1000) {
  teda = subset(dcda, Group==i)
  temd = lm(teda$PHYT_L2R~teda$DIS_AVG)
  tece = summary(temd)[[4]][, 1]
  PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
  PR_PLOTA[i, 3] = summary(temd)[[8]]
  lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
        lwd=0.5, col="#00000020", lend="butt")
}
rect(-100,   -1, 1100, -0.01, col="white", border="white", lwd=0); box()
rect(-100, 1.01, 1100,     2, col="white", border="white", lwd=0); box()
text(1000, 0.05, "(a)", adj=1, cex=1.5)

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, lend="butt")

mtext(side=2, expression(paste("Regional temperature synchrony")), cex=0.8, line=3.8)
mtext(side=2, expression(paste("(", "\U03c6"["T"]^"L", ""^"\U2192", ""^"R", ")")), cex=0.8, line=2.0)

# R-squared
mean(PR_PLOTA[, 3])
# 0.213

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.076

text(0, 0.17, expression(paste(italic("P"["+E"]), " = 0.076")), adj=0)
text(0, 0.05, expression(paste(bar(italic("R"^2)), " = 0.21")), adj=0)

########
# Graph_(b)_PHYP_L2R: Regional precipitation synchrony in relation to distance

par(mar=c(3.5, 6.0, 0.5, 0.5))
plot(dcda$CV_C_R~dcda$DIS_AVG, xlim=c(0, 1000), ylim=c(0, 1.1), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1000, 200), labels=rep("", 6), las=1, tcl=-0.3, lend="butt", padj=-1); box()
axis(2, at=seq(0, 1, 0.2), labels=c("0.0", "0.2", "0.4", "0.6", "0.8", "1.0"), las=1, tcl=-0.3, lend="butt", hadj=0.6)
points(dcda$PHYP_L2R~dcda$DIS_AVG, pch=16, col="grey50", cex=0.5, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(0, 1000)

# regression line for each resampled set of regional community
for (i in 1:1000) {
  teda = subset(dcda, Group==i)
  temd = lm(teda$PHYP_L2R~teda$DIS_AVG)
  tece = summary(temd)[[4]][, 1]
  PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
  PR_PLOTA[i, 3] = summary(temd)[[8]]
  lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
        lwd=0.5, col="#00000020", lend="butt")
}
rect(-100,   -1, 1100, -0.01, col="white", border="white", lwd=0); box()
rect(-100, 1.01, 1100,     2, col="white", border="white", lwd=0); box()
text(1000, 0.05, "(b)", adj=1, cex=1.5)

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, lend="butt")

mtext(side=2, expression(paste("Regional precipitation synchrony")), cex=0.8, line=3.8)
mtext(side=2, expression(paste("(", "\U03c6"["P"]^"L", ""^"\U2192", ""^"R", ")")), cex=0.8, line=2.0)

# R-squred
mean(PR_PLOTA[, 3])
# 0.281

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.038

text(0, 0.17, expression(paste(italic("P"["+E"]), " = 0.038")), adj=0)
text(0, 0.05, expression(paste(bar(italic("R"^2)), " = 0.28")), adj=0)

########
# Graph_(c)_CV_C_R: Regional community CV estimated with all species in relation to distance

par(mar=c(3.5, 6.0, 0.5, 0.5))
plot(dcda$CV_C_R~dcda$DIS_AVG, xlim=c(0, 1000), ylim=c(0, 1.1), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1000, 200), labels=rep("", 6), las=1, tcl=-0.3, lend="butt", padj=-1); box()
axis(2, at=seq(0, 1, 0.2), labels=c("0.0", "0.2", "0.4", "0.6", "0.8", "1.0"), las=1, tcl=-0.3, lend="butt", hadj=0.6)
points(dcda$CV_C_R~dcda$DIS_AVG, pch=16, col="grey50", cex=0.5, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(0, 1000)

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_C_R~teda$DIS_AVG)
    tece = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 3] = summary(temd)[[8]]
    lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
          lwd=0.5, col="#00000020", lend="butt")
}
rect(-100,   -1, 1100, -0.01, col="white", border="white", lwd=0); box()
text(1000, 1.05, "(c)", adj=c(1, 1), cex=1.5)

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, lend="butt", col="grey50", lty=5)

mtext(side=2, expression(paste("Regional community CV")), cex=0.8, line=3.8)
mtext(side=2, expression(paste("(all-species measure, ", "CV"^"C,R", ")")), cex=0.8, line=2.0)

# R-squred
mean(PR_PLOTA[, 3])
# 0.138

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.256

text(0, 1.05, expression(paste(italic("P"["-E"]), " = 0.256")), adj=c(0, 1))
text(0, 0.93, expression(paste(bar(italic("R"^2)), " = 0.14")), adj=c(0, 1))

########
# Graph_(d)_PHY_C_L2R: Regional community synchrony estimated with all species in relation to distance

par(mar=c(3.5, 6.0, 0.5, 0.5))
plot(dcda$CV_C_R~dcda$DIS_AVG, xlim=c(0, 1000), ylim=c(0, 1.1), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1000, 200), labels=rep("", 6), las=1, tcl=-0.3, lend="butt", padj=-1); box()
axis(2, at=seq(0, 1, 0.2), labels=c("0.0", "0.2", "0.4", "0.6", "0.8", "1.0"), las=1, tcl=-0.3, lend="butt", hadj=0.6)
points(dcda$PHY_C_L2R~dcda$DIS_AVG, pch=16, col="grey50", cex=0.5, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(0, 1000)

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$PHY_C_L2R~teda$DIS_AVG)
    tece = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 3] = summary(temd)[[8]]
    lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
          lwd=0.5, col="#00000020", lend="butt")
}
rect(-100,   -1, 1100, -0.01, col="white", border="white", lwd=0); box()
rect(-100, 1.01, 1100,     2, col="white", border="white", lwd=0); box()
text(1000, 0.05, "(d)", adj=1, cex=1.5)

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, lend="butt", col="grey50", lty=5)

mtext(side=2, expression(paste("Regional community synchrony")), cex=0.8, line=3.8)
mtext(side=2, expression(paste("(all-species measure, ","\U03c6"^"C,L\U2192", ""^"R", ")")), cex=0.8, line=2.0)

# R-squared
mean(PR_PLOTA[, 3])
# 0.078

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.492

text(0, 0.17, expression(paste(italic("P"["-E"]), " = 0.492")), adj=0)
text(0, 0.05, expression(paste(bar(italic("R"^2)), " = 0.08")), adj=0)

########
# Graph_(e)_CV_P_R: Regional population CV estimated with all species in relation to distance

par(mar=c(3.5, 6.0, 0.5, 0.5))
plot(dcda$CV_C_R~dcda$DIS_AVG, xlim=c(0, 1000), ylim=c(0, 1.1), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1000, 200), labels=rep("", 6), las=1, tcl=-0.3, lend="butt", padj=-1); box()
axis(2, at=seq(0, 1, 0.2), labels=c("0.0", "0.2", "0.4", "0.6", "0.8", "1.0"), las=1, tcl=-0.3, lend="butt", hadj=0.6)
points(dcda$CV_S_R~dcda$DIS_AVG, pch=16, col="grey50", cex=0.5, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(0, 1000)

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_S_R~teda$DIS_AVG)
    tece = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 3] = summary(temd)[[8]]
    lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
          lwd=0.5, col="#00000020", lend="butt")
}
rect(-100,   -1, 1100, -0.01, col="white", border="white", lwd=0); box()
text(1000, 0.05, "(e)", adj=1, cex=1.5)

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, lend="butt", col="grey50", lty=5)

mtext(side=2, expression(paste("Regional population CV")), cex=0.8, line=3.8)
mtext(side=2, expression(paste("(all-species measure, ", "CV"^"P,R", ")")), cex=0.8, line=2.0)

# R-squared
mean(PR_PLOTA[, 3])
# 0.159

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.164

text(0, 0.17, expression(paste(italic("P"["-E"]), " = 0.164")), adj=0)
text(0, 0.05, expression(paste(bar(italic("R"^2)), " = 0.16")), adj=0)

########
# Graph_(f)_PHY_P_L2R: Regional population synchrony estimated with all species in relation to distance

par(mar=c(3.5, 6.0, 0.5, 0.5))
plot(dcda$CV_C_R~dcda$DIS_AVG, xlim=c(0, 1000), ylim=c(0, 1.1), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1000, 200), labels=c("0","200","400","600","800","1000"), las=1, tcl=-0.3, lend="butt", padj=-1); box()
axis(2, at=seq(0, 1, 0.2), labels=c("0.0", "0.2", "0.4", "0.6", "0.8", "1.0"), las=1, tcl=-0.3, lend="butt", hadj=0.6)
points(dcda$PHY_S_L2R~dcda$DIS_AVG, pch=16, col="grey50", cex=0.5, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(0, 1000)

# regression line for each resampled set of regional community
for (i in 1:1000) {
  teda = subset(dcda, Group==i)
  temd = lm(teda$PHY_S_L2R~teda$DIS_AVG)
  tece = summary(temd)[[4]][, 1]
  PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
  PR_PLOTA[i, 3] = summary(temd)[[8]]
  lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
        lwd=0.5, col="#00000020", lend="butt")
}
rect(-100,   -1, 1100, -0.01, col="white", border="white", lwd=0); box()
rect(-100, 1.01, 1100,     2, col="white", border="white", lwd=0); box()
text(1000, 0.05, "(f)", adj=1, cex=1.5)

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, lend="butt", col="grey50", lty=5)

mtext(side=2, expression(paste("Regional population synchrony")), cex=0.8, line=3.8)
mtext(side=2, expression(paste("(all-species measure, ", "\U03c6"^"P,L\U2192", ""^"R", ")")), cex=0.8, line=2.0)

# R-squared
mean(PR_PLOTA[, 3])
# 0.173

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.112

text(0, 0.17, expression(paste(italic("P"["-E"]), " = 0.112")), adj=0)
text(0, 0.05, expression(paste(bar(italic("R"^2)), " = 0.17")), adj=0)

########
# Graph_(g)_PHY_C_L2R_DD: Regional community synchrony estimated with only dominant species in relation to distance

par(mar=c(3.5, 6.0, 0.5, 0.5))
plot(dcda$CV_C_R~dcda$DIS_AVG, xlim=c(0, 1000), ylim=c(0, 1.1), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1000, 200), labels=rep("", 6), las=1, tcl=-0.3, lend="butt", padj=-1); box()
axis(2, at=seq(0, 1, 0.2), labels=c("0.0", "0.2", "0.4", "0.6", "0.8", "1.0"), las=1, tcl=-0.3, lend="butt", hadj=0.6)
points(dcda$PHY_C_L2R_DD~dcda$DIS_AVG, pch=16, col="grey50", cex=0.5, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(0, 1000)

# regression line for each resampled set of regional community
for (i in 1:1000) {
  teda = subset(dcda, Group==i)
  temd = lm(teda$PHY_C_L2R_DD~teda$DIS_AVG)
  tece = summary(temd)[[4]][, 1]
  PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
  PR_PLOTA[i, 3] = summary(temd)[[8]]
  lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
        lwd=0.5, col="#00000020", lend="butt")
}
rect(-100,   -1, 1100, -0.01, col="white", border="white", lwd=0); box()
rect(-100, 1.01, 1100,     2, col="white", border="white", lwd=0); box()
text(1000, 0.05, "(g)", adj=1, cex=1.5)

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, lend="butt", col="grey50", lty=5)

mtext(side=2, expression(paste("Regional community synchrony")), cex=0.8, line=3.8)
mtext(side=2, expression(paste("(dominant-species measure, ", "\U03c6"["d"]^"C,L\U2192", ""^"R", ")")), cex=0.8, line=2.0)

# R-squared
mean(PR_PLOTA[, 3])
# 0.091

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.388

text(0, 0.17, expression(paste(italic("P"["+E"]), " = 0.388")), adj=0)
text(0, 0.05, expression(paste(bar(italic("R"^2)), " = 0.09")), adj=0)

########
# Graph_(h)_CV_S_R_D: Regional population CV estimated with only dominant species in relation to distance

par(mar=c(3.5, 6.0, 0.5, 0.5))
plot(dcda$CV_C_R~dcda$DIS_AVG, xlim=c(0, 1000), ylim=c(0, 1.1), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1000, 200), labels=c("0","200","400","600","800","1000"), las=1, tcl=-0.3, lend="butt", padj=-1); box()
axis(2, at=seq(0, 1, 0.2), labels=c("0.0", "0.2", "0.4", "0.6", "0.8", "1.0"), las=1, tcl=-0.3, lend="butt", hadj=0.6)
points(dcda$CV_S_R_D~dcda$DIS_AVG, pch=16, col="grey50", cex=0.5, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(0, 1000)

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_S_R_D~teda$DIS_AVG)
    tece = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 3] = summary(temd)[[8]]
    lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
          lwd=0.5, col="#00000020", lend="butt")
}
rect(-100,   -1, 1100, -0.01, col="white", border="white", lwd=0); box()
text(1000, 1.05, "(h)", adj=c(1, 1), cex=1.5)

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, lend="butt", col="grey50", lty=5)


mtext(side=1, expression(paste("Distance (km)")), cex=0.9, line=2.25)

mtext(side=2, expression(paste("Regional population CV")), cex=0.8, line=3.8)
mtext(side=2, expression(paste("(dominant-species measure, ", "CV"["d"]^"P,R", ")")), cex=0.8, line=2.0)

# R-squared
mean(PR_PLOTA[, 3])
# 0.084

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.467

text(0, 1.05, expression(paste(italic("P"["-E"]), " = 0.467")), adj=c(0,1))
text(0, 0.93, expression(paste(bar(italic("R"^2)), " = 0.08")), adj=c(0,1))

########
# Graph_(i)_PHY_S_L2R_DD: Regional population synchrony estimated with only dominant species in relation to distance

par(mar=c(3.5, 6.0, 0.5, 0.5))
plot(dcda$CV_C_R~dcda$DIS_AVG, xlim=c(0, 1000), ylim=c(0, 1.1), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1000, 200), labels=c("0","200","400","600","800","1000"), las=1, tcl=-0.3, lend="butt", padj=-1); box()
axis(2, at=seq(0, 1, 0.2), labels=c("0.0", "0.2", "0.4", "0.6", "0.8", "1.0"), las=1, tcl=-0.3, lend="butt", hadj=0.6)
points(dcda$PHY_S_L2R_DD~dcda$DIS_AVG, pch=16, col="grey50", cex=0.5, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(0, 1000)

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$PHY_S_L2R_DD~teda$DIS_AVG)
    tece = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 1:2] = summary(temd)[[4]][, 1]
    PR_PLOTA[i, 3] = summary(temd)[[8]]
    lines(c(texv[1], texv[2]), c(tece[1]+tece[2]*texv[1], tece[1]+tece[2]*texv[2]),
          lwd=0.5, col="#00000020", lend="butt")
}
rect(-100,   -1, 1100, -0.01, col="white", border="white", lwd=0); box()
rect(-100, 1.01, 1100,     2, col="white", border="white", lwd=0); box()
text(1000, 0.05, "(i)", adj=1, cex=1.5)

# regression line for the mean slope of 1000 sets of regional community
ME_PLOTA = apply(PR_PLOTA, 2, mean, na.rm=T)
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=3, lend="butt", col="white")
lines(c(texv[1], texv[2]), 
      c(ME_PLOTA[1]+ME_PLOTA[2]*texv[1], ME_PLOTA[1]+ME_PLOTA[2]*texv[2]),
      lwd=2, lend="butt", col="grey50", lty=5)

mtext(side=2, expression(paste("Regional population synchrony")), cex=0.8, line=3.8)
mtext(side=2, expression(paste("(dominant-species measure, ", "\U03c6"["d"]^"P,L\U2192", ""^"R", ")")), cex=0.8, line=2.0)

# R-squared
mean(PR_PLOTA[, 3])
# 0.112

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.345

text(0, 0.17, expression(paste(italic("P"["+E"]), " = 0.345")), adj=0)
text(0, 0.05, expression(paste(bar(italic("R"^2)), " = 0.11")), adj=0)

########

dev.off()

