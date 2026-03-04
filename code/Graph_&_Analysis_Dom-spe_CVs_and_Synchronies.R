################################################################################
########          Graph_&_Analysis_Dom-spe_CVs_and_Synchronies          ########
################################################################################

########
# The following codes used to analyze regional community CV estimated with all species
# in raltion to its hierarchical components estiamted with only dominant species.
# The following results can be found in Figure 2-figure supplement 1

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

# quartz(height=11.69, width=8.27, type="pdf", family="Arial", pointsize=12, dpi=1000,
#        file=paste0(f_path, "/Graph_&_Analysis_Dom-spe_CVs_and_Synchronies.pdf"))
# par(omi=c(0.98,1.735,0.98,1.735))
# (8.27-0.98*2)/4; (11.69-0.98*2)/6
# layout(rbind(c(1,2,3,4), c(5,6,7,8), c(9,10,11,12),
#              c(13,14,15,16), c(17,18,19,20), c(21,22,23,24)),
#        heights=c(1.577, 1.577, 1.577, 1.577, 1.577, 1.845))
quartz(height=10.0, width=5.2, type="jpg", family="Arial", pointsize=12, dpi=1000,
       file=paste0(f_path, "/Graph_&_Analysis_Dom-spe_CVs_and_Synchronies.jpg"))
par(omi=c(0.2,0.2,0.2,0.2))
layout(rbind(c(1,2),
             c(3,4),
             c(5,6),
             c(7,8)),
       heights=c(2.4, 2.4, 2.4, 2.4))
# layout.show(24)

########
# Graph_(a)_CV_C_R~CV_C_L: Regional community CV esimated with all species
# in relation to local community CV estimated with only dominant species

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$CV_C_R~dcda$CV_C_L_D, xlim=c(0.0, 1.2), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3 )

mtext(side=1, expression(paste("Local community CV")), cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measure, CV"["d"]^"C,L", ")")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("Regional community CV ")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measure, CV"^"C,R", ")")), cex=0.7, line=1.4)

points(dcda$CV_C_R~dcda$CV_C_L_D, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$CV_C_L_D), max(dcda$CV_C_L_D))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_C_R~teda$CV_C_L_D)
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
# 0.536

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.005

text(1.2, 0.05, "(a)", adj=1, cex=1.5)
text(0.0, 1.15, expression(paste(italic("P"["-E"]), " = 0.005")), adj=0, cex=1.5)
text(0.0, 0.95, expression(paste(bar(italic("R"^2)), " = 0.54")), adj=0, cex=1.5)

########
# Graph_(b)_CV_C_R~PHY_C_L2R: Regional community CV estimated with all species
# in relation to regional community synchrony estimated with only dominant species

par(mar=c(6.5, 4.5, 0, 2))
plot(dcda$CV_C_R~dcda$PHY_C_L2R_DD, xlim=c(0.0, 1.2), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=rep("", 4), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3 )
# axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3 )

mtext(side=1, "Regional community synchrony", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measure, ", "\U03c6"["d"]^"C,L\U2192",""^"R", ")")), cex=0.7, line=2.8)
# mtext(side=2, expression(paste("Regional community CV ")), cex=0.7, line=4.0)
# mtext(side=2, expression(paste("(dominant-species measure)")), cex=0.7, line=2.7)
# mtext(side=2, expression(paste("(pathway I, CV"["d_C"]^"C,R", ")")), cex=0.7, line=1.4)

points(dcda$CV_C_R~dcda$PHY_C_L2R_DD, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$PHY_C_L2R_DD), max(dcda$PHY_C_L2R_DD))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_C_R~teda$PHY_C_L2R_DD)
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
# 0.294

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.061

text(1.2, 0.05, "(b)", adj=1, cex=1.5)
text(0.0, 1.15, expression(paste(italic("P"["-E"]), " = 0.061")), adj=0, cex=1.5)
text(0.0, 0.95, expression(paste(bar(italic("R"^2)), " = 0.29")), adj=0, cex=1.5)

########
# Graph_(c)_CV_C_R~CV_S_R_D: Regional community CV estimated with all species
# in relation to regional population CV estimated with only dominant species

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$CV_C_R~dcda$CV_S_R_D, xlim=c(0.0, 1.2), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3 )

mtext(side=1, expression(paste("Regional population CV")), cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measure, CV"["d"]^"P,R", ")")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("Regional community CV ")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("(all-species measure, CV"^"C,R", ")")), cex=0.7, line=1.4)

points(dcda$CV_C_R~dcda$CV_S_R_D, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$CV_C_R), max(dcda$CV_S_R_D))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_C_R~teda$CV_S_R_D)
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
# 0.359

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.025

text(1.2, 0.05, "(c)", adj=1, cex=1.5)
text(0.0, 1.15, expression(paste(italic("P"["-E"]), " = 0.025")), adj=0, cex=1.5)
text(0.0, 0.95, expression(paste(bar(italic("R"^2)), " = 0.36")), adj=0, cex=1.5)

########
# Graph_(d)_CV_C_R~PHY_S2C_R_DD: Regional community CV estimated with all species
# in relation to regional species synchrony estimated with only dominant species

par(mar=c(6.5, 4.5, 0, 2))
plot(dcda$CV_C_R~dcda$PHY_S2C_R_DD, xlim=c(0.0, 1.2), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=rep("", 4), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3 )
# axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3 )

mtext(side=1, "Regional species synchrony", cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measure, ", "\U03c6"["d"]^"P\U2192", ""^"C,R", ")")), cex=0.7, line=2.8)
# mtext(side=2, expression(paste("Regional community CV ")), cex=0.7, line=4.0)
# mtext(side=2, expression(paste("(dominant-species measure)")), cex=0.7, line=2.7)
# mtext(side=2, expression(paste("(pathway II, CV"["d_P"]^"C,R", ")")), cex=0.7, line=1.4)

points(dcda$CV_C_R~dcda$PHY_S2C_R_DD, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$PHY_S2C_R_DD), max(dcda$PHY_S2C_R_DD))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_C_R~teda$PHY_S2C_R_DD)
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
# 0.524

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.006

text(1.2, 0.05, "(d)", adj=1, cex=1.5)
text(0.0, 1.15, expression(paste(italic("P"["-E"]), " = 0.006")), adj=0, cex=1.5)
text(0.0, 0.95, expression(paste(bar(italic("R"^2)), " = 0.52")), adj=0, cex=1.5)

########
# Graph_(e)_CV_C_L_D~CV_S_L_D: Local community CV in relation to local population CV with both using dominant-species estiamtes

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$CV_C_L_D~dcda$CV_S_L_D, xlim=c(0.0, 1.2), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3 )

mtext(side=1, expression(paste("Local population CV")), cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measures, CV"["d"]^"P,L", ")")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("Local community CV")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("(dominant-species measures, CV"["d"]^"C,L", ")")), cex=0.7, line=1.4)

points(dcda$CV_C_L_D~dcda$CV_S_L_D, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$CV_S_L_D), max(dcda$CV_S_L_D))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_C_L_D~teda$CV_S_L_D)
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
# 0.589

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.000

text(1.2, 0.05, "(e)", adj=1, cex=1.5)
text(0.0, 1.15, expression(paste(italic("P"["-E"]), " = 0.000")), adj=0, cex=1.5)
text(0.0, 0.95, expression(paste(bar(italic("R"^2)), " = 0.59")), adj=0, cex=1.5)

########
# Graph_(f)_CV_C_L_D~PHY_S2C_L_DD: Local community CV in relation to local species synchrony with both using dominant-species estiamtes

par(mar=c(6.5, 4.5, 0, 2))
plot(dcda$CV_C_L_D~dcda$PHY_S2C_L_DD, xlim=c(0.0, 1.2), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=rep("", 4), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3 )
# axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3 )

mtext(side=1, expression(paste("Local species synchrony")), cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measures, ", "\U03c6"["d"]^"P\U2192", ""^"C,L", ")")), cex=0.7, line=2.8)
# mtext(side=2, expression(paste("Local community CV")), cex=0.7, line=2.8)
# mtext(side=2, expression(paste("(dominant-species measures, CV"["d"]^"C,L", ")")), cex=0.7, line=1.4)

points(dcda$CV_C_L_D~dcda$PHY_S2C_L_DD, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$PHY_S2C_L_DD), max(dcda$PHY_S2C_L_DD))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_C_L_D~teda$PHY_S2C_L_DD)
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
# 0.546

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.002

text(1.2, 0.05, "(f)", adj=1, cex=1.5)
text(0.0, 1.15, expression(paste(italic("P"["-E"]), " = 0.002")), adj=0, cex=1.5)
text(0.0, 0.95, expression(paste(bar(italic("R"^2)), " = 0.55")), adj=0, cex=1.5)

########
# Graph_(g)_CV_S_R_D~CV_S_L_D: Regional population CV in relation to local population CV with both using dominant-species estiamtes

par(mar=c(6.5, 6.5, 0, 0))
plot(dcda$CV_C_L_D~dcda$CV_S_L_D, xlim=c(0.0, 1.2), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3 )

mtext(side=1, expression(paste("Local population CV")), cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measures, CV"["d"]^"P,L", ")")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("Regional population CV")), cex=0.7, line=2.8)
mtext(side=2, expression(paste("(dominant-species measures, CV"["d"]^"P,R", ")")), cex=0.7, line=1.4)

points(dcda$CV_S_R_D~dcda$CV_S_L_D, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$CV_S_L_D), max(dcda$CV_S_L_D))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_S_R_D~teda$CV_S_L_D)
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

# R-squared
mean(PR_PLOTA[, 3])
# 0.937

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.000

text(1.2, 0.05, "(g)", adj=1, cex=1.5)
text(0.0, 1.15, expression(paste(italic("P"["-E"]), " = 0.000")), adj=0, cex=1.5)
text(0.0, 0.95, expression(paste(bar(italic("R"^2)), " = 0.94")), adj=0, cex=1.5)

########
# Graph_(h)_CV_P_R_D~PHY_S_L2R_DD: Regional population CV in relation to regional population synchrony with both using dominant-species estiamtes

par(mar=c(6.5, 4.5, 0, 2))
plot(dcda$CV_S_R_D~dcda$PHY_S_L2R_DD, xlim=c(0.0, 1.2), ylim=c(0.0, 1.2), ann=F, axes=F, type="n")
axis(1, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", padj=-1.8); box()
axis(2, at=seq(0, 1.2, 0.4), labels=rep("", 4), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3 )
# axis(2, at=seq(0, 1.2, 0.4), labels=c("0.0", "0.4", "0.8", "1.2"), cex.axis=0.8, las=1, tcl=-0.3, lend="butt", hadj=0.3 )

mtext(side=1, expression(paste("Regional population synchrony")), cex=0.7, line=1.4)
mtext(side=1, expression(paste("(dominant-species measures, ", "\U03c6"["d"]^"P,L\U2192",""^"R", ")")), cex=0.7, line=2.8)
# mtext(side=2, expression(paste("Regional population CV")), cex=0.7, line=2.8)
# mtext(side=2, expression(paste("(dominant-species measure, CV"["d"]^"P,R", ")")), cex=0.7, line=1.4)

points(dcda$CV_S_R_D~dcda$PHY_S_L2R_DD, pch=16, col="grey50", cex=1, lwd=0.5)

PR_PLOTA = matrix(NA, ncol=3, nrow=1000)
texv = c(min(dcda$PHY_S_L2R_DD), max(dcda$PHY_S_L2R_DD))

# regression line for each resampled set of regional community
for (i in 1:1000) {
    teda = subset(dcda, Group==i)
    temd = lm(teda$CV_S_R_D~teda$PHY_S_L2R_DD)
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
# 0.533

# P value
PRO_FUN(PR_PLOTA[, 2])
# 0.000

text(1.2, 0.05, "(h)", adj=1, cex=1.5)
text(0.0, 1.15, expression(paste(italic("P"["-E"]), " = 0.000")), adj=0, cex=1.5)
text(0.0, 0.95, expression(paste(bar(italic("R"^2)), " = 0.53")), adj=0, cex=1.5)

########

dev.off()


