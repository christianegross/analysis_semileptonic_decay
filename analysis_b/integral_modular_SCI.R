library("hadron")
library("christianesfunctions")
library("optparse")
library("splines")


if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-m", "--mode"), type = "character", default = "DG",
                help = "mode: DG, DM, DM2 [default %default]"),
    make_option(c("-k", "--kernel"), type = "character", default = "aic",
                help = "kernel [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "folder with results [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "folder where plots and tables are stored [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-e", "--error"), type = "character", default = "stat",
                help = "errors included in data [default %default]"),
    make_option(c("-a", "--massfolder"), type = "character", default = "-1",
                help = "location where data for mass is stored [default %default]"),
    make_option(c("-c", "--contlim"), type = "character", default = "lin3",
                help = "continuum limit to use: aic4 (AIC, 4 spacings), aic3 (AIC, 3 spacings), lin3 (linear, 3 coarsest spacings) [default %default]")

  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}


erf <- function(x) 2 * pnorm(x * sqrt(2)) - 1

if(opt$mode=="DG") {
  modefolder <- "DGammaDq2"
  zmax <- 2
} else if(opt$mode=="DM") {
  modefolder <- "DMDq2"
  zmax <- 3
} else if(opt$mode=="DM2") {
  modefolder <- "DM2Dq2"
  zmax <- 4
}

if(opt$plotfolder=="-1") opt$plotfolder <- opt$folder
if(opt$massfolder=="-1") opt$massfolder <- opt$folder

# Maps the continuum-limit choice to the tag of the contlim output files and the result type
# (aic4/aic3: AIC average with 4/3 spacings, lin3: linear fit through the 3 coarsest spacings).
contlim_choice <- function(choice) {
  switch(choice,
         aic4=list(nsp="nsp4", type="AIC", extrapolation="aic"),
         aic3=list(nsp="nsp3", type="AIC", extrapolation="aic"),
         lin3=list(nsp="nsp3", type="linear", extrapolation="linear"),
         stop("--contlim must be one of aic4, aic3, lin3"))
}
cl <- contlim_choice(opt$contlim)

## the chosen continuum limit is part of all output file names
errstring <- paste0(opt$error, "_", opt$contlim)

# Reproducible seed from a string: polynomial hash over all characters as in plot_rfacts_chosen.R,
# here modulo the Mersenne prime 2^31-1 so that different labels practically never share a seed.
string_seed <- function(s) {
  h <- 0
  for(b in as.integer(charToRaw(s))) h <- (h * 31 + b) %% 2147483647
  h
}

# Gaussian noise for the systematic error of one result, seeded by the labels that identify it,
# so the samples do not depend on loop order or on the other results of the run.
sysnoise <- function(n, sd, labels) {
  set.seed(string_seed(paste(labels, collapse="_")))
  rnorm(n, 0, sd)
}

## read in output of contlim_modular_SCI.R
clname <- function(suffix) sprintf("%s/%s_SCI_contlimit_%s_m%d_%s_%s_%s", opt$folder, opt$mode, opt$kernel, opt$bmass, opt$error, cl$nsp, suffix)
if(!file.exists(clname("cont.csv"))) stop(paste("table results could not be read in:", clname("cont.csv")))
res <- read.table(clname("cont.csv"), header=T)
res <- res[res$extrapolation==cl$extrapolation, ]

masses <- read.table(sprintf("%s/masseslimit.csv", opt$massfolder), header=T)
resint <- data.frame(iz=c(), int=c(), dint=c(), dsys=c(), pull=c(), type=c())
boot <- readRDS(clname(paste0(cl$type, ".RDS")))
boot <- sapply(boot, getElement, name="boot")
nboot <- nrow(boot)
bsint <- array(NA, dim=c(5, zmax+2, nboot))

pdf(sprintf("%s/%s_SCI_integral_%s_m%d_%s.pdf", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, errstring), title="")

omegamax <- 0.5*(1-(masses$M_F[opt$bmass]/masses$M_I[opt$bmass])^2)
xval <- (c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 9.5)/10 * omegamax)^2
upperbound <- (omegamax)^2

thetas <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 9.5)
for(iz in 0:zmax) {
  ## set boundaries, integral points

  yval <- c(0, res$rho[res$iz==iz])

  bsamples <- array(NA, dim=c(nboot, 11))
  bsamples[, 1] <- 0
  bsamples[, 2:11] <- boot[, paste0("iz", iz, "theta", thetas)]
  ## take out negative values
  # bsamples <- (bsamples + abs(bsamples))/2
  dyval <- apply(bsamples, 2, sd)

  ## plot splines
  xseq <- seq(0, upperbound, length.out=1000)
  plotwitherror(x=xval, y=yval, dy=dyval, xlab="omega^2", ylab=modefolder, main=paste("spline interpolation mass", opt$bmass, "Z", iz), xlim=range(xval)*c(1, 1.2))
  abline(h=0)
  spline <- interpSpline(xval, yval)
  prediction <- t(apply(bsamples, 1, FUN=function(y) {
    inter <- interpSpline(xval, y)
    return(predict(object=inter, x=xseq)$y)
  }))
  # apply(prediction, 1, function(y) lines(x=xseq, y=y, col="red"))
  sds <- apply(prediction, 2, sd)
  means <- apply(prediction, 2, mean)
  pcol1 <- col2rgb("blue", alpha=TRUE)/255
  pcol1[4] <- 0.2
  pcol1 <- rgb(red=pcol1[1],green=pcol1[2],blue=pcol1[3],alpha=pcol1[4])

  polygon(x=c(xseq, rev(xseq)), y=c(means - sds, rev(means + sds)), col = pcol1)
  lines(x=xseq, y=predict(object=spline, x=xseq)$y, col="red", lty=1)
  lines(x=xseq, y=apply(prediction, 2, min), col="blue", lty=2)
  lines(x=xseq, y=apply(prediction, 2, max), col="blue", lty=2)
  plotwitherror(x=xval, y=yval, dy=dyval, rep=T)
  legend("topright", legend=c("meas", "mean", "68%", "min/max"), col=c("black", "red", pcol1, "blue"), pch=c(1, NA, 22, NA), pt.bg=c(NA, NA, pcol1, NA), lty=c(NA, 1, NA, 2))


  ## perform integral
  meanintspline <- splineintegral(yval=yval, xval=xval, continue = T,
                                  replacelower=F, higherlimit = upperbound,
                                  lowerlimit=upperbound, replaceindex=0)
  bsintspline <- apply(X=bsamples, MARGIN=1, FUN=splineintegral, xval=xval, continue = T,
                       replacelower=F, higherlimit = upperbound,
                       lowerlimit=upperbound, replaceindex=0)
  meaninttrapezoidal <- trapezoidal(yval=yval, xval=xval, continue=T,
                                    replacelower=F, higherlimit=upperbound)
  bsinttrapezoidal <- apply(X=bsamples, MARGIN=1, FUN=trapezoidal, xval=xval, continue = T,
                            replacelower=F, higherlimit = upperbound)

  meanintsimpson <- simpson(yval=yval, xval=xval, continue=T,
                            replacelower=F, higherlimit=upperbound)
  bsintsimpson <- apply(X=bsamples, MARGIN=1, FUN=simpson, xval=xval, continue = T,
                        replacelower=F, higherlimit = upperbound)

  meanint <- (meanintspline+meaninttrapezoidal+meanintsimpson)/3
  bstot <- (bsintspline + bsinttrapezoidal + bsintsimpson)/3

  sdint <- sd(bstot)

  ## P_ij=(O_i-O_j)/Delta_ij
## Delta_ij=sd((bs_i+bs_j)/2)
## Delta_sys=max_ij(|O_i-O_j|*erf(P_ij/sqrt(2)))
differences <- c(meanintspline - meaninttrapezoidal, meaninttrapezoidal-meanintsimpson, meanintsimpson-meanintspline)
  ddifferences <- c(sd((bsintspline+bsinttrapezoidal)/2), sd((bsintsimpson+bsinttrapezoidal)/2), sd((bsintspline+bsintsimpson)/2))
  pulls <- differences / ddifferences
  dsys <- max(differences*erf(pulls/sqrt(2)))

  resint <- rbind(resint,data.frame(iz=iz, int=c(meanintspline, meaninttrapezoidal, meanintsimpson, meanint),
                                    dint=c(sd(bsintspline), sd(bsinttrapezoidal), sd(bsintsimpson), sdint) ,
                                    dsys=c(0, 0, 0, dsys), pull=c(0, 0, 0, pulls[which.max(differences*erf(pulls/sqrt(2)))]),
                                    type=c("spline", "trapezoidal", "simpson", "average")))

  bsint[1, iz+1, ] <- bsintspline
  bsint[2, iz+1, ] <- bsinttrapezoidal
  bsint[3, iz+1, ] <- bsintsimpson
  bsint[4, iz+1, ] <- bstot
  bsint[5, iz+1, ] <- bstot + sysnoise(nboot, dsys, c(opt$mode, "SCI", opt$kernel, paste0("m", opt$bmass), paste0("iz", iz)))
}

## sum of all Z-components

## set boundaries, integral points

yval <- c(0)
for(theta in thetas) {
  yval <- append(yval, sum(res$rho[res$theta==theta]))
}
bsamples <- array(0, dim=c(nboot, 11))
bsamples[, 1] <- 0
for(iz in 0:zmax){
  bsamples[, 2:11] <- bsamples[, 2:11] + boot[, paste0("iz", iz, "theta", thetas)]
}
## take out negative values
# bsamples <- (bsamples + abs(bsamples))/2
dyval <- apply(bsamples, 2, sd)

## plot splines
xseq <- seq(0, upperbound, length.out=1000)
plotwitherror(x=xval, y=yval, dy=dyval, xlab="omega^2", ylab=modefolder, main=paste("spline interpolation mass", opt$bmass, "Z", zmax+1), xlim=range(xval)*c(1, 1.2))
abline(h=0)
spline <- interpSpline(xval, yval)
prediction <- t(apply(bsamples, 1, FUN=function(y) {
  inter <- interpSpline(xval, y)
  return(predict(object=inter, x=xseq)$y)
}))
# apply(prediction, 1, function(y) lines(x=xseq, y=y, col="red"))
sds <- apply(prediction, 2, sd)
means <- apply(prediction, 2, mean)
pcol1 <- col2rgb("blue", alpha=TRUE)/255
pcol1[4] <- 0.2
pcol1 <- rgb(red=pcol1[1],green=pcol1[2],blue=pcol1[3],alpha=pcol1[4])

polygon(x=c(xseq, rev(xseq)), y=c(means - sds, rev(means + sds)), col = pcol1)
lines(x=xseq, y=predict(object=spline, x=xseq)$y, col="red", lty=1)
lines(x=xseq, y=apply(prediction, 2, min), col="blue", lty=2)
lines(x=xseq, y=apply(prediction, 2, max), col="blue", lty=2)
plotwitherror(x=xval, y=yval, dy=dyval, rep=T)
legend("topright", legend=c("meas", "mean", "68%", "min/max"), col=c("black", "red", pcol1, "blue"), pch=c(1, NA, 22, NA), pt.bg=c(NA, NA, pcol1, NA), lty=c(NA, 1, NA, 2))


## perform integral
meanintspline <- splineintegral(yval=yval, xval=xval, continue = T,
                                replacelower=F, higherlimit = upperbound,
                                lowerlimit=upperbound, replaceindex=0)
bsintspline <- apply(X=bsamples, MARGIN=1, FUN=splineintegral, xval=xval, continue = T,
                     replacelower=F, higherlimit = upperbound,
                     lowerlimit=upperbound, replaceindex=0)
meaninttrapezoidal <- trapezoidal(yval=yval, xval=xval, continue=T,
                                  replacelower=F, higherlimit=upperbound)
bsinttrapezoidal <- apply(X=bsamples, MARGIN=1, FUN=trapezoidal, xval=xval, continue = T,
                          replacelower=F, higherlimit = upperbound)
meanintsimpson <- simpson(yval=yval, xval=xval, continue=T,
                          replacelower=F, higherlimit=upperbound)
bsintsimpson <- apply(X=bsamples, MARGIN=1, FUN=simpson, xval=xval, continue = T,
                      replacelower=F, higherlimit = upperbound)

meanint <- (meanintspline+meaninttrapezoidal+meanintsimpson)/3
bstot <- (bsintspline + bsinttrapezoidal + bsintsimpson)/3

  sdint <- sd(bstot)

  ## P_ij=(O_i-O_j)/Delta_ij
## Delta_ij=sd((bs_i+bs_j)/2)
## Delta_sys=max_ij(|O_i-O_j|*erf(P_ij/sqrt(2)))
differences <- c(meanintspline - meaninttrapezoidal, meaninttrapezoidal-meanintsimpson, meanintsimpson-meanintspline)
  ddifferences <- c(sd((bsintspline+bsinttrapezoidal)/2), sd((bsintsimpson+bsinttrapezoidal)/2), sd((bsintspline+bsintsimpson)/2))
  pulls <- differences / ddifferences
  dsys <- max(differences*erf(pulls/sqrt(2)))

resint <- rbind(resint,data.frame(iz=zmax+1, int=c(meanintspline, meaninttrapezoidal, meanintsimpson, meanint),
                                  dint=c(sd(bsintspline), sd(bsinttrapezoidal), sd(bsintsimpson), sdint) ,
                                  dsys=c(0, 0, 0, dsys), pull=c(0, 0, 0, pulls[which.max(differences*erf(pulls/sqrt(2)))]),
                                  type=c("spline", "trapezoidal", "simpson", "average")))

bsint[1, zmax+2, ] <- bsintspline
bsint[2, zmax+2, ] <- bsinttrapezoidal
bsint[3, zmax+2, ] <- bsintsimpson
bsint[4, zmax+2, ] <- bstot
bsint[5, zmax+2, ] <- bstot + sysnoise(nboot, dsys, c(opt$mode, "SCI", opt$kernel, paste0("m", opt$bmass), paste0("iz", zmax+1)))
dev.off()

## save results
write.table(resint, sprintf("%s/%s_SCI_integral_%s_m%d_%s_int.csv", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, errstring), row.names=F)
saveRDS(bsint[1:3,,], sprintf("%s/%s_SCI_integral_%s_m%d_%s_all.RDS", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, errstring))
saveRDS(bsint[5,,], sprintf("%s/%s_SCI_integral_%s_m%d_%s_int.RDS", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, errstring))
saveRDS(bsint[4,,], sprintf("%s/%s_SCI_integral_%s_m%d_%s.RDS", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, errstring))
