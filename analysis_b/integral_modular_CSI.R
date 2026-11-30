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
                help = "errors included in data, append _ext if the sigma limit used external weights [default %default]"),
    make_option(c("-a", "--massfolder"), type = "character", default = "-1",
                help = "location where data for mass is stored [default %default]"),
    make_option(c("-w", "--weightlist"), type = "character", default = "-1",
                help = "weights to use for AIC average [default %default]"),
    make_option(c("-c", "--contlim"), type = "character", default = "lin3",
                help = "continuum limit used upstream: aic4 (AIC, 4 spacings), aic3 (AIC, 3 spacings), lin3 (linear, 3 coarsest spacings) [default %default]")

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

stopifnot(opt$contlim %in% c("aic4", "aic3", "lin3"))
## the chosen continuum limit is part of the file names written by sigma_modular_CSI.R (before a possible _ext)
if(grepl("_ext$", opt$error)) {
  errstring <- sub("_ext$", paste0("_", opt$contlim, "_ext"), opt$error)
} else {
  errstring <- paste0(opt$error, "_", opt$contlim)
}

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

## read in data
if(file.exists(sprintf("%s/%s_CSI_sigma_m%d_%s.csv", opt$folder, opt$mode, opt$bmass, errstring))) {
  res <- read.table(sprintf("%s/%s_CSI_sigma_m%d_%s.csv", opt$folder, opt$mode, opt$bmass, errstring), header=T)
} else if (file.exists(sprintf("%s/%s_CSI_sigma_m%d_%s_smear.csv", opt$folder, opt$mode, opt$bmass, errstring))) {
  res <- read.table(sprintf("%s/%s_CSI_sigma_m%d_%s_smear.csv", opt$folder, opt$mode, opt$bmass, errstring), header=T)
} else stop("results table cannot be read")
res <- res[res$kernel==opt$kernel, ]


externalweights <- opt$weightlist!="-1"
if(!externalweights) weightlist <- list()
if(externalweights) weightlist <- readRDS(opt$weightlist)

masses <- read.table(sprintf("%s/masseslimit.csv", opt$massfolder), header=T)

resint <- data.frame(iz=c(), int=c(), dint=c(), dsys=c(), pull=c(), type=c())
boot <- readRDS(sprintf("%s/%s_CSI_sigma_%s_m%d_%s.RDS", opt$folder, opt$mode, opt$kernel, opt$bmass, errstring))
stopifnot(dim(boot)[1] == zmax+1)
nboot <- dim(boot)[3]
bsint <- array(NA, dim=c(5, zmax+2, nboot))

pdf(sprintf("%s/%s_CSI_integral_%s_m%d_%s.pdf", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, errstring), title="")

omegamax <- 0.5*(1-(masses$M_F[opt$bmass]/masses$M_I[opt$bmass])^2)
xval <- (c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 9.5)/10 * omegamax)^2
upperbound <- (omegamax)^2
for(iz in 0:zmax) {
  ## set boundaries, integral points

  yval <- c(0, res$rho[res$mass==opt$bmass & res$iz==iz & res$kernel==opt$kernel])

  bsamples <- array(NA, dim=c(nboot, 11))
  bsamples[, 1] <- 0
  bsamples[, 2:11] <- t(boot[iz+1, ,])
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
  possiblesys <- differences*erf(pulls/sqrt(2))
  if(!externalweights) weightlist[[iz+1]] <- which.max(possiblesys)
  dsys <- possiblesys[weightlist[[iz+1]]]


  resint <- rbind(resint,data.frame(iz=iz, int=c(meanintspline, meaninttrapezoidal, meanintsimpson, meanint),
                                    dint=c(sd(bsintspline), sd(bsinttrapezoidal), sd(bsintsimpson), sdint) ,
                                    dsys=c(0, 0, 0, dsys), pull=c(0, 0, 0, pulls[weightlist[[iz+1]]]),
                                    type=c("spline", "trapezoidal", "simpson", "average")))

  bsint[1, iz+1, ] <- bsintspline
  bsint[2, iz+1, ] <- bsinttrapezoidal
  bsint[3, iz+1, ] <- bsintsimpson
  bsint[4, iz+1, ] <- bstot
  bsint[5, iz+1, ] <- bstot + sysnoise(nboot, dsys, c(opt$mode, "CSI", opt$kernel, paste0("m", opt$bmass), paste0("iz", iz)))
}

## sum of all Z-components
## set boundaries, integral points

yval <- c(0)
for(theta in unique(res$theta)) {
  yval <- append(yval, sum(res$rho[res$mass==opt$bmass & res$theta==theta & res$kernel==opt$kernel]))
}
bsamples <- array(NA, dim=c(nboot, 11))
bsamples[, 1] <- 0
bsamples[, 2:11] <- t(apply(boot, c(2, 3), sum))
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
  possiblesys <- differences*erf(pulls/sqrt(2))
  if(!externalweights) weightlist[[zmax+2]] <- which.max(possiblesys)
  dsys <- possiblesys[weightlist[[zmax+2]]]

resint <- rbind(resint,data.frame(iz=zmax+1, int=c(meanintspline, meaninttrapezoidal, meanintsimpson, meanint),
                                  dint=c(sd(bsintspline), sd(bsinttrapezoidal), sd(bsintsimpson), sdint) ,
                                  dsys=c(0, 0, 0, dsys), pull=c(0, 0, 0, pulls[weightlist[[zmax+2]]]),
                                  type=c("spline", "trapezoidal", "simpson", "average")))

bsint[1, zmax+2, ] <- bsintspline
bsint[2, zmax+2, ] <- bsinttrapezoidal
bsint[3, zmax+2, ] <- bsintsimpson
bsint[4, zmax+2, ] <- bstot
bsint[5, zmax+2, ] <- bstot + sysnoise(nboot, dsys, c(opt$mode, "CSI", opt$kernel, paste0("m", opt$bmass), paste0("iz", zmax+1)))
dev.off()

## save results
write.table(resint, sprintf("%s/%s_CSI_integral_%s_m%d_%s_int.csv", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, errstring), row.names=F)
saveRDS(bsint[1:3,,], sprintf("%s/%s_CSI_integral_%s_m%d_%s_all.RDS", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, errstring))
saveRDS(bsint[5,,], sprintf("%s/%s_CSI_integral_%s_m%d_%s_int.RDS", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, errstring))
saveRDS(bsint[4,,], sprintf("%s/%s_CSI_integral_%s_m%d_%s.RDS", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, errstring))
if(!externalweights) saveRDS(weightlist, sprintf("%s/%s_CSI_integral_%s_m%d_%s_weightlist.RDS", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, errstring))
