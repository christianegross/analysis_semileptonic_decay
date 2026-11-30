library("hadron")

library("optparse")
library("christianesfunctions")


if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-m", "--mode"), type = "character", default = "DG",
                help = "mode: DG, DM, DM2 [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "folder with results [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "analyse folder of the ensemble; plots and tables are stored in its subfolder tables_fourlatticespacings [default %default]"),
    make_option(c("-l", "--ensemble"), type = "character", default = "-1",
                help = "ensemble to look at [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-e", "--error"), type = "character", default = "stat",
                help = "errors included in data [default %default]"),
    make_option(c("-s", "--subfolder"), type = "character", default = "plots_backcomparison_3_sqrtsum",
                help = "subfolder where results are stored [default %default]")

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
modeprefix <- ifelse(opt$mode=="DG", "", paste0("_", opt$mode))


afm <- c(0.07957, 0.06821, 0.05692) ## superseeded, from 2206.15084
afm <- c(0.07948, 0.06819, 0.05685, 0.04892) ## from 2411.08852
ensembles <- c("cB211.07.64", "cC211.06.80", "cD211.054.96", "cE211.044.112")
stopifnot(opt$ensemble %in% ensembles)
afm <- afm[which(opt$ensemble == ensembles)]

if(opt$plotfolder=="-1") opt$plotfolder <- opt$folder
## all output goes to tables_fourlatticespacings, which contlim_modular_SCI.R reads by default
outfolder <- file.path(opt$plotfolder, "tables_fourlatticespacings")
dir.create(file.path(outfolder, "fits"), showWarnings=FALSE, recursive=TRUE)


# Exponents (n1, n2) of the sigma fit c0 + c1 s^n1 + c2 s^n2 for contribution iz:
# (2, 4) for iz = 0, 1; (4, 6) for iz = 2, 3; (6, 8) for iz = 4.
sigmapowers <- function(iz) {
  if(iz <= 1) return(c(2, 4))
  if(iz <= 3) return(c(4, 6))
  if(iz == 4) return(c(6, 8))
  stop(paste("no sigma fit form defined for iz =", iz))
}

# Returns the single-kernel fit function c0 + c1 s^n1 + c2 s^n2
# with the exponents of contribution iz.
make_fitfn <- function(iz) {
  n <- sigmapowers(iz)
  function(pars, x, boot.r, ...) pars[1] + x^n[1]*pars[2] + x^n[2]*pars[3]
}

# Returns the combined fit function of both kernels with shared constant c0 and separate coefficients
# per kernel (exponents of contribution iz); maskfn is TRUE for sigmoid and FALSE for erf points.
make_fitfncomb <- function(iz) {
  n <- sigmapowers(iz)
  function(par, x, boot.r, maskfn, ...) par[1] + (par[2]*x^n[1] + par[3]*x^n[2])*maskfn + (par[4]*x^n[1] + par[5]*x^n[2])*(!maskfn)
}

errstring <- opt$error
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

thetas <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 9.5)

res <- data.frame(ensemble=c(), mass=c(), iz=c(), theta=c(), rho=c(), drho=c(), pull=c(), dsys=c(), kernel=c(), weight=c())

pdf(sprintf("%s/%s_SCI_sigma_m%d_%s_smear.pdf", outfolder, opt$mode, opt$bmass, errstring), title="")
for(theta in thetas) {
  infile <- function(kernelstring, suffix) sprintf("%s/th%s/%s/%schosen_%sBJnu_m%d_th%s_ik0%s", opt$folder, as.character(theta), opt$subfolder, modeprefix, kernelstring, opt$bmass, as.character(theta), suffix)
  if(!file.exists(infile("", ".csv"))) stop(paste("result table cannot be read:", infile("", ".csv")))
  tablesigmoid <- read.table(infile("", ".csv"), header=T)
  tableerf <- read.table(infile("erf_", ".csv"), header=T)

  ## eps is sigma/M and mass is a*M, so sigma[GeV] = eps * mass / a[fm] * hbarc (as in contlim_modular_CSI.R)
  tablesigmoid$sigma <- tablesigmoid$eps * tablesigmoid$mass / afm * 0.1973269804
  tableerf$sigma <- tableerf$eps * tableerf$mass / afm * 0.1973269804

  ## bootstrap samples (iz, isigma, boot)
  bootsigmoid <- readRDS(infile("", sprintf("_boots_err_%s.RDS", errstring)))
  booterf <- readRDS(infile("erf_", sprintf("_boots_err_%s.RDS", errstring)))

  ## allocate result arrays (iz, theta, boot) once the number of bootstrap samples is known
  if(theta == thetas[1]) {
    nboot <- dim(bootsigmoid)[3]
    newarray <- function() array(NA, dim=c(zmax+1, length(thetas), nboot))
    bootssigmoid <- newarray(); bootssigmoid_sys <- newarray()
    bootserf <- newarray(); bootserf_sys <- newarray()
    bootscomb <- newarray(); bootscomb_sys <- newarray()
    bootsaic <- newarray(); bootsaic_sys <- newarray()
  }
  stopifnot(nboot == dim(bootsigmoid)[3], nboot == dim(booterf)[3])

  for(iz in 0:zmax) {
    fitfncomb <- make_fitfncomb(iz)
    fitfn <- make_fitfn(iz)

    xsigmoid <- tablesigmoid$sigma[tablesigmoid$iz==iz]
    xerf <- tableerf$sigma[tableerf$iz==iz]/2.5
    bssigmoid <- t(bootsigmoid[iz+1,, ])
    bserf <- t(booterf[iz+1,, ])

    fitsigmoid <- bootstrap.nlsfit(fn=fitfn, par.guess=c(1, 1, 1), y=tablesigmoid$rho[tablesigmoid$iz==iz], x=xsigmoid, bsamples=bssigmoid, success.infos = 1:4, na.rm=T)
    fiterf <- bootstrap.nlsfit(fn=fitfn, par.guess=c(1, 1, 1), y=tableerf$rho[tableerf$iz==iz], x=xerf, bsamples=bserf, success.infos = 1:4, na.rm=T)

    maskfn <- c(rep(T, length(xsigmoid)), rep(F, length(xerf)))
    bscomb <- cbind(bssigmoid, bserf)

    fitcomb <- bootstrap.nlsfit(fn=fitfncomb, x=c(xsigmoid, xerf),
                                y=c(tablesigmoid$rho[tablesigmoid$iz==iz], tableerf$rho[tableerf$iz==iz]), bsamples=bscomb,
                                par.guess=c(1, 1, 1,1, 1),
                                maskfn=maskfn, na.rm=T)


    listfits <- list(fitsigmoid, fiterf, fitcomb)
    ic <- sapply(listfits, function(x) x$chisqr + 2*length(x$par.guess) - length(x$x))
    weights <- exp(-0.5*(ic - min(ic)))
    weights <- weights/sum(weights)

    average <- sum(sapply(listfits, function(x) x$t0[1])*weights)
    averageboot <- apply(sapply(listfits, function(x) x$t[, 1]), 1, function(x) sum(x*weights))
    averagese <- sd(averageboot, na.rm=TRUE)

    plotcombined(fitresult=fitcomb, xlim=c(-0.003, max(fitcomb$x)),
                 ylim=range(fitcomb$y-fitcomb$dy, fitcomb$y+fitcomb$dy)*c(0.9, 1.2),
                 cols=c("black", "black"),
                 xlab="sigma [GeV]", ylab=modefolder, pchs=c(1, 1), polygon=F,
                 main=paste(opt$ensemble, "mass", opt$bmass, "theta", as.character(theta), "iz", iz))
    plot(fitsigmoid, col.band="red", col="red", col.line="red", rep=T,
         plot.range=c(0, max(fitsigmoid$x)), opacity.band=0.0)
    plot(fiterf, col.band="blue", col="blue", col.line="blue", rep=T,
         plot.range=c(0, max(fiterf$x)), opacity.band=0.0)
    plotwitherror(x=-0.001, y=fitsigmoid$t0[1], dy=fitsigmoid$se[1], col="red", pch=20, rep=T, cex=2)
    plotwitherror(x=-0.002, y=fiterf$t0[1], dy=fiterf$se[1], col="blue", pch=20, rep=T, cex=2)
    plotwitherror(x=-0.003, y=fitcomb$t0[1], dy=fitcomb$se[1], col="black", pch=20, rep=T, cex=2)
    plotwitherror(x=0, y=average, dy=averagese, col="darkgreen", pch=2, lwd=3, rep=T)
    legend(x="top", legend=paste(c("sigmoid", "erf", "comb", "res"), c(format(weights, digits=2), "")),
           col=c("red", "blue", "black", "darkgreen"), pch=c(1,1,1,2))

    ## set pull factors and determine systematic errors
    ## if only one fit, use pull factor to estimatesys error
    ## if multiple values, determine sys error by calculating total error first and assuming errors add in quadrature
    ysigmoidmin <- fitsigmoid$y[which.min(fitsigmoid$x)]
    yerfmin <- fiterf$y[which.min(fiterf$x)]

    pullsigmoid <- (fitsigmoid$t0[1]-ysigmoidmin)/fitsigmoid$se[1]
    dsyssigmoid <- abs(fitsigmoid$t0[1]-ysigmoidmin)*erf(abs(pullsigmoid)/sqrt(2))
    res <- rbind(res, data.frame(mass=opt$bmass, iz=iz, theta=theta, rho=fitsigmoid$t0[1], drho=fitsigmoid$se[1], pull=pullsigmoid, dsys=dsyssigmoid, kernel="sigmoid", weight=weights[1]))

    pullerf <- (fiterf$t0[1]-yerfmin)/fiterf$se[1]
    dsyserf <- abs(fiterf$t0[1]-yerfmin)*erf(abs(pullerf)/sqrt(2))
    res <- rbind(res, data.frame(mass=opt$bmass, iz=iz, theta=theta, rho=fiterf$t0[1], drho=fiterf$se[1], pull=pullerf, dsys=dsyserf, kernel="erf", weight=weights[2]))

    ## combined fit: pull of its constant w.r.t. the smallest-sigma point of either kernel, the larger one counts
    pullcomb <- c((fitcomb$t0[1]-yerfmin)/fitcomb$se[1], (fitcomb$t0[1]-ysigmoidmin)/fitcomb$se[1])
    maxindex <- which.max(abs(pullcomb))
    pullcomb <- pullcomb[maxindex]
    dsyscomb <- abs(fitcomb$t0[1]-c(yerfmin, ysigmoidmin)[maxindex])*erf(abs(pullcomb)/sqrt(2))
    res <- rbind(res, data.frame(mass=opt$bmass, iz=iz, theta=theta, rho=fitcomb$t0[1], drho=fitcomb$se[1], pull=pullcomb, dsys=dsyscomb, kernel="comb", weight=weights[3]))

    ## for AIC, pull factor can come from sigmoid and erf
    pullaic <- c((average-yerfmin)/averagese, (average-ysigmoidmin)/averagese)
    pullaic <- pullaic[which.max(abs(pullaic))]
    dtotaic <- sqrt(sum(sapply(listfits, function(x) x$se[1]^2)*weights) + sum(sapply(listfits, function(x) (x$t0[1]-average)^2)*weights))
    dsysaic <- sqrt(max(dtotaic^2-averagese^2, 0))
    res <- rbind(res, data.frame(mass=opt$bmass, iz=iz, theta=theta, rho=average, drho=averagese, pull=pullaic, dsys=dsysaic, kernel="aic", weight=1))

    itheta <- which(theta==thetas)
    bootssigmoid[iz+1, itheta, ] <- fitsigmoid$t[, 1]
    bootssigmoid_sys[iz+1, itheta, ] <- fitsigmoid$t[, 1] + sysnoise(nboot, dsyssigmoid, c(opt$mode, "SCI", opt$ensemble, paste0("m", opt$bmass), paste0("th", theta), paste0("iz", iz), "sigmoid"))
    bootserf[iz+1, itheta, ] <- fiterf$t[, 1]
    bootserf_sys[iz+1, itheta, ] <- fiterf$t[, 1] + sysnoise(nboot, dsyserf, c(opt$mode, "SCI", opt$ensemble, paste0("m", opt$bmass), paste0("th", theta), paste0("iz", iz), "erf"))
    bootscomb[iz+1, itheta, ] <- fitcomb$t[, 1]
    bootscomb_sys[iz+1, itheta, ] <- fitcomb$t[, 1] + sysnoise(nboot, dsyscomb, c(opt$mode, "SCI", opt$ensemble, paste0("m", opt$bmass), paste0("th", theta), paste0("iz", iz), "comb"))
    bootsaic[iz+1, itheta, ] <- averageboot
    bootsaic_sys[iz+1, itheta, ] <- averageboot + sysnoise(nboot, dsysaic, c(opt$mode, "SCI", opt$ensemble, paste0("m", opt$bmass), paste0("th", theta), paste0("iz", iz), "aic"))
    saveRDS(list(fitsigmoid=fitsigmoid, fiterf=fiterf, fitcomb=fitcomb, average=average, averagese=averagese, weights=weights, dsysaic=dsysaic), sprintf("%s/fits/%s_SCI_sigma_%s_m%d_%s_th%s_iz%d_fits.RDS", outfolder, opt$mode, "sigmoid", opt$bmass, errstring, as.character(theta), iz))

  }

}
dev.off()

saveRDS(bootssigmoid, file=sprintf("%s/%s_SCI_sigma_%s_m%d_%s.RDS", outfolder, opt$mode, "sigmoid", opt$bmass, errstring))
saveRDS(bootssigmoid_sys, file=sprintf("%s/%s_SCI_sigma_%s_m%d_%s_smear.RDS", outfolder, opt$mode, "sigmoid", opt$bmass, errstring))
saveRDS(bootserf, file=sprintf("%s/%s_SCI_sigma_%s_m%d_%s.RDS", outfolder, opt$mode, "erf", opt$bmass, errstring))
saveRDS(bootserf_sys, file=sprintf("%s/%s_SCI_sigma_%s_m%d_%s_smear.RDS", outfolder, opt$mode, "erf", opt$bmass, errstring))
saveRDS(bootscomb, file=sprintf("%s/%s_SCI_sigma_%s_m%d_%s.RDS", outfolder, opt$mode, "comb", opt$bmass, errstring))
saveRDS(bootscomb_sys, file=sprintf("%s/%s_SCI_sigma_%s_m%d_%s_smear.RDS", outfolder, opt$mode, "comb", opt$bmass, errstring))
saveRDS(bootsaic, file=sprintf("%s/%s_SCI_sigma_%s_m%d_%s.RDS", outfolder, opt$mode, "aic", opt$bmass, errstring))
saveRDS(bootsaic_sys, file=sprintf("%s/%s_SCI_sigma_%s_m%d_%s_smear.RDS", outfolder, opt$mode, "aic", opt$bmass, errstring))
write.table(res, sprintf("%s/%s_SCI_sigma_m%d_%s_smear.csv", outfolder, opt$mode, opt$bmass, errstring), row.names=F)
