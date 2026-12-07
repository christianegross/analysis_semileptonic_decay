## common helper functions (analysis_helpers.R, in the same folder as this script); sourced first,
## because it loads hadron from HADRON_LIB before any other package can load another hadron version
scriptfile <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE))
source(file.path(if(length(scriptfile) == 1L) dirname(normalizePath(scriptfile)) else ".", "analysis_helpers.R"))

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
                help = "subfolder where results are stored [default %default]"),
    make_option(c("--fse"), action = "store_true", default = FALSE,
                help = "use the B result at L* (cB211.07.Lstar, finitevolume_modular.R) instead of B64; inputs and outputs of this chain are then in the subfolder Lstar [default %default]")

  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}


## an error tag with FV (finite-volume error) is only valid together with --fse
check_error_fse(opt$error, opt$fse)
ms <- mode_settings(opt$mode)
modefolder <- ms$modefolder
zmax <- ms$zmax


## lattice spacing of the ensemble; the B spacing is B64 without and the result at L* with --fse
if(!(opt$ensemble %in% hlt_ensembles(opt$fse))) {
  stop(sprintf("ensemble %s cannot be used %s --fse; allowed: %s", opt$ensemble, ifelse(opt$fse, "with", "without"),
               paste(hlt_ensembles(opt$fse), collapse=", ")))
}
afm <- afmtable[[opt$ensemble]]

if(opt$plotfolder=="-1") opt$plotfolder <- opt$folder
## all output goes to tables_fourlatticespacings, which contlim_modular_SCI.R reads by default
outfolder <- fse_folder(file.path(opt$plotfolder, "tables_fourlatticespacings"), opt$fse)  ## with --fse: subfolder Lstar
dir.create(file.path(outfolder, "fits"), showWarnings=FALSE, recursive=TRUE)


errstring <- opt$error
thetas <- THETAS

res <- data.frame(ensemble=c(), mass=c(), iz=c(), theta=c(), rho=c(), drho=c(), pull=c(), dsys=c(), kernel=c(), weight=c())

pdf(sprintf("%s/%s_SCI_sigma_m%d_%s_smear.pdf", outfolder, opt$mode, opt$bmass, errstring), title="")
for(theta in thetas) {
  ## HLT results of one kernel: <folder>/th<theta>/<subfolder>/<modeprefix>chosen_<kernel>_BJnu_m<mass>_th<theta>_ik0<suffix>
  infile <- function(kernel, suffix) sprintf("%s/th%s/%s/%s_m%d_th%s_ik0%s", opt$folder, as.character(theta), opt$subfolder, chosen_stem(opt$mode, kernel), opt$bmass, as.character(theta), suffix)
  ## mean values from the table that belongs to the error string (or to the error string without its last part)
  tablesigmoid <- read.table(meantable_file(infile("sigmoid", ""), errstring), header=T)
  tableerf <- read.table(meantable_file(infile("erf", ""), errstring), header=T)
  ## rows in the order of the bootstrap arrays (iz, ieps), so that x, y and the samples belong together
  tablesigmoid <- tablesigmoid[order(tablesigmoid$iz, tablesigmoid$ieps), ]
  tableerf <- tableerf[order(tableerf$iz, tableerf$ieps), ]

  ## eps is sigma/M and mass is a*M, so sigma[GeV] = eps * mass / a[fm] * hbarc (as in contlim_modular_CSI.R)
  tablesigmoid$sigma <- tablesigmoid$eps * tablesigmoid$mass / afm * 0.1973269804
  tableerf$sigma <- tableerf$eps * tableerf$mass / afm * 0.1973269804

  ## bootstrap samples (iz, isigma, boot)
  bootsigmoid <- readRDS(infile("sigmoid", sprintf("_boots_err_%s.RDS", errstring)))
  booterf <- readRDS(infile("erf", sprintf("_boots_err_%s.RDS", errstring)))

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
    if(!identical(as.numeric(tablesigmoid$ieps[tablesigmoid$iz==iz]), as.numeric(seq_len(ncol(bssigmoid))-1)) ||
       !identical(as.numeric(tableerf$ieps[tableerf$iz==iz]), as.numeric(seq_len(ncol(bserf))-1))) {
      stop(sprintf("theta %s iz %d: ieps of the tables do not match the sigma entries of the bootstrap arrays", theta, iz))
    }
    check_boot_mean(tablesigmoid$rho[tablesigmoid$iz==iz], bssigmoid, sprintf("%s sigmoid, theta %s, iz %d", opt$ensemble, theta, iz))
    check_boot_mean(tableerf$rho[tableerf$iz==iz], bserf, sprintf("%s erf, theta %s, iz %d", opt$ensemble, theta, iz))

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
## summary page: pull factors of all results (as the P_FSE page of finitevolume_modular.R)
plot_pull_summary(res$pull, res$iz, res$kernel,
                  main=sprintf("%s SCI sigma limit %s m%d %s: pull of sigma -> 0 vs smallest sigma", opt$mode, opt$ensemble, opt$bmass, errstring))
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
