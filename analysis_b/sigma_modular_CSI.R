## common helper functions (analysis_helpers.R, in the same folder as this script); sourced first,
## because it loads hadron from HADRON_LIB before any other package can load another hadron version
scriptfile <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE))
source(file.path(if(length(scriptfile) == 1L) dirname(normalizePath(scriptfile)) else ".", "analysis_helpers.R"))

library("optparse")
library("christianesfunctions")

## sigma -> 0 limit of the continuum results (second step of the CSI chain). Reads for both kernels and all momenta
##   <folder>/<mode>_CSI_contlim_k<kernel>_c<contlim>_m<bmass>_th<theta>_err_<error>.{RDS,csv}
## and writes per method <mode>_CSI_sigma_c<contlim>_s<method>_m<bmass>_err_<tag>.{RDS,csv} (ssigmoid, serf,
## scomb, saic; with -w the tokens get -ext) for tag = -e and -e plus sig.

if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-m", "--mode"), type = "character", default = "DG",
                help = "mode: DG, DM, DM2 [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "folder with the output of contlim_modular_CSI.R [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "folder where plots and tables are stored; -1 uses --folder [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-e", "--error"), type = "character", default = "stat",
                help = "error tag of the input: stat followed by any of HLT, FV, cont [default %default]"),
    make_option(c("-w", "--weightlist"), type = "character", default = "-1",
                help = "RDS with the AIC weights to use (as written by a previous run); the method tokens then get -ext [default %default]"),
    make_option(c("-c", "--contlim"), type = "character", default = "lin3",
                help = "continuum limit to use: aic4 (AIC, 4 spacings), aic3 (AIC, 3 spacings), lin3 (linear, 3 coarsest spacings) [default %default]"),
    make_option(c("--fse"), action = "store_true", default = FALSE,
                help = "use the B result at L* (cB211.07.Lstar, finitevolume_modular.R) instead of B64; inputs and outputs of this chain are then in the subfolder Lstar [default %default]")

  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}


errstring <- opt$error
check_errtag(errstring, c("stat", "HLT", "FV", "cont"))
## an error tag with FV (finite-volume error) is only valid together with --fse
check_error_fse(opt$error, opt$fse)
ms <- mode_settings(opt$mode)
modefolder <- ms$modefolder
zmax <- ms$zmax
ctoken <- contlim_token(opt$contlim)

if(opt$folder == "-1") stop("please set --folder")
if(opt$plotfolder=="-1") opt$plotfolder <- opt$folder
## with --fse the continuum-limit results are read from and all results written to the subfolder Lstar
opt$folder <- fse_folder(opt$folder, opt$fse)
opt$plotfolder <- fse_folder(opt$plotfolder, opt$fse)
dir.create(file.path(opt$plotfolder, "fits"), showWarnings=FALSE, recursive=TRUE)

thetas <- THETAS

res <- data.frame(mass=c(), iz=c(), theta=c(), rho=c(), drho=c(), pull=c(), dsys=c(), kernel=c(), weight=c())

externalweights <- opt$weightlist!="-1"
if(!externalweights) weightlist <- list()
if(externalweights) weightlist <- readRDS(opt$weightlist)
## method tokens: s<method>, with -ext for externally given weights
extsuffix <- if(externalweights) "-ext" else ""

# Name of an output file of this script: <mode>_CSI_<step>_c<contlim>[_<stoken>]_m<bmass>[_<extra>]_err_<tag>.<ext>.
outname <- function(step, stoken, tag, ext, folder=opt$plotfolder, extra=NULL) {
  result_name(folder, opt$mode, "CSI", step, c(ctoken, stoken), opt$bmass, tag, ext, extra=extra)
}

## plots and fit files cover all methods: token s-ext with external weights, none otherwise
alltoken <- if(externalweights) "s-ext" else NULL
pdf(outname("sigma", alltoken, errstring, "pdf"), title="")

for(theta in thetas) {
  ## output of contlim_modular_CSI.R for this momentum, both kernels
  inname <- function(kernel, ext) result_name(opt$folder, opt$mode, "CSI", "contlim", c(paste0("k", kernel), ctoken), opt$bmass, errstring, ext,
                                              extra=paste0("th", as.character(theta)))
  tablesigmoid <- read_result(inname("sigmoid", "csv"))
  tableerf <- read_result(inname("erf", "csv"))

  datsigmoid <- read_result(inname("sigmoid", "RDS"))
  meansigmoid <- unlist(sapply(datsigmoid, getElement, name="mean"))
  bootsigmoid <- sapply(datsigmoid, getElement, name="boot")
  daterf <- read_result(inname("erf", "RDS"))
  meanerf <- unlist(sapply(daterf, getElement, name="mean"))
  booterf <- sapply(daterf, getElement, name="boot")
  check_boot_mean(meansigmoid, bootsigmoid, sprintf("continuum limit sigmoid, theta %s", theta))
  check_boot_mean(meanerf, booterf, sprintf("continuum limit erf, theta %s", theta))

  ## allocate result arrays (iz, theta, boot) per method once the number of bootstrap samples is known
  if(theta == thetas[1]) {
    nboot <- nrow(bootsigmoid)
    boots <- bootssys <- setNames(lapply(SIGMAMETHODS, function(m) array(NA, dim=c(zmax+1, length(thetas), nboot))), SIGMAMETHODS)
  }
  stopifnot(nboot == nrow(bootsigmoid), nboot == nrow(booterf))

  for(iz in 0:zmax) {
    fitfncomb <- make_fitfncomb(iz)
    fitfn <- make_fitfn(iz)

    namessigmoid <- paste0("iz", iz, "sigma", tablesigmoid$isigma[tablesigmoid$iz==iz])
    nameserf <- paste0("iz", iz, "sigma", tableerf$isigma[tableerf$iz==iz])
    ## a duplicated row in a continuum-limit table would enter the fit twice
    if(anyDuplicated(namessigmoid) || anyDuplicated(nameserf)) {
      stop(sprintf("theta %s iz %d: duplicated sigma entries in the continuum-limit table", theta, iz))
    }
    xsigmoid <- tablesigmoid$sigma[tablesigmoid$iz==iz]
    xerf <- tableerf$sigma[tableerf$iz==iz]/2.5

    fitsigmoid <- bootstrap.nlsfit(fn=fitfn, par.guess=c(1, 1, 1), y=meansigmoid[namessigmoid], x=xsigmoid, bsamples=bootsigmoid[, namessigmoid], success.infos = 1:4, na.rm=T)
    fiterf <- bootstrap.nlsfit(fn=fitfn, par.guess=c(1, 1, 1), y=meanerf[nameserf], x=xerf, bsamples=booterf[, nameserf], success.infos = 1:4, na.rm=T)

    maskfn <- c(rep(T, length(namessigmoid)), rep(F, length(nameserf)))
    bscomb <- cbind(bootsigmoid[, namessigmoid], booterf[, nameserf])

    fitcomb <- bootstrap.nlsfit(fn=fitfncomb, x=c(xsigmoid, xerf),
                                y=c(meansigmoid[namessigmoid], meanerf[nameserf]), bsamples=bscomb,
                                par.guess=c(1, 1, 1,1, 1),
                                maskfn=maskfn, na.rm=T)


    listfits <- list(fitsigmoid, fiterf, fitcomb)
    ic <- sapply(listfits, function(x) x$chisqr + 2*length(x$par.guess) - length(x$x))
    weights <- exp(-0.5*(ic - min(ic)))
    weights <- weights/sum(weights)

    if(!externalweights) weightlist[[paste0("th", theta, "iz", iz)]] <- weights
    if(externalweights) weights <- weightlist[[paste0("th", theta, "iz", iz)]]

    average <- sum(sapply(listfits, function(x) x$t0[1])*weights)
    averageboot <- apply(sapply(listfits, function(x) x$t[, 1]), 1, function(x) sum(x*weights))
    averagese <- sd(averageboot, na.rm=TRUE)

    plotcombined(fitresult=fitcomb, xlim=c(-0.003, max(fitcomb$x)),
                 ylim=range(fitcomb$y-fitcomb$dy, fitcomb$y+fitcomb$dy)*c(0.9, 1.2),
                 cols=c("black", "black"),
                 xlab="sigma [GeV]", ylab=modefolder, pchs=c(1, 1), polygon=F,
                 main=paste("mass", opt$bmass, "theta", as.character(theta), "iz", iz, opt$contlim))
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

    ## samples per method without and with the sigma systematic (seed labels as before the renaming)
    itheta <- which(theta==thetas)
    samples <- list(sigmoid=fitsigmoid$t[, 1], erf=fiterf$t[, 1], comb=fitcomb$t[, 1], aic=averageboot)
    dsys <- list(sigmoid=dsyssigmoid, erf=dsyserf, comb=dsyscomb, aic=dsysaic)
    for(m in SIGMAMETHODS) {
      boots[[m]][iz+1, itheta, ] <- samples[[m]]
      bootssys[[m]][iz+1, itheta, ] <- samples[[m]] + sysnoise(nboot, dsys[[m]], c(opt$mode, "CSI", paste0("m", opt$bmass), paste0("th", theta), paste0("iz", iz), m))
    }

    saveRDS(list(fitsigmoid=fitsigmoid, fiterf=fiterf, fitcomb=fitcomb, average=average, averagese=averagese, weights=weights, dsysaic=dsysaic),
            outname("sigmafits", alltoken, errstring, "RDS", folder=file.path(opt$plotfolder, "fits"),
                    extra=c(paste0("th", theta), paste0("iz", iz))))

  }

}
## summary page: pull factors of all results (as the P_FSE page of finitevolume_modular.R)
plot_pull_summary(res$pull, res$iz, res$kernel,
                  main=sprintf("%s CSI sigma limit %s m%d %s%s: pull of sigma -> 0 vs smallest sigma", opt$mode, ctoken, opt$bmass, errstring, extsuffix))
dev.off()

## per method s<method>[-ext]: samples and table under the input tag and under the tag plus sig
save_sigma(boots, bootssys, res, function(m, tag, ext) outname("sigma", paste0("s", m, extsuffix), tag, ext), errstring)

if(!externalweights) saveRDS(weightlist, file=outname("sigmaweights", NULL, errstring, "RDS"))
