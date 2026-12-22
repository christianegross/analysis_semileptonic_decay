## common helper functions (analysis_helpers.R, in the same folder as this script); sourced first,
## because it loads hadron from HADRON_LIB before any other package can load another hadron version
scriptfile <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE))
source(file.path(if(length(scriptfile) == 1L) dirname(normalizePath(scriptfile)) else ".", "analysis_helpers.R"))

library("optparse")
library("christianesfunctions")

## sigma -> 0 limit per ensemble (first step of the SCI and SIC chains). Reads the HLT results of both kernels
## with error tag -e and writes, per method (ssigmoid, serf, scomb, saic),
##   <plotfolder>/tables_fourlatticespacings[/Lstar]/<mode>_SCI_sigma_s<method>_m<bmass>_err_<tag>.{RDS,csv}
## for tag = -e and tag = -e plus sig (with the systematic of the sigma limit). Default plotfolder:
## <base>/analyse/sigma_SCI/<ensemble> (layout <base>/analyse/<type>_<chain>, analysis_helpers.R).

if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-m", "--mode"), type = "character", default = "DG",
                help = "mode: DG, DM, DM2 [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "folder of the ensemble with the HLT results, <base>/<ensemble> with the long ensemble name (e.g. cB211.07.64) [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "folder of this ensemble whose subfolder tables_fourlatticespacings receives plots and tables; -1 uses <base>/analyse/sigma_SCI/<ensemble> with <base> the folder above --folder [default %default]"),
    make_option(c("-l", "--ensemble"), type = "character", default = "-1",
                help = "ensemble to look at, long name (e.g. cB211.07.64); must be the last part of --folder [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-e", "--error"), type = "character", default = "stat",
                help = "error tag of the HLT input: stat followed by any of HLT, FV [default %default]"),
    make_option(c("-s", "--subfolder"), type = "character", default = "plots_backcomparison_3_sqrtsum",
                help = "subfolder where results are stored [default %default]"),
    make_option(c("--fse"), action = "store_true", default = FALSE,
                help = "use the B result at L* (cB211.07.Lstar, finitevolume_modular.R) instead of B64; inputs and outputs of this chain are then in the subfolder Lstar [default %default]")

  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}


errstring <- opt$error
check_errtag(errstring, c("stat", "HLT", "FV"))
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

## folders carry the long ensemble name everywhere: the folder of the ensemble must end in it, so that
## contlim_modular_SCI.R finds the results under <base>/analyse/sigma_SCI/<ensemble>/tables_fourlatticespacings
if(opt$folder == "-1") stop("please set --folder")
if(basename(sub("/+$", "", opt$folder)) != opt$ensemble) {
  stop(sprintf("--folder %s does not end in the ensemble name %s", opt$folder, opt$ensemble))
}

## plots and tables go to <base>/analyse/sigma_SCI/<ensemble>, not into the folder with the HLT results
if(opt$plotfolder=="-1") opt$plotfolder <- file.path(analyse_folder(dirname(sub("/+$", "", opt$folder)), "sigma", "SCI"), opt$ensemble)
## all output goes to tables_fourlatticespacings, which contlim_modular_SCI.R reads by default
outfolder <- fse_folder(file.path(opt$plotfolder, ENSSUBFOLDER), opt$fse)  ## with --fse: subfolder Lstar
dir.create(file.path(outfolder, "fits"), showWarnings=FALSE, recursive=TRUE)

# Name of an output file of this script: <mode>_SCI_<step>_<choices>_m<bmass>[_<extra>]_err_<tag>.<ext>.
outname <- function(step, choices, tag, ext, folder=outfolder, extra=NULL) {
  result_name(folder, opt$mode, "SCI", step, choices, opt$bmass, tag, ext, extra=extra)
}

thetas <- THETAS

res <- data.frame(mass=c(), iz=c(), theta=c(), rho=c(), drho=c(), pull=c(), dsys=c(), kernel=c(), weight=c())

pdf(outname("sigma", NULL, errstring, "pdf"), title="")
for(theta in thetas) {
  ## HLT results of one kernel: <folder>/th<theta>/<subfolder>/<modeprefix>chosen_<kernel>_BJnu_m<mass>_th<theta>_ik0<suffix>
  infile <- function(kernel, suffix) sprintf("%s/th%s/%s/%s_m%d_th%s_ik0%s", opt$folder, as.character(theta), opt$subfolder, chosen_stem(opt$mode, kernel), opt$bmass, as.character(theta), suffix)
  ## mean values from the table of the error tag
  tablesigmoid <- read.table(hlt_meantable(infile("sigmoid", ""), errstring), header=T)
  tableerf <- read.table(hlt_meantable(infile("erf", ""), errstring), header=T)
  ## rows in the order of the bootstrap arrays (iz, ieps), so that x, y and the samples belong together
  tablesigmoid <- tablesigmoid[order(tablesigmoid$iz, tablesigmoid$ieps), ]
  tableerf <- tableerf[order(tableerf$iz, tableerf$ieps), ]

  ## eps is sigma/M and mass is a*M, so sigma[GeV] = eps * mass / a[fm] * hbarc (as in contlim_modular_CSI.R)
  tablesigmoid$sigma <- tablesigmoid$eps * tablesigmoid$mass / afm * hbarc
  tableerf$sigma <- tableerf$eps * tableerf$mass / afm * hbarc

  ## bootstrap samples (iz, isigma, boot)
  bootsigmoid <- readRDS(infile("sigmoid", sprintf("_boots_err_%s.RDS", errstring)))
  booterf <- readRDS(infile("erf", sprintf("_boots_err_%s.RDS", errstring)))

  ## allocate result arrays (iz, theta, boot) per method once the number of bootstrap samples is known
  if(theta == thetas[1]) {
    nboot <- dim(bootsigmoid)[3]
    boots <- bootssys <- setNames(lapply(SIGMAMETHODS, function(m) array(NA, dim=c(zmax+1, length(thetas), nboot))), SIGMAMETHODS)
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

    ## fits through sigma_nlsfit (analysis_helpers.R): a failed fit gives a warning and NA results instead of stopping
    fitlabel <- function(k) sprintf("%s %s theta %s iz %d m%d", opt$ensemble, k, theta, iz, opt$bmass)
    fitsigmoid <- sigma_nlsfit(fitlabel("sigmoid"), fn=fitfn, par.guess=c(1, 1, 1), y=tablesigmoid$rho[tablesigmoid$iz==iz], x=xsigmoid, bsamples=bssigmoid, success.infos = 1:4, na.rm=T)
    fiterf <- sigma_nlsfit(fitlabel("erf"), fn=fitfn, par.guess=c(1, 1, 1), y=tableerf$rho[tableerf$iz==iz], x=xerf, bsamples=bserf, success.infos = 1:4, na.rm=T)

    maskfn <- c(rep(T, length(xsigmoid)), rep(F, length(xerf)))
    bscomb <- cbind(bssigmoid, bserf)

    fitcomb <- sigma_nlsfit(fitlabel("comb"), fn=fitfncomb, x=c(xsigmoid, xerf),
                            y=c(tablesigmoid$rho[tablesigmoid$iz==iz], tableerf$rho[tableerf$iz==iz]), bsamples=bscomb,
                            par.guess=c(1, 1, 1,1, 1),
                            maskfn=maskfn, na.rm=T)

    ## AIC weights (failed fits: 0), AIC average, plot, and pulls/systematics of all four results (analysis_helpers.R)
    weights <- sigma_aic_weights(list(fitsigmoid, fiterf, fitcomb))
    aic <- sigma_aic_average(list(fitsigmoid, fiterf, fitcomb), weights)
    plot_sigma_fits(fitsigmoid, fiterf, fitcomb, weights, aic, ylab=modefolder,
                    main=paste(opt$ensemble, "mass", opt$bmass, "theta", as.character(theta), "iz", iz))
    sr <- sigma_results(fitsigmoid, fiterf, fitcomb, weights, aic)
    res <- rbind(res, data.frame(mass=opt$bmass, iz=iz, theta=theta, sr$rows))

    ## samples per method without and with the sigma systematic (seed labels as before the renaming); no noise for NA dsys
    itheta <- which(theta==thetas)
    for(m in SIGMAMETHODS) {
      boots[[m]][iz+1, itheta, ] <- sr$samples[[m]]
      noise <- if(is.finite(sr$dsys[[m]])) sysnoise(nboot, sr$dsys[[m]], c(opt$mode, "SCI", opt$ensemble, paste0("m", opt$bmass), paste0("th", theta), paste0("iz", iz), m)) else NA_real_
      bootssys[[m]][iz+1, itheta, ] <- sr$samples[[m]] + noise
    }
    saveRDS(list(fitsigmoid=fitsigmoid, fiterf=fiterf, fitcomb=fitcomb, average=aic$average, averagese=aic$se, weights=weights, dsysaic=aic$dsys),
            outname("sigmafits", NULL, errstring, "RDS", folder=file.path(outfolder, "fits"), extra=c(paste0("th", theta), paste0("iz", iz))))

  }

}
## summary page: pull factors of all results (as the P_FSE page of finitevolume_modular.R)
plot_pull_summary(res$pull, res$iz, res$kernel,
                  main=sprintf("%s SCI sigma limit %s m%d %s: pull of sigma -> 0 vs smallest sigma", opt$mode, opt$ensemble, opt$bmass, errstring))
dev.off()

## per method s<method>: samples and table under the input tag and under the tag plus sig
save_sigma(boots, bootssys, res, function(m, tag, ext) outname("sigma", paste0("s", m), tag, ext), errstring)
