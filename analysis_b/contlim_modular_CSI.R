## common helper functions (analysis_helpers.R, in the same folder as this script); sourced first,
## because it loads hadron from HADRON_LIB before any other package can load another hadron version
scriptfile <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE))
source(file.path(if(length(scriptfile) == 1L) dirname(normalizePath(scriptfile)) else ".", "analysis_helpers.R"))

library("optparse")


if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-t", "--momentum"), type = "character", default = "th2",
                help = "momentum [default %default]"),
    make_option(c("-m", "--mode"), type = "character", default = "DG",
                help = "mode: DG, DM, DM2 [default %default]"),
    make_option(c("-k", "--kernel"), type = "character", default = "sigmoid",
                help = "kernel [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "folder with results [default %default]"),
    make_option(c("-s", "--subfolder"), type = "character", default = "-1",
                help = "subfolder after ensemble with results [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "folder where plots and tables are stored [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-e", "--error"), type = "character", default = "stat",
                help = "errors included in data [default %default]"),
    make_option(c("-n", "--nspacings"), type = "integer", default = 3,
                help = "number of lattice spacings: 3 (B64, C80, D96) or 4 (+ E112) [default %default]"),
    make_option(c("--fse"), action = "store_true", default = FALSE,
                help = "use the B result at L* (cB211.07.Lstar, finitevolume_modular.R) instead of B64; inputs and outputs of this chain are then in the subfolder Lstar [default %default]")

  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}
stopifnot(opt$nspacings %in% c(3, 4))
nspacings <- opt$nspacings

## an error tag with FV (finite-volume error) is only valid together with --fse
check_error_fse(opt$error, opt$fse)
ms <- mode_settings(opt$mode)
modefolder <- ms$modefolder
zmax <- ms$zmax

## with --fse the B spacing is the result at L* (cB211.07.Lstar) from finitevolume_modular.R
ensembles <- hlt_ensembles(opt$fse)[1:nspacings]
afm <- afmall[1:nspacings]
dafm <- dafmall[1:nspacings]
chosenstem <- chosen_stem(opt$mode, opt$kernel)  ## chosen_<kernel>_BJnu
## with --fse all results of this run go to the subfolder Lstar (same file names)
opt$plotfolder <- fse_folder(opt$plotfolder, opt$fse)
dir.create(opt$plotfolder, showWarnings=FALSE, recursive=TRUE)
nsptag <- paste0("nsp", nspacings)  ## number of lattice spacings, part of all output file names

## input tables come from the HLT step and keep its column names eps (= sigma/M) and ieps (= isigma)
## read bootstrap samples (iz, isigma, boot) and mean-value tables, ordered coarse -> fine
data <- lapply(ensembles, function(ens) readRDS(sprintf("%s/%s/%s/%s/%s_m%d_%s_ik0_boots_err_%s.RDS", opt$folder, ens, opt$momentum, opt$subfolder, chosenstem, opt$bmass, opt$momentum, opt$error)))
## mean values from the table that belongs to the error string (or to the error string without its last part)
tables <- lapply(ensembles, function(ens) read.table(meantable_file(sprintf("%s/%s/%s/%s/%s_m%d_%s_ik0", opt$folder, ens, opt$momentum, opt$subfolder, chosenstem, opt$bmass, opt$momentum), opt$error), header=T))
nsigma <- dim(data[[1]])[2]
nboot <- dim(data[[1]])[3]
for(d in data) {
  stopifnot(nsigma == dim(d)[2])
  stopifnot(nboot == dim(d)[3])
}

reslist <- list()
reslistlinear <- list()
reslistsys <- list()
reslistlinearsys <- list()
restable <- data.frame(iz=c(), isigma=c(), sigma=c(), rho=c(), drho=c(), dsys=c(), dtot=c(), pull=c(), cutoff=c(), extrapolation=c())

pdf(sprintf("%s/%s_CSI_contlimit_%s_m%d_%s_%s_%s_cont.pdf", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, opt$momentum, opt$error, nsptag))

afmbootsamples <- parametric.bootstrap(nboot, afm, dafm, 1234)^2
models <- contlim_models(afm^2)
linmodel <- linear3_model(afm^2)
for(iz in 0:zmax) {
  for(isigma in 0:(nsigma-1)) {
    sigmas <- sapply(tables, function(tab) tab$eps[tab$iz==iz & tab$ieps==isigma] * tab$mass[tab$iz==iz & tab$ieps==isigma]) / afm * hbarc
    stopifnot(sd(sigmas) < 0.01*mean(sigmas))
    sigma <- mean(sigmas)
    boots <- array(c(sapply(data, function(d) d[iz+1, isigma+1, ]), afmbootsamples), dim=c(nboot, 2*nspacings))
    y <- sapply(tables, function(tab) tab$rho[tab$iz==iz & tab$ieps==isigma])
    check_boot_mean(y, boots[, 1:nspacings], sprintf("%s, iz %d, isigma %d (%s)", opt$momentum, iz, isigma, paste(ensembles, collapse=", ")))
    dy <- apply(boots[, 1:nspacings], 2, sd, na.rm=TRUE)

    ## fits entering the AIC average and the separate three-coarsest linear fit
    fits <- lapply(models, do_contlim_fit, x=afm^2, y=y, boots=boots, nboot=nboot)
    fitlin <- do_contlim_fit(linmodel, x=afm^2, y=y, boots=boots, nboot=nboot)
    aic <- contlim_aic_average(fits)

    plot_contlim(x=afm^2, y=y, dy=dy, fits=fits, models=models, aic=aic, main=paste("Z", iz, "sigma", isigma), ylab=modefolder)

    out <- contlim_results(aic, fits, models, fitlin, linmodel, x=afm^2, y=y, nboot=nboot,
                           seedlabels=c(opt$mode, "CSI", opt$kernel, paste0("m", opt$bmass), opt$momentum, paste0("iz", iz), paste0("isigma", isigma)))
    key <- paste0("iz", iz, "sigma", isigma)
    reslist[[key]] <- c(out$res, iz=iz, isigma=isigma)
    reslistsys[[key]] <- c(out$ressys, iz=iz, isigma=isigma)
    reslistlinear[[key]] <- c(out$reslin, iz=iz, isigma=isigma)
    reslistlinearsys[[key]] <- c(out$reslinsys, iz=iz, isigma=isigma)
    restable <- rbind(restable, data.frame(iz=iz, isigma=isigma, sigma=sigma, out$rows))
  }
}
## summary page: pull factors of all results (as the P_FSE page of finitevolume_modular.R)
plot_pull_summary(restable$pull, restable$iz, restable$extrapolation,
                  main=sprintf("%s CSI contlimit %s m%d %s %s %s: pull of the extrapolation vs finest spacing", opt$mode, opt$kernel, opt$bmass, opt$momentum, opt$error, nsptag))
dev.off()

outname <- function(suffix) sprintf("%s/%s_CSI_contlimit_%s_m%d_%s_%s_%s_%s", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, opt$momentum, opt$error, nsptag, suffix)
saveRDS(object=reslist, file=outname("AIC.RDS"))
saveRDS(object=reslistlinear, file=outname("linear.RDS"))
saveRDS(object=reslistsys, file=outname("cont_AIC.RDS"))
saveRDS(object=reslistlinearsys, file=outname("cont_linear.RDS"))
write.table(restable, file=outname("cont.csv"))
