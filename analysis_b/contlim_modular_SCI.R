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
    make_option(c("-k", "--kernel"), type = "character", default = "aic",
                help = "kernel [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "folder with results [default %default]"),
    make_option(c("-s", "--subfolder"), type = "character", default = "analyse/tables_fourlatticespacings",
                help = "subfolder after ensemble with the output of sigma_modular_SCI.R [default %default]"),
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

## with --fse the B results are those at L* (folder BLstar) and all inputs and outputs are in the
## subfolder Lstar of the usual folders
ensembles <- short_ensembles(opt$fse)[1:nspacings]
opt$subfolder <- fse_folder(opt$subfolder, opt$fse)
opt$plotfolder <- fse_folder(opt$plotfolder, opt$fse)
dir.create(opt$plotfolder, showWarnings=FALSE, recursive=TRUE)
afm <- afmall[1:nspacings]
dafm <- dafmall[1:nspacings]

nsptag <- paste0("nsp", nspacings)  ## number of lattice spacings, part of all output file names

## read bootstrap samples (iz, theta, boot) of the sigma -> 0 limit, ordered coarse -> fine;
## samples and mean values both come from the output folder of sigma_modular_SCI.R
data <- lapply(ensembles, function(ens) readRDS(sprintf("%s/%s/%s/%s_SCI_sigma_%s_m%d_%s.RDS", opt$folder, ens, opt$subfolder, opt$mode, opt$kernel, opt$bmass, opt$error)))
ntheta <- dim(data[[1]])[2]
nboot <- dim(data[[1]])[3]
for(d in data) {
  stopifnot(ntheta == dim(d)[2])
  stopifnot(nboot == dim(d)[3])
}

## read mean-value tables
tablefile <- function(ens, suffix) sprintf("%s/%s/%s/%s_SCI_sigma_m%d_%s%s.csv", opt$folder, ens, opt$subfolder, opt$mode, opt$bmass, opt$error, suffix)
if(all(file.exists(sapply(ensembles, tablefile, suffix="")))) {
  tables <- lapply(ensembles, function(ens) read.table(tablefile(ens, ""), header=T))
} else if(all(file.exists(sapply(ensembles, tablefile, suffix="_smear")))) {
  tables <- lapply(ensembles, function(ens) read.table(tablefile(ens, "_smear"), header=T))
} else stop("results tables could not be read in")
tables <- lapply(tables, function(tab) tab[tab$kernel==opt$kernel, ])


reslist <- list()
reslistlinear <- list()
reslistsys <- list()
reslistlinearsys <- list()
restable <- data.frame(iz=c(), theta=c(), rho=c(), drho=c(), dsys=c(), dtot=c(), pull=c(), cutoff=c(), extrapolation=c())

pdf(sprintf("%s/%s_SCI_contlimit_%s_m%d_%s_%s_cont.pdf", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, opt$error, nsptag))

afmbootsamples <- parametric.bootstrap(nboot, afm, dafm, 1234)^2
models <- contlim_models(afm^2)
linmodel <- linear3_model(afm^2)
thetas <- THETAS
for(theta in thetas) {
  for(iz in 0:zmax) {

    boots <- array(c(sapply(data, function(d) d[iz+1, which(theta==thetas), ]), afmbootsamples), dim=c(nboot, 2*nspacings))
    y <- sapply(tables, function(tab) tab$rho[tab$iz==iz & tab$theta==theta])
    check_boot_mean(y, boots[, 1:nspacings], sprintf("theta %s, iz %d (%s)", theta, iz, paste(ensembles, collapse=", ")))
    dy <- apply(boots[, 1:nspacings], 2, sd, na.rm=TRUE)

    ## fits entering the AIC average and the separate three-coarsest linear fit
    fits <- lapply(models, do_contlim_fit, x=afm^2, y=y, boots=boots, nboot=nboot)
    fitlin <- do_contlim_fit(linmodel, x=afm^2, y=y, boots=boots, nboot=nboot)
    aic <- contlim_aic_average(fits)

    plot_contlim(x=afm^2, y=y, dy=dy, fits=fits, models=models, aic=aic, main=paste("Z", iz, "theta", theta), ylab=modefolder)

    out <- contlim_results(aic, fits, models, fitlin, linmodel, x=afm^2, y=y, nboot=nboot,
                           seedlabels=c(opt$mode, "SCI", opt$kernel, paste0("m", opt$bmass), paste0("th", theta), paste0("iz", iz)))
    key <- paste0("iz", iz, "theta", theta)
    reslist[[key]] <- c(out$res, iz=iz)
    reslistsys[[key]] <- c(out$ressys, iz=iz)
    reslistlinear[[key]] <- c(out$reslin, iz=iz)
    reslistlinearsys[[key]] <- c(out$reslinsys, iz=iz)
    restable <- rbind(restable, data.frame(iz=iz, theta=theta, out$rows))
  }
}
## summary page: pull factors of all results (as the P_FSE page of finitevolume_modular.R)
plot_pull_summary(restable$pull, restable$iz, restable$extrapolation,
                  main=sprintf("%s SCI contlimit %s m%d %s %s: pull of the extrapolation vs finest spacing", opt$mode, opt$kernel, opt$bmass, opt$error, nsptag))
dev.off()

outname <- function(suffix) sprintf("%s/%s_SCI_contlimit_%s_m%d_%s_%s_%s", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, opt$error, nsptag, suffix)
saveRDS(object=reslist, file=outname("AIC.RDS"))
saveRDS(object=reslistlinear, file=outname("linear.RDS"))
saveRDS(object=reslistsys, file=outname("cont_AIC.RDS"))
saveRDS(object=reslistlinearsys, file=outname("cont_linear.RDS"))
write.table(restable, file=outname("cont.csv"))
