## common helper functions (analysis_helpers.R, in the same folder as this script); sourced first,
## because it loads hadron from HADRON_LIB before any other package can load another hadron version
scriptfile <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE))
source(file.path(if(length(scriptfile) == 1L) dirname(normalizePath(scriptfile)) else ".", "analysis_helpers.R"))

library("optparse")

## continuum limit of the HLT results at fixed sigma (first step of the CSI chain). Reads the HLT results of one
## kernel and momentum with error tag -e and writes the AIC average (caic3/caic4) and the linear fit through the
## three coarsest spacings (clin3) as <mode>_CSI_contlim_k<kernel>_c<..>_m<bmass>_<momentum>_err_<tag>.{RDS,csv}
## for tag = -e and -e plus cont, by default to <folder>/analyse/contlimit_CSI.

if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-t", "--momentum"), type = "character", default = "th2",
                help = "momentum [default %default]"),
    make_option(c("-m", "--mode"), type = "character", default = "DG",
                help = "mode: DG, DM, DM2 [default %default]"),
    make_option(c("-k", "--kernel"), type = "character", default = "sigmoid",
                help = "HLT kernel: sigmoid or erf [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "folder with results [default %default]"),
    make_option(c("-s", "--subfolder"), type = "character", default = "plots_backcomparison_3_sqrtsum",
                help = "subfolder after <ensemble>/<momentum> with the chosen HLT results [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "folder where plots and tables are stored; -1 uses <folder>/analyse/contlimit_CSI [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-e", "--error"), type = "character", default = "stat",
                help = "error tag of the HLT input: stat followed by any of HLT, FV [default %default]"),
    make_option(c("-n", "--nspacings"), type = "integer", default = 4,
                help = "number of lattice spacings of the AIC average: 4 (B64, C80, D96, E112) or 3 (without E112) [default %default]"),
    make_option(c("--fse"), action = "store_true", default = FALSE,
                help = "use the B result at L* (cB211.07.Lstar, finitevolume_modular.R) instead of B64; inputs and outputs of this chain are then in the subfolder Lstar [default %default]")

  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}
stopifnot(opt$nspacings %in% c(3, 4))
nspacings <- opt$nspacings
stopifnot(opt$kernel %in% c("sigmoid", "erf"))

check_errtag(opt$error, c("stat", "HLT", "FV"))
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
if(opt$folder == "-1") stop("please set --folder")
## results go to an analysis folder, not into the base folder with the ensemble folders
if(opt$plotfolder == "-1") opt$plotfolder <- analyse_folder(opt$folder, "contlimit", "CSI")
## with --fse all results of this run go to the subfolder Lstar (same file names)
opt$plotfolder <- fse_folder(opt$plotfolder, opt$fse)
dir.create(opt$plotfolder, showWarnings=FALSE, recursive=TRUE)
ktoken <- paste0("k", opt$kernel)
aictoken <- paste0("caic", nspacings)  ## AIC average with nspacings spacings

## input tables come from the HLT step and keep its column names eps (= sigma/M) and ieps (= isigma)
## read bootstrap samples (iz, isigma, boot) and mean-value tables of the error tag, ordered coarse -> fine
hltbase <- function(ens) sprintf("%s/%s/%s/%s/%s_m%d_%s_ik0", opt$folder, ens, opt$momentum, opt$subfolder, chosenstem, opt$bmass, opt$momentum)
data <- lapply(ensembles, function(ens) read_result(sprintf("%s_boots_err_%s.RDS", hltbase(ens), opt$error)))
tables <- lapply(ensembles, function(ens) read.table(hlt_meantable(hltbase(ens), opt$error), header=T))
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

# Name of an output file of this script: <mode>_CSI_contlim_k<kernel>_<ctoken>_m<bmass>_<momentum>_err_<tag>.<ext>.
outname <- function(ctoken, tag, ext) result_name(opt$plotfolder, opt$mode, "CSI", "contlim", c(ktoken, ctoken), opt$bmass, tag, ext, extra=opt$momentum)

pdf(outname(aictoken, opt$error, "pdf"))

afmbootsamples <- afm2_bootsamples(nboot, nspacings)
models <- contlim_models(afm^2)
linmodel <- linear3_model(afm^2)
for(iz in 0:zmax) {
  for(isigma in 0:(nsigma-1)) {
    ## one row per ensemble for this (iz, isigma); pick_one stops on missing or duplicated rows
    rowsel <- lapply(tables, function(tab) tab$iz==iz & tab$ieps==isigma)
    labels <- sprintf("%s %s iz %d isigma %d", ensembles, opt$momentum, iz, isigma)
    sigmas <- mapply(function(tab, sel, lab) pick_one(tab, sel, "eps", lab)*pick_one(tab, sel, "mass", lab),
                     tables, rowsel, labels, USE.NAMES=FALSE) / afm * hbarc
    stopifnot(sd(sigmas) < 0.01*mean(sigmas))
    sigma <- mean(sigmas)
    boots <- array(c(sapply(data, function(d) d[iz+1, isigma+1, ]), afmbootsamples), dim=c(nboot, 2*nspacings))
    y <- mapply(function(tab, sel, lab) pick_one(tab, sel, "rho", lab), tables, rowsel, labels, USE.NAMES=FALSE)
    check_boot_mean(y, boots[, 1:nspacings], sprintf("%s, iz %d, isigma %d (%s)", opt$momentum, iz, isigma, paste(ensembles, collapse=", ")))
    dy <- apply(boots[, 1:nspacings], 2, sd, na.rm=TRUE)

    ## fits entering the AIC average and the separate three-coarsest linear fit
    fits <- lapply(models, do_contlim_fit, x=afm^2, y=y, boots=boots, nboot=nboot)
    fitlin <- do_contlim_fit(linmodel, x=afm^2, y=y, boots=boots, nboot=nboot)
    aic <- contlim_aic_average(fits)

    plot_contlim(x=afm^2, y=y, dy=dy, fits=fits, models=models, aic=aic, main=paste("Z", iz, "sigma", isigma), ylab=modefolder,
                 fitlin=fitlin, linmodel=linmodel)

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
                  main=sprintf("%s CSI contlimit %s m%d %s %s %s: pull of the extrapolation vs finest spacing", opt$mode, ktoken, opt$bmass, opt$momentum, opt$error, aictoken))
dev.off()

## AIC average (caic3/caic4) and linear fit (clin3), each under the input tag and under the tag plus cont
save_contlim(reslist, reslistsys, reslistlinear, reslistlinearsys, restable,
             function(ctoken, tag, ext) outname(ctoken, tag, ext), aictoken, opt$error)
