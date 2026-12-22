## common helper functions (analysis_helpers.R, in the same folder as this script); sourced first,
## because it loads hadron from HADRON_LIB before any other package can load another hadron version
scriptfile <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE))
source(file.path(if(length(scriptfile) == 1L) dirname(normalizePath(scriptfile)) else ".", "analysis_helpers.R"))

library("optparse")

## continuum limit of the sigma -> 0 results (second step of the SCI chain). Reads
##   <folder>/<ensemble>/<subfolder>/<mode>_SCI_sigma_s<kernel>_m<bmass>_err_<error>.{RDS,csv}
## of every ensemble (folder = <base>/analyse/sigma_SCI) and writes the AIC average (caic3/caic4) and the linear fit
## through the three coarsest spacings (clin3) as <mode>_SCI_contlim_s<kernel>_c<..>_m<bmass>_err_<tag>.{RDS,csv} for
## tag = -e and -e plus cont, by default to analyse/contlimit_SCI next to --folder.

if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-m", "--mode"), type = "character", default = "DG",
                help = "mode: DG, DM, DM2 [default %default]"),
    make_option(c("-k", "--kernel"), type = "character", default = "aic",
                help = "result of the sigma -> 0 limit: sigmoid, erf, comb, aic [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "output folder of sigma_modular_SCI.R with one folder per ensemble, named with the long ensemble name (<base>/analyse/sigma_SCI) [default %default]"),
    make_option(c("-s", "--subfolder"), type = "character", default = "tables_fourlatticespacings",
                help = "subfolder after <folder>/<ensemble> with the output of sigma_modular_SCI.R [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "folder where plots and tables are stored; -1 uses contlimit_SCI next to --folder (<base>/analyse/contlimit_SCI) [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-e", "--error"), type = "character", default = "stat",
                help = "error tag of the input: stat followed by any of HLT, FV, sig [default %default]"),
    make_option(c("-n", "--nspacings"), type = "integer", default = 4,
                help = "number of lattice spacings of the AIC average: 4 (cB211.07.64, cC211.06.80, cD211.054.96, cE211.044.112) or 3 (without cE211.044.112) [default %default]"),
    make_option(c("--fse"), action = "store_true", default = FALSE,
                help = "use the B result at L* (cB211.07.Lstar, finitevolume_modular.R) instead of B64; inputs and outputs of this chain are then in the subfolder Lstar [default %default]")

  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}
stopifnot(opt$nspacings %in% c(3, 4))
nspacings <- opt$nspacings
stopifnot(opt$kernel %in% SIGMAMETHODS)
stoken <- paste0("s", opt$kernel)

check_errtag(opt$error, c("stat", "HLT", "FV", "sig"))
## an error tag with FV (finite-volume error) is only valid together with --fse
check_error_fse(opt$error, opt$fse)
ms <- mode_settings(opt$mode)
modefolder <- ms$modefolder
zmax <- ms$zmax

## folders carry the long ensemble names (as the HLT results); with --fse the B results are those at
## L* (cB211.07.Lstar) and all inputs and outputs are in the subfolder Lstar of the usual folders
ensembles <- hlt_ensembles(opt$fse)[1:nspacings]
if(opt$folder == "-1") stop("please set --folder")
## results go to analyse/contlimit_SCI next to the sigma folder
if(opt$plotfolder == "-1") opt$plotfolder <- sibling_folder(opt$folder, "contlimit", "SCI")
opt$subfolder <- fse_folder(opt$subfolder, opt$fse)
opt$plotfolder <- fse_folder(opt$plotfolder, opt$fse)
dir.create(opt$plotfolder, showWarnings=FALSE, recursive=TRUE)
afm <- afmall[1:nspacings]
dafm <- dafmall[1:nspacings]

aictoken <- paste0("caic", nspacings)  ## AIC average with nspacings spacings

## read bootstrap samples (iz, theta, boot) and mean-value tables of the sigma -> 0 limit, ordered coarse -> fine
inname <- function(ens, ext) result_name(file.path(opt$folder, ens, opt$subfolder), opt$mode, "SCI", "sigma", stoken, opt$bmass, opt$error, ext)
data <- lapply(ensembles, function(ens) read_result(inname(ens, "RDS")))
tables <- lapply(ensembles, function(ens) read_result(inname(ens, "csv")))
## the table of the chosen method must contain only rows of that method
for(i in seq_along(ensembles)) {
  if(!all(tables[[i]]$kernel == opt$kernel)) stop("table ", inname(ensembles[i], "csv"), " contains rows of another sigma method")
}
ntheta <- dim(data[[1]])[2]
nboot <- dim(data[[1]])[3]
for(d in data) {
  stopifnot(ntheta == dim(d)[2])
  stopifnot(nboot == dim(d)[3])
}


reslist <- list()
reslistlinear <- list()
reslistsys <- list()
reslistlinearsys <- list()
restable <- data.frame(iz=c(), theta=c(), rho=c(), drho=c(), dsys=c(), dtot=c(), pull=c(), cutoff=c(), extrapolation=c())

# Name of an output file of this script: <mode>_SCI_contlim_s<kernel>_<ctoken>_m<bmass>_err_<tag>.<ext>.
outname <- function(ctoken, tag, ext) result_name(opt$plotfolder, opt$mode, "SCI", "contlim", c(stoken, ctoken), opt$bmass, tag, ext)

pdf(outname(aictoken, opt$error, "pdf"))

afmbootsamples <- afm2_bootsamples(nboot, nspacings)
models <- contlim_models(afm^2)
linmodel <- linear3_model(afm^2)
thetas <- THETAS
for(theta in thetas) {
  for(iz in 0:zmax) {

    boots <- array(c(sapply(data, function(d) d[iz+1, which(theta==thetas), ]), afmbootsamples), dim=c(nboot, 2*nspacings))
    y <- mapply(function(tab, ens) pick_one(tab, tab$iz==iz & tab$theta==theta, "rho", label=sprintf("%s theta %s iz %d", ens, theta, iz)),
                tables, ensembles, USE.NAMES=FALSE)
    check_boot_mean(y, boots[, 1:nspacings], sprintf("theta %s, iz %d (%s)", theta, iz, paste(ensembles, collapse=", ")))
    dy <- apply(boots[, 1:nspacings], 2, sd, na.rm=TRUE)

    ## fits entering the AIC average and the separate three-coarsest linear fit
    fits <- lapply(models, do_contlim_fit, x=afm^2, y=y, boots=boots, nboot=nboot)
    fitlin <- do_contlim_fit(linmodel, x=afm^2, y=y, boots=boots, nboot=nboot)
    aic <- contlim_aic_average(fits)

    plot_contlim(x=afm^2, y=y, dy=dy, fits=fits, models=models, aic=aic, main=paste("Z", iz, "theta", theta), ylab=modefolder,
                 fitlin=fitlin, linmodel=linmodel)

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
                  main=sprintf("%s SCI contlimit %s m%d %s %s: pull of the extrapolation vs finest spacing", opt$mode, stoken, opt$bmass, opt$error, aictoken))
dev.off()

## AIC average (caic3/caic4) and linear fit (clin3), each under the input tag and under the tag plus cont
save_contlim(reslist, reslistsys, reslistlinear, reslistlinearsys, restable,
             function(ctoken, tag, ext) outname(ctoken, tag, ext), aictoken, opt$error)
