## common helper functions (analysis_helpers.R, in the same folder as this script); sourced first,
## because it loads hadron from HADRON_LIB before any other package can load another hadron version
scriptfile <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE))
source(file.path(if(length(scriptfile) == 1L) dirname(normalizePath(scriptfile)) else ".", "analysis_helpers.R"))

library("christianesfunctions")
library("optparse")
library("splines")

## integral over omega^2 per ensemble (second step of the SIC chain). Reads the output of sigma_modular_SCI.R,
##   <folder>/<ensemble>/tables_fourlatticespacings[/Lstar]/<mode>_SCI_sigma_s<kernel>_m<bmass>_err_<error>.{RDS,csv}
## (folder = <base>/analyse/sigma_SCI) and writes per integration rule
##   <plotfolder>/<ensemble>/tables_fourlatticespacings[/Lstar]/<mode>_SIC_integral_s<kernel>_i<rule>_m<bmass>_err_<tag>.{RDS,csv}
## (ispline, itrap, isimpson, iavg) for tag = -e, and the average also for -e plus int; plotfolder is by default
## analyse/integral_SIC next to --folder.
## The meson masses M_I, M_F (omega_max) of the ensemble are read from contlim_masses.R,
##   <massfolder>[/Lstar]/masses_single_err_<masserror>.csv (masserror: stat, or stat_FV if --error contains FV).

if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-m", "--mode"), type = "character", default = "DG",
                help = "mode: DG, DM, DM2 [default %default]"),
    make_option(c("-k", "--kernel"), type = "character", default = "aic",
                help = "result of the sigma -> 0 limit: sigmoid, erf, comb, aic [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "output folder of sigma_modular_SCI.R with one folder per ensemble (<base>/analyse/sigma_SCI) [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "folder with one folder per ensemble where plots and tables are stored; -1 uses integral_SIC next to --folder (<base>/analyse/integral_SIC) [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-e", "--error"), type = "character", default = "stat",
                help = "error tag of the input: stat followed by any of HLT, FV, sig [default %default]"),
    make_option(c("-a", "--massfolder"), type = "character", default = "-1",
                help = "output folder of contlim_masses.R (<base>/analyse/masses); the subfolder Lstar is added with --fse [default %default]"),
    make_option(c("--masserror"), type = "character", default = "-1",
                help = "error tag of the meson masses; -1: stat, or stat_FV if --error contains FV [default %default]"),
    make_option(c("-l", "--ensemble"), type = "character", default = "-1",
                help = "ensemble that is analysed, long name (e.g. cB211.07.64); its folder in --folder is read [default %default]"),
    make_option(c("--fse"), action = "store_true", default = FALSE,
                help = "use the B result at L* (cB211.07.Lstar, finitevolume_modular.R) instead of B64; inputs and outputs of this chain are then in the subfolder Lstar [default %default]")

  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}


errstring <- opt$error
check_errtag(errstring, c("stat", "HLT", "FV", "sig"))
## an error tag with FV (finite-volume error) is only valid together with --fse
check_error_fse(opt$error, opt$fse)
ms <- mode_settings(opt$mode)
modefolder <- ms$modefolder
zmax <- ms$zmax
stopifnot(opt$kernel %in% SIGMAMETHODS)
stoken <- paste0("s", opt$kernel)

## the ensemble is given by its long name, which is also its folder name in --folder (as written by sigma_modular_SCI.R)
if(!(opt$ensemble %in% hlt_ensembles(opt$fse))) {
  stop(sprintf("ensemble %s cannot be used %s --fse; allowed: %s", opt$ensemble, ifelse(opt$fse, "with", "without"),
               paste(hlt_ensembles(opt$fse), collapse=", ")))
}
if(opt$folder == "-1") stop("please set --folder")
if(opt$plotfolder=="-1") opt$plotfolder <- sibling_folder(opt$folder, "integral", "SIC")

## input <folder>/<ensemble>/tables_fourlatticespacings, output <plotfolder>/<ensemble>/tables_fourlatticespacings,
## with --fse their subfolders Lstar (ensemble_folder in analysis_helpers.R)
infolder <- ensemble_folder(opt$folder, opt$ensemble, opt$fse)
outfolder <- ensemble_folder(opt$plotfolder, opt$ensemble, opt$fse)
dir.create(outfolder, showWarnings=FALSE, recursive=TRUE)

## read in the output of sigma_modular_SCI.R
inname <- function(ext) result_name(infolder, opt$mode, "SCI", "sigma", stoken, opt$bmass, errstring, ext)
res <- read_result(inname("csv"))
## the table of the chosen method must contain only rows of that method
if(!all(res$kernel == opt$kernel)) stop("table ", inname("csv"), " contains rows of another sigma method")
boot <- read_result(inname("RDS"))
stopifnot(dim(boot)[1] == zmax+1)
nboot <- dim(boot)[3]

## meson masses of this ensemble from contlim_masses.R (masses per ensemble; B at L* is in the subfolder Lstar),
## error tag stat, or stat_FV if --error contains FV (--masserror overrides it)
if(opt$massfolder == "-1") stop("please set --massfolder, the output folder of contlim_masses.R (e.g. <base>/analyse/masses)")
masstag <- if(opt$masserror == "-1") mass_errtag(opt$error, cont=FALSE) else opt$masserror
check_errtag(masstag, c("stat", "FV"))
check_error_fse(masstag, opt$fse)
massfile <- mass_single_name(fse_folder(opt$massfolder, opt$fse), masstag, "csv")
masses <- read_mass_result(massfile, opt$bmass, ensemble=opt$ensemble)
message(sprintf("meson masses of %s from %s: M_I = %.5f GeV, M_F = %.5f GeV", opt$ensemble, massfile, masses[["M_I"]], masses[["M_F"]]))
resint <- data.frame(iz=c(), int=c(), dint=c(), dsys=c(), pull=c(), type=c())
bsint <- array(NA, dim=c(5, zmax+2, nboot))

# Name of an output file of this script: <mode>_SIC_integral_s<kernel>[_<itoken>]_m<bmass>_err_<tag>.<ext>.
outname <- function(itoken, tag, ext) result_name(outfolder, opt$mode, "SIC", "integral", c(stoken, itoken), opt$bmass, tag, ext)

pdf(outname(NULL, errstring, "pdf"), title="")

grid <- omega2_grid(masses[["M_F"]], masses[["M_I"]])
xval <- grid$xval
thetas <- THETAS
upperbound <- grid$upperbound
for(iz in 0:zmax) {
  ## set boundaries, integral points

  ## one value per momentum, in the order of THETAS (as xval and the bootstrap samples)
  yval <- c(0, sapply(thetas, function(th) pick_one(res, res$mass==opt$bmass & res$iz==iz & res$theta==th, "rho")))

  bsamples <- array(NA, dim=c(nboot, 11))
  bsamples[, 1] <- 0
  bsamples[, 2:11] <- t(boot[iz+1, ,])
  ## take out negative values
  # bsamples <- (bsamples + abs(bsamples))/2
  check_boot_mean(yval[-1], bsamples[, -1], sprintf("spectrum Z %d, mass %d", iz, opt$bmass))
  intres <- integrate_spectrum(xval, yval, bsamples, upperbound, ylab=modefolder,
                               main=paste("spline interpolation mass", opt$bmass, "Z", iz))
  resint <- rbind(resint, data.frame(iz=iz, intres$rows))
  bsint[1:4, iz+1, ] <- intres$boots
  bsint[5, iz+1, ] <- intres$boots[4, ] + sysnoise(nboot, intres$dsys, c(opt$mode, "SIC", opt$ensemble, opt$kernel, paste0("m", opt$bmass), paste0("iz", iz)))
}

## sum of all Z-components

## set boundaries, integral points

## sum over all Z per momentum, in the order of THETAS
yval <- c(0, sapply(thetas, function(th) sum(sapply(0:zmax, function(iz) pick_one(res, res$mass==opt$bmass & res$iz==iz & res$theta==th, "rho")))))
bsamples <- array(NA, dim=c(nboot, 11))
bsamples[, 1] <- 0
bsamples[, 2:11] <- t(apply(boot, c(2, 3), sum))
## take out negative values
# bsamples <- (bsamples + abs(bsamples))/2
check_boot_mean(yval[-1], bsamples[, -1], sprintf("spectrum Z %d, mass %d", zmax+1, opt$bmass))
intres <- integrate_spectrum(xval, yval, bsamples, upperbound, ylab=modefolder,
                             main=paste("spline interpolation mass", opt$bmass, "Z", zmax+1))
resint <- rbind(resint, data.frame(iz=zmax+1, intres$rows))
bsint[1:4, zmax+2, ] <- intres$boots
bsint[5, zmax+2, ] <- intres$boots[4, ] + sysnoise(nboot, intres$dsys, c(opt$mode, "SIC", opt$ensemble, opt$kernel, paste0("m", opt$bmass), paste0("iz", zmax+1)))
## summary page: pull factors of the integration systematic (average rows only; the single rules have pull 0),
## as the P_FSE page of finitevolume_modular.R
pullrows <- resint[resint$type == "average", ]
plot_pull_summary(pullrows$pull, pullrows$iz, pullrows$type,
                  main=sprintf("%s SIC integral %s %s m%d %s: pull between integration rules", opt$mode, opt$ensemble, stoken, opt$bmass, errstring))
dev.off()

## save results: one file per rule (ispline, itrap, isimpson, iavg) under the input tag, the average also with int
save_integrals(bsint, resint, outname, errstring)
