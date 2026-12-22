## common helper functions (analysis_helpers.R, in the same folder as this script); sourced first,
## because it loads hadron from HADRON_LIB before any other package can load another hadron version
scriptfile <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE))
source(file.path(if(length(scriptfile) == 1L) dirname(normalizePath(scriptfile)) else ".", "analysis_helpers.R"))

library("christianesfunctions")
library("optparse")
library("splines")

## integral over omega^2 of the continuum spectra (last step of the SCI chain). Reads
##   <folder>/<mode>_SCI_contlim_s<kernel>_c<contlim>_m<bmass>_err_<error>.{RDS,csv}
## and writes per integration rule <mode>_SCI_integral_s<kernel>_c<contlim>_i<rule>_m<bmass>_err_<tag>.{RDS,csv}
## (ispline, itrap, isimpson, iavg) for tag = -e, and the average also for -e plus int, by default to
## analyse/integral_SCI next to --folder (analyse/contlimit_SCI).
## The meson masses M_I, M_F (omega_max) are the continuum masses of contlim_masses.R with the same --contlim and --fse,
##   <massfolder>[/Lstar]/masses_contlim_c<contlim>_err_<masserror>.csv (masserror: stat_cont, or stat_FV_cont with FV).

if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-m", "--mode"), type = "character", default = "DG",
                help = "mode: DG, DM, DM2 [default %default]"),
    make_option(c("-k", "--kernel"), type = "character", default = "aic",
                help = "result of the sigma -> 0 limit: sigmoid, erf, comb, aic [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "folder with the output of contlim_modular_SCI.R [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "folder where plots and tables are stored; -1 uses integral_SCI next to --folder (<base>/analyse/integral_SCI) [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-e", "--error"), type = "character", default = "stat",
                help = "error tag of the input: stat followed by any of HLT, FV, sig, cont [default %default]"),
    make_option(c("-a", "--massfolder"), type = "character", default = "-1",
                help = "output folder of contlim_masses.R (<base>/analyse/masses); the subfolder Lstar is added with --fse [default %default]"),
    make_option(c("--masserror"), type = "character", default = "-1",
                help = "error tag of the meson masses; -1: stat_cont, or stat_FV_cont if --error contains FV [default %default]"),
    make_option(c("-c", "--contlim"), type = "character", default = "aic4",
                help = "continuum limit to use: aic4 (AIC, 4 spacings), aic3 (AIC, 3 spacings), lin3 (linear, 3 coarsest spacings) [default %default]"),
    make_option(c("--fse"), action = "store_true", default = FALSE,
                help = "use the B result at L* (cB211.07.Lstar, finitevolume_modular.R) instead of B64; inputs and outputs of this chain are then in the subfolder Lstar [default %default]")

  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}


errstring <- opt$error
check_errtag(errstring, c("stat", "HLT", "FV", "sig", "cont"))
## an error tag with FV (finite-volume error) is only valid together with --fse
check_error_fse(opt$error, opt$fse)
ms <- mode_settings(opt$mode)
modefolder <- ms$modefolder
zmax <- ms$zmax
stopifnot(opt$kernel %in% SIGMAMETHODS)
choices <- c(paste0("s", opt$kernel), contlim_token(opt$contlim))

if(opt$folder == "-1") stop("please set --folder")
if(opt$plotfolder=="-1") opt$plotfolder <- sibling_folder(opt$folder, "integral", "SCI")

## with --fse the input results are read from and all results written to the subfolder Lstar
opt$folder <- fse_folder(opt$folder, opt$fse)
opt$plotfolder <- fse_folder(opt$plotfolder, opt$fse)
dir.create(opt$plotfolder, showWarnings=FALSE, recursive=TRUE)

## read in output of contlim_modular_SCI.R
inname <- function(ext) result_name(opt$folder, opt$mode, "SCI", "contlim", choices, opt$bmass, errstring, ext)
res <- read_result(inname("csv"))
boot <- read_result(inname("RDS"))
boot <- sapply(boot, getElement, name="boot")
nboot <- nrow(boot)

## meson masses from contlim_masses.R: continuum limit of the same choice (--contlim) and B spacing (--fse) as this
## chain, error tag stat_cont, or stat_FV_cont if --error contains FV (--masserror overrides it)
if(opt$massfolder == "-1") stop("please set --massfolder, the output folder of contlim_masses.R (e.g. <base>/analyse/masses)")
masstag <- if(opt$masserror == "-1") mass_errtag(opt$error) else opt$masserror
check_errtag(masstag, c("stat", "FV", "cont"))
check_error_fse(masstag, opt$fse)
massfile <- mass_contlim_name(fse_folder(opt$massfolder, opt$fse), contlim_token(opt$contlim), masstag, "csv")
masses <- read_mass_result(massfile, opt$bmass)
message(sprintf("meson masses from %s: M_I = %.5f GeV, M_F = %.5f GeV", massfile, masses[["M_I"]], masses[["M_F"]]))
resint <- data.frame(iz=c(), int=c(), dint=c(), dsys=c(), pull=c(), type=c())
bsint <- array(NA, dim=c(5, zmax+2, nboot))

# Name of an output file of this script: <mode>_SCI_integral_s<kernel>_c<contlim>[_<itoken>]_m<bmass>_err_<tag>.<ext>.
outname <- function(itoken, tag, ext) result_name(opt$plotfolder, opt$mode, "SCI", "integral", c(choices, itoken), opt$bmass, tag, ext)

pdf(outname(NULL, errstring, "pdf"), title="")

grid <- omega2_grid(masses[["M_F"]], masses[["M_I"]])
xval <- grid$xval
upperbound <- grid$upperbound

thetas <- THETAS
for(iz in 0:zmax) {
  ## set boundaries, integral points

  ## one value per momentum, in the order of THETAS (as xval and the bootstrap samples)
  yval <- c(0, sapply(thetas, function(th) pick_one(res, res$iz==iz & res$theta==th, "rho")))

  bsamples <- array(NA, dim=c(nboot, 11))
  bsamples[, 1] <- 0
  bsamples[, 2:11] <- boot[, paste0("iz", iz, "theta", thetas)]
  ## take out negative values
  # bsamples <- (bsamples + abs(bsamples))/2
  check_boot_mean(yval[-1], bsamples[, -1], sprintf("spectrum Z %d, mass %d", iz, opt$bmass))
  intres <- integrate_spectrum(xval, yval, bsamples, upperbound, ylab=modefolder,
                               main=paste("spline interpolation mass", opt$bmass, "Z", iz))
  resint <- rbind(resint, data.frame(iz=iz, intres$rows))
  bsint[1:4, iz+1, ] <- intres$boots
  bsint[5, iz+1, ] <- intres$boots[4, ] + sysnoise(nboot, intres$dsys, c(opt$mode, "SCI", opt$kernel, paste0("m", opt$bmass), paste0("iz", iz)))
}

## sum of all Z-components

## set boundaries, integral points

## sum over all Z per momentum, in the order of THETAS
yval <- c(0, sapply(thetas, function(th) sum(sapply(0:zmax, function(iz) pick_one(res, res$iz==iz & res$theta==th, "rho")))))
bsamples <- array(0, dim=c(nboot, 11))
bsamples[, 1] <- 0
for(iz in 0:zmax){
  bsamples[, 2:11] <- bsamples[, 2:11] + boot[, paste0("iz", iz, "theta", thetas)]
}
## take out negative values
# bsamples <- (bsamples + abs(bsamples))/2
check_boot_mean(yval[-1], bsamples[, -1], sprintf("spectrum Z %d, mass %d", zmax+1, opt$bmass))
intres <- integrate_spectrum(xval, yval, bsamples, upperbound, ylab=modefolder,
                             main=paste("spline interpolation mass", opt$bmass, "Z", zmax+1))
resint <- rbind(resint, data.frame(iz=zmax+1, intres$rows))
bsint[1:4, zmax+2, ] <- intres$boots
bsint[5, zmax+2, ] <- intres$boots[4, ] + sysnoise(nboot, intres$dsys, c(opt$mode, "SCI", opt$kernel, paste0("m", opt$bmass), paste0("iz", zmax+1)))
## summary page: pull factors of the integration systematic (average rows only; the single rules have pull 0),
## as the P_FSE page of finitevolume_modular.R
pullrows <- resint[resint$type == "average", ]
plot_pull_summary(pullrows$pull, pullrows$iz, pullrows$type,
                  main=sprintf("%s SCI integral %s m%d %s: pull between integration rules", opt$mode, paste(choices, collapse=" "), opt$bmass, errstring))
dev.off()

## save results: one file per rule (ispline, itrap, isimpson, iavg) under the input tag, the average also with int
save_integrals(bsint, resint, outname, errstring)
