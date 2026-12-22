## common helper functions (analysis_helpers.R, in the same folder as this script); sourced first,
## because it loads hadron from HADRON_LIB before any other package can load another hadron version
scriptfile <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE))
source(file.path(if(length(scriptfile) == 1L) dirname(normalizePath(scriptfile)) else ".", "analysis_helpers.R"))

library("christianesfunctions")
library("optparse")
library("splines")

## integral over omega^2 of the sigma -> 0 results (last step of the CSI chain). Reads
##   <folder>/<mode>_CSI_sigma_c<contlim>_s<kernel>_m<bmass>_err_<error>.{RDS,csv}
## and writes per integration rule <mode>_CSI_integral_c<contlim>_s<kernel>_i<rule>_m<bmass>_err_<tag>.{RDS,csv}
## (ispline, itrap, isimpson, iavg; iavg-ext with -x) for tag = -e, and the average also for -e plus int, by default to
## analyse/integral_CSI next to --folder (analyse/sigma_CSI).
## The meson masses M_I, M_F (omega_max) are the continuum masses of contlim_masses.R with the same --contlim and --fse,
##   <massfolder>[/Lstar]/masses_contlim_c<contlim>_err_<masserror>.csv (masserror: stat_cont, or stat_FV_cont with FV).

if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-m", "--mode"), type = "character", default = "DG",
                help = "mode: DG, DM, DM2 [default %default]"),
    make_option(c("-k", "--kernel"), type = "character", default = "aic",
                help = "result of the sigma -> 0 limit: sigmoid, erf, comb, aic, or one of them with -ext for the run with external AIC weights (e.g. aic-ext) [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "folder with the output of sigma_modular_CSI.R [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "folder where plots and tables are stored; -1 uses integral_CSI next to --folder (<base>/analyse/integral_CSI) [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-e", "--error"), type = "character", default = "stat",
                help = "error tag of the input: stat followed by any of HLT, FV, sig, cont [default %default]"),
    make_option(c("-a", "--massfolder"), type = "character", default = "-1",
                help = "output folder of contlim_masses.R (<base>/analyse/masses); the subfolder Lstar is added with --fse [default %default]"),
    make_option(c("--masserror"), type = "character", default = "-1",
                help = "error tag of the meson masses; -1: stat_cont, or stat_FV_cont if --error contains FV [default %default]"),
    make_option(c("-x", "--sysindexlist"), type = "character", default = "-1",
                help = "integralsysindex RDS of a previous run without -x (pair of integration rules that sets the integration systematic, per Z, with the settings of that run); mode, mass, --contlim and --fse must agree; the average is then stored as iavg-ext [default %default]"),
    make_option(c("-c", "--contlim"), type = "character", default = "aic4",
                help = "continuum limit used upstream: aic4 (AIC, 4 spacings), aic3 (AIC, 3 spacings), lin3 (linear, 3 coarsest spacings) [default %default]"),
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
if(!(opt$kernel %in% c(SIGMAMETHODS, paste0(SIGMAMETHODS, "-ext")))) stop("--kernel must be one of ", paste(SIGMAMETHODS, collapse=", "), ", optionally with -ext")
choices <- c(contlim_token(opt$contlim), paste0("s", opt$kernel))

if(opt$folder == "-1") stop("please set --folder")
if(opt$plotfolder=="-1") opt$plotfolder <- sibling_folder(opt$folder, "integral", "CSI")

## with --fse the input results are read from and all results written to the subfolder Lstar
opt$folder <- fse_folder(opt$folder, opt$fse)
opt$plotfolder <- fse_folder(opt$plotfolder, opt$fse)
dir.create(opt$plotfolder, showWarnings=FALSE, recursive=TRUE)

## read in the output of sigma_modular_CSI.R
inname <- function(ext) result_name(opt$folder, opt$mode, "CSI", "sigma", choices, opt$bmass, errstring, ext)
res <- read_result(inname("csv"))
## the table of the chosen method must contain only rows of that method (the kernel column has no -ext)
if(!all(res$kernel == sub("-ext$", "", opt$kernel))) stop("table ", inname("csv"), " contains rows of another sigma method")
boot <- read_result(inname("RDS"))
stopifnot(dim(boot)[1] == zmax+1)
nboot <- dim(boot)[3]

## externally fixed choice of the rule pair for the integration systematic (one entry per Z and for the sum)
externalsysindex <- opt$sysindexlist!="-1"
sysindexlist <- list()
avgtoken <- if(externalsysindex) "iavg-ext" else "iavg"
## the file holds the choice and the settings of the run that wrote it: mode, mass, continuum choice and --fse must agree
## with this run and there must be one entry per Z and for the sum; another error tag or sigma method only gives a warning
if(externalsysindex) {
  ext <- readRDS(opt$sysindexlist)
  if(!is.list(ext) || is.null(ext$sysindex)) {
    stop("--sysindexlist ", opt$sysindexlist, " holds no settings (written before 21 Dec 2026?); rerun without -x to write a new one", call.=FALSE)
  }
  same <- c(mode=identical(ext$mode, opt$mode), mass=identical(as.integer(ext$bmass), as.integer(opt$bmass)),
            contlim=identical(ext$contlim, opt$contlim), fse=identical(ext$fse, opt$fse))
  if(!all(same)) {
    stop(sprintf("--sysindexlist %s was written for mode %s, mass %s, contlim %s, fse %s; this run: mode %s, mass %d, contlim %s, fse %s (differs in: %s)",
                 opt$sysindexlist, ext$mode, ext$bmass, ext$contlim, ext$fse, opt$mode, opt$bmass, opt$contlim, opt$fse,
                 paste(names(same)[!same], collapse=", ")), call.=FALSE)
  }
  if(length(ext$sysindex) != zmax + 2) stop(sprintf("--sysindexlist has %d entries, mode %s needs %d (Z 0..%d and the sum)", length(ext$sysindex), opt$mode, zmax + 2, zmax), call.=FALSE)
  if(!identical(ext$error, errstring)) warning(sprintf("--sysindexlist was written with error tag %s, this run uses %s", ext$error, errstring), call.=FALSE)
  if(!identical(ext$kernel, sub("-ext$", "", opt$kernel))) warning(sprintf("--sysindexlist was written for sigma method %s, this run uses %s", ext$kernel, opt$kernel), call.=FALSE)
  sysindexlist <- ext$sysindex
}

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

# Name of an output file of this script: <mode>_CSI_<step>_c<contlim>_s<kernel>[_<itoken>]_m<bmass>_err_<tag>.<ext>.
outname <- function(itoken, tag, ext, step="integral") result_name(opt$plotfolder, opt$mode, "CSI", step, c(choices, itoken), opt$bmass, tag, ext)

## the plots cover all rules: token i-ext with an external choice of the systematic, none otherwise
pdf(outname(if(externalsysindex) "i-ext" else NULL, errstring, "pdf"), title="")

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
                               main=paste("spline interpolation mass", opt$bmass, "Z", iz),
                               sysindex=if(externalsysindex) sysindexlist[[iz+1]] else NULL)
  if(!externalsysindex) sysindexlist[[iz+1]] <- intres$sysindex
  resint <- rbind(resint, data.frame(iz=iz, intres$rows))
  bsint[1:4, iz+1, ] <- intres$boots
  bsint[5, iz+1, ] <- intres$boots[4, ] + sysnoise(nboot, intres$dsys, c(opt$mode, "CSI", opt$kernel, paste0("m", opt$bmass), paste0("iz", iz)))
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
                             main=paste("spline interpolation mass", opt$bmass, "Z", zmax+1),
                             sysindex=if(externalsysindex) sysindexlist[[zmax+2]] else NULL)
if(!externalsysindex) sysindexlist[[zmax+2]] <- intres$sysindex
resint <- rbind(resint, data.frame(iz=zmax+1, intres$rows))
bsint[1:4, zmax+2, ] <- intres$boots
bsint[5, zmax+2, ] <- intres$boots[4, ] + sysnoise(nboot, intres$dsys, c(opt$mode, "CSI", opt$kernel, paste0("m", opt$bmass), paste0("iz", zmax+1)))
## summary page: pull factors of the integration systematic (average rows only; the single rules have pull 0),
## as the P_FSE page of finitevolume_modular.R
pullrows <- resint[resint$type == "average", ]
plot_pull_summary(pullrows$pull, pullrows$iz, pullrows$type,
                  main=sprintf("%s CSI integral %s m%d %s: pull between integration rules", opt$mode, paste(choices, collapse=" "), opt$bmass, errstring))
dev.off()

## save results: one file per rule (ispline, itrap, isimpson, iavg[-ext]) under the input tag, the average also with int
save_integrals(bsint, resint, outname, errstring, avgtoken=avgtoken)
## the choice of rule pairs with the settings of this run, checked when the file is given with -x
if(!externalsysindex) saveRDS(list(sysindex=sysindexlist, mode=opt$mode, bmass=opt$bmass, contlim=opt$contlim, fse=opt$fse,
                                   kernel=opt$kernel, error=errstring),
                              outname(NULL, errstring, "RDS", step="integralsysindex"))
