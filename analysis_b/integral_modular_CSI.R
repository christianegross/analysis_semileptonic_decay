## common helper functions (analysis_helpers.R, in the same folder as this script); sourced first,
## because it loads hadron from HADRON_LIB before any other package can load another hadron version
scriptfile <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE))
source(file.path(if(length(scriptfile) == 1L) dirname(normalizePath(scriptfile)) else ".", "analysis_helpers.R"))

library("christianesfunctions")
library("optparse")
library("splines")


if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-m", "--mode"), type = "character", default = "DG",
                help = "mode: DG, DM, DM2 [default %default]"),
    make_option(c("-k", "--kernel"), type = "character", default = "aic",
                help = "kernel [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "folder with results [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "folder where plots and tables are stored [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-e", "--error"), type = "character", default = "stat",
                help = "errors included in data, append _ext if the sigma limit used external weights [default %default]"),
    make_option(c("-a", "--massfolder"), type = "character", default = "-1",
                help = "location where data for mass is stored [default %default]"),
    make_option(c("-w", "--weightlist"), type = "character", default = "-1",
                help = "weights to use for AIC average [default %default]"),
    make_option(c("-c", "--contlim"), type = "character", default = "lin3",
                help = "continuum limit used upstream: aic4 (AIC, 4 spacings), aic3 (AIC, 3 spacings), lin3 (linear, 3 coarsest spacings) [default %default]"),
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

if(opt$plotfolder=="-1") opt$plotfolder <- opt$folder
if(opt$massfolder=="-1") opt$massfolder <- opt$folder
## with --fse the input results are read from and all results written to the subfolder Lstar
opt$folder <- fse_folder(opt$folder, opt$fse)
opt$plotfolder <- fse_folder(opt$plotfolder, opt$fse)
dir.create(opt$plotfolder, showWarnings=FALSE, recursive=TRUE)

stopifnot(opt$contlim %in% c("aic4", "aic3", "lin3"))
## the chosen continuum limit is part of the file names written by sigma_modular_CSI.R (before a possible _ext)
if(grepl("_ext$", opt$error)) {
  errstring <- sub("_ext$", paste0("_", opt$contlim, "_ext"), opt$error)
} else {
  errstring <- paste0(opt$error, "_", opt$contlim)
}

## read in data
if(file.exists(sprintf("%s/%s_CSI_sigma_m%d_%s.csv", opt$folder, opt$mode, opt$bmass, errstring))) {
  res <- read.table(sprintf("%s/%s_CSI_sigma_m%d_%s.csv", opt$folder, opt$mode, opt$bmass, errstring), header=T)
} else if (file.exists(sprintf("%s/%s_CSI_sigma_m%d_%s_smear.csv", opt$folder, opt$mode, opt$bmass, errstring))) {
  res <- read.table(sprintf("%s/%s_CSI_sigma_m%d_%s_smear.csv", opt$folder, opt$mode, opt$bmass, errstring), header=T)
} else stop("results table cannot be read")
res <- res[res$kernel==opt$kernel, ]


externalweights <- opt$weightlist!="-1"
if(!externalweights) weightlist <- list()
if(externalweights) weightlist <- readRDS(opt$weightlist)

masses <- read.table(sprintf("%s/masseslimit.csv", opt$massfolder), header=T)

resint <- data.frame(iz=c(), int=c(), dint=c(), dsys=c(), pull=c(), type=c())
boot <- readRDS(sprintf("%s/%s_CSI_sigma_%s_m%d_%s.RDS", opt$folder, opt$mode, opt$kernel, opt$bmass, errstring))
stopifnot(dim(boot)[1] == zmax+1)
nboot <- dim(boot)[3]
bsint <- array(NA, dim=c(5, zmax+2, nboot))

pdf(sprintf("%s/%s_CSI_integral_%s_m%d_%s.pdf", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, errstring), title="")

grid <- omega2_grid(masses$M_F[opt$bmass], masses$M_I[opt$bmass])
xval <- grid$xval
thetas <- THETAS
upperbound <- grid$upperbound
for(iz in 0:zmax) {
  ## set boundaries, integral points

  ## one value per momentum, in the order of THETAS (as xval and the bootstrap samples)
  yval <- c(0, sapply(thetas, function(th) pick_one(res, res$mass==opt$bmass & res$iz==iz & res$theta==th & res$kernel==opt$kernel, "rho")))

  bsamples <- array(NA, dim=c(nboot, 11))
  bsamples[, 1] <- 0
  bsamples[, 2:11] <- t(boot[iz+1, ,])
  ## take out negative values
  # bsamples <- (bsamples + abs(bsamples))/2
  check_boot_mean(yval[-1], bsamples[, -1], sprintf("spectrum Z %d, mass %d", iz, opt$bmass))
  intres <- integrate_spectrum(xval, yval, bsamples, upperbound, ylab=modefolder,
                               main=paste("spline interpolation mass", opt$bmass, "Z", iz),
                               sysindex=if(externalweights) weightlist[[iz+1]] else NULL)
  if(!externalweights) weightlist[[iz+1]] <- intres$sysindex
  resint <- rbind(resint, data.frame(iz=iz, intres$rows))
  bsint[1:4, iz+1, ] <- intres$boots
  bsint[5, iz+1, ] <- intres$boots[4, ] + sysnoise(nboot, intres$dsys, c(opt$mode, "CSI", opt$kernel, paste0("m", opt$bmass), paste0("iz", iz)))
}

## sum of all Z-components
## set boundaries, integral points

## sum over all Z per momentum, in the order of THETAS
yval <- c(0, sapply(thetas, function(th) sum(sapply(0:zmax, function(iz) pick_one(res, res$mass==opt$bmass & res$iz==iz & res$theta==th & res$kernel==opt$kernel, "rho")))))
bsamples <- array(NA, dim=c(nboot, 11))
bsamples[, 1] <- 0
bsamples[, 2:11] <- t(apply(boot, c(2, 3), sum))
## take out negative values
# bsamples <- (bsamples + abs(bsamples))/2
check_boot_mean(yval[-1], bsamples[, -1], sprintf("spectrum Z %d, mass %d", zmax+1, opt$bmass))
intres <- integrate_spectrum(xval, yval, bsamples, upperbound, ylab=modefolder,
                             main=paste("spline interpolation mass", opt$bmass, "Z", zmax+1),
                             sysindex=if(externalweights) weightlist[[zmax+2]] else NULL)
if(!externalweights) weightlist[[zmax+2]] <- intres$sysindex
resint <- rbind(resint, data.frame(iz=zmax+1, intres$rows))
bsint[1:4, zmax+2, ] <- intres$boots
bsint[5, zmax+2, ] <- intres$boots[4, ] + sysnoise(nboot, intres$dsys, c(opt$mode, "CSI", opt$kernel, paste0("m", opt$bmass), paste0("iz", zmax+1)))
## summary page: pull factors of the integration systematic (average rows only; the single rules have pull 0),
## as the P_FSE page of finitevolume_modular.R
pullrows <- resint[resint$type == "average", ]
plot_pull_summary(pullrows$pull, pullrows$iz, pullrows$type,
                  main=sprintf("%s CSI integral %s m%d %s: pull between integration rules", opt$mode, opt$kernel, opt$bmass, errstring))
dev.off()

## save results
write.table(resint, sprintf("%s/%s_CSI_integral_%s_m%d_%s_int.csv", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, errstring), row.names=F)
saveRDS(bsint[1:3,,], sprintf("%s/%s_CSI_integral_%s_m%d_%s_all.RDS", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, errstring))
saveRDS(bsint[5,,], sprintf("%s/%s_CSI_integral_%s_m%d_%s_int.RDS", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, errstring))
saveRDS(bsint[4,,], sprintf("%s/%s_CSI_integral_%s_m%d_%s.RDS", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, errstring))
if(!externalweights) saveRDS(weightlist, sprintf("%s/%s_CSI_integral_%s_m%d_%s_weightlist.RDS", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, errstring))
