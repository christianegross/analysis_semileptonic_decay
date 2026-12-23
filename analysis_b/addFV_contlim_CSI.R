## common helper functions (analysis_helpers.R, in the same folder as this script); sourced first,
## because it loads hadron from HADRON_LIB before any other package can load another hadron version
scriptfile <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE))
source(file.path(if(length(scriptfile) == 1L) dirname(normalizePath(scriptfile)) else ".", "analysis_helpers.R"))

library("optparse")

## Adds the finite-volume systematic Delta_L to the continuum limit of the CSI chain instead of to the single ensembles.
## Input: the continuum results of contlim_modular_CSI.R --fse -e <error> (B at L*, C80, D96, E112, all WITHOUT Delta_L:
## the B result at L* under <error> holds only the linear interpolation in L and its interpolation systematic), i.e.
##   <contfolder>/Lstar/<mode>_CSI_contlim_k<kernel>_c<..>_m<bmass>_<momentum>_err_<error>[_cont].{RDS,csv}
## for c<..> = caic<n> and clin3, and Delta_L(iz, sigma) of finitevolume_modular.R -e <error>,
##   <fvfolder>/<mode>_FV_deltaL_k<kernel>_m<bmass>_<momentum>_err_<error>.RDS.
## Delta_L is added as Gaussian noise with the seed labels of finitevolume_modular.R and addFV_modular.R, so the samples
## get the same noise draws as in the chain with Delta_L added before the continuum limit (-e <error>_FV); with the
## default full correlation that noise is the same on all spacings and passes unchanged through every continuum fit,
## so both orderings differ only through the fits (weights, chi^2, pulls), see compare_FV_contlim_CSI.R.
## Output, next to the input: token c<..>-fvpost (FVPOST) and tag <error> plus FV, e.g.
##   <mode>_CSI_contlim_k<kernel>_caic4-fvpost_m<bmass>_<momentum>_err_stat_HLT_FV[_cont].{RDS,csv},
## read downstream with sigma_modular_CSI.R / integral_modular_CSI.R -c aic4-fvpost --fse -e stat_HLT_FV_cont ...
## Changed per result: samples + Delta_L noise; drho = bootstrap error with Delta_L, dtot = sqrt(dtot^2 + Delta_L^2);
## new: drho_noFV, deltaL. Unchanged: central value, continuum systematic dsys, pull, cutoff, AIC weights, chi^2.

if (TRUE) {
  option_list <- list(
    make_option(c("-t", "--momentum"), type = "character", default = "th2",
                help = "momentum [default %default]"),
    make_option(c("-m", "--mode"), type = "character", default = "DG",
                help = "mode: DG, DM, DM2 [default %default]"),
    make_option(c("-k", "--kernel"), type = "character", default = "sigmoid",
                help = "HLT kernel: sigmoid or erf [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "base folder of the analysis (with the ensemble folders) [default %default]"),
    make_option(c("-c", "--contfolder"), type = "character", default = "-1",
                help = "output folder of contlim_modular_CSI.R (the subfolder Lstar is added); -1 uses <folder>/analyse/contlimit_CSI [default %default]"),
    make_option(c("--fvfolder"), type = "character", default = "-1",
                help = "--plotfolder of finitevolume_modular.R with the Delta_L files; -1 uses <folder>/analyse/finitevolume [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-e", "--error"), type = "character", default = "stat_HLT",
                help = "error tag of the continuum input without FV and cont: stat or stat_HLT [default %default]"),
    make_option(c("-n", "--nspacings"), type = "integer", default = 4,
                help = "number of spacings of the AIC average (token caic<n>); clin3 is always processed [default %default]")
  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}

## the input must not contain FV (Delta_L would be counted twice) nor cont (both versions are read below)
check_errtag(opt$error, c("stat", "HLT"))
stopifnot(opt$kernel %in% c("sigmoid", "erf"), opt$nspacings %in% c(3, 4))
if(opt$folder == "-1") stop("please set --folder")
if(opt$bmass < 0) stop("please set --bmass")
ms <- mode_settings(opt$mode)
zmax <- ms$zmax
if(opt$contfolder == "-1") opt$contfolder <- analyse_folder(opt$folder, "contlimit", "CSI")
if(opt$fvfolder == "-1") opt$fvfolder <- file.path(opt$folder, "analyse", "finitevolume")
## the continuum results with B at L* (contlim_modular_CSI.R --fse) are always in the subfolder Lstar
contfolder <- fse_folder(opt$contfolder, TRUE)
ktoken <- paste0("k", opt$kernel)
ctokens <- c(paste0("caic", opt$nspacings), "clin3")
## sigma tolerance as in addFV_modular.R and contlim_modular_CSI.R (sigma in GeV agrees only approximately between spacings)
SIGMATOL <- 0.01

# Name of a continuum-limit file of this kernel, mass and momentum in the Lstar folder.
contname <- function(ctoken, tag, ext) {
  result_name(contfolder, opt$mode, "CSI", "contlim", c(ktoken, ctoken), opt$bmass, tag, ext, extra=opt$momentum)
}

## Delta_L(iz, isigma) and the sigma grid of the B ensembles (finitevolume_modular.R with the same error tag)
deltaLfile <- result_name(opt$fvfolder, opt$mode, "FV", "deltaL", ktoken, opt$bmass, opt$error, "RDS", extra=opt$momentum)
fv <- read_result(deltaLfile)
if(nrow(fv$deltaL) != zmax + 1) stop(sprintf("Delta_L has %d iz entries, mode %s needs %d", nrow(fv$deltaL), opt$mode, zmax + 1))
message(sprintf("Delta_L from %s (L* = %s fm)", deltaLfile, fv$Lstar))

summary <- NULL
for(ctoken in ctokens) {
  for(intag in c(opt$error, add_errcomp(opt$error, "cont"))) {
    tab <- read_result(contname(ctoken, intag, "csv"))
    res <- read_result(contname(ctoken, intag, "RDS"))
    if(!all(c("iz", "isigma", "sigma", "rho", "dtot") %in% names(tab))) stop(contname(ctoken, intag, "csv"), ": columns iz, isigma, sigma, rho, dtot missing")
    tab$drho_noFV <- tab$drho
    tab$deltaL <- NA_real_
    for(i in seq_len(nrow(tab))) {
      iz <- tab$iz[i]; isigma <- tab$isigma[i]
      key <- paste0("iz", iz, "sigma", isigma)
      label <- sprintf("%s %s %s %s m%d %s iz %d isigma %d", ctoken, intag, opt$kernel, opt$momentum, opt$bmass, opt$mode, iz, isigma)
      r <- res[[key]]
      if(is.null(r)) stop(label, ": no entry ", key, " in the result list")
      ## Delta_L belongs to the same sigma as the continuum result
      if(iz + 1 > nrow(fv$deltaL) || isigma + 1 > ncol(fv$deltaL)) stop(label, ": no Delta_L for this (iz, isigma)")
      sigfv <- fv$sigma[iz+1, isigma+1]
      if(!is.finite(sigfv) || abs(tab$sigma[i] - sigfv) > SIGMATOL*abs(sigfv)) {
        stop(sprintf("%s: sigma = %.5f GeV in the continuum table, but Delta_L was determined at %.5f GeV", label, tab$sigma[i], sigfv))
      }
      dL <- fv$deltaL[iz+1, isigma+1]
      if(!is.finite(dL)) {
        warning(label, ": no Delta_L available, result set to NA", call.=FALSE)
        r$boot[] <- NA
        tab$rho[i] <- NA
      } else {
        if(is.finite(tab$rho[i])) check_boot_mean(tab$rho[i], r$boot, label)
        ## same seed labels as finitevolume_modular.R and addFV_modular.R (full correlation): identical noise draws
        r$boot <- r$boot + sysnoise(length(r$boot), dL, c(opt$mode, "FV", opt$kernel, paste0("m", opt$bmass), opt$momentum,
                                                          paste0("iz", iz), paste0("isigma", isigma)))
      }
      r$sd_noFV <- r$sd
      r$sd <- sd(r$boot, na.rm=TRUE)
      r$deltaL <- dL
      r$dtot <- sqrt(r$dtot^2 + dL^2)
      res[[key]] <- r
      tab$drho[i] <- r$sd
      tab$deltaL[i] <- dL
      tab$dtot[i] <- sqrt(tab$dtot[i]^2 + dL^2)
    }
    outtag <- add_errcomp(intag, "FV")
    outtoken <- paste0(ctoken, FVPOST)
    saveRDS(res, contname(outtoken, outtag, "RDS"))
    write.table(tab, contname(outtoken, outtag, "csv"), row.names=FALSE)
    message("wrote ", contname(outtoken, outtag, "csv"))
    summary <- rbind(summary, data.frame(ctoken=ctoken, tag=outtag, median_deltaL_over_drho=median(tab$deltaL/tab$drho_noFV, na.rm=TRUE),
                                         max_deltaL_over_drho=max(tab$deltaL/tab$drho_noFV, na.rm=TRUE)))
  }
}
print(summary, row.names=FALSE)
