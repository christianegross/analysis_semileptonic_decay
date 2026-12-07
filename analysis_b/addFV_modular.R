## common helper functions (analysis_helpers.R, in the same folder as this script); sourced first,
## because it loads hadron from HADRON_LIB before any other package can load another hadron version
scriptfile <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE))
source(file.path(if(length(scriptfile) == 1L) dirname(normalizePath(scriptfile)) else ".", "analysis_helpers.R"))

library("optparse")

## Adds the finite-volume systematic Delta_L(iz, sigma), determined on B48/B64/B96 by
## finitevolume_modular.R, to the HLT results of the C, D and E ensembles, which are all at the
## reference volume L* ~ 5.5 fm. As in arXiv:2504.06063, Sec. VIII.A, Delta_L is computed once and
## reused at all lattice spacings. Input:  ..._boots_err_<error>.RDS and ..._<error>.csv of each ensemble,
## output: ..._boots_err_<error>_FV.RDS and ..._<error>_FV.csv next to them. Run after finitevolume_modular.R
## and before the continuum limit, sigma limit and integral.

if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-t", "--momentum"), type = "character", default = "th2",
                help = "momentum [default %default]"),
    make_option(c("-m", "--mode"), type = "character", default = "DG",
                help = "mode: DG, DM, DM2 [default %default]"),
    make_option(c("-k", "--kernel"), type = "character", default = "sigmoid",
                help = "kernel: sigmoid or erf [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "folder with results, containing <ensemble>/<momentum>/<subfolder> [default %default]"),
    make_option(c("-s", "--subfolder"), type = "character", default = "-1",
                help = "subfolder after ensemble/momentum with the chosen HLT results [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "--plotfolder of finitevolume_modular.R: Delta_L is read from and the summary table written to it; -1 uses <folder>/analyse/finitevolume [default %default]"),
    make_option(c("-d", "--deltalfile"), type = "character", default = "-1",
                help = "deltaL RDS written by finitevolume_modular.R; -1 uses its default location in --plotfolder [default %default]"),
    make_option(c("-l", "--ensembles"), type = "character", default = "cC211.06.80,cD211.054.96,cE211.044.112",
                help = "comma-separated ensembles to which Delta_L is added [default %default]"),
    make_option(c("-c", "--correlation"), type = "character", default = "full",
                help = "full: the same Delta_L noise sample on every ensemble (and on the B result at L*); none: independent noise per ensemble [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-e", "--error"), type = "character", default = "stat",
                help = "error tag of the HLT input: stat or stat_HLT; the output gets the tag plus FV [default %default]")
  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}

check_errtag(opt$error, c("stat", "HLT"))
fvtag <- add_errcomp(opt$error, "FV")
stopifnot(opt$kernel %in% c("sigmoid", "erf"))
stopifnot(opt$correlation %in% c("full", "none"))
if(opt$folder == "-1") stop("please set --folder")
if(opt$subfolder == "-1") stop("please set --subfolder")
if(opt$bmass < 0) stop("please set --bmass")

ms <- mode_settings(opt$mode)
modefolder <- ms$modefolder
zmax <- ms$zmax
chosenstem <- chosen_stem(opt$mode, opt$kernel)  ## chosen_<kernel>_BJnu

## lattice spacings per ensemble: afmtable in analysis_helpers.R (from 2411.08852)
ensembles <- strsplit(opt$ensembles, ",")[[1]]
if(!all(ensembles %in% names(afmtable))) stop("unknown ensemble(s): ", paste(setdiff(ensembles, names(afmtable)), collapse=", "))

## ---------------------------------------------------------------------------
## helpers
## ---------------------------------------------------------------------------

# Builds the path of an HLT result file (chosen table or bootstrap samples) of one ensemble,
# in the same layout as read by contlim_modular_CSI.R and finitevolume_modular.R.
infile <- function(ens, suffix) {
  sprintf("%s/%s/%s/%s/%s_m%d_%s_ik0%s", opt$folder, ens, opt$momentum, opt$subfolder,
          chosenstem, opt$bmass, opt$momentum, suffix)
}

# Seed labels of the Delta_L noise. With full correlation they are exactly those of
# finitevolume_modular.R, so every ensemble gets the same sample as the B result at L*.
noiselabels <- function(ens, iz, ieps) {
  labels <- c(opt$mode, "FV", opt$kernel, paste0("m", opt$bmass), opt$momentum, paste0("iz", iz), paste0("isigma", ieps))
  if(opt$correlation == "none") labels <- c(labels, ens)
  labels
}

## folder of the plots, tables and Delta_L of finitevolume_modular.R (same default as its --plotfolder)
if(opt$plotfolder == "-1") opt$plotfolder <- file.path(opt$folder, "analyse", "finitevolume")
fvfolder <- opt$plotfolder
# Name of a file of the finite-volume study, <mode>_FV_<step>_k<kernel>_m<bmass>_<momentum>_err_<error>.<ext>,
# as written by finitevolume_modular.R.
fvname <- function(step, ext) {
  result_name(fvfolder, opt$mode, "FV", step, paste0("k", opt$kernel), opt$bmass, opt$error, ext, extra=opt$momentum)
}

## ---------------------------------------------------------------------------
## read Delta_L
## ---------------------------------------------------------------------------

if(opt$deltalfile == "-1") opt$deltalfile <- fvname("deltaL", "RDS")
if(!file.exists(opt$deltalfile)) stop("Delta_L file cannot be read: ", opt$deltalfile, "\n(run finitevolume_modular.R with the same options first, or set --plotfolder/--deltalfile)")
fv <- readRDS(opt$deltalfile)
deltaL <- fv$deltaL
sigmafv <- fv$sigma
if(nrow(deltaL) != zmax + 1) stop(sprintf("Delta_L has %d iz entries, mode %s needs %d", nrow(deltaL), opt$mode, zmax + 1))
nsigma <- ncol(deltaL)
message(sprintf("Delta_L from %s (L* = %s fm), correlation across ensembles: %s", opt$deltalfile, fv$Lstar, opt$correlation))

## ---------------------------------------------------------------------------
## add Delta_L to every ensemble
## ---------------------------------------------------------------------------

summary <- NULL
for(ens in ensembles) {
  bootfile <- infile(ens, sprintf("_boots_err_%s.RDS", opt$error))
  if(!file.exists(bootfile)) stop("result file cannot be read: ", bootfile)
  boots <- readRDS(bootfile)
  tab <- read.table(hlt_meantable(infile(ens, ""), opt$error), header=T)

  if(dim(boots)[1] < zmax + 1) stop(sprintf("%s: bootstrap array has %d iz entries, mode %s needs %d", ens, dim(boots)[1], opt$mode, zmax + 1))
  if(dim(boots)[2] != nsigma) stop(sprintf("%s: %d sigma values, Delta_L has %d", ens, dim(boots)[2], nsigma))
  nboot <- dim(boots)[3]

  bootsFV <- boots
  for(iz in 0:zmax) {
    for(ieps in 0:(nsigma-1)) {
      ## sigma must agree with the B grid; 1% tolerance as in the contlim scripts, since the
      ## sigma values in GeV of different lattice spacings agree only approximately
      sel <- which(tab$iz == iz & tab$ieps == ieps)
      if(length(sel) != 1L) stop(sprintf("%s: %d rows for iz %d ieps %d (expected 1)", ens, length(sel), iz, ieps))
      sigma <- tab$eps[sel] * tab$mass[sel] / afmtable[[ens]] * hbarc
      if(!is.finite(sigmafv[iz+1, ieps+1]) || abs(sigma - sigmafv[iz+1, ieps+1]) > 0.01 * abs(sigmafv[iz+1, ieps+1])) {
        stop(sprintf("%s iz %d ieps %d: sigma = %.5f GeV, but Delta_L was determined at %.5f GeV",
                     ens, iz, ieps, sigma, sigmafv[iz+1, ieps+1]))
      }

      check_boot_mean(tab$rho[sel], boots[iz+1, ieps+1, ], sprintf("%s, %s, iz %d, ieps %d", ens, opt$momentum, iz, ieps))
      dL <- deltaL[iz+1, ieps+1]
      if(!is.finite(dL)) {
        warning(sprintf("%s iz %d ieps %d: no Delta_L available, result set to NA", ens, iz, ieps), call.=FALSE)
        bootsFV[iz+1, ieps+1, ] <- NA
        next
      }
      bootsFV[iz+1, ieps+1, ] <- boots[iz+1, ieps+1, ] + sysnoise(nboot, dL, noiselabels(ens, iz, ieps))

      dbefore <- sd(boots[iz+1, ieps+1, ], na.rm=TRUE)
      summary <- rbind(summary, data.frame(ensemble=ens, iz=iz, ieps=ieps, sigma=sigma, rho=tab$rho[sel],
                                           drho=dbefore, deltaL=dL, drho_FV=sd(bootsFV[iz+1, ieps+1, ], na.rm=TRUE),
                                           ratio=dL/dbefore))
    }
  }

  ## samples with Delta_L and the mean-value table under the tag with FV (the noise has zero mean)
  outfile <- infile(ens, sprintf("_boots_err_%s.RDS", fvtag))
  saveRDS(bootsFV, outfile)
  write.table(tab, infile(ens, sprintf("_%s.csv", fvtag)), row.names=FALSE)
  message("wrote ", outfile)
}

## overview of the size of Delta_L relative to the existing error, per ensemble
summaryfile <- fvname("addFV", "csv")
if(!is.null(summary)) {
  write.table(summary, summaryfile, row.names=FALSE)
  message("wrote ", summaryfile)
  print(aggregate(ratio ~ ensemble, data=summary, FUN=function(x) c(median=median(x), max=max(x))))
}
