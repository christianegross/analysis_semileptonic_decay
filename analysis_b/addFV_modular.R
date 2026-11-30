library("hadron")

library("optparse")

## Adds the finite-volume systematic Delta_L(iz, sigma), determined on B48/B64/B96 by
## finitevolume_modular.R, to the HLT results of the C, D and E ensembles, which are all at the
## reference volume L* ~ 5.5 fm. As in arXiv:2504.06063, Sec. VIII.A, Delta_L is computed once and
## reused at all lattice spacings. Input:  ..._boots_err_<error>.RDS of each ensemble,
## output: ..._boots_err_<error>_FV.RDS next to it. Run after finitevolume_modular.R and before the
## continuum limit, sigma limit and integral.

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
    make_option(c("-d", "--deltalfile"), type = "character", default = "-1",
                help = "_deltaL.RDS written by finitevolume_modular.R; -1 uses its default location under --fvensemble [default %default]"),
    make_option(c("-v", "--fvensemble"), type = "character", default = "cB211.07.Lstar",
                help = "ensemble name used as --outensemble in finitevolume_modular.R [default %default]"),
    make_option(c("-l", "--ensembles"), type = "character", default = "cC211.06.80,cD211.054.96,cE211.044.112",
                help = "comma-separated ensembles to which Delta_L is added [default %default]"),
    make_option(c("-c", "--correlation"), type = "character", default = "full",
                help = "full: the same Delta_L noise sample on every ensemble (and on the B result at L*); none: independent noise per ensemble [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-e", "--error"), type = "character", default = "stat",
                help = "errors included in data: stat or stat_HLT [default %default]")
  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}

opt$error <- sub("^_", "", opt$error)  ## accept both "stat" and "_stat"
stopifnot(opt$error %in% c("stat", "stat_HLT"))
stopifnot(opt$kernel %in% c("sigmoid", "erf"))
stopifnot(opt$correlation %in% c("full", "none"))
if(opt$folder == "-1") stop("please set --folder")
if(opt$subfolder == "-1") stop("please set --subfolder")
if(opt$bmass < 0) stop("please set --bmass")

if(opt$mode=="DG") {
  modefolder <- "DGammaDq2"
  zmax <- 2
} else if(opt$mode=="DM") {
  modefolder <- "DMDq2"
  zmax <- 3
} else if(opt$mode=="DM2") {
  modefolder <- "DM2Dq2"
  zmax <- 4
} else {
  stop("unknown mode ", opt$mode)
}
kernelstring <- ifelse(opt$kernel=="erf", "erf_", "")
modeprefix <- ifelse(opt$mode=="DG", "", paste0("_", opt$mode))  ## same convention as sigma_modular_SCI.R

hbarc <- 0.1973269804
## lattice spacings from 2411.08852, as afmall in the contlim scripts
afmtable <- c(cB211.07.48=0.07948, cB211.07.64=0.07948, cB211.07.96=0.07948,
              cC211.06.80=0.06819, cD211.054.96=0.05685, cE211.044.112=0.04892)
ensembles <- strsplit(opt$ensembles, ",")[[1]]
if(!all(ensembles %in% names(afmtable))) stop("unknown ensemble(s): ", paste(setdiff(ensembles, names(afmtable)), collapse=", "))

## ---------------------------------------------------------------------------
## helpers
## ---------------------------------------------------------------------------

# Builds the path of an HLT result file (chosen table or bootstrap samples) of one ensemble,
# in the same layout as read by contlim_modular_CSI.R and finitevolume_modular.R.
infile <- function(ens, suffix) {
  sprintf("%s/%s/%s/%s/%schosen_%sBJnu_m%d_%s_ik0%s", opt$folder, ens, opt$momentum, opt$subfolder,
          modeprefix, kernelstring, opt$bmass, opt$momentum, suffix)
}

# Reproducible seed from a string: polynomial hash over all characters as in plot_rfacts_chosen.R,
# here modulo the Mersenne prime 2^31-1 so that different labels practically never share a seed.
string_seed <- function(s) {
  h <- 0
  for(b in as.integer(charToRaw(s))) h <- (h * 31 + b) %% 2147483647
  h
}

# Gaussian noise for the systematic error of one result, seeded by the labels that identify it,
# so the samples do not depend on loop order or on the other results of the run.
sysnoise <- function(n, sd, labels) {
  set.seed(string_seed(paste(labels, collapse="_")))
  rnorm(n, 0, sd)
}

# Seed labels of the Delta_L noise. With full correlation they are exactly those of
# finitevolume_modular.R, so every ensemble gets the same sample as the B result at L*.
noiselabels <- function(ens, iz, ieps) {
  labels <- c(opt$mode, "FV", opt$kernel, paste0("m", opt$bmass), opt$momentum, paste0("iz", iz), paste0("isigma", ieps))
  if(opt$correlation == "none") labels <- c(labels, ens)
  labels
}

## ---------------------------------------------------------------------------
## read Delta_L
## ---------------------------------------------------------------------------

if(opt$deltalfile == "-1") {
  opt$deltalfile <- sprintf("%s/%s/%s/%s/%s_FV_%s_m%d_%s_%s_deltaL.RDS", opt$folder, opt$fvensemble, opt$momentum,
                            opt$subfolder, opt$mode, opt$kernel, opt$bmass, opt$momentum, opt$error)
}
if(!file.exists(opt$deltalfile)) stop("Delta_L file cannot be read: ", opt$deltalfile, "\n(run finitevolume_modular.R with the same options first)")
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
  tabfile <- infile(ens, ".csv")
  for(f in c(bootfile, tabfile)) if(!file.exists(f)) stop("result file cannot be read: ", f)
  boots <- readRDS(bootfile)
  tab <- read.table(tabfile, header=T)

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

  outfile <- infile(ens, sprintf("_boots_err_%s_FV.RDS", opt$error))
  saveRDS(bootsFV, outfile)
  message("wrote ", outfile)
}

## overview of the size of Delta_L relative to the existing error, per ensemble
summaryfile <- sprintf("%s/%s/%s/%s/%s_addFV_%s_m%d_%s_%s.csv", opt$folder, opt$fvensemble, opt$momentum,
                       opt$subfolder, opt$mode, opt$kernel, opt$bmass, opt$momentum, opt$error)
if(!is.null(summary)) {
  write.table(summary, summaryfile, row.names=FALSE)
  message("wrote ", summaryfile)
  print(aggregate(ratio ~ ensemble, data=summary, FUN=function(x) c(median=median(x), max=max(x))))
}
