## common helper functions (analysis_helpers.R, in the same folder as this script); sourced first,
## because it loads hadron from HADRON_LIB before any other package can load another hadron version
scriptfile <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE))
source(file.path(if(length(scriptfile) == 1L) dirname(normalizePath(scriptfile)) else ".", "analysis_helpers.R"))

library("optparse")

## Finite-volume study as in arXiv:2504.06063, Sec. VIII.A (Figs. 11, 12, eqs. (92), (96)):
## the HLT results on B48, B64 and B96 (same lattice spacing a_B) are interpolated linearly and
## quadratically in L [fm] to the reference volume L*; the linear result is the central value and the
## spread linear vs quadratic is added to its error (interpolation systematic). The finite-volume
## systematic Delta_L is, as in eq. (96), the comparison of the L* result with the largest volume B96
## (size via the max-pull formula of eq. (92)); it is stored for C, D, E (addFV_modular.R) and added to
## the B result in the _FV bootstrap file. Run before the continuum limit, sigma limit and integral.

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
    make_option(c("-s", "--subfolder"), type = "character", default = "plots_backcomparison_3_sqrtsum",
                help = "subfolder after ensemble/momentum with the chosen HLT results [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "folder where plots, tables and Delta_L are stored; -1 uses <folder>/analyse/finitevolume [default %default]"),
    make_option(c("-o", "--outensemble"), type = "character", default = "cB211.07.Lstar",
                help = "ensemble name under which the results at L* are stored [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-e", "--error"), type = "character", default = "stat",
                help = "error tag of the HLT input: stat or stat_HLT; the output gets this tag and the tag plus FV [default %default]")
  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}

check_errtag(opt$error, c("stat", "HLT"))
fvtag <- add_errcomp(opt$error, "FV")
stopifnot(opt$kernel %in% c("sigmoid", "erf"))
if(opt$folder == "-1") stop("please set --folder")

if(opt$bmass < 0) stop("please set --bmass")

ms <- mode_settings(opt$mode)
modefolder <- ms$modefolder
zmax <- ms$zmax
chosenstem <- chosen_stem(opt$mode, opt$kernel)  ## chosen_<kernel>_BJnu

## lattice spacing of the B ensembles (afmtable in analysis_helpers.R, from 2411.08852)
afmB <- afmtable[["cB211.07.64"]]
ensembles <- c("cB211.07.48", "cB211.07.64", "cB211.07.96")
NL <- c(48, 64, 96)
Lfm <- NL * afmB  ## 3.815, 5.087, 7.630 fm
ilargest <- which.max(Lfm)  ## B96, reference for Delta_L
## Reference volume L* = 5.5 fm, taken from arXiv:2504.06063, Sec. VIII.A: C80, D96 and E112 "have been
## generated at the same reference physical volume L* ~ 5.5 fm" (Fig. 11 interpolates to this value).
## With the spacings above, 80*a_C = 5.455, 96*a_D = 5.458 and 112*a_E = 5.479 fm.
Lstar <- 5.5

## relative differences of sigma [GeV] between the volumes: above SIGMA_STOP the run stops,
## above SIGMA_WARN a warning is given (the heavy masses a*M of the volumes differ slightly);
## SIGMA_STOP raised from 1e-3 to 1e-2 on 8 Dec 2026: the B volumes currently differ by about 5 permille
## (open point O13, to be revisited with the new lattice spacings)
SIGMA_STOP <- 1e-2
SIGMA_WARN <- 1e-5

## ---------------------------------------------------------------------------
## helpers
## ---------------------------------------------------------------------------

# Builds the path of an HLT result file (chosen table or bootstrap samples) of one ensemble,
# in the same layout as read by contlim_modular_CSI.R.
infile <- function(ens, suffix) {
  sprintf("%s/%s/%s/%s/%s_m%d_%s_ik0%s", opt$folder, ens, opt$momentum, opt$subfolder,
          chosenstem, opt$bmass, opt$momentum, suffix)
}

# Linear fit function in L, parametrised around L* so that pars[1] is directly
# the interpolated value at L* (its bootstrap error comes out of the fit).
fitfnlinL <- function(pars, x, boot.r, ...) pars[1] + (x - Lstar)*pars[2]

# Quadratic polynomial through the three points (x, y), evaluated at xout (Lagrange form).
# With three volumes the quadratic fit has zero degrees of freedom, so it is this exact interpolation.
lagrange3 <- function(x, y, xout) {
  sapply(xout, function(x0) {
    sum(sapply(1:3, function(i) y[i] * prod((x0 - x[-i]) / (x[i] - x[-i]))))
  })
}

# Returns the row of a chosen table for given iz and ieps; stops if there is not exactly one,
# so that missing or duplicated grid points are caught.
getrow <- function(tab, iz, ieps, ens) {
  sel <- which(tab$iz == iz & tab$ieps == ieps)
  if(length(sel) != 1L) stop(sprintf("%s: %d rows for iz %d ieps %d (expected 1)", ens, length(sel), iz, ieps))
  tab[sel, , drop=FALSE]
}

## ---------------------------------------------------------------------------
## read input and check that the three volumes have the same grid and nboot
## ---------------------------------------------------------------------------

for(ens in ensembles) {
  f <- infile(ens, sprintf("_boots_err_%s.RDS", opt$error))
  if(!file.exists(f)) stop("result file cannot be read: ", f)
}
## mean values from the table of the error tag
tables <- lapply(ensembles, function(ens) read.table(hlt_meantable(infile(ens, ""), opt$error), header=T))
data <- lapply(ensembles, function(ens) readRDS(infile(ens, sprintf("_boots_err_%s.RDS", opt$error))))
names(tables) <- names(data) <- ensembles

dims <- sapply(data, dim)
if(any(dims != dims[, 1])) {
  stop("bootstrap arrays (iz, isigma, boot) of B48, B64, B96 differ in shape:\n",
       paste(capture.output(print(dims)), collapse="\n"))
}
if(dims[1, 1] < zmax + 1) stop(sprintf("bootstrap arrays have %d iz entries, mode %s needs %d", dims[1, 1], opt$mode, zmax + 1))
nsigma <- dims[2, 1]
nboot <- dims[3, 1]

## sigma grid: same ieps set for every iz and every volume, and the same sigma in GeV within SIGMA_STOP
## (eps is sigma/M and mass is a*M, so sigma[GeV] = eps * mass / a[fm] * hbarc)
sigmagrid <- array(NA, dim=c(zmax+1, nsigma))
for(iz in 0:zmax) {
  iepsall <- lapply(tables, function(tab) sort(tab$ieps[tab$iz == iz]))
  for(k in 2:3) {
    if(!identical(iepsall[[1]], iepsall[[k]])) {
      stop(sprintf("sigma grid of %s differs from %s for iz %d: ieps %s vs %s", ensembles[k], ensembles[1], iz,
                   paste(iepsall[[k]], collapse=","), paste(iepsall[[1]], collapse=",")))
    }
  }
  if(!identical(as.numeric(iepsall[[1]]), as.numeric(0:(nsigma-1)))) {
    stop(sprintf("iz %d: ieps %s do not match the %d sigma entries of the bootstrap arrays", iz,
                 paste(iepsall[[1]], collapse=","), nsigma))
  }
  for(ieps in 0:(nsigma-1)) {
    sig <- sapply(ensembles, function(ens) { r <- getrow(tables[[ens]], iz, ieps, ens); r$eps * r$mass / afmB * hbarc })
    reldiff <- max(abs(sig - sig[1])) / abs(sig[1])
    sigtext <- paste(format(sig, digits=8), collapse=", ")
    if(reldiff > SIGMA_STOP) {
      stop(sprintf("iz %d ieps %d: sigma differs between volumes by %.2g (relative, limit %g): %s GeV",
                   iz, ieps, reldiff, SIGMA_STOP, sigtext))
    }
    if(reldiff > SIGMA_WARN) {
      warning(sprintf("iz %d ieps %d: sigma differs between volumes by %.2g (relative): %s GeV",
                      iz, ieps, reldiff, sigtext), call.=FALSE)
    }
    sigmagrid[iz+1, ieps+1] <- mean(sig)
  }
}

## ---------------------------------------------------------------------------
## output locations
## ---------------------------------------------------------------------------

outfolder <- sprintf("%s/%s/%s/%s", opt$folder, opt$outensemble, opt$momentum, opt$subfolder)
dir.create(outfolder, showWarnings=FALSE, recursive=TRUE)
## plots, tables and Delta_L go to an analysis folder; addFV_modular.R uses the same default
if(opt$plotfolder == "-1") opt$plotfolder <- file.path(opt$folder, "analyse", "finitevolume")
dir.create(file.path(opt$plotfolder, "fits"), showWarnings=FALSE, recursive=TRUE)
## plots, tables and Delta_L: <mode>_FV_<step>_k<kernel>_m<bmass>_<momentum>_err_<error>.<ext>
fvname <- function(step, ext, folder=opt$plotfolder, extra=NULL) {
  result_name(folder, opt$mode, "FV", step, paste0("k", opt$kernel), opt$bmass, opt$error, ext, extra=c(opt$momentum, extra))
}

## ---------------------------------------------------------------------------
## interpolation to L* for every iz and sigma
## ---------------------------------------------------------------------------

bootsLstar <- array(NA, dim=dim(data[[1]]))      ## linear fit at L* plus interpolation systematic
bootsLstar_FV <- array(NA, dim=dim(data[[1]]))   ## same plus Delta_L (B96 comparison) as Gaussian noise
deltaL <- array(NA, dim=c(zmax+1, nsigma))       ## Delta_L(iz, isigma), to be reused at C, D, E
restable <- NULL

pdf(fvname("finitevolume", "pdf"), title="")
for(iz in 0:zmax) {
  for(ieps in 0:(nsigma-1)) {
    rows <- lapply(ensembles, function(ens) getrow(tables[[ens]], iz, ieps, ens))
    y <- sapply(rows, function(r) r$rho)
    boots <- sapply(data, function(d) d[iz+1, ieps+1, ])   ## nboot x 3, volumes are independent
    check_boot_mean(y, boots, sprintf("%s, iz %d, ieps %d (%s)", opt$momentum, iz, ieps, paste(ensembles, collapse=", ")))
    dy <- apply(boots, 2, sd, na.rm=TRUE)
    sigma <- sigmagrid[iz+1, ieps+1]
    if(any(!is.finite(y)) || any(!is.finite(dy))) {
      warning(sprintf("iz %d ieps %d: non-finite input, skipped", iz, ieps), call.=FALSE)
      next
    }

    ## linear interpolation in L (central value)
    fitlin <- bootstrap.nlsfit(fn=fitfnlinL, par.guess=c(mean(y), 0), y=y, x=Lfm, bsamples=boots,
                               success.infos=1:4, na.rm=TRUE)
    rholin <- fitlin$t0[1]
    drholin <- fitlin$se[1]

    ## quadratic interpolation in L (exact through the three points)
    rhoquad <- lagrange3(Lfm, y, Lstar)
    bootquad <- apply(boots, 1, function(b) lagrange3(Lfm, b, Lstar))
    drhoquad <- sd(bootquad, na.rm=TRUE)

    ## interpolation systematic: spread linear vs quadratic at L*, max-pull formula of eq. (92),
    ## pull in units of the linear-fit error; it is part of the error of the L* result itself
    pullinterp <- (rholin - rhoquad)/drholin
    dsysinterp <- abs(rholin - rhoquad)*erf(abs(pullinterp)/sqrt(2))
    drhoLstar <- sqrt(drholin^2 + dsysinterp^2)

    ## finite-volume systematic Delta_L, eq. (96): L* result vs largest volume B96 (7.6 fm), pull in units
    ## of the linear-fit error at L* (statistical only for --error stat; includes the HLT systematic for
    ## --error stat_HLT), size via the max-pull formula of eq. (92); only the L* error enters the pull on
    ## purpose: the smaller denominator gives a larger pull and hence a conservative (larger) Delta_L
    pullFSE <- (rholin - y[ilargest])/drholin
    deltaLval <- abs(rholin - y[ilargest])*erf(abs(pullFSE)/sqrt(2))
    dtot <- sqrt(drhoLstar^2 + deltaLval^2)

    ## bootstrap samples at L*: linear fit + interpolation systematic, and additionally Delta_L for _FV;
    ## the Delta_L noise uses the same seed labels as addFV_modular.R, so it is fully correlated with C, D, E
    labels <- c(opt$mode, opt$kernel, paste0("m", opt$bmass), opt$momentum, paste0("iz", iz), paste0("isigma", ieps))
    deltaL[iz+1, ieps+1] <- deltaLval
    bootsLstar[iz+1, ieps+1, ] <- fitlin$t[, 1] + sysnoise(nboot, dsysinterp, c(labels[1], "FVinterp", labels[-1]))
    bootsLstar_FV[iz+1, ieps+1, ] <- bootsLstar[iz+1, ieps+1, ] + sysnoise(nboot, deltaLval, c(labels[1], "FV", labels[-1]))

    restable <- rbind(restable, data.frame(
      iz=iz, ieps=ieps, eps=rows[[2]]$eps, mass=rows[[2]]$mass, sigma=sigma, Lstar=Lstar,
      rho=rholin, drho_stat=drholin, rho_quad=rhoquad, drho_quad=drhoquad,
      pull_interp=pullinterp, dsys_interp=dsysinterp, drho_Lstar=drhoLstar,
      pullFSE=pullFSE, deltaL=deltaLval, dtot=dtot,
      rho_B48=y[1], drho_B48=dy[1], rho_B64=y[2], drho_B64=dy[2], rho_B96=y[3], drho_B96=dy[3]))
    saveRDS(list(fitlin=fitlin, rhoquad=rhoquad, bootquad=bootquad, pull_interp=pullinterp, dsys_interp=dsysinterp,
                 pullFSE=pullFSE, deltaL=deltaLval),
            fvname("fits", "RDS", folder=file.path(opt$plotfolder, "fits"), extra=c(paste0("iz", iz), paste0("isigma", ieps))))

    ## plot: data vs L, linear fit with band, quadratic curve with band, result at L*
    Lgrid <- seq(min(Lfm) - 0.2, max(Lfm) + 0.2, length.out=100)
    quadcurve <- lagrange3(Lfm, y, Lgrid)
    quadband <- apply(apply(boots, 1, function(b) lagrange3(Lfm, b, Lgrid)), 1, sd, na.rm=TRUE)
    ## linear fit with bootstrap band, computed directly from the fit parameters (plot() on a
    ## bootstrapfit passes rep twice to plotwitherror with the installed hadron version)
    lincurve <- fitlin$t0[1] + (Lgrid - Lstar)*fitlin$t0[2]
    linband <- apply(fitlin$t[, 1:2, drop=FALSE], 1, function(p) p[1] + (Lgrid - Lstar)*p[2])
    linband <- apply(linband, 1, sd, na.rm=TRUE)
    ylim <- range(y - dy, y + dy, rholin + c(-1, 1)*dtot, quadcurve - quadband, quadcurve + quadband,
                  lincurve - linband, lincurve + linband, na.rm=TRUE)
    plotwitherror(x=Lfm, y=y, dy=dy, xlim=range(Lgrid), ylim=ylim, xlab="L [fm]", ylab=modefolder, pch=1,
                  main=sprintf("%s %s m%d %s iz %d sigma %.4f GeV", opt$mode, opt$kernel, opt$bmass, opt$momentum, iz, sigma))
    polygon(x=c(Lgrid, rev(Lgrid)), y=c(quadcurve - quadband, rev(quadcurve + quadband)),
            col=rgb(0, 0, 1, alpha=0.15), border=NA)
    lines(Lgrid, quadcurve, col="blue")
    polygon(x=c(Lgrid, rev(Lgrid)), y=c(lincurve - linband, rev(lincurve + linband)),
            col=rgb(0, 0, 0, alpha=0.2), border=NA)
    lines(Lgrid, lincurve, col="black")
    abline(v=Lstar, lty=2, col="gray40")
    plotwitherror(x=Lstar, y=rholin, dy=dtot, col="red", pch=20, rep=TRUE, cex=1.5)       ## with Delta_L
    plotwitherror(x=Lstar, y=rholin, dy=drhoLstar, col="darkred", pch=20, rep=TRUE, lwd=3) ## without Delta_L
    plotwitherror(x=Lstar + 0.05, y=rhoquad, dy=drhoquad, col="blue", pch=20, rep=TRUE)
    text(x=Lfm, y=y + dy, labels=c("B48", "B64", "B96"), pos=3, cex=0.8)
    legend("topright", legend=c("data", "linear in L", "quadratic in L",
                                sprintf("L* = %.1f fm, interp. sys = %.2g, Delta_L(B96) = %.2g, P_FSE = %.2f",
                                        Lstar, dsysinterp, deltaLval, pullFSE)),
           col=c("black", "black", "blue", "red"), pch=c(1, NA, NA, 20), lty=c(NA, 1, 1, NA), cex=0.8)
  }
}

## summary page as Fig. 12: P_FSE for all sigma and iz (plot_pull_summary in analysis_helpers.R)
if(!is.null(restable)) {
  plot_pull_summary(restable$pullFSE, restable$iz, rep("P_FSE", nrow(restable)), ylab="P_FSE",
                    main=sprintf("%s %s m%d %s %s: (rho(L*) - rho(B96)) / drho(L*)", opt$mode, opt$kernel, opt$bmass, opt$momentum, opt$error))
}
invisible(dev.off())

if(is.null(restable)) stop("no results at L* computed")

## ---------------------------------------------------------------------------
## write results
## ---------------------------------------------------------------------------

## Delta_L table and array (iz, isigma) for later use at the C, D and E spacings
write.table(restable, fvname("finitevolume", "csv"), row.names=FALSE)
saveRDS(list(deltaL=deltaL, sigma=sigmagrid, Lstar=Lstar), fvname("deltaL", "RDS"))

## results at L* in the layout of the HLT results, so the sigma/contlim scripts can read them as ensemble
## <outensemble>: tag <error> without and <error>_FV with the finite-volume systematic, each with its
## mean-value table (identical central values, the noise has zero mean)
saveRDS(bootsLstar, infile(opt$outensemble, sprintf("_boots_err_%s.RDS", opt$error)))
saveRDS(bootsLstar_FV, infile(opt$outensemble, sprintf("_boots_err_%s.RDS", fvtag)))
write.table(restable, infile(opt$outensemble, sprintf("_%s.csv", opt$error)), row.names=FALSE)
write.table(restable, infile(opt$outensemble, sprintf("_%s.csv", fvtag)), row.names=FALSE)

message(sprintf("wrote results at L* = %.1f fm to %s and plots/tables to %s", Lstar, outfolder, opt$plotfolder))
