## Common helper functions of the inclusive-decay analysis chain
## (contlim_/sigma_/integral_modular_*.R, finitevolume_modular.R, addFV_modular.R, plot_rfacts_chosen.R).
## Sourced by every script before any other package is loaded; it has to be in the same folder as the scripts.

## hadron library used by the whole chain: loaded here, so the path is set in one place only
HADRON_LIB <- "/hadron/gross/hadron_prony/hadron_lib"
library("hadron", lib.loc=HADRON_LIB)

# Error function from the normal distribution function.
# (R has no erf in base.)
erf <- function(x) 2 * pnorm(x * sqrt(2)) - 1

# Returns the folder name of the observable, the largest Z index and the file-name prefix
# of the HLT results for the mode DG, DM or DM2; stops for any other mode.
mode_settings <- function(mode) {
  if(mode == "DG") return(list(modefolder="DGammaDq2", zmax=2, modeprefix=""))
  if(mode == "DM") return(list(modefolder="DMDq2", zmax=3, modeprefix="_DM"))
  if(mode == "DM2") return(list(modefolder="DM2Dq2", zmax=4, modeprefix="_DM2"))
  stop("unknown mode ", mode)
}

# File-name stem of the chosen HLT results of one kernel: <modeprefix>chosen_<kernel>_BJnu,
# e.g. chosen_sigmoid_BJnu (DG) or _DMchosen_erf_BJnu (DM).
chosen_stem <- function(mode, kernel) {
  paste0(mode_settings(mode)$modeprefix, "chosen_", kernel, "_BJnu")
}

## ---------------------------------------------------------------------------
## lattice spacings and ensembles
## ---------------------------------------------------------------------------

hbarc <- 0.1973269804
## lattice spacings from 2411.08852, ordered coarse -> fine (B, C, D, E)
afmall  <- c(0.07948, 0.06819, 0.05685, 0.04892)
dafmall <- c(1.1, 1.4, 0.9, 1.1)*1e-4
## lattice spacing per HLT ensemble; cB211.07.Lstar is the B result interpolated to L* by finitevolume_modular.R
afmtable <- c(cB211.07.48=0.07948, cB211.07.64=0.07948, cB211.07.96=0.07948, cB211.07.Lstar=0.07948,
              cC211.06.80=0.06819, cD211.054.96=0.05685, cE211.044.112=0.04892)

## momenta th of the analysis: |q|/M = th/10 * omega_max
THETAS <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 9.5)

# Returns the value of column col in the single row of tab selected by the logical vector sel; stops if
# there is not exactly one such row, so that missing or duplicated table entries are caught.
pick_one <- function(tab, sel, col) {
  sel <- which(sel)
  if(length(sel) != 1L) stop(sprintf("%d table rows selected for column %s (expected 1)", length(sel), col))
  tab[[col]][sel]
}

## runs with --fse read and write their results in this subfolder of the usual folders
FSEDIR <- "Lstar"

# Returns the folder for results of a run with (--fse, subfolder Lstar) or without the finite-size
# correction; file names are the same in both cases, only the folder differs.
fse_folder <- function(folder, fse) {
  if(fse) file.path(folder, FSEDIR) else folder
}

# Stops if the error tag asks for the finite-volume error (FV, e.g. stat_FV, stat_HLT_FV) without --fse:
# the _FV bootstrap files exist only for the B result at L* and for C, D, E, not for cB211.07.64.
check_error_fse <- function(error, fse) {
  if(grepl("(^|_)FV(_|$)", error) && !fse) {
    stop(sprintf("error tag '%s' contains the finite-volume error FV, which needs --fse (B at L* instead of B64)", error),
         call.=FALSE)
  }
}

# HLT ensemble names of the B, C, D and E spacings, coarse -> fine; with --fse the B spacing is the
# result at L* from finitevolume_modular.R (cB211.07.Lstar) instead of cB211.07.64.
hlt_ensembles <- function(fse) {
  c(if(fse) "cB211.07.Lstar" else "cB211.07.64", "cC211.06.80", "cD211.054.96", "cE211.044.112")
}

# Short ensemble names used as folder names of the SCI/SIC results, coarse -> fine;
# with --fse the B folder is BLstar instead of B64.
short_ensembles <- function(fse) {
  c(if(fse) "BLstar" else "B64", "C80", "D96", "E112")
}

## ---------------------------------------------------------------------------
## reproducible random numbers for systematic errors
## ---------------------------------------------------------------------------

# Reproducible seed from a string: polynomial hash over all characters as in plot_rfacts_chosen.R,
# here modulo the Mersenne prime 2^31-1 so that different labels practically never share a seed.
string_seed <- function(s) {
  h <- 0
  for(b in as.integer(charToRaw(s))) h <- (h * 31 + b) %% 2147483647
  h
}

# Gaussian noise for the systematic error of one result, seeded by the labels that identify it, so the samples
# do not depend on loop order or on other results; shifted to sample mean exactly 0, so adding it keeps the mean.
sysnoise <- function(n, sd, labels) {
  set.seed(string_seed(paste(labels, collapse="_")))
  noise <- rnorm(n, 0, sd)
  noise - mean(noise)
}

## ---------------------------------------------------------------------------
## consistency of mean values and bootstrap samples
## ---------------------------------------------------------------------------

## largest allowed relative difference between a central value and the mean of its bootstrap samples
MEANTOL <- 0.01

# Mean-value table of HLT results for the error string err (e.g. stat_HLT_FV): <base>_<err>.csv if it exists,
# else the table of err without its last part (stat_HLT_FV -> stat_HLT, stat -> <base>.csv); stops otherwise.
meantable_file <- function(base, err) {
  parts <- strsplit(err, "_")[[1]]
  shorter <- paste(head(parts, -1), collapse="_")
  candidates <- c(paste0(base, "_", err, ".csv"), paste0(base, if(shorter == "") "" else paste0("_", shorter), ".csv"))
  found <- candidates[file.exists(candidates)]
  if(length(found) == 0L) stop("no mean-value table for error ", err, ", tried:\n", paste(candidates, collapse="\n"))
  found[1]
}

# Stops if central values and the means of their bootstrap samples (one column per value) differ by more than
# MEANTOL relative to the central value, i.e. if a mean table and a bootstrap file do not belong together.
check_boot_mean <- function(mean, boots, label, tol=MEANTOL) {
  bootmean <- if(is.null(dim(boots))) mean(boots, na.rm=TRUE) else colMeans(boots, na.rm=TRUE)
  stopifnot(length(bootmean) == length(mean))
  bad <- which(abs(bootmean - mean) > tol*abs(mean))
  if(length(bad) > 0L) {
    stop(sprintf("%s: central value and mean of the bootstrap samples differ by more than %g%%:\n%s", label, 100*tol,
                 paste(sprintf("  value %d: central %.6g, bootstrap mean %.6g", bad, mean[bad], bootmean[bad]), collapse="\n")))
  }
  invisible(TRUE)
}

## ---------------------------------------------------------------------------
## summary plot of pull factors
## ---------------------------------------------------------------------------

# Draws one summary page with the pull factors of all results of a run (also used by finitevolume_modular.R):
# colour = iz, symbol = method (extrapolation, kernel, ...), lines at 0, +-1, +-2. The title is wrapped to
# lines of at most 60 characters and the axis labels sit closer to the axes than by default.
plot_pull_summary <- function(pull, iz, method, main, ylab="pull") {
  if(length(pull) == 0L) return(invisible(NULL))
  izs <- sort(unique(iz))
  methods <- unique(as.character(method))
  colset <- rainbow(length(izs))
  pchset <- rep(c(20, 1, 2, 5, 0, 6), length.out=length(methods))
  oldpar <- par(mgp=c(2, 0.7, 0))  ## axis title, tick labels, axis line (default c(3, 1, 0))
  on.exit(par(oldpar))
  plot(x=seq_along(pull), y=pull, col=colset[match(iz, izs)], pch=pchset[match(as.character(method), methods)],
       ylim=range(-2.5, 2.5, pull[is.finite(pull)]), xlab="index (in the order of the result table)", ylab=ylab,
       main=paste(strwrap(main, width=60), collapse="\n"), cex.main=1)
  abline(h=c(-2, -1, 0, 1, 2), lty=c(2, 3, 1, 3, 2), col="gray40")
  legend("topright", legend=c(paste("iz", izs), methods), cex=0.8,
         col=c(colset, rep("black", length(methods))), pch=c(rep(15, length(izs)), pchset))
}

## ---------------------------------------------------------------------------
## sigma -> 0 limit
## ---------------------------------------------------------------------------

# Maps the continuum-limit choice to the tag of the contlim output files and the result type
# (aic4/aic3: AIC average with 4/3 spacings, lin3: linear fit through the 3 coarsest spacings).
contlim_choice <- function(choice) {
  switch(choice,
         aic4=list(nsp="nsp4", type="AIC", extrapolation="aic"),
         aic3=list(nsp="nsp3", type="AIC", extrapolation="aic"),
         lin3=list(nsp="nsp3", type="linear", extrapolation="linear"),
         stop("--contlim must be one of aic4, aic3, lin3"))
}

# Exponents (n1, n2) of the sigma fit c0 + c1 s^n1 + c2 s^n2 for contribution iz:
# (2, 4) for iz = 0, 1; (4, 6) for iz = 2, 3; (6, 8) for iz = 4.
sigmapowers <- function(iz) {
  if(iz <= 1) return(c(2, 4))
  if(iz <= 3) return(c(4, 6))
  if(iz == 4) return(c(6, 8))
  stop(paste("no sigma fit form defined for iz =", iz))
}

# Returns the single-kernel fit function c0 + c1 s^n1 + c2 s^n2
# with the exponents of contribution iz.
make_fitfn <- function(iz) {
  n <- sigmapowers(iz)
  function(pars, x, boot.r, ...) pars[1] + x^n[1]*pars[2] + x^n[2]*pars[3]
}

# Returns the combined fit function of both kernels with shared constant c0 and separate coefficients
# per kernel (exponents of contribution iz); maskfn is TRUE for sigmoid and FALSE for erf points.
make_fitfncomb <- function(iz) {
  n <- sigmapowers(iz)
  function(par, x, boot.r, maskfn, ...) par[1] + (par[2]*x^n[1] + par[3]*x^n[2])*maskfn + (par[4]*x^n[1] + par[5]*x^n[2])*(!maskfn)
}

## ---------------------------------------------------------------------------
## continuum limit
## ---------------------------------------------------------------------------

# Linear, constant and quadratic fit functions in x = a^2,
# the quadratic one is c0 + c2*a^2 + c4*a^4.
fitfnlin <- function(pars, x, boot.r, ...) pars[1] + x*pars[2]
fitfncon <- function(pars, x, boot.r, ...) pars[1] + x*0
fitfnsq  <- function(pars, x, boot.r, ...) pars[1] + x*pars[2] + x^2*pars[3]

# Returns the continuum-extrapolation models entering the AIC average for the spacings x = a^2 (3 or 4 values),
# each with fit function, start values, mask and plot colour; masks select the finest spacings by value of x,
# so they are valid for any ordering of x (names assume the ensembles B, C, D, E).
contlim_models <- function(x) {
  finest <- function(k) rank(x) <= k   ## the k smallest a^2
  if(length(x) == 4) {
    return(list(
      list(name="quadratic (B,C,D,E)", fn=fitfnsq,  par.guess=c(1, 1, 1), mask=rep(TRUE, 4), col="black"),
      list(name="linear (B,C,D,E)",    fn=fitfnlin, par.guess=c(1, 1),    mask=rep(TRUE, 4), col="blue"),
      list(name="linear (C,D,E)",      fn=fitfnlin, par.guess=c(1, 1),    mask=finest(3),    col="darkgreen"),
      list(name="constant (D,E)",      fn=fitfncon, par.guess=c(1),       mask=finest(2),    col="orange")))
  }
  if(length(x) == 3) {
    return(list(
      list(name="linear (B,C,D)", fn=fitfnlin, par.guess=c(1, 1), mask=rep(TRUE, 3), col="black"),
      list(name="constant (C,D)", fn=fitfncon, par.guess=c(1),    mask=finest(2),    col="blue")))
  }
  stop("continuum limit needs 3 or 4 lattice spacings, got ", length(x))
}

# Model for the separately stored "linear" result: linear in a^2 through the three coarsest spacings
# (the three largest x = a^2, any ordering), identical to the old three-spacing linear fit.
linear3_model <- function(x) {
  list(name="linear (B,C,D)", fn=fitfnlin, par.guess=c(1, 1), mask=rank(-x) <= 3, col="black")
}

# Performs the bootstrap fit of one model; a failed fit is returned as a dummy with failed=TRUE,
# which later gets AIC weight zero. npoints is the number of data points used in the fit.
do_contlim_fit <- function(model, x, y, boots, nboot) {
  fit <- try(bootstrap.nlsfit(x=x, y=y, bsamples=boots, fn=model$fn, par.guess=model$par.guess,
                              mask=model$mask, success.infos=1:4), silent=TRUE)
  npar <- length(model$par.guess)
  if(inherits(fit, "try-error")) {
    warning(paste("continuum fit", model$name, "failed:", as.character(fit)))
    return(list(t0=rep(0, npar), se=rep(0, npar), t=array(0, dim=c(nboot, npar)), chisqr=Inf,
                par.guess=model$par.guess, npoints=sum(model$mask), failed=TRUE))
  }
  fit$failed <- FALSE
  fit$npoints <- sum(model$mask)
  return(fit)
}

# Averages the fits with w_k ~ exp(-(chi2_k + 2 Npar_k - Npoints_k)/2) as in arXiv:2504.06063 and returns
# mean, bootstrap samples, statistical error, total error Dtot^2 = sum w dk^2 + sum w (xk - xbar)^2 and dsys.
contlim_aic_average <- function(fits) {
  ic <- sapply(fits, function(f) if(f$failed) Inf else f$chisqr + 2*length(f$par.guess) - f$npoints)
  if(!any(is.finite(ic))) stop("all continuum fits failed")
  weights <- exp(-0.5*(ic - min(ic)))
  weights <- weights/sum(weights)
  t0 <- sapply(fits, function(f) f$t0[1])
  se <- sapply(fits, function(f) f$se[1])
  allboot <- sapply(fits, function(f) f$t[, 1])
  average <- sum(t0*weights)
  averageboot <- as.vector(allboot %*% weights)
  averagese <- sd(averageboot, na.rm=TRUE)
  dtot <- sqrt(sum(se^2*weights) + sum((t0 - average)^2*weights))
  dsys <- sqrt(max(dtot^2 - averagese^2, 0))
  return(list(weights=weights, mean=average, boot=averageboot, sd=averagese, dtot=dtot, dsys=dsys))
}

# Draws a histogram of the averaged bootstrap samples (left) and the data with all successful fits
# (band opacity = AIC weight), the single extrapolations and the AIC result (right).
plot_contlim <- function(x, y, dy, fits, models, aic, main, ylab="rho") {
  ok <- !sapply(fits, getElement, name="failed")
  myhist <- hist(aic$boot, plot=FALSE, breaks=50)
  yrange <- range(myhist$breaks, y+dy, y-dy,
                  sapply(fits[ok], function(f) f$t0[1] + c(-1, 1)*f$se[1]), na.rm=TRUE)
  xrange <- c(-0.00015*(length(fits)+1), max(x)*1.05)

  layout(mat=matrix(c(1, 2, 2, 2), nrow=1, ncol=4), heights=1, widths=1)
  mai <- par("mai")
  par(mai=c(mai[1], mai[2], mai[3], 0))
  nbars <- length(myhist$counts)
  midbreaks <- (myhist$breaks[2:(nbars+1)] + myhist$breaks[1:nbars]) / 2
  plot(x=myhist$counts, y=midbreaks, xlim=c(max(myhist$counts), min(myhist$counts)), type="l",
       ylim=yrange, xaxt="n", xlab="", ylab=ylab)

  par(mai=c(mai[1], 0, mai[3], mai[2]))
  plotwitherror(x=x, y=y, dy=dy, xlim=xrange, ylim=yrange, xlab="a^2[fm^2]", ylab="", main=main, yaxt="n")
  for(k in which(ok)) {
    plot(fits[[k]], rep=TRUE, plot.range=c(0, max(x[models[[k]]$mask])), yaxt="n",
         col=models[[k]]$col, col.band=models[[k]]$col, col.line=models[[k]]$col, opacity.band=aic$weights[k])
    plotwitherror(x=-0.00015*k, y=fits[[k]]$t0[1], dy=fits[[k]]$se[1], col=models[[k]]$col, pch=21, rep=TRUE)
  }
  plotwitherror(x=0, y=aic$mean, dy=aic$sd, col="red", pch=21, rep=TRUE)
  legend("top", legend=c(paste0(sapply(models, getElement, name="name"), ", w=", format(aic$weights, digits=2)), "AIC result"),
         col=c(sapply(models, getElement, name="col"), "red"), pch=c(rep(1, length(models)), 21),
         lty=c(rep(1, length(models)), NA), cex=0.8)
  axis(side=4)
  par(mai=mai)
  layout(1)
}

# Bundles the AIC result and the separate three-coarsest linear fit into the result lists and
# table rows; pull/cutoff refer to the finest point (smallest x = a^2) used by the respective extrapolation,
# found from x, so any ordering of the spacings works.
contlim_results <- function(aic, fits, models, fitlin, linmodel, x, y, nboot, seedlabels) {
  yfinest <- y[which.min(x)]
  pull <- (aic$mean - yfinest)/aic$sd
  cutoff <- (aic$mean - yfinest)/aic$mean
  res <- list(mean=aic$mean, sd=aic$sd, boot=aic$boot, pull=0, cutoff=cutoff, dsys=0, dtot=aic$sd,
              weights=aic$weights, models=sapply(models, getElement, name="name"))
  ressys <- res
  ressys$boot <- aic$boot + sysnoise(nboot, aic$dsys, seedlabels)
  ressys$pull <- pull
  ressys$dsys <- aic$dsys
  ressys$dtot <- aic$dtot

  linpoints <- which(linmodel$mask)
  ylinfinest <- y[linpoints[which.min(x[linpoints])]]
  pulllin <- (fitlin$t0[1] - ylinfinest)/fitlin$se[1]
  dsyslin <- abs(fitlin$t0[1] - ylinfinest)*erf(abs(pulllin)/sqrt(2))
  cutofflin <- (fitlin$t0[1] - ylinfinest)/fitlin$t0[1]
  reslin <- list(mean=fitlin$t0[1], sd=fitlin$se[1], boot=fitlin$t[, 1], pull=0, cutoff=cutofflin,
                 dsys=0, dtot=fitlin$se[1], slope=fitlin$t0[2], dslope=fitlin$se[2])
  reslinsys <- reslin
  reslinsys$boot <- fitlin$t[, 1] + sysnoise(nboot, dsyslin, seedlabels)
  reslinsys$pull <- pulllin
  reslinsys$dsys <- dsyslin
  reslinsys$dtot <- sqrt(fitlin$se[1]^2 + dsyslin^2)
  reslinsys$fit <- fitlin

  rows <- data.frame(rho=c(aic$mean, fitlin$t0[1]), drho=c(aic$sd, fitlin$se[1]),
                     dsys=c(aic$dsys, dsyslin), dtot=c(aic$dtot, reslinsys$dtot),
                     pull=c(pull, pulllin), cutoff=c(cutoff, cutofflin), extrapolation=c("aic", "linear"))
  return(list(res=res, ressys=ressys, reslin=reslin, reslinsys=reslinsys, rows=rows))
}

## ---------------------------------------------------------------------------
## integral over omega^2
## ---------------------------------------------------------------------------

# Integration grid in omega^2 for the meson masses M_F, M_I: the momenta THETAS/10 * omega_max with the point 0
# in front, and the upper limit omega_max^2, where omega_max = (1 - (M_F/M_I)^2)/2.
omega2_grid <- function(MF, MI) {
  omegamax <- 0.5*(1-(MF/MI)^2)
  list(xval=(c(0, THETAS)/10 * omegamax)^2, upperbound=(omegamax)^2)
}

# Integrates one spectrum yval(xval = omega^2) up to upperbound with spline, trapezoidal and Simpson rule
# (mean values and bootstrap samples bsamples[boot, point]) and plots the spline interpolation with its band.
# The average of the three is the result; its systematic error is the max-pull difference between two rules
# (sysindex selects the pair; NULL takes the largest). Returns table rows, samples (spline, trapezoidal,
# Simpson, average) x boot, dsys and the chosen sysindex.
integrate_spectrum <- function(xval, yval, bsamples, upperbound, main, ylab, sysindex=NULL) {
  ## the integration rules need increasing xval, and yval and the sample columns must belong to them
  if(is.unsorted(xval, strictly=TRUE)) stop("xval must be strictly increasing")
  stopifnot(length(yval) == length(xval), ncol(bsamples) == length(xval))
  dyval <- apply(bsamples, 2, sd)

  ## plot splines
  xseq <- seq(0, upperbound, length.out=1000)
  plotwitherror(x=xval, y=yval, dy=dyval, xlab="omega^2", ylab=ylab, main=main, xlim=range(xval)*c(1, 1.2))
  abline(h=0)
  spline <- interpSpline(xval, yval)
  prediction <- t(apply(bsamples, 1, FUN=function(y) {
    inter <- interpSpline(xval, y)
    return(predict(object=inter, x=xseq)$y)
  }))
  sds <- apply(prediction, 2, sd)
  means <- apply(prediction, 2, mean)
  pcol1 <- col2rgb("blue", alpha=TRUE)/255
  pcol1[4] <- 0.2
  pcol1 <- rgb(red=pcol1[1],green=pcol1[2],blue=pcol1[3],alpha=pcol1[4])

  polygon(x=c(xseq, rev(xseq)), y=c(means - sds, rev(means + sds)), col = pcol1)
  lines(x=xseq, y=predict(object=spline, x=xseq)$y, col="red", lty=1)
  lines(x=xseq, y=apply(prediction, 2, min), col="blue", lty=2)
  lines(x=xseq, y=apply(prediction, 2, max), col="blue", lty=2)
  plotwitherror(x=xval, y=yval, dy=dyval, rep=T)
  legend("topright", legend=c("meas", "mean", "68%", "min/max"), col=c("black", "red", pcol1, "blue"), pch=c(1, NA, 22, NA), pt.bg=c(NA, NA, pcol1, NA), lty=c(NA, 1, NA, 2))

  ## perform integral
  meanintspline <- splineintegral(yval=yval, xval=xval, continue = T,
                                  replacelower=F, higherlimit = upperbound,
                                  lowerlimit=upperbound, replaceindex=0)
  bsintspline <- apply(X=bsamples, MARGIN=1, FUN=splineintegral, xval=xval, continue = T,
                       replacelower=F, higherlimit = upperbound,
                       lowerlimit=upperbound, replaceindex=0)
  meaninttrapezoidal <- trapezoidal(yval=yval, xval=xval, continue=T,
                                    replacelower=F, higherlimit=upperbound)
  bsinttrapezoidal <- apply(X=bsamples, MARGIN=1, FUN=trapezoidal, xval=xval, continue = T,
                            replacelower=F, higherlimit = upperbound)
  meanintsimpson <- simpson(yval=yval, xval=xval, continue=T,
                            replacelower=F, higherlimit=upperbound)
  bsintsimpson <- apply(X=bsamples, MARGIN=1, FUN=simpson, xval=xval, continue = T,
                        replacelower=F, higherlimit = upperbound)

  meanint <- (meanintspline+meaninttrapezoidal+meanintsimpson)/3
  bstot <- (bsintspline + bsinttrapezoidal + bsintsimpson)/3

  ## P_ij=(O_i-O_j)/Delta_ij
  ## Delta_ij=sd((bs_i+bs_j)/2)
  ## Delta_sys=max_ij(|O_i-O_j|*erf(P_ij/sqrt(2)))
  differences <- c(meanintspline - meaninttrapezoidal, meaninttrapezoidal-meanintsimpson, meanintsimpson-meanintspline)
  ddifferences <- c(sd((bsintspline+bsinttrapezoidal)/2), sd((bsintsimpson+bsinttrapezoidal)/2), sd((bsintspline+bsintsimpson)/2))
  pulls <- differences / ddifferences
  possiblesys <- differences*erf(pulls/sqrt(2))
  if(is.null(sysindex)) sysindex <- which.max(possiblesys)
  dsys <- possiblesys[sysindex]

  rows <- data.frame(int=c(meanintspline, meaninttrapezoidal, meanintsimpson, meanint),
                     dint=c(sd(bsintspline), sd(bsinttrapezoidal), sd(bsintsimpson), sd(bstot)),
                     dsys=c(0, 0, 0, dsys), pull=c(0, 0, 0, pulls[sysindex]),
                     type=c("spline", "trapezoidal", "simpson", "average"))
  return(list(rows=rows, boots=rbind(bsintspline, bsinttrapezoidal, bsintsimpson, bstot), dsys=dsys, sysindex=sysindex))
}
