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
## file names: error tags and method choices
## ---------------------------------------------------------------------------
## Result files after the HLT step are named
##   <mode>_<chain>_<step>_<choices>_m<bmass>[_<extra>]_err_<errtag>.<RDS|csv|pdf>
## errtag: the errors contained in the bootstrap samples, stat followed by any of HLT (HLT systematic),
##   FV (finite volume), sig (sigma -> 0 limit), cont (continuum limit), int (integration rules), always in
##   this order, so that the same tag means the same error budget in the SCI, SIC and CSI chains.
## choices: one token per analysis step in chain order: k<kernel> (HLT kernel), s<method> (sigma -> 0 result:
##   ssigmoid, serf, scomb, saic), c<extrapolation> (caic4, caic3, clin3), i<rule> (ispline, itrap, isimpson, iavg);
##   "-ext" is attached when externally given weights or rule choices were used (e.g. saic-ext); "-fvpost" (FVPOST) is
##   attached to the continuum token when the finite-volume systematic was added after the continuum limit
##   (addFV_contlim_CSI.R, e.g. caic4-fvpost).
## Every step reads exactly the file of its -e tag and writes its results twice: under the input tag and under
## the input tag plus its own systematic (mean-value tables are identical in both).
## The HLT files keep their layout <stem>_m<m>_<th>_ik0_boots_err_<errtag>.RDS and <stem>_m<m>_<th>_ik0_<errtag>.csv.

## components of the error tag in canonical order; stat is always the first one
ERRCOMPONENTS <- c("stat", "HLT", "FV", "sig", "cont", "int")

# Checks that an error tag is stat followed by known components in canonical order, and that it
# only contains components in `allowed` (those the upstream steps of this script can provide).
check_errtag <- function(tag, allowed=ERRCOMPONENTS) {
  parts <- strsplit(tag, "_")[[1]]
  if(length(parts) == 0L || parts[1] != "stat" || anyDuplicated(parts) || !all(parts %in% ERRCOMPONENTS) ||
     is.unsorted(match(parts, ERRCOMPONENTS))) {
    stop("invalid error tag '", tag, "': use stat followed by any of ", paste(ERRCOMPONENTS[-1], collapse=", "),
         " in this order", call.=FALSE)
  }
  bad <- setdiff(parts, allowed)
  if(length(bad) > 0L) {
    stop("error tag '", tag, "' contains ", paste(bad, collapse=", "), ", which no earlier step of this script provides",
         call.=FALSE)
  }
  invisible(parts)
}

# Returns the error tag with component comp added at its canonical place,
# e.g. add_errcomp("stat_HLT_cont", "sig") gives "stat_HLT_sig_cont".
add_errcomp <- function(tag, comp) {
  parts <- union(strsplit(tag, "_")[[1]], comp)
  paste(parts[order(match(parts, ERRCOMPONENTS))], collapse="_")
}

# Builds <folder>/<mode>_<chain>_<step>_<choices>_m<bmass>[_<extra>]_err_<tag>.<ext>; choices are the method
# tokens of all steps so far in chain order, extra holds e.g. the momentum or iz/isigma indices of fit files.
result_name <- function(folder, mode, chain, step, choices, bmass, tag, ext, extra=NULL) {
  file.path(folder, paste0(paste(c(mode, chain, step, choices, paste0("m", bmass), extra, "err", tag), collapse="_"),
                           ".", ext))
}

# Mean-value table <base>_<tag>.csv of HLT results (written for stat and stat_HLT by plot_rfacts_chosen.R
# and for the _FV tags by finitevolume_modular.R and addFV_modular.R); stops if it does not exist.
hlt_meantable <- function(base, tag) {
  f <- paste0(base, "_", tag, ".csv")
  if(!file.exists(f)) stop("mean-value table cannot be read: ", f, call.=FALSE)
  f
}

# Reads a result file written with result_name: RDS files with readRDS, csv tables with read.table(header=TRUE);
# stops with the file name if it does not exist.
read_result <- function(f) {
  if(!file.exists(f)) stop("result file cannot be read: ", f, call.=FALSE)
  if(grepl("\\.RDS$", f)) readRDS(f) else read.table(f, header=TRUE)
}

## methods of the sigma -> 0 limit, in the order of the fits (single kernels, combined fit, AIC average)
SIGMAMETHODS <- c("sigmoid", "erf", "comb", "aic")
## integration rules: tokens and type names in the order of the samples returned by integrate_spectrum
INTTOKENS <- c("ispline", "itrap", "isimpson", "iavg")
INTTYPES <- c("spline", "trapezoidal", "simpson", "average")

## suffix of the continuum choice for results whose finite-volume systematic Delta_L was added after the continuum
## limit (addFV_contlim_CSI.R) instead of to the single ensembles before it, e.g. aic4-fvpost (token caic4-fvpost)
FVPOST <- "-fvpost"

# Returns the file-name token of a continuum-limit choice (aic4/aic3: AIC average with 4/3 spacings,
# lin3: linear fit through the 3 coarsest spacings), each optionally followed by FVPOST for the results of
# addFV_contlim_CSI.R; stops for any other choice.
contlim_token <- function(choice) {
  if(!grepl(sprintf("^(aic4|aic3|lin3)(%s)?$", FVPOST), choice)) {
    stop("--contlim must be one of aic4, aic3, lin3, optionally followed by ", FVPOST, call.=FALSE)
  }
  paste0("c", choice)
}

# Returns the file-name token of an integration rule given as spline, trap, simpson or avg;
# stops for any other rule.
integral_token <- function(rule) {
  if(!(rule %in% c("spline", "trap", "simpson", "avg"))) stop("--integraltype must be one of spline, trap, simpson, avg", call.=FALSE)
  paste0("i", rule)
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

# Bootstrap samples of a^2 [fm^2] of the nspacings coarsest spacings: always drawn for all four spacings
# and then cut, so that B, C, D get the same samples in runs with 3 and with 4 spacings.
afm2_bootsamples <- function(nboot, nspacings) {
  parametric.bootstrap(nboot, afmall, dafmall, 1234)[, 1:nspacings, drop=FALSE]^2
}

## momenta th of the analysis: |q|/M = th/10 * omega_max
THETAS <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 9.5)

# Returns the value of column col in the single row of tab selected by the logical vector sel; stops if
# there is not exactly one such row, so that missing or duplicated table entries are caught (label names the place).
pick_one <- function(tab, sel, col, label="") {
  sel <- which(sel)
  if(length(sel) != 1L) {
    stop(sprintf("%s%d table rows selected for column %s (expected 1)", if(label == "") "" else paste0(label, ": "),
                 length(sel), col), call.=FALSE)
  }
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
# result at L* from finitevolume_modular.R (cB211.07.Lstar) instead of cB211.07.64. These long names
# are also the folder names of all later results.
hlt_ensembles <- function(fse) {
  c(if(fse) "cB211.07.Lstar" else "cB211.07.64", "cC211.06.80", "cD211.054.96", "cE211.044.112")
}

## ---------------------------------------------------------------------------
## folder layout of the results: <base>/analyse/<type>_<chain>
## ---------------------------------------------------------------------------
## Every step of a chain writes to <base>/analyse/<type>_<chain>, type = sigma, contlimit or integral:
##   CSI: contlimit_CSI -> sigma_CSI -> integral_CSI
##   SCI: sigma_SCI -> contlimit_SCI -> integral_SCI
##   SIC: sigma_SCI -> integral_SIC -> contlimit_SIC
## The per-ensemble steps (sigma_SCI, integral_SIC) write to <ensemble>/ENSSUBFOLDER inside their folder; --fse adds the
## subfolder Lstar (fse_folder). Steps that read the output of the previous step write by default to the folder
## <type>_<chain> next to their input folder (sibling_folder); the first steps (contlim_modular_CSI.R, sigma_modular_SCI.R)
## derive it from the base folder (analyse_folder). Not part of a chain: analyse/finitevolume, analyse/masses, analyse/pulls.
ENSSUBFOLDER <- "tables_fourlatticespacings"

# Returns <base>/analyse/<type>_<chain>, the default output folder of a step that reads the HLT results.
analyse_folder <- function(base, type, chain) file.path(sub("/+$", "", base), "analyse", paste0(type, "_", chain))

# Returns the folder <type>_<chain> next to the result folder infolder (e.g. analyse/sigma_CSI next to
# analyse/contlimit_CSI), the default output folder of a step that reads the output of the previous step.
sibling_folder <- function(infolder, type, chain) file.path(dirname(sub("/+$", "", infolder)), paste0(type, "_", chain))

# Folder of the results of one ensemble in a per-ensemble result folder: <folder>/<ensemble>/ENSSUBFOLDER[/Lstar].
ensemble_folder <- function(folder, ens, fse) fse_folder(file.path(folder, ens, ENSSUBFOLDER), fse)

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

## largest allowed difference between a central value and the mean of its bootstrap samples, in units of the
## bootstrap standard deviation of that value: max(MEANTOL, MEANTOL_NSIGMA/sqrt(nboot)). The bootstrap mean scatters
## around the central value by about sd/sqrt(nboot), so the second term keeps chance stops at the 5-sigma level of
## that scatter (0.16 sd for nboot = 1000, 0.35 sd for nboot = 200); MEANTOL is the minimum for large nboot.
MEANTOL <- 0.1
MEANTOL_NSIGMA <- 5
## above max(MEANWARN, MEANWARN_NSIGMA/sqrt(nboot)) bootstrap standard deviations (0.1 sd for nboot = 1000) a warning
## is given, below the stop threshold; the second term keeps chance warnings at the 3-sigma level of the scatter
MEANWARN <- 0.1
MEANWARN_NSIGMA <- 3

# Stops if a central value, the mean or the standard deviation of its bootstrap samples (one column per value) is
# not finite, or if central value and bootstrap mean differ by more than tol bootstrap standard deviations (default
# from MEANTOL, MEANTOL_NSIGMA and the number of samples), i.e. if a mean table and a bootstrap file do not belong
# together; single missing samples are allowed (na.rm). Values with zero spread pass if they agree up to rounding.
# Gives one warning listing all values whose bootstrap mean differs by more than warn errors (bootstrap bias; default
# from MEANWARN, MEANWARN_NSIGMA and the number of samples).
check_boot_mean <- function(mean, boots, label, tol=NULL, warn=NULL) {
  boots <- as.matrix(boots)   ## a single value given as a vector of samples becomes one column
  if(is.null(tol)) tol <- max(MEANTOL, MEANTOL_NSIGMA/sqrt(nrow(boots)))
  if(is.null(warn)) warn <- max(MEANWARN, MEANWARN_NSIGMA/sqrt(nrow(boots)))
  bootmean <- colMeans(boots, na.rm=TRUE)
  bootsd <- apply(boots, 2, sd, na.rm=TRUE)
  stopifnot(length(bootmean) == length(mean))
  nonfinite <- which(!is.finite(mean) | !is.finite(bootmean) | !is.finite(bootsd))
  if(length(nonfinite) > 0L) {
    stop(sprintf("%s: non-finite central value, bootstrap mean or bootstrap error for value(s) %s", label,
                 paste(nonfinite, collapse=", ")))
  }
  diff <- abs(bootmean - mean)
  bad <- which(diff > tol*bootsd + sqrt(.Machine$double.eps)*pmax(abs(mean), abs(bootmean)))
  if(length(bad) > 0L) {
    stop(sprintf("%s: central value and mean of the bootstrap samples differ by more than %.3g bootstrap errors:\n%s", label, tol,
                 paste(sprintf("  value %d: central %.6g, bootstrap mean %.6g, bootstrap error %.3g (difference %.2g errors)",
                               bad, mean[bad], bootmean[bad], bootsd[bad], diff[bad]/bootsd[bad]), collapse="\n")))
  }
  ## bootstrap bias above warn errors: one warning per call listing all such values
  warnidx <- which(diff > warn*bootsd + sqrt(.Machine$double.eps)*pmax(abs(mean), abs(bootmean)))
  if(length(warnidx) > 0L) {
    warning(sprintf("%s: bootstrap mean differs from the central value by more than %.3g bootstrap errors:\n%s", label, warn,
                    paste(sprintf("  value %d: central %.6g, bootstrap mean %.6g, bootstrap error %.3g (difference %.2g errors)",
                                  warnidx, mean[warnidx], bootmean[warnidx], bootsd[warnidx], diff[warnidx]/bootsd[warnidx]),
                          collapse="\n")), call.=FALSE)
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

# Saves the sigma -> 0 results per method (names of boots: sigmoid, erf, comb, aic): samples (iz, theta, boot)
# and table rows, without (tag) and with (tag + sig) the sigma systematic; namefn(method, tag, ext) builds the names.
save_sigma <- function(boots, bootssys, res, namefn, tag) {
  sigtag <- add_errcomp(tag, "sig")
  for(m in names(boots)) {
    rows <- res[res$kernel == m, , drop=FALSE]
    saveRDS(boots[[m]], namefn(m, tag, "RDS"))
    saveRDS(bootssys[[m]], namefn(m, sigtag, "RDS"))
    write.table(rows, namefn(m, tag, "csv"), row.names=FALSE)
    write.table(rows, namefn(m, sigtag, "csv"), row.names=FALSE)
  }
}

# Wrapper around bootstrap.nlsfit for the sigma -> 0 fits: a failed fit (error in bootstrap.nlsfit) gives a warning and
# a dummy with failed=TRUE, NA parameters and samples, chisqr NA and the fitted data (x, y, dy), so that the run goes on;
# the dummy gets AIC weight 0 and NA results. label names the fit in the warning; all other arguments go to bootstrap.nlsfit.
sigma_nlsfit <- function(label, ...) {
  fit <- try(bootstrap.nlsfit(...), silent=TRUE)
  if(!inherits(fit, "try-error")) {
    fit$failed <- FALSE
    return(fit)
  }
  warning(sprintf("sigma fit %s failed: %s", label, as.character(fit)), call.=FALSE)
  args <- list(...)
  npar <- length(args$par.guess)
  nboot <- nrow(args$bsamples)
  list(t0=rep(NA_real_, npar), se=rep(NA_real_, npar), t=array(NA_real_, dim=c(nboot, npar)), chisqr=NA_real_,
       par.guess=args$par.guess, x=args$x, y=args$y, dy=apply(args$bsamples, 2, sd, na.rm=TRUE), failed=TRUE)
}

# AIC weights w ~ exp(-(chi2 + 2 Npar - Npoints)/2) of the sigma fits (list of fits, in the order sigmoid, erf, comb);
# failed fits get weight 0, all weights are NA if every fit failed.
sigma_aic_weights <- function(fits) {
  ic <- unname(sapply(fits, function(f) if(isTRUE(f$failed)) Inf else f$chisqr + 2*length(f$par.guess) - length(f$x)))
  if(!any(is.finite(ic))) return(rep(NA_real_, length(fits)))
  w <- exp(-0.5*(ic - min(ic)))
  w/sum(w)
}

# AIC average of the sigma fits with weights w: central value, bootstrap samples and their error, total error Dtot of
# eq. (99) of arXiv:2504.06063 and dsys = sqrt(Dtot^2 - averagese^2) (see section 10 of bugs_and_fixes_analysis_chain.md).
# Only fits with weight > 0 enter; if one of them failed (possible with external weights) or no weight is usable,
# all results are NA.
sigma_aic_average <- function(fits, w) {
  nboot <- nrow(fits[[1]]$t)
  use <- is.finite(w) & w > 0
  if(!any(use) || any(sapply(fits[use], function(f) isTRUE(f$failed)))) {
    return(list(average=NA_real_, boot=rep(NA_real_, nboot), se=NA_real_, dtot=NA_real_, dsys=NA_real_))
  }
  t0 <- sapply(fits[use], function(f) f$t0[1])
  se <- sapply(fits[use], function(f) f$se[1])
  wu <- w[use]
  average <- sum(t0*wu)
  averageboot <- apply(matrix(sapply(fits[use], function(f) f$t[, 1]), nrow=nboot), 1, function(x) sum(x*wu))
  averagese <- sd(averageboot, na.rm=TRUE)
  dtot <- sqrt(sum(se^2*wu) + sum((t0 - average)^2*wu))
  list(average=average, boot=averageboot, se=averagese, dtot=dtot, dsys=sqrt(max(dtot^2 - averagese^2, 0)))
}

# Table rows (rho, drho, pull, dsys, kernel, weight), samples and dsys of the four results of the sigma -> 0 limit
# (sigmoid, erf, comb, aic) from the three fits, their weights w and the AIC average aic. Pull against the smallest-sigma
# point: sigmoid and erf against their own, comb and aic the larger of the pulls against the smallest-sigma point of either
# kernel; dsys = |difference| erf(|pull|/sqrt(2)) (aic: from Dtot); NA for failed fits.
sigma_results <- function(fitsigmoid, fiterf, fitcomb, w, aic) {
  ysigmoidmin <- fitsigmoid$y[which.min(fitsigmoid$x)]
  yerfmin <- fiterf$y[which.min(fiterf$x)]
  ## index of the larger |pull|; NA if both pulls are NA (failed fit)
  maxabs <- function(p) if(all(is.na(p))) NA_integer_ else which.max(abs(p))

  pullsigmoid <- (fitsigmoid$t0[1]-ysigmoidmin)/fitsigmoid$se[1]
  dsyssigmoid <- abs(fitsigmoid$t0[1]-ysigmoidmin)*erf(abs(pullsigmoid)/sqrt(2))
  pullerf <- (fiterf$t0[1]-yerfmin)/fiterf$se[1]
  dsyserf <- abs(fiterf$t0[1]-yerfmin)*erf(abs(pullerf)/sqrt(2))
  pullcomb <- c((fitcomb$t0[1]-yerfmin)/fitcomb$se[1], (fitcomb$t0[1]-ysigmoidmin)/fitcomb$se[1])
  icomb <- maxabs(pullcomb)
  pullcomb <- pullcomb[icomb]
  dsyscomb <- abs(fitcomb$t0[1]-c(yerfmin, ysigmoidmin)[icomb])*erf(abs(pullcomb)/sqrt(2))
  pullaic <- c((aic$average-yerfmin)/aic$se, (aic$average-ysigmoidmin)/aic$se)
  pullaic <- pullaic[maxabs(pullaic)]

  rows <- data.frame(rho=c(fitsigmoid$t0[1], fiterf$t0[1], fitcomb$t0[1], aic$average),
                     drho=c(fitsigmoid$se[1], fiterf$se[1], fitcomb$se[1], aic$se),
                     pull=c(pullsigmoid, pullerf, pullcomb, pullaic), dsys=c(dsyssigmoid, dsyserf, dsyscomb, aic$dsys),
                     kernel=SIGMAMETHODS, weight=c(w, 1))
  list(rows=rows, samples=list(sigmoid=fitsigmoid$t[, 1], erf=fiterf$t[, 1], comb=fitcomb$t[, 1], aic=aic$boot),
       dsys=c(sigmoid=dsyssigmoid, erf=dsyserf, comb=dsyscomb, aic=aic$dsys))
}

# Plot page of one sigma -> 0 limit: data with the combined fit (black), the single-kernel fits (red: sigmoid, blue: erf),
# their sigma -> 0 values at negative sigma and the AIC result (dark green); failed fits are left out (data only).
plot_sigma_fits <- function(fitsigmoid, fiterf, fitcomb, w, aic, main, ylab) {
  if(!fitcomb$failed) {
    plotcombined(fitresult=fitcomb, xlim=c(-0.003, max(fitcomb$x)),
                 ylim=range(fitcomb$y-fitcomb$dy, fitcomb$y+fitcomb$dy)*c(0.9, 1.2),
                 cols=c("black", "black"),
                 xlab="sigma [GeV]", ylab=ylab, pchs=c(1, 1), polygon=F, main=main)
  } else {
    x <- c(fitsigmoid$x, fiterf$x); y <- c(fitsigmoid$y, fiterf$y); dy <- c(fitsigmoid$dy, fiterf$dy)
    plotwitherror(x=x, y=y, dy=dy, xlim=c(-0.003, max(x)), ylim=range(y-dy, y+dy, na.rm=TRUE)*c(0.9, 1.2),
                  xlab="sigma [GeV]", ylab=ylab, main=paste(main, "(combined fit failed)"))
  }
  if(!fitsigmoid$failed) plot(fitsigmoid, col.band="red", col="red", col.line="red", rep=T,
                              plot.range=c(0, max(fitsigmoid$x)), opacity.band=0.0)
  if(!fiterf$failed) plot(fiterf, col.band="blue", col="blue", col.line="blue", rep=T,
                          plot.range=c(0, max(fiterf$x)), opacity.band=0.0)
  if(!fitsigmoid$failed) plotwitherror(x=-0.001, y=fitsigmoid$t0[1], dy=fitsigmoid$se[1], col="red", pch=20, rep=T, cex=2)
  if(!fiterf$failed) plotwitherror(x=-0.002, y=fiterf$t0[1], dy=fiterf$se[1], col="blue", pch=20, rep=T, cex=2)
  if(!fitcomb$failed) plotwitherror(x=-0.003, y=fitcomb$t0[1], dy=fitcomb$se[1], col="black", pch=20, rep=T, cex=2)
  if(is.finite(aic$average)) plotwitherror(x=0, y=aic$average, dy=aic$se, col="darkgreen", pch=2, lwd=3, rep=T)
  legend(x="top", legend=paste(c("sigmoid", "erf", "comb", "res"), c(format(w, digits=2), "")),
         col=c("red", "blue", "black", "darkgreen"), pch=c(1,1,1,2))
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

# Performs the bootstrap fit of one model; a failed fit is returned as a dummy with failed=TRUE and NA
# results, which gets AIC weight zero and makes every later use of it NA. npoints = number of fitted points.
do_contlim_fit <- function(model, x, y, boots, nboot) {
  fit <- try(bootstrap.nlsfit(x=x, y=y, bsamples=boots, fn=model$fn, par.guess=model$par.guess,
                              mask=model$mask, success.infos=1:4), silent=TRUE)
  npar <- length(model$par.guess)
  if(inherits(fit, "try-error")) {
    warning(paste("continuum fit", model$name, "failed:", as.character(fit)))
    return(list(t0=rep(NA_real_, npar), se=rep(NA_real_, npar), t=array(NA_real_, dim=c(nboot, npar)), chisqr=Inf,
                par.guess=model$par.guess, npoints=sum(model$mask), failed=TRUE))
  }
  fit$failed <- FALSE
  fit$npoints <- sum(model$mask)
  return(fit)
}

# Averages the successful fits with w_k ~ exp(-(chi2_k + 2 Npar_k - Npoints_k)/2) as in arXiv:2504.06063 and returns
# mean, bootstrap samples, statistical error, total error Dtot^2 = sum w dk^2 + sum w (xk - xbar)^2 and dsys;
# failed fits keep weight 0 in the returned weights (for the plot legend) but do not enter the average.
contlim_aic_average <- function(fits) {
  ic <- sapply(fits, function(f) if(f$failed) Inf else f$chisqr + 2*length(f$par.guess) - f$npoints)
  if(!any(is.finite(ic))) stop("all continuum fits failed")
  ok <- is.finite(ic)
  weights <- exp(-0.5*(ic - min(ic)))
  weights <- weights/sum(weights)
  t0 <- sapply(fits, function(f) f$t0[1])
  se <- sapply(fits, function(f) f$se[1])
  allboot <- sapply(fits, function(f) f$t[, 1])
  average <- sum(t0[ok]*weights[ok])
  averageboot <- as.vector(allboot[, ok, drop=FALSE] %*% weights[ok])
  averagese <- sd(averageboot, na.rm=TRUE)
  dtot <- sqrt(sum(se[ok]^2*weights[ok]) + sum((t0[ok] - average)^2*weights[ok]))
  dsys <- sqrt(max(dtot^2 - averagese^2, 0))
  return(list(weights=weights, mean=average, boot=averageboot, sd=averagese, dtot=dtot, dsys=dsys))
}

# Curve and bootstrap error band of a continuum fit on the grid X (from a^2 = 0 to the coarsest spacing used),
# computed directly from the fit parameters (t0 and the bootstrap samples t) with the model's fit function,
# so that the band is not clipped as in plot.bootstrapfit; samples of non-converged fits (NA) are skipped.
contlim_band <- function(fit, model, X) {
  npar <- length(model$par.guess)
  curve <- model$fn(fit$t0[1:npar], X)
  bootcurves <- apply(fit$t[, 1:npar, drop=FALSE], 1, function(p) model$fn(p, X))
  list(X=X, curve=curve, band=apply(matrix(bootcurves, nrow=length(X)), 1, sd, na.rm=TRUE))
}

# Draws a histogram of the averaged bootstrap samples (left) and the data with all successful fits
# (band opacity = AIC weight), the single extrapolations and the AIC result (right). With 4 spacings the separate linear
# fit through the three coarsest spacings (fitlin with linmodel, the clin3 result) is drawn as a dashed line without band.
# refline: optional reference value (e.g. a physical value), drawn as a dashed horizontal line labelled reflabel.
plot_contlim <- function(x, y, dy, fits, models, aic, main, ylab="rho", fitlin=NULL, linmodel=NULL,
                         refline=NULL, reflabel="physical value") {
  ok <- !sapply(fits, getElement, name="failed")
  ## clin3 line (with 3 spacings it is the first model of the AIC average and drawn with it)
  linline <- NULL
  if(!is.null(fitlin) && !is.null(linmodel) && length(x) == 4 && !isTRUE(fitlin$failed)) {
    X <- seq(0, max(x[linmodel$mask]), length.out=200)
    linline <- list(X=X, curve=linmodel$fn(fitlin$t0[seq_along(linmodel$par.guess)], X))
  }
  myhist <- hist(aic$boot, plot=FALSE, breaks=50)
  ## fit curves with bands, from a^2 = 0 to the coarsest spacing of each fit; the y range includes the bands
  bands <- lapply(which(ok), function(k) contlim_band(fits[[k]], models[[k]], seq(0, max(x[models[[k]]$mask]), length.out=200)))
  names(bands) <- which(ok)
  yrange <- range(myhist$breaks, y+dy, y-dy,
                  sapply(fits[ok], function(f) f$t0[1] + c(-1, 1)*f$se[1]),
                  unlist(lapply(bands, function(b) c(b$curve - b$band, b$curve + b$band))),
                  if(!is.null(linline)) linline$curve, refline, na.rm=TRUE)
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
    ## band (opacity = AIC weight) and curve drawn directly instead of plot.bootstrapfit, which clips the band to the
    ## y range of the fitted points only
    b <- bands[[as.character(k)]]
    pcol <- adjustcolor(models[[k]]$col, alpha.f=aic$weights[k])
    polygon(x=c(b$X, rev(b$X)), y=c(b$curve - b$band, rev(b$curve + b$band)), col=pcol, border=NA)
    lines(b$X, b$curve, col=models[[k]]$col)
    plotwitherror(x=x[models[[k]]$mask], y=y[models[[k]]$mask], dy=dy[models[[k]]$mask], col=models[[k]]$col, rep=TRUE)
    plotwitherror(x=-0.00015*k, y=fits[[k]]$t0[1], dy=fits[[k]]$se[1], col=models[[k]]$col, pch=21, rep=TRUE)
  }
  if(!is.null(linline)) lines(linline$X, linline$curve, col="purple", lty=2, lwd=1.5)
  if(!is.null(refline)) abline(h=refline, col="brown", lty=2)
  plotwitherror(x=0, y=aic$mean, dy=aic$sd, col="red", pch=21, rep=TRUE)
  legtext <- c(paste0(sapply(models, getElement, name="name"), ", w=", format(aic$weights, digits=2)), "AIC result")
  legcol <- c(sapply(models, getElement, name="col"), "red")
  legpch <- c(rep(1, length(models)), 21)
  leglty <- c(rep(1, length(models)), NA)
  if(!is.null(linline)) {
    legtext <- c(legtext, paste(linmodel$name, "(clin3, separate fit)"))
    legcol <- c(legcol, "purple"); legpch <- c(legpch, NA); leglty <- c(leglty, 2)
  }
  if(!is.null(refline)) {
    legtext <- c(legtext, sprintf("%s = %.5g", reflabel, refline))
    legcol <- c(legcol, "brown"); legpch <- c(legpch, NA); leglty <- c(leglty, 2)
  }
  legend("top", legend=legtext, col=legcol, pch=legpch, lty=leglty, cex=0.8)
  axis(side=4)
  par(mai=mai)
  layout(1)
}

# Bundles the AIC result and the separate three-coarsest linear fit into the result lists and
# table rows; pull/cutoff refer to the finest point (smallest x = a^2) used by the respective extrapolation,
# found from x, so any ordering of the spacings works. A failed linear fit gives NA everywhere.
# The result lists also hold chi^2 (chisqr, NA for a failed fit) and dof = Npoints - Npar of every model
# (AIC lists: one entry per model, in the order of weights and models; linear lists: one value).
contlim_results <- function(aic, fits, models, fitlin, linmodel, x, y, nboot, seedlabels) {
  yfinest <- y[which.min(x)]
  pull <- (aic$mean - yfinest)/aic$sd
  cutoff <- (aic$mean - yfinest)/aic$mean
  fitchisqr <- function(f) if(f$failed) NA_real_ else f$chisqr
  fitdof <- function(f) f$npoints - length(f$par.guess)
  res <- list(mean=aic$mean, sd=aic$sd, boot=aic$boot, pull=0, cutoff=cutoff, dsys=0, dtot=aic$sd,
              weights=aic$weights, models=sapply(models, getElement, name="name"),
              chisqr=sapply(fits, fitchisqr), dof=sapply(fits, fitdof))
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
                 dsys=0, dtot=fitlin$se[1], slope=fitlin$t0[2], dslope=fitlin$se[2],
                 chisqr=fitchisqr(fitlin), dof=fitdof(fitlin))
  reslinsys <- reslin
  ## no noise with sd = NA for a failed fit (the samples are NA anyway)
  noiselin <- if(fitlin$failed) rep(NA_real_, nboot) else sysnoise(nboot, dsyslin, seedlabels)
  reslinsys$boot <- fitlin$t[, 1] + noiselin
  reslinsys$pull <- pulllin
  reslinsys$dsys <- dsyslin
  reslinsys$dtot <- sqrt(fitlin$se[1]^2 + dsyslin^2)
  reslinsys$fit <- fitlin

  rows <- data.frame(rho=c(aic$mean, fitlin$t0[1]), drho=c(aic$sd, fitlin$se[1]),
                     dsys=c(aic$dsys, dsyslin), dtot=c(aic$dtot, reslinsys$dtot),
                     pull=c(pull, pulllin), cutoff=c(cutoff, cutofflin), extrapolation=c("aic", "linear"))
  return(list(res=res, ressys=ressys, reslin=reslin, reslinsys=reslinsys, rows=rows))
}

# Saves the continuum-limit results of a run: the AIC average under the token aictoken (caic3/caic4) and the
# linear fit through the three coarsest spacings under clin3, each as result list (RDS) and table rows (csv),
# without (tag) and with (tag + cont) the continuum systematic; namefn(ctoken, tag, ext) builds the names.
save_contlim <- function(reslist, reslistsys, reslistlinear, reslistlinearsys, restable, namefn, aictoken, tag) {
  conttag <- add_errcomp(tag, "cont")
  outputs <- list(list(token=aictoken, res=reslist, ressys=reslistsys, extrapolation="aic"),
                  list(token="clin3", res=reslistlinear, ressys=reslistlinearsys, extrapolation="linear"))
  for(o in outputs) {
    rows <- restable[restable$extrapolation == o$extrapolation, , drop=FALSE]
    saveRDS(o$res, namefn(o$token, tag, "RDS"))
    saveRDS(o$ressys, namefn(o$token, conttag, "RDS"))
    write.table(rows, namefn(o$token, tag, "csv"), row.names=FALSE)
    write.table(rows, namefn(o$token, conttag, "csv"), row.names=FALSE)
  }
}

## ---------------------------------------------------------------------------
## meson masses (written by contlim_masses.R, read by the integral scripts)
## ---------------------------------------------------------------------------

# Error tag of the meson masses that belongs to the error tag of a decay-rate result: stat, plus FV if that tag holds
# the finite-volume error (only with --fse), plus cont for the continuum masses (cont=TRUE: CSI and SCI chains; the
# SIC chain reads the masses per ensemble, cont=FALSE).
mass_errtag <- function(error, cont=TRUE) {
  tag <- if(grepl("(^|_)FV(_|$)", error)) "stat_FV" else "stat"
  if(cont) add_errcomp(tag, "cont") else tag
}

# Name of a continuum-mass result of contlim_masses.R: <folder>/masses_contlim_<ctoken>_err_<tag>.<ext>
# (folder = its output folder, or the subfolder Lstar for the results with B at L*). A token with FVPOST (decay rates
# with Delta_L added after the continuum limit) uses the masses of the plain token: the masses do not depend on it.
mass_contlim_name <- function(folder, ctoken, tag, ext) {
  file.path(folder, sprintf("masses_contlim_%s_err_%s.%s", sub(paste0(FVPOST, "$"), "", ctoken), tag, ext))
}

# Name of a table of masses per ensemble of contlim_masses.R: <folder>/masses_single_err_<tag>.<ext>.
mass_single_name <- function(folder, tag, ext) {
  file.path(folder, sprintf("masses_single_err_%s.%s", tag, ext))
}

# Reads M_I and M_F [GeV] of heavy-mass index bmass from a table of contlim_masses.R (continuum table: ensemble NULL;
# table per ensemble: its long name); stops if the file is missing or the row is not unique.
read_mass_result <- function(file, bmass, ensemble=NULL) {
  tab <- read_result(file)
  sel <- tab$mass == bmass
  if(!is.null(ensemble)) sel <- sel & tab$ensemble == ensemble
  label <- sprintf("%s, mass %d%s", file, bmass, if(is.null(ensemble)) "" else paste0(", ", ensemble))
  c(M_I=pick_one(tab, sel, "M_I", label), M_F=pick_one(tab, sel, "M_F", label))
}

## ---------------------------------------------------------------------------
## integral over omega^2
## ---------------------------------------------------------------------------

# Integration grid in omega^2 for the meson masses M_F, M_I: the momenta THETAS/10 * omega_max with the point 0
# in front, and the upper limit omega_max^2, where omega_max = (1 - (M_F/M_I)^2)/2.
# Warns if THETAS does not hold ten different momenta, the number the integral scripts are written for.
omega2_grid <- function(MF, MI) {
  ntheta <- length(unique(THETAS))
  if(ntheta != 10L) {
    warning(sprintf("THETAS holds %d different momenta, but the integral scripts expect 10 (arrays of 11 grid points incl. omega = 0)",
                    ntheta), call.=FALSE)
  }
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
                     type=INTTYPES)
  return(list(rows=rows, boots=rbind(bsintspline, bsinttrapezoidal, bsintsimpson, bstot), dsys=dsys, sysindex=sysindex))
}

# Saves the integrals of all Z and of their sum per integration rule: samples bsint[rule, iz, boot] (rules in
# the order of INTTOKENS, the 5th entry is the average with the integration systematic) and table rows,
# under tag; the average also with the systematic under tag + int. namefn(itoken, tag, ext) builds the names,
# avgtoken replaces iavg (e.g. iavg-ext for an externally fixed choice of the systematic).
save_integrals <- function(bsint, resint, namefn, tag, avgtoken="iavg") {
  tokens <- c(INTTOKENS[1:3], avgtoken)
  for(k in seq_along(tokens)) {
    saveRDS(bsint[k, , ], namefn(tokens[k], tag, "RDS"))
    write.table(resint[resint$type == INTTYPES[k], , drop=FALSE], namefn(tokens[k], tag, "csv"), row.names=FALSE)
  }
  inttag <- add_errcomp(tag, "int")
  saveRDS(bsint[5, , ], namefn(avgtoken, inttag, "RDS"))
  write.table(resint[resint$type == "average", , drop=FALSE], namefn(avgtoken, inttag, "csv"), row.names=FALSE)
}
