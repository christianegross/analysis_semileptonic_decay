## common helper functions (analysis_helpers.R, in the same folder as this script); sourced first,
## because it loads hadron from HADRON_LIB before any other package can load another hadron version
scriptfile <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE))
scriptdir <- if(length(scriptfile) == 1L) dirname(normalizePath(scriptfile)) else "."
source(file.path(scriptdir, "analysis_helpers.R"))

library("christianesfunctions")  ## read_in_Y
library("optparse")

## Continuum limit of the meson masses M_I (initial state, mH in Y.bin) and M_F (final state, mL in Y.bin) for every
## heavy-mass index; the integral scripts take omega_max = (1 - (M_F/M_I)^2)/2 from these results. Steps, as for the
## decay rate:
##  1. a*M (bootstrap samples and mean) from <folder>/<ensemble>/<momentum>/m<k>_sigmaphys/outputY/Y.bin of B48, B64,
##     B96, C80, D96, E112 (read with read_in_Y of christianesfunctions), converted to GeV with M = a*M * hbarc / a[fm]. The error of a enters through the
##     parametric bootstrap samples of afm2_bootsamples (seed 1234), so the masses and x = a^2 of the continuum fits
##     share the same samples of a.
##  2. Finite volume as in finitevolume_modular.R (arXiv:2504.06063, Sec. VIII.A): B48, B64, B96 interpolated linearly
##     (central value) and quadratically in L [fm] to L* = 5.5 fm; the spread linear vs quadratic is added to the L*
##     error (interpolation systematic, eq. (92)); Delta_L (eq. (96)) is the comparison of the L* result with B96.
##     This is done in lattice units: the three volumes share a_B, so the error of a_B does not dilute the pulls; the
##     L* result is converted to GeV afterwards. Delta_L [GeV] is added with the same noise sample (full correlation)
##     to B at L*, C80, D96 and E112 under the error tag stat_FV; tag stat holds the L* result without Delta_L.
##  3. Continuum limit in a^2 with the fits of analysis_helpers.R (contlim_models, contlim_aic_average,
##     contlim_results), for three input sets: B64, C80, D96, E112 (tag stat) and B at L*, C80, D96, E112 (tags stat
##     and stat_FV); each with the AIC average over 4 (caic4) and 3 (caic3) spacings and the linear fit through the
##     three coarsest spacings (clin3), so that every --contlim/--fse choice of the integral scripts has its masses.
##     The results asked for first are clin3 with B64 and caic4 with B at L*.
## Each result is written under its tag and under the tag plus cont (with the continuum systematic in the samples).
## caic3 (AIC average over B, C, D) is only computed with --aic3 (21 Dec 2026: no three-spacing runs by default).
##  4. The ratio r = M_F/M_I (dimensionless, a cancels; per bootstrap sample in lattice units) goes through the same finite-
##     volume interpolation and continuum limits as a separate observable (columns r, dr, ... in the tables, own FV and
##     continuum pages). The integral scripts still take omega_max from the continuum M_I and M_F; the printout compares
##     the continuum r with M_F/M_I of the continuum masses.
##
## Output, in --plotfolder (default <folder>/analyse/masses; results with B at L* in its subfolder Lstar):
##   masses_FV.{csv,RDS}                               finite-volume interpolation, P_FSE, P_interp, Delta_L
##   [Lstar/]masses_single_err_<tag>.{csv,RDS}          masses in GeV per ensemble (SIC chain); without --fse all six
##                                                      ensembles (tag stat), in Lstar B at L*, C80, D96, E112
##                                                      (tags stat and stat_FV)
##   [Lstar/]masses_contlim_<c>_err_<tag>.{csv,RDS}     continuum masses, c = caic4, caic3, clin3, tag = stat,
##                                                      stat_cont (and stat_FV, stat_FV_cont in Lstar)
##   masses_pulls.csv                                   all pull factors (FV and continuum)
##   masses_FV_contlim.pdf                              all FV interpolations and continuum limits, pull summaries
## Tables have one row per mass index with columns mass, M_I, dM_I, dsys_M_I, dtot_M_I, pull_M_I, cutoff_M_I and the
## same for M_F (in GeV) and r (dimensionless); the integral scripts read M_I and M_F with read_mass_result (analysis_helpers.R).
##
## Usage: Rscript contlim_masses.R -f /hiskp4/gross/heavymesons/data/bdecay/btoc_spec_s

if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "base folder containing <ensemble>/<momentum>/<subfolder>/<yfile> [default %default]"),
    make_option(c("-t", "--momentum"), type = "character", default = "th1",
                help = "momentum folder the masses are read from (the masses do not depend on it) [default %default]"),
    make_option(c("-s", "--subfolder"), type = "character", default = "m%d_sigmaphys/outputY",
                help = "subfolder after ensemble/momentum; %%d is replaced by the mass index [default %default]"),
    make_option(c("-y", "--yfile"), type = "character", default = "Y.bin",
                help = "name of the binary file with the masses [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "output folder; -1 uses <folder>/analyse/masses [default %default]"),
    make_option(c("--masses"), type = "character", default = "1,2,3,4,5,6",
                help = "comma-separated heavy-mass indices [default %default]"),
    make_option(c("--aic3"), action = "store_true", default = FALSE,
                help = "also compute caic3, the AIC average over the three coarsest spacings B, C, D [default %default]")
  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}

if(opt$folder == "-1") stop("please set --folder")
if(opt$plotfolder == "-1") opt$plotfolder <- file.path(opt$folder, "analyse", "masses")
masses <- as.integer(strsplit(opt$masses, ",")[[1]])
if(any(is.na(masses)) || anyDuplicated(masses)) stop("--masses must be distinct integers, e.g. 1,2,3")
mk <- paste0("m", masses)   ## list names of the mass indices
nmass <- length(masses)
for(fse in c(FALSE, TRUE)) dir.create(fse_folder(opt$plotfolder, fse), showWarnings=FALSE, recursive=TRUE)

## ---------------------------------------------------------------------------
## constants
## ---------------------------------------------------------------------------

## observables: name in the tables -> field of the Y.bin structure (read_in_Y)
OBS <- c(M_I="mH", M_F="mL")
## all observables of the tables: the masses (GeV) and their ratio r = M_F/M_I (dimensionless, computed per sample in
## lattice units, where a cancels); ISMASS: converted from lattice units with hbarc/a; OBSLABEL: axis labels
OBSALL <- c(names(OBS), "r")
ISMASS <- c(M_I=TRUE, M_F=TRUE, r=FALSE)
OBSLABEL <- c(M_I="M_I (mH) [GeV]", M_F="M_F (mL) [GeV]", r="r = M_F/M_I")
## physical value of r, M_Ds/M_Bs = 1968.35 MeV / 5366.93 MeV (PDG 2024, S. Navas et al., Phys. Rev. D 110, 030001):
## dashed line in all plots of r
RPHYS <- 1968.35/5366.93
## numbers of spacings of the AIC averages: 4 always, 3 only with --aic3
NSPLIST <- if(opt$aic3) c(4, 3) else 4
ENS_B <- c("cB211.07.48", "cB211.07.64", "cB211.07.96")
ENS_ALL <- c(ENS_B, "cC211.06.80", "cD211.054.96", "cE211.044.112")
ENS_LSTAR <- "cB211.07.Lstar"
## index of the lattice spacing of every ensemble in afmall and afm2_bootsamples (B, C, D, E)
SPACINGINDEX <- c(cB211.07.48=1, cB211.07.64=1, cB211.07.96=1, cB211.07.Lstar=1,
                  cC211.06.80=2, cD211.054.96=3, cE211.044.112=4)
## volumes of the finite-volume study and reference volume L* = 5.5 fm (as finitevolume_modular.R)
NL <- c(48, 64, 96)
Lfm <- NL * afmall[1]
ilargest <- which.max(Lfm)   ## B96, reference for Delta_L
Lstar <- 5.5
## relative difference between the lattice spacing stored in Y.bin and afmtable above which a warning is given
AFM_WARN <- 1e-4

## ---------------------------------------------------------------------------
## helpers
## ---------------------------------------------------------------------------

# Reads a*M_I (mH) and a*M_F (mL) of one ensemble and mass index from its Y.bin: central values (the mean stored by the
# HLT program after the samples) and bootstrap samples. Stops if the file is missing, holds more than one set or
# jackknife samples, or if its lattice size L does not match the ensemble name; warns if its a differs from afmtable.
read_lattice_masses <- function(ens, k) {
  dir <- file.path(opt$folder, ens, opt$momentum, sprintf(opt$subfolder, k))
  f <- file.path(dir, opt$yfile)
  if(!file.exists(f)) stop("Y file cannot be read: ", f, call.=FALSE)
  res <- read_in_Y(opt$yfile, resultpath=dir)
  if(res$nsets != 1L) stop(sprintf("%s: %d sets, expected 1", f, res$nsets), call.=FALSE)
  set <- res[[2]]
  Lexp <- as.integer(sub(".*\\.", "", ens))
  if(set$metadata$L != Lexp) stop(sprintf("%s: L = %d, but the ensemble %s has L = %d", f, set$metadata$L, ens, Lexp), call.=FALSE)
  if(abs(set$metadata$afm - afmtable[[ens]]) > AFM_WARN * afmtable[[ens]]) {
    warning(sprintf("%s: a = %.6g fm in the file, %.6g fm in afmtable (used here)", f, set$metadata$afm, afmtable[[ens]]), call.=FALSE)
  }
  y <- c()
  boots <- NULL
  for(o in names(OBS)) {
    j <- set[[OBS[[o]]]]
    if(j$boot != 1L) stop(sprintf("%s: %s holds jackknife samples (boot = %d), bootstrap samples expected", f, OBS[[o]], j$boot), call.=FALSE)
    y[o] <- j$bsamples[j$n + 1]
    boots <- cbind(boots, j$bsamples[1:j$n])
  }
  colnames(boots) <- names(OBS)
  check_boot_mean(y, boots, sprintf("%s m%d, a*M_I and a*M_F", ens, k))
  ## ratio r = M_F/M_I, central value and per bootstrap sample (a cancels)
  y["r"] <- y[["M_F"]]/y[["M_I"]]
  boots <- cbind(boots, r=boots[, "M_F"]/boots[, "M_I"])
  list(y=y, boots=boots, afm=set$metadata$afm, file=f)
}

# Converts central values y and bootstrap samples boots (columns M_I, M_F, r) of ensemble ens from lattice units:
# M = a*M * hbarc / a for the masses, the central value with the central a, every sample with its own sample of a
# (aboot, the same samples as x = a^2 in the continuum fits); the ratio r stays as it is.
to_gev <- function(ens, y, boots) {
  i <- SPACINGINDEX[[ens]]
  m <- names(OBS)
  boots <- as.matrix(boots)
  y[m] <- y[m] * hbarc / afmall[i]
  boots[, m] <- boots[, m] * hbarc / aboot[, i]
  list(y=y, boots=boots)
}

# Linear fit function in L around L*, so that pars[1] is the value at L* (as in finitevolume_modular.R).
fitfnlinL <- function(pars, x, boot.r, ...) pars[1] + (x - Lstar)*pars[2]

# Quadratic polynomial through the three points (x, y), evaluated at xout (Lagrange form); with three volumes the
# quadratic fit has zero degrees of freedom, so it is this exact interpolation (as in finitevolume_modular.R).
lagrange3 <- function(x, y, xout) {
  sapply(xout, function(x0) sum(sapply(1:3, function(i) y[i] * prod((x0 - x[-i]) / (x[i] - x[-i])))))
}

# Finite-volume interpolation of one mass in lattice units (y, boots of B48, B64, B96) to L*, exactly as
# finitevolume_modular.R: linear fit = central value, quadratic curve for the interpolation systematic,
# Delta_L from the comparison with B96. Returns all numbers and the L* samples with interpolation noise.
fv_interpolate <- function(y, boots, labels) {
  fitlin <- bootstrap.nlsfit(fn=fitfnlinL, par.guess=c(mean(y), 0), y=y, x=Lfm, bsamples=boots,
                             success.infos=1:4, na.rm=TRUE)
  rholin <- fitlin$t0[1]
  drholin <- fitlin$se[1]
  rhoquad <- lagrange3(Lfm, y, Lstar)
  bootquad <- apply(boots, 1, function(b) lagrange3(Lfm, b, Lstar))
  pullinterp <- (rholin - rhoquad)/drholin
  dsysinterp <- abs(rholin - rhoquad)*erf(abs(pullinterp)/sqrt(2))
  ## Delta_L: pull in units of the L* error of the linear fit only (conservative, as in finitevolume_modular.R)
  pullFSE <- (rholin - y[ilargest])/drholin
  deltaL <- abs(rholin - y[ilargest])*erf(abs(pullFSE)/sqrt(2))
  list(y=y, dy=apply(boots, 2, sd, na.rm=TRUE), boots=boots, fitlin=fitlin, rholin=rholin, drholin=drholin,
       rhoquad=rhoquad, drhoquad=sd(bootquad, na.rm=TRUE), pullinterp=pullinterp, dsysinterp=dsysinterp,
       drhoLstar=sqrt(drholin^2 + dsysinterp^2), pullFSE=pullFSE, deltaL=deltaL,
       bootLstar=fitlin$t[, 1] + sysnoise(nboot, dsysinterp, c("masses", "FVinterp", labels)))
}

# Draws the finite-volume page of one observable (as finitevolume_modular.R), masses in GeV: lattice-unit values times
# hbarc/a_B with the central a_B, so the error bars hold the statistical error only (no error of a_B); r without factor.
plot_fv <- function(r, obs, k) {
  s <- if(ISMASS[[obs]]) hbarc / afmall[1] else 1
  unit <- if(ISMASS[[obs]]) " GeV" else ""
  Lgrid <- seq(min(Lfm) - 0.2, max(Lfm) + 0.2, length.out=100)
  quadcurve <- lagrange3(Lfm, r$y, Lgrid)
  quadband <- apply(apply(r$boots, 1, function(b) lagrange3(Lfm, b, Lgrid)), 1, sd, na.rm=TRUE)
  lincurve <- r$fitlin$t0[1] + (Lgrid - Lstar)*r$fitlin$t0[2]
  linband <- apply(apply(r$fitlin$t[, 1:2, drop=FALSE], 1, function(p) p[1] + (Lgrid - Lstar)*p[2]), 1, sd, na.rm=TRUE)
  dtot <- sqrt(r$drhoLstar^2 + r$deltaL^2)
  ylim <- s*range(r$y - r$dy, r$y + r$dy, r$rholin + c(-1, 1)*dtot, quadcurve - quadband, quadcurve + quadband,
                  lincurve - linband, lincurve + linband, na.rm=TRUE)
  if(obs == "r") ylim <- range(ylim, RPHYS)
  plotwitherror(x=Lfm, y=s*r$y, dy=s*r$dy, xlim=range(Lgrid), ylim=ylim, xlab="L [fm]", ylab=OBSLABEL[[obs]], pch=1,
                main=sprintf("finite volume %s m%d\nerrors without the error of a_B", OBSLABEL[[obs]], k))
  polygon(x=c(Lgrid, rev(Lgrid)), y=s*c(quadcurve - quadband, rev(quadcurve + quadband)), col=rgb(0, 0, 1, alpha=0.15), border=NA)
  lines(Lgrid, s*quadcurve, col="blue")
  polygon(x=c(Lgrid, rev(Lgrid)), y=s*c(lincurve - linband, rev(lincurve + linband)), col=rgb(0, 0, 0, alpha=0.2), border=NA)
  lines(Lgrid, s*lincurve, col="black")
  abline(v=Lstar, lty=2, col="gray40")
  if(obs == "r") abline(h=RPHYS, lty=2, col="brown")
  plotwitherror(x=Lstar, y=s*r$rholin, dy=s*dtot, col="red", pch=20, rep=TRUE, cex=1.5)              ## with Delta_L
  plotwitherror(x=Lstar, y=s*r$rholin, dy=s*r$drhoLstar, col="darkred", pch=20, rep=TRUE, lwd=3)    ## without Delta_L
  plotwitherror(x=Lstar + 0.05, y=s*r$rhoquad, dy=s*r$drhoquad, col="blue", pch=20, rep=TRUE)
  text(x=Lfm, y=s*(r$y + r$dy), labels=c("B48", "B64", "B96"), pos=3, cex=0.8)
  legend("topright", legend=c("data", "linear in L", "quadratic in L",
                              sprintf("L* = %.1f fm: interp. sys = %.2g%s, Delta_L = %.2g%s", Lstar, s*r$dsysinterp, unit, s*r$deltaL, unit),
                              sprintf("P_interp = %.2f, P_FSE = %.2f", r$pullinterp, r$pullFSE)),
         col=c("black", "black", "blue", "red", NA), pch=c(1, NA, NA, 20, NA), lty=c(NA, 1, 1, NA, NA), cex=0.8)
  if(obs == "r") legend("bottomright", legend=sprintf("physical M_Ds/M_Bs = %.5f", RPHYS), col="brown", lty=2, cex=0.8, bg="white")
}

# Continuum limit of one mass for the ensembles ens (coarse -> fine, the first nsp are used) of the data set data:
# all models of contlim_models (AIC average) and the linear fit through the three coarsest spacings, with the
# a^2 samples appended to the bootstrap samples (x errors), as in contlim_modular_*.R.
contlim_one <- function(data, ens, nsp, m, obs) {
  ens <- ens[1:nsp]
  idx <- sapply(ens, function(e) SPACINGINDEX[[e]])
  x <- afmall[idx]^2
  y <- sapply(ens, function(e) data[[e]][[m]]$y[[obs]])
  b <- cbind(sapply(ens, function(e) data[[e]][[m]]$boots[, obs]), afm2boot[, idx])
  check_boot_mean(y, b[, 1:nsp], sprintf("%s %s (%s)", obs, m, paste(ens, collapse=", ")))
  dy <- apply(b[, 1:nsp, drop=FALSE], 2, sd, na.rm=TRUE)
  models <- contlim_models(x)
  linmodel <- linear3_model(x)
  fits <- lapply(models, do_contlim_fit, x=x, y=y, boots=b, nboot=nboot)
  fitlin <- do_contlim_fit(linmodel, x=x, y=y, boots=b, nboot=nboot)
  aic <- contlim_aic_average(fits)
  out <- contlim_results(aic, fits, models, fitlin, linmodel, x=x, y=y, nboot=nboot, seedlabels=c("masses", "cont", obs, m))
  list(ens=ens, x=x, y=y, dy=dy, fits=fits, models=models, fitlin=fitlin, linmodel=linmodel, aic=aic, out=out)
}

# Draws the continuum page of one fit result r: the AIC average (kind "aic") or the linear fit through the three
# coarsest spacings (kind "lin"), with plot_contlim of analysis_helpers.R.
## refline: reference value drawn as a dashed line (the physical value for r, NULL otherwise).
plot_cont <- function(r, kind, main, ylab, refline=NULL) {
  reflabel <- "physical M_Ds/M_Bs"
  if(kind == "aic") return(plot_contlim(x=r$x, y=r$y, dy=r$dy, fits=r$fits, models=r$models, aic=r$aic, main=main, ylab=ylab,
                                        fitlin=r$fitlin, linmodel=r$linmodel, refline=refline, reflabel=reflabel))
  if(r$fitlin$failed) {
    plot.new(); title(main=paste(main, "\nlinear fit failed"))
    return(invisible(NULL))
  }
  ## plot_contlim sets the band opacity to the AIC weight (here 1); a semi-transparent colour keeps the points visible
  lin <- list(weights=1, mean=r$fitlin$t0[1], sd=r$fitlin$se[1], boot=r$fitlin$t[, 1])
  linmodel <- r$linmodel
  linmodel$col <- adjustcolor("blue", alpha.f=0.35)
  plot_contlim(x=r$x, y=r$y, dy=r$dy, fits=list(r$fitlin), models=list(linmodel), aic=lin, main=main, ylab=ylab,
               refline=refline, reflabel=reflabel)
}

# Wide table of a continuum result (one row per mass index): for M_I, M_F and r the value, statistical error, continuum
# systematic, total error, pull and cutoff effect (rows of contlim_results; row 1 = AIC, row 2 = linear).
contlim_table <- function(cl, row) {
  do.call(rbind, lapply(seq_along(masses), function(i) {
    tab <- data.frame(mass=masses[i])
    for(o in OBSALL) {
      r <- cl[[mk[i]]][[o]]$out$rows[row, ]
      tab[[o]] <- r$rho
      tab[[paste0("d", o)]] <- r$drho
      tab[[paste0("dsys_", o)]] <- r$dsys
      tab[[paste0("dtot_", o)]] <- r$dtot
      tab[[paste0("pull_", o)]] <- r$pull
      tab[[paste0("cutoff_", o)]] <- r$cutoff
    }
    tab
  }))
}

# Writes one continuum result (ctoken caic4, caic3 or clin3) of a data set: table and RDS under tag (samples without the
# continuum systematic) and under tag plus cont (with it); the RDS holds the table, the result lists of contlim_results
# per observable and mass, and the samples as array (boot, mass, observable).
save_mass_contlim <- function(cl, folder, ctoken, tag) {
  kind <- if(ctoken == "clin3") "lin" else "aic"
  row <- if(kind == "aic") 1 else 2
  tab <- contlim_table(cl, row)
  for(withsys in c(FALSE, TRUE)) {
    field <- paste0(if(kind == "aic") "res" else "reslin", if(withsys) "sys" else "")
    lists <- lapply(OBSALL, function(o) setNames(lapply(mk, function(m) cl[[m]][[o]]$out[[field]]), mk))
    names(lists) <- OBSALL
    boots <- array(NA_real_, dim=c(nboot, nmass, length(OBSALL)), dimnames=list(NULL, mk, OBSALL))
    for(o in OBSALL) for(m in mk) boots[, m, o] <- lists[[o]][[m]]$boot
    t <- if(withsys) add_errcomp(tag, "cont") else tag
    write.table(tab, mass_contlim_name(folder, ctoken, t, "csv"), row.names=FALSE)
    saveRDS(c(list(table=tab, boots=boots), lists), mass_contlim_name(folder, ctoken, t, "RDS"))
  }
  tab
}

# Writes the masses in GeV per ensemble of a data set (input of the SIC chain): table (ensemble, mass, M_I, dM_I, M_F,
# dM_F, afm) and RDS with the table and the samples per ensemble as array (boot, mass, observable).
save_single <- function(data, folder, tag) {
  tab <- do.call(rbind, lapply(names(data), function(e) do.call(rbind, lapply(seq_along(masses), function(i) {
    d <- data[[e]][[mk[i]]]
    data.frame(ensemble=e, mass=masses[i], M_I=d$y[["M_I"]], dM_I=sd(d$boots[, "M_I"]),
               M_F=d$y[["M_F"]], dM_F=sd(d$boots[, "M_F"]), r=d$y[["r"]], dr=sd(d$boots[, "r"]), afm=afmall[SPACINGINDEX[[e]]])
  }))))
  boots <- lapply(data, function(d) {
    a <- array(NA_real_, dim=c(nboot, nmass, length(OBSALL)), dimnames=list(NULL, mk, OBSALL))
    for(m in mk) a[, m, ] <- d[[m]]$boots[, OBSALL]
    a
  })
  write.table(tab, mass_single_name(folder, tag, "csv"), row.names=FALSE)
  saveRDS(list(table=tab, boots=boots), mass_single_name(folder, tag, "RDS"))
  tab
}

# Summary page of pull factors against the mass index: colour = observable (M_I black, M_F red, r blue), symbol = group
# (variant or step), small horizontal offsets per group; lines at 0, +-1, +-2.
plot_mass_pulls <- function(p, main, ylab="pull") {
  groups <- unique(p$group)
  pchset <- rep(c(20, 1, 2, 5, 0, 6, 3, 4, 8), length.out=length(groups))
  off <- (match(p$group, groups) - (length(groups) + 1)/2) * 0.6/max(length(groups), 1)
  cols <- c(M_I="black", M_F="red", r="blue")
  obsoff <- c(M_I=-0.03, M_F=0.03, r=0)
  plot(x=p$mass + off + unname(obsoff[p$obs]), y=p$pull, col=cols[p$obs], pch=pchset[match(p$group, groups)],
       xlim=range(masses) + c(-0.5, 0.5), ylim=range(-2.5, 2.5, p$pull[is.finite(p$pull)]), xaxt="n",
       xlab="heavy-mass index", ylab=ylab, main=paste(strwrap(main, width=70), collapse="\n"), cex.main=0.9)
  axis(1, at=masses)
  abline(h=c(-2, -1, 0, 1, 2), lty=c(2, 3, 1, 3, 2), col="gray40")
  legend("topright", legend=c(names(cols), groups), col=c(cols, rep("gray30", length(groups))),
         pch=c(rep(15, length(cols)), pchset), cex=0.7, bg="white")
}

## ---------------------------------------------------------------------------
## 1. read a*M and convert to GeV
## ---------------------------------------------------------------------------

lat <- lapply(ENS_ALL, function(ens) setNames(lapply(masses, function(k) read_lattice_masses(ens, k)), mk))
names(lat) <- ENS_ALL
nboots <- unique(unlist(lapply(lat, function(l) sapply(l, function(r) nrow(r$boots)))))
if(length(nboots) != 1L) stop("the Y files have different numbers of bootstrap samples: ", paste(nboots, collapse=", "))
nboot <- nboots
message(sprintf("read a*M_I and a*M_F of %d ensembles x %d masses, %d bootstrap samples each", length(ENS_ALL), nmass, nboot))

## samples of a^2 and a of all four spacings (B, C, D, E), shared by the conversion to GeV and the continuum fits
afm2boot <- afm2_bootsamples(nboot, 4)
aboot <- sqrt(afm2boot)
phys <- lapply(ENS_ALL, function(ens) lapply(lat[[ens]], function(r) to_gev(ens, r$y, r$boots)))
names(phys) <- ENS_ALL

## ---------------------------------------------------------------------------
## 2. finite volume: B48, B64, B96 -> L*
## ---------------------------------------------------------------------------

fv <- list()
fvtab <- NULL
for(m in mk) {
  fv[[m]] <- list()
  for(o in OBSALL) {
    y <- sapply(ENS_B, function(e) lat[[e]][[m]]$y[[o]])
    boots <- sapply(ENS_B, function(e) lat[[e]][[m]]$boots[, o])
    r <- fv_interpolate(y, boots, c(o, m))
    ## Delta_L in GeV (with the central a_B; r: dimensionless) and its noise sample, the same for L*, C80, D96, E112;
    ## the columns M, dM_Lstar, deltaL_GeV of masses_FV.csv are in GeV for the masses and dimensionless for r
    r$deltaL_GeV <- if(ISMASS[[o]]) r$deltaL * hbarc / afmall[1] else r$deltaL
    r$noiseFV <- sysnoise(nboot, r$deltaL_GeV, c("masses", "FV", o, m))
    fv[[m]][[o]] <- r
    s <- if(ISMASS[[o]]) hbarc / afmall[1] else 1
    fvtab <- rbind(fvtab, data.frame(mass=as.integer(sub("m", "", m)), obs=o, Lstar=Lstar,
      aM=r$rholin, daM_stat=r$drholin, aM_quad=r$rhoquad, daM_quad=r$drhoquad,
      pull_interp=r$pullinterp, dsys_interp=r$dsysinterp, daM_Lstar=r$drhoLstar, pullFSE=r$pullFSE, deltaL=r$deltaL,
      M=s*r$rholin, dM_Lstar=s*r$drhoLstar, deltaL_GeV=r$deltaL_GeV,
      aM_B48=y[1], daM_B48=r$dy[1], aM_B64=y[2], daM_B64=r$dy[2], aM_B96=y[3], daM_B96=r$dy[3]))
  }
}
write.table(fvtab, file.path(opt$plotfolder, "masses_FV.csv"), row.names=FALSE)
saveRDS(list(table=fvtab, Lstar=Lstar, Lfm=Lfm, fits=lapply(fv, function(f) lapply(f, function(r) r[c("fitlin", "rhoquad", "pullinterp", "dsysinterp", "pullFSE", "deltaL", "deltaL_GeV")]))),
        file.path(opt$plotfolder, "masses_FV.RDS"))

## B at L* in GeV (interpolation systematic in the samples, no Delta_L)
phys[[ENS_LSTAR]] <- lapply(mk, function(m) {
  y <- sapply(OBSALL, function(o) fv[[m]][[o]]$rholin)
  boots <- sapply(OBSALL, function(o) fv[[m]][[o]]$bootLstar)
  to_gev(ENS_LSTAR, y, boots)
})
names(phys[[ENS_LSTAR]]) <- mk

# Returns the data of one ensemble with Delta_L added to the samples of every mass and observable
# (the same noise sample on every ensemble: fully correlated, as addFV_modular.R with --correlation full).
add_fv <- function(d) {
  for(m in mk) for(o in OBSALL) d[[m]]$boots[, o] <- d[[m]]$boots[, o] + fv[[m]][[o]]$noiseFV
  d
}

## input sets of the continuum limit: B64 (tag stat), B at L* without (stat) and with Delta_L on all ensembles (stat_FV)
sets <- list(
  B64_stat=list(fse=FALSE, tag="stat", data=phys[hlt_ensembles(FALSE)]),
  Lstar_stat=list(fse=TRUE, tag="stat", data=phys[hlt_ensembles(TRUE)]),
  Lstar_stat_FV=list(fse=TRUE, tag="stat_FV", data=lapply(phys[hlt_ensembles(TRUE)], add_fv)))

## masses per ensemble (SIC chain): without --fse all six ensembles, with --fse B at L*, C80, D96, E112
invisible(save_single(phys[ENS_ALL], fse_folder(opt$plotfolder, FALSE), "stat"))
for(s in c("Lstar_stat", "Lstar_stat_FV")) save_single(sets[[s]]$data, fse_folder(opt$plotfolder, TRUE), sets[[s]]$tag)

## ---------------------------------------------------------------------------
## 3. continuum limits
## ---------------------------------------------------------------------------

cl <- list()   ## cl[[set]][[nsp]][[m]][[obs]]
for(s in names(sets)) {
  cl[[s]] <- list()
  for(nsp in NSPLIST) {
    key <- paste0("nsp", nsp)
    cl[[s]][[key]] <- setNames(lapply(mk, function(m) setNames(lapply(OBSALL, function(o)
      contlim_one(sets[[s]]$data, hlt_ensembles(sets[[s]]$fse), nsp, m, o)), OBSALL)), mk)
  }
}

## results: caic4 (and with --aic3 caic3) from the AIC averages, clin3 from the 4-spacing run
VLIST <- c(list(list(ctoken="caic4", nsp="nsp4")), if(opt$aic3) list(list(ctoken="caic3", nsp="nsp3")),
           list(list(ctoken="clin3", nsp="nsp4")))
VARIANTS <- list()
for(s in names(sets)) {
  folder <- fse_folder(opt$plotfolder, sets[[s]]$fse)
  for(v in VLIST) {
    tab <- save_mass_contlim(cl[[s]][[v$nsp]], folder, v$ctoken, sets[[s]]$tag)
    label <- sprintf("%s, B = %s, %s", v$ctoken, if(sets[[s]]$fse) "L*" else "B64", sets[[s]]$tag)
    VARIANTS[[label]] <- list(set=s, nsp=v$nsp, ctoken=v$ctoken, kind=if(v$ctoken == "clin3") "lin" else "aic", table=tab, label=label)
  }
}
## the results asked for (first section of the pdf); all others follow in the appendix
HEADLINE <- c("clin3, B = B64, stat", "caic4, B = L*, stat", "caic4, B = L*, stat_FV")
HEADLINE <- c("caic4, B = L*, stat_FV")
stopifnot(all(HEADLINE %in% names(VARIANTS)))
APPENDIX <- setdiff(names(VARIANTS), HEADLINE)

## ---------------------------------------------------------------------------
## pull tables
## ---------------------------------------------------------------------------

## factor from lattice units to the units of the tables per row of fvtab (hbarc/a_B for the masses, 1 for r)
fvscale <- ifelse(fvtab$obs %in% names(OBS), hbarc/afmall[1], 1)
pulls <- rbind(
  data.frame(step="FV", group="P_FSE", obs=fvtab$obs, mass=fvtab$mass, pull=fvtab$pullFSE, value=fvtab$M,
             dstat=fvtab$dM_Lstar, dsys=fvtab$deltaL_GeV),
  data.frame(step="FV", group="P_interp", obs=fvtab$obs, mass=fvtab$mass, pull=fvtab$pull_interp, value=fvtab$M,
             dstat=fvscale*fvtab$daM_stat, dsys=fvscale*fvtab$dsys_interp),
  do.call(rbind, lapply(VARIANTS, function(v) do.call(rbind, lapply(OBSALL, function(o)
    data.frame(step="cont", group=v$label, obs=o, mass=v$table$mass, pull=v$table[[paste0("pull_", o)]],
               value=v$table[[o]], dstat=v$table[[paste0("d", o)]], dsys=v$table[[paste0("dsys_", o)]]))))))
rownames(pulls) <- NULL
write.table(pulls, file.path(opt$plotfolder, "masses_pulls.csv"), row.names=FALSE)

## ---------------------------------------------------------------------------
## plots: one pdf with all FV interpolations, continuum limits and pull summaries
## ---------------------------------------------------------------------------

nfv <- nmass*length(OBSALL)
nhead <- length(HEADLINE)*nmass*length(OBSALL)
nsummary <- 4
first <- cumsum(c(2, nfv, nhead, nsummary))
pdffile <- file.path(opt$plotfolder, "masses_FV_contlim.pdf")
pdf(pdffile, title="meson masses: finite volume and continuum limit")

## title page with the contents
plot.new()
contents <- c(paste("Meson masses M_I (mH) and M_F (mL) in GeV and their ratio r = M_F/M_I, from Y.bin of momentum folder", opt$momentum),
              "",
              sprintf("p. %d-%d: finite volume B48, B64, B96 -> L* = %.1f fm (per mass: M_I, M_F, r)", first[1], first[2]-1, Lstar),
              sprintf("p. %d-%d: continuum limits asked for, per mass and M_I/M_F/r:", first[2], first[3]-1),
              paste("    ", HEADLINE),
              sprintf("p. %d-%d: summaries: FV pulls, continuum pulls (asked-for and all variants), AIC weights", first[3], first[4]-1),
              sprintf("p. %d-: appendix, other variants (for the --contlim/--fse choices of the integral scripts):", first[4]),
              paste("    ", APPENDIX),
              "",
              "stat_FV: Delta_L added to B(L*), C80, D96, E112 with the same noise sample",
              "pull of a continuum limit: (extrapolation - finest point) / statistical error of the extrapolation")
text(0, seq(0.95, by=-0.045, length.out=length(contents)), contents, adj=c(0, 1), cex=0.7)

## finite volume
for(m in mk) for(o in OBSALL) plot_fv(fv[[m]][[o]], o, as.integer(sub("m", "", m)))

# Draws all continuum pages of the variants vlabels, per mass and observable.
plot_variants <- function(vlabels) {
  for(vl in vlabels) {
    v <- VARIANTS[[vl]]
    for(m in mk) for(o in OBSALL) {
      r <- cl[[v$set]][[v$nsp]][[m]][[o]]
      plot_cont(r, v$kind, main=sprintf("%s %s: %s", o, m, vl), ylab=OBSLABEL[[o]], refline=if(o == "r") RPHYS else NULL)
    }
  }
}
plot_variants(HEADLINE)

## summaries
oldpar <- par(mfrow=c(2, 1), mar=c(4, 4, 3.5, 1))
plot_mass_pulls(pulls[pulls$group == "P_FSE", ], ylab="P_FSE",
                main="finite volume: P_FSE = (M(L*) - M(B96)) / dM(L*)")
plot_mass_pulls(pulls[pulls$group == "P_interp", ], ylab="P_interp",
                main="finite volume: P_interp = (M_lin(L*) - M_quad(L*)) / dM(L*)")
par(oldpar)
plot_mass_pulls(pulls[pulls$step == "cont" & pulls$group %in% HEADLINE, ],
                main="continuum limits asked for: (M(a=0) - M(finest)) / dM(a=0)")
plot_mass_pulls(pulls[pulls$step == "cont", ],
                main="all continuum variants: (M(a=0) - M(finest)) / dM(a=0)")
## AIC weights of the four models of caic4 with B at L* and Delta_L, per mass and observable
wv <- VARIANTS[["caic4, B = L*, stat_FV"]]
weights <- sapply(mk, function(m) sapply(OBSALL, function(o) cl[[wv$set]][[wv$nsp]][[m]][[o]]$aic$weights), simplify="array")
weights <- matrix(weights, nrow=4, dimnames=list(sapply(contlim_models(afmall^2), getElement, name="name"),
                                                 as.vector(outer(OBSALL, mk, paste))))
barplot(weights, col=sapply(contlim_models(afmall^2), getElement, name="col"), las=2, cex.names=0.7, ylab="AIC weight",
        main="AIC weights, caic4 with B at L*, stat_FV", legend.text=TRUE,
        args.legend=list(x="topright", cex=0.7, bg="white"))

## appendix: the other variants
plot_variants(APPENDIX)
invisible(dev.off())

## ---------------------------------------------------------------------------
## printout
## ---------------------------------------------------------------------------

message("wrote tables and ", pdffile)
for(vl in HEADLINE) {
  v <- VARIANTS[[vl]]
  t <- v$table
  message(sprintf("\n%s (error: statistical, total with continuum systematic):", vl))
  for(i in seq_len(nrow(t))) {
    message(sprintf("  m%d  M_I = %.5f(%.0f)(%.0f) GeV   M_F = %.5f(%.0f)(%.0f) GeV   pulls %.2f %.2f", t$mass[i],
                    t$M_I[i], 1e5*t$dM_I[i], 1e5*t$dtot_M_I[i], t$M_F[i], 1e5*t$dM_F[i], 1e5*t$dtot_M_F[i],
                    t$pull_M_I[i], t$pull_M_F[i]))
    message(sprintf("      r = %.5f(%.0f)(%.0f), pull %.2f;   M_F/M_I of the continuum masses = %.5f", t$r[i], 1e5*t$dr[i],
                    1e5*t$dtot_r[i], t$pull_r[i], t$M_F[i]/t$M_I[i]))
  }
}
