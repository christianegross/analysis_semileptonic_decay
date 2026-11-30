library("hadron")

library("optparse")


if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-t", "--momentum"), type = "character", default = "th2",
                help = "momentum [default %default]"),
    make_option(c("-m", "--mode"), type = "character", default = "DG",
                help = "mode: DG, DM, DM2 [default %default]"),
    make_option(c("-k", "--kernel"), type = "character", default = "sigmoid",
                help = "kernel [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "folder with results [default %default]"),
    make_option(c("-s", "--subfolder"), type = "character", default = "-1",
                help = "subfolder after ensemble with results [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "folder where plots and tables are stored [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-e", "--error"), type = "character", default = "stat",
                help = "errors included in data [default %default]"),
    make_option(c("-n", "--nspacings"), type = "integer", default = 3,
                help = "number of lattice spacings: 3 (B64, C80, D96) or 4 (+ E112) [default %default]")

  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}
stopifnot(opt$nspacings %in% c(3, 4))
nspacings <- opt$nspacings

erf <- function(x) 2 * pnorm(x * sqrt(2)) - 1

if(opt$mode=="DG") {
  modefolder <- "DGammaDq2"
  zmax <- 2
} else if(opt$mode=="DM") {
  modefolder <- "DMDq2"
  zmax <- 3
} else if(opt$mode=="DM2") {
  modefolder <- "DM2Dq2"
  zmax <- 4
}

## ---------------------------------------------------------------------------
## continuum-limit helpers, identical in contlim_modular_CSI.R, _SCI.R and _SIC.R
## ---------------------------------------------------------------------------

hbarc <- 0.1973269804
## lattice spacings from 2411.08852, ordered coarse -> fine (B, C, D, E)
afmall  <- c(0.07948, 0.06819, 0.05685, 0.04892)
dafmall <- c(1.1, 1.4, 0.9, 1.1)*1e-4

# Linear, constant and quadratic fit functions in x = a^2,
# the quadratic one is c0 + c2*a^2 + c4*a^4.
fitfnlin <- function(pars, x, boot.r, ...) pars[1] + x*pars[2]
fitfncon <- function(pars, x, boot.r, ...) pars[1] + x*0
fitfnsq  <- function(pars, x, boot.r, ...) pars[1] + x*pars[2] + x^2*pars[3]

# Returns the continuum-extrapolation models entering the AIC average for 3 or 4 lattice spacings,
# each with fit function, start values, mask (coarse -> fine) and plot colour.
contlim_models <- function(nspacings) {
  if(nspacings == 4) {
    return(list(
      list(name="quadratic (B,C,D,E)", fn=fitfnsq,  par.guess=c(1, 1, 1), mask=c(T, T, T, T), col="black"),
      list(name="linear (B,C,D,E)",    fn=fitfnlin, par.guess=c(1, 1),    mask=c(T, T, T, T), col="blue"),
      list(name="linear (C,D,E)",      fn=fitfnlin, par.guess=c(1, 1),    mask=c(F, T, T, T), col="darkgreen"),
      list(name="constant (D,E)",      fn=fitfncon, par.guess=c(1),       mask=c(F, F, T, T), col="orange")))
  }
  return(list(
    list(name="linear (B,C,D)", fn=fitfnlin, par.guess=c(1, 1), mask=c(T, T, T), col="black"),
    list(name="constant (C,D)", fn=fitfncon, par.guess=c(1),    mask=c(F, T, T), col="blue")))
}

# Model for the separately stored "linear" result: linear in a^2 through the three coarsest
# spacings (B, C, D), identical to the old three-spacing linear fit.
linear3_model <- function(nspacings) {
  list(name="linear (B,C,D)", fn=fitfnlin, par.guess=c(1, 1), mask=c(T, T, T, rep(F, nspacings-3)), col="black")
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

# Bundles the AIC result and the separate three-coarsest linear fit into the result lists and
# table rows; pull/cutoff refer to the finest point used by the respective extrapolation.
contlim_results <- function(aic, fits, models, fitlin, linmodel, y, nboot, seedlabels) {
  yfinest <- y[length(y)]
  pull <- (aic$mean - yfinest)/aic$sd
  cutoff <- (aic$mean - yfinest)/aic$mean
  res <- list(mean=aic$mean, sd=aic$sd, boot=aic$boot, pull=0, cutoff=cutoff, dsys=0, dtot=aic$sd,
              weights=aic$weights, models=sapply(models, getElement, name="name"))
  ressys <- res
  ressys$boot <- aic$boot + sysnoise(nboot, aic$dsys, seedlabels)
  ressys$pull <- pull
  ressys$dsys <- aic$dsys
  ressys$dtot <- aic$dtot

  ylinfinest <- y[max(which(linmodel$mask))]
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

ensembles <- c("cB211.07.64", "cC211.06.80", "cD211.054.96", "cE211.044.112")[1:nspacings]
afm <- afmall[1:nspacings]
dafm <- dafmall[1:nspacings]
kernelstring <- ifelse(opt$kernel=="erf", "erf_", "")
modeprefix <- ifelse(opt$mode=="DG", "", paste0("_", opt$mode))  ## same convention as sigma_modular_SCI.R
nsptag <- paste0("nsp", nspacings)  ## number of lattice spacings, part of all output file names

## input tables come from the HLT step and keep its column names eps (= sigma/M) and ieps (= isigma)
## read bootstrap samples (iz, isigma, boot) and mean-value tables, ordered coarse -> fine
data <- lapply(ensembles, function(ens) readRDS(sprintf("%s/%s/%s/%s/%schosen_%sBJnu_m%d_%s_ik0_boots_err_%s.RDS", opt$folder, ens, opt$momentum, opt$subfolder, modeprefix, kernelstring, opt$bmass, opt$momentum, opt$error)))
tables <- lapply(ensembles, function(ens) read.table(sprintf("%s/%s/%s/%s/%schosen_%sBJnu_m%d_%s_ik0.csv", opt$folder, ens, opt$momentum, opt$subfolder, modeprefix, kernelstring, opt$bmass, opt$momentum), header=T))
nsigma <- dim(data[[1]])[2]
nboot <- dim(data[[1]])[3]
for(d in data) {
  stopifnot(nsigma == dim(d)[2])
  stopifnot(nboot == dim(d)[3])
}

reslist <- list()
reslistlinear <- list()
reslistsys <- list()
reslistlinearsys <- list()
restable <- data.frame(iz=c(), isigma=c(), sigma=c(), rho=c(), drho=c(), dsys=c(), dtot=c(), pull=c(), cutoff=c(), extrapolation=c())

pdf(sprintf("%s/%s_CSI_contlimit_%s_m%d_%s_%s_%s_cont.pdf", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, opt$momentum, opt$error, nsptag))

afmbootsamples <- parametric.bootstrap(nboot, afm, dafm, 1234)^2
models <- contlim_models(nspacings)
linmodel <- linear3_model(nspacings)
for(iz in 0:zmax) {
  for(isigma in 0:(nsigma-1)) {
    sigmas <- sapply(tables, function(tab) tab$eps[tab$iz==iz & tab$ieps==isigma] * tab$mass[tab$iz==iz & tab$ieps==isigma]) / afm * hbarc
    stopifnot(sd(sigmas) < 0.01*mean(sigmas))
    sigma <- mean(sigmas)
    boots <- array(c(sapply(data, function(d) d[iz+1, isigma+1, ]), afmbootsamples), dim=c(nboot, 2*nspacings))
    y <- sapply(tables, function(tab) tab$rho[tab$iz==iz & tab$ieps==isigma])
    dy <- apply(boots[, 1:nspacings], 2, sd, na.rm=TRUE)

    ## fits entering the AIC average and the separate three-coarsest linear fit
    fits <- lapply(models, do_contlim_fit, x=afm^2, y=y, boots=boots, nboot=nboot)
    fitlin <- do_contlim_fit(linmodel, x=afm^2, y=y, boots=boots, nboot=nboot)
    aic <- contlim_aic_average(fits)

    plot_contlim(x=afm^2, y=y, dy=dy, fits=fits, models=models, aic=aic, main=paste("Z", iz, "sigma", isigma), ylab=modefolder)

    out <- contlim_results(aic, fits, models, fitlin, linmodel, y, nboot,
                           seedlabels=c(opt$mode, "CSI", opt$kernel, paste0("m", opt$bmass), opt$momentum, paste0("iz", iz), paste0("isigma", isigma)))
    key <- paste0("iz", iz, "sigma", isigma)
    reslist[[key]] <- c(out$res, iz=iz, isigma=isigma)
    reslistsys[[key]] <- c(out$ressys, iz=iz, isigma=isigma)
    reslistlinear[[key]] <- c(out$reslin, iz=iz, isigma=isigma)
    reslistlinearsys[[key]] <- c(out$reslinsys, iz=iz, isigma=isigma)
    restable <- rbind(restable, data.frame(iz=iz, isigma=isigma, sigma=sigma, out$rows))
  }
}
dev.off()

outname <- function(suffix) sprintf("%s/%s_CSI_contlimit_%s_m%d_%s_%s_%s_%s", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, opt$momentum, opt$error, nsptag, suffix)
saveRDS(object=reslist, file=outname("AIC.RDS"))
saveRDS(object=reslistlinear, file=outname("linear.RDS"))
saveRDS(object=reslistsys, file=outname("cont_AIC.RDS"))
saveRDS(object=reslistlinearsys, file=outname("cont_linear.RDS"))
write.table(restable, file=outname("cont.csv"))
