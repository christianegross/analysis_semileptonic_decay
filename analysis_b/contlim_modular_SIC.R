library("hadron")

library("optparse")


if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-m", "--mode"), type = "character", default = "DG",
                help = "mode: DG, DM, DM2 [default %default]"),
    make_option(c("-k", "--kernel"), type = "character", default = "aic",
                help = "kernel [default %default]"),
    make_option(c("-i", "--integraltype"), type = "character", default = "averagewithsyserr",
                help = "type of integral [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "folder with results [default %default]"),
    make_option(c("-s", "--subfolder"), type = "character", default = "analyse/tables",
                help = "subfolder with results after ensemble specification [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "folder where plots and tables are stored [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-e", "--error"), type = "character", default = "stat",
                help = "errors included in data [default %default]"),
    make_option(c("-n", "--nlattice"), type = "integer", default = 3,
                help = "number of lattice spacings: 3 or 4 [default %default]")

  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}

stopifnot(opt$nlattice %in% c(3, 4))
nlat <- opt$nlattice

errstring <- opt$error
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

integraltypes <- c("spline", "trapezoidal", "simpson", "average", "averagewithsyserr")
stopifnot(opt$integraltype %in% integraltypes)

## the results for integraltypes spline, trapezoid and simpson are stored together, so have to be extracted differently
additionalint <- opt$integraltype %in% c("spline", "trapezoidal", "simpson")
if(additionalint & grepl("int", errstring)) stop("there can be no systematic error for one integral type")

labels <- c("B64", "C80", "D96", "E112")
afm_all <- c(0.07948, 0.06819, 0.05685, 0.04892) ## from 2411.08852
dafm_all <- c(1.1, 1.4, 0.9, 1.1)*1e-4
use <- seq_len(nlat)
afm <- afm_all[use]
dafm <- dafm_all[use]

dat <- vector("list", nlat)
tabs <- vector("list", nlat)
if(additionalint) {
  for(i in use) {
    dat[[i]] <- readRDS(sprintf("%s/%s/%s/%s_SIC_integral_%s_m%d_%s_all.RDS", opt$folder, labels[i], opt$subfolder, opt$mode, opt$kernel, opt$bmass, errstring))[which(opt$integraltype==integraltypes),,]
    stopifnot(dim(dat[[i]])[2] == dim(dat[[1]])[2])
  }
} else {
  for(i in use) {
    dat[[i]] <- readRDS(sprintf("%s/%s/%s/%s_SIC_integral_%s_m%d_%s.RDS", opt$folder, labels[i], opt$subfolder, opt$mode, opt$kernel, opt$bmass, errstring))
    stopifnot(dim(dat[[i]])[2] == dim(dat[[1]])[2])
  }
}
nboot <- dim(dat[[1]])[2]
if(nboot != 1000) warning(sprintf("nboot is %d, not 1000; using nboot from data", nboot))
afmbootsamples <- parametric.bootstrap(nboot, afm, dafm, 1234)^2

## table with mean values only has type average with stat and sys error, no separate line for sys.
tableintegral <- opt$integraltype
if(opt$integraltype=="averagewithsyserr") tableintegral <- "average"

if(file.exists(sprintf("%s/%s/%s/%s_SIC_integral_%s_m%d_%s.csv", opt$folder, labels[1], opt$subfolder, opt$mode, opt$kernel, opt$bmass, errstring))) {
  tabsuffix <- ""
} else if(file.exists(sprintf("%s/%s/%s/%s_SIC_integral_%s_m%d_%s_int.csv", opt$folder, labels[1], opt$subfolder, opt$mode, opt$kernel, opt$bmass, errstring))) {
  tabsuffix <- "_int"
} else stop("results table cannot be read")
for(i in use) {
  tabs[[i]] <- read.table(sprintf("%s/%s/%s/%s_SIC_integral_%s_m%d_%s%s.csv", opt$folder, labels[i], opt$subfolder, opt$mode, opt$kernel, opt$bmass, errstring, tabsuffix), header=T)
  tabs[[i]] <- tabs[[i]][tabs[[i]]$type==tableintegral, ]
}

reslistlinear <- list()
reslistlinearsys <- list()
reslistaic3 <- list()
reslistaic3sys <- list()
if(nlat == 4) {
  reslistaic4 <- list()
  reslistaic4sys <- list()
}
restable <- data.frame(iz=c(), rho=c(), drho=c(), dsys=c(), dtot=c(), pull=c(), cutoff=c(), extrapolation=c())

fitfnlin <- function(pars, x, boot.r, ...) pars[1] + x*pars[2]
fitfncon <- function(pars, x, boot.r, ...) pars[1] + x*0
fitfnsq <- function(pars, x, boot.r, ...) pars[1] + x*pars[2] + x^2*pars[3]

fit_subset <- function(x, y, boots, nlat, idx, fn, guess) {
  cols <- c(idx, nlat + idx)
  bootstrap.nlsfit(x=x[idx], y=y[idx], bsamples=boots[, cols, drop=FALSE],
                   fn=fn, par.guess=guess, success.infos=1:4)
}

aic_average <- function(fits, N) {
  ok <- !sapply(fits, function(f) inherits(f, "try-error"))
  fits <- fits[ok]
  if(length(fits) == 0) stop("all fits in AIC set failed")
  chis <- sapply(fits, function(f) f$chisqr)
  k <- sapply(fits, function(f) length(f$par.guess))
  aic <- chis + 2*k - N
  weights <- exp(-0.5*(aic - min(aic)))
  weights <- weights/sum(weights)
  t0 <- sapply(fits, function(f) f$t0[1])
  se <- sapply(fits, function(f) f$se[1])
  average <- sum(t0*weights)
  allboot <- do.call(cbind, lapply(fits, function(f) f$t[, 1]))
  averageboot <- as.numeric(allboot %*% weights)
  averagese <- sd(averageboot, na.rm=TRUE)
  dtot <- sqrt(sum(se^2*weights) + sum((t0-average)^2*weights))
  dsys <- sqrt(max(dtot^2-averagese^2, 0))
  list(mean=average, sd=averagese, boot=averageboot, dsys=dsys, dtot=dtot,
       weights=weights, fits=fits, t0=t0, se=se)
}

mk_res_linear <- function(fit, y, finest, iz) {
  t0 <- fit$t0[1]
  se <- fit$se[1]
  pull <- (t0-y[finest])/se
  dsys <- abs(t0-y[finest])*erf(abs(pull)/sqrt(2))
  list(mean=t0, sd=se, boot=fit$t[, 1], pull=pull,
       cutoff=(t0-y[finest])/t0, dsys=dsys,
       dtot=sqrt(se^2+dsys^2), iz=iz,
       slope=fit$t0[2], dslope=fit$se[2], fit=fit)
}

mk_res_aic <- function(avg, y, finest, iz) {
  pull <- (avg$mean-y[finest])/avg$sd
  list(mean=avg$mean, sd=avg$sd, boot=avg$boot, pull=pull,
       cutoff=(avg$mean-y[finest])/avg$mean, dsys=avg$dsys,
       dtot=avg$dtot, iz=iz, weights=avg$weights, fits=avg$fits)
}

add_sys <- function(res) {
  res$boot <- res$boot + rnorm(nboot, 0, res$dsys)
  res
}

pdf(sprintf("%s/%s_SIC_contlimit_%s_%s_m%d_%s.pdf", opt$plotfolder, opt$mode, opt$kernel, opt$integraltype, opt$bmass, errstring))

for(iz in 0:(zmax+1)) {
  
  y <- sapply(use, function(i) tabs[[i]]$int[tabs[[i]]$iz==iz])
  stopifnot(length(y) == nlat)
  boots <- cbind(do.call(cbind, lapply(dat, function(d) d[iz+1, ])), afmbootsamples)
  
  idx_lin3 <- 1:3
  idx_c3 <- 2:3
  fit_lin3 <- fit_subset(afm^2, y, boots, nlat, idx_lin3, fitfnlin, c(1, 1))
  fit_c3 <- try(fit_subset(afm^2, y, boots, nlat, idx_c3, fitfncon, c(1)), silent=TRUE)
  avg3 <- aic_average(list(fit_lin3, fit_c3), 3)
  
  res_lin3 <- mk_res_linear(fit_lin3, y, 3, iz)
  res_aic3 <- mk_res_aic(avg3, y, 3, iz)
  res_lin3_sys <- add_sys(res_lin3)
  res_aic3_sys <- add_sys(res_aic3)
  
  key <- paste0("iz", iz)
  reslistlinear[[key]] <- res_lin3
  reslistlinearsys[[key]] <- res_lin3_sys
  reslistaic3[[key]] <- res_aic3
  reslistaic3sys[[key]] <- res_aic3_sys
  
  restable <- rbind(restable, data.frame(iz=iz,
                                         rho=res_lin3$mean, drho=res_lin3$sd,
                                         dsys=res_lin3$dsys, dtot=res_lin3$dtot,
                                         pull=res_lin3$pull, cutoff=res_lin3$cutoff,
                                         extrapolation="linear"))
  restable <- rbind(restable, data.frame(iz=iz,
                                         rho=res_aic3$mean, drho=res_aic3$sd,
                                         dsys=res_aic3$dsys, dtot=res_aic3$dtot,
                                         pull=res_aic3$pull, cutoff=res_aic3$cutoff,
                                         extrapolation="aic3"))
  
  if(nlat == 4) {
    idx_all <- 1:4
    idx_lin43 <- 2:4
    idx_c4 <- 3:4
    fit_q4 <- fit_subset(afm^2, y, boots, nlat, idx_all, fitfnsq, c(1, 1, 1))
    fit_lin4 <- fit_subset(afm^2, y, boots, nlat, idx_all, fitfnlin, c(1, 1))
    fit_lin43 <- fit_subset(afm^2, y, boots, nlat, idx_lin43, fitfnlin, c(1, 1))
    fit_c4 <- try(fit_subset(afm^2, y, boots, nlat, idx_c4, fitfncon, c(1)), silent=TRUE)
    avg4 <- aic_average(list(fit_q4, fit_lin4, fit_lin43, fit_c4), 4)
    res_aic4 <- mk_res_aic(avg4, y, 4, iz)
    res_aic4_sys <- add_sys(res_aic4)
    reslistaic4[[key]] <- res_aic4
    reslistaic4sys[[key]] <- res_aic4_sys
    restable <- rbind(restable, data.frame(iz=iz,
                                           rho=res_aic4$mean, drho=res_aic4$sd,
                                           dsys=res_aic4$dsys, dtot=res_aic4$dtot,
                                           pull=res_aic4$pull, cutoff=res_aic4$cutoff,
                                           extrapolation="aic4"))
    histboot <- avg4$boot
  } else {
    histboot <- avg3$boot
  }
  
  layout.matrix <- matrix(c(1, 2, 2, 2), nrow = 1, ncol = 4)
  layout(mat = layout.matrix, heights = 1, widths = 1)
  mai <- par("mai")
  par(mai=c(mai[1], mai[2], mai[3], 0))
  myhist <- hist(histboot, plot = FALSE, breaks=50)
  nbars <- length(myhist$counts)
  midbreaks <- (myhist$breaks[2:(nbars+1)] + myhist$breaks[1:nbars]) / 2
  plot(x=myhist$counts, y=midbreaks,
       xlim=c(max(myhist$counts), min(myhist$counts)), type="l",
       xaxt="n", xlab="", ylab="rho")
  par(mai=c(mai[1], 0, mai[3], mai[2]))
  plot(fit_lin3,
       xlab="a^2[fm^2]", ylab="", main=paste("Z", iz),
       plot.range=c(0, max(afm^2)), xlim=c(0, max(afm^2)),
       ylim=range(c(y, myhist$breaks, fit_lin3$t0[1] + c(-1, 1)*fit_lin3$se[1])),
       yaxt="n", col="black", col.band="black", col.line="black", opacity.band=1)
  if(nlat == 4) {
    plot(fit_q4, rep=T,
         plot.range=c(0, max(afm^2)), xlim=c(0, max(afm^2)),
         yaxt="n", col="blue", col.band="blue", col.line="blue", opacity.band=1)
  }
  plotwitherror(x=0, y=res_aic3$mean, dy=res_aic3$sd, col="red", pch=21, rep=T)
  if(nlat == 4) plotwitherror(x=0.0002, y=res_aic4$mean, dy=res_aic4$sd, col="darkgreen", pch=21, rep=T)
  plotwitherror(x=0.0004, y=res_lin3$mean, dy=res_lin3$sd, col="magenta", pch=21, rep=T)
  legend("top", legend=c("linear (3 coarsest)", ifelse(nlat==4, "AIC4", "AIC3"), "result"),
         col=c("black", ifelse(nlat==4, "darkgreen", "red"), "magenta"), pch=c(1, 21, 21), lty=c(1, NA, NA))
  axis(side=4)
  par(mai=mai)
}

saveRDS(object=reslistlinear, file=sprintf("%s/%s_SIC_contlimit_%s_%s_m%d_%s_linear.RDS", opt$plotfolder, opt$mode, opt$kernel, opt$integraltype, opt$bmass, errstring))
saveRDS(object=reslistlinearsys, file=sprintf("%s/%s_SIC_contlimit_%s_%s_m%d_%s_cont_linear.RDS", opt$plotfolder, opt$mode, opt$kernel, opt$integraltype, opt$bmass, errstring))
saveRDS(object=reslistaic3, file=sprintf("%s/%s_SIC_contlimit_%s_%s_m%d_%s_AIC3.RDS", opt$plotfolder, opt$mode, opt$kernel, opt$integraltype, opt$bmass, errstring))
saveRDS(object=reslistaic3sys, file=sprintf("%s/%s_SIC_contlimit_%s_%s_m%d_%s_cont_AIC3.RDS", opt$plotfolder, opt$mode, opt$kernel, opt$integraltype, opt$bmass, errstring))
if(nlat == 4) {
  saveRDS(object=reslistaic4, file=sprintf("%s/%s_SIC_contlimit_%s_%s_m%d_%s_AIC4.RDS", opt$plotfolder, opt$mode, opt$kernel, opt$integraltype, opt$bmass, errstring))
  saveRDS(object=reslistaic4sys, file=sprintf("%s/%s_SIC_contlimit_%s_%s_m%d_%s_cont_AIC4.RDS", opt$plotfolder, opt$mode, opt$kernel, opt$integraltype, opt$bmass, errstring))
}
write.table(restable, file=sprintf("%s/%s_SIC_contlimit_%s_%s_m%d_%s_cont.csv", opt$plotfolder, opt$mode, opt$kernel, opt$integraltype, opt$bmass, errstring))
