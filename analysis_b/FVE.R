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
                help = "index for bmass [default %default]")
    
  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}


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


B64 <- readRDS(sprintf("%s/cB211.07.64/%s/%s/chosen_%sBJnu_m%d_%s_ik0_boots_err_%s.RDS", opt$folder, opt$momentum, opt$subfolder, ifelse(opt$kernel=="erf", "erf_", ""), opt$bmass, opt$momentum, opt$error))
nsigma <- dim(B64)[2]
nboot <- dim(B64)[3]

B96 <- readRDS(sprintf("%s/cB211.07.96/%s/%s/chosen_%sBJnu_m%d_%s_ik0_boots_err_%s.RDS", opt$folder, opt$momentum, opt$subfolder, ifelse(opt$kernel=="erf", "erf_", ""), opt$bmass, opt$momentum, opt$error))
stopifnot(nsigma == dim(B96)[2])
stopifnot(nboot == dim(B96)[3])

B48 <- readRDS(sprintf("%s/cB211.07.48/%s/%s/chosen_%sBJnu_m%d_%s_ik0_boots_err_%s.RDS", opt$folder, opt$momentum, opt$subfolder, ifelse(opt$kernel=="erf", "erf_", ""), opt$bmass, opt$momentum, opt$error))
stopifnot(nsigma == dim(B48)[2])
stopifnot(nboot == dim(B48)[3])

B64_table <- read.table(sprintf("%s/cB211.07.64/%s/%s/chosen_%sBJnu_m%d_%s_ik0.csv", opt$folder, opt$momentum, opt$subfolder, ifelse(opt$kernel=="erf", "erf_", ""), opt$bmass, opt$momentum), header=T)
B96_table <- read.table(sprintf("%s/cB211.07.96/%s/%s/chosen_%sBJnu_m%d_%s_ik0.csv", opt$folder, opt$momentum, opt$subfolder, ifelse(opt$kernel=="erf", "erf_", ""), opt$bmass, opt$momentum), header=T)
B48_table <- read.table(sprintf("%s/cB211.07.48/%s/%s/chosen_%sBJnu_m%d_%s_ik0.csv", opt$folder, opt$momentum, opt$subfolder, ifelse(opt$kernel=="erf", "erf_", ""), opt$bmass, opt$momentum), header=T)

Bcont <- array(NA, dim=dim(B64))
Bcontsys <- array(NA, dim=dim(B64))
Bconttable <- data.frame(ik=c(), spectreflag=c(), lambda_start=c(), lambdalambda_start=c(), Bnorm=c(), A0=c(), AA0_min=c(), AA0_ref=c(), AA0=c(), 
                        BnormB_ref=c(), BnormB=c(), C_ref=c(), C=c(), rho=c(), drho_stat=c(), drho_syst=c(), drho_tot=c(), resflag=c(), 
                        rfact=c(), iz=c(), ieps=c(), eps=c(), mass=c(), pull=c(), dsys=c())


fitfn1 <- function(pars, x, boot.r, ...) pars[1] + x*pars[2]
fitfn2 <- function(pars, x, boot.r, ...) pars[1] + x*pars[2] + x*pars[3]


getresultsatx <- function(fit, x, na.rm=T) {
  fitfn <- fit$fn
  boot <- apply(array(fit$t[, 1:length(fit$par.guess)], dim=c(fit$boot.R, length(fit$par.guess))), MARGIN=1, fitfn, x=x)
  list(x=x, y=fitfn(fit$t0[1:length(fit$par.guess)], x), 
             dy=sd(boot, na.rm=na.rm), boot=boot)
}



pdf(sprintf("%s/%s_FVE_%s_m%d_%s_%s_FVE.pdf", opt$plotfolder, opt$mode, opt$kernel, opt$bmass, opt$momentum, opt$error))

afm <- c(0.07957) ## superseeded, from 2206.15084
afm <- c(0.07948, 0.07948, 0.07948) ## from 2411.08852
dafm <- c(1.1, 1.4, 0.9)*1e-4
afmbootsamples <- parametric.bootstrap(1000, afm, dafm, 1234)^2
lengths <- c(48, 64, 96)*afm[1]
for(iz in 0:zmax) {
  for(isigma in 0:(nsigma-1)) {
    
    boots <- array(c(B48[iz+1, isigma+1, ], B64[iz+1, isigma+1, ], B96[iz+1, isigma+1, ]), dim=c(nboot, 3))
    y <- c(B48_table$rho[B48_table$iz==iz & B48_table$ieps==isigma], B64_table$rho[B64_table$iz==iz & B64_table$ieps==isigma], B96_table$rho[B96_table$iz==iz & B96_table$ieps==isigma])
    
    # perform fits and assign AIC weights
    fit1 <- bootstrap.nlsfit(x=lengths, y=y, bsamples=boots, fn=fitfn1, par.guess=c(1, 1), success.infos=1:4)
    fit2 <- bootstrap.nlsfit(x=lengths, y=y, bsamples=boots, fn=fitfn2, par.guess=c(1, 1, 1), success.infos=1:4)
    
reslin <- getresultsatx(fit1, 5.5)
ressquare <- getresutlsatx(fit2, 5.5)

pullinterpolation <- (reslin$y - ressquare$y)/sqrt(reslin$dy^2 + ressquare$dy^2)
systinterpolation <- abs((reslin$y - ressquare$y))*erf(pullinterpolation/sqrt(2))

pullfve <- (reslin$y-B96_table$rho[B96_table$iz==iz & B96_table$ieps==isigma])/sqrt(reslin$dy^2+B96_table$drho_stat[B96_table$iz==iz & B96_table$ieps==isigma]^2)
systfve <- abs((reslin$y-B96_table$rho[B96_table$iz==iz & B96_table$ieps==isigma]))*erf(pullfve/sqrt(2))
    
    plot(fit1, 
         xlab="L[fm]", ylab="", main=paste("Z", iz, "sigma", isigma), 
         plot.range=c(3, 8), xlim=c(3, 8), 
         ylim=range(fit1$y+fit1$dy, fit1$y-fit1$dy, reslin$y, ressquare$y),
         col="black", col.band="black", col.line="black", opacity.band=0.5)
        plot(fit2, rep=T,
         plot.range=c(3, 8),
         yaxt="n", col="blue", col.band="blue", col.line="blue", opacity.band=0.5)
     
     plotwitherror(x=5.5, y=reslin$y, dy=array(c(reslin$sd, systinterpolation), dim=c(1, 2), col="red", pch=2)
    legend("top", legend=c("linear", "square", "interpolation"),
            col=c("black", "blue", "red"), pch=c(1, 1, 2), lty=c(1, 1, NA, NA))
            
    Bconttable <- rbind(Bconttable, data.frame(ik=0, spectreflag=1, lambda_start=NA, lambdalambda_start=NA, Bnorm=NA, A0=NA, AA0_min=NA, AA0_ref=NA, AA0=NA, 
                        BnormB_ref=NA, BnormB=NA, C_ref=NA, C=NA, rho=reslin$y, drho_stat=reslin$dy, drho_syst=systinterpolation, drho_tot=sqrt(reslin$sd^2+systinterpolation^2), resflag=1, 
                        rfact=NA, iz=iz, ieps=isigma, eps=, mass=NA, pullFVE=pullfve, dsysFVE=systfve)
    Bcont[iz+1, isigma+1, ] <- reslin$boot
    Bcontsyst[iz+1, isigma+1, ] <- reslin$boot + rnorm(nboot, 0, systinterpolation)
    
  }
}

saveRDS(object=Bcont, file=sprintf("%s/chosen_%sBJnu_m%d_%s_ik0_boots_err_%s_nofve.RDS", opt$plotfolder, ifelse(opt$kernel=="erf", "erf_", ""), opt$bmass, opt$momentum, opt$error))
saveRDS(object=Bcontsyst, file=sprintf("%s/chosen_%sBJnu_m%d_%s_ik0_boots_err_%s.RDS", opt$plotfolder, ifelse(opt$kernel=="erf", "erf_", ""), opt$bmass, opt$momentum, opt$error))
write.table(Bcontttable, file=sprintf("%s/chosen_%sBJnu_m%d_%s_ik0.csv", opt$plotfolder, ifelse(opt$kernel=="erf", "erf_", ""), opt$bmass, opt$momentum))
