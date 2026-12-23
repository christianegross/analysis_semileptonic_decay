## common helper functions (analysis_helpers.R, in the same folder as this script); sourced first,
## because it loads hadron from HADRON_LIB before any other package can load another hadron version
scriptfile <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE))
source(file.path(if(length(scriptfile) == 1L) dirname(normalizePath(scriptfile)) else ".", "analysis_helpers.R"))

library("optparse")
library("christianesfunctions")

## sigma -> 0 limit of the continuum results (second step of the CSI chain). Reads for both kernels and all momenta
##   <folder>/<mode>_CSI_contlim_k<kernel>_c<contlim>_m<bmass>_th<theta>_err_<error>.{RDS,csv}
## and writes per method <mode>_CSI_sigma_c<contlim>_s<method>_m<bmass>_err_<tag>.{RDS,csv} (ssigmoid, serf,
## scomb, saic; with -w the tokens get -ext) for tag = -e and -e plus sig, by default to analyse/sigma_CSI next to
## --folder (analyse/contlimit_CSI). Central values come from the continuum-limit tables (csv), samples from the RDS lists.

if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-m", "--mode"), type = "character", default = "DG",
                help = "mode: DG, DM, DM2 [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "folder with the output of contlim_modular_CSI.R [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "folder where plots and tables are stored; -1 uses sigma_CSI next to --folder (<base>/analyse/sigma_CSI) [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-e", "--error"), type = "character", default = "stat",
                help = "error tag of the input: stat followed by any of HLT, FV, cont [default %default]"),
    make_option(c("-w", "--weightlist"), type = "character", default = "-1",
                help = "RDS with the AIC weights to use (as written by a previous run); the method tokens then get -ext [default %default]"),
    make_option(c("-c", "--contlim"), type = "character", default = "aic4",
                help = "continuum limit to use: aic4 (AIC, 4 spacings), aic3 (AIC, 3 spacings), lin3 (linear, 3 coarsest spacings) [default %default]"),
    make_option(c("--fse"), action = "store_true", default = FALSE,
                help = "use the B result at L* (cB211.07.Lstar, finitevolume_modular.R) instead of B64; inputs and outputs of this chain are then in the subfolder Lstar [default %default]")

  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}


errstring <- opt$error
check_errtag(errstring, c("stat", "HLT", "FV", "cont"))
## an error tag with FV (finite-volume error) is only valid together with --fse
check_error_fse(opt$error, opt$fse)
ms <- mode_settings(opt$mode)
modefolder <- ms$modefolder
zmax <- ms$zmax
ctoken <- contlim_token(opt$contlim)

if(opt$folder == "-1") stop("please set --folder")
if(opt$plotfolder=="-1") opt$plotfolder <- sibling_folder(opt$folder, "sigma", "CSI")
## with --fse the continuum-limit results are read from and all results written to the subfolder Lstar
opt$folder <- fse_folder(opt$folder, opt$fse)
opt$plotfolder <- fse_folder(opt$plotfolder, opt$fse)
dir.create(file.path(opt$plotfolder, "fits"), showWarnings=FALSE, recursive=TRUE)

thetas <- THETAS

res <- data.frame(mass=c(), iz=c(), theta=c(), rho=c(), drho=c(), pull=c(), dsys=c(), kernel=c(), weight=c())

externalweights <- opt$weightlist!="-1"
if(!externalweights) weightlist <- list()
if(externalweights) weightlist <- readRDS(opt$weightlist)
## method tokens: s<method>, with -ext for externally given weights
extsuffix <- if(externalweights) "-ext" else ""

# Name of an output file of this script: <mode>_CSI_<step>_c<contlim>[_<stoken>]_m<bmass>[_<extra>]_err_<tag>.<ext>.
outname <- function(step, stoken, tag, ext, folder=opt$plotfolder, extra=NULL) {
  result_name(folder, opt$mode, "CSI", step, c(ctoken, stoken), opt$bmass, tag, ext, extra=extra)
}

# Central values (column rho of the continuum-limit table tab) and bootstrap samples (result list dat) of one kernel,
# matched by the keys iz<iz>sigma<isigma> of contlim_modular_CSI.R; stops if keys are duplicated or differ between table
# and result list. The mean always comes from the table, never from the RDS file.
mean_and_boot <- function(tab, dat, label) {
  keys <- paste0("iz", tab$iz, "sigma", tab$isigma)
  if(anyDuplicated(keys)) stop(label, ": duplicated (iz, isigma) rows in the continuum-limit table")
  boot <- sapply(dat, getElement, name="boot")
  if(!setequal(keys, colnames(boot))) stop(label, ": the keys of the continuum-limit table and of its result list differ")
  list(mean=setNames(tab$rho, keys), boot=boot[, keys, drop=FALSE])
}

## plots and fit files cover all methods: token s-ext with external weights, none otherwise
alltoken <- if(externalweights) "s-ext" else NULL
pdf(outname("sigma", alltoken, errstring, "pdf"), title="")

for(theta in thetas) {
  ## output of contlim_modular_CSI.R for this momentum, both kernels
  inname <- function(kernel, ext) result_name(opt$folder, opt$mode, "CSI", "contlim", c(paste0("k", kernel), ctoken), opt$bmass, errstring, ext,
                                              extra=paste0("th", as.character(theta)))
  tablesigmoid <- read_result(inname("sigmoid", "csv"))
  tableerf <- read_result(inname("erf", "csv"))

  ## central values from the tables, samples from the result lists
  mbsigmoid <- mean_and_boot(tablesigmoid, read_result(inname("sigmoid", "RDS")), sprintf("sigmoid, theta %s", theta))
  meansigmoid <- mbsigmoid$mean
  bootsigmoid <- mbsigmoid$boot
  mberf <- mean_and_boot(tableerf, read_result(inname("erf", "RDS")), sprintf("erf, theta %s", theta))
  meanerf <- mberf$mean
  booterf <- mberf$boot
  check_boot_mean(meansigmoid, bootsigmoid, sprintf("continuum limit sigmoid, theta %s", theta))
  check_boot_mean(meanerf, booterf, sprintf("continuum limit erf, theta %s", theta))

  ## allocate result arrays (iz, theta, boot) per method once the number of bootstrap samples is known
  if(theta == thetas[1]) {
    nboot <- nrow(bootsigmoid)
    boots <- bootssys <- setNames(lapply(SIGMAMETHODS, function(m) array(NA, dim=c(zmax+1, length(thetas), nboot))), SIGMAMETHODS)
  }
  stopifnot(nboot == nrow(bootsigmoid), nboot == nrow(booterf))

  for(iz in 0:zmax) {
    fitfncomb <- make_fitfncomb(iz)
    fitfn <- make_fitfn(iz)

    namessigmoid <- paste0("iz", iz, "sigma", tablesigmoid$isigma[tablesigmoid$iz==iz])
    nameserf <- paste0("iz", iz, "sigma", tableerf$isigma[tableerf$iz==iz])
    ## a duplicated row in a continuum-limit table would enter the fit twice
    if(anyDuplicated(namessigmoid) || anyDuplicated(nameserf)) {
      stop(sprintf("theta %s iz %d: duplicated sigma entries in the continuum-limit table", theta, iz))
    }
    xsigmoid <- tablesigmoid$sigma[tablesigmoid$iz==iz]
    xerf <- tableerf$sigma[tableerf$iz==iz]/2.5

    ## fits through sigma_nlsfit (analysis_helpers.R): a failed fit gives a warning and NA results instead of stopping.
    ## y is passed without the iz<iz>sigma<isigma> names (unname): sigma_results() builds its dsys vector with
    ## c(sigmoid=..., ...) from y, and a named y turns the names into sigmoid.iz0sigma0, ... ("subscript out of bounds")
    fitlabel <- function(k) sprintf("%s theta %s iz %d m%d %s", k, theta, iz, opt$bmass, opt$contlim)
    fitsigmoid <- sigma_nlsfit(fitlabel("sigmoid"), fn=fitfn, par.guess=c(1, 1, 1), y=unname(meansigmoid[namessigmoid]), x=xsigmoid, bsamples=bootsigmoid[, namessigmoid], success.infos = 1:4, na.rm=T)
    fiterf <- sigma_nlsfit(fitlabel("erf"), fn=fitfn, par.guess=c(1, 1, 1), y=unname(meanerf[nameserf]), x=xerf, bsamples=booterf[, nameserf], success.infos = 1:4, na.rm=T)

    maskfn <- c(rep(T, length(namessigmoid)), rep(F, length(nameserf)))
    bscomb <- cbind(bootsigmoid[, namessigmoid], booterf[, nameserf])

    fitcomb <- sigma_nlsfit(fitlabel("comb"), fn=fitfncomb, x=c(xsigmoid, xerf),
                            y=unname(c(meansigmoid[namessigmoid], meanerf[nameserf])), bsamples=bscomb,
                            par.guess=c(1, 1, 1,1, 1),
                            maskfn=maskfn, na.rm=T)

    ## AIC weights (failed fits: 0), or the external ones of a previous run
    weights <- sigma_aic_weights(list(fitsigmoid, fiterf, fitcomb))
    if(!externalweights) weightlist[[paste0("th", theta, "iz", iz)]] <- weights
    if(externalweights) weights <- weightlist[[paste0("th", theta, "iz", iz)]]

    ## AIC average, plot, and pulls/systematics of all four results (analysis_helpers.R)
    aic <- sigma_aic_average(list(fitsigmoid, fiterf, fitcomb), weights)
    plot_sigma_fits(fitsigmoid, fiterf, fitcomb, weights, aic, ylab=modefolder,
                    main=paste("mass", opt$bmass, "theta", as.character(theta), "iz", iz, opt$contlim))
    sr <- sigma_results(fitsigmoid, fiterf, fitcomb, weights, aic)
    res <- rbind(res, data.frame(mass=opt$bmass, iz=iz, theta=theta, sr$rows))

    ## samples per method without and with the sigma systematic (seed labels as before the renaming); no noise for NA dsys
    itheta <- which(theta==thetas)
    for(m in SIGMAMETHODS) {
      boots[[m]][iz+1, itheta, ] <- sr$samples[[m]]
      noise <- if(is.finite(sr$dsys[[m]])) sysnoise(nboot, sr$dsys[[m]], c(opt$mode, "CSI", paste0("m", opt$bmass), paste0("th", theta), paste0("iz", iz), m)) else NA_real_
      bootssys[[m]][iz+1, itheta, ] <- sr$samples[[m]] + noise
    }

    saveRDS(list(fitsigmoid=fitsigmoid, fiterf=fiterf, fitcomb=fitcomb, average=aic$average, averagese=aic$se, weights=weights, dsysaic=aic$dsys),
            outname("sigmafits", alltoken, errstring, "RDS", folder=file.path(opt$plotfolder, "fits"),
                    extra=c(paste0("th", theta), paste0("iz", iz))))

  }

}
## summary page: pull factors of all results (as the P_FSE page of finitevolume_modular.R)
plot_pull_summary(res$pull, res$iz, res$kernel,
                  main=sprintf("%s CSI sigma limit %s m%d %s%s: pull of sigma -> 0 vs smallest sigma", opt$mode, ctoken, opt$bmass, errstring, extsuffix))
dev.off()

## per method s<method>[-ext]: samples and table under the input tag and under the tag plus sig
save_sigma(boots, bootssys, res, function(m, tag, ext) outname("sigma", paste0("s", m, extsuffix), tag, ext), errstring)

if(!externalweights) saveRDS(weightlist, file=outname("sigmaweights", NULL, errstring, "RDS"))
