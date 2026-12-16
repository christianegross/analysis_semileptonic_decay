## common helper functions (analysis_helpers.R, in the same folder as this script); sourced first,
## because it loads hadron from HADRON_LIB before any other package can load another hadron version
scriptfile <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE))
source(file.path(if(length(scriptfile) == 1L) dirname(normalizePath(scriptfile)) else ".", "analysis_helpers.R"))

library("optparse")
library("christianesfunctions")


if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-i", "--inputname"), type = "character", default = "",
                help = "basename of the table of chosen rfacts [default %default]"),
    make_option(c("-b", "--basename"), type = "character", default = "",
                help = "base name for the output pdf [default %default]"),
    make_option(c("-m", "--mode"), type = "character", default = "DG",
                help = "mode: DG, DM, DM2 [default %default]"),
    make_option(c("-k", "--kernel"), type = "character", default = "sigmoid",
                help = "kernel [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "folder with results, .../<ensemble>/<momentum>/m<mass>_sigmaphys [default %default]"),
    make_option(c("-n", "--normnumber"), type = "integer", default = 0,
                help = "index of norm to be analysed [default %default]")
  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}

## sigmoid and erf results must never be mixed: the kernel is checked against the names of the input table
## (rfact_<mode>_<kernel>_...) and of the outputs (<modeprefix>chosen_<kernel>_BJnu_...), so a run with the
## wrong -k, a table of the other kernel or an old untagged chosen_BJnu name stops here
if(!(opt$kernel %in% c("sigmoid", "erf"))) stop("--kernel must be sigmoid or erf, got '", opt$kernel, "'")
if(opt$inputname == "") stop("please set --inputname (table of chosen rfacts)")
if(opt$basename == "") stop("please set --basename (output name <modeprefix>chosen_<kernel>_BJnu_..., written next to the input table)")
if(opt$folder == "-1") stop("please set --folder (.../<ensemble>/<momentum>/m<mass>_sigmaphys)")
if(!grepl(paste0("_", opt$kernel, "_"), basename(opt$inputname), fixed=TRUE)) {
  stop(sprintf("input table %s does not belong to kernel %s (expected '_%s_' in its name)",
               opt$inputname, opt$kernel, opt$kernel))
}
if(!grepl(paste0("chosen_", opt$kernel, "_"), basename(opt$basename), fixed=TRUE)) {
  stop(sprintf("output name %s does not belong to kernel %s (expected 'chosen_%s_' in its name)",
               opt$basename, opt$kernel, opt$kernel))
}


ms <- mode_settings(opt$mode)
modefolder <- ms$modefolder
zmax <- ms$zmax

## the output files of the runs without _multi have a single norm, i.e. three header lines
NHEADER <- 3

STABCOLS <- c("ik", "spectreflag", "lambda_start",
              "lambdalambda_start", "Bnorm", "A0", "AA0_min",
              "AA0_ref", "AA0", "BnormB_ref", "BnormB",
              "C_ref", "C", "rho", "drho_stat", "drho_syst",
              "drho_tot", "resflag")

print(opt$inputname)

chosen <- read.table(opt$inputname, header=T, sep=",")
if(length(chosen$ieps)==0) chosen <- read.table(opt$inputname, header=T, sep=" ")
if(length(chosen$ieps)==0) stop("cannot read in resultfile")

# Builds the name of the HLT output file for one rfact (log10 of A/B), iz and ieps
# in the run without _multi.
hltfile <- function(log10rfact, iz, ieps) {
  sprintf("%s/%s_%.2e/output%s/%s_%d_iset_0_ieps_%d_icomb_0.dat",
          opt$folder, opt$kernel, 10^log10rfact, modefolder, opt$mode, iz, ieps)
}

# Reads one HLT output file and returns the last stability line (spectreflag 1) of the
# analysed norm as a one-row data frame, or NULL if the file or such a line is missing.
read_stability <- function(filename) {
  datastab <- try(read.table(filename, fill=TRUE, skip=NHEADER, col.names=STABCOLS), silent=T)
  if(inherits(datastab, "try-error")) return(NULL)
  datastab <- datastab[datastab$spectreflag==1 & datastab$ik==opt$normnumber, , drop=FALSE]
  if(nrow(datastab) == 0L) return(NULL)
  datastab[nrow(datastab), , drop=FALSE]
}

# Returns ensemble, momentum and mass index taken from the folder path
# .../<ensemble>/<momentum>/m<mass>_sigmaphys (missing parts become "").
folder_tags <- function(folder) {
  parts <- strsplit(folder, "/")[[1]]
  pick <- function(pattern) { x <- parts[grepl(pattern, parts)]; if(length(x) == 0L) "" else x[length(x)] }
  list(ensemble = pick("211"),
       momentum = pick("^th[0-9.]+$"),
       mass     = sub("_sigmaphys$", "", pick("^m[0-9]+_sigmaphys$")))
}

## heavy mass in lattice units: first column of <modefolder>.dat in any run of this kernel
massfiles <- c(sapply(unique(chosen$statrfact[is.finite(chosen$statrfact)]),
                      function(r) sprintf("%s/%s_%.2e/output%s/%s.dat", opt$folder, opt$kernel, 10^r, modefolder, modefolder)),
               Sys.glob(sprintf("%s/%s_*/output%s/%s.dat", opt$folder, opt$kernel, modefolder, modefolder)))
massfiles <- massfiles[file.exists(massfiles)]
if(length(massfiles) == 0L) stop(sprintf("no %s.dat found under %s/%s_*/output%s", modefolder, opt$folder, opt$kernel, modefolder))
mass <- unique(read.table(massfiles[[1]], header=F)$V1)
if(length(mass)>1) stop("more than one mass read from ", massfiles[[1]])

res <- NULL
ressyserr <- NULL
missing <- character()
for (iz in 0:zmax) {
  for(ieps in unique(chosen$ieps)) {
    sel <- chosen$iz==iz & chosen$ieps==ieps
    if(sum(sel) == 0L) next
    if(sum(sel) > 1L) stop(sprintf("more than one chosen line for iz %d ieps %d", iz, ieps))
    rfact <- chosen$statrfact[sel]
    if(!is.finite(rfact)) {
      warning(sprintf("no chosen rfact for iz %d ieps %d, skipped", iz, ieps), call.=FALSE)
      next
    }
    info <- data.frame(rfact=rfact, iz=iz, ieps=ieps, eps=chosen$eps[sel], mass=mass)

    filename <- hltfile(rfact, iz, ieps)
    filenamesyserr <- hltfile(rfact - 1, iz, ieps)
    rowstar <- read_stability(filename)
    rowstarstar <- read_stability(filenamesyserr)
    if(is.null(rowstar)) missing <- c(missing, filename)
    if(is.null(rowstarstar)) missing <- c(missing, filenamesyserr)
    if(!is.null(rowstar) && !is.null(rowstarstar)) {
      res <- rbind(res, cbind(rowstar, info))
      ressyserr <- rbind(ressyserr, cbind(rowstarstar, info))
    }
  }
}

if(length(missing) > 0L) {
  stop(sprintf("%d HLT output file(s) missing or without a stability line for norm %d:\n%s",
               length(missing), opt$normnumber, paste(missing, collapse="\n")), call.=FALSE)
}
if(is.null(res)) stop("no chosen results found")

## res and ressyserr are filled pairwise, so row i refers to the same (iz, ieps) in both
stopifnot(all(res$iz == ressyserr$iz), all(res$ieps == ressyserr$ieps))

## HLT systematic, arXiv:2504.06063 eqs. (90)-(94): compare with A/B ten times smaller,
## pull in units of the statistical error of the chosen point
res$pull <- (res$rho-ressyserr$rho)/res$drho_stat
res$dsys <- abs(res$rho-ressyserr$rho)*erf(abs(res$pull)/sqrt(2))

## seed from ensemble, momentum, mass, mode and kernel, separated by "_" so that no two
## different combinations give the same string; the kernel is needed because sigmoid and erf
## results of the same point are combined in the sigma -> 0 fits
tags <- folder_tags(opt$folder)
ensemble <- if(tags$ensemble == "") "someens" else tags$ensemble
seedstring <- paste(ensemble, tags$momentum, tags$mass, opt$mode, opt$kernel, "s", sep="_")
seed <- string_seed(seedstring)
message(sprintf("seed %d from '%s'", seed, seedstring))
set.seed(seed)


pdf(paste0(opt$basename, ".pdf"), title="")
for(iz in 0:zmax) {
  if(!any(res$iz==iz)) next
  plotwitherror(x=res$eps[res$iz==iz], y=res$rho[res$iz==iz], dy=res$drho_stat[res$iz==iz],
                ylab="rho", xlab="eps/m_H", main=paste("Z", iz))
}
invisible(dev.off())

chosendatafile <- paste0(opt$basename, ifelse(opt$basename==opt$inputname, "_chosen_data", ""), ".csv")
print(chosendatafile)
write.table(res, chosendatafile, row.names=F)

boots <- chosenDGarray(basepath=opt$folder, tablechosen=chosendatafile, kernel=opt$kernel, ik=opt$normnumber)[1, , , ]
saveRDS(boots, file=paste0(opt$basename, "_boots_err_stat.RDS"))
boots_sys <- addsyshltDGarray(boots, chosendatafile)
saveRDS(boots_sys, file=paste0(opt$basename, "_boots_err_stat_HLT.RDS"))
## mean-value tables per error string next to the bootstrap files (read by the analysis scripts via meantable_file);
## the HLT systematic only widens the samples, so both hold the same central values, which the readers check
## against the bootstrap means (check_boot_mean)
write.table(res, paste0(opt$basename, "_stat.csv"), row.names=F)
write.table(res, paste0(opt$basename, "_stat_HLT.csv"), row.names=F)



pdf(paste0(opt$basename, "_kernel.pdf"), title="")
for (iz in 0:zmax) {
  for(ieps in unique(chosen$ieps)) {
    sel <- chosen$iz==iz & chosen$ieps==ieps
    if(sum(sel) != 1L || !is.finite(chosen$statrfact[sel])) next
    rfact <- chosen$statrfact[sel]
    eps <- chosen$eps[sel]
    filename <- hltfile(rfact, iz, ieps)
    data <- try(read.table(filename, fill=TRUE, skip=NHEADER,
                           col.names=c("ik", "spectreflag", "omega",
                                       "kernel", "kernelbar", "kernelbarmkernel", "aM",
                                       paste0("column", 8:18))), silent=T)
    if(inherits(data, "try-error")) next
    data <- data[data$spectreflag == 0 & data$ik == opt$normnumber, , drop=FALSE]
    if(nrow(data) == 0L) next
    plot(NA, xlim=range(data$omega),
         ylim=range(c(0, data$kernel, data$kernelbar)),
         xlab="omega", ylab="kernel",
         main=paste("iz", iz, "ieps", ieps, "eps", eps, "rfact", rfact))
    lines(x=data$omega, y=data$kernel, col="black")
    lines(x=data$omega, y=data$kernelbar, col="red")
    legend(x="topright", col=c("black", "red"),
           lty=c(1, 1), legend=c("kernel", "reconstructed"))
  }
}
invisible(dev.off())
