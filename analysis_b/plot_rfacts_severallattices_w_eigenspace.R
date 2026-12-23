library("hadron")
library("optparse")


if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-c", "--channel"), type = "character", default = "cs",
                help = "decay channel [default %default]"),
    make_option(c("-t", "--momentum"), type = "character", default = "th2",
                help = "momentum [default %default]"),
    make_option(c("-m", "--mode"), type = "character", default = "DG",
                help = "mode: DG, DM, DM2 [default %default]"),
    make_option(c("-k", "--kernel"), type = "character", default = "sigmoid",
                help = "kernel [default %default]"),
    make_option(c("-f", "--folder"), type = "character", default = "-1",
                help = "folder with results [default %default]"),
    make_option("--eigenbase", type = "character", default = "-1",
                help = "root folder of the eigenspace results <eigenbase>/<ensemble>/<momentum>/m<mass>_sigmaphys/<eigensubfolder>/results_SEMILEP_*_sums.dat; -1 uses --folder [default %default]"),
    make_option("--eigensubfolder", type = "character", default = "eigenspace/correlator1",
                help = "subfolder of m<mass>_sigmaphys with the eigenspace results [default %default]"),
    make_option("--eigenylim", type = "logical", default = FALSE,
                help = "include the eigenspace points inside the plotted A/A0 range in the ylim (TRUE/FALSE) [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "folder where plots and tables are stored [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-l", "--lowr"), type = "integer", default = "-2",
                help = "log10 of lowest analysed A/B factor [default %default]"),
    make_option(c("--plotlowr"), type = "integer", default = "3",
                help = "log10 of lowest analysed A/B factor to be shown in plotting [default %default]"),
    make_option(c("-u", "--highr"), type = "integer", default = "7",
                help = "log10 of highest analysed A/B factor [default %default]"),
    make_option(c("-n", "--normnumber"), type = "integer", default = "0",
                help = "index of norm to be analysed [default %default]"),
    make_option(c("--drawhorizontal"), action = "store_true", default = FALSE,
                help = "if true, draws horizontal lines for each endpoint [default %default]"),
    make_option(c("--epsmax"), type = "integer", default = 40,
                help = "index of highest smearing parameter to be considered [default %default]"),
    make_option(c("--numsuggest"), type = "integer", default = 2,
                help = "suggest the point with highest A/A0 that is compatible with the numsuggest points with smaller A/A0 [default %default]"),
    make_option(c("--compareerror"), type = "character", default = "sum",
                help = "Give the mode with which to calculate the compatibility matrix [default %default]"),
    make_option(c("--includeall"), action = "store_true", default = FALSE,
                help = "if true, include all lattices, else only B64, C80, D96 [default %default]")
    
  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}

determinesuggested <- function(res) {
  
  ## calculate suggested A/B fact
  ## select point that agrees with the next numsuggest smaller points at the level of the points with lower A/A0
  ## rfact ascends -> we have to consider the vector in reverse, higher rfact means higher A/A0
  respoints <- (res$rho)[res$resflag==1]
  drespoints <- (res$drho_stat)[res$resflag==1]
  
  if(opt$compareerror=="lower")   mat <- t(t(outer(respoints, respoints, '-'))/drespoints)
  if(opt$compareerror=="sqrtsum") mat <- t(t(outer(respoints, respoints, '-'))/outer(drespoints, drespoints, function(x, y) sqrt(x^2+y^2)))
  if(opt$compareerror=="sum")     mat <- t(t(outer(respoints, respoints, '-'))/outer(drespoints, drespoints, '+'))
  mat <- abs(mat)
  #~             print(mat)
  mat <- abs(mat) < 1
  #~             print(mat)
  foundsuggestion <- FALSE
  rfactindex <- opt$highr - opt$lowr + 2
  #~             print(rfactindex)
  while(!foundsuggestion & rfactindex > (opt$numsuggest+1)) {
    rfactindex <- rfactindex - 1
    foundsuggestion <- all(mat[rfactindex, (rfactindex - 1):(rfactindex - opt$numsuggest)])
  }
  return(list(foundsuggestion=foundsuggestion, rfactindex=rfactindex))
}



if(opt$folder=="-1") {
  opt$folder <- sprintf("~/Documents/heavymesons/data/%s/%s", opt$channel, opt$momentum)
}
if(opt$plotfolder=="-1") {
  opt$plotfolder <- opt$folder
}


stopifnot(opt$highr > opt$lowr)

if(!(opt$compareerror %in% c("sum", "sqrtsum", "lower"))) stop("invalid mode for building the compatibility matrix given!")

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

rfacts <- 10^(opt$lowr:opt$highr)

bmassaddon <- ifelse(opt$bmass==-1, "", sprintf("_bmass_%d", opt$bmass))


pdf(sprintf("%s/rfact_%s_%s%s_ik%s_%s.pdf", opt$plotfolder, opt$mode, opt$kernel, bmassaddon, opt$normnumber, opt$momentum), title="", height=11.7*1.5*ifelse(opt$includeall, 1.3, 1), width=16.6*ifelse(opt$includeall, 2, 1))
par(mai=c(0.38, 0.38, 0.01, 0.01), mgp=c(0.8, 0.8,0))

if(opt$includeall) {
    ensembles <- c("cB211.07.48", "cB211.07.64", "cB211.07.96", "cB211.07.64", "cC211.06.80", "cD211.054.96", "cE211.044.112")
    par(mfcol=c(4, 2))
}
if(!opt$includeall) {
    ensembles <- c("cB211.07.64", "cC211.06.80", "cD211.054.96")
    par(mfrow=c(length(ensembles), 1))
}
rselectionlist <- list()

for(ensemble in unique(ensembles)) {
  filenamerfacts <- sprintf("%s/%s/%s/plots_backcomparison_3_sqrtsum/rfact_%s_%s%s_ik%d_%s.csv", opt$folder, ensemble, opt$momentum, opt$mode, opt$kernel, bmassaddon, opt$normnumber, opt$momentum)
  resultsselected <- file.exists(filenamerfacts)
  if(resultsselected)  {
    rselection <- read.table(filenamerfacts, header=T, sep=",")
    if(length(rselection$ieps)==0) rselection <- read.table(filenamerfacts, header=T, sep=" ")
    if(length(rselection$ieps)==0) stop("cannot read in resultfile")
    rselectionlist[[ensemble]] <- rselection
    opt$epsmax <- min(opt$epsmax, max(rselection$ieps))
  }
}

## eigenspace results, read directly from the .dat files of the eigenspace code (no output of
## first_small_index.R is used). Each file has nine columns per line:
##   1 inorm, 2 N, 3/4 sum_{k=1..N} g(k) C(k) and its error, 5/6 g(N) C(N) and its error,
##   7 compatibility with zero, 8 sqrt(A[g_N]/A[0]) w.r.t. the reference norm (inorm = 0),
##   9 sqrt(A[g_N]/A[0]) w.r.t. the norm inorm
## Plotted: column 3 +- column 4 against the square of column 8, A[g_N]/A[0] (no x-error), rows with
## inorm = --normnumber; each point is an open blue circle on a transparent blue box spanning +- the error, with a y error bar.
eigenbase <- if(opt$eigenbase == "-1") opt$folder else opt$eigenbase
eigen_kernel <- if(tolower(opt$kernel) == "erfc") "erf" else tolower(opt$kernel)
EIGEN_COLUMNS <- c("inorm", "N", "sum", "dsum", "term", "dterm", "compatible", "sqrtAA0_ref", "sqrtAA0")
## smearing widths per kernel, indexed by ieps + 1 (epsilons.csv, as in first_small_index.R)
EIGEN_EPSILONS <- list(
  sigmoid = c(0.01, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.20),
  erf     = c(0.04, 0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.20)
)
## kernel name used in the eigenspace file names
EIGEN_KERNELTAGS <- c(sigmoid = "SIGMOID", erf = "ERFC")
if(!eigen_kernel %in% names(EIGEN_KERNELTAGS)) warning(sprintf("no eigenspace results for kernel %s", opt$kernel), call. = FALSE)

# Reads the eigenspace result of one ensemble, Z (= p) and smearing index ieps from
# <base>/<ensemble>/<momentum>/m<mass>_sigmaphys/<--eigensubfolder>/results_SEMILEP_<KERNEL>_sigma<eps>_center*_p<iz>_sums.dat
# and returns the finite rows of norm inorm (positive column 8, for the log axis), or NULL with a message.
read_eigenspace <- function(base, ensemble, momentum, bmass, kernel, iz, iepsilon, inorm) {
  epsilons <- EIGEN_EPSILONS[[kernel]]
  if(is.null(epsilons) || iepsilon + 1 > length(epsilons)) return(NULL)
  dir <- file.path(base, ensemble, momentum, sprintf("m%d_sigmaphys", bmass), opt$eigensubfolder)
  pattern <- sprintf("results_SEMILEP_%s_sigma%.3f_center*_p%.1f_sums.dat",
                     EIGEN_KERNELTAGS[[kernel]], epsilons[iepsilon + 1], iz)
  files <- Sys.glob(file.path(dir, pattern))
  if(length(files) == 0L) {
    message(sprintf("no eigenspace result %s", file.path(dir, pattern)))
    return(NULL)
  }
  if(length(files) > 1L) {
    warning(sprintf("several eigenspace results (different centers) match %s, none used:\n%s",
                    file.path(dir, pattern), paste(files, collapse = "\n")), call. = FALSE)
    return(NULL)
  }
  dat <- try(read.table(files, comment.char = "#"), silent = TRUE)
  if(inherits(dat, "try-error") || ncol(dat) != length(EIGEN_COLUMNS)) {
    warning(sprintf("cannot read %s as %d columns, not used", files, length(EIGEN_COLUMNS)), call. = FALSE)
    return(NULL)
  }
  names(dat) <- EIGEN_COLUMNS
  dat <- dat[dat$inorm == inorm & is.finite(dat$sum) & is.finite(dat$dsum) &
             is.finite(dat$sqrtAA0_ref) & dat$sqrtAA0_ref > 0, , drop = FALSE]
  if(nrow(dat) == 0L) {
    message(sprintf("no usable rows with inorm %d in %s", inorm, files))
    return(NULL)
  }
  dat
}

# Draws eigenspace results at x with central values y and errors dy: a transparent blue box from y-dy to y+dy,
# boxwidth points (1/72 inch) wide on the page whatever the x-axis, a blue y error bar with caps over the same
# range, and a large open blue circle at (x, y).
draw_eigenspace <- function(x, y, dy, boxwidth=16, col="blue") {
  usr <- par("usr")
  ## half the box width in axis units (log10 units on a log axis)
  halfx <- 0.5*boxwidth/72 * (usr[2] - usr[1])/par("pin")[1]
  shift <- function(v, d) if(par("xlog")) 10^(log10(v) + d) else v + d
  rect(shift(x, -halfx), y - dy, shift(x, halfx), y + dy, col=adjustcolor(col, alpha.f=0.3), border=NA)
  ok <- dy > 0
  if(any(ok)) arrows(x[ok], y[ok] - dy[ok], x[ok], y[ok] + dy[ok], angle=90, code=3, length=0.05, col=col, lwd=2)
  points(x, y, pch=1, cex=2.5, lwd=2, col=col)
}

# Key of one result (Z and smearing index) in the per-ensemble list of eigenspace results.
eigenkey <- function(iz, iepsilon) sprintf("iz%d_ieps%d", iz, iepsilon)

## all eigenspace results, read once per ensemble before plotting and stored per ensemble:
## eigenall[[ensemble]][[eigenkey(iz, iepsilon)]] (missing entries are NULL)
eigenall <- list()
for(ensemble in unique(ensembles)) {
  eigens <- list()
  for(iz in 0:zmax) {
    for(iepsilon in 0:min(opt$epsmax, 40)) {
      eig <- read_eigenspace(eigenbase, ensemble, opt$momentum, opt$bmass, eigen_kernel, iz, iepsilon, opt$normnumber)
      if(!is.null(eig)) eigens[[eigenkey(iz, iepsilon)]] <- eig
    }
  }
  eigenall[[ensemble]] <- eigens
  message(sprintf("eigenspace results for %s: %d (Z, smearing) combination(s)", ensemble, length(eigens)))
}

suggestedrfact <- c()
numrfactsuggested <- 0
numrfacttaken <- 0

## opaque gray
pcol <- col2rgb("gray", alpha=TRUE)/255 
pcol[4] <- 0.5
pcol <- rgb(red=pcol[1],green=pcol[2],blue=pcol[3],alpha=pcol[4])



for(iz in 0:zmax) {
  for(iepsilon in 0:min(opt$epsmax, 40)) {
#~       print(iepsilon)
#  for(iz in 0) {
#    for(iepsilon in 0) {
    reslist <- list()
    addreslist <- list()
    suggestionlist <- list()
    ylims <- c()
    for(ensemble in unique(ensembles)) {
#~         print(ensemble)
      res <- data.frame(ik=c(), spectreflag=c(), lambda_start=c(), lambdalambda_start=c(), Bnorm=c(), A0=c(), AA0_min=c(), AA0_ref=c(), AA0=c(), BnormB_ref=c(), BnormB=c(), C_ref=c(), C=c(), rho=c(), drho_stat=c(), drho_syst=c(), drho_tot=c(), resflag=c(), rfact=c())
      rselection <- rselectionlist[[ensemble]]
      additionalres <- data.frame(ik=c(), spectreflag=c(), lambda_start=c(), lambdalambda_start=c(), Bnorm=c(), A0=c(), AA0_min=c(), AA0_ref=c(), AA0=c(), BnormB_ref=c(), BnormB=c(), C_ref=c(), C=c(), rho=c(), drho_stat=c(), drho_syst=c(), drho_tot=c(), resflag=c())
      
      for(rfact in rfacts) {
        filename <- sprintf("%s/%s/%s/m%d_sigmaphys/%s_%.2e_multi/output%s/%s_%d_iset_0_ieps_%d_icomb_0.dat", opt$folder, ensemble, opt$momentum, opt$bmass, opt$kernel, rfact, modefolder, opt$mode, iz, iepsilon)
        datastab <- try(read.table(filename, fill=TRUE, skip=9,
                                   col.names=c("ik", "spectreflag", "lambda_start",
                                               "lambdalambda_start", "Bnorm", "A0", "AA0_min",
                                               "AA0_ref", "AA0", "BnormB_ref", "BnormB",
                                               "C_ref", "C", "rho", "drho_stat", "drho_syst",
                                               "drho_tot", "resflag")), silent=T)

## faster with remote access, but slower on local files
        # datastab <- try(data.table::fread(cmd = sprintf("grep -E '^[[:space:]]*[-0-9]' %s", shQuote(filename)),
        #               header = FALSE, fill = TRUE,
        #               col.names = c("ik", "spectreflag", "lambda_start",
        #                             "lambdalambda_start", "Bnorm", "A0", "AA0_min",
        #                             "AA0_ref", "AA0", "BnormB_ref", "BnormB",
        #                             "C_ref", "C", "rho", "drho_stat", "drho_syst",
        #                             "drho_tot", "resflag")), silent = TRUE)
        
        
        if(!inherits(datastab, "try-error")) {
          datastabaa0 <- datastab[datastab$spectreflag==1 & datastab$ik==opt$norm, ]
          additionalres <- rbind(additionalres, datastab[datastab$spectreflag==1 & datastab$ik!=opt$norm, ])
          datastabaa0$rfact <- rfact
          res <- rbind(res, datastabaa0)
#~           print(filename)
        
        }
      }
      if(length(res$AA0_ref) > 1) {
        suggestion <- determinesuggested(res)
        
        if(resultsselected){
          rfactindexsolve <- rselection$statrfact[rselection$iz==iz & rselection$ieps==iepsilon] - opt$lowr + 1
        }
        
        if(suggestion$foundsuggestion) masklim <- res$resflag==1 & res$rfact>=max(10^opt$plotlowr, min(rfacts[max(1, suggestion$rfactindex-3)], rfacts[max(1, rfactindexsolve-1)])) & res$rfact<=min(10^opt$highr, ifelse(suggestion$rfactindex > length(rfacts)-3, 10^opt$highr, rfacts[suggestion$rfactindex+3]))
        if(!suggestion$foundsuggestion) masklim <- res$resflag==1 & res$rfact>=10^opt$plotlowr & res$rfact<=10^opt$highr
        if(!suggestion$foundsuggestion & resultsselected) masklim <- res$resflag==1 & res$rfact>=max(10^opt$plotlowr, rfacts[max(1, rfactindexsolve-1)]) & res$rfact<=10^opt$highr
        additionalres <- additionalres[order(additionalres$AA0_ref), ]
        reslist[[ensemble]] <- res
        addreslist[[ensemble]] <- additionalres
        suggestionlist[[ensemble]] <- suggestion
        ylims <- append(ylims, range(res$rho[masklim] - 1.1*res$drho_stat[masklim], res$rho[masklim] + 1.1*res$drho_stat[masklim]))
        
        ## eigenspace points of this ensemble; optionally those inside the plotted A/A0 range enter the y-range
        eig <- eigenall[[ensemble]][[eigenkey(iz, iepsilon)]]
        if(opt$eigenylim && !is.null(eig)) {
          xr <- range(res$AA0_ref[res$resflag==1 & res$rfact <= 10^opt$highr & res$rfact >= 10^(opt$plotlowr-3)])*c(0.99, 1.02)
          inx <- eig$sqrtAA0_ref^2 >= xr[1] & eig$sqrtAA0_ref^2 <= xr[2]
          if(any(inx)) ylims <- append(ylims, range(eig$sum[inx] - eig$dsum[inx], eig$sum[inx] + eig$dsum[inx]))
        }
      }
    }
    
    if(opt$includeall)  {
      plot.new()
      text(0.5, 0.8, labels=paste(opt$channel, opt$ensemble, opt$momentum, opt$mode, "eps", iepsilon, "Z", iz, bmassaddon), cex=3)
      text(0.5, 0.5, labels=sprintf("    B64 \nB48 C80 \nB64 D96 \nB96 E112"), cex=3)
    }
    for(ensemble in ensembles) {
      res <- reslist[[ensemble]]
      additionalres <- addreslist[[ensemble]]
      suggestion <- suggestionlist[[ensemble]]
      rselection <- rselectionlist[[ensemble]]
      
      if(length(res$AA0_ref) > 1) {
        
#~         print(ensemble)
        xlim_plot <- range(res$AA0_ref[res$resflag==1 & res$rfact <= 10^opt$highr & res$rfact >= 10^(opt$plotlowr-3)])*c(0.99, 1.02)
        
        ## plot additonal norms as grey points in background
        plot(NA, xlab="A/A0", ylab="rho", 
             main=paste(ensemble, opt$channel, opt$ensemble, opt$momentum, opt$mode, "eps", iepsilon, "Z", iz, bmassaddon), 
             log="x", 
             ylim=range(ylims),
             xlim=xlim_plot)
        
        ## eigenspace results of this ensemble: sum_{k<=N} g(k) C(k) (col. 3 +- col. 4) against
        ## A[g_N]/A[0] (square of col. 8); drawn before the HLT points so that these lie on top
        eig <- eigenall[[ensemble]][[eigenkey(iz, iepsilon)]]
        if(!is.null(eig)) draw_eigenspace(x=eig$sqrtAA0_ref^2, y=eig$sum, dy=eig$dsum)
        for(ik in unique(additionalres$ik)) {
          polygon(x=c(additionalres$AA0_ref[additionalres$resflag==0 & additionalres$ik==ik], 
                      rev(additionalres$AA0_ref[additionalres$resflag==0 & additionalres$ik==ik])),
                  y=c(additionalres$rho[additionalres$resflag==0 & additionalres$ik==ik]+additionalres$drho_stat[additionalres$resflag==0 & additionalres$ik==ik], 
                      rev(additionalres$rho[additionalres$resflag==0 & additionalres$ik==ik]-additionalres$drho_stat[additionalres$resflag==0 & additionalres$ik==ik])), col=pcol, lty=0, lwd=0.001, border=pcol)
        }
        
        plotwitherror(x=res$AA0_ref[res$resflag==0], y=res$rho[res$resflag==0], dy=res$drho_stat[res$resflag==0], 
                      col=log10(res$rfact[res$resflag==0])+5, rep=T)
        grid()
        abline(v=outer(1:9, 10^((opt$lowr-1):(opt$highr+2))), col = "lightgray", lty = "dotted")
        abline(v=(res$AA0_ref)[res$resflag==1], col=log10(res$rfact[res$resflag==1])+5)
        abline(h=(res$rho)[res$resflag==1] + (res$drho_stat)[res$resflag==1], col=log10(res$rfact[res$resflag==1])+5, lty=4)
        abline(h=(res$rho)[res$resflag==1] - (res$drho_stat)[res$resflag==1], col=log10(res$rfact[res$resflag==1])+5, lty=4)
        
        legend(x="topright", legend=sprintf("%.2e", rfacts), col=log10(rfacts)+5, pch=c(21), pt.bg=log10(rfacts)+5)
        
        if(!suggestion$foundsuggestion) {
          print(paste(ensemble, opt$momentum, opt$bmass, "iz", iz, "ieps", iepsilon, "no point can be suggested!"))
          suggestedrfact <- append(suggestedrfact, NA)
        }
        if(suggestion$foundsuggestion) {
          abline(v=(res$AA0_ref)[res$resflag==1][suggestion$rfactindex], col="red", lwd=5, lty=4)
          suggestedrfact <- append(suggestedrfact, log10(rfacts[suggestion$rfactindex]))
        }
        
        if(resultsselected){
          rfactindexsolve <- rselection$statrfact[rselection$iz==iz & rselection$ieps==iepsilon] - opt$lowr + 1
          abline(v=(res$AA0_ref)[res$resflag==1 & res$rfact==rfacts[rfactindexsolve]], lwd=10, lty=3, col="darkgreen")
          ## thinner and longer line samples than in the plot: with lwd 5 the dotted/dash-dotted pattern only shows its first
          ## dash in the short legend segment, which then sits left of the eigenspace circle drawn at the segment centre
          legend(x="topleft", legend=c("selected", "suggested", "eigenspace"), col=c("darkgreen", "red", "blue"),
                 lty=c(3, 4, NA), lwd=c(2.5, 2.5, 2), pch=c(NA, NA, 1), pt.cex=c(1, 1, 1.6), seg.len=3.5)
          if(suggestion$foundsuggestion) {
            numrfacttaken <- numrfacttaken + as.integer(rselection$statrfact[rselection$iz==iz & rselection$ieps==iepsilon] == suggestedrfact[length(suggestedrfact)])
            numrfactsuggested <- numrfactsuggested + 1
            
          }
        } else {
          legend(x="topleft", legend=c("suggested", "eigenspace"), col=c("red", "blue"), lty=c(4, NA), lwd=c(2.5, 2),
                 pch=c(NA, 1), pt.cex=c(1, 1.6), seg.len=3.5)
        }
      }
    }
#~     par(mfrow=c(1, 1))
#~ dev.off()
#~ stop()
  }
}



if(numrfactsuggested!=0) {
  print(paste("took", numrfacttaken/numrfactsuggested, "of the suggested points"))
  cat(paste("took", numrfacttaken/numrfactsuggested, "of the suggested points", opt$mode, opt$kernel, bmassaddon, opt$normnumber, opt$momentum, "\n"), file=sprintf("%s/takensuggestions.txt", opt$plotfolder), append=T)
}


for(ensemble in unique(ensembles)) {
  rselectionlist[[ensemble]]$ensemble <- ensemble
}
# combined <- rbind(rselectionlist[[1]], rselectionlist[[2]], rselectionlist[[3]])
# if(opt$includeall) combined <- rbind(combined, rselectionlist[[4]], rselectionlist[[5]], rselectionlist[[6]])
combined <- do.call(rbind, rselectionlist)
combined <- combined[order(combined$iz, combined$ieps, combined$ensemble), ]
write.table(x=combined, sprintf("%s/rfact_%s_%s%s_ik%d_%s_comb.csv", opt$plotfolder, opt$mode, opt$kernel, bmassaddon, opt$normnumber, opt$momentum), row.names=F, quote=F)
