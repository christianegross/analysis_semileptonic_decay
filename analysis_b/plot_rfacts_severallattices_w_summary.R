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
    make_option(c("-s", "--summarybase"), type = "character", default = "-1",
                help = "root folder with the sums_<ensemble>_<momentum>_m<mass>_<kernel>.csv summary files; -1 uses --folder [default %default]"),
    make_option("--ncompatible", type = "integer", default = 1,
                help = "number of consecutive lines compatible with zero used in the summary files sums_..._nc<n>.csv (-k/--n-compatible of first_small_index.R) [default %default]"),
    make_option("--bandylim", type = "logical", default = FALSE,
                help = "include the eigenspace sum +/- dsum band in the ylim (TRUE/FALSE) [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
                help = "folder where plots and tables are stored [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
                help = "index for bmass [default %default]"),
    make_option(c("-l", "--lowr"), type = "integer", default = "-2",
                help = "log10 of lowest analysed A/B factor [default %default]"),
    make_option(c("--plotlowr"), type = "integer", default = "3",
                help = "log10 of lowest analysed A/B factor to be shown in plotting [default %default]"),
    make_option(c("-u", "--highr"), type = "integer", default = "6",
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
if(is.na(opt$ncompatible) || opt$ncompatible < 1) stop("--ncompatible must be an integer >= 1")
## _nc<n> only labels outputs that depend on the eigenspace summaries (the PDF);
## the _comb.csv and takensuggestions.txt come from the stability analysis alone.
ncaddon <- sprintf("_nc%d", opt$ncompatible)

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


pdf(sprintf("%s/rfact_%s_%s%s_ik%s_%s%s.pdf", opt$plotfolder, opt$mode, opt$kernel, bmassaddon, opt$normnumber, opt$momentum, ncaddon), title="", height=11.7*1.5*ifelse(opt$includeall, 1.3, 1), width=16.6*ifelse(opt$includeall, 2, 1))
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

## summaries written by first_small_index.R (plot_eigenspace_sums.R), one file per
## ensemble/eigenspace and number of compatible lines (_nc<n> in the file name)
summarybase <- if(opt$summarybase == "-1") opt$folder else opt$summarybase
summary_kernel <- if(tolower(opt$kernel) == "erfc") "erf" else tolower(opt$kernel)

find_summary_file <- function(base, ensemble, momentum, bmass, kernel) {
  dirs <- c(
    file.path(base, ensemble, momentum, sprintf("m%d_sigmaphys", bmass), "eigenspace"),
    file.path(base, ensemble, momentum, sprintf("m%d_sigmaphys", bmass)),
    file.path(base, ensemble, momentum),
    base
  )
  files <- c(
    sprintf("sums_%s_%s_m%d_%s%s.csv", ensemble, momentum, bmass, kernel, ncaddon),
    sprintf("sums_%s%s.csv", kernel, ncaddon)
  )
  candidates <- unlist(lapply(dirs, function(d) file.path(d, files)))
  found <- candidates[file.exists(candidates)]
  if(length(found) == 0L) return(NA_character_)
  found[[1L]]
}

get_summary_row <- function(summary, iz, iepsilon) {
  if(is.null(summary) || nrow(summary) == 0L) return(NULL)
  if(!"iz" %in% names(summary) && "p" %in% names(summary)) names(summary)[names(summary) == "p"] <- "iz"
  if(!"epsilonindex" %in% names(summary) && "ieps" %in% names(summary)) names(summary)[names(summary) == "ieps"] <- "epsilonindex"
  if(!all(c("iz", "epsilonindex") %in% names(summary))) return(NULL)
  izv <- suppressWarnings(as.numeric(summary$iz))
  epsv <- suppressWarnings(as.numeric(summary$epsilonindex))
  sel <- !is.na(izv) & !is.na(epsv) & izv == iz & epsv == iepsilon
  row <- summary[sel, , drop=FALSE]
  if(nrow(row) == 0L) return(NULL)
  row[1L, ]
}

summarylist <- list()
for(ensemble in unique(ensembles)) {
  summaryfile <- find_summary_file(summarybase, ensemble, opt$momentum, opt$bmass, summary_kernel)
  if(!is.na(summaryfile)) {
    summary <- read.csv(summaryfile, stringsAsFactors=FALSE)
    if("ensemble" %in% names(summary)) summary <- summary[summary$ensemble == ensemble, , drop=FALSE]
    if("momentum" %in% names(summary)) summary <- summary[summary$momentum == opt$momentum, , drop=FALSE]
    if("mass" %in% names(summary)) summary <- summary[summary$mass == opt$bmass, , drop=FALSE]
    ## support summaries written before epsilonindex was switched to 0-based
    if(nrow(summary) > 0L && "epsilonindex" %in% names(summary)) {
      epsv <- suppressWarnings(as.numeric(summary$epsilonindex))
      if(all(!is.na(epsv))) {
        summary$epsilonindex <- epsv
        expected_max <- if(summary_kernel == "erf") 8L else 10L
        if(min(epsv) == 1L && max(epsv) == expected_max) summary$epsilonindex <- epsv - 1L
      }
    }
    if("iz" %in% names(summary)) {
      izv <- suppressWarnings(as.numeric(summary$iz))
      if(all(!is.na(izv))) summary$iz <- izv
    }
    if(nrow(summary) == 0L) {
      warning(sprintf("summary file has no rows for %s / %s / m%d / %s: %s",
                      ensemble, opt$momentum, opt$bmass, summary_kernel, summaryfile), call. = FALSE)
    } else {
      message(sprintf("summary for %s: %s (%d row(s))", ensemble, summaryfile, nrow(summary)))
    }
    summarylist[[ensemble]] <- summary
  } else {
    warning(sprintf("no summary file found for %s under %s (searched the eigenspace and nearby directories)",
                    ensemble, summarybase), call. = FALSE)
  }
}

suggestedrfact <- c()
numrfactsuggested <- 0
numrfacttaken <- 0

## opaque gray
pcol <- col2rgb("gray", alpha=TRUE)/255 
pcol[4] <- 0.5
pcol <- rgb(red=pcol[1],green=pcol[2],blue=pcol[3],alpha=pcol[4])

## blue band for sum +/- dsum from first_small_index.R
bandcol <- rgb(red=0, green=0, blue=1, alpha=0.3)

## Draws a horizontal band from ylow to yhigh over the full width of the current plot,
## clamped to the visible region (works with log axes; nothing drawn if fully outside).
draw_band <- function(ylow, yhigh, col) {
  usr <- par("usr")
  x <- if(par("xlog")) 10^usr[1:2] else usr[1:2]
  y <- if(par("ylog")) 10^usr[3:4] else usr[3:4]
  lo <- max(min(ylow, yhigh), y[1])
  hi <- min(max(ylow, yhigh), y[2])
  if(lo < hi) rect(x[1], lo, x[2], hi, col=col, border=NA)
}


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
        
        ## optionally include the summary band (and its central line) in the y-range
        if(opt$bandylim) {
          bandrow <- get_summary_row(summarylist[[ensemble]], iz, iepsilon)
          if(!is.null(bandrow) && is.finite(bandrow$sum) && is.finite(bandrow$dsum)) {
            ylims <- append(ylims, c(bandrow$sum - bandrow$dsum, bandrow$sum + bandrow$dsum))
          }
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
        bandsum <- NA_real_
        xlim_plot <- range(res$AA0_ref[res$resflag==1 & res$rfact <= 10^opt$highr & res$rfact >= 10^(opt$plotlowr-3)])*c(0.99, 1.02)
        
        ## plot additonal norms as grey points in background
        plot(NA, xlab="A/A0", ylab="rho", 
             main=paste(ensemble, opt$channel, opt$ensemble, opt$momentum, opt$mode, "eps", iepsilon, "Z", iz, bmassaddon), 
             log="x", 
             ylim=range(ylims),
             xlim=xlim_plot)
        
        ## band from the first_small_index.R summary: sum +/- dsum
        bandrow <- get_summary_row(summarylist[[ensemble]], iz, iepsilon)
        if(!is.null(bandrow) && is.finite(bandrow$sum) && is.finite(bandrow$dsum)) {
          draw_band(bandrow$sum - bandrow$dsum, bandrow$sum + bandrow$dsum, bandcol)
          bandsum <- bandrow$sum
	# print(bandrow$dsum*50000)
        }
	# print(range(ylims))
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
        
        ## central summary value, drawn last so it cannot be hidden
        if(is.finite(bandsum)) abline(h=bandsum, col="blue", lwd=4)
        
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
          abline(v=(res$AA0_ref)[res$resflag==1][rfactindexsolve], lwd=10, lty=3, col="darkgreen")
          legend(x="topleft", legend=c("selected", "suggested"), col=c("darkgreen", "red"), lty=c(3, 4), lwd=5)
          if(suggestion$foundsuggestion) {
            numrfacttaken <- numrfacttaken + as.integer(rselection$statrfact[rselection$iz==iz & rselection$ieps==iepsilon] == suggestedrfact[length(suggestedrfact)])
            numrfactsuggested <- numrfactsuggested + 1
            
          }
        } else {
          legend(x="topleft", legend=c("suggested"), col=c("red"), lty=c(4), lwd=5)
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
