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
    help = "base folder where split results are written [default %default]"),
    make_option(c("-p", "--plotfolder"), type = "character", default = "-1",
    help = "folder where combined results (_comb.csv) are stored; -1 uses <folder>/continuum/<momentum> [default %default]"),
    make_option(c("-b", "--bmass"), type = "integer", default = "-1",
    help = "index for bmass [default %default]"),
    make_option(c("-n", "--normnumber"), type = "integer", default = "0",
    help = "index of norm to be analysed [default %default]"),
    make_option(c("--includeall"), action = "store_true", default = TRUE,
                help = "include all six ensembles (default; kept so that existing calls with --includeall still work) [default %default]"),
    make_option(c("--threespacings"), action = "store_false", dest = "includeall", default = TRUE,
                help = "only cB211.07.64, cC211.06.80, cD211.054.96 (old three-spacing selection)")

)
parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
args <- parse_args(parser, positional_arguments = 0)
opt <- args$options
}

if(opt$folder=="-1") {
    opt$folder <- sprintf("~/Documents/heavymesons/data/%s/%s", opt$channel, opt$momentum)
}
if(opt$plotfolder=="-1") {
    opt$plotfolder <- file.path(opt$folder, "continuum", opt$momentum)
}

bmassaddon <- ifelse(opt$bmass==-1, "", sprintf("_bmass_%d", opt$bmass))

if(opt$includeall) {
    ensembles <- c("cB211.07.48", "cB211.07.64", "cB211.07.96", "cC211.06.80", "cD211.054.96", "cE211.044.112")
} else {
    ensembles <- c("cB211.07.64", "cC211.06.80", "cD211.054.96")
}

combfile <- sprintf("%s/rfact_%s_%s%s_ik%d_%s_comb.csv", opt$plotfolder, opt$mode, opt$kernel, bmassaddon, opt$normnumber, opt$momentum)
combined <- read.table(combfile, header=T)
if(length(combined$ieps)==0) combined <- read.table(combfile, header=T, sep=",")
if(length(combined$ieps)==0) stop("cannot read in resultfile ", combfile)
if(!"ensemble" %in% names(combined)) stop("no column 'ensemble' in ", combfile)

## every expected ensemble must be in the combined table and vice versa
if(!setequal(ensembles, unique(combined$ensemble))) {
    stop(sprintf("ensembles in %s (%s) do not match the expected ones (%s); use --includeall for all six",
                 combfile, paste(sort(unique(combined$ensemble)), collapse=", "),
                 paste(sort(ensembles), collapse=", ")), "; use --threespacings for a table with only B64, C80, D96")
}

for(ensemble in ensembles) {
    tmp <- combined[combined$ensemble==ensemble, , drop=FALSE]
    tmp$ensemble <- NULL
    tmp <- tmp[order(tmp$iz, tmp$ieps), ]
    outdir <- sprintf("%s/%s/%s/plots_backcomparison_3_sqrtsum", opt$folder, ensemble, opt$momentum)
    dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
    outfile <- sprintf("%s/rfact_%s_%s%s_ik%d_%s.csv", outdir, opt$mode, opt$kernel, bmassaddon, opt$normnumber, opt$momentum)
    write.table(tmp, outfile, row.names=F, quote=F)
    write(x = paste("##", ensemble), file = outfile, append = T)
    message(sprintf("wrote %s (%d row(s))", outfile, nrow(tmp)))
}
