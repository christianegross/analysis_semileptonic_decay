library("christianesfunctions")
library("optparse")

if (TRUE) {
  # set option list
  option_list <- list(
    make_option(c("-m", "--zmax"), type = "integer", default = 2,
                help = "maximum iz index of the correlator to extract [default %default]"),
    make_option(c("-c", "--icomb"), type = "integer", default = 0,
                help = "icomb index of the correlator to extract [default %default]"),
    make_option(c("-f", "--filename"), type = "character", default = "Y.bin",
                help = "path to the Y.bin input file [default %default]"),
    make_option(c("-o", "--outputfolder"), type = "character", default = "-1",
                help = "folder where the resulting Z file is stored [default %default]"),
    make_option(c("-r", "--resultpath"), type = "character", default = "-1",
                help = "folder where read_in_Y stores its results [default %default]")
  )
  parser <- OptionParser(usage = "%prog [options]", option_list = option_list)
  args <- parse_args(parser, positional_arguments = 0)
  opt <- args$options
}

stopifnot(opt$filename != "-1")
stopifnot(opt$outputfolder != "-1")
stopifnot(opt$resultpath != "-1")
stopifnot(opt$iz <= 2)
if(opt$icomb != 0) stop("only icomb=0 supported at the moment")

myY <- read_in_Y(opt$filename, resultpath = opt$resultpath)[[2]]
ar <- makeYarray(myY)
Zar <- makeZDGarray(ar)

outputfolder <- sub("/$", "", opt$outputfolder)
for(iz in 0:opt$zmax) {
to.write <- file(sprintf("%s/DG_Z%d.bin", outputfolder, iz), "wb")
endian <- .Platform$endian

writeBin(object=as.integer(Zar$tj+1),           con=to.write, endian=endian)
writeBin(object=as.integer(myY$metadata$T),     con=to.write, endian=endian)
writeBin(object=as.integer(Zar$n),              con=to.write, endian=endian)

writeBin(object=as.double(Zar$Zdata[iz+1, opt$icomb+1, , ]),    con=to.write, endian=endian)

close(to.write)
}

# nt Nraw    // times = 0 , 1 , .. , Nraw-1
# int T       // temporal extent of the lattice
# int nconfig // number of configurations/bootstrap samples

# Calling C_n(t) with n = 1,2,...,nconfig
# doubles C_0(0) C_0(1) C_0(2) ... C_0(Nraw-1)
# doubles C_1(0) C_1(1) C_1(2) ... C_1(Nraw-1)
# :         :      :       :           :
# :         :      :       :           :
# doubles C_nconfig(0) C_nconfig(1) ... C_nconfig(Nraw-1)
# */

# $1 inorm 
# $2 N     
# $3 central value of sum(k=1,N) hat[g(k)] * hat[C(k)]
# $4 error of         sum(k=1,N) hat[g(k)] * hat[C(k)]
# $5 central value of hat[g(N)] * hat[C(N)] 
# $6 error of         hat[g(N)] * hat[C(N)] 
# $7 compatibility with zero 
# dat <- read.table("output_test/results_SEMILEP_SIGMOID_sigma0.800_center2.000_p2.0_sums.dat")
# library("hadron")
# plotwitherror(dat$V2, dat$V3, dat$V4, log="y")
# dat <- dat[1:30, ]
# plotwitherror(dat$V2, dat$V3, dat$V4)
# plotwitherror(dat$V2, dat$V3, dat$V4, log="y")

