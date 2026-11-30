#!/usr/bin/env Rscript
#
# For one ensemble, mass index and momentum, read the SEMILEP "sums" results
# for every kernel, every epsilon index and every p value, and
#   * find the first run of K consecutive lines whose "compatible" column
#     (cg/dcg) has |value| < 1, i.e. cg compatible with zero K times in a row,
#     and select the last line of that run (K = --n-compatible, default 1),
#   * plot all found results into one multi-page PDF,
#   * write one CSV for the sigmoid kernel and one for the erf kernel.
#
# Output names carry K as _nc<K>:
#   sums_<ensemble>_<momentum>_m<mass>_<kernel>_nc<K>.csv and sums_<ensemble>_<momentum>_m<mass>_nc<K>.pdf
#
# The files that are read are
#   <base>/<ensemble>/<momentum>/m<massindex>_sigmaphys/eigenspace/
#       results_SEMILEP_<KERNEL>_sigma<epsilon>_center<omega0>_p<p>_sums.dat
#
# <KERNEL> is SIGMOID or ERFC, <epsilon> is looked up in EPSILONS (%.3f) and
# <omega0> (%.3f) is the kernel endpoint mass*(1 - omega) in GeV, with mass the
# heavy mass of the ensemble and mass index converted from MASSES_LAT to GeV. Whatever is not found is reported and skipped.
#
# The data files have no header; their lines are read as the seven columns
#   inorm n sum dsum cg dcg compatible
# in that order.
#
# Before the selected line and the plot are determined, the columns sum,
# dsum, cg and dcg are multiplied by
#   mass^2 * a * omega^p
# where mass = heavy mass in GeV, a = tau/hbarc [1/GeV] is the lattice spacing of the
# ensemble, and omega = theta/10 * omegamax with theta the momentum number
# (th1 -> 1, th9.5 -> 9.5) and omegamax = (1 - rfg^2)/2.
#
# The PDF and the two CSV files go to --out-dir (default: the eigenspace
# directory of the data).
#
# Usage:
#   Rscript first_small_index.R -n cB211.07.64 -m 4 -t th5
#   Rscript first_small_index.R -n cE211.044.112 -m 6 -t 9.5 --out-dir /tmp/out
#   Rscript first_small_index.R -n cB211.07.64 -m 4 -t th5 -k 3

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(hadron))

# ---------------------------------------------------------------------------
# Hard-coded lookup tables (values copied from needed_for_input.csv and
# epsilons.csv so the script does not depend on those files at run time).
# ---------------------------------------------------------------------------

# Heavy-meson masses in lattice units (a*m) per ensemble, mass index 1..6
# (same table as generate_inputs.py); mass [GeV] = a*m * HBARC / TAU[ensemble].
MASSES_LAT <- list(
  "cB211.07.48"   = c(7.997642e-01, 9.193865e-01, 1.060528e+00, 1.226631e+00, 1.419781e+00, 1.643737e+00),
  "cB211.07.64"   = c(7.998923e-01, 9.194624e-01, 1.060703e+00, 1.226269e+00, 1.420945e+00, 1.654570e+00),
  "cB211.07.96"   = c(7.998111e-01, 9.194933e-01, 1.060641e+00, 1.226401e+00, 1.419701e+00, 1.643028e+00),
  "cC211.06.80"   = c(6.841308e-01, 7.883338e-01, 9.121842e-01, 1.058926e+00, 1.231752e+00, 1.434088e+00),
  "cD211.054.96"  = c(5.695631e-01, 6.571283e-01, 7.619809e-01, 8.871329e-01, 1.036526e+00, 1.212742e+00),
  "cE211.044.112" = c(4.896674e-01, 5.657766e-01, 6.572293e-01, 7.670227e-01, 8.984649e-01, 1.055079e+00)
)

# epsilons.csv: kernel -> epsilon, indexed by the "index" column
EPSILONS <- list(
  sigmoid = c(0.01, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.20),
  erf     = c(0.04, 0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.20)
)

# Kernel name used inside the result file names (the input file calls erf ERFC).
KERNEL_TAGS <- c(sigmoid = "SIGMOID", erf = "ERFC")

# p values written by generate_inputs.py (Z_VALUES).
P_VALUES <- c(0, 1, 2)

ENSEMBLES <- c(
  "cB211.07.48", "cB211.07.64", "cB211.07.96",
  "cC211.06.80", "cD211.054.96", "cE211.044.112"
)

MOMENTA <- c("th1", "th2", "th3", "th4", "th5",
             "th6", "th7", "th8", "th9", "th9.5")

BASE_DIR <- "/hiskp4/gross/heavymesons/data/bdecay/btoc_spec_s"

# Lattice spacing tau [fm] per ensemble (needed_for_input.csv).
TAU <- c(
  "cB211.07.48"   = 0.07948,
  "cB211.07.64"   = 0.07948,
  "cB211.07.96"   = 0.07948,
  "cC211.06.80"   = 0.06819,
  "cD211.054.96"  = 0.05685,
  "cE211.044.112" = 0.04892
)

HBARC <- 0.1973269804  # GeV fm
RFG <- 0.36676

# Columns of the sums file, assigned in this order (the file has no header).
COLUMNS <- c("inorm", "n", "sum", "dsum", "cg", "dcg", "compatible")

# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------

option_list <- list(
  make_option(c("-n", "--ensemble"), dest = "ensemble",
              type = "character", default = NULL,
              help = "Ensemble, e.g. cB211.07.64."),
  make_option(c("-m", "--mass-index"), dest = "mass_index",
              type = "integer", default = NULL,
              help = "Mass index (the 'mass' row in needed_for_input.csv)."),
  make_option(c("-t", "--momentum"), dest = "momentum",
              type = "character", default = NULL,
              help = "Momentum, e.g. th5 (a bare number like 5 is also accepted)."),
  make_option("--base-dir", dest = "base_dir",
              type = "character", default = BASE_DIR,
              help = "Root of the data tree [default %default]."),
  make_option(c("-k", "--n-compatible"), dest = "n_compatible",
              type = "integer", default = 1L,
              help = paste("Number of consecutive lines that must have",
                           "abs(compatible) < 1; the last of them is selected",
                           "[default %default].")),
  make_option(c("-o", "--out-dir"), dest = "out_dir",
              type = "character", default = NULL,
              help = paste("Directory for the PDF and CSV files [default:",
                           "the eigenspace directory of the data]."))
)

parser <- OptionParser(
  option_list = option_list,
  description = paste(
    "Read all SEMILEP sums results for one ensemble, mass and momentum and",
    "report the last line of the first run of --n-compatible consecutive lines",
    "whose abs(compatible) is smaller than one."
  )
)

opt <- parse_args(parser)

missing_args <- c(
  ensemble   = "--ensemble/-n",
  mass_index = "--mass-index/-m",
  momentum   = "--momentum/-t"
)
for (name in names(missing_args)) {
  if (is.null(opt[[name]])) {
    print_help(parser)
    stop(sprintf("Missing required option %s", missing_args[[name]]), call. = FALSE)
  }
}
if (is.na(opt$n_compatible) || opt$n_compatible < 1L) {
  stop("--n-compatible/-k must be an integer >= 1", call. = FALSE)
}

# ---------------------------------------------------------------------------
# Resolve the descriptors into an omega0 and a data directory
# ---------------------------------------------------------------------------

# Clean, human-readable number text ("0.01", "0.2", "1.9674").
num_text <- function(x) format(x, trim = TRUE, scientific = FALSE)

ensemble <- trimws(opt$ensemble)
if (!ensemble %in% ENSEMBLES) {
  stop(sprintf(
    "Unknown ensemble '%s'. Valid ensembles: %s.",
    ensemble, paste(ENSEMBLES, collapse = ", ")
  ), call. = FALSE)
}

n_masses <- length(MASSES_LAT[[ensemble]])
if (opt$mass_index < 1L || opt$mass_index > n_masses) {
  stop(sprintf(
    "Unknown mass index %d. Valid indices: 1-%d.",
    opt$mass_index, n_masses
  ), call. = FALSE)
}
# Physical heavy mass [GeV] for this ensemble and mass index.
mass_gev <- MASSES_LAT[[ensemble]][[opt$mass_index]] * HBARC / TAU[[ensemble]]

momentum <- trimws(opt$momentum)
if (!grepl("^th", momentum)) {
  momentum <- paste0("th", momentum)
}
if (!momentum %in% MOMENTA) {
  stop(sprintf(
    "Unknown momentum '%s'. Valid momenta: %s.",
    opt$momentum, paste(MOMENTA, collapse = ", ")
  ), call. = FALSE)
}

theta <- as.numeric(sub("^th", "", momentum))
omega_max <- (1 - RFG^2) / 2
omega <- theta / 10 * omega_max

a_gev <- TAU[[ensemble]] / HBARC

# Kernel endpoint omega0 = mass * (1 - omega) [GeV], as written by generate_inputs.py.
# Rounded to 6 significant digits first, like the value written into the input file,
# so the %.3f label matches the one Semilep puts into the file name.
omega0 <- signif(mass_gev * (1 - omega), 6)
center_text <- sprintf("%.3f", omega0)

data_dir <- file.path(
  opt$base_dir,
  ensemble,
  momentum,
  sprintf("m%d_sigmaphys", opt$mass_index),
  "eigenspace"
)

out_dir <- if (is.null(opt$out_dir)) data_dir else opt$out_dir
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

message(sprintf("ensemble : %s  (tau = %s fm, a = %s 1/GeV)",
                ensemble, num_text(TAU[[ensemble]]),
                format(a_gev, digits = 10)))
message(sprintf("mass     : m%d  (a*m = %s, mass = %s GeV, omega0 = %s GeV, center%s)",
                opt$mass_index, num_text(MASSES_LAT[[ensemble]][[opt$mass_index]]),
                format(mass_gev, digits = 10), format(omega0, digits = 10), center_text))
message(sprintf("momentum : %s  (omega = %s, omegamax = %s)",
                momentum, format(omega, digits = 10),
                format(omega_max, digits = 10)))
message(sprintf("selection: last of the first %d consecutive line(s) with abs(compatible) < 1",
                opt$n_compatible))

# ---------------------------------------------------------------------------
# Read the data file
# ---------------------------------------------------------------------------

# Reads the file into a data frame with the columns
# inorm, n, sum, dsum, cg, dcg, compatible, assigned in that order.
# Lines starting with '#' are skipped and every other line must contain
# exactly seven numbers.
read_sums <- function(path) {
  lines <- readLines(path, warn = FALSE)
  if (length(lines) > 0L) {
    lines[[1L]] <- sub("^\ufeff", "", lines[[1L]])
  }

  lines <- lines[!grepl("^\\s*#", lines)]
  lines <- trimws(lines)
  lines <- lines[nzchar(lines)]
  fields <- strsplit(lines, "[[:space:],]+")
  widths <- lengths(fields)

  if (length(fields) == 0L) {
    stop(sprintf("No data lines in %s.", basename(path)), call. = FALSE)
  }
  if (any(widths != length(COLUMNS))) {
    stop(sprintf(
      "%s must have exactly %d columns (%s), but found line(s) with %s column(s).",
      basename(path), length(COLUMNS), paste(COLUMNS, collapse = ", "),
      paste(sort(unique(widths)), collapse = ", ")
    ), call. = FALSE)
  }

  values <- suppressWarnings(as.numeric(unlist(fields)))
  if (anyNA(values)) {
    bad <- which(is.na(values))[[1L]]
    stop(sprintf(
      "Non-numeric value '%s' in data line %d of %s.",
      unlist(fields)[[bad]], ceiling(bad / length(COLUMNS)), basename(path)
    ), call. = FALSE)
  }

  as.data.frame(
    matrix(values, ncol = length(COLUMNS), byrow = TRUE,
           dimnames = list(NULL, COLUMNS))
  )
}

# Returns the row index i of the last line of the first run of k consecutive lines
# (i-k+1, ..., i) with abs(compatible) < 1, i.e. cg compatible with zero, or NA if none.
nth_consecutive_compatible <- function(data, k) {
  ok <- abs(data$compatible) < 1
  run <- 0L
  for (i in seq_along(ok)) {
    run <- if (isTRUE(ok[[i]])) run + 1L else 0L
    if (run >= k) {
      return(i)
    }
  }
  NA_integer_
}

# ---------------------------------------------------------------------------
# Plot one result
# ---------------------------------------------------------------------------

# All points are drawn, but the y-axis is clipped to the rows up to and
# including the selected one, so far-off values after it stay outside
# the plotting region instead of stretching the axis.
plot_result <- function(item) {
  plot_data <- item$data[seq_len(min(item$first + 5L, nrow(item$data))), ]
  plateau <- item$data[seq_len(item$first), ]
  row <- item$row

  y_range <- range(c(plateau$sum, row$sum - row$dsum, row$sum + row$dsum))
  y_pad <- 0.5 * (y_range[[2L]] - y_range[[1L]])
  if (y_pad == 0) {
    y_pad <- max(abs(y_range), 1) * 0.1
  }

  plotwitherror(
    x = plot_data$n, y = plot_data$sum, dy = plot_data$dsum,
    pch = ifelse(abs(plot_data$compatible) < 1, 0, 1),
    xlab = "N", ylab = "sum C*g",
    ylim = c(y_range[[1L]] - y_pad, y_range[[2L]] + y_pad),
    main = item$title
  )
  abline(h = row$sum)
  abline(h = row$sum + c(-1, 1) * row$dsum, lty = 2)
}

# ---------------------------------------------------------------------------
# Loop over all kernels, epsilon indices and p values
# ---------------------------------------------------------------------------

summary_rows <- setNames(vector("list", length(KERNEL_TAGS)), names(KERNEL_TAGS))
plot_items <- list()
n_missing <- 0L
n_skipped <- 0L

for (kernel in names(KERNEL_TAGS)) {
  kernel_tag <- KERNEL_TAGS[[kernel]]
  epsilons <- EPSILONS[[kernel]]
  rows <- list()


  for (p in P_VALUES) {
    p_text <- sprintf("%.1f", p)
    for (i in seq_along(epsilons)) {
      epsilon <- epsilons[[i]]
      data_file <- file.path(
        data_dir,
        sprintf(
          "results_SEMILEP_%s_sigma%.3f_center%s_p%s_sums.dat",
          kernel_tag, epsilon, center_text, p_text
        )
      )

      if (!file.exists(data_file)) {
        message(sprintf("not found, skipping: %s", data_file))
        n_missing <- n_missing + 1L
        next
      }

      data <- tryCatch(
        read_sums(data_file),
        error = function(e) {
          message(sprintf("cannot read %s: %s", data_file, conditionMessage(e)))
          NULL
        }
      )
      if (is.null(data)) {
        n_skipped <- n_skipped + 1L
        next
      }

      # mass^2 * a * omega^(3-p); eq. 29 from 2504.06063v2 + conversion from physical to lattice units
      # comparison of hlt results in alessandros and Nazarios code indicates the scale factor should be 1
      scale_factor <-  1 ##omega0^2 #* a_gev  #* (omega*omega0*a_gev)^(3-p) #* (omega0*a_gev)^p
      data$sum <- data$sum * scale_factor
      data$dsum <- data$dsum * scale_factor
      data$cg <- data$cg * scale_factor
      data$dcg <- data$dcg * scale_factor

      first <- nth_consecutive_compatible(data, opt$n_compatible)
      if (is.na(first)) {
        message(sprintf(
          "no %d consecutive line(s) with abs(compatible) < 1, skipping: %s",
          opt$n_compatible, data_file
        ))
        n_skipped <- n_skipped + 1L
        next
      }

      row <- data[first, ]

      rows[[length(rows) + 1L]] <- data.frame(
        ensemble = ensemble,
        momentum = momentum,
        mass = opt$mass_index,
        epsilonindex = i - 1L,
        epsilon = epsilon,
        iz = p,
        sum = row$sum,
        dsum = row$dsum,
        stringsAsFactors = FALSE
      )

      plot_items[[length(plot_items) + 1L]] <- list(
        data = data,
        first = first,
        row = row,
        title = sprintf("%s  epsilon = %s  p = %s",
                        kernel_tag, num_text(epsilon), p_text)
      )
    }
  }

  summary_rows[[kernel]] <- if (length(rows) > 0L) {
    do.call(rbind, rows)
  } else {
    data.frame(
      ensemble = character(), momentum = character(), mass = integer(),
      epsilonindex = integer(), epsilon = numeric(), iz = numeric(),
      sum = numeric(), dsum = numeric(),
      stringsAsFactors = FALSE
    )
  }
}

# ---------------------------------------------------------------------------
# Write the summary CSV files and the multi-page PDF
# ---------------------------------------------------------------------------

for (kernel in names(summary_rows)) {
  csv_file <- file.path(out_dir, sprintf("sums_%s_%s_m%s_%s_nc%d.csv", ensemble, momentum, opt$mass_index, kernel, opt$n_compatible))
  write.csv(summary_rows[[kernel]], csv_file,
            row.names = FALSE, quote = FALSE)
  message(sprintf("wrote %s (%d row(s))", csv_file, nrow(summary_rows[[kernel]])))
}

if (length(plot_items) == 0L) {
  message("no results found, no PDF written")
} else {
  pdf_file <- file.path(
    out_dir,
    sprintf("sums_%s_%s_m%d_nc%d.pdf", ensemble, momentum, opt$mass_index, opt$n_compatible)
  )

  pdf(pdf_file, onefile = TRUE)
  for (item in plot_items) {
    plot_result(item)
  }
  invisible(dev.off())

  message(sprintf("wrote %s (%d page(s))", pdf_file, length(plot_items)))
}

if (n_missing > 0L || n_skipped > 0L) {
  message(sprintf(
    "skipped %d missing file(s) and %d unusable file(s)",
    n_missing, n_skipped
  ))
}

invisible(summary_rows)
