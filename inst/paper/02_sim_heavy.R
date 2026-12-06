# Heavy-tail study (SPEC 8.5): Table heavy and the AR-ARCH and MOM-SV rows of Table boot.
# Fifteen processes (five martingale difference sequences, ten alternatives), T = 300, 1000,
# 2000 replications, B = 499.
#
#   Rscript 02_sim_heavy.R [--quick] [--cores=N] [--out=DIR]

# Folder of this script (works with Rscript, source() and from the working directory).
PAPER_DIR <- local({
  f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(f)) return(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1]), fixed = TRUE))))
  for (i in rev(seq_len(sys.nframe()))) {
    of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of)))
  }
  if (file.exists("00_setup.R")) return(normalizePath("."))
  stop("Run this script from its folder (inst/paper) or with Rscript.")
})
source(file.path(PAPER_DIR, "00_setup.R"))

run_study("heavy", study_cells("heavy", cfg), STUDY_BATTERY[["heavy"]], cfg)
