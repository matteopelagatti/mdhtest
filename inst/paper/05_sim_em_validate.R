# Reproduction of Table 1 of Escanciano and Mayoral (2010) (SPEC 8.5): Table em-valid.
# Seven processes, n = 100, 200, 300 (series of length n + 1), 2000 replications.
#
#   Rscript 05_sim_em_validate.R [--quick] [--cores=N] [--out=DIR]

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

run_study("emv", study_cells("emv", cfg), STUDY_BATTERY[["emv"]], cfg)
