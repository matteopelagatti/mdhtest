# Local alternatives in finite samples (SPEC 8.5): Table local-mc and Figure local-mc.
# Y_t = eps_t + (c / sqrt(T)) g(Y_{t-1}, Y_{t-2}), T = 500, 1000 replications, B = 499;
# linear with c = 0, 1.5, 3, 4.5; quadratic, cos4 (oscillating) and product (interaction)
# with c = 1.5, 3, 4.5.
#
#   Rscript 03_sim_local.R [--quick] [--cores=N] [--out=DIR]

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

run_study("local", study_cells("local", cfg), STUDY_BATTERY[["local"]], cfg)
