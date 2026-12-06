# Main Monte Carlo study (SPEC 8.5): the seven martingale difference processes and the
# thirteen alternatives of the paper, T = 100, 300, 1000. One battery per series gives every
# p-value of Tables size-stats, size-tests, power, boot (main processes), seq, em, and of
# Appendix B: size-zero, ablation, seq-size.
#
#   Rscript 01_sim_main.R [--quick] [--cores=N] [--out=DIR]
#
# Replications: 2000 under the null and 1000 under the alternatives (1000 and 500 at
# T = 1000); B = 499. About 15 core-hours on the reference machine; see README.md.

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

run_study("main", study_cells("main", cfg), STUDY_BATTERY[["main"]], cfg)
