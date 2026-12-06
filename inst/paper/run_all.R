# Runs the scripts 01-09 in order, each in its own R process, passing on the command-line
# options (--quick, --full, --cores=N, --out=DIR). Stops at the first script that fails.
#
#   Rscript run_all.R --quick            the whole pipeline in a few minutes (meaningless numbers)
#   Rscript run_all.R --cores=8          the full run: about 25 core-hours (see README.md)
#
# Every study resumes from its checkpoints, so an interrupted run can be restarted with the same
# command. 09_compare_python.R is run without --check; run it with --check on its own.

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

args <- commandArgs(trailingOnly = TRUE)
args <- setdiff(args, "--check")
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
scripts <- c("01_sim_main.R", "02_sim_heavy.R", "03_sim_local.R", "04_sim_fsize.R",
             "05_sim_em_validate.R", "06_application.R", "07_timing.R", "08_tables.R",
             "09_compare_python.R")
t_all <- proc.time()[["elapsed"]]
for (s in scripts) {
  message(sprintf("\n==== %s  (%s)", s, format(Sys.time(), "%H:%M:%S")))
  t0 <- proc.time()[["elapsed"]]
  status <- system2(rscript, c(shQuote(file.path(PAPER_DIR, s)), args))
  if (!identical(as.integer(status), 0L)) stop(sprintf("%s failed (status %s)", s, status))
  message(sprintf("==== %s done in %.0f s", s, proc.time()[["elapsed"]] - t0))
}
message(sprintf("\nAll scripts done in %.1f min.", (proc.time()[["elapsed"]] - t_all) / 60))
