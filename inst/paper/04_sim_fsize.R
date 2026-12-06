# Tests with tabulated critical values in long series (SPEC 8.5): Table fsize.
# The seven martingale difference processes, T = 1000, 5000, 25000, 2000 replications; and
# the asymptotic size of the F test (column "infinity"), from the eigenvalues of
# sigma^-2 Q^-1 Omega estimated on 40 paths of 250 000 observations of each process.
#
#   Rscript 04_sim_fsize.R [--quick] [--cores=N] [--out=DIR]
#
# Quick mode: 10 replications and 4 paths of 25 000 observations.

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

run_study("fsize", study_cells("fsize", cfg), STUDY_BATTERY[["fsize"]], cfg)

# ---- asymptotic size, one task per process (seeded like the runner's tasks)
fsize_task <- function(p, cfg) {
  f <- file.path(cfg$out, "raw", "fsize_asymptotic", paste0(p, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  t0 <- proc.time()[["elapsed"]]
  set.seed(task_seed(cfg$seed, "fsize_asymptotic", p, 0, NA, 1), kind = "L'Ecuyer-CMRG",
           normal.kind = "Inversion")
  r <- fsize_asymptotic(NULL_DGPS[[p]], chunk = if (cfg$quick) 25000 else 250000,
                        chunks = if (cfg$quick) 4 else 40, ndraw = if (cfg$quick) 1e5 else 4e5)
  r <- cbind(dgp = p, r)
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(cfg$out, "logs"), recursive = TRUE, showWarnings = FALSE)
  saveRDS(r, f)
  cat(sprintf("%s  fsize_asymptotic %s  %.1f s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), p,
              proc.time()[["elapsed"]] - t0), file = file.path(cfg$out, "logs", "fsize.log"), append = TRUE)
  r
}
procs <- names(NULL_DGPS)
t0 <- proc.time()[["elapsed"]]
res <- if (cfg$cores > 1) {
  cl <- parallel::makeCluster(min(cfg$cores, length(procs)))
  parallel::clusterExport(cl, c("PAPER_DIR"))
  parallel::clusterEvalQ(cl, {
    suppressPackageStartupMessages(library(mdhtest))
    for (f in c("dgps.R", "batteries.R", "runner.R", "studies.R")) source(file.path(PAPER_DIR, "R", f))
    NULL
  })
  r <- parallel::parLapplyLB(cl, procs, fsize_task, cfg = cfg)
  parallel::stopCluster(cl)
  r
} else lapply(procs, fsize_task, cfg = cfg)
asy <- do.call(rbind, res)
utils::write.csv(asy, file.path(cfg$out, "fsize_asymptotic.csv"), row.names = FALSE)
write_provenance("fsize_asymptotic", cfg, proc.time()[["elapsed"]] - t0,
                 sprintf("paths: %d of %d observations per process", if (cfg$quick) 4 else 40,
                         if (cfg$quick) 25000 else 250000))
message("asymptotic sizes written to ", file.path(cfg$out, "fsize_asymptotic.csv"))
