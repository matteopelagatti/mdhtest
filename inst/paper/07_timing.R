# Computing times (SPEC 8.11; port of timing.py): milliseconds per call of each test at
# T = 300 and 1000 with B = 499 on one core, seconds per replication of each battery, and the
# estimated length of the full run of 01-05 (core-hours, and hours on the cores in use).
#
#   Rscript 07_timing.R [--quick] [--cores=N] [--out=DIR]
#
# Writes <out>/timing/timing_tests.csv, timing_batteries.csv and timing_estimate.txt.
# Quick mode times each test for 0.2 s instead of 1.5 s and each battery once instead of 3 times.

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

out_dir <- file.path(cfg$out, "timing")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
budget <- if (cfg$quick) 0.2 else 1.5
nrep_bat <- if (cfg$quick) 1L else 3L

# ---- 1. single tests, milliseconds per call (one warm-up call, then calls for `budget` s)
time_ms <- function(f) {
  f()
  t0 <- proc.time()[["elapsed"]]; n <- 0L
  repeat {
    f(); n <- n + 1L
    el <- proc.time()[["elapsed"]] - t0
    if (el >= budget) break
  }
  1000 * el / n
}
set.seed(1)
tests <- list()
for (T in c(300, 1000)) {
  y <- stats::rnorm(T)
  reg <- function(lags, design, statistic, q = NULL)
    function() mdh_reg(y, lags = lags, design = design, k = 3, q = q, null = "mean",
                       statistic = statistic, critical = "bootstrap", B = 499)
  fs <- list(
    A1 = reg(1L, "additive", "F"), Ad = reg(seq_len(floor(T^0.3)), "additive", "F"),
    T2 = reg(1:2, "tensor", "F"), R2 = reg(1:2, "projection", "F", q = 3L),
    A1.LM = reg(1L, "additive", "LM"), A1.W = reg(1L, "additive", "Wald"),
    R2.LM = reg(1:2, "projection", "LM", q = 3L), T2.LM = reg(1:2, "tensor", "LM"),
    T2.W = reg(1:2, "tensor", "Wald"),
    SEQ2 = function() mdh_seq(y, spec = "SEQ2", functional = "AN", critical = "bootstrap", B = 499),
    AQ = function() mdh_aq(y, max_lag = 10, q = 2.4),
    AVR = function() mdh_avr(y, B = 499, wild = "normal"),
    DL1 = function() mdh_dl(y, p = 1, statistic = "CvM", B = 499, wild = "mammen"),
    DL2 = function() mdh_dl(y, p = 2, statistic = "CvM", B = 499, wild = "mammen"),
    GS = function() mdh_gs(y, B = 499, wild = "mammen"),
    EM = function() mdh_em(y, m0 = 3, q = 2.4, form = "eq18"))
  for (k in names(fs)) tests[[length(tests) + 1L]] <- data.frame(T = T, test = k, ms = time_ms(fs[[k]]))
  message(sprintf("single tests at T = %d timed", T))
}
tests <- do.call(rbind, tests)
utils::write.csv(tests, file.path(out_dir, "timing_tests.csv"), row.names = FALSE)

# ---- 2. batteries: seconds per replication for each study, T and variant
gen_of <- function(study, cl) study_generator(study, cl$process, if (is.null(cl$c)) NA else cl$c)
variant <- function(study, cl) switch(study,
  main = if (isTRUE(cl$args$null_dgp)) "null" else "alternative",
  heavy = if (isTRUE(cl$args$boot_cell)) "boot cell" else if (isTRUE(cl$args$null_dgp)) "null" else "alternative",
  "all")
full_cfg <- cfg; full_cfg$B <- 499L
bats <- list(); est <- list()
for (study in names(STUDY_BATTERY)) {
  cells <- study_cells(study, full_cfg, reps = as.integer)          # the cells of the full run
  v <- vapply(cells, function(cl) paste(cl$T, variant(study, cl)), "")
  secs <- numeric(0)
  for (key in unique(v)) {
    cl <- cells[[which(v == key)[1]]]                                # first process of the group
    set.seed(task_seed(cfg$seed, "timing", cl$process, cl$T, NA, 1), kind = "L'Ecuyer-CMRG",
             normal.kind = "Inversion")
    gen <- gen_of(study, cl); bat <- get(STUDY_BATTERY[[study]], mode = "function")
    T_series <- if (is.null(cl$series_T)) cl$T else cl$series_T
    ys <- lapply(seq_len(nrep_bat), function(i) gen(T_series))
    t0 <- proc.time()[["elapsed"]]
    for (y in ys) do.call(bat, c(list(y), cl$args))
    secs[key] <- (proc.time()[["elapsed"]] - t0) / nrep_bat
    bats[[length(bats) + 1L]] <- data.frame(study = study, T = cl$T, variant = sub("^[0-9]+ ", "", key),
                                            process = cl$process, seconds_per_rep = secs[[key]])
  }
  reps <- vapply(cells, `[[`, 0, "reps")
  est[[study]] <- data.frame(study = study, cells = length(cells), replications = sum(reps),
                             core_hours = sum(reps * secs[v]) / 3600)
  message(sprintf("%s: %.2f core-hours", study, est[[study]]$core_hours))
}
bats <- do.call(rbind, bats); est <- do.call(rbind, est)
utils::write.csv(bats, file.path(out_dir, "timing_batteries.csv"), row.names = FALSE)

total <- sum(est$core_hours)
lines <- c(
  sprintf("mdhtest %s, %s, %s", as.character(utils::packageVersion("mdhtest")), R.version.string,
          if (cfg$quick) "QUICK MODE (batteries timed on one replication)" else "full timing"),
  sprintf("Machine: %s, %d logical cores", Sys.info()[["sysname"]], parallel::detectCores()),
  "", "Milliseconds per call, B = 499, one core:",
  utils::capture.output(print(stats::reshape(tests, idvar = "test", timevar = "T", direction = "wide"),
                              row.names = FALSE, digits = 3)),
  "", "Seconds per replication of each battery:",
  utils::capture.output(print(bats, row.names = FALSE, digits = 3)),
  "", "Estimated full run of 01-05 (B = 499):",
  utils::capture.output(print(est, row.names = FALSE, digits = 3)),
  sprintf("Total: %.1f core-hours; about %.1f hours on %d worker processes.", total,
          total / cfg$cores, cfg$cores))
writeLines(lines, file.path(out_dir, "timing_estimate.txt"))
writeLines(lines)
