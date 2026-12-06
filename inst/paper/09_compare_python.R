# Comparison with the paper's results (SPEC 8.9).
#
#   Rscript 09_compare_python.R [--quick] [--out=DIR]      compare the output of 01-06
#   Rscript 09_compare_python.R --check [--cores=N]        run and compare the check subset
#
# Rejection frequencies at 5%: for each study, process, T, c and label present both in
# <out>/rates_<study>.csv and in extdata/python_reference_rates.csv, the two-sample statistic
#   z = (r_R - r_Py) / sqrt(pbar (1 - pbar) (1/n_R + 1/n_Py)),
# skipping pairs with pbar = 0 or 1. Under correct replication z is roughly N(0, 1), positively
# correlated within a cell because all tests share the series. Also compares the asymptotic
# sizes of 04 with python_fsize_asymptotic.csv and the application of 06 with
# python_application.csv (deterministic quantities must agree to 1e-8).
#
# --check runs the 16 cells of dev/reference/R/check_batteries.R (a few hundred replications
# each, B = 499, about 20 core-minutes) through the package batteries, in <out>/check/, with the
# runner's seeds, checkpoints and parallelism. The reference batteries gave 971 comparisons,
# z with mean -0.16 and sd 1.06, 6.4% beyond +-2, three beyond +-3, largest |z| 3.2.
# Writes <out>/compare_python.csv (or <out>/check/compare_python.csv).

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

check <- "--check" %in% cfg$args
ref <- utils::read.csv(file.path(PAPER_DIR, "extdata", "python_reference_rates.csv"),
                       stringsAsFactors = FALSE, colClasses = c(c = "character"))
ref$c[is.na(ref$c)] <- ""
KEY <- c("study", "dgp", "T", "c", "test")

compare_rates <- function(R) {
  R$n_R <- R$reps; R$r_R <- R$rej05
  m <- merge(R[, c(KEY, "n_R", "r_R")], ref[, c(KEY, "reps", "rej05")], by = KEY)
  names(m)[names(m) == "reps"] <- "n_Py"; names(m)[names(m) == "rej05"] <- "r_Py"
  m <- m[!is.na(m$r_R) & !is.na(m$r_Py) & m$n_R > 0, ]
  pbar <- (m$r_R * m$n_R + m$r_Py * m$n_Py) / (m$n_R + m$n_Py)
  m <- m[pbar > 0 & pbar < 1, ]
  pbar <- pbar[pbar > 0 & pbar < 1]
  m$z <- (m$r_R - m$r_Py) / sqrt(pbar * (1 - pbar) * (1 / m$n_R + 1 / m$n_Py))
  m[order(m$study, m$dgp, m$T, m$c, m$test), ]
}

report_rates <- function(m, R) {
  cat(sprintf("\n%d comparisons in %d cells.\n", nrow(m), nrow(unique(m[, KEY[1:4]]))))
  if (nrow(m) > 1)
    cat(sprintf("z: mean %.2f, sd %.2f; share |z| > 2: %.3f; |z| > 3: %d (%.3f); max |z| = %.2f\n",
                mean(m$z), stats::sd(m$z), mean(abs(m$z) > 2), sum(abs(m$z) > 3), mean(abs(m$z) > 3),
                max(abs(m$z))))
  by_cell <- stats::aggregate(z ~ study + dgp + T + c, data = m,
                              FUN = function(z) round(c(n = length(z), mean = mean(z), sd = stats::sd(z)), 2))
  print(by_cell, row.names = FALSE)
  big <- m[abs(m$z) > 4, ]
  cat(sprintf("\nPairs with |z| > 4: %d\n", nrow(big)))
  if (nrow(big)) print(big, row.names = FALSE, digits = 3)
  # Python labels of the cells run in R that the R batteries did not produce
  cells <- unique(R[, KEY[1:4]])
  need <- merge(ref, cells, by = KEY[1:4])
  k <- function(d) paste(d$study, d$dgp, d$T, d$c, d$test)
  absent <- setdiff(k(need), k(R))
  cat(sprintf("Python labels of these cells missing from the R results: %d %s\n", length(absent),
              if (length(absent)) paste(utils::head(absent, 20), collapse = "; ") else ""))
}

if (check) {
  # ---- the check subset, run through the runner in <out>/check
  ccfg <- cfg
  ccfg$out <- file.path(sub("/quick$", "", cfg$out), "check")
  ccfg$B <- 499L
  dir.create(ccfg$out, recursive = TRUE, showWarnings = FALSE)
  CHECK <- list(
    list(study = "main",  dgp = "IID-N",    T = 100, reps = 600),
    list(study = "main",  dgp = "GARCH",    T = 100, reps = 600),
    list(study = "main",  dgp = "SV",       T = 100, reps = 600),
    list(study = "main",  dgp = "AR",       T = 100, reps = 400),
    list(study = "main",  dgp = "NLMA",     T = 100, reps = 400),
    list(study = "main",  dgp = "SIN",      T = 100, reps = 400),
    list(study = "main",  dgp = "NLMA-X",   T = 100, reps = 400),
    list(study = "main",  dgp = "LOGISTIC", T = 100, reps = 200),
    list(study = "heavy", dgp = "IID-t1.5", T = 300, reps = 600),
    list(study = "heavy", dgp = "SIGN-t3",  T = 300, reps = 400),
    list(study = "heavy", dgp = "MOM-SV",   T = 300, reps = 400),
    list(study = "local", dgp = "linear",   T = 500, reps = 300, c = 3),
    list(study = "local", dgp = "product",  T = 500, reps = 300, c = 4.5),
    list(study = "fsize", dgp = "SV",       T = 5000, reps = 600),
    list(study = "emv",   dgp = "SV",       T = 300, reps = 2000),
    list(study = "emv",   dgp = "NLMA",     T = 100, reps = 2000))
  t0 <- proc.time()[["elapsed"]]
  tasks <- list()
  for (cl in CHECK) {
    full <- study_cells(cl$study, ccfg, reps = as.integer)
    hit <- Filter(function(x) x$process == cl$dgp && x$T == cl$T &&
                    identical(if (is.null(x$c)) NA_real_ else x$c, if (is.null(cl$c)) NA_real_ else cl$c), full)
    stopifnot(length(hit) == 1)
    cell <- hit[[1]]; cell$reps <- cl$reps
    tasks <- c(tasks, make_tasks(cl$study, list(cell), STUDY_BATTERY[[cl$study]], ccfg))
  }
  run_tasks(tasks, ccfg)
  study_of <- vapply(tasks, `[[`, "", "study")
  R <- do.call(rbind, lapply(unique(study_of), function(s) study_rates(s, tasks[study_of == s])))
  utils::write.csv(R, file.path(ccfg$out, "rates_check.csv"), row.names = FALSE)
  m <- compare_rates(R)
  utils::write.csv(m, file.path(ccfg$out, "compare_python.csv"), row.names = FALSE)
  cat(sprintf("Check subset: %d tasks, %.0f s elapsed.", length(tasks), proc.time()[["elapsed"]] - t0))
  report_rates(m, R)
  write_provenance("check", ccfg, proc.time()[["elapsed"]] - t0, "cells of check_batteries.R")
} else {
  # ---- rates of the studies run by 01-05
  R <- do.call(rbind, lapply(names(STUDY_BATTERY), read_rates, out = cfg$out))
  if (is.null(R)) {
    message("No rates_*.csv in ", cfg$out, ": run 01-05 first.")
  } else {
    m <- compare_rates(R)
    utils::write.csv(m, file.path(cfg$out, "compare_python.csv"), row.names = FALSE)
    if (cfg$quick) cat("QUICK MODE: 10 replications per cell, the z statistics are not informative.\n")
    report_rates(m, R)
  }

  # ---- asymptotic size of Table fsize
  f <- file.path(cfg$out, "fsize_asymptotic.csv")
  if (file.exists(f)) {
    a <- utils::read.csv(f, stringsAsFactors = FALSE)
    p <- utils::read.csv(file.path(PAPER_DIR, "extdata", "python_fsize_asymptotic.csv"), stringsAsFactors = FALSE)
    j <- merge(a, p, by = c("dgp", "design"), suffixes = c("_R", "_Py"))
    j$diff <- j$size_R - j$size_Py
    cat(sprintf("\nAsymptotic size of the F test (Table fsize): %d pairs, largest |difference| %.4f",
                nrow(j), max(abs(j$diff))))
    cat(" (simulation error of the eigenvalue estimates; the Python values used 10^7 observations)\n")
    print(j[, c("dgp", "design", "d_R", "size_R", "size_Py", "diff")], row.names = FALSE, digits = 3)
    utils::write.csv(j, file.path(cfg$out, "compare_fsize_asymptotic.csv"), row.names = FALSE)
  }

  # ---- the application
  f <- file.path(cfg$out, "application", "application.csv")
  if (file.exists(f)) {
    a <- utils::read.csv(f, stringsAsFactors = FALSE)
    p <- utils::read.csv(file.path(PAPER_DIR, "extdata", "python_application.csv"), stringsAsFactors = FALSE)
    j <- merge(a, p, by = c("index", "source", "quantity"), suffixes = c("_R", "_Py"))
    j$abs_diff <- abs(j$value_R - j$value_Py)
    det <- j$source == "illustration_extra.py" |
      (j$source == "illustration.py" &
         (j$quantity %in% c("T", "mean", "sd", "kurt", "acf1", "acf1_sq", "LB5", "AQ", "R2.d", "R3.d") |
            grepl("\\.(F|HC3|LM|d)$", j$quantity)))
    j$deterministic <- det
    utils::write.csv(j, file.path(cfg$out, "compare_application.csv"), row.names = FALSE)
    bad <- j[det & j$abs_diff > 1e-8 * pmax(1, abs(j$value_Py)), ]
    cat(sprintf("\nApplication: %d quantities, %d deterministic; deterministic mismatches (> 1e-8): %d\n",
                nrow(j), sum(det), nrow(bad)))
    if (nrow(bad)) print(bad, row.names = FALSE)
    cat(sprintf("Bootstrap and projection quantities: largest |difference| %.3f (simulation error)\n",
                max(j$abs_diff[!det])))
    missing <- setdiff(paste(p$index, p$source, p$quantity), paste(a$index, a$source, a$quantity))
    cat(sprintf("Quantities of python_application.csv missing from the R output: %d\n", length(missing)))
  }
}
