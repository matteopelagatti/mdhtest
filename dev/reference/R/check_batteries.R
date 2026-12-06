# Statistical check of the reference batteries (paper_batteries.R) against the paper's Python
# results: a few hundred replications of selected cells, rejection frequencies at the 5% level
# compared with dev/paper_reference/python_reference_rates.csv through two-sample z statistics.
# This is the template of inst/paper/09_compare_python.R.
#
#   Rscript check_batteries.R [cores]          (run from dev/reference/R; ~20 core-minutes)

source("ref_impl.R")
source("dgps.R")
source("paper_batteries.R")
args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args)) as.integer(args[1]) else 1L

ref <- read.csv(file.path("..", "..", "paper_reference", "python_reference_rates.csv"),
                stringsAsFactors = FALSE)

cells <- list(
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
  list(study = "emv",   dgp = "NLMA",     T = 100, reps = 2000)
)

run_cell <- function(cl) {
  set.seed(20261206 + match(cl$dgp, c(names(ALL_DGPS), names(HEAVY_DGPS), LOCAL_KINDS)) * 1000 + cl$T)
  one <- switch(cl$study,
    main  = function() battery_main(ALL_DGPS[[cl$dgp]](cl$T), null_dgp = cl$dgp %in% names(NULL_DGPS)),
    heavy = function() battery_heavy(HEAVY_DGPS[[cl$dgp]](cl$T), null_dgp = cl$dgp %in% HEAVY_NULLS,
                                     boot_cell = cl$dgp %in% c("MOM-SV", "AR-ARCH", "GARCH-t5")),
    local = function() battery_local(local_dgp(cl$T, cl$c, cl$dgp)),
    fsize = function() battery_fsize(NULL_DGPS[[cl$dgp]](cl$T)),
    emv   = function() battery_emv(EMV_DGPS[[cl$dgp]](cl$T + 1)))
  P <- do.call(rbind, lapply(seq_len(cl$reps), function(i) one()))
  data.frame(study = cl$study, dgp = cl$dgp, T = cl$T, c = if (is.null(cl$c)) "" else as.character(cl$c),
             test = colnames(P), reps_R = colSums(!is.na(P)), rej05_R = colMeans(P < 0.05, na.rm = TRUE),
             stringsAsFactors = FALSE)
}

t0 <- proc.time()[3]
res <- do.call(rbind, parallel::mclapply(cells, run_cell, mc.cores = cores))
ref$c <- ifelse(is.na(ref$c), "", as.character(ref$c))   # format() would pad 3 to "3.0"
m <- merge(res, ref[, c("study", "dgp", "T", "c", "test", "reps", "rej05")],
           by = c("study", "dgp", "T", "c", "test"), all.x = TRUE)
missing <- m[is.na(m$rej05), c("study", "dgp", "test")]
m <- m[!is.na(m$rej05), ]
pbar <- (m$rej05_R * m$reps_R + m$rej05 * m$reps) / (m$reps_R + m$reps)
se <- sqrt(pbar * (1 - pbar) * (1 / m$reps_R + 1 / m$reps))
m$z <- ifelse(se > 0, (m$rej05_R - m$rej05) / se, 0)

cat(sprintf("%d comparisons in %d cells (%.0f s). Labels without a Python counterpart: %d (%s)\n",
            nrow(m), length(cells), proc.time()[3] - t0, nrow(missing),
            paste(unique(sub("^[^.]*\\.", "", missing$test)), collapse = ", ")))
cat(sprintf("z: mean %.2f, sd %.2f; share |z| > 2: %.3f; |z| > 3: %d; max |z| = %.2f\n",
            mean(m$z), sd(m$z), mean(abs(m$z) > 2), sum(abs(m$z) > 3), max(abs(m$z))))
print(aggregate(z ~ study + dgp, data = m, FUN = function(z) round(c(n = length(z), mean = mean(z), sd = sd(z)), 2)))
big <- m[abs(m$z) > 3, c("study", "dgp", "T", "c", "test", "reps_R", "rej05_R", "reps", "rej05", "z")]
if (nrow(big)) { cat("\n|z| > 3:\n"); print(big, row.names = FALSE) }
# every Python label of the checked cells must be produced by the R batteries
key <- function(d) paste(d$study, d$dgp, d$T, d$c, d$test)
cells_df <- unique(res[, c("study", "dgp", "T", "c")])
need <- merge(ref, cells_df, by = c("study", "dgp", "T", "c"))
absent <- setdiff(key(need), key(res))
cat(sprintf("\nPython labels of these cells not produced in R: %d %s\n", length(absent),
            if (length(absent)) paste(head(absent, 20), collapse = "; ") else ""))
out <- Sys.getenv("CHECK_OUT", "")          # optional: save the comparison table
if (nzchar(out)) saveRDS(m, out)
