# Seeded, parallel, resumable execution of a simulation study (SPEC 8.6).
#
# A study is a list of cells (process, T, c, replications, battery arguments). Each cell is
# split into blocks of 50 replications; a block is one task. Each task sets
#   set.seed(task_seed, kind = "L'Ecuyer-CMRG", normal.kind = "Inversion")
# with task_seed a hash of (base seed, study, process, T, c, block), so results do not depend
# on the number of cores, on the order in which tasks run, or on cells added later. Each task
# saves its matrix of p-values (replications x labels) to <out>/raw/<study>/; existing files
# are skipped, so an interrupted run resumes where it stopped.

BLOCK_SIZE <- 50L

# Polynomial rolling hash of a string into 1..2^31-1 (base R only, exact in doubles).
task_seed <- function(base, study, process, T, c, block) {
  s <- paste(base, study, process, T, if (is.na(c)) "" else format(c), block, sep = "|")
  m <- 2147483647
  h <- 0
  for (ch in utf8ToInt(s)) h <- (h * 131 + ch) %% m
  as.integer(max(1, h))
}

cell_tag <- function(process, T, c) {
  paste0(process, "_T", T, if (!is.na(c)) paste0("_c", format(c)))
}

# A cell: list(process, T, c = NA, reps, args = list(...)). gen(T) must be found by
# study_generator(study, process, c) on the workers; battery by name.
make_tasks <- function(study, cells, battery, cfg) {
  tasks <- list()
  for (cl in cells) {
    c <- if (is.null(cl$c)) NA_real_ else cl$c
    nb <- ceiling(cl$reps / BLOCK_SIZE)
    for (b in seq_len(nb)) {
      n <- min(BLOCK_SIZE, cl$reps - (b - 1L) * BLOCK_SIZE)
      tasks[[length(tasks) + 1L]] <- list(
        study = study, process = cl$process, T = cl$T, c = c, block = b, n = n,
        battery = battery, args = if (is.null(cl$args)) list() else cl$args,
        series_T = if (is.null(cl$series_T)) cl$T else cl$series_T,
        seed = task_seed(cfg$seed, study, cl$process, cl$T, c, b),
        file = file.path(cfg$out, "raw", study, paste0(cell_tag(cl$process, cl$T, c), "_b", b, ".rds")),
        log = file.path(cfg$out, "logs", paste0(study, ".log")))
    }
  }
  tasks
}

# Generator of a process for a study (dgps.R must be sourced).
study_generator <- function(study, process, c) {
  switch(study,
         main = ALL_DGPS[[process]],
         heavy = HEAVY_DGPS[[process]],
         fsize = NULL_DGPS[[process]],
         emv = EMV_DGPS[[process]],
         local = function(T) local_dgp(T, c, process),
         stop("unknown study ", study))
}

run_task <- function(task) {
  if (file.exists(task$file)) return(invisible(task$file))
  t0 <- proc.time()[["elapsed"]]
  set.seed(task$seed, kind = "L'Ecuyer-CMRG", normal.kind = "Inversion")
  gen <- study_generator(task$study, task$process, task$c)
  bat <- get(task$battery, mode = "function")
  rows <- lapply(seq_len(task$n), function(i) {
    y <- gen(task$series_T)
    do.call(bat, c(list(y), task$args))
  })
  labs <- unique(unlist(lapply(rows, names)))
  P <- do.call(rbind, lapply(rows, function(r) r[labs]))
  colnames(P) <- labs
  secs <- proc.time()[["elapsed"]] - t0
  attr(P, "seed") <- task$seed
  attr(P, "seconds") <- secs
  attr(P, "package_version") <- as.character(utils::packageVersion("mdhtest"))
  dir.create(dirname(task$file), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(task$file, ".tmp")
  saveRDS(P, tmp)
  file.rename(tmp, task$file)
  dir.create(dirname(task$log), recursive = TRUE, showWarnings = FALSE)
  cat(sprintf("%s  %s  block %d  %d reps  %.1f s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
              cell_tag(task$process, task$T, task$c), task$block, task$n, secs),
      file = task$log, append = TRUE)
  invisible(task$file)
}

# Run the tasks on cfg$cores worker processes (PSOCK, works on Windows) or in this process.
run_tasks <- function(tasks, cfg) {
  todo <- Filter(function(t) !file.exists(t$file), tasks)
  message(sprintf("%d tasks, %d already done, %d to run on %d core(s)",
                  length(tasks), length(tasks) - length(todo), length(todo), cfg$cores))
  if (!length(todo)) return(invisible())
  if (cfg$cores <= 1L || length(todo) == 1L) {
    for (t in todo) run_task(t)
    return(invisible())
  }
  cl <- parallel::makeCluster(min(cfg$cores, length(todo)))
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(cl, "cfg_paper_dir", envir = list2env(list(cfg_paper_dir = cfg$paper_dir)))
  parallel::clusterEvalQ(cl, {
    suppressPackageStartupMessages(library(mdhtest))
    source(file.path(cfg_paper_dir, "R", "dgps.R"))
    source(file.path(cfg_paper_dir, "R", "batteries.R"))
    source(file.path(cfg_paper_dir, "R", "runner.R"))
    NULL
  })
  parallel::parLapplyLB(cl, todo, run_task)
  invisible()
}

# Rejection frequencies of a study from its checkpoints: the columns of
# extdata/python_reference_rates.csv. reps = non-missing p-values, n_na = missing ones.
study_rates <- function(study, tasks) {
  key <- vapply(tasks, function(t) paste(t$process, t$T, t$c, sep = "\r"), "")
  out <- list()
  for (k in unique(key)) {
    ts <- tasks[key == k]
    P <- do.call(rbind, lapply(ts, function(t) readRDS(t$file)))
    t1 <- ts[[1]]
    for (lab in colnames(P)) {
      p <- P[, lab]
      ok <- !is.na(p)
      r <- function(a) if (any(ok)) mean(p[ok] < a) else NA_real_
      out[[length(out) + 1L]] <- data.frame(
        study = study, dgp = t1$process, T = t1$T, c = if (is.na(t1$c)) "" else format(t1$c),
        test = lab, reps = sum(ok), n_na = sum(!ok),
        rej01 = r(0.01), rej05 = r(0.05), rej10 = r(0.10), stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, out)
}

write_provenance <- function(study, cfg, seconds, extra = NULL) {
  f <- file.path(cfg$out, paste0("provenance_", study, ".txt"))
  git <- tryCatch({
    h <- suppressWarnings(system2("git", c("-C", shQuote(cfg$paper_dir), "rev-parse", "HEAD"),
                                  stdout = TRUE, stderr = FALSE))
    if (length(h) && nzchar(h[1])) h[1] else "not available"
  }, error = function(e) "not available")
  si <- utils::sessionInfo()
  lines <- c(
    paste("study:", study),
    paste("date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("mode:", if (cfg$quick) "QUICK (numbers meaningless)" else "full"),
    paste("mdhtest version:", as.character(utils::packageVersion("mdhtest"))),
    paste("git commit of the scripts:", git),
    paste("R:", R.version.string),
    paste("BLAS:", if (is.null(si$BLAS)) "unknown" else si$BLAS),
    paste("LAPACK:", if (is.null(si$LAPACK)) "unknown" else si$LAPACK),
    paste("RNG of each task: L'Ecuyer-CMRG, normal.kind Inversion; base seed", cfg$seed),
    paste("cores:", cfg$cores),
    sprintf("total time: %.1f s (%.2f core-hours of task time)", seconds[1],
            if (length(seconds) > 1) seconds[2] / 3600 else NA),
    extra, "", "sessionInfo():", utils::capture.output(print(si)))
  writeLines(lines, f)
}

# Run a whole study: tasks, rates, provenance. Returns the rates.
run_study <- function(study, cells, battery, cfg) {
  t0 <- proc.time()[["elapsed"]]
  tasks <- make_tasks(study, cells, battery, cfg)
  run_tasks(tasks, cfg)
  rates <- study_rates(study, tasks)
  utils::write.csv(rates, file.path(cfg$out, paste0("rates_", study, ".csv")), row.names = FALSE)
  task_secs <- sum(vapply(tasks, function(t) {
    s <- attr(readRDS(t$file), "seconds"); if (is.null(s)) NA_real_ else s
  }, 0), na.rm = TRUE)
  write_provenance(study, cfg, c(proc.time()[["elapsed"]] - t0, task_secs),
                   sprintf("cells: %d; tasks: %d; blocks of %d replications", length(cells),
                           length(tasks), BLOCK_SIZE))
  message(sprintf("%s: %d rates written to %s", study, nrow(rates),
                  file.path(cfg$out, paste0("rates_", study, ".csv"))))
  invisible(rates)
}
