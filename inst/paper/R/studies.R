# The cells of each simulation study (SPEC 8.5): processes, sample sizes, drifts and numbers of
# replications. Used by the scripts 01-05, by 07_timing.R (run-time estimate) and by
# 09_compare_python.R. reps(n) is cfg$reps: n in a full run, 10 in quick mode.

STUDY_BATTERY <- c(main = "battery_main", heavy = "battery_heavy", local = "battery_local",
                   fsize = "battery_fsize", emv = "battery_emv")
BOOT_CELLS <- c("MOM-SV", "AR-ARCH", "GARCH-t5")    # also the Wald bootstrap and designs Ad, T2, R2

study_cells <- function(study, cfg, reps = cfg$reps) {
  cells <- list()
  add <- function(...) cells[[length(cells) + 1L]] <<- list(...)
  switch(study,
    main = for (T in c(100, 300, 1000)) {
      for (p in names(NULL_DGPS))
        add(process = p, T = T, reps = reps(if (T == 1000) 1000 else 2000),
            args = list(B = cfg$B, null_dgp = TRUE))
      for (p in names(ALT_DGPS))
        add(process = p, T = T, reps = reps(if (T == 1000) 500 else 1000),
            args = list(B = cfg$B, null_dgp = FALSE))
    },
    heavy = for (T in c(300, 1000)) for (p in names(HEAVY_DGPS))
      add(process = p, T = T, reps = reps(2000),
          args = list(B = cfg$B, null_dgp = p %in% HEAVY_NULLS, boot_cell = p %in% BOOT_CELLS)),
    local = for (kind in LOCAL_KINDS) for (c in if (kind == "linear") c(0, 1.5, 3, 4.5) else c(1.5, 3, 4.5))
      add(process = kind, T = 500, c = c, reps = reps(1000), args = list(B = cfg$B)),
    fsize = for (T in c(1000, 5000, 25000)) for (p in names(NULL_DGPS))
      add(process = p, T = T, reps = reps(2000)),
    emv = for (n in c(100, 200, 300)) for (p in names(EMV_DGPS))
      add(process = p, T = n, series_T = n + 1, reps = reps(2000)),
    stop("unknown study ", study))
  cells
}
