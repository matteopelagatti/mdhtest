# Golden values (dev/golden/golden_values.csv, written by the Python reference of the paper)
# reproduced through the PUBLIC API, with the inputs rebuilt exactly as in
# dev/golden/verify_golden.R: B = 99; LCG weights with seeds rademacher 1001, mammen 2002,
# normal 3003 (full B x T matrices, so the column convention of `weights` is exercised); the
# fixed projection directions below.

GOLDEN_B <- 99
GOLDEN_SEED <- c(rademacher = 1001, mammen = 2002, normal = 3003)
GOLDEN_DIRECTIONS <- matrix(c(pi / 10, -sqrt(1.5), cos(pi / 5), sqrt(5) / 2, sqrt(2) - 1, -1 / sqrt(2)),
                            nrow = 2, byrow = TRUE)

golden_table <- function() {
  utils::read.csv(test_path("fixtures", "golden_values.csv"), stringsAsFactors = FALSE)
}

golden_series <- function(name) scan(test_path("fixtures", sprintf("series_%s.csv", name)), quiet = TRUE)

golden_cfg <- function(s) {
  kv <- strsplit(strsplit(s, ";")[[1]], "=")
  stats::setNames(lapply(kv, function(x) if (length(x) > 1) x[2] else NA), vapply(kv, `[`, "", 1))
}

.golden_w <- new.env()
golden_weights <- function(kind, T) {
  key <- paste(kind, T)
  if (is.null(.golden_w[[key]]))
    .golden_w[[key]] <- lcg_weights(GOLDEN_B, T, kind, GOLDEN_SEED[[kind]])
  .golden_w[[key]]
}

# All golden quantities of one case, computed with the public API.
golden_api <- function(test, y, cfg) {
  T <- length(y)
  switch(test,
    mdh_reg = {
      lags <- if (cfg$lags == "default") NULL else as.integer(strsplit(cfg$lags, ":")[[1]])
      dirs <- if (cfg$design == "projection") GOLDEN_DIRECTIONS else NULL
      V <- golden_weights("rademacher", T)
      run <- function(stat) mdh_reg(y, lags = lags, design = cfg$design, k = as.integer(cfg$k),
                                    directions = dirs, null = cfg$null, statistic = stat,
                                    critical = "bootstrap", weights = V)
      rw <- run("Wald"); rf <- run("F"); rl <- run("LM")
      tb <- rw$table; d <- unname(rw$parameter["d"]); N <- rw$design$N
      list(N = N, d = d, df1 = N - length(rw$coefficients),
           F = tb["F", "statistic"], LR = tb["LR", "statistic"], Wald = tb["Wald", "statistic"],
           LM = tb["LM", "statistic"],
           p_F_asy = tb["F", "p_asymptotic"], p_LR_asy = tb["LR", "p_asymptotic"],
           p_Wald_asy_F = tb["Wald", "p_asymptotic"],
           p_Wald_asy_chisq = stats::pchisq(tb["Wald", "statistic"], d, lower.tail = FALSE),
           p_LM_asy = tb["LM", "p_asymptotic"],
           p_F_boot = tb["F", "p_bootstrap"], p_LM_boot = tb["LM", "p_bootstrap"],
           p_Wald_boot = tb["Wald", "p_bootstrap"],
           mean_F_boot = mean(rf$boot), mean_LM_boot = mean(rl$boot))
    },
    mdh_seq = {
      r <- mdh_seq(y, spec = cfg$spec, functional = "AN", weights = golden_weights("rademacher", T))
      tb <- r$table
      out <- list(N = T - if (cfg$spec == "SEQ1") 1 else 2, K = unname(r$parameter["d"]),
                  AN = tb["AN", "statistic"], OS = tb["OS", "statistic"], LMall = tb["LM", "statistic"],
                  k_AN = r$selected, p_AN_boot = tb["AN", "p_bootstrap"],
                  p_OS_boot = tb["OS", "p_bootstrap"], p_LMall_boot = tb["LM", "p_bootstrap"],
                  mean_AN_boot = mean(r$boot),
                  p_AN_asy = tb["AN", "p_asymptotic"], p_OS_asy = tb["OS", "p_asymptotic"])
      for (j in seq_along(r$profile)) out[[paste0("LM_step", j)]] <- unname(r$profile[j])
      out
    },
    mdh_em = {
      r <- mdh_em(y, center = as.logical(cfg$center), form = cfg$form)
      out <- list(d = unname(r$parameter["d"]), m = r$m, T_dd = unname(r$statistic),
                  p_dd = r$p.value, T_m0 = unname(r$fixed$statistic), p_m0 = r$fixed$p.value)
      for (j in seq_along(r$components)) out[[paste0("eps", j)]] <- r$components[j]
      out
    },
    mdh_aq = {
      r <- mdh_aq(y)
      list(stat = unname(r$statistic), p = r$p.value, lag = unname(r$parameter))
    },
    mdh_avr = {
      r <- mdh_avr(y, weights = golden_weights("normal", T))
      lq <- unname(r$parameter["bandwidth"])
      list(stat = unname(r$statistic), vrsum = 1 + unname(r$statistic) * sqrt(2) / sqrt(T / lq),
           p_boot = r$p.value, mean_abs_boot = mean(abs(r$boot)))
    },
    mdh_dl = {
      p <- as.integer(cfg$p)
      W <- golden_weights("mammen", T)
      rc <- mdh_dl(y, p = p, statistic = "CvM", weights = W)
      rk <- mdh_dl(y, p = p, statistic = "KS", weights = W)
      list(Cp = rc$table["CvM", "statistic"], Kp = rc$table["KS", "statistic"],
           p_Cp_boot = rc$table["CvM", "p_bootstrap"], p_Kp_boot = rc$table["KS", "p_bootstrap"],
           mean_Cp_boot = mean(rc$boot), mean_Kp_boot = mean(rk$boot))
    },
    mdh_gs = {
      r <- mdh_gs(y, weights = golden_weights("mammen", T))
      out <- list(stat = unname(r$statistic), p_boot = r$p.value)
      if (T <= 300) out$stat_direct <- gs_stat_direct(y)
      out
    })
}

is_boot_pvalue <- function(q) grepl("^p_.*_boot$|^p_boot$", q)

# Run every golden case of the given tests and check each quantity.
check_golden <- function(tests) {
  G <- golden_table()
  G <- G[G$test %in% tests, ]
  expect_gt(nrow(G), 0)
  for (cs in unique(G$case)) {
    g <- G[G$case == cs, ]
    got <- golden_api(g$test[1], golden_series(g$series[1]), golden_cfg(g$config[1]))
    for (i in seq_len(nrow(g))) {
      q <- g$quantity[i]; ref <- g$value[i]; v <- got[[q]]
      info <- paste(cs, q)
      expect_false(is.null(v), info = info)
      if (is.null(v)) next
      err <- abs(v - ref)
      tol <- if (q %in% c("p_AN_asy", "p_OS_asy")) 0.005             # simulated null law
             else if (is_boot_pvalue(q)) 1e-12                        # same weights: equal
             else 1e-8 * max(1, abs(ref))                             # statistics
      expect_lte(err, tol, label = info)
    }
  }
}
