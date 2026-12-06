# Per-replication test batteries of the paper's simulation studies, written with the public
# API of mdhtest (SPEC 8.5). Each battery takes one simulated series and returns a named
# vector of p-values whose names are the canonical labels of the paper's results (SPEC 8.4),
# as in extdata/python_reference_rates.csv. They follow dev/reference/R/paper_batteries.R
# label by label and draw their random numbers in the same order.
#
# Every argument is passed explicitly, so the results do not depend on the package defaults.
# An error or a non-finite statistic in one test gives NA for its labels and does not stop
# the replication. The only internal function used is mdhtest:::reg_core(), for the
# raw-polynomial designs P1 and P1lin of the ablation study, which are not part of the API.
#
# Requires: library(mdhtest); source("R/dgps.R") is not needed here.

# label -> design; lags NULL = the default rule 1:floor(T^0.3)
DESIGNS <- list(
  A1    = list(design = "additive",   lags = 1L,   k = 3),
  A2    = list(design = "additive",   lags = 1:2,  k = 3),
  Ad    = list(design = "additive",   lags = NULL, k = 3),
  A1k6  = list(design = "additive",   lags = 1L,   k = 6),
  T2    = list(design = "tensor",     lags = 1:2,  k = 3),
  T2x   = list(design = "cross",      lags = 1:2,  k = 3),
  R2    = list(design = "projection", lags = 1:2,  k = 3, q = 3),
  R2q6  = list(design = "projection", lags = 1:2,  k = 3, q = 6),
  Rd    = list(design = "projection", lags = NULL, k = 3, q = 3),
  Rdq6  = list(design = "projection", lags = NULL, k = 3, q = 6),
  P1    = list(design = "rawpoly",    lags = 1L,   k = 3),
  P1lin = list(design = "rawpoly",    lags = 1L,   k = 1)
)
MAIN_DESIGNS  <- c("A1", "A2", "Ad", "A1k6", "T2", "T2x", "R2", "R2q6", "Rd", "Rdq6", "P1")
BOOT_DESIGNS  <- c("A1", "Ad", "T2", "R2")          # also bootstrap of the Wald statistic
HEAVY_DESIGNS <- c("A1", "A1k6", "P1", "P1lin")
LOCAL_DESIGNS <- c("A1", "A1k6", "A2", "T2", "T2x", "R2", "R2q6")
FSIZE_DESIGNS <- c("A1", "A2", "T2")

design_lags <- function(lab, T) {
  l <- DESIGNS[[lab]]$lags
  if (is.null(l)) seq_len(max(1L, floor(T^0.3))) else l
}

# Labels of one regression test (SPEC 8.4).
reg_labels <- function(lab, suffix, boot, wald) {
  s <- c("F", "HC3", "LM", if (boot) c("WildBoot", "WildBootLM"), if (boot && wald) "WildBootW")
  paste0(lab, ".", s, suffix)
}

# Run `expr`; on error or non-finite values return NA for every label.
safely <- function(labels, expr) {
  out <- tryCatch(expr, error = function(e) NULL)
  if (is.null(out) || length(out) != length(labels)) out <- rep(NA_real_, length(labels))
  out[!is.finite(out)] <- NA_real_
  stats::setNames(as.numeric(out), labels)
}

# p-values of one design under one null: F, HC3 (W/d against F), LM with tabulated critical
# values; bootstrap of F (WildBoot), of LM (WildBootLM) and, if asked, of Wald (WildBootW).
# `directions`: for projection designs, NULL draws new ones; returns them in attr "directions".
reg_p <- function(y, lab, null, V = NULL, wald = FALSE, suffix = "", B = 499, directions = NULL) {
  s <- DESIGNS[[lab]]
  boot <- !is.null(V)
  labels <- reg_labels(lab, suffix, boot, wald)
  dirs <- directions
  vals <- safely(labels, {
    if (s$design == "rawpoly") {
      T <- length(y)                                    # lag 1: t = 2..T, N = T - 1
      yv <- y[-1]
      z <- y[-T]
      X <- cbind(1, vapply(seq_len(s$k), function(j) z^j, numeric(T - 1L)))
      Vd <- if (boot) V[, 2:ncol(V), drop = FALSE]
      r <- mdhtest:::reg_core(yv, X, null, Vd, wald_boot = boot && wald)
      c(r$p_F_asy, r$p_Wald_asy_F, r$p_LM_asy,
        if (boot) c(r$p_F_boot, r$p_LM_boot), if (boot && wald) r$p_Wald_boot)
    } else {
      r <- mdh_reg(y, lags = design_lags(lab, length(y)), design = s$design, k = s$k,
                   q = s$q, directions = directions, null = null,
                   statistic = if (wald) "Wald" else "F",
                   critical = if (boot) "bootstrap" else "asymptotic", B = B, weights = V)
      dirs <- r$design$directions
      tb <- r$table
      c(tb["F", "p_asymptotic"], tb["Wald", "p_asymptotic"], tb["LM", "p_asymptotic"],
        if (boot) c(tb["F", "p_bootstrap"], tb["LM", "p_bootstrap"]),
        if (boot && wald) tb["Wald", "p_bootstrap"])
    }
  })
  attr(vals, "directions") <- dirs
  vals
}

strip <- function(x) { attr(x, "directions") <- NULL; x }

seq_p <- function(y, spec, V) {
  labels <- paste0(spec, c(".AN", ".OS", ".LMall", ".AN.asy", ".OS.asy"))
  safely(labels, {
    tb <- mdh_seq(y, spec = spec, functional = "AN", critical = "bootstrap", B = nrow(V),
                  weights = V)$table
    c(tb["AN", "p_bootstrap"], tb["OS", "p_bootstrap"], tb["LM", "p_bootstrap"],
      tb["AN", "p_asymptotic"], tb["OS", "p_asymptotic"])
  })
}

em_p <- function(y, form, center, prefix = if (center) "EMc." else "EM.") {
  safely(paste0(prefix, form, c(".dd", ".T3")), {
    e <- mdh_em(y, m0 = 3, d = NULL, q = 2.4, center = center, form = form)
    c(e$p.value, e$fixed$p.value)
  })
}

dl_p <- function(y, p, W) {
  safely(c("CvM", "KS"), {
    tb <- mdh_dl(y, p = p, statistic = "CvM", B = nrow(W), wild = "mammen", weights = W,
                 bootstrap = "fixed")$table
    c(tb["CvM", "p_bootstrap"], tb["KS", "p_bootstrap"])
  })
}

# One design under H0(mu) and, if asked, H0(0), with shared directions.
design_both <- function(y, lab, V, wald_mean, zero, wald_zero, B) {
  a <- reg_p(y, lab, "mean", V, wald_mean, "", B)
  out <- strip(a)
  if (zero) out <- c(out, strip(reg_p(y, lab, "zero", V, wald_zero, ".0", B,
                                      directions = attr(a, "directions"))))
  out
}

# ------------------------------------------------------------------ main study
# Tables size-stats, size-tests, power, boot, seq, em, size-zero, ablation, seq-size.
battery_main <- function(y, B = 499, null_dgp = FALSE) {
  T <- length(y)
  V <- mdh_weights(B, T, "rademacher")       # shared by all regression and sequential tests
  out <- numeric(0)
  for (lab in MAIN_DESIGNS) {
    wb <- lab %in% BOOT_DESIGNS
    if (null_dgp) {
      out <- c(out, design_both(y, lab, V, wb, TRUE, wb, B))
    } else {                                   # Table em: A1 under H0(0) for every process
      out <- c(out, design_both(y, lab, V, wb, lab == "A1", FALSE, B))
    }
  }
  for (spec in c("SEQ1", "SEQ2")) out <- c(out, seq_p(y, spec, V))
  for (form in c("eq4", "eq18")) for (cen in c(FALSE, TRUE)) out <- c(out, em_p(y, form, cen))
  Wn <- mdh_weights(B, T, "normal")
  Wm <- mdh_weights(B, T, "mammen")           # shared by DL and GS
  d1 <- dl_p(y, 1, Wm)
  d2 <- dl_p(y, 2, Wm)
  out["LB5"]  <- safely("LB5", stats::Box.test(y, lag = 5, type = "Ljung-Box")$p.value)
  out["AQ"]   <- safely("AQ", mdh_aq(y, max_lag = 10, q = 2.4)$p.value)
  out["AVR"]  <- safely("AVR", mdh_avr(y, B = B, wild = "normal", weights = Wn, demean = TRUE)$p.value)
  out["DL1"]  <- d1[["CvM"]]
  out["DL1k"] <- d1[["KS"]]
  out["DL2"]  <- d2[["CvM"]]
  out["DL2k"] <- d2[["KS"]]
  out["GS"]   <- safely("GS", mdh_gs(y, B = B, wild = "mammen", weights = Wm)$p.value)
  out
}

# ------------------------------------------------------------------ heavy-tail study
# Table heavy and the AR-ARCH, MOM-SV (and GARCH-t5) rows of Table boot.
battery_heavy <- function(y, B = 499, null_dgp = FALSE, boot_cell = FALSE) {
  T <- length(y)
  V <- mdh_weights(B, T, "rademacher")
  out <- numeric(0)
  for (lab in HEAVY_DESIGNS) {
    wb <- boot_cell && lab == "A1"
    out <- c(out, design_both(y, lab, V, wb, TRUE, wb && null_dgp, B))
  }
  if (boot_cell) {
    for (lab in setdiff(BOOT_DESIGNS, "A1"))
      out <- c(out, design_both(y, lab, V, TRUE, null_dgp, TRUE, B))
  }
  Wm <- mdh_weights(B, T, "mammen")
  out["AQ"]  <- safely("AQ", mdh_aq(y, max_lag = 10, q = 2.4)$p.value)
  out["DL1"] <- dl_p(y, 1, Wm)[["CvM"]]
  out
}

# ------------------------------------------------------------------ local alternatives
# Table local-mc and Figure local-mc (simulated points).
battery_local <- function(y, B = 499) {
  T <- length(y)
  V <- mdh_weights(B, T, "rademacher")
  out <- numeric(0)
  for (lab in LOCAL_DESIGNS) out <- c(out, strip(reg_p(y, lab, "mean", V, FALSE, "", B)))
  Wm <- mdh_weights(B, T, "mammen")
  out["AQ"]  <- safely("AQ", mdh_aq(y, max_lag = 10, q = 2.4)$p.value)
  out["DL1"] <- dl_p(y, 1, Wm)[["CvM"]]
  out["DL2"] <- dl_p(y, 2, Wm)[["CvM"]]
  out["GS"]  <- safely("GS", mdh_gs(y, B = B, wild = "mammen", weights = Wm)$p.value)
  out
}

# ------------------------------------------------------------------ long series, tabulated critical values
# Table fsize, columns T = 1000, 5000, 25000.
battery_fsize <- function(y) {
  unlist(lapply(FSIZE_DESIGNS, function(lab) strip(reg_p(y, lab, "mean", NULL, FALSE, ""))))
}

# Asymptotic size of the nominal 5% F test (column "infinity" of Table fsize; port of
# theory_checks.py): Q, Omega and sigma^2 pooled over `chunks` paths of `chunk` observations;
# size from the eigenvalues of sigma^-2 Q^-1 Omega, by simulating the weighted chi-square.
# Also the size from each quarter of the paths and the range of the eigenvalues, as in
# extdata/python_fsize_asymptotic.csv.
fsize_asymptotic <- function(gen, designs = FSIZE_DESIGNS, chunk = 250000, chunks = 40,
                             ndraw = 4e5) {
  acc <- lapply(designs, function(lab) list())
  names(acc) <- designs
  for (i in seq_len(chunks)) {
    y <- gen(chunk)
    for (lab in designs) {
      s <- DESIGNS[[lab]]
      reg <- mdh_regressors(y, lags = design_lags(lab, chunk), design = s$design, k = s$k)
      W <- sweep(reg$X[, -1, drop = FALSE], 2, colMeans(reg$X[, -1, drop = FALSE]))
      xi <- reg$y - mean(reg$y)
      acc[[lab]][[i]] <- list(Q = crossprod(W) / reg$N, Om = crossprod(W * xi) / reg$N,
                              s2 = sum(xi^2) / reg$N)
    }
  }
  eta2 <- matrix(stats::rnorm(ndraw * 21), ndraw)^2
  size_of <- function(parts) {
    Q <- Reduce(`+`, lapply(parts, `[[`, "Q")) / length(parts)
    Om <- Reduce(`+`, lapply(parts, `[[`, "Om")) / length(parts)
    s2 <- mean(vapply(parts, `[[`, 0, "s2"))
    lam <- sort(Re(eigen(solve(Q, Om), only.values = TRUE)$values) / s2, decreasing = TRUE)
    list(size = mean(eta2[, seq_along(lam), drop = FALSE] %*% lam > stats::qchisq(0.95, length(lam))),
         lam = lam)
  }
  quarters <- split(seq_len(chunks), cut(seq_len(chunks), 4, labels = FALSE))
  do.call(rbind, lapply(designs, function(lab) {
    all <- size_of(acc[[lab]])
    q <- vapply(quarters, function(ix) size_of(acc[[lab]][ix])$size, 0)
    data.frame(design = lab, d = length(all$lam), size = all$size,
               size_q1 = q[1], size_q2 = q[2], size_q3 = q[3], size_q4 = q[4],
               lam_min = min(all$lam), lam_max = max(all$lam))
  }))
}

# ------------------------------------------------------------------ Escanciano and Mayoral, Table 1
battery_emv <- function(y) {
  c(em_p(y, "eq4", FALSE), em_p(y, "eq18", FALSE))
}
