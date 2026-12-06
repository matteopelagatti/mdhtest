# Reference implementation of the per-replication test batteries of the paper's simulation
# studies, written with the internal functions of ref_impl.R and the generators of dgps.R.
#
# Each battery takes one simulated series and returns a named vector of p-values. The names
# are the CANONICAL LABELS of the paper's results: the keys of the Python .npz files, as used
# in dev/paper_reference/python_reference_rates.csv (see SPEC section 8.4). The replication
# scripts in inst/paper must return the same labels, computed with the public API of mdhtest.
#
# Python counterparts: run_mc.py + run_boot_stats.py + run_seq_h2h.py + run_em_h2h.py
# (battery_main), run_ablation.py + the heavy-tail cells of run_boot_stats.py (battery_heavy),
# run_local_mc.py (battery_local), run_fsize.py (battery_fsize), em_validate.py (battery_emv).
#
# Requires: source("ref_impl.R"); source("dgps.R").

wild_weights <- function(B, n, wild = c("rademacher", "mammen", "normal")) {
  wild <- match.arg(wild)
  switch(wild,
         rademacher = matrix(2 * (stats::runif(B * n) < 0.5) - 1, B, n),
         mammen = {
           s5 <- sqrt(5)
           matrix(ifelse(stats::runif(B * n) > (s5 + 1) / (2 * s5), (s5 + 1) / 2, -(s5 - 1) / 2), B, n)
         },
         normal = matrix(stats::rnorm(B * n), B, n))
}

# Raw (unranked) polynomial in the first lag: the ablation designs P1 (degree 3) and P1lin (1)
raw_poly <- function(z, degree) cbind(1, sapply(seq_len(degree), function(j) z^j))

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

design_for <- function(y, lab) {
  s <- DESIGNS[[lab]]
  lags <- if (is.null(s$lags)) default_lags(length(y)) else s$lags
  lm_ <- lag_matrix(y, lags)
  X <- if (s$design == "rawpoly") {
    raw_poly(lm_$Z[, 1], s$k)
  } else {
    dirs <- if (s$design == "projection") matrix(stats::rnorm(length(lags) * s$q), length(lags), s$q)
    mdh_design_matrix(lm_$Z, s$design, s$k, dirs)
  }
  list(yv = lm_$y, X = X, N = length(lm_$y))
}

# p-values of one design: F, HC3 (Wald, W/d against F), LM with tabulated critical values;
# bootstrap of F (WildBoot), of LM (WildBootLM) and, if asked, of the Wald statistic.
reg_p <- function(d, null, V = NULL, wald_boot = FALSE, suffix = "", lab = "") {
  r <- reg_core(d$yv, d$X, null, V, wald_boot = wald_boot && !is.null(V))
  p <- c(F = r$p_F_asy, HC3 = r$p_Wald_asy_F, LM = r$p_LM_asy)
  if (!is.null(V)) p <- c(p, WildBoot = r$p_F_boot, WildBootLM = r$p_LM_boot)
  if (wald_boot && !is.null(V)) p <- c(p, WildBootW = r$p_Wald_boot)
  stats::setNames(p, paste0(lab, ".", names(p), suffix))
}

last_cols <- function(V, N) V[, (ncol(V) - N + 1):ncol(V), drop = FALSE]

# Asymptotic null laws of the sequential statistics (the package ships them with 1e6 draws).
SEQ_LAW <- local({
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  set.seed(271828)
  laws <- list(SEQ1 = seq_null_law(rep(1L, 8), 2e5), SEQ2 = seq_null_law(2:5, 2e5))
  if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, globalenv())
  laws
})

# ------------------------------------------------------------------ main study
# Tables size-stats, size-tests, power, boot, seq, em, size-zero, ablation, seq-size.
battery_main <- function(y, B = 499, null_dgp = FALSE) {
  T <- length(y)
  V <- wild_weights(B, T, "rademacher")        # shared by all regression and sequential tests
  out <- numeric(0)
  for (lab in MAIN_DESIGNS) {
    d <- design_for(y, lab)
    Vd <- last_cols(V, d$N)
    wb <- lab %in% BOOT_DESIGNS
    out <- c(out, reg_p(d, "mean", Vd, wb, "", lab))
    if (null_dgp) {
      out <- c(out, reg_p(d, "zero", Vd, wb, ".0", lab))
    } else if (lab == "A1") {                   # Table em: A1 under H0^(0) for every process
      out <- c(out, reg_p(d, "zero", Vd, FALSE, ".0", lab))
    }
  }
  for (spec in c("SEQ1", "SEQ2")) {
    s <- seq_design_ref(y, spec)
    r <- seq_core(s$Y, s$Z, s$blocks, last_cols(V, length(s$Y)))
    law <- SEQ_LAW[[spec]]
    out[paste0(spec, c(".AN", ".OS", ".LMall", ".AN.asy", ".OS.asy"))] <-
      c(r$p_AN_boot, r$p_OS_boot, r$p_LMall_boot, mean(law$AN >= r$AN), mean(law$OS >= r$OS))
  }
  for (form in c("eq4", "eq18")) for (cen in c(FALSE, TRUE)) {
    e <- em_core(y, form = form, center = cen)
    out[paste0(if (cen) "EMc." else "EM.", form, c(".dd", ".T3"))] <- c(e$p_dd, e$p_m0)
  }
  Wn <- wild_weights(B, T, "normal")
  Wm <- wild_weights(B, T, "mammen")           # shared by DL and GS
  d1 <- dl_core(y, 1, Wm)
  d2 <- dl_core(y, 2, Wm)
  out["LB5"]  <- stats::Box.test(y, lag = 5, type = "Ljung-Box")$p.value
  out["AQ"]   <- aq_core(y)$p
  out["AVR"]  <- avr_core(y, Wn)$p_boot
  out["DL1"]  <- d1$p_Cp_boot
  out["DL1k"] <- d1$p_Kp_boot
  out["DL2"]  <- d2$p_Cp_boot
  out["DL2k"] <- d2$p_Kp_boot
  out["GS"]   <- gs_core(y, Wm)$p_boot
  out
}

# ------------------------------------------------------------------ heavy-tail study
# Table heavy and the AR-ARCH, MOM-SV (and GARCH-t5) rows of Table boot.
battery_heavy <- function(y, B = 499, null_dgp = FALSE, boot_cell = FALSE) {
  T <- length(y)
  V <- wild_weights(B, T, "rademacher")
  out <- numeric(0)
  for (lab in HEAVY_DESIGNS) {
    d <- design_for(y, lab)
    Vd <- last_cols(V, d$N)
    wb <- boot_cell && lab == "A1"
    out <- c(out, reg_p(d, "mean", Vd, wb, "", lab),
             reg_p(d, "zero", Vd, wb && null_dgp, ".0", lab))
  }
  if (boot_cell) {
    for (lab in setdiff(BOOT_DESIGNS, "A1")) {
      d <- design_for(y, lab)
      Vd <- last_cols(V, d$N)
      out <- c(out, reg_p(d, "mean", Vd, TRUE, "", lab))
      if (null_dgp) out <- c(out, reg_p(d, "zero", Vd, TRUE, ".0", lab))
    }
  }
  Wm <- wild_weights(B, T, "mammen")
  out["AQ"]  <- aq_core(y)$p
  out["DL1"] <- dl_core(y, 1, Wm)$p_Cp_boot
  out
}

# ------------------------------------------------------------------ local alternatives
# Table local-mc and Figure local-mc (simulated points).
battery_local <- function(y, B = 499) {
  T <- length(y)
  V <- wild_weights(B, T, "rademacher")
  out <- numeric(0)
  for (lab in LOCAL_DESIGNS) {
    d <- design_for(y, lab)
    out <- c(out, reg_p(d, "mean", last_cols(V, d$N), FALSE, "", lab))
  }
  Wm <- wild_weights(B, T, "mammen")
  out["AQ"]  <- aq_core(y)$p
  out["DL1"] <- dl_core(y, 1, Wm)$p_Cp_boot
  out["DL2"] <- dl_core(y, 2, Wm)$p_Cp_boot
  out["GS"]  <- gs_core(y, Wm)$p_boot
  out
}

# ------------------------------------------------------------------ long series, tabulated critical values
# Table fsize, columns T = 1000, 5000, 25000.
battery_fsize <- function(y) {
  unlist(lapply(FSIZE_DESIGNS, function(lab) reg_p(design_for(y, lab), "mean", NULL, FALSE, "", lab)))
}

# Asymptotic size of the F test (column "infinity" of Table fsize; port of theory_checks.py):
# Q, Omega and sigma^2 pooled over `chunks` paths of `chunk` observations; size of the nominal
# 5% test from the eigenvalues of sigma^-2 Q^-1 Omega, by simulating the weighted chi-square.
fsize_asymptotic <- function(gen, designs = FSIZE_DESIGNS, chunk = 250000, chunks = 40, ndraw = 4e5) {
  acc <- lapply(designs, function(lab) list(Q = 0, Om = 0, s2 = 0))
  names(acc) <- designs
  for (i in seq_len(chunks)) {
    y <- gen(chunk)
    for (lab in designs) {
      d <- design_for(y, lab)
      W <- sweep(d$X[, -1, drop = FALSE], 2, colMeans(d$X[, -1, drop = FALSE]))
      xi <- d$yv - mean(d$yv)
      acc[[lab]]$Q  <- acc[[lab]]$Q  + crossprod(W) / d$N / chunks
      acc[[lab]]$Om <- acc[[lab]]$Om + crossprod(W * xi) / d$N / chunks
      acc[[lab]]$s2 <- acc[[lab]]$s2 + sum(xi^2) / d$N / chunks
    }
  }
  eta2 <- matrix(stats::rnorm(ndraw * 21), ndraw)^2
  sapply(designs, function(lab) {
    a <- acc[[lab]]
    lam <- sort(Re(eigen(solve(a$Q, a$Om), only.values = TRUE)$values) / a$s2, decreasing = TRUE)
    mean(eta2[, seq_along(lam), drop = FALSE] %*% lam > stats::qchisq(0.95, length(lam)))
  })
}

# ------------------------------------------------------------------ Escanciano and Mayoral, Table 1
battery_emv <- function(y) {
  out <- numeric(0)
  for (form in c("eq4", "eq18")) {
    e <- em_core(y, form = form)
    out[paste0("EM.", form, c(".dd", ".T3"))] <- c(e$p_dd, e$p_m0)
  }
  out
}
