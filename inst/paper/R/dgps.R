# Simulated processes of the paper's Monte Carlo study, in R.
#
# Port of the Python generators that produced the paper's numbers:
#   dgps.py            main study: NULL_DGPS (7) and ALT_DGPS (13)
#   run_ablation.py    heavy-tail study: HEAVY_DGPS (15)
#   run_local_mc.py    local alternatives: local_dgp()
#   em_validate.py     reproduction of Escanciano and Mayoral (2010), Table 1: EMV_DGPS (7)
#
# Every generator has the signature  gen(T, draw = rng_draws())  and returns a numeric
# vector of length T. `draw` supplies the random numbers: by default R's RNG (so set.seed()
# makes a run reproducible); dev/golden/verify_dgps.R passes instead the draws recorded from
# the Python generators and checks that the R recursions return the same series (to 1e-10).
# Each generator draws its random numbers in the same order and quantity as the Python one.
#
# Base R only. Do not change the recursions without re-running dev/golden/verify_dgps.R.

BURN <- 500L

rng_draws <- function() {
  list(norm = function(n) stats::rnorm(n),
       t    = function(n, df) stats::rt(n, df),
       beta = function(n, a, b) stats::rbeta(n, a, b))
}

drop_burn <- function(x, burn = BURN) x[-seq_len(burn)]

# ------------------------------------------------------------------ recursions
# Deterministic given the innovations; each mirrors the numba function of the same name
# in dgps.py / run_ablation.py / run_local_mc.py (operations in the same order).

# _garch: GARCH(1,1) / GJR / ARCH(1), started at the unconditional variance
garch_filter <- function(e, omega, alpha, beta, gamma = 0) {
  n <- length(e)
  y <- numeric(n)
  pers <- alpha + 0.5 * gamma + beta
  s2 <- if (pers < 1) omega / (1 - pers) else omega
  for (t in seq_len(n)) {
    y[t] <- sqrt(s2) * e[t]
    a <- alpha + (if (y[t] < 0) gamma else 0)
    s2 <- omega + a * y[t] * y[t] + beta * s2
  }
  y
}

# _ar1: x_1 = e_1, x_t = phi x_{t-1} + e_t  (stats::filter does exactly these operations)
ar1_filter <- function(e, phi) {
  as.numeric(stats::filter(e, phi, method = "recursive"))
}

# _tar: threshold autoregression
tar_filter <- function(e) {
  n <- length(e)
  y <- numeric(n)
  y[1] <- e[1]
  for (t in seq_len(n)[-1]) {
    y[t] <- if (y[t - 1] >= 1) -0.5 * y[t - 1] + e[t] else 0.4 * y[t - 1] + e[t]
  }
  y
}

# _expar: exponential autoregression
expar_filter <- function(e, a) {
  n <- length(e)
  y <- numeric(n)
  y[1] <- e[1]
  for (t in seq_len(n)[-1]) y[t] <- a * y[t - 1] * exp(-0.5 * y[t - 1]^2) + e[t]
  y
}

# _bilinear: y_t = e_t + b1 e_{t-1} y_{t-1} + b2 e_{t-1} y_{t-2}
bilinear_filter <- function(e, b1, b2) {
  n <- length(e)
  y <- numeric(n)
  y[1:2] <- e[1:2]
  for (t in seq_len(n)[-(1:2)]) {
    y[t] <- e[t] + b1 * e[t - 1] * y[t - 1] + b2 * e[t - 1] * y[t - 2]
  }
  y
}

# _archm: ARCH(1)-in-mean
archm_filter <- function(e, lam, omega, alpha) {
  n <- length(e)
  y <- numeric(n)
  xi_prev <- 0
  for (t in seq_len(n)) {
    s2 <- omega + alpha * xi_prev * xi_prev
    xi <- sqrt(s2) * e[t]
    y[t] <- lam * s2 + xi
    xi_prev <- xi
  }
  y
}

# _sinar: y_t = a sin(w y_{t-1}) + e_t
sinar_filter <- function(e, a, w) {
  n <- length(e)
  y <- numeric(n)
  y[1] <- e[1]
  for (t in seq_len(n)[-1]) y[t] <- a * sin(w * y[t - 1]) + e[t]
  y
}

# _logistic: logistic map, with the guard against floating-point absorption at 0 and 1
logistic_map <- function(x0, n) {
  y <- numeric(n)
  x <- x0
  for (t in seq_len(n)) {
    x <- 4 * x * (1 - x)
    if (x <= 0 || x >= 1) x <- 0.3
    y[t] <- x
  }
  y
}

# _sign_ar (run_ablation.py): y_t = a sign(y_{t-1}) + e_t
sign_ar_filter <- function(e, a) {
  n <- length(e)
  y <- numeric(n)
  y[1] <- e[1]
  for (t in seq_len(n)[-1]) y[t] <- a * sign(y[t - 1]) + e[t]
  y
}

# _mom_sv (run_ablation.py): y_t = exp(h_t) (a sign(y_{t-1}) + e_t)
mom_sv_filter <- function(e, h, a) {
  n <- length(e)
  y <- numeric(n)
  y[1] <- e[1] * exp(h[1])
  for (t in seq_len(n)[-1]) y[t] <- exp(h[t]) * (a * sign(y[t - 1]) + e[t])
  y
}

# _ar_arch (run_ablation.py): y_t = phi y_{t-1} + xi_t, xi_t ARCH(1)
ar_arch_filter <- function(e, phi, omega, alpha) {
  n <- length(e)
  y <- numeric(n)
  xi_prev <- 0
  y_prev <- 0
  for (t in seq_len(n)) {
    xi <- sqrt(omega + alpha * xi_prev * xi_prev) * e[t]
    y[t] <- phi * y_prev + xi
    xi_prev <- xi
    y_prev <- y[t]
  }
  y
}

# _gen (run_local_mc.py): y_t = e_t + a g(y_{t-1}, y_{t-2}), lags clipped at +-5
LOCAL_KINDS <- c("linear", "quadratic", "cos4", "product")
local_filter <- function(e, a, kind = LOCAL_KINDS) {
  kind <- match.arg(kind)
  k <- match(kind, LOCAL_KINDS)
  clip <- 5
  sq2 <- sqrt(2)
  n <- length(e)
  y <- numeric(n)
  y[1:2] <- e[1:2]
  for (t in seq_len(n)[-(1:2)]) {
    y1 <- min(max(y[t - 1], -clip), clip)
    y2 <- min(max(y[t - 2], -clip), clip)
    g <- switch(k,
                y1,
                (y1 * y1 - 1) / sq2,
                sq2 * cos(4 * pi * stats::pnorm(y1)),
                y1 * y2)
    y[t] <- e[t] + a * g
  }
  y
}

# ------------------------------------------------------------------ main study (dgps.py)
NULL_DGPS <- list(
  "IID-N"  = function(T, draw = rng_draws()) draw$norm(T),
  "IID-t3" = function(T, draw = rng_draws()) draw$t(T, 3),
  "GARCH"  = function(T, draw = rng_draws())
    drop_burn(garch_filter(draw$norm(T + BURN), 0.001, 0.09, 0.89, 0)),
  "GJR"    = function(T, draw = rng_draws())
    drop_burn(garch_filter(draw$norm(T + BURN), 0.001, 0.02, 0.89, 0.14)),
  "ARCH"   = function(T, draw = rng_draws())
    drop_burn(garch_filter(draw$norm(T + BURN), 0.5, 0.5, 0, 0)),
  "SV"     = function(T, draw = rng_draws()) {
    e <- draw$norm(T + BURN)
    h <- ar1_filter(0.32 * draw$norm(T + BURN), 0.936)
    drop_burn(e * exp(h))
  },
  "PROD"   = function(T, draw = rng_draws()) {
    e <- draw$norm(T + 1)
    e[-1] * e[-(T + 1)]
  }
)

ALT_DGPS <- list(
  "AR"       = function(T, draw = rng_draws()) drop_burn(ar1_filter(draw$norm(T + BURN), 0.2)),
  "NDAR"     = function(T, draw = rng_draws()) {
    e <- draw$norm(T + BURN)
    x <- ar1_filter(draw$norm(T + BURN), 0.85)
    n <- T + BURN
    y <- e
    y[-1] <- y[-1] + (x[-1] - x[-n])
    drop_burn(y)
  },
  "TAR"      = function(T, draw = rng_draws()) drop_burn(tar_filter(draw$norm(T + BURN))),
  "EXP"      = function(T, draw = rng_draws()) drop_burn(expar_filter(draw$norm(T + BURN), 0.6)),
  "BIL-I"    = function(T, draw = rng_draws()) drop_burn(bilinear_filter(draw$norm(T + BURN), 0.15, 0.05)),
  "BIL-II"   = function(T, draw = rng_draws()) drop_burn(bilinear_filter(draw$norm(T + BURN), 0.25, 0.15)),
  "NLMA"     = function(T, draw = rng_draws()) {
    e <- draw$norm(T + 2)
    e[2:(T + 1)] * e[1:T] * (e[1:T] + e[3:(T + 2)] + 1)
  },
  "NLMA-SQ"  = function(T, draw = rng_draws()) {
    e <- draw$norm(T + 1)
    e[-1] - 0.6 * (e[-(T + 1)]^2 - 1)
  },
  "ARCH-M"   = function(T, draw = rng_draws()) drop_burn(archm_filter(draw$norm(T + BURN), 0.4, 0.5, 0.5)),
  "SIN"      = function(T, draw = rng_draws()) drop_burn(sinar_filter(draw$norm(T + BURN), 0.6, 3)),
  "NLMA-X"   = function(T, draw = rng_draws()) {
    e <- draw$norm(T + 2)
    e[3:(T + 2)] + 0.5 * e[2:(T + 1)] * e[1:T]
  },
  "BIL-X"    = function(T, draw = rng_draws()) drop_burn(bilinear_filter(draw$norm(T + BURN), 0, 0.5)),
  "LOGISTIC" = function(T, draw = rng_draws()) {
    x0 <- draw$beta(1, 0.5, 0.5)
    logistic_map(x0, T + 50)[-(1:50)]
  }
)

ALL_DGPS <- c(NULL_DGPS, ALT_DGPS)

# ------------------------------------------------------------------ heavy-tail study (run_ablation.py)
t3_std <- function(n, draw) draw$t(n, 3) / sqrt(3)     # standardised Student t_3

HEAVY_DGPS <- list(
  # martingale difference sequences
  "IID-t3"   = function(T, draw = rng_draws()) t3_std(T, draw),
  "IID-t2.2" = function(T, draw = rng_draws()) draw$t(T, 2.2),
  "IID-t1.5" = function(T, draw = rng_draws()) draw$t(T, 1.5),
  "GARCH-t5" = function(T, draw = rng_draws())
    drop_burn(garch_filter(draw$t(T + BURN, 5) / sqrt(5 / 3), 0.001, 0.09, 0.89, 0)),
  "SV"       = NULL_DGPS[["SV"]],
  # alternatives with heavy tails
  "AR-t3"    = function(T, draw = rng_draws()) drop_burn(ar1_filter(t3_std(T + BURN, draw), 0.2)),
  "TAR-t3"   = function(T, draw = rng_draws()) drop_burn(tar_filter(t3_std(T + BURN, draw))),
  "EXP-t3"   = function(T, draw = rng_draws()) drop_burn(expar_filter(t3_std(T + BURN, draw), 0.6)),
  "SIGN-t3"  = function(T, draw = rng_draws()) drop_burn(sign_ar_filter(t3_std(T + BURN, draw), 0.2)),
  "MOM-SV"   = function(T, draw = rng_draws()) {
    e <- draw$norm(T + BURN)
    h <- ar1_filter(0.32 * draw$norm(T + BURN), 0.936)
    drop_burn(mom_sv_filter(e, h, 0.15))
  },
  "AR-ARCH"  = function(T, draw = rng_draws()) drop_burn(ar_arch_filter(draw$norm(T + BURN), 0.15, 0.5, 0.5)),
  # the same alternatives with Gaussian innovations
  "AR-N"     = function(T, draw = rng_draws()) drop_burn(ar1_filter(draw$norm(T + BURN), 0.2)),
  "TAR-N"    = function(T, draw = rng_draws()) drop_burn(tar_filter(draw$norm(T + BURN))),
  "EXP-N"    = function(T, draw = rng_draws()) drop_burn(expar_filter(draw$norm(T + BURN), 0.6)),
  "SIGN-N"   = function(T, draw = rng_draws()) drop_burn(sign_ar_filter(draw$norm(T + BURN), 0.2))
)
HEAVY_NULLS <- c("IID-t3", "IID-t2.2", "IID-t1.5", "GARCH-t5", "SV")

# ------------------------------------------------------------------ local alternatives (run_local_mc.py)
# Y_t = eps_t + (c / sqrt(T)) g(Y_{t-1}, Y_{t-2}); 200 burn-in observations.
local_dgp <- function(T, c, kind = LOCAL_KINDS, draw = rng_draws()) {
  kind <- match.arg(kind)
  local_filter(draw$norm(T + 200), c / sqrt(T), kind)[-(1:200)]
}

# ------------------------------------------------------------------ Escanciano-Mayoral Table 1 (em_validate.py)
# Called with T = n + 1, as in em_validate.py (the test uses the n pairs (Y_{t-1}, Y_t)).
EMV_DGPS <- list(
  "IID"   = function(T, draw = rng_draws()) draw$norm(T),
  "GARCH" = function(T, draw = rng_draws())
    drop_burn(garch_filter(draw$norm(T + BURN), 0.001, 0.01, 0.90, 0)),
  "SV"    = NULL_DGPS[["SV"]],
  "NLMA"  = ALT_DGPS[["NLMA"]],
  "BIL"   = ALT_DGPS[["BIL-I"]],
  "SETAR" = ALT_DGPS[["TAR"]],
  "EXP"   = ALT_DGPS[["EXP"]]
)
