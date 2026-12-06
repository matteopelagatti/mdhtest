# Automatic variance ratio test of Choi (1999) with the wild bootstrap of Kim (2009).
#
# Ported from dev/reference/R/ref_impl.R, which reproduces the Python reference of the paper
# on the golden values to 1e-8. Keep the numerics, function names, arguments and output names
# unchanged: the golden tests and the paper scripts (inst/paper) depend on them.

qs_kernel <- function(x) {
  a <- 6 * pi * x / 5
  25 / (12 * pi^2 * x^2) * (sin(a) / a - cos(a))
}

# Statistic for each column of Ymat (columns are series, already demeaned if wanted)
avr_stat_cols <- function(Ymat) {
  Ymat <- as.matrix(Ymat); T <- nrow(Ymat)
  y0 <- Ymat[1:(T - 2), , drop = FALSE]; y1 <- Ymat[2:(T - 1), , drop = FALSE]
  alpha <- colSums(y0 * y1) / colSums(y0^2)          # as vrtest::AR1 (drops last obs)
  lq <- 1.3221 * ((4 * alpha^2 / (1 - alpha)^4) * T)^0.2
  L <- 2^ceiling(log2(2 * T))
  Fz <- mvfft(rbind(Ymat, matrix(0, L - T, ncol(Ymat))))
  acov <- Re(mvfft(Fz * Conj(Fz), inverse = TRUE))[1:T, , drop = FALSE] / L
  rho <- sweep(acov[-1, , drop = FALSE], 2, acov[1, ], "/")
  i <- 1:(T - 1)
  k <- qs_kernel(outer(i, lq, "/"))
  vrsum <- 1 + 2 * colSums(k * rho)
  list(stat = sqrt(T / lq) * (vrsum - 1) / sqrt(2), vrsum = vrsum, lq = lq)
}

avr_core <- function(y, W = NULL, demean = TRUE) {
  yd <- if (demean) y - mean(y) else y
  s <- avr_stat_cols(yd)
  out <- list(stat = s$stat, vrsum = s$vrsum, lq = s$lq)
  if (!is.null(W)) {
    sb <- avr_stat_cols(t(W) * yd)$stat
    out$p_boot <- mean(abs(sb) > abs(s$stat))
    out$mean_abs_boot <- mean(abs(sb))
    out$stat_boot <- sb
  }
  out
}
