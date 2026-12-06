# Automatic portmanteau test of Escanciano and Lobato (2009).
#
# Ported from dev/reference/R/ref_impl.R, which reproduces the Python reference of the paper
# on the golden values to 1e-8. Keep the numerics, function names, arguments and output names
# unchanged: the golden tests and the paper scripts (inst/paper) depend on them.

aq_core <- function(y, max_lag = 10, q = 2.4) {
  T <- length(y); d <- y - mean(y); d2 <- d^2
  gam <- vapply(1:max_lag, function(j) sum(d[(j + 1):T] * d[1:(T - j)]) / T, 0)
  tau <- vapply(1:max_lag, function(j) sum(d2[(j + 1):T] * d2[1:(T - j)]) / (T - j), 0)
  ac3 <- gam^2 / tau
  BP <- T * cumsum(ac3)
  pin <- if (sqrt(T) * sqrt(max(ac3)) <= sqrt(q * log(T))) log(T) else 2
  p_sel <- which.max(BP - (1:max_lag) * pin)
  list(stat = BP[p_sel], p = pchisq(BP[p_sel], 1, lower.tail = FALSE), lag = p_sel)
}
