# Data-driven smooth test of Escanciano and Mayoral (2010).
#
# Ported from dev/reference/R/ref_impl.R, which reproduces the Python reference of the paper
# on the golden values to 1e-8. Keep the numerics, function names, arguments and output names
# unchanged: the golden tests and the paper scripts (inst/paper) depend on them.

em_core <- function(y, m0 = 3, d = NULL, q = 2.4, center = FALSE, form = c("eq18", "eq4")) {
  form <- match.arg(form)
  if (center) y <- y - mean(y)
  Y <- y[-1]; X <- y[-length(y)]; n <- length(Y)
  if (is.null(d)) d <- if (n < 150) 5 else if (n < 250) 8 else 11
  s2 <- mean(Y^2)
  o <- order(X, method = "radix")                      # stable
  Ys <- Y[o]
  R <- cumsum(Ys) / sqrt(s2 * n)
  tau2 <- cumsum(Ys^2) / (s2 * n)
  w <- (seq_len(d) - 0.5) * pi
  eps <- if (form == "eq4") {
    w * sqrt(2) / (s2 * n) * drop((Ys^2 * R) %*% sin(outer(tau2, w)))
  } else {
    sqrt(2) / sqrt(s2 * n) * drop(Ys %*% cos(outer(tau2, w)))
  }
  Tm <- cumsum(eps^2)
  m <- seq_len(d)
  pen <- if (max(abs(eps)) > sqrt(q * log(n))) 2 * m else 2 * m * log(n)
  L <- ifelse(m >= m0, Tm - pen, -Inf)
  mt <- which.max(L)
  list(d = d, m = mt, T_dd = Tm[mt], p_dd = pchisq(Tm[mt], m0, lower.tail = FALSE),
       T_m0 = Tm[m0], p_m0 = pchisq(Tm[m0], m0, lower.tail = FALSE), eps = eps)
}
