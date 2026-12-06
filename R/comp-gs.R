# Generalized spectral test of Escanciano and Velasco (2006).
#
# Ported from dev/reference/R/ref_impl.R, which reproduces the Python reference of the paper
# on the golden values to 1e-8. Keep the numerics, function names, arguments and output names
# unchanged: the golden tests and the paper scripts (inst/paper) depend on them.

# D_n^2 = sum_{j=1}^{n-1} (j pi)^-2 (n-j+1)^-1 e[j+1:n]' K e[j+1:n] / var(e), with the
# Gaussian kernel K[s,t] = exp(-(y_s - y_t)^2 / 2) of the raw lagged values. Computed by a
# trapezoid Fourier representation of the kernel and FFT cross-correlations (O(M n log n)).
gs_nodes <- function(y1, tol_arg = 6.5) {
  D <- max(y1) - min(y1)
  h <- 2 * pi / (D + tol_arg)
  M <- ceiling(tol_arg / h)
  x <- h * (0:M)
  w <- 2 * h * dnorm(x); w[1] <- h * dnorm(0)
  list(x = x, w = w)
}

gs_quadforms <- function(Emat, y1) {
  # Emat: n x m matrix (columns are series e); returns the m quadratic forms
  Emat <- as.matrix(Emat); n <- nrow(Emat)
  nd <- gs_nodes(y1)
  L <- 2^ceiling(log2(2 * n - 1))
  FE <- mvfft(rbind(Emat, matrix(0, L - n, ncol(Emat))))
  j <- 1:(n - 1)
  a <- 1 / ((j * pi)^2 * (n - j + 1))
  out <- numeric(ncol(Emat))
  for (m in seq_along(nd$x)) {
    for (f in c("cos", "sin")) {
      if (f == "sin" && nd$x[m] == 0) next
      g <- if (f == "cos") cos(nd$x[m] * y1) else sin(nd$x[m] * y1)
      Fg <- Conj(fft(c(g, rep(0, L - length(g)))))
      R <- Re(mvfft(FE * Fg, inverse = TRUE))[2:n, , drop = FALSE] / L
      out <- out + nd$w[m] * colSums(a * R^2)
    }
  }
  out
}

gs_core <- function(y, W = NULL) {
  n <- length(y); e <- y - mean(y); y1 <- y[1:(n - 1)]
  if (is.null(W)) {
    q <- gs_quadforms(matrix(e), y1)
    return(list(stat = q / var(e)))
  }
  Eb <- W * rep(e, each = nrow(W)); Eb <- Eb - rowMeans(Eb)
  q <- gs_quadforms(cbind(e, t(Eb)), y1)
  list(stat = q[1] / var(e), p_boot = mean(q[-1] > q[1]), stat_boot = q[-1] / var(e))
}

gs_stat_direct <- function(y) {                       # O(n^3); for validation only
  n <- length(y); e <- y - mean(y); v <- var(e); y1 <- y[1:(n - 1)]
  K <- exp(-0.5 * outer(y1, y1, "-")^2)
  tot <- 0
  for (j in 1:(n - 1)) {
    ej <- e[(j + 1):n]
    tot <- tot + drop(ej %*% K[1:(n - j), 1:(n - j)] %*% ej) / ((j * pi)^2 * (n - j + 1))
  }
  tot / v
}
