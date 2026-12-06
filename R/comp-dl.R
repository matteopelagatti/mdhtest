# Test of Dominguez and Lobato (2003).
#
# Ported from dev/reference/R/ref_impl.R, which reproduces the Python reference of the paper
# on the golden values to 1e-8. Keep the numerics, function names, arguments and output names
# unchanged: the golden tests and the paper scripts (inst/paper) depend on them.
#
# Performance (SPEC 3.5): for p = 1 the marked sums c_j = sum_{i: Z_i <= Z_j} e_i are computed
# by sorting (O(n log n) per series) instead of the (n - p)^2 dominance matrix; ties are handled
# as in the dominance definition (every member of a tie group gets the sum up to the last
# member). For p >= 2 the dominance matrix is used and the bootstrap is processed in chunks.

dl_dominance <- function(ym, p) {
  n <- length(ym)
  Z <- sapply(1:p, function(k) ym[(p - k + 1):(n - k)])
  Z <- matrix(Z, ncol = p)
  A <- matrix(TRUE, n - p, n - p)
  for (k in 1:p) A <- A & outer(Z[, k], Z[, k], ">=")  # A[j, i] = 1(Z_i <= Z_j)
  A * 1
}

# Marked sums for p = 1 by sorting. z: conditioning values (length m); E: vector of length m
# or B x m matrix (rows are series). Returns c (length m) or a B x m matrix, in sorted order of
# z (the order is irrelevant for the CvM and KS functionals).
dl_sorted_sums <- function(E, z) {
  o <- order(z, method = "radix")
  last <- findInterval(z[o], z[o])                     # last index of each tie group
  if (is.null(dim(E))) return(cumsum(E[o])[last])
  CS <- apply(t(E[, o, drop = FALSE]), 2, cumsum)       # m x B
  if (is.null(dim(CS))) CS <- matrix(CS, nrow = 1)
  t(CS[last, , drop = FALSE])
}

dl_core <- function(y, p = 1, W = NULL, chunk = 100L) {
  ym <- y - mean(y); n <- length(ym)
  e <- ym[(p + 1):n]
  A <- if (p == 1) NULL else dl_dominance(ym, p)
  c0 <- if (p == 1) dl_sorted_sums(e, ym[1:(n - 1)]) else drop(A %*% e)
  s2 <- sum(ym^2) / (n - p)
  out <- list(Cp = sum(c0^2) / (s2 * (n - p)^2),
              Kp = max(abs(c0)) / sqrt(n - p) / sqrt(s2))
  if (!is.null(W)) {
    Wc <- W - rowMeans(W)
    Ys <- Wc * rep(ym, each = nrow(W))
    Ys <- Ys - rowMeans(Ys)
    Es <- Ys[, (p + 1):n, drop = FALSE]
    s2s <- rowSums(Ys^2) / (n - p)
    Cps <- Kps <- numeric(nrow(W))
    for (st in seq(1L, nrow(W), by = chunk)) {         # indicators held fixed
      rows <- st:min(nrow(W), st + chunk - 1L)
      cs <- if (p == 1) dl_sorted_sums(Es[rows, , drop = FALSE], ym[1:(n - 1)])
            else Es[rows, , drop = FALSE] %*% t(A)
      Cps[rows] <- rowSums(cs^2) / (s2s[rows] * (n - p)^2)
      Kps[rows] <- apply(abs(cs), 1, max) / sqrt(n - p) / sqrt(s2s[rows])
    }
    out$p_Cp_boot <- mean(Cps > out$Cp); out$p_Kp_boot <- mean(Kps > out$Kp)
    out$mean_Cp_boot <- mean(Cps); out$mean_Kp_boot <- mean(Kps)
    out$Cp_boot <- Cps; out$Kp_boot <- Kps
  }
  out
}

# Bootstrap as coded in vrtest::DL.test: the statistic is recomputed on each bootstrap series
# (y - mean(y)) * (w_b - mean(w_b)), conditioning indicators included. Slow; optional.
dl_core_recompute <- function(y, p = 1, W) {
  obs <- dl_core(y, p)
  ym <- y - mean(y)
  bs <- vapply(seq_len(nrow(W)), function(b) {
    r <- dl_core(ym * (W[b, ] - mean(W[b, ])), p)
    c(r$Cp, r$Kp)
  }, numeric(2))
  c(obs, list(p_Cp_boot = mean(abs(bs[1, ]) > abs(obs$Cp)),
              p_Kp_boot = mean(abs(bs[2, ]) > abs(obs$Kp)),
              mean_Cp_boot = mean(bs[1, ]), mean_Kp_boot = mean(bs[2, ]),
              Cp_boot = bs[1, ], Kp_boot = bs[2, ]))
}
