# Ranks, B-spline and Legendre bases, lag matrices and regression designs (paper Section 2).
#
# Ported from dev/reference/R/ref_impl.R, which reproduces the Python reference of the paper
# on the golden values to 1e-8. Keep the numerics, function names, arguments and output names
# unchanged: the golden tests and the paper scripts (inst/paper) depend on them.

# Normalised ranks (empirical copula transform), mid-ranks for ties.
ranks01 <- function(x) rank(x, ties.method = "average") / (length(x) + 1)

# Cubic B-spline basis on [0, 1] with k columns: k - 3 equally spaced interior
# knots, boundary knots 0 and 1, first basis function dropped so that
# span{1, basis} is the spline space. For k = 3: cubic polynomials.
bs01 <- function(u, k = 3) {
  stopifnot(k >= 3)
  n_int <- k - 3
  inner <- if (n_int > 0) seq(0, 1, length.out = n_int + 2)[-c(1, n_int + 2)] else numeric(0)
  knots <- c(rep(0, 4), inner, rep(1, 4))
  u <- pmin(pmax(u, 0), 1)
  B <- splines::splineDesign(knots, x = u, ord = 4, outer.ok = TRUE)
  B[, -1, drop = FALSE]
}

# Orthonormal shifted Legendre polynomial of degree m on [0, 1]:
# P_m(u) = sqrt(2m + 1) * Legendre_m(2u - 1); P_0 = 1.
leg01 <- function(u, m) {
  if (m == 0) return(rep(1, length(u)))
  x <- 2 * u - 1
  p0 <- rep(1, length(x)); p1 <- x
  if (m > 1) for (n in 1:(m - 1)) {
    p2 <- ((2 * n + 1) * x * p1 - n * p0) / (n + 1)
    p0 <- p1; p1 <- p2
  }
  sqrt(2 * m + 1) * p1
}

default_lags <- function(T) seq_len(max(1L, floor(T^0.3)))

# Response y_t, t = M+1..T, and matrix of lagged values (one column per lag).
lag_matrix <- function(y, lags) {
  M <- max(lags); T <- length(y)
  list(y = y[(M + 1):T],
       Z = sapply(lags, function(l) y[(M + 1 - l):(T - l)]),
       M = M)
}

# Design matrix with intercept in column 1 (paper Section 2.3).
#   additive   (A):  b(U_1), ..., b(U_p)
#   tensor     (T):  additive + all pairwise products of the additive columns
#                    (including products of two columns of the same lag)
#   cross      (Tx): additive + products of columns of different lags only
#   projection (R):  b(rank(beta_j' U)), j = 1..q, directions beta (p x q)
mdh_design_matrix <- function(Z, design = "additive", k = 3, directions = NULL) {
  Z <- as.matrix(Z); N <- nrow(Z); p <- ncol(Z)
  U <- apply(Z, 2, ranks01)
  if (!is.matrix(U)) U <- matrix(U, ncol = p)
  if (design == "projection") {
    P <- U %*% directions
    blocks <- lapply(seq_len(ncol(P)), function(j) bs01(ranks01(P[, j]), k))
    return(cbind(1, do.call(cbind, blocks)))
  }
  blocks <- lapply(seq_len(p), function(i) bs01(U[, i], k))
  base <- do.call(cbind, blocks)
  if (design == "additive" || (design == "cross" && p == 1))
    return(cbind(1, base))
  if (design == "tensor") {
    if (ncol(base) < 2) return(cbind(1, base))
    ij <- which(upper.tri(diag(ncol(base))), arr.ind = TRUE)
    ij <- ij[order(ij[, 1], ij[, 2]), , drop = FALSE]          # row-major: (1,2),(1,3),...
    return(cbind(1, base, base[, ij[, 1], drop = FALSE] * base[, ij[, 2], drop = FALSE]))
  }
  if (design == "cross") {
    inter <- list()
    for (a in seq_len(p - 1)) for (b in (a + 1):p) {
      Ba <- blocks[[a]]; Bb <- blocks[[b]]
      # column order: for each column i of Ba, all columns j of Bb (as numpy reshape)
      inter[[length(inter) + 1]] <- do.call(cbind, lapply(seq_len(ncol(Ba)),
                                            function(i) Ba[, i] * Bb))
    }
    return(cbind(1, base, do.call(cbind, inter)))
  }
  stop("unknown design")
}

# Orthonormal basis of the column space (rank-revealing).
orth_basis <- function(X, tol = 1e-10) {
  s <- svd(X)
  s$u[, s$d > tol * s$d[1], drop = FALSE]
}

# Orthonormal basis of the orthogonal complement of the unit vector a in R^r.
complement_basis <- function(a) {
  r <- length(a)
  svd(diag(r) - tcrossprod(a))$u[, seq_len(r - 1), drop = FALSE]
}
