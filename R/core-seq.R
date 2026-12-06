# Sequential tests SEQ1 and SEQ2 (paper Section 5).
#
# Ported from dev/reference/R/ref_impl.R, which reproduces the Python reference of the paper
# on the golden values to 1e-8. Keep the numerics, function names, arguments and output names
# unchanged: the golden tests and the paper scripts (inst/paper) depend on them.

seq_design_ref <- function(y, spec = c("SEQ1", "SEQ2")) {
  spec <- match.arg(spec)
  if (spec == "SEQ1") {
    Y <- y[-1]; u1 <- ranks01(y[-length(y)])
    return(list(Y = Y, Z = sapply(1:8, function(j) leg01(u1, j)), blocks = rep(1L, 8), lag = 1L))
  }
  T <- length(y)
  Y <- y[3:T]; u1 <- ranks01(y[2:(T - 1)]); u2 <- ranks01(y[1:(T - 2)])
  cols <- list(); blocks <- integer(0)
  for (deg in 1:4) {
    for (i in deg:0) cols[[length(cols) + 1]] <- leg01(u1, i) * leg01(u2, deg - i)
    blocks <- c(blocks, deg + 1L)
  }
  list(Y = Y, Z = do.call(cbind, cols), blocks = blocks, lag = 2L)
}

seq_core <- function(Y, Z, blocks, V = NULL) {
  e <- Y - mean(Y)
  Zc <- sweep(Z, 2, colMeans(Z))
  A <- Zc * e
  L <- t(chol(crossprod(A)))                           # lower triangular, A'A = L L'
  D <- cumsum(blocks)
  eta <- forwardsolve(L, drop(crossprod(Zc, e)))
  lm <- cumsum(eta^2)[D]
  an_v <- (lm - D) / sqrt(2 * D)
  out <- list(N = length(Y), K = D[length(D)], AN = max(an_v), OS = max(lm / D),
              LMall = lm[length(lm)], k_AN = which.max(an_v), LM_profile = lm)
  if (!is.null(V)) {
    Sb <- crossprod(Zc, t(V * rep(e, each = nrow(V))))  # K x B
    etab <- forwardsolve(L, Sb)
    lmb <- apply(etab^2, 2, cumsum)[D, , drop = FALSE]  # length(D) x B
    anb <- apply((lmb - D) / sqrt(2 * D), 2, max)
    osb <- apply(lmb / D, 2, max)
    out$p_AN_boot <- mean(anb >= out$AN)
    out$p_OS_boot <- mean(osb >= out$OS)
    out$p_LMall_boot <- mean(lmb[nrow(lmb), ] >= out$LMall)
    out$mean_AN_boot <- mean(anb)
    out$AN_boot <- anb; out$OS_boot <- osb; out$LMall_boot <- lmb[nrow(lmb), ]
  }
  out
}

# Asymptotic null law of AN and OS: partial sums of independent chi-square
# increments with the block sizes as degrees of freedom (Theorem 5), by simulation.
seq_null_law <- function(blocks, nsim = 2e5) {
  D <- cumsum(blocks)
  zz <- matrix(rnorm(nsim * D[length(D)]), nsim)
  lm <- t(apply(zz^2, 1, cumsum))[, D, drop = FALSE]
  list(AN = sort(apply(sweep(sweep(lm, 2, D), 2, sqrt(2 * D), "/"), 1, max)),
       OS = sort(apply(sweep(lm, 2, D, "/"), 1, max)))
}
