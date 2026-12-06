# Rank/spline regression test: statistics and wild bootstrap (paper Sections 2-4).
#
# Ported from dev/reference/R/ref_impl.R, which reproduces the Python reference of the paper
# on the golden values to 1e-8. Keep the numerics, function names, arguments and output names
# unchanged: the golden tests and the paper scripts (inst/paper) depend on them.

# yv: response (t = M+1..T); X: design with intercept; null "zero" (H0^(0)) or
# "mean" (H0^(mu)); V: B x N matrix of bootstrap weights (Rademacher) or NULL.
# Returns statistics, asymptotic p-values and bootstrap p-values.
reg_core <- function(yv, X, null = c("zero", "mean"), V = NULL, wald_boot = TRUE) {
  null <- match.arg(null)
  N <- length(yv)
  Q <- orth_basis(X)
  r <- ncol(Q)
  zero <- null == "zero"
  e0 <- if (zero) yv else yv - mean(yv)
  df0 <- if (zero) N else N - 1
  rss0 <- sum(e0^2)
  proj <- drop(crossprod(Q, yv))
  resid <- yv - drop(Q %*% proj)
  rss1 <- sum(resid^2)
  df1 <- N - r
  d <- df0 - df1
  F <- ((rss0 - rss1) / d) / (rss1 / df1)
  LR <- N * log(rss0 / rss1)
  # tested directions: all of col(X) under H0^(0); its part orthogonal to 1 under H0^(mu)
  if (zero) {
    Qt <- Q
  } else {
    a <- drop(crossprod(Q, rep(1, N))); a <- a / sqrt(sum(a^2))
    Qt <- Q %*% complement_basis(a)
  }
  # HC3 Wald (MacKinnon-White), computed in the orthonormal basis
  h <- pmin(pmax(rowSums(Q^2), 0), 0.9999)
  om2 <- (resid / (1 - h))^2
  S0 <- drop(crossprod(Qt, e0))
  Vq <- crossprod(Qt * sqrt(om2))
  W <- drop(S0 %*% solve(Vq, S0))
  # robust score statistic LM = 1'P_A 1, A = diag(e0) Qt
  Qa <- orth_basis(Qt * e0)
  LM <- sum(colSums(Qa)^2)
  out <- list(N = N, d = d, df1 = df1, F = F, LR = LR, Wald = W, LM = LM,
              p_F_asy = pf(F, d, df1, lower.tail = FALSE),
              p_LR_asy = pchisq(LR, d, lower.tail = FALSE),
              p_Wald_asy_F = pf(W / d, d, df1, lower.tail = FALSE),
              p_Wald_asy_chisq = pchisq(W, d, lower.tail = FALSE),
              p_LM_asy = pchisq(LM, d, lower.tail = FALSE))
  if (!is.null(V)) {
    stopifnot(ncol(V) == N)
    Es <- V * rep(e0, each = nrow(V))                    # rows: v_b * e0
    EQ <- Es %*% Q
    rss0_s <- if (zero) rep(rss0, nrow(V)) else rss0 - rowSums(Es)^2 / N
    rss1_s <- rss0 - rowSums(EQ^2)
    F_s <- ((rss0_s - rss1_s) / d) / (rss1_s / df1)
    LM_s <- rowSums((V %*% Qa)^2)
    out$p_F_boot <- mean(F_s >= F)
    out$p_LM_boot <- mean(LM_s >= LM - 1e-12)
    out$mean_F_boot <- mean(F_s); out$mean_LM_boot <- mean(LM_s)
    out$F_boot <- F_s; out$LM_boot <- LM_s
    if (wald_boot) {
      St <- if (zero) EQ else Es %*% Qt
      Rs <- Es - EQ %*% t(Q)                              # residuals of Y* on X
      W_s <- vapply(seq_len(nrow(V)), function(b) {
        w <- (Rs[b, ] / (1 - h))^2
        Mb <- crossprod(Qt * sqrt(w))
        drop(St[b, ] %*% solve(Mb, St[b, ]))
      }, numeric(1))
      out$p_Wald_boot <- mean(W_s >= W)
      out$Wald_boot <- W_s
    }
  }
  out
}
