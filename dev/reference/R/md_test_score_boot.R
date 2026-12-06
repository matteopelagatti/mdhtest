# Wild bootstrap of the robust score statistic for the martingale difference test:
# a drop-in sketch for doobr (not part of the package).
#
#   LM  = 1' P_A 1,   LM* = v' P_A v,   P_A = projection on the columns of A,
#   A   = rows  y~_t * z_t'   (null residuals times test regressors),
#   v   = Rademacher signs.
#
# y_vec : response (as built by doobr's internal helper), X : design matrix with
# intercept in the first column (regressors = splines of the ranks of the lags).
md_score_boot <- function(y_vec, X, zero_mean = TRUE, B = 499L, V = NULL) {
  N <- length(y_vec)
  if (zero_mean) {
    e0 <- y_vec
    Z <- X
  } else {
    e0 <- y_vec - mean(y_vec)
    Z <- sweep(X[, -1, drop = FALSE], 2, colMeans(X[, -1, drop = FALSE]))
  }
  qa <- qr.Q(qr(Z * e0))                       # orthonormal basis of col(A)
  lm_obs <- sum(colSums(qa)^2)                 # 1' P_A 1
  if (is.null(V)) V <- matrix(sample(c(-1, 1), B * N, replace = TRUE), nrow = B)
  lm_star <- rowSums((V %*% qa)^2)             # v' P_A v
  list(statistic = lm_obs, p.value = mean(lm_star >= lm_obs),
       p.chisq = stats::pchisq(lm_obs, df = ncol(Z), lower.tail = FALSE))
}

# self-test against the Python implementation (files written by validate_score_boot.py)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1) {
  d <- args[1]
  y <- scan(file.path(d, "y.csv"), quiet = TRUE)
  X <- as.matrix(read.csv(file.path(d, "X.csv"), header = FALSE))
  V <- as.matrix(read.csv(file.path(d, "V.csv"), header = FALSE))
  for (zm in c(TRUE, FALSE)) {
    r <- md_score_boot(y, X, zero_mean = zm, V = V)
    cat(sprintf("zero_mean=%s  LM=%.10f  p_boot=%.10f  p_chisq=%.10f\n", zm, r$statistic, r$p.value, r$p.chisq))
  }
}
