# Asymptotic null laws of the sequential statistics AN and OS (SPEC 3.2; paper Theorem 5):
# partial sums of independent chi-square increments with the block sizes as degrees of
# freedom, simulated with 1e6 draws. Stored thinned in R/sysdata.rda as (x, s): order
# statistics x and the share s of draws >= x; every 100th order statistic, every 10th in the
# upper 1%, and all of the largest 100, so p-values have a resolution of 1e-4 (1e-5 below
# 0.01), well within the simulation error of 1e6 draws.
#
#   Rscript data-raw/seq_null_laws.R        (from the package root)

simulate_law <- function(blocks, nsim) {
  D <- cumsum(blocks)
  K <- D[length(D)]
  lm <- matrix(0, nsim, length(D))
  acc <- numeric(nsim)
  j <- 1L
  for (i in seq_len(K)) {               # column by column: no nsim x K matrix kept
    acc <- acc + stats::rnorm(nsim)^2
    if (i == D[j]) { lm[, j] <- acc; j <- j + 1L }
  }
  list(AN = sort(apply(sweep(sweep(lm, 2, D), 2, sqrt(2 * D), "/"), 1, max)),
       OS = sort(apply(sweep(lm, 2, D, "/"), 1, max)))
}

thin <- function(v) {
  n <- length(v)
  idx <- sort(unique(c(seq(1, n, by = 100), seq(n - 9999, n, by = 10), (n - 99):n)))
  list(x = v[idx], s = (n - idx + 1) / n)
}

set.seed(20261206, kind = "Mersenne-Twister", normal.kind = "Inversion")
nsim <- 1e6
seq_null_laws <- lapply(list(SEQ1 = rep(1L, 8), SEQ2 = 2:5), function(b) {
  law <- simulate_law(b, nsim)
  list(AN = thin(law$AN), OS = thin(law$OS), blocks = b, nsim = nsim)
})
usethis::use_data(seq_null_laws, internal = TRUE, overwrite = TRUE, compress = "xz")
