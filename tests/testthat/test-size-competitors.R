# Size sanity (SPEC 5, test 4) for the bootstrap competitors: 200 IID-N series, T = 200,
# B = 99; the rejection rate at 5% must lie in [0.01, 0.10].

test_that("the bootstrap competitors have sensible size", {
  skip_on_cran()
  set.seed(20261207)
  R <- 200; T <- 200
  p <- matrix(NA_real_, R, 4, dimnames = list(NULL, c("AVR", "DL1", "DL2", "GS")))
  for (i in seq_len(R)) {
    y <- rnorm(T)
    W <- mdh_weights(99, T, "mammen")
    p[i, "AVR"] <- mdh_avr(y, B = 99)$p.value
    p[i, "DL1"] <- mdh_dl(y, 1, weights = W)$p.value
    p[i, "DL2"] <- mdh_dl(y, 2, weights = W)$p.value
    p[i, "GS"] <- mdh_gs(y, weights = W)$p.value
  }
  rej <- colMeans(p < 0.05)
  for (nm in names(rej)) {
    expect_gte(rej[[nm]], 0.01, label = nm)
    expect_lte(rej[[nm]], 0.10, label = nm)
  }
})
