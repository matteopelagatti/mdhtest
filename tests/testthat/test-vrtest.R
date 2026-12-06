# Cross-check with the CRAN package vrtest (SPEC 5, test 5; see
# dev/reference/R/validate_against_vrtest.R). vrtest may be archived on CRAN; it can be
# installed from github.com/cran/vrtest.

test_that("AQ, AVR, DL and GS statistics equal those of vrtest", {
  skip_if_not_installed("vrtest")
  set.seed(31)
  e <- rnorm(301)
  series <- list(iid = rnorm(250), arch = e[-1] * sqrt(0.5 + 0.4 * e[-301]^2),
                 nlma = e[-1] + 0.8 * e[-301]^2 - 0.8)
  for (nm in names(series)) {
    y <- series[[nm]]
    aq <- vrtest::Auto.Q(y, lags = 10)
    expect_equal(unname(mdh_aq(y)$statistic), aq$Stat, tolerance = 1e-8, info = nm)
    expect_equal(mdh_aq(y)$p.value, aq$Pvalue, tolerance = 1e-8, info = nm)
    expect_equal(unname(mdh_avr(y, B = 9)$statistic), vrtest::Auto.VR(y - mean(y))$stat,
                 tolerance = 1e-8, info = nm)
    for (p in 1:2) {
      dl <- vrtest:::DLtest(as.matrix(y), p)
      r <- mdh_dl(y, p, B = 9)
      expect_equal(r$table["CvM", "statistic"], dl$Cpstat, tolerance = 1e-8, info = nm)
      expect_equal(r$table["KS", "statistic"], dl$Kpstat, tolerance = 1e-8, info = nm)
    }
    # GS statistic: the first block of vrtest::Gen.Spec.Test
    n <- length(y); ec <- y - mean(y); v <- var(ec); y1 <- y[1:(n - 1)]
    K <- vrtest:::compweexp(y1)
    ref <- 0
    for (j in 1:(n - 1))
      ref <- ref + drop(t(ec[(1 + j):n]) %*% K[1:(n - j), 1:(n - j)] %*% ec[(1 + j):n]) /
        ((j * pi)^2 * (n - j + 1))
    expect_equal(unname(mdh_gs(y, B = 9)$statistic), ref / v, tolerance = 1e-8, info = nm)
  }
})
