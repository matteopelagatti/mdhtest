# Size sanity (SPEC 5, test 4): 200 IID-N series, T = 200, B = 99; the rejection rate at 5%
# must lie in [0.01, 0.10].

test_that("the bootstrap regression and sequential tests have sensible size", {
  skip_on_cran()
  set.seed(20261206)
  R <- 200; T <- 200
  p <- matrix(NA_real_, R, 5,
              dimnames = list(NULL, c("A_LM", "A_F", "T2_Wald", "SEQ1", "SEQ2")))
  for (i in seq_len(R)) {
    y <- rnorm(T)
    V <- mdh_weights(99, T)
    a <- mdh_reg(y, lags = 1:2, statistic = "LM", weights = V)
    p[i, "A_LM"] <- a$p.value
    p[i, "A_F"] <- a$table["F", "p_bootstrap"]
    p[i, "T2_Wald"] <- mdh_reg(y, design = "tensor", statistic = "Wald", weights = V)$p.value
    p[i, "SEQ1"] <- mdh_seq(y, "SEQ1", weights = V)$p.value
    p[i, "SEQ2"] <- mdh_seq(y, "SEQ2", weights = V)$p.value
  }
  rej <- colMeans(p < 0.05)
  for (nm in names(rej)) {
    expect_gte(rej[[nm]], 0.01, label = nm)
    expect_lte(rej[[nm]], 0.10, label = nm)
  }
})
