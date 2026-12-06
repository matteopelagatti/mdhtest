test_that("bad series are rejected with informative errors", {
  y <- rnorm(100)
  expect_error(mdh_reg(c(y, NA)), "missing values")
  expect_error(mdh_reg(c(y, Inf)), "infinite")
  expect_error(mdh_reg(letters), "numeric")
  expect_error(mdh_reg(rep(1, 100)), "constant")
  expect_error(mdh_reg(1:5), "too short")
  expect_error(mdh_reg(cbind(y, y)), "univariate")
  expect_error(mdh_reg(data.frame(y = y)), "data frame")
  expect_error(mdh_seq(rnorm(15)), "too short")
  for (f in list(mdh_aq, mdh_avr, mdh_dl, mdh_gs, mdh_em)) {
    expect_error(f(c(y, NA)), "missing values")
    expect_error(f(rep(0, 50)), "constant")
  }
})

test_that("a univariate ts is accepted", {
  y <- ts(rnorm(100), frequency = 12)
  expect_s3_class(mdh_reg(y, critical = "asymptotic"), "mdh_test")
})

test_that("invalid design arguments are rejected", {
  y <- rnorm(100)
  expect_error(mdh_reg(y, lags = 0), "positive integers")
  expect_error(mdh_reg(y, lags = 1.5), "positive integers")
  expect_error(mdh_reg(y, lags = c(1, NA)), "positive integers")
  expect_error(mdh_reg(y, lags = 99), "too large")
  expect_error(mdh_reg(y, k = 2), "k")
  expect_error(mdh_reg(y, k = 3.5), "k")
  expect_error(mdh_reg(y, design = "nope"))
  expect_error(mdh_reg(y, null = "nope"))
  expect_error(mdh_reg(y, design = "projection", directions = matrix(1, 3, 2)), "one row per lag")
  expect_error(mdh_reg(y, design = "projection", q = 2, directions = matrix(1, 2, 3)), "differs")
  expect_error(mdh_reg(rnorm(30), lags = 1:3, design = "tensor"), "too short")
  expect_error(mdh_em(y, m0 = 4, d = 3), "at least")
  expect_error(mdh_aq(y, max_lag = 0), "max_lag")
  expect_error(mdh_dl(y, p = 0), "p")
  expect_error(mdh_battery(y, tests = "xyz"), "Unknown")
  expect_error(mdh_weights(0, 10), "B")
})

test_that("weight matrices of the wrong dimension are rejected", {
  y <- rnorm(100)
  expect_error(mdh_reg(y, lags = 1, weights = matrix(1, 9, 50)), "columns")
  expect_error(mdh_reg(y, lags = 1, weights = 1:100), "matrix")
  expect_error(mdh_reg(y, lags = 1, weights = matrix(NA_real_, 9, 100)), "non-finite")
  expect_error(mdh_seq(y, weights = matrix(1, 9, 50)), "columns")
  expect_error(mdh_avr(y, weights = matrix(1, 9, 99)), "columns")
  expect_error(mdh_dl(y, weights = matrix(1, 9, 99)), "columns")
  expect_error(mdh_gs(y, weights = matrix(1, 9, 99)), "columns")
})

test_that("mdh_weights() draws the documented distributions", {
  set.seed(21)
  r <- mdh_weights(200, 100)
  expect_equal(dim(r), c(200, 100))
  expect_setequal(unique(as.vector(r)), c(-1, 1))
  m <- mdh_weights(400, 100, "mammen")
  expect_equal(length(unique(as.vector(m))), 2)
  expect_lte(abs(mean(m) - 0), 0.02)
  expect_lte(abs(mean(m^2) - 1), 0.02)
  expect_lte(abs(mean(m^3) - 1), 0.05)
})

test_that("package functions do not touch the seed when weights and directions are given", {
  y <- rnorm(150)
  set.seed(22)
  V <- mdh_weights(9, 150)
  s <- .Random.seed
  mdh_reg(y, weights = V)
  mdh_seq(y, weights = V)
  mdh_aq(y); mdh_em(y)
  expect_identical(.Random.seed, s)
})
