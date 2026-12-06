dirs2 <- matrix(c(0.3, -1.2, 0.8, 1.1, 0.4, -0.7), 2, 3)

test_that("the design matrix is invariant to increasing transformations of y", {
  set.seed(11)
  y <- rnorm(250)
  for (des in c("additive", "tensor", "cross", "projection")) {
    lags <- if (des == "additive") 1:3 else 1:2
    dirs <- if (des == "projection") dirs2 else NULL
    a <- mdh_regressors(y, lags, des, k = 4, directions = dirs)
    b <- mdh_regressors(exp(y), lags, des, k = 4, directions = dirs)
    c <- mdh_regressors(5 * y^3 + 2, lags, des, k = 4, directions = dirs)
    expect_equal(a$X, b$X, tolerance = 1e-12, info = des)
    expect_equal(a$X, c$X, tolerance = 1e-12, info = des)
    expect_equal(a$N, 250 - max(lags))
    expect_equal(nrow(a$X), a$N)
    expect_equal(colnames(a$X)[1], "(Intercept)")
  }
})

test_that("design dimensions follow the paper", {
  y <- rnorm(300)
  p <- 2; k <- 3
  expect_equal(ncol(mdh_regressors(y, 1:2, "additive")$X) - 1, p * k)
  expect_equal(ncol(mdh_regressors(y, 1:2, "tensor")$X) - 1, p * k * (p * k + 1) / 2)
  expect_equal(ncol(mdh_regressors(y, 1:2, "cross")$X) - 1, p * k + k^2 * p * (p - 1) / 2)
  r <- mdh_regressors(y, 1:3, "projection")
  expect_equal(dim(r$directions), c(3, 6))      # default q = p(p+1)/2
  expect_equal(ncol(r$X) - 1, 6 * 3)
  expect_equal(mdh_regressors(rnorm(1000))$lags, 1:7)  # floor(1000^0.3) = 7
})

test_that("regression and sequential statistics are scale invariant, and location invariant under H0(mu)", {
  set.seed(12)
  y <- rnorm(200) + 0.3 * c(0, rnorm(199))^2
  V <- mdh_weights(49, 200)
  for (null in c("mean", "zero")) {
    a <- mdh_reg(y, lags = 1:2, design = "tensor", null = null, statistic = "Wald", weights = V)
    b <- mdh_reg(7 * y, lags = 1:2, design = "tensor", null = null, statistic = "Wald", weights = V)
    expect_equal(a$table, b$table, tolerance = 1e-9, info = null)
  }
  a <- mdh_reg(y, lags = 1:2, null = "mean", statistic = "Wald", weights = V)
  b <- mdh_reg(y - 3, lags = 1:2, null = "mean", statistic = "Wald", weights = V)
  expect_equal(a$table, b$table, tolerance = 1e-9)
  for (spec in c("SEQ1", "SEQ2")) {
    a <- mdh_seq(y, spec, weights = V)
    b <- mdh_seq(0.1 * y + 5, spec, weights = V)
    expect_equal(a$table, b$table, tolerance = 1e-9, info = spec)
    expect_equal(a$profile, b$profile, tolerance = 1e-9, info = spec)
  }
})

test_that("LM - d equals the sum of the off-diagonal elements of P_A", {
  set.seed(13)
  y <- rnorm(150)
  for (null in c("mean", "zero")) {
    r <- mdh_reg(y, lags = 1:2, null = null, statistic = "LM", critical = "asymptotic")
    reg <- mdh_regressors(y, lags = 1:2)
    if (null == "mean") {
      e <- reg$y - mean(reg$y)
      Z <- sweep(reg$X[, -1], 2, colMeans(reg$X[, -1]))
    } else {
      e <- reg$y
      Z <- reg$X
    }
    A <- Z * e
    P <- A %*% solve(crossprod(A), t(A))
    expect_equal(unname(r$statistic) - unname(r$parameter), sum(P) - sum(diag(P)),
                 tolerance = 1e-10, info = null)
  }
})

test_that("E*(LM*) = d exactly over all 2^N sign vectors", {
  set.seed(14)
  y <- rnorm(9)                                   # N = 8 with one lag
  lm_ <- lag_matrix(y, 1L)
  X <- mdh_design_matrix(lm_$Z, "additive", 3)    # 3 regressors: d = 3 under H0(mu)
  N <- length(lm_$y)
  V <- as.matrix(expand.grid(rep(list(c(-1, 1)), N)))
  r <- reg_core(lm_$y, X, "mean", V, wald_boot = FALSE)
  expect_equal(r$d, 3)
  expect_equal(mean(r$LM_boot), 3, tolerance = 1e-12)
  r0 <- reg_core(lm_$y, X, "zero", V, wald_boot = FALSE)
  expect_equal(mean(r0$LM_boot), r0$d, tolerance = 1e-12)
})

test_that("weights are accepted with T or N columns and give the same result", {
  set.seed(15)
  y <- rnorm(120)
  V <- mdh_weights(39, 120)
  a <- mdh_reg(y, lags = 1:3, weights = V)
  b <- mdh_reg(y, lags = 1:3, weights = V[, 4:120])
  expect_identical(a$table, b$table)
  s1 <- mdh_seq(y, "SEQ2", weights = V)
  s2 <- mdh_seq(y, "SEQ2", weights = V[, 3:120])
  expect_identical(s1$table, s2$table)
})

test_that("the DL statistic by sorting equals the dominance-matrix computation, ties included", {
  set.seed(16)
  for (y in list(rnorm(200), round(rnorm(200), 1))) {
    W <- mdh_weights(29, 200, "mammen")
    a <- dl_core(y, 1, W)
    ym <- y - mean(y); n <- length(y)
    A <- dl_dominance(ym, 1)
    c0 <- drop(A %*% ym[2:n])
    s2 <- sum(ym^2) / (n - 1)
    expect_equal(a$Cp, sum(c0^2) / (s2 * (n - 1)^2), tolerance = 1e-12)
    expect_equal(a$Kp, max(abs(c0)) / sqrt(n - 1) / sqrt(s2), tolerance = 1e-12)
    Ys <- (W - rowMeans(W)) * rep(ym, each = nrow(W)); Ys <- Ys - rowMeans(Ys)
    cs <- Ys[, 2:n] %*% t(A)
    expect_equal(a$Cp_boot, rowSums(cs^2) / (rowSums(Ys^2) / (n - 1) * (n - 1)^2), tolerance = 1e-12)
  }
})

test_that("results have the documented structure", {
  set.seed(17)
  y <- rnorm(200)
  r <- mdh_reg(y, design = "projection", B = 19)
  expect_s3_class(r, c("mdh_test", "htest"))
  expect_named(r$design, c("design", "lags", "k", "q", "directions", "d", "N", "null"))
  expect_equal(dim(r$design$directions), c(2, 3))
  expect_length(r$boot, 19)
  expect_equal(rownames(r$table), c("F", "LR", "Wald", "LM"))
  expect_true(is.na(r$table["Wald", "p_bootstrap"]))
  # the LR bootstrap is that of F
  expect_equal(r$table["LR", "p_bootstrap"], r$table["F", "p_bootstrap"])
  # reusing the directions reproduces the design
  r2 <- mdh_reg(y, design = "projection", directions = r$design$directions, critical = "asymptotic")
  expect_equal(r2$table$statistic, r$table$statistic)
  s <- mdh_seq(y, "SEQ1", critical = "asymptotic")
  expect_true(all(is.na(s$table$p_bootstrap)))
  expect_length(s$profile, 8)
  e <- mdh_em(y)
  expect_named(e$fixed, c("statistic", "p.value"))
  d <- as.data.frame(r)
  expect_named(d, c("test", "statistic", "parameter", "p.value", "critical"))
  expect_output(print(r), "All statistics")
  expect_output(print(mdh_dl(y, B = 19)), "KS")
  b <- mdh_battery(y, tests = c("reg", "aq", "em"), B = 19)
  expect_equal(b$test, c("reg", "aq", "em"))
})

test_that("the asymptotic SEQ p-values agree with a fresh simulation of the null law", {
  set.seed(18)
  law <- seq_null_law(2:5, nsim = 5e4)
  for (x in c(0.5, 2, 4)) {
    expect_lte(abs(seq_law_pvalue("SEQ2", "AN", x) - mean(law$AN >= x)), 0.01)
    expect_lte(abs(seq_law_pvalue("SEQ2", "OS", x) - mean(law$OS >= x)), 0.01)
  }
})
