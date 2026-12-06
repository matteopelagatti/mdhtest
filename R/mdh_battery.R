#' Bootstrap weights
#'
#' Draws a matrix of wild-bootstrap weights with R's random number generator, in the layout
#' expected by the `weights` argument of the test functions: one row per bootstrap
#' replication, one column per observation.
#'
#' * `"rademacher"`: \eqn{\pm 1} with probability 1/2 each (the regression and sequential
#'   tests);
#' * `"mammen"`: \eqn{-(\sqrt5-1)/2} with probability \eqn{(\sqrt5+1)/(2\sqrt5)}, and
#'   \eqn{(\sqrt5+1)/2} otherwise (mean 0, variance 1, third moment 1; DL and GS tests);
#' * `"normal"`: standard normal (AVR test).
#'
#' Passing the same matrix to several tests makes them use the same bootstrap draws, as in
#' the paper's simulations.
#'
#' @param B Number of bootstrap replications.
#' @param T Number of observations.
#' @param wild Distribution of the weights.
#' @return A `B` by `T` numeric matrix.
#' @references
#' Mammen, E. (1993). Bootstrap and wild bootstrap for high dimensional linear models.
#' *Annals of Statistics*, 21(1), 255--285.
#' @examples
#' set.seed(1)
#' V <- mdh_weights(99, 200)
#' y <- rnorm(200)
#' mdh_reg(y, lags = 1, weights = V)$p.value
#' mdh_seq(y, weights = V)$p.value
#' @export
mdh_weights <- function(B, T, wild = c("rademacher", "mammen", "normal")) {
  wild <- match.arg(wild)
  B <- check_count(B, "B")
  T <- check_count(T, "T")
  n <- B * T
  switch(wild,
         rademacher = matrix(2 * (stats::runif(n) < 0.5) - 1, B, T),
         mammen = {
           s5 <- sqrt(5)
           matrix(ifelse(stats::runif(n) > (s5 + 1) / (2 * s5), (s5 + 1) / 2, -(s5 - 1) / 2), B, T)
         },
         normal = matrix(stats::rnorm(n), B, T))
}

#' Run several tests of the martingale difference hypothesis on one series
#'
#' Applies a set of tests with their default settings and collects the results in a data
#' frame, as in the illustration of Pelagatti (2026, Section 7).
#'
#' The codes are: `"reg"` [mdh_reg()], `"seq"` [mdh_seq()], `"aq"` [mdh_aq()], `"avr"`
#' [mdh_avr()], `"dl1"` and `"dl2"` [mdh_dl()] with `p = 1` and `p = 2`, `"gs"` [mdh_gs()],
#' `"em"` [mdh_em()] (on the centred series, since the other tests are of
#' \eqn{H_0^{(\mu)}}). Every test uses its own default settings and `B` bootstrap
#' replications; call the functions directly for other settings.
#'
#' @param y Numeric vector or univariate time series.
#' @param tests Codes of the tests to run (see Details).
#' @param B Number of bootstrap replications for the bootstrap tests.
#' @return A data frame with one row per test and columns `test` (the code), `statistic`,
#'   `parameter` (a character description, e.g. `"d = 9"`), `p.value` and `critical`
#'   (`"bootstrap"` or `"asymptotic"`).
#' @examples
#' set.seed(1)
#' y <- 100 * diff(log(EuStockMarkets[1:600, "FTSE"]))
#' mdh_battery(y, tests = c("reg", "seq", "aq", "dl1"), B = 99)
#' @export
mdh_battery <- function(y, tests = c("reg", "seq", "aq", "avr", "dl1", "dl2", "gs", "em"),
                        B = 499) {
  y <- check_series(y)
  bad <- setdiff(tests, c("reg", "seq", "aq", "avr", "dl1", "dl2", "gs", "em"))
  if (length(bad)) stop_("Unknown test code(s): ", paste(bad, collapse = ", "), ".")
  rows <- lapply(tests, function(tst) {
    r <- switch(tst,
                reg = mdh_reg(y, B = B),
                seq = mdh_seq(y, B = B),
                aq  = mdh_aq(y),
                avr = mdh_avr(y, B = B),
                dl1 = mdh_dl(y, p = 1, B = B),
                dl2 = mdh_dl(y, p = 2, B = B),
                gs  = mdh_gs(y, B = B),
                em  = mdh_em(y, center = TRUE))
    out <- as.data.frame(r)
    out$test <- tst
    out
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
