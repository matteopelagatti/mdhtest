#' mdhtest: Tests of the Martingale Difference Hypothesis
#'
#' Tests of the hypothesis that the conditional mean of a time series given its past is zero,
#' or constant.
#'
#' * [mdh_reg()]: regression of the series on cubic B-splines of the ranks of its lags
#'   (additive, tensor, cross and random-projection designs), with F, LR, HC3 Wald or robust
#'   score statistics and tabulated or wild-bootstrap critical values.
#' * [mdh_seq()]: sequential (data-driven) versions with adaptive Neyman and order-selection
#'   functionals.
#' * Competing tests: [mdh_aq()] (Escanciano and Lobato), [mdh_avr()] (Choi; Kim),
#'   [mdh_dl()] (Dominguez and Lobato), [mdh_gs()] (Escanciano and Velasco), [mdh_em()]
#'   (Escanciano and Mayoral).
#' * Utilities: [mdh_battery()], [mdh_regressors()], [mdh_weights()].
#'
#' Functions never set the random seed: bootstrap weights and projection directions come
#' from R's random number generator (use [set.seed()]) or from the `weights` and
#' `directions` arguments.
#'
#' The scripts that reproduce the simulations and the application of Pelagatti (2026) are
#' installed in `system.file("paper", package = "mdhtest")`; see their `README.md`.
#'
#' @references
#' Pelagatti, M. (2026). Testing the martingale difference hypothesis with rank-transformed
#' spline regressions. Working paper, University of Milano-Bicocca.
#' @keywords internal
#' @importFrom stats dnorm fft mvfft pchisq pf rnorm var
"_PACKAGE"
