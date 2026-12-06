#' Rank/spline regression test of the martingale difference hypothesis
#'
#' Tests whether the conditional mean of a time series given its past is zero, or constant,
#' by regressing the series on cubic B-spline functions of the ranks of its own lags and
#' testing the joint significance of the regressors (Pelagatti, 2026).
#'
#' @section Hypotheses:
#' With \eqn{\mathcal F_{t-1}} the past of the series,
#' * `null = "mean"`: \eqn{H_0^{(\mu)}: E[Y_t \mid \mathcal F_{t-1}] = \mu} for some \eqn{\mu}
#'   (the level is free; the usual form for asset returns);
#' * `null = "zero"`: \eqn{H_0^{(0)}: E[Y_t \mid \mathcal F_{t-1}] = 0} (the martingale
#'   difference hypothesis proper, e.g. for residuals).
#'
#' @section Regressors:
#' For the lags \eqn{L = \{l_1 < \dots < l_p\}}, \eqn{M = l_p}, the usable observations are
#' \eqn{t = M+1, \dots, T} and \eqn{N = T - M}. Each lag is replaced by its normalised rank
#' \eqn{U_{t,i} = \mathrm{rank}(Y_{t-l_i})/(N+1)} (mid-ranks for ties). With \eqn{b(u)} the
#' last \eqn{k} functions of the cubic B-spline basis on \[0, 1\] with \eqn{k-3} equally
#' spaced interior knots (for \eqn{k = 3}, the cubic polynomials), the regressors
#' \eqn{w_t} are
#' * `"additive"` (A): \eqn{b(U_{t,1}), \dots, b(U_{t,p})}, \eqn{pk} regressors;
#' * `"tensor"` (T): the additive regressors and all their pairwise products (products of
#'   two functions of the same lag included), \eqn{pk(pk+1)/2} regressors;
#' * `"cross"` (T\eqn{\times}): the additive regressors and the products of functions of
#'   different lags only, \eqn{pk + k^2 p(p-1)/2} regressors;
#' * `"projection"` (R): \eqn{b(\tilde U_{t,1}), \dots, b(\tilde U_{t,q})}, where
#'   \eqn{\tilde U_{t,j}} is the normalised rank of \eqn{\beta_j' U_t} and the directions
#'   \eqn{\beta_j} are drawn from \eqn{N(0, I_p)}; \eqn{qk} regressors.
#'
#' @section Statistics:
#' Let \eqn{(\tilde y_t, z_t) = (Y_t, x_t)} under \eqn{H_0^{(0)}}, with \eqn{x_t = (1, w_t')'},
#' and \eqn{(Y_t - \bar Y, w_t - \bar w)} under \eqn{H_0^{(\mu)}}; \eqn{d = \dim z_t}
#' restrictions are tested, \eqn{S_N = N^{-1/2}\sum_t z_t \tilde y_t},
#' \eqn{RSS_0 = \sum_t \tilde y_t^2}, and \eqn{RSS_1}, \eqn{e_t}, \eqn{h_t} are the residual
#' sum of squares, residuals and leverages of the regression of \eqn{Y_t} on \eqn{x_t}.
#' * `"F"`: \eqn{F_N = \{(RSS_0 - RSS_1)/d\} / \{RSS_1/(N-K-1)\}}, referred to
#'   \eqn{F_{d, N-K-1}}.
#' * `"LR"`: \eqn{LR_N = N \log(RSS_0/RSS_1)}, referred to \eqn{\chi^2_d}.
#' * `"Wald"`: \eqn{W_N = S_N' \hat\Omega^{-1} S_N} with the HC3 estimator
#'   \eqn{\hat\Omega = N^{-1}\sum_t e_t^2 (1-h_t)^{-2} z_t z_t'} (MacKinnon and White, 1985);
#'   \eqn{W_N/d} is referred to \eqn{F_{d, N-K-1}}.
#' * `"LM"`: the robust score statistic \eqn{LM_N = S_N'\tilde\Omega^{-1}S_N},
#'   \eqn{\tilde\Omega = N^{-1}\sum_t \tilde y_t^2 z_t z_t'}, equivalently
#'   \eqn{\iota' P_A \iota} with \eqn{A} the matrix with rows \eqn{\tilde y_t z_t'};
#'   referred to \eqn{\chi^2_d}.
#'
#' `statistic = "auto"` follows the rule of thumb of the paper (Section 8): the robust score
#' statistic when \eqn{d \le T/30}, the F statistic otherwise.
#'
#' @section Wild bootstrap:
#' With Rademacher weights \eqn{v_t}, the bootstrap series is \eqn{Y_t^* = v_t Y_t} under
#' \eqn{H_0^{(0)}} and \eqn{Y_t^* = \bar Y + v_t(Y_t - \bar Y)} under \eqn{H_0^{(\mu)}}, with
#' the regressors held fixed. \eqn{F^*} and \eqn{W^*} are recomputed on \eqn{(Y^*, X)};
#' the score bootstrap is \eqn{LM^* = v' P_A v} with \eqn{\tilde\Omega} held fixed. The
#' p-value is the share of bootstrap statistics \eqn{\ge} the observed one. The bootstrap of
#' F and LM share the same weights and are always computed (the LR bootstrap is equivalent to
#' that of F); that of the Wald statistic, which costs one \eqn{d \times d} solve per
#' replication, only when `statistic = "Wald"`.
#'
#' @param y Numeric vector or univariate time series, without missing values.
#' @param lags Positive integers: the lags whose ranks enter the regression. Default
#'   `1:floor(T^0.3)` for the additive design (3, 5 and 7 lags for T = 100, 300 and 1000) and
#'   `1:2` for the other designs.
#' @param design One of `"additive"`, `"tensor"`, `"cross"`, `"projection"` (see Regressors).
#' @param k Number of B-spline functions per lag or projection, `k >= 3`; `k = 3` gives cubic
#'   polynomials.
#' @param q Number of random projections for `design = "projection"`. Default
#'   \eqn{p(p+1)/2} (3 for two lags, 6 for three), the number of rank-one matrices that span
#'   the quadratic forms in \eqn{p} variables.
#' @param directions Optional \eqn{p \times q} matrix of projection directions. If `NULL`
#'   they are drawn with `rnorm()`; the directions used are returned in `$design`. The
#'   projection test is a randomised test: report the seed.
#' @param null `"mean"` (\eqn{H_0^{(\mu)}}) or `"zero"` (\eqn{H_0^{(0)}}).
#' @param statistic `"auto"`, `"LM"`, `"F"`, `"Wald"` or `"LR"` (see Statistics).
#' @param critical `"bootstrap"` (wild bootstrap) or `"asymptotic"` (tabulated
#'   distributions).
#' @param B Number of bootstrap replications (ignored when `weights` is given).
#' @param weights Optional matrix of bootstrap weights with `B` rows and one column per
#'   observation (`T` columns; observations \eqn{M+1, \dots, T} use the last \eqn{N}), or
#'   exactly \eqn{N} columns. If `NULL`, Rademacher weights are drawn with R's random number
#'   generator: call [set.seed()] for reproducibility.
#'
#' @return An object of class `c("mdh_test", "htest")` with the usual components
#'   `statistic`, `parameter` (`d`), `p.value`, `method` and `data.name`, and
#'   \item{table}{data frame with rows `F`, `LR`, `Wald`, `LM` and columns `statistic`,
#'     `p_asymptotic` and `p_bootstrap` (`NA` where not computed).}
#'   \item{boot}{bootstrap draws of the reported statistic (`NULL` for asymptotic critical
#'     values).}
#'   \item{design}{list with `design`, `lags`, `k`, `q`, `directions`, `d`, `N`, `null`.}
#'   \item{coefficients}{least-squares coefficients of the regression of \eqn{Y_t} on
#'     \eqn{x_t = (1, w_t')'}.}
#'   \item{critical}{the critical values used.}
#'
#' @references
#' Pelagatti, M. (2026). Testing the martingale difference hypothesis with rank-transformed
#' spline regressions. Working paper, University of Milano-Bicocca.
#'
#' MacKinnon, J. G. and White, H. (1985). Some heteroskedasticity-consistent covariance
#' matrix estimators with improved finite sample properties. *Journal of Econometrics*,
#' 29(3), 305--325.
#'
#' Davidson, R. and Flachaire, E. (2008). The wild bootstrap, tamed at last. *Journal of
#' Econometrics*, 146(1), 162--169.
#'
#' @seealso [mdh_seq()] for the sequential (data-driven) version, [mdh_regressors()] for the
#'   design matrix, [mdh_battery()] to run several tests at once.
#' @examples
#' y <- 100 * diff(log(EuStockMarkets[, "SMI"]))
#' set.seed(1)
#' mdh_reg(y, lags = 1, B = 99)
#' mdh_reg(y, design = "tensor", statistic = "F", critical = "asymptotic")
#' @export
mdh_reg <- function(y, lags = NULL,
                    design = c("additive", "tensor", "cross", "projection"),
                    k = 3, q = NULL, directions = NULL,
                    null = c("mean", "zero"),
                    statistic = c("auto", "LM", "F", "Wald", "LR"),
                    critical = c("bootstrap", "asymptotic"),
                    B = 499, weights = NULL) {
  dname <- deparse1(substitute(y))
  design <- match.arg(design)
  null <- match.arg(null)
  statistic <- match.arg(statistic)
  critical <- match.arg(critical)
  y <- check_series(y)
  T <- length(y)
  reg <- build_regressors(y, lags, design, k, q, directions)
  N <- reg$N
  if (N - ncol(reg$X) < 2L)
    stop_("The series is too short for this design: ", N, " usable observations for ",
          ncol(reg$X), " regressors (intercept included).")
  V <- if (critical == "bootstrap") resolve_weights(weights, B, T, N) else NULL
  r <- reg_core(reg$y, reg$X, null, V, wald_boot = statistic == "Wald")
  stat <- statistic
  if (statistic == "auto") stat <- if (r$d <= T / 30) "LM" else "F"

  tab <- data.frame(statistic = c(r$F, r$LR, r$Wald, r$LM),
                    p_asymptotic = c(r$p_F_asy, r$p_LR_asy, r$p_Wald_asy_F, r$p_LM_asy),
                    p_bootstrap = NA_real_,
                    row.names = c("F", "LR", "Wald", "LM"))
  boot <- NULL
  if (!is.null(V)) {
    tab$p_bootstrap <- c(r$p_F_boot, r$p_F_boot,
                         if (is.null(r$p_Wald_boot)) NA_real_ else r$p_Wald_boot, r$p_LM_boot)
    boot <- switch(stat,
                   F = r$F_boot, LM = r$LM_boot, Wald = r$Wald_boot,
                   LR = N * log1p(r$d * r$F_boot / r$df1))
  }
  pcol <- if (critical == "bootstrap") "p_bootstrap" else "p_asymptotic"

  fit <- stats::lm.fit(reg$X, reg$y)
  coefs <- fit$coefficients

  stat_label <- c(F = "F", LR = "LR", Wald = "HC3 Wald", LM = "robust score (LM)")[[stat]]
  method <- paste0(
    "Rank/spline regression test of the martingale difference hypothesis: ",
    design, " design, lags ", fmt_lags(reg$lags), ", k = ", reg$k,
    if (design == "projection") paste0(", q = ", reg$q), "; H0: ",
    if (null == "mean") "constant conditional mean" else "zero conditional mean", "; ",
    stat_label, " statistic", if (statistic == "auto") " (auto: d <= T/30 gives LM, else F)", ", ",
    if (critical == "bootstrap") paste0("wild bootstrap, B = ", nrow(V)) else
      switch(stat, F = "F distribution", Wald = "W/d against the F distribution",
             "chi-squared distribution"))

  new_mdh_test(list(
    statistic = stats::setNames(tab[stat, "statistic"], stat),
    parameter = c(d = r$d),
    p.value = tab[stat, pcol],
    method = method,
    data.name = dname,
    test = "reg",
    critical = critical,
    table = tab,
    boot = boot,
    design = list(design = design, lags = reg$lags, k = reg$k, q = reg$q,
                  directions = reg$directions, d = r$d, N = N, null = null),
    coefficients = coefs))
}

#' Regressors of the rank/spline regression test
#'
#' Builds the response and the design matrix used by [mdh_reg()], for transparency and for
#' custom analyses.
#'
#' @inheritParams mdh_reg
#' @return A list with
#'   \item{y}{the response \eqn{Y_t}, \eqn{t = M+1, \dots, T};}
#'   \item{X}{the \eqn{N \times (K+1)} design matrix, intercept in column 1, with column
#'     names such as `L1.b2` (lag 1, second basis function), `L1.b2:L2.b1` (product) and
#'     `P3.b1` (third projection);}
#'   \item{M}{the largest lag;}
#'   \item{N}{the number of usable observations, \eqn{T - M};}
#'   \item{lags, k, q, directions}{the settings used (`q` and `directions` are `NULL`
#'     except for the projection design).}
#'   The design matrix is invariant to strictly increasing transformations of `y`.
#' @examples
#' r <- mdh_regressors(rnorm(200), lags = 1:2, design = "tensor")
#' dim(r$X)
#' head(colnames(r$X))
#' @export
mdh_regressors <- function(y, lags = NULL,
                           design = c("additive", "tensor", "cross", "projection"),
                           k = 3, q = NULL, directions = NULL) {
  design <- match.arg(design)
  y <- check_series(y)
  build_regressors(y, lags, design, k, q, directions)
}

build_regressors <- function(y, lags, design, k, q, directions) {
  T <- length(y)
  k <- check_count(k, "k", min = 3L)
  if (is.null(lags)) lags <- if (design == "additive") default_lags(T) else 1:2
  lags <- check_lags(lags, T)
  p <- length(lags)
  if (design == "projection") {
    if (is.null(directions)) {
      q <- if (is.null(q)) p * (p + 1L) / 2L else check_count(q, "q")
      directions <- matrix(stats::rnorm(p * q), p, q)
    } else {
      directions <- as.matrix(directions)
      if (!is.numeric(directions) || nrow(directions) != p || anyNA(directions))
        stop_("`directions` must be a numeric matrix with one row per lag (", p, ").")
      if (!is.null(q) && check_count(q, "q") != ncol(directions))
        stop_("`q` (", q, ") differs from the number of columns of `directions` (",
              ncol(directions), ").")
      q <- ncol(directions)
    }
    q <- as.integer(q)
  } else {
    q <- NULL
    directions <- NULL
  }
  lm_ <- lag_matrix(y, lags)
  X <- mdh_design_matrix(lm_$Z, design, k, directions)
  colnames(X) <- c("(Intercept)", design_colnames(lags, design, k, q))
  list(y = lm_$y, X = X, M = lm_$M, N = length(lm_$y),
       lags = lags, k = k, q = q, directions = directions)
}

# Column names in the order of mdh_design_matrix().
design_colnames <- function(lags, design, k, q = NULL) {
  if (design == "projection")
    return(paste0("P", rep(seq_len(q), each = k), ".b", rep(seq_len(k), q)))
  blocks <- lapply(lags, function(l) paste0("L", l, ".b", seq_len(k)))
  base <- unlist(blocks)
  p <- length(lags)
  if (design == "additive" || (design == "cross" && p == 1)) return(base)
  if (design == "tensor") {
    if (length(base) < 2) return(base)
    ij <- which(upper.tri(diag(length(base))), arr.ind = TRUE)
    ij <- ij[order(ij[, 1], ij[, 2]), , drop = FALSE]
    return(c(base, paste(base[ij[, 1]], base[ij[, 2]], sep = ":")))
  }
  inter <- character(0)
  for (a in seq_len(p - 1)) for (b in (a + 1):p)
    for (i in seq_len(k)) inter <- c(inter, paste(blocks[[a]][i], blocks[[b]], sep = ":"))
  c(base, inter)
}
