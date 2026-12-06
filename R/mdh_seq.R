#' Sequential (data-driven) regression tests of the martingale difference hypothesis
#'
#' Nested versions of the rank regression test (Pelagatti, 2026, Section 5): the test
#' regressors are ordered in blocks from the simplest to the most complex, the robust score
#' statistics of all the nested tests are computed at once, and an adaptive Neyman or
#' order-selection functional of their profile is referred to its bootstrap or asymptotic
#' null distribution. The null hypothesis is \eqn{H_0^{(\mu)}:
#' E[Y_t \mid \mathcal F_{t-1}] = \mu}.
#'
#' @section Specifications:
#' Regressors are the orthonormal shifted Legendre polynomials
#' \eqn{P_m(u) = \sqrt{2m+1}\, \mathrm{Legendre}_m(2u-1)} of the normalised ranks of the lags,
#' centred.
#' * `"SEQ1"`: lag 1, \eqn{P_1(U_{t,1}), \dots, P_8(U_{t,1})}, one polynomial per block
#'   (\eqn{J = d = 8}). The first three steps span the additive design with one lag and
#'   \eqn{k = 3}.
#' * `"SEQ2"`: lags 1 and 2, the products \eqn{P_i(U_{t,1}) P_j(U_{t,2})} with
#'   \eqn{1 \le i + j \le 4}, in blocks of equal total degree (sizes 2, 3, 4, 5; \eqn{d = 14});
#'   within a block \eqn{i} runs from the degree down to 0.
#'
#' @section Statistics:
#' With \eqn{D_j} the number of regressors in the first \eqn{j} blocks and \eqn{LM(j)} the
#' robust score statistic of the \eqn{j}-th nested test, computed from one Cholesky
#' factorisation \eqn{\tilde\Omega = LL'} as the partial sums of squares of
#' \eqn{\eta = L^{-1}S_N}:
#' * `"AN"` (adaptive Neyman): \eqn{\max_j (LM(j) - D_j)/\sqrt{2 D_j}};
#' * `"OS"` (order selection): \eqn{\max_j LM(j)/D_j};
#' * `"LM"`: \eqn{LM(J)}, the robust score statistic of the largest design.
#'
#' Under the null \eqn{\eta} is asymptotically \eqn{N(0, I_d)}, so the profile converges to
#' partial sums of independent \eqn{\chi^2} increments with the block sizes as degrees of
#' freedom (Theorem 5 of the paper). The asymptotic p-values of AN and OS use this law,
#' simulated once with \eqn{10^6} draws and stored in the package; that of LM is
#' \eqn{\chi^2_d}. The score bootstrap uses \eqn{\eta^* = L^{-1}S_N^*},
#' \eqn{S_N^* = N^{-1/2}\sum_t z_t v_t \tilde y_t}, with Rademacher \eqn{v_t}.
#'
#' SEQ2 with the AN functional and the score bootstrap is the paper's "safest single choice"
#' when there is no prior information on the lag or form of a departure.
#'
#' @inheritParams mdh_reg
#' @param spec `"SEQ2"` (default) or `"SEQ1"` (see Specifications).
#' @param functional `"AN"` (default), `"OS"` or `"LM"` (see Statistics).
#' @param weights Optional bootstrap weights: a matrix with `B` rows and `T` columns (the last
#'   \eqn{N} are used: \eqn{N = T - 1} for SEQ1, \eqn{T - 2} for SEQ2) or exactly \eqn{N}
#'   columns. If `NULL`, Rademacher weights are drawn with R's random number generator.
#' @param nsim Number of draws used to simulate the null law of custom block structures.
#'   Not used by SEQ1 and SEQ2, whose laws are precomputed.
#'
#' @return An object of class `c("mdh_test", "htest")` with `statistic`, `parameter`
#'   (`d`, the number of regressors of the largest design), `p.value`, `method`,
#'   `data.name`, and
#'   \item{table}{data frame with rows `AN`, `OS`, `LM` and columns `statistic`,
#'     `p_asymptotic`, `p_bootstrap` (from the same weights; `NA` when
#'     `critical = "asymptotic"`).}
#'   \item{profile}{\eqn{LM(1), \dots, LM(J)}.}
#'   \item{selected}{the step at which the AN functional attains its maximum: it indicates
#'     the kind of departure that drives a rejection.}
#'   \item{blocks}{the block sizes.}
#'   \item{boot}{bootstrap draws of the reported functional.}
#'
#' @references
#' Pelagatti, M. (2026). Testing the martingale difference hypothesis with rank-transformed
#' spline regressions. Working paper, University of Milano-Bicocca.
#'
#' Fan, J. (1996). Test of significance based on wavelet thresholding and Neyman's
#' truncation. *Journal of the American Statistical Association*, 91(434), 674--688.
#'
#' Kline, P. and Santos, A. (2012). A score based approach to wild bootstrap inference.
#' *Journal of Econometric Methods*, 1(1), 23--41.
#' @seealso [mdh_reg()]
#' @examples
#' y <- 100 * diff(log(EuStockMarkets[, "SMI"]))
#' set.seed(1)
#' r <- mdh_seq(y, B = 99)
#' r
#' r$profile
#' mdh_seq(y, "SEQ1", critical = "asymptotic")
#' @export
mdh_seq <- function(y, spec = c("SEQ2", "SEQ1"),
                    functional = c("AN", "OS", "LM"),
                    critical = c("bootstrap", "asymptotic"),
                    B = 499, weights = NULL, nsim = 2e5) {
  dname <- deparse1(substitute(y))
  spec <- match.arg(spec)
  functional <- match.arg(functional)
  critical <- match.arg(critical)
  y <- check_series(y, min_T = if (spec == "SEQ1") 20L else 30L)
  T <- length(y)
  sd <- seq_design_ref(y, spec)
  N <- length(sd$Y)
  V <- if (critical == "bootstrap") resolve_weights(weights, B, T, N) else NULL
  r <- tryCatch(seq_core(sd$Y, sd$Z, sd$blocks, V),
                error = function(e) stop_("The sequential test could not be computed (",
                                          conditionMessage(e), "); is the series too short?"))
  K <- r$K
  tab <- data.frame(statistic = c(r$AN, r$OS, r$LMall),
                    p_asymptotic = c(seq_law_pvalue(spec, "AN", r$AN),
                                     seq_law_pvalue(spec, "OS", r$OS),
                                     stats::pchisq(r$LMall, K, lower.tail = FALSE)),
                    p_bootstrap = NA_real_,
                    row.names = c("AN", "OS", "LM"))
  boot <- NULL
  if (!is.null(V)) {
    tab$p_bootstrap <- c(r$p_AN_boot, r$p_OS_boot, r$p_LMall_boot)
    boot <- switch(functional, AN = r$AN_boot, OS = r$OS_boot, LM = r$LMall_boot)
  }
  pcol <- if (critical == "bootstrap") "p_bootstrap" else "p_asymptotic"
  method <- paste0(
    "Sequential regression test of the martingale difference hypothesis: ",
    spec, if (spec == "SEQ1") " (lag 1, Legendre degrees 1-8)" else
      " (lags 1-2, Legendre products of total degree 1-4)",
    "; H0: constant conditional mean; ",
    c(AN = "adaptive Neyman", OS = "order selection", LM = "robust score (all blocks)")[[functional]],
    " statistic, ",
    if (critical == "bootstrap") paste0("score bootstrap, B = ", nrow(V)) else
      if (functional == "LM") "chi-squared distribution" else "asymptotic null law")
  new_mdh_test(list(
    statistic = stats::setNames(tab[functional, "statistic"], functional),
    parameter = c(d = K),
    p.value = tab[functional, pcol],
    method = method,
    data.name = dname,
    test = "seq",
    critical = critical,
    table = tab,
    profile = stats::setNames(r$LM_profile, paste0("step", seq_along(r$LM_profile))),
    selected = r$k_AN,
    blocks = sd$blocks,
    boot = boot))
}

# p-value from the precomputed null law (R/sysdata.rda, written by data-raw/seq_null_laws.R):
# thinned order statistics x (increasing) of 1e6 draws with survival probabilities s = share
# of draws >= x; linear interpolation in between.
seq_law_pvalue <- function(spec, functional, stat) {
  law <- seq_null_laws[[spec]][[functional]]
  stats::approx(law$x, law$s, xout = stat, yleft = 1, yright = 0, ties = "ordered")$y
}
