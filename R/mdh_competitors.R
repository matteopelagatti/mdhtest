#' Automatic portmanteau test (Escanciano and Lobato, 2009)
#'
#' Robust Box--Pierce test of the absence of autocorrelation with a data-driven number of
#' lags.
#'
#' With \eqn{\hat\gamma_j} the sample autocovariances of the demeaned series and
#' \eqn{\hat\tau_j = (T-j)^{-1}\sum_t \tilde y_t^2 \tilde y_{t-j}^2}, the robust
#' autocorrelations are \eqn{\tilde\rho_j^2 = \hat\gamma_j^2/\hat\tau_j} and
#' \eqn{Q_p = T\sum_{j=1}^p \tilde\rho_j^2}. The number of lags maximises
#' \eqn{Q_p - \pi(p, T)} over \eqn{1 \le p \le} `max_lag`, with the switching penalty
#' \eqn{\pi = p \log T} if \eqn{\sqrt T \max_j |\tilde\rho_j| \le \sqrt{q \log T}}, and
#' \eqn{2p} otherwise. The statistic \eqn{Q_{\tilde p}} is referred to \eqn{\chi^2_1}.
#' It is sensitive to autocorrelation only, not to non-linear departures from the
#' martingale difference hypothesis.
#'
#' @param y Numeric vector or univariate time series, without missing values.
#' @param max_lag Largest number of lags considered.
#' @param q Constant of the switching rule.
#' @return An object of class `c("mdh_test", "htest")`; `parameter` is the selected number
#'   of lags.
#' @references
#' Escanciano, J. C. and Lobato, I. N. (2009). An automatic Portmanteau test for serial
#' correlation. *Journal of Econometrics*, 151(2), 140--149.
#' @seealso [mdh_battery()]
#' @examples
#' mdh_aq(100 * diff(log(EuStockMarkets[, "FTSE"])))
#' @export
mdh_aq <- function(y, max_lag = 10, q = 2.4) {
  dname <- deparse1(substitute(y))
  y <- check_series(y)
  max_lag <- check_count(max_lag, "max_lag")
  if (max_lag >= length(y) - 1L) stop_("`max_lag` must be smaller than the length of `y` minus 1.")
  if (!is.numeric(q) || length(q) != 1L || !(q > 0)) stop_("`q` must be a positive number.")
  r <- aq_core(y, max_lag, q)
  new_mdh_test(list(
    statistic = c(AQ = r$stat), parameter = c(lag = r$lag), p.value = r$p,
    method = "Automatic portmanteau test (Escanciano and Lobato, 2009)",
    data.name = dname, test = "aq", critical = "asymptotic"))
}

#' Automatic variance ratio test (Choi, 1999) with wild bootstrap (Kim, 2009)
#'
#' Variance ratio test with the quadratic spectral (QS) kernel and a data-driven bandwidth,
#' and wild-bootstrap critical values.
#'
#' The statistic is \eqn{AVR = \sqrt{T/l}\,\{\widehat{VR}(l) - 1\}/\sqrt 2}, with
#' \eqn{\widehat{VR}(l) = 1 + 2\sum_{i=1}^{T-1} k_{QS}(i/l)\hat\rho_i} and the bandwidth
#' \eqn{l = 1.3221\,\{4\hat\alpha^2 T/(1-\hat\alpha)^4\}^{1/5}} from an AR(1) fit computed as
#' in `vrtest::AR1` (which drops the last observation). The bootstrap series are
#' \eqn{w_t \tilde y_t}; the p-value is two-sided, the share of \eqn{|AVR^*| > |AVR|}. The
#' default normal weights match `vrtest::AutoBoot.test`.
#'
#' @inheritParams mdh_aq
#' @param B Number of bootstrap replications (ignored when `weights` is given).
#' @param wild Distribution of the bootstrap weights: `"normal"`, `"mammen"` or
#'   `"rademacher"` (see [mdh_weights()]).
#' @param weights Optional \eqn{B \times T} matrix of bootstrap weights. If `NULL`, they are
#'   drawn with R's random number generator.
#' @param demean Whether to demean the series first.
#' @return An object of class `c("mdh_test", "htest")`; `parameter` is the bandwidth, and
#'   `boot` holds the bootstrap statistics.
#' @references
#' Choi, I. (1999). Testing the random walk hypothesis for real exchange rates. *Journal of
#' Applied Econometrics*, 14(3), 293--308.
#'
#' Kim, J. H. (2009). Automatic variance ratio test under conditional heteroskedasticity.
#' *Finance Research Letters*, 6(3), 179--185.
#'
#' Kim, J. H. (2023). vrtest: Variance Ratio Tests and Other Tests for Martingale Difference
#' Hypothesis. R package version 1.2.
#' @examples
#' set.seed(1)
#' mdh_avr(100 * diff(log(EuStockMarkets[, "FTSE"])), B = 99)
#' @export
mdh_avr <- function(y, B = 499, wild = c("normal", "mammen", "rademacher"), weights = NULL,
                    demean = TRUE) {
  dname <- deparse1(substitute(y))
  wild <- match.arg(wild)
  y <- check_series(y)
  T <- length(y)
  W <- resolve_weights(weights, B, T, T, wild, allow_N = FALSE)
  r <- avr_core(y, W, demean = isTRUE(demean))
  new_mdh_test(list(
    statistic = c(AVR = r$stat), parameter = c(bandwidth = r$lq), p.value = r$p_boot,
    method = paste0("Automatic variance ratio test (Choi, 1999); wild bootstrap (Kim, 2009), ",
                    wild, " weights, B = ", nrow(W)),
    data.name = dname, test = "avr", critical = "bootstrap", boot = r$stat_boot))
}

#' Test of Dominguez and Lobato (2003)
#'
#' Cramer--von Mises and Kolmogorov--Smirnov tests of the martingale difference hypothesis
#' based on the marked empirical process with indicator functions of \eqn{p} lags.
#'
#' With \eqn{\tilde y_t} the demeaned series, \eqn{Z_t = (\tilde y_{t-1}, \dots,
#' \tilde y_{t-p})} and \eqn{c_j = \sum_{t} \tilde y_t 1(Z_t \le Z_j)} (componentwise
#' inequality), the statistics on the scale of `vrtest::DLtest` are
#' \eqn{C_p = \sum_j c_j^2 / \{\hat\sigma^2 (n-p)^2\}} (CvM) and
#' \eqn{K_p = \max_j |c_j| / \{\hat\sigma\sqrt{n-p}\}} (KS), with
#' \eqn{\hat\sigma^2 = \sum_t \tilde y_t^2/(n-p)}.
#'
#' The wild bootstrap multiplies the demeaned series by recentred weights and demeans it again,
#' as in `vrtest::DL.test`. With `bootstrap = "fixed"` (default, as in the original paper and
#' in Pelagatti, 2026) the indicators \eqn{1(Z_t \le Z_j)} are held at their sample values;
#' with `"recompute"` the statistics are recomputed on each bootstrap series, indicators
#' included, as `vrtest` does (slower). The p-value is the share of bootstrap statistics
#' greater than the observed one. For `p = 1` the statistic is computed by sorting
#' (\eqn{O(n \log n)}); for `p >= 2` through the \eqn{(n-p)^2} dominance matrix, which limits
#' the series length to a few thousand observations.
#'
#' @inheritParams mdh_avr
#' @param p Number of lags in the conditioning set.
#' @param statistic `"CvM"` (Cramer--von Mises, default) or `"KS"` (Kolmogorov--Smirnov).
#' @param wild Distribution of the bootstrap weights; default `"mammen"`.
#' @param bootstrap `"fixed"` or `"recompute"` (see Details).
#' @return An object of class `c("mdh_test", "htest")` with `table` (rows `CvM`, `KS`;
#'   columns `statistic`, `p_bootstrap`, from the same weights) and `boot`.
#' @references
#' Dominguez, M. A. and Lobato, I. N. (2003). Testing the martingale difference hypothesis.
#' *Econometric Reviews*, 22(4), 351--377.
#' @examples
#' set.seed(1)
#' mdh_dl(100 * diff(log(EuStockMarkets[, "SMI"])), B = 99)
#' @export
mdh_dl <- function(y, p = 1, statistic = c("CvM", "KS"), B = 499,
                   wild = c("mammen", "rademacher", "normal"), weights = NULL,
                   bootstrap = c("fixed", "recompute")) {
  dname <- deparse1(substitute(y))
  statistic <- match.arg(statistic)
  wild <- match.arg(wild)
  bootstrap <- match.arg(bootstrap)
  y <- check_series(y)
  T <- length(y)
  p <- check_count(p, "p")
  if (p >= T - 2L) stop_("`p` is too large for a series of length ", T, ".")
  W <- resolve_weights(weights, B, T, T, wild, allow_N = FALSE)
  r <- if (bootstrap == "fixed") dl_core(y, p, W) else dl_core_recompute(y, p, W)
  tab <- data.frame(statistic = c(r$Cp, r$Kp), p_bootstrap = c(r$p_Cp_boot, r$p_Kp_boot),
                    row.names = c("CvM", "KS"))
  new_mdh_test(list(
    statistic = stats::setNames(tab[statistic, "statistic"], statistic),
    parameter = c(p = p), p.value = tab[statistic, "p_bootstrap"],
    method = paste0("Dominguez-Lobato test of the martingale difference hypothesis: ",
                    if (statistic == "CvM") "Cramer-von Mises" else "Kolmogorov-Smirnov",
                    " statistic, wild bootstrap (", wild, " weights, indicators ",
                    if (bootstrap == "fixed") "held fixed" else "recomputed", "), B = ", nrow(W)),
    data.name = dname, test = "dl", critical = "bootstrap", table = tab,
    boot = if (statistic == "CvM") r$Cp_boot else r$Kp_boot))
}

#' Generalized spectral test (Escanciano and Velasco, 2006)
#'
#' Cramer--von Mises test of the martingale difference hypothesis based on the generalized
#' spectral distribution function, with wild-bootstrap critical values.
#'
#' The statistic is
#' \deqn{D_n^2 = \sum_{j=1}^{n-1} \frac{1}{(j\pi)^2 (n-j+1)}
#'   \frac{\tilde y_{j+1:n}' K \tilde y_{j+1:n}}{\widehat{\mathrm{var}}(y)},}
#' with \eqn{K_{st} = \exp\{-(y_s - y_t)^2/2\}} the Gaussian kernel of the raw lagged values,
#' as in `vrtest::Gen.Spec.Test`. Because the kernel acts on the raw values, **the test is not
#' invariant to the scale of the series**; like `vrtest`, it is applied to the series as
#' given. It is computed in \eqn{O(Mn\log n)} operations through a trapezoid Fourier
#' representation of the kernel and FFT cross-correlations. The bootstrap series are the
#' demeaned series times the weights, demeaned again; the p-value is the share of bootstrap
#' statistics greater than the observed one.
#'
#' @inheritParams mdh_dl
#' @return An object of class `c("mdh_test", "htest")` with `boot`.
#' @references
#' Escanciano, J. C. and Velasco, C. (2006). Generalized spectral tests for the martingale
#' difference hypothesis. *Journal of Econometrics*, 134(1), 151--185.
#' @examples
#' set.seed(1)
#' mdh_gs(100 * diff(log(EuStockMarkets[1:500, "SMI"])), B = 99)
#' @export
mdh_gs <- function(y, B = 499, wild = c("mammen", "rademacher", "normal"), weights = NULL) {
  dname <- deparse1(substitute(y))
  wild <- match.arg(wild)
  y <- check_series(y)
  T <- length(y)
  W <- resolve_weights(weights, B, T, T, wild, allow_N = FALSE)
  r <- gs_core(y, W)
  new_mdh_test(list(
    statistic = c(D2 = unname(r$stat)), parameter = NULL, p.value = r$p_boot,
    method = paste0("Generalized spectral test (Escanciano and Velasco, 2006); wild bootstrap,",
                    wild, " weights, B = ", nrow(W)),
    data.name = dname, test = "gs", critical = "bootstrap", boot = r$stat_boot))
}

#' Data-driven smooth test (Escanciano and Mayoral, 2010)
#'
#' Neyman-type smooth test of the martingale difference hypothesis with one lag, based on the
#' principal components of a marked empirical process in "variance time", with a
#' data-driven number of components.
#'
#' With \eqn{Y_t} sorted by \eqn{Y_{t-1}}, \eqn{\hat\sigma^2 = n^{-1}\sum_t Y_t^2},
#' \eqn{\tau_n^2(\cdot)} the cumulated share of \eqn{\sum Y_t^2} and
#' \eqn{\omega_j = (j - 1/2)\pi}, the components are, in the form of equation (18) of
#' Escanciano and Mayoral (`form = "eq18"`, default),
#' \deqn{\varepsilon_j = \frac{\sqrt 2}{\sqrt{n\hat\sigma^2}} \sum_t Y_t
#'   \cos\{\omega_j \tau_n^2(Y_{t-1})\},}
#' and in the Riemann--Stieltjes form of their equation (4) (`form = "eq4"`) the sum
#' \eqn{\omega_j\sqrt 2/(n\hat\sigma^2)\sum_t Y_t^2 R_n \sin(\omega_j\tau_n^2)}. With
#' \eqn{T_m = \sum_{j \le m}\varepsilon_j^2}, the number of components maximises
#' \eqn{T_m - \pi(m)} over \eqn{m_0 \le m \le d}, with the switching penalty
#' \eqn{\pi(m) = 2m\log n}, or \eqn{2m} if \eqn{\max_j|\varepsilon_j| > \sqrt{q\log n}}; the
#' statistic \eqn{T_{\tilde m}} is referred to \eqn{\chi^2_{m_0}}.
#'
#' The two forms are asymptotically equivalent, but the published form (4) is badly oversized
#' when the tails are heavy (Pelagatti, 2026, Section 6.8: about 50% rejections at the 5%
#' level for stochastic volatility and \eqn{t_3} noise with \eqn{T = 300}); form (18), used in
#' the paper's simulations, is not. The test is designed for a known zero mean
#' (\eqn{H_0^{(0)}}); `center = TRUE` applies it to the demeaned series, which is not covered by
#' its theory and gives a conservative test.
#'
#' @inheritParams mdh_aq
#' @param m0 Smallest number of components; also the degrees of freedom of the reference
#'   distribution.
#' @param d Largest number of components. Default 5, 8 or 11 for \eqn{n < 150}, \eqn{< 250}
#'   and larger, \eqn{n = T - 1}.
#' @param q Constant of the switching rule.
#' @param center Whether to demean the series first.
#' @param form `"eq18"` (default) or `"eq4"` (see Details).
#' @return An object of class `c("mdh_test", "htest")` with
#'   \item{components}{\eqn{\varepsilon_1, \dots, \varepsilon_d};}
#'   \item{m}{the selected number of components;}
#'   \item{fixed}{list with `statistic` \eqn{T_{n,m_0}} and `p.value` from
#'     \eqn{\chi^2_{m_0}}: the test with the first \eqn{m_0} components (\eqn{T_{n,3}} in
#'     Table 1 of Escanciano and Mayoral).}
#' @references
#' Escanciano, J. C. and Mayoral, S. (2010). Data-driven smooth tests for the martingale
#' difference hypothesis. *Computational Statistics & Data Analysis*, 54(8), 1983--1998.
#' @examples
#' mdh_em(100 * diff(log(EuStockMarkets[, "SMI"])), center = TRUE)
#' @export
mdh_em <- function(y, m0 = 3, d = NULL, q = 2.4, center = FALSE, form = c("eq18", "eq4")) {
  dname <- deparse1(substitute(y))
  form <- match.arg(form)
  y <- check_series(y)
  m0 <- check_count(m0, "m0")
  if (!is.null(d)) {
    d <- check_count(d, "d")
    if (d < m0) stop_("`d` must be at least `m0`.")
  }
  if (!is.numeric(q) || length(q) != 1L || !(q > 0)) stop_("`q` must be a positive number.")
  r <- em_core(y, m0 = m0, d = d, q = q, center = isTRUE(center), form = form)
  if (r$d < m0) stop_("`m0` (", m0, ") exceeds the number of components (", r$d, ").")
  new_mdh_test(list(
    statistic = c(T = r$T_dd), parameter = c(df = m0, m = r$m, d = r$d), p.value = r$p_dd,
    method = paste0("Data-driven smooth test (Escanciano and Mayoral, 2010); components by eq.",
                    sub("eq", "", form), if (isTRUE(center)) ", centred series", ", zero-mean null"),
    data.name = dname, test = "em", critical = "asymptotic",
    components = r$eps, m = r$m,
    fixed = list(statistic = c(T = r$T_m0), p.value = r$p_m0)))
}
