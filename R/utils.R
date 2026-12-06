# Input validation and small helpers shared by the public functions.

stop_ <- function(...) stop(..., call. = FALSE)

# Validate the series: numeric vector or univariate ts, no NA/NaN/Inf, not constant, at least
# `min_T` observations. Returns a plain numeric vector.
check_series <- function(y, min_T = 10L, what = "y") {
  if (is.data.frame(y)) stop_("`", what, "` must be a numeric vector or a univariate time series, not a data frame.")
  if (is.matrix(y)) {
    if (ncol(y) != 1L) stop_("`", what, "` must be univariate: it has ", ncol(y), " columns.")
    y <- y[, 1]
  }
  if (!is.numeric(y)) stop_("`", what, "` must be numeric.")
  y <- as.numeric(y)
  if (anyNA(y)) stop_("`", what, "` contains missing values (NA or NaN).")
  if (any(!is.finite(y))) stop_("`", what, "` contains infinite values.")
  if (length(y) < min_T)
    stop_("`", what, "` is too short: ", length(y), " observations, at least ", min_T, " are needed.")
  if (max(y) == min(y)) stop_("`", what, "` is constant.")
  y
}

check_count <- function(x, name, min = 1L) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x != round(x) || x < min)
    stop_("`", name, "` must be a single integer >= ", min, ".")
  as.integer(x)
}

check_lags <- function(lags, T) {
  if (!is.numeric(lags) || !length(lags) || anyNA(lags) || any(lags != round(lags)) || any(lags < 1))
    stop_("`lags` must be a vector of positive integers.")
  lags <- sort(unique(as.integer(lags)))
  if (max(lags) >= T - 1L)
    stop_("The largest lag (", max(lags), ") is too large for a series of length ", T, ".")
  lags
}

# Bootstrap weights: NULL (draw with R's RNG) or a B x T matrix indexed by time; the statistic
# uses the last N columns (observations t = M+1..T). A B x N matrix is also accepted.
# Returns a B x N matrix.
resolve_weights <- function(weights, B, T, N, wild = "rademacher", allow_N = TRUE) {
  if (is.null(weights)) {
    B <- check_count(B, "B")
    W <- mdh_weights(B, T, wild)
  } else {
    if (!is.matrix(weights) || !is.numeric(weights))
      stop_("`weights` must be NULL or a numeric matrix with one row per bootstrap replication.")
    if (anyNA(weights) || any(!is.finite(weights))) stop_("`weights` contains non-finite values.")
    ok <- ncol(weights) == T || (allow_N && ncol(weights) == N)
    if (!ok)
      stop_("`weights` has ", ncol(weights), " columns; it must have ", T,
            if (allow_N && N != T) paste0(" (one per observation) or ", N, " (one per usable observation)"),
            ".")
    W <- weights
  }
  if (ncol(W) == N) W else W[, (ncol(W) - N + 1L):ncol(W), drop = FALSE]
}

fmt_lags <- function(lags) {
  if (length(lags) > 1L && all(diff(lags) == 1L)) paste0(lags[1], ":", lags[length(lags)])
  else paste(lags, collapse = ",")
}

new_mdh_test <- function(x) structure(x, class = c("mdh_test", "htest"))
