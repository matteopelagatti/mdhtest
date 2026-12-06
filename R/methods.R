#' Methods for test results
#'
#' `print()` shows the result in the layout of `htest` objects and, when the test computes
#' several statistics at once (`mdh_reg()`, `mdh_seq()`, `mdh_dl()`), a table with all of them
#' and their p-values. A bootstrap p-value of zero is printed as `< 1/B`. `as.data.frame()`
#' returns a one-row summary.
#'
#' @param x An object of class `mdh_test`.
#' @param digits Number of significant digits.
#' @param row.names,optional Ignored; for compatibility with the generic.
#' @param ... Ignored.
#' @return `print()` returns `x` invisibly. `as.data.frame()` returns a data frame with columns
#'   `test`, `statistic`, `parameter`, `p.value` and `critical`.
#' @name mdh_test-methods
#' @examples
#' set.seed(1)
#' r <- mdh_reg(rnorm(300), lags = 1:2, B = 99)
#' r
#' as.data.frame(r)
NULL

#' @rdname mdh_test-methods
#' @export
print.mdh_test <- function(x, digits = getOption("digits"), ...) {
  cat("\n")
  cat(strwrap(x$method, prefix = "\t"), sep = "\n")
  cat("\n")
  cat("data:  ", x$data.name, "\n", sep = "")
  out <- character(0)
  if (length(x$statistic))
    out <- paste(names(x$statistic), "=", format(x$statistic, digits = max(1L, digits - 2L)))
  if (length(x$parameter))
    out <- c(out, paste(names(x$parameter), "=",
                        vapply(x$parameter, format, "", digits = max(1L, digits - 2L))))
  out <- c(out, format_pvalue(x$p.value, x, digits))
  cat(strwrap(paste(out, collapse = ", ")), sep = "\n")
  cat("\n")
  if (!is.null(x$table)) {
    cat("All statistics (same data",
        if (identical(x$critical, "bootstrap")) ", same bootstrap draws", "):\n", sep = "")
    tab <- x$table
    tab[] <- lapply(tab, function(v) signif(v, max(3L, digits - 3L)))
    print(tab)
    cat("\n")
  }
  invisible(x)
}

format_pvalue <- function(p, x, digits) {
  if (is.na(p)) return("p-value = NA")
  if (identical(x$critical, "bootstrap") && p == 0 && length(x$boot))
    return(paste("p-value <", format(1 / length(x$boot), digits = 3)))
  fp <- format.pval(p, digits = max(1L, digits - 3L))
  paste("p-value", if (startsWith(fp, "<")) fp else paste("=", fp))
}

#' @rdname mdh_test-methods
#' @export
as.data.frame.mdh_test <- function(x, row.names = NULL, optional = FALSE, ...) {
  par <- x$parameter
  par_txt <- if (length(par)) {
    paste(paste(names(par), "=", vapply(par, format, "", digits = 4)), collapse = ", ")
  } else NA_character_
  data.frame(test = if (is.null(x$test)) NA_character_ else x$test,
             statistic = unname(x$statistic[1]),
             parameter = par_txt,
             p.value = x$p.value,
             critical = if (is.null(x$critical)) NA_character_ else x$critical,
             stringsAsFactors = FALSE)
}
