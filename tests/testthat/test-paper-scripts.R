# SPEC 5, test 6: the simulated processes and the batteries of inst/paper.

paper_file <- function(...) {
  f <- system.file("paper", ..., package = "mdhtest")
  if (!nzchar(f)) skip("inst/paper not available")
  f
}

test_that("the simulated processes replay the Python draws exactly", {
  skip_on_cran()
  env <- new.env()
  sys.source(paper_file("R", "dgps.R"), envir = env)
  cases <- utils::read.csv(test_path("fixtures", "dgp_replay_cases.csv"), stringsAsFactors = FALSE)
  draws <- utils::read.csv(test_path("fixtures", "dgp_replay_draws.csv.gz"), stringsAsFactors = FALSE)
  series <- utils::read.csv(test_path("fixtures", "dgp_replay_series.csv.gz"))
  # shift: move the beta draws by that many units in the last place (see LOGISTIC below)
  replay <- function(d, shift = 0) {
    streams <- split(d, d$draw)
    streams <- streams[order(as.integer(names(streams)))]
    used <- 0L
    take <- function(kind, n) {
      used <<- used + 1L
      s <- streams[[used]]
      stopifnot(s$kind[1] == kind, nrow(s) == n)
      s$value[order(s$pos)]
    }
    ulp <- function(x) 2^(floor(log2(abs(x))) - 52)
    list(norm = function(n) take("norm", n), t = function(n, df) take("t", n),
         beta = function(n, a, b) { x <- take("beta", n); x + shift * ulp(x) },
         n_used = function() used, n_streams = function() length(streams))
  }
  rel_err <- function(y_r, y_py) max(abs(y_r - y_py) / pmax(1, abs(y_py)))
  gen_for <- function(fam, dgp, c) switch(fam,
    main = env$ALL_DGPS[[dgp]], heavy = env$HEAVY_DGPS[[dgp]], emv = env$EMV_DGPS[[dgp]],
    local = function(T, draw) env$local_dgp(T, as.numeric(c), dgp, draw = draw))
  expect_equal(nrow(cases), 50)
  for (i in seq_len(nrow(cases))) {
    cs <- cases[i, ]
    dr <- replay(draws[draws$case == cs$case, ])
    sel <- series$case == cs$case
    y_py <- series$value[sel][order(series$pos[sel])]
    gen <- gen_for(cs$family, cs$dgp, cs$c)
    y_r <- gen(cs$T, draw = dr)
    expect_identical(dr$n_used(), dr$n_streams(), label = paste(cs$family, cs$dgp, "draws used"))
    expect_length(y_r, length(y_py))
    err <- rel_err(y_r, y_py)
    # LOGISTIC iterates the chaotic map x <- 4x(1 - x) 80 times from a beta draw, so an error
    # of one unit in the last place of the starting value grows to order 1. R's decimal parser
    # uses long double, which is plain double on some platforms (macOS on Apple silicon): there
    # the CSV value can be read one ulp off. The generator is still checked exactly: one of the
    # starting values within 2 ulps of the parsed one must reproduce the Python series.
    if (cs$dgp == "LOGISTIC" && err > 1e-10)
      err <- min(vapply(c(-2, -1, 1, 2), function(k)
        rel_err(gen(cs$T, draw = replay(draws[draws$case == cs$case, ], shift = k)), y_py), 0))
    expect_lte(err, 1e-10, label = paste(cs$family, cs$dgp, "relative error"))
  }
})

test_that("each battery returns the labels of the reference batteries, as p-values", {
  skip_on_cran()
  env <- new.env()
  for (f in c("dgps.R", "batteries.R")) sys.source(paper_file("R", f), envir = env)
  fix <- utils::read.csv(test_path("fixtures", "battery_labels.csv"), stringsAsFactors = FALSE)
  set.seed(6)
  runs <- list(
    list("battery_main", "null process", env$NULL_DGPS[["GARCH"]](120), list(B = 19, null_dgp = TRUE)),
    list("battery_main", "alternative", env$ALT_DGPS[["NLMA"]](120), list(B = 19, null_dgp = FALSE)),
    list("battery_heavy", "null process", env$HEAVY_DGPS[["IID-t3"]](120), list(B = 19, null_dgp = TRUE)),
    list("battery_heavy", "alternative", env$HEAVY_DGPS[["AR-N"]](120), list(B = 19, null_dgp = FALSE)),
    list("battery_heavy", "AR-ARCH or MOM-SV", env$HEAVY_DGPS[["MOM-SV"]](120),
         list(B = 19, null_dgp = FALSE, boot_cell = TRUE)),
    list("battery_heavy", "GARCH-t5", env$HEAVY_DGPS[["GARCH-t5"]](120),
         list(B = 19, null_dgp = TRUE, boot_cell = TRUE)),
    list("battery_local", "all", env$local_dgp(120, 3, "linear"), list(B = 19)),
    list("battery_fsize", "all", env$NULL_DGPS[["SV"]](300), list()),
    list("battery_emv", "all", env$EMV_DGPS[["SV"]](101), list()))
  for (r in runs) {
    p <- do.call(get(r[[1]], envir = env), c(list(r[[3]]), r[[4]]))
    want <- fix$label[fix$battery == r[[1]] & fix$variant == r[[2]]]
    expect_gt(length(want), 0)
    expect_true(all(want %in% names(p)),
                label = paste(r[[1]], r[[2]], "misses", paste(setdiff(want, names(p)), collapse = ", ")))
    ok <- is.na(p) | (p >= 0 & p <= 1)
    expect_true(all(ok), label = paste(r[[1]], r[[2]], "p-values in [0, 1]"))
  }
})
