# Checks the R port of the simulated processes (dev/reference/R/dgps.R, copied to
# inst/paper/R/dgps.R) against the Python generators that produced the paper's numbers.
#
# make_dgp_golden.py recorded, for 50 cases, every random draw made by the Python generator
# and the series it returned. Here each R generator receives the same draws, in the same
# order, and must return the same series. Base R only.
#
#   Rscript verify_dgps.R [path/to/dgps.R]      (run from dev/golden; default ../reference/R/dgps.R)

args <- commandArgs(trailingOnly = TRUE)
dgp_file <- if (length(args)) args[1] else file.path("..", "reference", "R", "dgps.R")
env <- new.env()
sys.source(dgp_file, envir = env)

cases  <- read.csv("dgp_replay_cases.csv", stringsAsFactors = FALSE)
draws  <- read.csv("dgp_replay_draws.csv.gz", stringsAsFactors = FALSE)
series <- read.csv("dgp_replay_series.csv.gz")

replay_draws <- function(d) {
  streams <- split(d, d$draw)
  streams <- streams[order(as.integer(names(streams)))]
  used <- 0L
  take <- function(kind, n) {
    used <<- used + 1L
    if (used > length(streams)) stop("the R generator makes more draws than the Python one")
    s <- streams[[used]]
    if (s$kind[1] != kind) stop(sprintf("draw %d: R asks for '%s', Python drew '%s'", used, kind, s$kind[1]))
    if (nrow(s) != n) stop(sprintf("draw %d: R asks for %d values, Python drew %d", used, n, nrow(s)))
    s$value[order(s$pos)]
  }
  list(norm = function(n) take("norm", n),
       t    = function(n, df) take("t", n),
       beta = function(n, a, b) take("beta", n),
       n_used = function() used, n_streams = function() length(streams))
}

gen_for <- function(fam, dgp, c) {
  switch(fam,
         main  = env$ALL_DGPS[[dgp]],
         heavy = env$HEAVY_DGPS[[dgp]],
         emv   = env$EMV_DGPS[[dgp]],
         local = function(T, draw) env$local_dgp(T, as.numeric(c), dgp, draw = draw))
}

res <- do.call(rbind, lapply(seq_len(nrow(cases)), function(i) {
  cs <- cases[i, ]
  dr <- replay_draws(draws[draws$case == cs$case, ])
  y_py <- series$value[series$case == cs$case][order(series$pos[series$case == cs$case])]
  g <- gen_for(cs$family, cs$dgp, cs$c)
  msg <- ""
  y_r <- tryCatch(g(cs$T, draw = dr), error = function(e) { msg <<- conditionMessage(e); NULL })
  if (is.null(y_r)) return(data.frame(family = cs$family, dgp = cs$dgp, c = cs$c, ok = FALSE, max_rel = NA, note = msg))
  if (dr$n_used() != dr$n_streams()) msg <- sprintf("R used %d of %d Python draws", dr$n_used(), dr$n_streams())
  if (length(y_r) != length(y_py)) msg <- sprintf("length %d instead of %d", length(y_r), length(y_py))
  rel <- if (length(y_r) == length(y_py)) max(abs(y_r - y_py) / pmax(1, abs(y_py))) else NA
  data.frame(family = cs$family, dgp = cs$dgp, c = cs$c,
             ok = msg == "" && !is.na(rel) && rel < 1e-10, max_rel = rel, note = msg)
}))

print(res, row.names = FALSE)
cat(sprintf("\n%d of %d cases reproduce the Python series (max relative error %.1e).\n",
            sum(res$ok), nrow(res), max(res$max_rel, na.rm = TRUE)))
if (!all(res$ok)) quit(status = 1)
