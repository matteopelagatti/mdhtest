# Rejection rates -> LaTeX tables, CSV tables and figures of the paper (SPEC 8.8).
# Ports of make_tables.py, make_extra_tex.py, make_seq_tex.py, make_illustration_tex.py and
# make_figures.py (dev/reference/python): same rows, columns, headers, order, number format
# (percentages with one decimal, "--" when missing) and captions, with the numbers of
# replications and B taken from the run. Base R only.

MAIN_NULLS <- c("IID-N", "IID-t3", "GARCH", "GJR", "ARCH", "SV", "PROD")
MAIN_ALTS  <- c("AR", "NDAR", "TAR", "EXP", "BIL-I", "BIL-II", "ARCH-M", "NLMA", "NLMA-SQ",
                "SIN", "NLMA-X", "BIL-X", "LOGISTIC")

read_rates <- function(out, study) {
  f <- file.path(out, paste0("rates_", study, ".csv"))
  if (!file.exists(f)) return(NULL)
  r <- utils::read.csv(f, stringsAsFactors = FALSE, colClasses = c(c = "character"))
  r$c[is.na(r$c)] <- ""
  r
}

# Rejection frequency (%) at 5% for one cell and test; NA when missing. nan_reject counts
# missing p-values as rejections (raw polynomial on LOGISTIC, as in the paper).
rate_of <- function(rates, dgp, T, test, c = "", nan_reject = FALSE, level = "rej05") {
  if (is.null(rates)) return(NA_real_)
  i <- which(rates$dgp == dgp & rates$T == T & rates$test == test & rates$c == c)
  if (!length(i)) return(NA_real_)
  r <- rates[i[1], ]
  if (nan_reject) {
    n <- r$reps + r$n_na
    if (n == 0) return(NA_real_)
    return(100 * (ifelse(is.na(r[[level]]), 0, r[[level]]) * r$reps + r$n_na) / n)
  }
  100 * r[[level]]
}

fmt1 <- function(x) ifelse(is.na(x) | !is.finite(x), "--", sprintf("%.1f", x))
pct <- function(x) sprintf("%.1f", 100 * x)

quick_note <- function(cfg) if (isTRUE(cfg$quick)) "QUICK MODE: the numbers are meaningless. " else ""

# Replications per T over the given processes: "2000 replications (1000 for $T=1000$)".
reps_text <- function(rates, names) {
  if (is.null(rates)) return("-- replications")
  r <- rates[rates$dgp %in% names, ]
  if (!nrow(r)) return("-- replications")
  n <- tapply(r$reps + r$n_na, r$T, max)
  vals <- sort(unique(n), decreasing = TRUE)
  if (length(vals) == 1) return(sprintf("%d replications", vals[1]))
  big <- names(n)[n == vals[length(vals)]][1]
  sprintf("%d replications (%d for $T=%s$)", vals[1], vals[length(vals)], big)
}

# "2000 replications under the null and 1000 under the alternatives (1000 and 500 for $T=1000$)"
reps_text2 <- function(rates, nulls, alts) {
  n <- function(names) {
    r <- rates[rates$dgp %in% names, ]
    tapply(r$reps + r$n_na, r$T, max)
  }
  a <- n(nulls); b <- n(alts)
  if (!length(a) || !length(b)) return("-- replications")
  if (length(unique(a)) == 1 && length(unique(b)) == 1)
    return(sprintf("%d replications under the null and %d under the alternatives", a[1], b[1]))
  Tb <- names(a)[length(a)]
  sprintf("%d replications under the null and %d under the alternatives (%d and %d for $T=%s$)",
          a[1], b[1], a[[Tb]], b[[Tb]], Tb)
}

write_table <- function(tab, name, dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(tab$tex, file.path(dir, paste0(name, ".tex")))
  utils::write.csv(tab$csv, file.path(dir, paste0(name, ".csv")), row.names = FALSE)
}

lab_dgp <- function(nm) sub("IID-t3", "IID-$t_3$", nm, fixed = TRUE)

# ------------------------------------------------------------------ make_tables.py: table()
generic_table <- function(rates, names, Ts, cols, labels, caption, label, groups = NULL,
                          note = NULL, size = "\\footnotesize", colsep = "4pt",
                          nan_reject = character(0)) {
  L <- c(paste0("\\begin{table}[p]\\centering", size),
         sprintf("\\setlength{\\tabcolsep}{%s}", colsep),
         sprintf("\\caption{%s}", caption), sprintf("\\label{%s}", label),
         paste0("\\begin{tabular}{@{}lr", strrep("r", length(cols)), "@{}}"), "\\toprule")
  if (!is.null(groups)) {
    row <- " & "; c0 <- 3; cm <- character(0)
    for (g in groups) {
      row <- paste0(row, sprintf(" & \\multicolumn{%d}{c}{%s}", g[[2]], g[[1]]))
      if (nzchar(g[[1]])) cm <- c(cm, sprintf("\\cmidrule(lr){%d-%d}", c0, c0 + g[[2]] - 1))
      c0 <- c0 + g[[2]]
    }
    L <- c(L, paste0(row, " \\\\"), paste(cm, collapse = ""))
  }
  L <- c(L, paste0("DGP & $T$ & ", paste(labels, collapse = " & "), " \\\\"), "\\midrule")
  csv <- list()
  present <- function(nm, T) any(rates$dgp == nm & rates$T == T)
  for (i in seq_along(names)) {
    nm <- names[i]
    for (j in seq_along(Ts)) {
      T <- Ts[j]
      if (!present(nm, T)) next
      v <- vapply(cols, function(cc) rate_of(rates, nm, T, cc, nan_reject = cc %in% nan_reject), 0)
      L <- c(L, paste0(if (j == 1) lab_dgp(nm) else "", " & ", T, " & ",
                       paste(fmt1(v), collapse = " & "), " \\\\"))
      csv[[length(csv) + 1]] <- data.frame(DGP = nm, T = T, t(stats::setNames(round(v, 1), cols)),
                                           check.names = FALSE)
    }
    if (i < length(names)) L <- c(L, "\\addlinespace[2pt]")
  }
  L <- c(L, "\\bottomrule", "\\end{tabular}")
  if (!is.null(note))
    L <- c(L, paste0("\\par\\vspace{3pt}\\begin{minipage}{0.97\\textwidth}\\scriptsize ", note,
                     "\\end{minipage}"))
  L <- c(L, "\\end{table}")
  list(tex = L, csv = do.call(rbind, csv))
}

OURS <- list(c("A1.WildBoot", "A$_1$"), c("A1.WildBootLM", "A$_1^{\\mathrm{LM}}$"),
             c("A2.WildBoot", "A$_2$"), c("Ad.WildBoot", "A$_{\\mathrm d}$"),
             c("T2.WildBoot", "T$_2$"), c("T2x.WildBoot", "T$^\\times_2$"),
             c("R2.WildBoot", "R$_2$"), c("Rd.WildBoot", "R$_{\\mathrm d}$"))
COMP <- list(c("AQ", "AQ"), c("AVR", "AVR"), c("DL1", "DL$_1$"), c("DL2", "DL$_2$"), c("GS", "GS"))
OURS_NOTE <- paste0(
  "A: additive; T: pairwise products; T$^\\times$: cross-lag products only; R: random ",
  "projections ($q=3$); subscripts: lags $\\{1\\}$, $\\{1,2\\}$ or the default ",
  "$\\{1,\\dots,\\lfloor T^{0.3}\\rfloor\\}$. All with the bootstrap $F$ test, except ",
  "A$_1^{\\mathrm{LM}}$: design A$_1$ with the bootstrap score test. ",
  "AQ: automatic portmanteau; AVR: automatic ",
  "variance ratio, wild bootstrap; DL$_p$: Cram\\'er--von Mises test of Dom\\'inguez and ",
  "Lobato with $p$ lags; GS: generalized spectral test.")

tables_main <- function(rates, cfg) {
  if (is.null(rates)) return(list())
  Ts <- sort(unique(rates$T))
  nulls <- intersect(MAIN_NULLS, rates$dgp); alts <- intersect(MAIN_ALTS, rates$dgp)
  reps_null <- reps_text(rates, nulls); reps_alt <- reps_text(rates, alts)
  B <- cfg$B; q <- quick_note(cfg)
  out <- list()
  des <- list(c("A1", "A, lag 1"), c("Ad", "A, default lags"), c("T2", "T, lags 1--2"))
  sts <- list(c("F", "$F$"), c("HC3", "$W$"), c("LM", "LM"), c("WildBoot", "WB"))
  cols <- unlist(lapply(des, function(d) paste0(d[1], ".", vapply(sts, `[`, "", 1))))
  labels <- rep(vapply(sts, `[`, "", 2), length(des))
  out$tab_size_stats <- generic_table(rates, nulls, Ts, cols, labels, paste0(q,
    "Empirical size (\\%) of four versions of the regression test at the ",
    "nominal $5\\%$ level, null hypothesis $H_0^{(\\mu)}$. $F$: homoskedastic ",
    "$F$ test; $W$: HC3 Wald test with $F$ reference distribution; LM: robust ",
    "score test with $\\chi^2$ reference distribution; WB: wild bootstrap of the ",
    "$F$ statistic with $B=", B, "$. The numbers of restrictions are ",
    "$d=3$ for the additive design with one lag, $d=9$, $15$ and $21$ for the additive ",
    "design with the default lags at $T=100$, $300$ and $1000$, and $d=21$ for the ",
    "pairwise-product design. ", reps_null, "; the Monte Carlo standard error of an entry near ",
    "$5$ is about $0.5$ ($0.7$ for $T=1000$)."),
    "tab:size-stats", groups = lapply(des, function(d) list(d[2], 4)))
  cols <- c(vapply(OURS, `[`, "", 1), vapply(COMP, `[`, "", 1))
  labels <- c(vapply(OURS, `[`, "", 2), vapply(COMP, `[`, "", 2))
  grp <- list(list("Regression tests", length(OURS)), list("Competing tests", length(COMP)))
  out$tab_size_tests <- generic_table(rates, nulls, Ts, cols, labels, paste0(q,
    "Empirical size (\\%) at the nominal $5\\%$ level: bootstrap versions of the ",
    "regression tests ($k=3$, null $H_0^{(\\mu)}$) and competing tests. ",
    reps_null, ", $B=", B, "$."), "tab:size-tests", groups = grp, note = OURS_NOTE)
  out$tab_power <- generic_table(rates, alts, Ts, cols, labels, paste0(q,
    "Empirical power (\\%) at the nominal $5\\%$ level: bootstrap versions of the ",
    "regression tests ($k=3$, null $H_0^{(\\mu)}$) and competing tests. ",
    reps_alt, ", $B=", B, "$; the Monte Carlo standard error is at most $1.6$ ($2.2$ for $T=1000$)."),
    "tab:power", groups = grp, note = OURS_NOTE, size = "\\scriptsize", colsep = "4.2pt")
  abl <- list(c("A1", "A$_1$"), c("P1", "raw"), c("A1k6", "A$_1$, $k{=}6$"),
              c("R2", "R$_2$, $q{=}3$"), c("R2q6", "R$_2$, $q{=}6$"),
              c("Rd", "R$_{\\mathrm d}$, $q{=}3$"), c("Rdq6", "R$_{\\mathrm d}$, $q{=}6$"))
  out$tab_ablation <- generic_table(rates, c(nulls, alts), Ts,
    paste0(vapply(abl, `[`, "", 1), ".WildBoot"), vapply(abl, `[`, "", 2), paste0(q,
    "Rejection frequencies (\\%) at the nominal $5\\%$ level of variants of the ",
    "regression test (bootstrap $F$ test, $H_0^{(\\mu)}$). raw: cubic polynomial in the ",
    "unranked first lag; $k=6$: six basis functions; $q$: number of random ",
    "projections. For LOGISTIC the raw polynomial fits exactly and the entry ",
    "counts this as a rejection."), "tab:ablation", size = "\\scriptsize",
    nan_reject = "P1.WildBoot")
  out$tab_size_zero <- generic_table(rates, nulls, Ts, paste0(vapply(OURS, `[`, "", 1), ".0"),
    vapply(OURS, `[`, "", 2), paste0(q,
    "Empirical size (\\%) at the nominal $5\\%$ level of the bootstrap versions of the ",
    "regression tests for the zero-mean null $H_0^{(0)}$ (bootstrap $F$ test, except ",
    "A$_1^{\\mathrm{LM}}$: bootstrap score test). ", reps_null, ", $B=", B, "$."), "tab:size-zero")
  out
}

# ------------------------------------------------------------------ make_extra_tex.py
heavy_lab <- function(nm) {
  for (p in list(c("t3", "$t_3$"), c("t2.2", "$t_{2.2}$"), c("t1.5", "$t_{1.5}$"), c("t5", "$t_5$")))
    nm <- gsub(p[1], p[2], nm, fixed = TRUE)
  nm
}

table_heavy <- function(rates, cfg) {
  if (is.null(rates)) return(NULL)
  Ts <- sort(unique(rates$T))
  nulls <- c("IID-t3", "IID-t2.2", "IID-t1.5", "GARCH-t5", "SV")
  alts <- c("AR-N", "AR-t3", "AR-ARCH", "SIGN-N", "SIGN-t3", "TAR-N", "TAR-t3", "EXP-N", "EXP-t3", "MOM-SV")
  cols <- list(c("A1.WildBoot", "WB"), c("A1.HC3", "$W$"), c("A1.LM", "LM"), c("P1.WildBoot", "WB"),
               c("P1.HC3", "$W$"), c("P1.LM", "LM"), c("P1lin.WildBoot", "WB"), c("AQ", "AQ"),
               c("DL1", "DL$_1$"))
  L <- c("\\begin{table}[p]\\centering\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
    paste0("\\caption{", quick_note(cfg), "The rank transform under heavy tails: rejection frequencies (\\%) at the $5\\%$ level, ",
    "$", max(rates$reps + rates$n_na), "$ replications. Ranks: cubic B-splines of the rank of the first lag (design A, $k=3$); ",
    "raw cubic: regression on $Y_{t-1},Y_{t-1}^2,Y_{t-1}^3$; raw linear: regression on $Y_{t-1}$. ",
    "WB: wild bootstrap of the $F$ statistic; $W$: HC3 Wald and LM: robust score, with tabulated critical values. The suffix indicates the innovations: ",
    "N for $N(0,1)$, $t_\\nu$ for standardised Student $t$ (unstandardised in the i.i.d.\\ rows). ",
    "IID-$t_{1.5}$ has infinite variance and lies outside the assumptions of the paper. ",
    "SIGN: $Y_t=0.2\\,\\mathrm{sign}(Y_{t-1})+\\eps_t$; AR-ARCH: $Y_t=0.15\\,Y_{t-1}+\\xi_t$ with the ",
    "ARCH errors of Table~\\ref{tab:dgps}; MOM-SV: $Y_t=\\mathrm e^{h_t}\\{0.15\\,\\mathrm{sign}(Y_{t-1})+\\eps_t\\}$ ",
    "with $h_t$ as in the SV process.}"),
    "\\label{tab:heavy}", "\\begin{tabular}{@{}lr rrr rrr r rr@{}}", "\\toprule",
    " & & \\multicolumn{3}{c}{Ranks} & \\multicolumn{3}{c}{Raw cubic} & Raw linear & \\multicolumn{2}{c}{Other tests}\\\\",
    "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\\cmidrule(lr){9-9}\\cmidrule(l){10-11}",
    paste0("Process & $T$ & ", paste(vapply(cols, `[`, "", 2), collapse = " & "), "\\\\"), "\\midrule",
    "\\multicolumn{11}{@{}l}{\\emph{Martingale difference sequences}}\\\\")
  csv <- list()
  for (blk in list(list(nulls, NULL), list(alts, "\\multicolumn{11}{@{}l}{\\emph{Alternatives}}\\\\"))) {
    if (!is.null(blk[[2]])) L <- c(L, "\\addlinespace[3pt]", blk[[2]])
    for (nm in blk[[1]]) for (j in seq_along(Ts)) {
      T <- Ts[j]
      if (!any(rates$dgp == nm & rates$T == T)) next
      v <- vapply(cols, function(cc) rate_of(rates, nm, T, cc[1]), 0)
      L <- c(L, paste0(if (j == 1) heavy_lab(nm) else "", " & ", T, " & ",
                       paste(sprintf("%.1f", v), collapse = " & "), "\\\\"))
      csv[[length(csv) + 1]] <- data.frame(Process = nm, T = T,
                                           t(stats::setNames(round(v, 1), vapply(cols, `[`, "", 1))),
                                           check.names = FALSE)
    }
  }
  L <- c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  list(tex = L, csv = do.call(rbind, csv))
}

table_boot <- function(main, heavy, cfg) {
  if (is.null(main)) return(NULL)
  BN <- MAIN_NULLS; BA <- MAIN_ALTS; BX <- c("AR-ARCH", "MOM-SV")
  ST <- list(c("WildBoot", "$F$"), c("WildBootW", "$W$"), c("WildBootLM", "LM"))
  DS <- list(c("A1", "A, lag 1 ($d=3$)"), c("R2", "R, lags 1--2 ($d=9$)"), c("T2", "T, lags 1--2 ($d=21$)"))
  src <- function(nm) if (nm %in% BX) heavy else main
  have <- function(names, T) all(vapply(names, function(nm) {
    r <- src(nm); !is.null(r) && any(r$dgp == nm & r$T == T) }, TRUE))
  L <- c("\\begin{table}[p]\\centering\\footnotesize", "\\setlength{\\tabcolsep}{4.2pt}",
    paste0("\\caption{", quick_note(cfg), "Which statistic should be bootstrapped? Rejection frequencies (\\%) at the nominal $5\\%$ level of ",
    "the wild bootstrap tests based on the $F$ statistic, on the robust Wald statistic ($W$) and on the robust ",
    "score statistic (LM), null $H_0^{(\\mu)}$, $B=", cfg$B, "$, on the same simulated series as in ",
    "Tables~\\ref{tab:size-tests}, \\ref{tab:power} and~\\ref{tab:heavy}. Panel A: smallest and largest rejection ",
    "frequency over the seven martingale difference processes of Table~\\ref{tab:dgps}. Panel B: alternatives; ",
    "AR-ARCH and MOM-SV are defined in the caption of Table~\\ref{tab:heavy}.}"),
    "\\label{tab:boot}", "\\begin{tabular}{@{}lr rrr rrr rrr@{}}", "\\toprule",
    paste0(" & & ", paste(sprintf("\\multicolumn{3}{c}{%s}", vapply(DS, `[`, "", 2)), collapse = " & "), "\\\\"),
    "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\\cmidrule(l){9-11}",
    paste0(" & $T$ & ", paste(rep(paste(vapply(ST, `[`, "", 2), collapse = " & "), 3), collapse = " & "), "\\\\"),
    "\\midrule", "\\multicolumn{11}{@{}l}{\\emph{A. Size: range over the seven null processes}}\\\\")
  keys <- unlist(lapply(DS, function(d) paste0(d[1], ".", vapply(ST, `[`, "", 1))))
  csv <- list()
  for (T in c(100, 300, 1000)) {
    if (!have(BN, T)) next
    cells <- vapply(keys, function(k) {
      v <- vapply(BN, function(nm) rate_of(main, nm, T, k), 0)
      sprintf("%.1f--%.1f", min(v), max(v))
    }, "")
    L <- c(L, paste0(" & ", T, " & ", paste(cells, collapse = " & "), "\\\\"))
    csv[[length(csv) + 1]] <- data.frame(panel = "size range", DGP = "", T = T, t(cells), check.names = FALSE)
  }
  L <- c(L, "\\addlinespace[3pt]", "\\multicolumn{11}{@{}l}{\\emph{B. Power}}\\\\")
  for (nm in c(BA, BX)) {
    first <- TRUE
    for (T in if (nm %in% BA) c(100, 300) else c(300, 1000)) {
      r <- src(nm)
      if (is.null(r) || !any(r$dgp == nm & r$T == T)) next
      v <- vapply(keys, function(k) rate_of(r, nm, T, k), 0)
      L <- c(L, paste0(if (first) nm else "", " & ", T, " & ", paste(sprintf("%.1f", v), collapse = " & "), "\\\\"))
      csv[[length(csv) + 1]] <- data.frame(panel = "power", DGP = nm, T = T, t(sprintf("%.1f", v)),
                                           check.names = FALSE)
      first <- FALSE
    }
  }
  L <- c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  csv <- lapply(csv, function(d) { names(d)[4:ncol(d)] <- keys; d })
  list(tex = L, csv = do.call(rbind, csv))
}

table_fsize <- function(rates, asy, cfg) {
  if (is.null(rates)) return(NULL)
  order <- MAIN_NULLS
  Ts <- c(1000, 5000, 25000)
  nrep <- max(rates$reps + rates$n_na)
  L <- c("\\begin{table}[t]\\centering\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
    paste0("\\caption{", quick_note(cfg), "Size (\\%) in long series of the tests with tabulated critical values, nominal level $5\\%$: ",
    "rejection frequencies in $", nrep, "$ replications of the homoskedastic $F$ test, with the asymptotic size ",
    "implied by Theorem~\\ref{thm:null}(iii) in the columns headed $\\infty$, and of the robust Wald test ",
    "($W$) and score test (LM) with $d=21$. The asymptotic size is computed from the eigenvalues of ",
    "$\\sigma^{-2}Q^{-1}\\Omega$, estimated on $", if (isTRUE(cfg$quick)) "10^5" else "10^7",
    "$ simulated observations of each process; for i.i.d.\\ sequences it is exactly $5$.}"),
    "\\label{tab:fsize}", "\\begin{tabular}{@{}l rrrr rrrr rrr rrr@{}}", "\\toprule",
    paste0(" & \\multicolumn{4}{c}{$F$: A, lag 1 ($d=3$)} & \\multicolumn{4}{c}{$F$: T, lags 1--2 ($d=21$)} & ",
           "\\multicolumn{3}{c}{$W$: T, lags 1--2} & \\multicolumn{3}{c}{LM: T, lags 1--2}\\\\"),
    "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}\\cmidrule(lr){10-12}\\cmidrule(l){13-15}",
    "$T/1000$ & 1 & 5 & 25 & $\\infty$ & 1 & 5 & 25 & $\\infty$ & 1 & 5 & 25 & 1 & 5 & 25\\\\",
    "\\midrule")
  csv <- list()
  for (nm in order) {
    if (!any(rates$dgp == nm)) next
    lim <- function(d) {
      if (startsWith(nm, "IID")) return("5.0")
      if (is.null(asy)) return("--")
      v <- asy$size[asy$dgp == nm & asy$design == d]
      if (length(v)) pct(v[1]) else "--"
    }
    g <- function(T, k) fmt1(rate_of(rates, nm, T, k))
    row <- c(vapply(Ts, g, "", k = "A1.F"), lim("A1"), vapply(Ts, g, "", k = "T2.F"), lim("T2"),
             vapply(Ts, g, "", k = "T2.HC3"), vapply(Ts, g, "", k = "T2.LM"))
    L <- c(L, paste0(sub("t3", "$t_3$", nm, fixed = TRUE), " & ", paste(row, collapse = " & "), "\\\\"))
    csv[[length(csv) + 1]] <- data.frame(DGP = nm, t(stats::setNames(row, c(
      paste0("F.A1.T", Ts), "F.A1.inf", paste0("F.T2.T", Ts), "F.T2.inf", paste0("W.T2.T", Ts),
      paste0("LM.T2.T", Ts)))), check.names = FALSE)
  }
  L <- c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  list(tex = L, csv = do.call(rbind, csv))
}

read_theory <- function(paper_dir) {
  utils::read.csv(file.path(paper_dir, "extdata", "local_power_theory.csv"), stringsAsFactors = FALSE)
}

LOCAL_COLS <- list(c("A1", "A1k3", "A$_1$"), c("A1k6", "A1k6", "A$_1$, $k{=}6$"), c("T2", "T2", "T$_2$"),
                   c("T2x", "T2x", "T$^\\times_2$"), c("R2", "R2q3", "R$_2$"), c("DL1", "DL1", "DL$_1$"),
                   c("DL2", "DL2", "DL$_2$"), c("AQ", "linear", "AQ"), c("GS", NA, "GS"))
# Regression designs of the local study are reported with the bootstrap F test.
local_label <- function(k) ifelse(k %in% c("AQ", "GS", "DL1", "DL2"), k, paste0(k, ".WildBoot"))
LOCAL_NAMES <- list(c("linear", "linear"), c("quadratic", "quadratic"), c("cos4", "oscillating"),
                    c("product", "interaction"))

table_local <- function(rates, theory, cfg) {
  if (is.null(rates)) return(NULL)
  T <- rates$T[1]
  nrep <- max(rates$reps + rates$n_na)
  th <- function(g, tk, c) {
    v <- theory$power[theory$direction == g & theory$test == tk & abs(theory$c - c) < 1e-9]
    if (length(v)) v[1] else NA_real_
  }
  mc <- function(g, c, sk) rate_of(rates, g, T, local_label(sk), c = format(c)) / 100
  L <- c("\\begin{table}[t]\\centering\\footnotesize", "\\setlength{\\tabcolsep}{3.6pt}",
    paste0("\\caption{", quick_note(cfg), "Local power in finite samples: rejection frequencies (\\%) at the $5\\%$ level for ",
    "$Y_t=\\eps_t+(c/\\sqrt T)\\,g_t$, $T=", T, "$, $", nrep, "$ replications, wild bootstrap with $B=", cfg$B, "$, and, ",
    "in parentheses, the asymptotic power of Section~\\ref{sec:compare} (for AQ, that of the test ",
    "based on the first autocorrelation). The first row is the size ($c=0$).}"),
    "\\label{tab:local-mc}",
    paste0("\\begin{tabular}{@{}lr", strrep("r", length(LOCAL_COLS)), "@{}}"), "\\toprule",
    paste0("Direction & $c$ & ", paste(vapply(LOCAL_COLS, `[`, "", 3), collapse = " & "), "\\\\"), "\\midrule")
  csv <- list()
  cell <- function(g, c, sk, tk) {
    v <- mc(g, c, sk)
    if (is.na(tk)) return(fmt1(100 * v))
    sprintf("%s (%.0f)", fmt1(100 * v), 100 * th(g, tk, c))
  }
  if (any(rates$dgp == "linear" & rates$c == "0")) {
    L <- c(L, paste0("-- & 0 & ", paste(vapply(LOCAL_COLS, function(cc)
      paste0(fmt1(100 * mc("linear", 0, cc[1])), if (is.na(cc[2])) "" else " (5)"), ""), collapse = " & "), "\\\\"),
      "\\addlinespace[2pt]")
    csv[[length(csv) + 1]] <- data.frame(direction = "size", c = 0, t(stats::setNames(
      round(100 * vapply(LOCAL_COLS, function(cc) mc("linear", 0, cc[1]), 0), 1), vapply(LOCAL_COLS, `[`, "", 1))),
      check.names = FALSE)
  }
  for (gl in LOCAL_NAMES) {
    g <- gl[1]
    cs <- sort(as.numeric(unique(rates$c[rates$dgp == g])))
    cs <- cs[cs > 0]
    if (!length(cs)) next
    for (i in seq_along(cs)) {
      L <- c(L, paste0(if (i == 1) gl[2] else "", " & ", format(cs[i]), " & ",
                       paste(vapply(LOCAL_COLS, function(cc) cell(g, cs[i], cc[1], cc[2]), ""), collapse = " & "), "\\\\"))
      csv[[length(csv) + 1]] <- data.frame(direction = g, c = cs[i], t(stats::setNames(
        round(100 * vapply(LOCAL_COLS, function(cc) mc(g, cs[i], cc[1]), 0), 1), vapply(LOCAL_COLS, `[`, "", 1))),
        check.names = FALSE)
    }
    L <- c(L, "\\addlinespace[2pt]")
  }
  L <- c(L[-length(L)], "\\bottomrule", "\\end{tabular}", "\\end{table}")
  list(tex = L, csv = do.call(rbind, csv))
}

# Figure local-mc: asymptotic curves (lines) and simulated rejection frequencies (points).
fig_local_mc <- function(rates, theory, file) {
  pairs <- list(c("A1k3", "A1", "A, 1 lag, k = 3"), c("A1k6", "A1k6", "A, 1 lag, k = 6"),
                c("T2", "T2", "T, 2 lags (d = 21)"), c("R2q3", "R2", "R, 2 lags, q = 3 (d = 9)"),
                c("DL1", "DL1", "DL, 1 lag"), c("DL2", "DL2", "DL, 2 lags"))
  col <- c("#2a78d6", "#eb6834", "#1baf7a", "#e87ba4", "#4a3aa7", "#e34948")
  lty <- c(1, 2, 3, 4, 5, 6)
  pch <- c(1, 2, 0, 5, 6, 4)
  titles <- c(linear = "(a) linear", quadratic = "(b) quadratic", cos4 = "(c) oscillating",
              product = "(d) interaction")
  grDevices::pdf(file, width = 6.6, height = 5.6)
  on.exit(grDevices::dev.off())
  op <- graphics::par(mfrow = c(2, 2), mar = c(3.6, 3.8, 1.8, 0.6), oma = c(3.2, 0, 0, 0),
                      mgp = c(2.2, 0.6, 0), las = 1, cex = 0.85)
  on.exit(graphics::par(op), add = TRUE)
  T <- if (is.null(rates)) NA else rates$T[1]
  for (g in names(titles)) {
    graphics::plot(NA, xlim = c(0, 6), ylim = c(0, 1.02), xlab = "drift c", ylab = "power",
                   main = titles[[g]], font.main = 1, adj = 0, bty = "l")
    graphics::abline(h = 0.05, col = "grey75", lwd = 0.6)
    graphics::abline(h = seq(0.2, 1, 0.2), col = "grey90", lwd = 0.5)
    for (i in seq_along(pairs)) {
      th <- theory[theory$direction == g & theory$test == pairs[[i]][1], ]
      graphics::lines(th$c, th$power, col = col[i], lty = lty[i], lwd = 1.3)
      if (!is.null(rates)) {
        r <- rates[rates$dgp == g & rates$test == local_label(pairs[[i]][2]), ]
        graphics::points(as.numeric(r$c), r$rej05, col = col[i], pch = pch[i], cex = 0.9, lwd = 1.1)
      }
    }
  }
  graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  graphics::plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
  graphics::legend("bottom", legend = vapply(pairs, `[`, "", 3), col = col, lty = lty, pch = pch,
                   ncol = 3, bty = "n", cex = 0.8, lwd = 1.3, xpd = TRUE, inset = 0.005)
  invisible(file)
}

# ------------------------------------------------------------------ make_seq_tex.py
SEQ_TESTS <- c(A1 = "A1.WildBoot", A1LM = "A1.WildBootLM", A2 = "A2.WildBoot", Ad = "Ad.WildBoot",
               T2 = "T2.WildBoot", T2x = "T2x.WildBoot", R2 = "R2.WildBoot", R2LM = "R2.WildBootLM",
               Rd = "Rd.WildBoot", GS = "GS", EMc = "EMc.eq18.dd", SEQ1 = "SEQ1.AN", SEQ2 = "SEQ2.AN",
               SEQ1asy = "SEQ1.AN.asy", SEQ2asy = "SEQ2.AN.asy", EM18 = "EM.eq18.dd",
               EM4 = "EM.eq4.dd", A1LM0 = "A1.WildBootLM.0")
FIXED_REG <- c("A1", "A1LM", "A2", "Ad", "T2", "T2x", "R2", "Rd")

tables_seq <- function(rates, cfg) {
  if (is.null(rates)) return(list())
  Ts <- c(100, 300, 1000)
  Ts <- Ts[Ts %in% rates$T]
  NULLS <- names(NULL_DGPS); ALTS <- names(ALT_DGPS); ALT12 <- setdiff(ALTS, "LOGISTIC")
  pw <- function(t, n, T) rate_of(rates, n, T, SEQ_TESTS[[t]])
  mean_t <- function(t) vapply(Ts, function(T) mean(vapply(ALT12, function(a) pw(t, a, T), 0)), 0)
  best <- function(a, T) max(vapply(FIXED_REG, function(t) pw(t, a, T), 0))
  short <- function(t) vapply(Ts, function(T) max(vapply(ALT12, function(a) best(a, T) - pw(t, a, T), 0)), 0)
  q <- quick_note(cfg)
  rn <- reps_text(rates, NULLS); rna <- reps_text2(rates, NULLS, ALTS)
  out <- list()
  cols <- list(c("A1LM", "A$_1^{\\mathrm{LM}}$"), c("R2LM", "R$_2^{\\mathrm{LM}}$"), c("T2x", "T$^\\times_2$"),
               c("GS", "GS"), c("EMc", "E\\&M$^{\\mathrm c}$"), c("SEQ1", "SEQ$_1$"), c("SEQ2", "SEQ$_2$"))
  ck <- vapply(cols, `[`, "", 1)
  L <- c("\\begin{table}[p]\\centering\\scriptsize", "\\setlength{\\tabcolsep}{5pt}",
    paste0("\\caption{", q, "Sequential tests: size range and empirical power (\\%) at the nominal $5\\%$ level, null ",
    "$H_0^{(\\mu)}$. SEQ$_1$ and SEQ$_2$: adaptive Neyman statistic with the score bootstrap ",
    "(Section~\\ref{sec:seq-spec}). Same series and Rademacher draws as Table~\\ref{tab:power}; ", rna,
    ", $B=", cfg$B, "$.}"),
    "\\label{tab:seq}", paste0("\\begin{tabular}{@{}lr", strrep("r", length(cols)), "@{}}"), "\\toprule",
    " & & \\multicolumn{5}{c}{Reference tests} & \\multicolumn{2}{c}{Sequential tests}\\\\",
    "\\cmidrule(lr){3-7}\\cmidrule(l){8-9}",
    paste0("DGP & $T$ & ", paste(vapply(cols, `[`, "", 2), collapse = " & "), "\\\\"), "\\midrule",
    sprintf("\\multicolumn{%d}{@{}l}{\\emph{Size: range over the seven martingale difference processes}}\\\\", 2 + length(cols)))
  csv <- list()
  for (T in Ts) {
    cells <- vapply(ck, function(t) { v <- vapply(NULLS, function(n) pw(t, n, T), 0)
      sprintf("%.1f--%.1f", min(v), max(v)) }, "")
    L <- c(L, paste0(" & ", T, " & ", paste(cells, collapse = " & "), "\\\\"))
    csv[[length(csv) + 1]] <- data.frame(row = "size range", T = T, t(stats::setNames(cells, ck)), check.names = FALSE)
  }
  L <- c(L, "\\addlinespace[3pt]", sprintf("\\multicolumn{%d}{@{}l}{\\emph{Power}}\\\\", 2 + length(cols)))
  for (a in ALTS) {
    for (i in seq_along(Ts)) {
      v <- vapply(ck, function(t) pw(t, a, Ts[i]), 0)
      L <- c(L, paste0(if (i == 1) lab_dgp(a) else "", " & ", Ts[i], " & ", paste(fmt1(v), collapse = " & "), "\\\\"))
      csv[[length(csv) + 1]] <- data.frame(row = a, T = Ts[i], t(stats::setNames(fmt1(v), ck)), check.names = FALSE)
    }
    L <- c(L, "\\addlinespace[2pt]")
  }
  L <- c(L, "\\midrule")
  mm <- sapply(ck, mean_t); sh <- sapply(ck, short)
  if (!is.matrix(mm)) { mm <- matrix(mm, nrow = 1, dimnames = list(NULL, ck)); sh <- matrix(sh, nrow = 1, dimnames = list(NULL, ck)) }
  for (i in seq_along(Ts)) {
    L <- c(L, paste0(if (i == 1) "Mean" else "", " & ", Ts[i], " & ", paste(fmt1(mm[i, ]), collapse = " & "), "\\\\"))
    csv[[length(csv) + 1]] <- data.frame(row = "Mean", T = Ts[i], t(stats::setNames(fmt1(mm[i, ]), ck)), check.names = FALSE)
  }
  L <- c(L, "\\addlinespace[2pt]")
  for (i in seq_along(Ts)) {
    L <- c(L, paste0(if (i == 1) "Shortfall" else "", " & ", Ts[i], " & ", paste(fmt1(sh[i, ]), collapse = " & "), "\\\\"))
    csv[[length(csv) + 1]] <- data.frame(row = "Shortfall", T = Ts[i], t(stats::setNames(fmt1(sh[i, ]), ck)), check.names = FALSE)
  }
  L <- c(L, "\\bottomrule", "\\end{tabular}",
    paste0("\\par\\vspace{3pt}\\begin{minipage}{0.97\\textwidth}\\scriptsize ",
      "A$_1^{\\mathrm{LM}}$, R$_2^{\\mathrm{LM}}$: additive design with one lag and random-projection design ",
      "with two lags, bootstrap score test (as in Table~\\ref{tab:boot}); T$^\\times_2$: cross-lag product design, ",
      "bootstrap $F$ test; GS: generalized spectral test; E\\&M$^{\\mathrm c}$: test of Escanciano and Mayoral, ",
      "form~(18), applied to the centred series. Mean: average power over the twelve alternatives other than ",
      "LOGISTIC. Shortfall: largest difference, over the same twelve alternatives, between the power of the most ",
      "powerful regression test of Table~\\ref{tab:power} and that of the test.\\end{minipage}"),
    "\\end{table}")
  out$tab_seq <- list(tex = L, csv = do.call(rbind, csv))

  cols2 <- c("SEQ1", "SEQ1asy", "SEQ2", "SEQ2asy")
  L <- c("\\begin{table}[t]\\centering\\footnotesize", "\\setlength{\\tabcolsep}{6pt}",
    paste0("\\caption{", q, "Sequential tests: empirical size (\\%) at the nominal $5\\%$ level, null $H_0^{(\\mu)}$, adaptive Neyman ",
    "statistic with bootstrap or asymptotic critical values. ", rn, ".}"),
    "\\label{tab:seq-size}", "\\begin{tabular}{@{}lrrrrr@{}}", "\\toprule",
    " & & \\multicolumn{2}{c}{SEQ$_1$ ($d=8$)} & \\multicolumn{2}{c}{SEQ$_2$ ($d=14$)}\\\\",
    "\\cmidrule(lr){3-4}\\cmidrule(l){5-6}", "DGP & $T$ & bootstrap & asymptotic & bootstrap & asymptotic\\\\", "\\midrule")
  csv <- list()
  for (n in NULLS) {
    for (i in seq_along(Ts)) {
      v <- vapply(cols2, function(t) pw(t, n, Ts[i]), 0)
      L <- c(L, paste0(if (i == 1) lab_dgp(n) else "", " & ", Ts[i], " & ", paste(fmt1(v), collapse = " & "), "\\\\"))
      csv[[length(csv) + 1]] <- data.frame(DGP = n, T = Ts[i], t(stats::setNames(round(v, 1), cols2)), check.names = FALSE)
    }
    L <- c(L, "\\addlinespace[2pt]")
  }
  L <- c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  out$tab_seq_size <- list(tex = L, csv = do.call(rbind, csv))

  cols3 <- list(c("EM18", "(18)"), c("EM4", "(4)"), c("A1LM0", "A$_1^{\\mathrm{LM}}$"))
  L <- c("\\begin{table}[t]\\centering\\scriptsize", "\\setlength{\\tabcolsep}{4.5pt}",
    paste0("\\caption{", q, "The test of Escanciano and Mayoral and the additive regression test with one lag under the zero-mean ",
    "null $H_0^{(0)}$: empirical size and power (\\%) at the nominal $5\\%$ level. (18), (4): data-driven test of ",
    "Escanciano and Mayoral with the components computed by their equation~(18) or by the Riemann--Stieltjes sum of ",
    "their equation~(4); A$_1^{\\mathrm{LM}}$: bootstrap score test of $H_0^{(0)}$, $d=4$. Same series as ",
    "Table~\\ref{tab:power}; ", rna, ".}"),
    "\\label{tab:em}", paste0("\\begin{tabular}{@{}l", strrep("rrr", length(Ts)), "@{}}"), "\\toprule",
    paste0(" & ", paste(sprintf("\\multicolumn{3}{c}{$T=%d$}", Ts), collapse = " & "), "\\\\"),
    paste(sprintf("\\cmidrule(%s){%d-%d}", c(rep("lr", length(Ts) - 1), "l"), 3 * seq_along(Ts) - 1, 3 * seq_along(Ts) + 1), collapse = ""),
    paste0("DGP & ", paste(rep(paste(vapply(cols3, `[`, "", 2), collapse = " & "), length(Ts)), collapse = " & "), "\\\\"),
    "\\midrule")
  csv <- list()
  em_row <- function(n) {
    v <- unlist(lapply(Ts, function(T) vapply(cols3, function(cc) pw(cc[1], n, T), 0)))
    csv[[length(csv) + 1]] <<- data.frame(DGP = n, t(stats::setNames(round(v, 1),
      as.vector(outer(vapply(cols3, `[`, "", 1), Ts, paste, sep = ".T")))), check.names = FALSE)
    paste0(lab_dgp(n), " & ", paste(fmt1(v), collapse = " & "), "\\\\")
  }
  for (n in NULLS) L <- c(L, em_row(n))
  L <- c(L, "\\addlinespace[3pt]")
  for (a in ALTS) L <- c(L, em_row(a))
  L <- c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  out$tab_em <- list(tex = L, csv = do.call(rbind, csv))
  out
}

table_em_valid <- function(rates, published, cfg) {
  if (is.null(rates)) return(NULL)
  VD <- c("IID", "GARCH", "SV", "NLMA", "BIL", "SETAR", "EXP")
  ns <- c(100, 200, 300)
  nrep <- max(rates$reps + rates$n_na)
  pub <- function(d, n, test) {
    v <- published$rej05[published$dgp == d & published$n == n & published$test == test]
    if (length(v)) 100 * v[1] else NA_real_
  }
  L <- c("\\begin{table}[t]\\centering\\footnotesize", "\\setlength{\\tabcolsep}{5pt}",
    paste0("\\caption{", quick_note(cfg), "Reproduction of Table~1 of \\citet{EscancianoMayoral2010}: rejection frequencies (\\%) at the ",
    "nominal $5\\%$ level of their data-driven test $T_{n,\\tilde m}$ and of the test with three components ",
    "$T_{n,3}$. (4), (18): our implementation with the components computed by their equation~(4) or~(18), ", nrep, " ",
    "replications; E\\&M: values published by the authors, 1000 replications. GARCH: ",
    "$\\sigma_t^2=0.001+0.01\\,Y_{t-1}^2+0.90\\,\\sigma_{t-1}^2$; BIL is BIL-I and SETAR is TAR of ",
    "Table~\\ref{tab:dgps}; the other processes are as in Table~\\ref{tab:dgps}.}"),
    "\\label{tab:em-valid}", "\\begin{tabular}{@{}lrrrrrrr@{}}", "\\toprule",
    " & & \\multicolumn{3}{c}{$T_{n,\\tilde m}$} & \\multicolumn{3}{c}{$T_{n,3}$}\\\\",
    "\\cmidrule(lr){3-5}\\cmidrule(l){6-8}", "DGP & $n$ & (4) & (18) & E\\&M & (4) & (18) & E\\&M\\\\", "\\midrule")
  csv <- list()
  for (d in VD) {
    for (i in seq_along(ns)) {
      n <- ns[i]
      v <- c(rate_of(rates, d, n, "EM.eq4.dd"), rate_of(rates, d, n, "EM.eq18.dd"), pub(d, n, "EM.dd"),
             rate_of(rates, d, n, "EM.eq4.T3"), rate_of(rates, d, n, "EM.eq18.T3"), pub(d, n, "EM.T3"))
      L <- c(L, paste0(if (i == 1) d else "", " & ", n, " & ", paste(fmt1(v), collapse = " & "), "\\\\"))
      csv[[length(csv) + 1]] <- data.frame(DGP = d, n = n, t(stats::setNames(round(v, 1),
        c("dd_eq4", "dd_eq18", "dd_paper", "T3_eq4", "T3_eq18", "T3_paper"))), check.names = FALSE)
    }
    L <- c(L, "\\addlinespace[2pt]")
  }
  L <- c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  list(tex = L, csv = do.call(rbind, csv))
}

# ------------------------------------------------------------------ make_illustration_tex.py
tex_illustration <- function(app, cfg) {
  get <- function(index, source, quantity) {
    v <- app$value[app$index == index & app$source == source & app$quantity == quantity]
    if (length(v)) v[1] else NA_real_
  }
  f <- function(p) if (is.na(p)) "--" else if (p < 0.0005) "$<$0.001" else sprintf("%.3f", p)
  q <- quick_note(cfg)
  L <- c("\\begin{table}[t]\\centering\\footnotesize", "\\setlength{\\tabcolsep}{4.2pt}",
    paste0("\\caption{", q, "Daily log returns of four European stock indices, 1991--1998 ($T=1859$): first-order ",
    "autocorrelation of the returns and of their squares, and $p$-values of tests of $H_0^{(\\mu)}$. ",
    "Regression tests with $k=3$, with the bootstrap of the $F$ statistic (first line) and of the robust ",
    "score statistic (second line): additive with lag 1 (A$_1$), with lags 1--5 (A$_5$) and with the ",
    "default nine lags (A$_{\\mathrm d}$); pairwise products of lags 1--2 (T$_2$); random projections of ",
    "lags 1--2 with $q=3$ (R$_2$), for which the median $p$-value over ", if (isTRUE(cfg$quick)) 9 else 99,
    " draws of the directions is reported. $B=", if (isTRUE(cfg$quick)) 199 else 9999,
    "$ bootstrap draws for the regression tests ($", if (isTRUE(cfg$quick)) 199 else 1999,
    "$ for R$_2$), $B\\ge", if (isTRUE(cfg$quick)) 199 else 999, "$ for the other tests.}"),
    "\\label{tab:illustration}", "\\begin{tabular}{@{}lrrlrrrrrrrrrr@{}}", "\\toprule",
    " & & & \\multicolumn{6}{c}{Regression tests} & \\multicolumn{5}{c}{Competing tests}\\\\",
    "\\cmidrule(lr){4-9}\\cmidrule(l){10-14}",
    paste0("Index & $\\widehat\\rho_1$ & $\\widehat\\rho_1(Y^2)$ & & A$_1$ & A$_5$ & A$_{\\mathrm d}$ & T$_2$ & R$_2$ & ",
           "AQ & AVR & DL$_1$ & DL$_2$ & GS\\\\"), "\\midrule")
  for (nm in unique(app$index)) {
    g <- function(qq) get(nm, "illustration.py", qq)
    b <- function(qq) get(nm, "illustration_boot.py", qq)
    L <- c(L, paste0(nm, " & ", sprintf("%.3f", g("acf1")), " & ", sprintf("%.3f", g("acf1_sq")), " & $F$ & ",
      paste(vapply(c(g("A1.WildBoot"), g("A5.WildBoot"), g("Ad.WildBoot"), g("T2.WildBoot"), g("R2.median"),
                     g("AQ"), g("AVR"), g("DL1"), g("DL2"), g("GS")), f, ""), collapse = " & "), "\\\\"),
      paste0(" & & & LM & ", paste(vapply(c(b("A1.WildBootLM"), b("A5.WildBootLM"), b("Ad.WildBootLM"),
                                            b("T2.WildBootLM"), b("R2.WildBootLM.median")), f, ""), collapse = " & "),
             " & & & & & \\\\"),
      "\\addlinespace[2pt]")
  }
  c(L[-length(L)], "\\bottomrule", "\\end{tabular}", "\\end{table}")
}

# Fitted conditional mean of the A1 regression against the rank of the lagged return.
fig_application <- function(fits) {
  basis <- function(u) splines::splineDesign(rep(0:1, each = 4), x = u, ord = 4)[, -1, drop = FALSE]
  u <- seq(0.005, 0.995, length.out = 199)
  op <- graphics::par(mfrow = c(2, 2), mar = c(3.4, 3.8, 1.8, 0.6), mgp = c(2.1, 0.6, 0), las = 1, cex = 0.85)
  on.exit(graphics::par(op))
  for (nm in names(fits)) {
    fit <- drop(cbind(1, basis(u)) %*% fits[[nm]]$coef)
    m <- mean(fits[[nm]]$y)
    graphics::plot(u, fit, type = "l", lwd = 1.6, col = "#2a78d6", bty = "l",
                   ylim = range(c(fit, m, 0)), xlab = "rank of the lagged return",
                   ylab = "E[return | rank] (%)", main = nm, font.main = 1, adj = 0)
    graphics::abline(h = m, lty = 2, col = "#52514e")
    graphics::abline(h = 0, col = "grey80", lwd = 0.6)
  }
}

# ------------------------------------------------------------------ all tables
make_all_tables <- function(cfg) {
  dir <- file.path(cfg$out, "tables")
  main <- read_rates(cfg$out, "main"); heavy <- read_rates(cfg$out, "heavy")
  local <- read_rates(cfg$out, "local"); fsize <- read_rates(cfg$out, "fsize")
  emv <- read_rates(cfg$out, "emv")
  asy_f <- file.path(cfg$out, "fsize_asymptotic.csv")
  asy <- if (file.exists(asy_f)) utils::read.csv(asy_f, stringsAsFactors = FALSE) else NULL
  theory <- read_theory(cfg$paper_dir)
  published <- utils::read.csv(file.path(cfg$paper_dir, "extdata", "em_published.csv"), stringsAsFactors = FALSE)
  tabs <- c(tables_main(main, cfg), tables_seq(main, cfg),
            list(tab_heavy = table_heavy(heavy, cfg), tab_boot = table_boot(main, heavy, cfg),
                 tab_fsize = table_fsize(fsize, asy, cfg), tab_local_mc = table_local(local, theory, cfg),
                 tab_em_valid = table_em_valid(emv, published, cfg)))
  written <- character(0)
  for (nm in names(tabs)) if (!is.null(tabs[[nm]])) {
    write_table(tabs[[nm]], nm, dir)
    written <- c(written, nm)
  }
  app_f <- file.path(cfg$out, "application", "application.csv")
  if (file.exists(app_f)) {
    app <- utils::read.csv(app_f, stringsAsFactors = FALSE)
    writeLines(tex_illustration(app, cfg), file.path(dir, "tab_illustration.tex"))
    w <- app[app$source != "illustration_extra.py", ]
    utils::write.csv(w, file.path(dir, "tab_illustration.csv"), row.names = FALSE)
    written <- c(written, "tab_illustration")
  }
  if (!is.null(local)) {
    fig_local_mc(local, theory, file.path(dir, "fig_local_mc.pdf"))
    written <- c(written, "fig_local_mc")
  }
  written
}
