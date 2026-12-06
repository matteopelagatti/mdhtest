# The illustration of the paper (SPEC 8.7): daily log returns of four European stock indices,
# datasets::EuStockMarkets (DAX, SMI, CAC, FTSE), T = 1859. Table illustration and the
# numbers of Section 7; port of illustration.py, illustration_boot.py, illustration_extra.py.
#
#   Rscript 06_application.R [--quick] [--out=DIR]
#
# Writes <out>/application/application.csv (columns and quantity names of
# extdata/python_application.csv), tab_illustration.tex and fig_application.pdf.
# Bootstrap: B = 9999 for F and LM, 1999 for Wald (quick mode: 199); projection designs over
# 99 draws of the directions (quick mode: 9).

# Folder of this script (works with Rscript, source() and from the working directory).
PAPER_DIR <- local({
  f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(f)) return(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1]), fixed = TRUE))))
  for (i in rev(seq_len(sys.nframe()))) {
    of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of)))
  }
  if (file.exists("00_setup.R")) return(normalizePath("."))
  stop("Run this script from its folder (inst/paper) or with Rscript.")
})
source(file.path(PAPER_DIR, "00_setup.R"))

out_dir <- file.path(cfg$out, "application")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
B_big  <- if (cfg$quick) 199L else 9999L
B_wald <- if (cfg$quick) 199L else 1999L
B_proj <- if (cfg$quick) 199L else 1999L
n_dirs <- if (cfg$quick) 9L else 99L
U_GRID <- c(0.02, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.98)
DES <- list(A1 = list(lags = 1L), A5 = list(lags = 1:5), Ad = list(lags = NULL), T2 = list(lags = 1:2))

# The basis b(u) of the regressors (k = 3: cubic B-splines on [0, 1] without interior knots,
# first function dropped), as in the package; the fitted conditional mean at rank u is
# cbind(1, b(u)) %*% coefficients.
basis01 <- function(u) splines::splineDesign(rep(0:1, each = 4), x = u, ord = 4)[, -1, drop = FALSE]

# Bootstrap in chunks of at most 2000 replications, to bound memory (B x N weights): with
# equal-sized chunks of the same weights the p-value is the average of the chunk p-values.
reg_chunked <- function(y, lags, design, statistic, B, ...) {
  sizes <- rep(ceiling(B / ceiling(B / 2000)), ceiling(B / 2000))
  sizes[length(sizes)] <- B - sum(sizes[-length(sizes)])
  rs <- lapply(sizes, function(b) mdh_reg(y, lags = lags, design = design, k = 3, null = "mean",
                                          statistic = statistic, critical = "bootstrap",
                                          weights = mdh_weights(b, length(y)), ...))
  tab <- rs[[1]]$table
  tab$p_bootstrap <- Reduce(`+`, Map(function(r, b) r$table$p_bootstrap * b, rs, sizes)) / B
  list(table = tab, design = rs[[1]]$design, coefficients = rs[[1]]$coefficients)
}

rows <- list()
add <- function(index, source, quantity, value)
  rows[[length(rows) + 1L]] <<- data.frame(index = index, source = source, quantity = quantity,
                                           value = as.numeric(value), stringsAsFactors = FALSE)
fits <- list()
t0 <- proc.time()[["elapsed"]]
for (index in colnames(EuStockMarkets)) {
  set.seed(2026)
  y <- 100 * diff(log(as.numeric(EuStockMarkets[, index])))
  T <- length(y)
  yc <- y - mean(y)
  # 1. descriptive statistics
  add(index, "illustration.py", "T", T)
  add(index, "illustration.py", "mean", mean(y))
  add(index, "illustration.py", "sd", stats::sd(y))
  add(index, "illustration.py", "kurt", mean(yc^4) / mean(yc^2)^2)
  add(index, "illustration.py", "acf1", stats::cor(y[-1], y[-T]))
  add(index, "illustration.py", "acf1_sq", stats::cor(y[-1]^2, y[-T]^2))
  # 2. regression tests, H0(mu): asymptotic F, HC3, LM; bootstrap F and LM (B_big); Wald (B_wald)
  for (lab in names(DES)) {
    lags <- if (is.null(DES[[lab]]$lags)) seq_len(floor(T^0.3)) else DES[[lab]]$lags
    design <- if (lab == "T2") "tensor" else "additive"
    a <- reg_chunked(y, lags, design, "F", B_big)
    w <- reg_chunked(y, lags, design, "Wald", B_wald)
    tb <- a$table
    add(index, "illustration.py", paste0(lab, ".F"), tb["F", "p_asymptotic"])
    add(index, "illustration.py", paste0(lab, ".HC3"), tb["Wald", "p_asymptotic"])
    add(index, "illustration.py", paste0(lab, ".LM"), tb["LM", "p_asymptotic"])
    add(index, "illustration.py", paste0(lab, ".WildBoot"), tb["F", "p_bootstrap"])
    add(index, "illustration.py", paste0(lab, ".d"), a$design$d)
    add(index, "illustration_boot.py", paste0(lab, ".WildBoot"), tb["F", "p_bootstrap"])
    add(index, "illustration_boot.py", paste0(lab, ".WildBootLM"), tb["LM", "p_bootstrap"])
    add(index, "illustration_boot.py", paste0(lab, ".WildBootW"), w$table["Wald", "p_bootstrap"])
    if (lab == "A1") fits[[index]] <- list(a = a, y = y, quantiles = NULL)
  }
  # 4. competing tests (after set.seed(2026) and the regression tests above)
  add(index, "illustration.py", "LB5", stats::Box.test(y, lag = 5, type = "Ljung-Box")$p.value)
  add(index, "illustration.py", "AQ", mdh_aq(y, max_lag = 10, q = 2.4)$p.value)
  add(index, "illustration.py", "AVR", mdh_avr(y, B = if (cfg$quick) 199 else 1999, wild = "normal")$p.value)
  add(index, "illustration.py", "DL1", mdh_dl(y, p = 1, B = if (cfg$quick) 199 else 1999,
                                              wild = "mammen")$p.value)
  add(index, "illustration.py", "DL2", mdh_dl(y, p = 2, B = if (cfg$quick) 199 else 999,
                                              wild = "mammen")$p.value)
  add(index, "illustration.py", "GS", mdh_gs(y, B = if (cfg$quick) 199 else 999, wild = "mammen")$p.value)
  # 3. random projections: distribution of the p-value over draws of the directions
  for (lab in c("R2", "R3")) {
    lags <- if (lab == "R2") 1:2 else 1:3
    q <- if (lab == "R2") 3L else 6L
    ps <- t(vapply(seq_len(n_dirs), function(s) {
      set.seed(1000 + s)
      dirs <- matrix(stats::rnorm(length(lags) * q), length(lags), q)
      set.seed(5000 + s)
      r <- mdh_reg(y, lags = lags, design = "projection", k = 3, q = q, directions = dirs,
                   null = "mean", statistic = "F", critical = "bootstrap", B = B_proj)
      c(F = r$table["F", "p_bootstrap"], LM = r$table["LM", "p_bootstrap"], d = r$design$d)
    }, numeric(3)))
    pf <- ps[, "F"]; pl <- ps[, "LM"]
    add(index, "illustration.py", paste0(lab, ".median"), stats::median(pf))
    add(index, "illustration.py", paste0(lab, ".q25"), stats::quantile(pf, 0.25, type = 7))
    add(index, "illustration.py", paste0(lab, ".q75"), stats::quantile(pf, 0.75, type = 7))
    add(index, "illustration.py", paste0(lab, ".share_below_05"), mean(pf < 0.05))
    add(index, "illustration.py", paste0(lab, ".d"), ps[1, "d"])
    if (lab == "R2") {
      add(index, "illustration_boot.py", "R2.WildBoot.median", stats::median(pf))
      add(index, "illustration_boot.py", "R2.WildBoot.share_below_05", mean(pf < 0.05))
      add(index, "illustration_boot.py", "R2.WildBootLM.median", stats::median(pl))
      add(index, "illustration_boot.py", "R2.WildBootLM.share_below_05", mean(pl < 0.05))
    } else {
      add(index, "illustration_boot.py", "R3.WildBootLM.median", stats::median(pl))
      add(index, "illustration_boot.py", "R3.WildBootLM.share_below_05", mean(pl < 0.05))
    }
  }
  # 5. fitted conditional mean of the A1 regression at the ranks U_GRID
  a <- fits[[index]]$a
  reg <- mdh_regressors(y, lags = 1L, design = "additive", k = 3)
  fit_u <- drop(cbind(1, basis01(U_GRID)) %*% a$coefficients)
  res <- reg$y - drop(reg$X %*% a$coefficients)
  for (j in seq_along(U_GRID)) {
    add(index, "illustration_extra.py", paste0("fit.u", U_GRID[j]), fit_u[j])
    add(index, "illustration_extra.py", paste0("quantile.u", U_GRID[j]),
        stats::quantile(y, U_GRID[j], type = 7))
  }
  add(index, "illustration_extra.py", "fit.r2", 1 - sum(res^2) / sum((reg$y - mean(reg$y))^2))
  add(index, "illustration_extra.py", "fit.mean", mean(reg$y))
  fits[[index]]$coef <- a$coefficients
  message(sprintf("%s done (%.0f s)", index, proc.time()[["elapsed"]] - t0))
}
app <- do.call(rbind, rows)
utils::write.csv(app, file.path(out_dir, "application.csv"), row.names = FALSE)

# ---- Table illustration (make_illustration_tex.py) and figure
writeLines(tex_illustration(app, cfg), file.path(out_dir, "tab_illustration.tex"))
grDevices::pdf(file.path(out_dir, "fig_application.pdf"), width = 6.6, height = 4.2)
fig_application(fits)
grDevices::dev.off()
write_provenance("application", cfg, proc.time()[["elapsed"]] - t0,
                 sprintf("B: %d (F, LM), %d (Wald), %d (projections, %d draws of the directions)",
                         B_big, B_wald, B_proj, n_dirs))
message("application written to ", out_dir)
