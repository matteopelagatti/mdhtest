# NOTE (hand-off kit): reference script from the paper's validation; 'src' points to a local clone of
# the vrtest sources (github.com/cran/vrtest) in the original environment - adapt the path or use library(vrtest).
# Compute the reference statistics with the R code of the CRAN package vrtest
# (sourced from its GitHub mirror) on a set of test series written by Python.
src <- "/home/claude/repos/vrtest/R"
for (f in list.files(src, full.names = TRUE)) source(f)
args <- commandArgs(trailingOnly = TRUE)
dat <- as.matrix(read.csv(args[1], header = FALSE))
out <- matrix(NA_real_, nrow(dat), 9)
colnames(out) <- c("AQ_stat", "AQ_p", "AVR_stat", "AVR_sum", "DL1_Cp", "DL1_Kp", "DL2_Cp", "DL2_Kp", "GS_stat")
for (r in seq_len(nrow(dat))) {
  y <- dat[r, ]; y <- y[!is.na(y)]
  aq <- Auto.Q(y, lags = 10)
  avr <- Auto.VR(y - mean(y))
  d1 <- DLtest(as.matrix(y), 1); d2 <- DLtest(as.matrix(y), 2)
  # GS statistic: replicate the first block of Gen.Spec.Test
  n <- length(y); e <- y - mean(y); v <- var(e); y1 <- y[1:(n - 1)]
  weiexp <- compweexp(y1); CvMexp <- 0
  for (j in 1:(n - 1)) {
    aux2 <- 1 / ((j * pi)^2); aux2 <- aux2 / (n - j + 1)
    CvMexp <- CvMexp + aux2 * t(e[(1 + j):n]) %*% weiexp[1:(n - j), 1:(n - j)] %*% e[(1 + j):n]
  }
  out[r, ] <- c(aq$Stat, aq$Pvalue, avr$stat, avr$sum, d1$Cpstat, d1$Kpstat, d2$Cpstat, d2$Kpstat, CvMexp / v)
}
write.csv(out, args[2], row.names = FALSE)
