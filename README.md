
<!-- README.md is generated from README.Rmd. Please edit that file -->

# mdhtest

<!-- badges: start -->

[![R-CMD-check](https://github.com/matteopelagatti/mdhtest/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/matteopelagatti/mdhtest/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

mdhtest tests the martingale difference hypothesis: that the conditional
mean of a time series given its past is constant (or zero). It
implements the rank/spline regression tests of Pelagatti (2026), in
which the series is regressed on cubic B-spline functions of the ranks
of its own lags and the joint significance of the regressors is assessed
with a wild bootstrap. Four designs are available (additive, pairwise
products, cross products, random projections), as well as data-driven
sequential versions. The package also implements the five tests the
paper compares them with: the automatic portmanteau test of Escanciano
and Lobato (2009), the automatic variance ratio test of Choi (1999) with
the wild bootstrap of Kim (2009), the Cramér–von Mises and
Kolmogorov–Smirnov tests of Domínguez and Lobato (2003), the generalized
spectral test of Escanciano and Velasco (2006) and the data-driven
smooth test of Escanciano and Mayoral (2010).

## Installation

The repository is private for now. With a GitHub personal access token
that can read it (stored, for example, in the `GITHUB_PAT` environment
variable):

``` r
# install.packages("remotes")
remotes::install_github("matteopelagatti/mdhtest", build_vignettes = TRUE)
```

## Example

Daily log returns of the Swiss SMI index, 1991–1998:

``` r
library(mdhtest)
y <- 100 * diff(log(EuStockMarkets[, "SMI"]))
set.seed(1)
mdh_reg(y, lags = 1)                   # additive design, one lag, wild bootstrap
#> 
#>  Rank/spline regression test of the martingale difference hypothesis:
#>  additive design, lags 1, k = 3; H0: constant conditional mean; robust
#>  score (LM) statistic (auto: d <= T/30 gives LM, else F), wild
#>  bootstrap, B = 499
#> 
#> data:  y
#> LM = 13.79, d = 3, p-value = 0.008016
#> 
#> All statistics (same data, same bootstrap draws):
#>      statistic p_asymptotic p_bootstrap
#> F        4.735     0.002701    0.022040
#> LR      14.180     0.002667    0.022040
#> Wald    13.910     0.003098          NA
#> LM      13.790     0.003205    0.008016
mdh_seq(y)$p.value                     # sequential test, two lags
#> [1] 0.006012024
mdh_aq(y)$p.value                      # automatic portmanteau test
#> [1] 0.1491996
```

The regression test with one lag rejects, while the
autocorrelation-based portmanteau test does not: the conditional mean of
the SMI return is a monotone but markedly non-linear function of the
previous day’s return. See `vignette("mdhtest")` for the designs, the
choice of statistic and critical values, the sequential tests and the
competitors.

## Reproducing the paper

`inst/paper/` (installed as `system.file("paper", package = "mdhtest")`)
contains the scripts that reproduce the simulation studies and the
application of the paper, with seeded, parallel and resumable execution,
the LaTeX tables and figures, and a comparison with the paper’s results.
A quick run of the whole pipeline (`Rscript run_all.R --quick`) takes
about three minutes; the full simulation takes about 44 core-hours
(12-15 hours on a 4-core laptop). See `inst/paper/README.md`.

## Reference

Pelagatti, M. (2026). Testing the martingale difference hypothesis with
rank-transformed spline regressions. Working paper, University of
Milano-Bicocca.
