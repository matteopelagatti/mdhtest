# mdhtest 0.1.0

First version.

## Tests

* `mdh_reg()`: rank/spline regression tests of the martingale difference hypothesis
  (Pelagatti, 2026) with additive, tensor, cross and random-projection designs, the null of a
  zero or of a constant conditional mean, F, LR, HC3 Wald and robust score statistics, and wild
  bootstrap or asymptotic critical values. `statistic = "auto"` bootstraps the robust score
  statistic when d <= T/30 and the F statistic otherwise.
* `mdh_seq()`: sequential (data-driven) regression tests SEQ1 and SEQ2 with the adaptive Neyman
  and order-selection statistics, score bootstrap or asymptotic critical values (the null laws
  are precomputed and stored in the package).
* The five competitors of the paper: `mdh_aq()` (Escanciano and Lobato, 2009), `mdh_avr()` (Choi,
  1999; wild bootstrap of Kim, 2009), `mdh_dl()` (Dominguez and Lobato, 2003), `mdh_gs()` (Escanciano and Velasco, 2006) and
  `mdh_em()` (Escanciano and Mayoral, 2010).
* `mdh_battery()` runs several tests on one series; `mdh_regressors()` returns the design
  matrix; `mdh_weights()` draws bootstrap weights that several tests can share.
* `print()` and `as.data.frame()` methods for the results.

## Numerics

* Every statistic and bootstrap p-value reproduces the Python implementation used in the paper
  to 1e-8 on 1030 golden values (`tests/testthat/test-golden-*.R`).
* The Dominguez-Lobato test with one lag uses sorting instead of the T x T indicator matrix, and
  the generalized spectral test uses the FFT.

## Reproducing the paper

* `inst/paper/` contains the scripts that reproduce the simulation studies and the application
  of the paper: seeded, parallel and resumable, with LaTeX tables, figures and a statistical
  comparison with the paper's results. See `inst/paper/README.md`.

## Infrastructure

* Continuous integration runs `R CMD check` with `check-standard`: macOS and Windows (R
  release) and Linux (R devel, release and oldrel-1). The repository is public, so GitHub
  Actions minutes are not limited; a private repository would call for `check-release`
  (Linux only) instead.
