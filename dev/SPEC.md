# mdhtest — package specification

R package implementing the tests of the martingale difference hypothesis (MDH) of the paper
*Testing the martingale difference hypothesis with rank-transformed spline regressions*
(M. Pelagatti; draft in `dev/paper/mdh_paper.pdf`) together with the five competing tests it
compares. This document is the contract for the implementation; `CLAUDE.md` describes the
workflow.

Decisions already taken by the author:
- Package name: `mdhtest`.
- API: a **new API** built around the paper's notation, not tied to the `doobr` package.
- Competitors: **all five tests compared in the paper**:
  - AQ (Escanciano–Lobato);
  - AVR (Choi, with Kim's wild bootstrap);
  - DL (Domínguez–Lobato);
  - GS (Escanciano–Velasco);
  - E&M (Escanciano–Mayoral).
- License: **GPL (>= 3)**.
- GitHub repository: **private** until the paper is submitted.
- RStudio project: `mdhtest.Rproj` at the repository root.
- **Paper replication scripts** in `inst/paper/`: the R scripts that carry out the paper's
  Monte Carlo study and its empirical application (§8).
- A Python version will follow in a separate repository, `mdhtest-py` (`import mdhtest`). It
  will mirror this API and pass the same golden tests, so keep function names, argument names
  and defaults stable once agreed with the author.

---------------------------------------------------------------------------------------------

## 1. Sources of truth

| What | Where |
|---|---|
| Definitions, notation, defaults, theory | `dev/paper/mdh_paper.pdf`. Sections are cited below as "paper §x". `dev/paper/mdh_paper.bib` holds the references. |
| **Verified numerical core in R** | `dev/reference/R/ref_impl.R`. It reproduces the Python reference to 1e-8 on every golden case (`dev/golden/verify_golden.R`). **Port this code; do not re-derive the formulas.** |
| Python reference used in the paper | `dev/reference/python/`: `mdtest.py` (regression test), `seq_test.py`, `em_test.py`, `competitors.py` (AQ, AVR, DL, GS, Ljung–Box), `dgps.py` (simulated processes), and the paper's simulation, application and table scripts (§8.1). |
| Golden values | `dev/golden/golden_values.csv` (1046 rows, 76 cases) and `dev/golden/series_*.csv`, written by `dev/golden/make_golden.py`. |
| Deterministic bootstrap weights for the tests | `dev/golden/lcg_weights.R`, identical to `lcg_weights.py`. |
| Data for the illustration | `datasets::EuStockMarkets`; a CSV copy is in `dev/data/`. The returns computed from the R data set reproduce every deterministic number of the paper's illustration to 1e-9. |
| **Simulated processes in R (verified)** | `dev/reference/R/dgps.R`. Replaying the random draws recorded from the Python generators reproduces their series exactly (`dev/golden/verify_dgps.R`: 50 cases, largest relative error 9e-15). |
| **Test batteries of the simulation studies** | `dev/reference/R/paper_batteries.R`: which tests, designs, nulls and weights each study uses, and the label of every p-value (§8.4). Checked statistically against the paper's results by `dev/reference/R/check_batteries.R` (§8.9). |
| The paper's results, for comparison | `dev/paper_reference/*.csv`, written by `make_python_reference.py` from the paper's raw results. |
| Layout of the paper's tables and figures | `dev/paper/tables/tab_*.tex`, `dev/paper/figures/` (unpublished, never committed). |

If the paper and the reference code disagree, the reference code wins (it produced the paper's
numbers); flag the disagreement to the author.

---------------------------------------------------------------------------------------------

## 2. Notation and conventions (paper §2)

**Data and lags.**
- `y`: numeric vector (or `ts`) of length T. Error on `NA`/`Inf`, on non-numeric input, on T too small for the design, and on a constant series.
- Lag set `L = {l_1 < ... < l_p}`, with M = max lag. The usable observations are t = M+1, ..., T, and N = T − M.
- Ranks: `U_{t,i} = rank(y_{t−l_i}) / (N + 1)`, ranking over t = M+1..T, with mid-ranks for ties (`rank(ties.method = "average")`).

**Basis.**
- `b(u)`: cubic B-spline basis on [0, 1] with k columns.
- It has k − 3 equally spaced interior knots and boundary knots 0 and 1.
- The first function is dropped, so span{1, b} is the spline space. For k = 3 the space is that of cubic polynomials.
- Implementation: `splines::splineDesign` (see `bs01()` in `ref_impl.R`).
- Do **not** use `splines::bs()`: its knots depend on the data.

**Designs** (paper §2.3); column order as in `mdh_design_matrix()`:

| `design` | paper | regressors w_t (intercept added in column 1) | d under H0^(mu) |
|---|---|---|---|
| `"additive"` | A | b(U_1), …, b(U_p) | pk |
| `"tensor"` | T | additive + all pairwise products of additive columns (including same-lag products) | pk(pk+1)/2 |
| `"cross"` | T× | additive + products of columns of different lags only | pk + k²p(p−1)/2 |
| `"projection"` | R | b(rank(β_j'U)/(N+1)), j = 1..q, directions β (p × q) | qk |

**Null hypotheses.**
- `null = "zero"`: H0^(0), E[y_t | F_{t−1}] = 0. Test regressors are (1, w_t). Null residuals are y_t. Then d = K + 1.
- `null = "mean"`: H0^(mu), E[y_t | F_{t−1}] = μ. Test regressors are the centred w_t. Null residuals are y_t − ȳ. Then d = K.

**Statistics** (paper eqs. 10–13; `reg_core()`):
- F;
- LR = N log(RSS0/RSS1);
- HC3 Wald W;
- robust score LM = 1'P_A 1, where A has rows ỹ_t z_t'.

**Bootstrap** (paper eq. 14–15).
- Weights: Rademacher.
- Under H0^(0) the bootstrap sample is Y* = v·Y.
- Under H0^(mu) it is Y* = ȳ + v·(Y − ȳ).
- F*: recomputed on (Y*, X); under H0^(mu), RSS0* = RSS0 − (Σ v ỹ)²/N.
- W*: HC3 Wald recomputed with the residuals of Y* on X.
- LM*: score bootstrap, LM* = v'P_A v, with Ω̃ held fixed. This is the same formula under both nulls.
- p-value: mean(T* >= T_obs), as in Algorithm 1 of the paper.

**Weight-matrix convention (important for reproducibility and the golden tests).**
- Every function with a bootstrap takes `weights = NULL` or a B × T matrix indexed by time.
- A statistic that uses observations t = M+1..T uses columns M+1..T. Also accept a B × N matrix.
- If `weights` is `NULL`, the function draws them with R's RNG. Users call `set.seed()`; functions never set seeds.

**p-value conventions** (match the references):

| Tests | Rule |
|---|---|
| Our tests (reg, seq) | mean(T* >= T) |
| AVR | mean(abs(T*) > abs(T)) |
| DL, GS | mean(T* > T) |

---------------------------------------------------------------------------------------------

## 3. User-facing API

All test functions return an object of class `c("mdh_test", "htest")`. Standard `htest` fields:
`statistic` (named), `parameter` (named, e.g. `d`), `p.value`, `method` (long name with the
design/specification), `data.name`. Extra fields per function are listed below. Arguments are
validated with informative errors (`stop(..., call. = FALSE)`).

### 3.1 `mdh_reg()` — rank/spline regression test (paper §2–4)

```r
mdh_reg(y, lags = NULL,
        design = c("additive", "tensor", "cross", "projection"),
        k = 3, q = NULL, directions = NULL,
        null = c("mean", "zero"),
        statistic = c("auto", "LM", "F", "Wald", "LR"),
        critical = c("bootstrap", "asymptotic"),
        B = 499, weights = NULL)
```

**Defaults.**
- `lags`:
  - `"additive"`: `1:floor(T^0.3)` (the default rule, paper §2.5);
  - `"tensor"`, `"cross"` and `"projection"`: `1:2`.
- `q`: `p(p+1)/2` (the paper's rule for detecting interactions, §2.3 and §8). That is 3 for two lags and 6 for three.
- `directions`: `matrix(rnorm(p*q), p, q)` if `NULL`. Store the directions used in the result.
- `statistic = "auto"` follows the paper's rule of thumb (§8): `"LM"` if d <= T/30, else `"F"`. Record which one was chosen in `method`.

**Critical values.**
- `"bootstrap"` (default): the wild bootstrap of §2.4.
- `"asymptotic"`:

| Statistic | Reference distribution |
|---|---|
| F | F(d, N−K−1) |
| LR, LM | χ²_d |
| Wald | W/d against F(d, N−K−1), as in the software (§2.4) |

**Extra fields in the result.**
- `$table`: data.frame with one row per statistic (F, LR, Wald, LM) and columns `statistic`, `p_asymptotic`, `p_bootstrap`. Bootstrap p-values are computed for F and LM, which are cheap and share the same weights; for Wald only when it is the reported statistic.
- `$boot`: bootstrap draws of the reported statistic.
- `$design`: list with `design`, `lags`, `k`, `q`, `directions`, `d`, `N`, `null`.
- `$coefficients`: unrestricted least-squares coefficients. Needed for the optional `plot()` method (§3.8) and for the fitted conditional mean of the illustration (§8.7).

### 3.2 `mdh_seq()` — sequential tests (paper §5)

```r
mdh_seq(y, spec = c("SEQ2", "SEQ1"),
        functional = c("AN", "OS", "LM"),
        critical = c("bootstrap", "asymptotic"),
        B = 499, weights = NULL, nsim = 2e5)
```

**Specifications.**
- `"SEQ1"`: lag 1, orthonormal shifted Legendre polynomials of degree 1..8, one per step.
- `"SEQ2"`: lags 1–2, tensor terms P_i(u1) P_j(u2) with 1 <= i+j <= 4, in blocks by total degree, of sizes 2, 3, 4, 5. Within a block the order is i = deg, deg−1, …, 0.
- See `seq_design_ref()`. The null is H0^(mu) only.

**Functionals.**
- `"AN"` (default): adaptive Neyman, max_j (LM(j) − D_j)/sqrt(2 D_j).
- `"OS"`: order selection, max_j LM(j)/D_j.
- `"LM"`: robust score statistic on all blocks.

**Computation** (`seq_core()`).
- With the Cholesky factor of A'A, η = L⁻¹S.
- The profile is LM(j) = cumsum(η²)[D_j].
- Bootstrap: η* = L⁻¹S*, with S* = Σ z_t v_t ỹ_t.

**Asymptotic p-values.**
- Use the simulated null law of partial sums of independent χ² increments (Theorem 5).
- For SEQ1 and SEQ2, precompute the null laws with 1e6 draws and ship them in `R/sysdata.rda`. Generate them with a script in `data-raw/`.
- Use `nsim` only for custom block structures, if added later.

**Extra fields:**
- `$table`: data.frame with one row per functional (AN, OS, LM) and columns `statistic`, `p_asymptotic`, `p_bootstrap` (bootstrap p-values from the same weights; `NA` when `critical = "asymptotic"`). One call then gives every p-value the simulation study uses (§8.4).
- `$profile` (LM(j) by step), `$selected` (argmax step of AN), `$blocks`, `$boot`.

### 3.3 `mdh_aq()` — automatic portmanteau test (Escanciano & Lobato 2009)

```r
mdh_aq(y, max_lag = 10, q = 2.4)
```
- Robust Box–Pierce with data-driven lag order (switching penalty).
- p-value from χ²_1.
- `parameter`: the selected lag.
- Port `aq_core()`.

### 3.4 `mdh_avr()` — automatic variance ratio test (Choi 1999; wild bootstrap of Kim 2009)

```r
mdh_avr(y, B = 499, wild = c("normal", "mammen", "rademacher"), weights = NULL, demean = TRUE)
```
- QS kernel; AR(1) plug-in bandwidth exactly as `vrtest::AR1`, which drops the last observation.
- Two-sided bootstrap p-value.
- Port `avr_stat_cols()` and `avr_core()`.
- The default `wild = "normal"` matches `vrtest::AutoBoot.test`.

### 3.5 `mdh_dl()` — Domínguez & Lobato (2003)

```r
mdh_dl(y, p = 1, statistic = c("CvM", "KS"), B = 499,
       wild = c("mammen", "rademacher", "normal"), weights = NULL,
       bootstrap = c("fixed", "recompute"))
```
- Statistics on the `vrtest::DLtest` scale (`dl_core()`).
- Bootstrap `"fixed"` (default): the conditioning indicators are held at their sample values, as in the original paper (paper §6.1, footnote). This is the paper's choice.
- Bootstrap `"recompute"`: recomputes them on each bootstrap series, as `vrtest` does. Slow; optional.
- Report both statistics in `$table` (rows CvM and KS; columns `statistic`, `p_bootstrap`), from the same weights.
- Performance:
  - for `p = 1` use sorting (O(n log n) per series) with ties handled as in the dominance definition;
  - for `p >= 2` the (n−p)² dominance matrix is acceptable up to n ≈ 3000; process the bootstrap in chunks to bound memory.

### 3.6 `mdh_gs()` — generalized spectral test (Escanciano & Velasco 2006)

```r
mdh_gs(y, B = 499, wild = c("mammen", "rademacher", "normal"), weights = NULL)
```

**Statistic.**
- D²_n = Σ_j (jπ)⁻² (n−j+1)⁻¹ e_{j+1:n}' K e_{j+1:n} / var(e), with the Gaussian kernel of the raw lagged values (like `vrtest`).
- It is not scale invariant: document this.

**Computation.**
- Port `gs_quadforms()`: a trapezoid Fourier representation of the kernel with FFT cross-correlations, O(M n log n).
- Keep `gs_stat_direct()` (O(n³)) as an internal function, used only in tests for n <= 300.

**Bootstrap.** p-value mean(q* > q).

### 3.7 `mdh_em()` — data-driven smooth test (Escanciano & Mayoral 2010)

```r
mdh_em(y, m0 = 3, d = NULL, q = 2.4, center = FALSE, form = c("eq18", "eq4"))
```
- Components in "variance time".
- Switching penalty: 2m log n, or 2m if max |ε_j| > sqrt(q log n).
- Default dimension d: 5, 8 or 11 for n < 150, < 250 and otherwise.
- p-value from χ²_{m0}.

**Form.**
- `"eq18"` (default): the form used in the paper's simulations.
- `"eq4"`: the Riemann–Stieltjes form as printed in their paper. It is oversized under heavy tails (paper §6.8); document this.

**`center`.**
- `center = FALSE` (default) is the zero-mean version the test was designed for.
- `center = TRUE` is conservative (paper §4.3 and §6.8).

**Extra fields:**
- `$components` (ε_1..ε_d), `$m` (selected).
- `$fixed`: list with `statistic` = T_{n,m0} and `p.value` from χ²_{m0}: the test with the first m0 components, called T_{n,3} in Table 1 of Escanciano and Mayoral and in the paper's Table `tab:em-valid` (`em_core()` already returns it as `T_m0`, `p_m0`).

### 3.8 Utilities and methods

| Item | Status | Description |
|---|---|---|
| `mdh_battery(y, tests = c("reg", "seq", "aq", "avr", "dl1", "dl2", "gs", "em"), B = 499)` | required | Runs several tests on one series. Returns a data.frame with columns test, statistic, parameter, p.value, critical. Used for the illustration (paper §7). |
| `mdh_regressors(y, lags, design, k, q, directions)` | required | Returns `list(y = response, X = design matrix with intercept, M, N)`, for transparency. |
| `mdh_weights(B, T, wild = c("rademacher", "mammen", "normal"))` | required | Draws bootstrap weight matrices with R's RNG. |
| `print.mdh_test` | required | Calls `print.htest`, then prints a compact table for `$table` when present. |
| `as.data.frame.mdh_test` | required | |
| `plot.mdh_test` | optional, v0.2 | For additive `mdh_reg` fits, the estimated conditional mean against the rank of each lag. This is how the SMI result is read in paper §7. |

**Internal functions.** Keep the names, arguments and output names of the `ref_impl.R`
functions for the internal cores (`reg_core()`, `seq_core()`, `em_core()`, `aq_core()`,
`avr_core()`, `dl_core()`, `gs_core()`, …). The paper scripts call `mdhtest:::reg_core()` for
the raw-polynomial designs of the ablation study, which are not part of the API (§8.10).

---------------------------------------------------------------------------------------------

## 4. Package infrastructure

**DESCRIPTION.**
- Title: "Tests of the Martingale Difference Hypothesis".
- Version: 0.1.0.
- License: GPL (>= 3).
- Depends: R (>= 4.1).
- Imports: stats, splines.
- Suggests: testthat (>= 3.0.0), knitr, rmarkdown, vrtest, parallel.
- VignetteBuilder: knitr.
- Encoding: UTF-8.
- `Authors@R`: Matteo Pelagatti as `aut` and `cre`. **Ask the author for the e-mail address and any co-authors.** Do not guess them.

**Documentation.**
- roxygen2 with markdown. Each test's help page gives:
  - the hypothesis (H0^(0) / H0^(mu));
  - the statistic in formulas;
  - the defaults and their justification from the paper;
  - the reference.
- References come from `dev/paper/mdh_paper.bib`. Do not invent DOIs.
- Examples must run in under 5 s (use B = 99).

**Vignette** `mdhtest.Rmd`, "Testing the martingale difference hypothesis".
- Hypotheses; the regression test and its designs; choosing a statistic and critical values (the five recommendations, paper §8); the sequential tests.
- The EuStockMarkets illustration (paper §7): returns `100 * diff(log(EuStockMarkets))`; a battery table for the four indices.
- Tests and diagnostics; comparison with the competitors.
- A short final section "Reproducing the paper" pointing to `system.file("paper", package = "mdhtest")` and its README (§8).
- Keep the vignette's run time under 1 minute (B = 199 there, and say so).

**README.Rmd.**
- Purpose, installation from the private repository (`remotes::install_github("<owner>/mdhtest")` with a token), and a 10-line example.
- One paragraph on `inst/paper/` (what it reproduces, how long a full run takes).

**Other files.**
- NEWS.md.
- `.Rbuildignore`: CLAUDE.md, dev, .claude, data-raw, README.Rmd, .github, *.Rproj, .Rproj.user, `^inst/paper/output$`.
- `.gitignore`: .Rproj.user, .Rhistory, .RData, `dev/paper/`, `inst/paper/output/`.
- `.Rinstignore` (top level) with the line `inst/paper/output`: RStudio's *Install* button runs
  `R CMD INSTALL` on the source folder, which ignores `.Rbuildignore`; without this file a
  finished simulation (hundreds of MB of checkpoints) would be copied into the library.

**CI.** `usethis::use_github_action("check-release")` while the repository is private (Actions minutes are
limited there, and Windows and macOS jobs count several times); `check-standard` once it is public.

---------------------------------------------------------------------------------------------

## 5. Tests (testthat edition 3)

**1. Golden tests** (`tests/testthat/test-golden-*.R`).
- Copy `dev/golden/golden_values.csv` and `series_*.csv` to `tests/testthat/fixtures/`.
- Copy `lcg_weights.R` to `tests/testthat/helper-lcg.R`.
- For every case, rebuild the inputs exactly as `dev/golden/verify_golden.R` does and call the **public API** with those weights:
  - B = 99;
  - LCG seeds: rademacher 1001, mammen 2002, normal 3003;
  - the fixed projection directions.
- Compare:

| Quantity | Tolerance |
|---|---|
| Statistics | `tolerance = 1e-8` |
| Bootstrap p-values with the given weights | equal up to 1e-12 |
| Asymptotic SEQ p-values (simulated laws) | 0.005 |

**2. Invariance and algebra.**
- The design matrix returned by `mdh_regressors()` is invariant to strictly increasing transformations of `y`. It depends on the lags only through their ranks. Check with `exp(y)`.
- The regression and sequential statistics are invariant to the scale of `y`, and under H0^(mu) also to its location.
- LM − d equals the sum of the off-diagonal elements of P_A.
- E*(LM*) = d exactly over all 2^N sign vectors. Test on the internal core function with a small design (for example N = 8, d = 3) by full enumeration.

**3. Input validation.** NA, too short a series, constant series, invalid `lags`, `k < 3`, a weights matrix of the wrong dimension.

**4. Size sanity** (`skip_on_cran()`).
- 200 IID-N series with T = 200; each bootstrap test with B = 99.
- The rejection rate at 5% lies in [0.01, 0.10].
- Keep each file under ~30 s.

**5. Optional cross-check with `vrtest`** (`skip_if_not_installed("vrtest")`).
- AQ statistic, AVR statistic, DL Cp/Kp and the GS statistic equal `vrtest`'s to 1e-8.
- See `dev/reference/R/validate_against_vrtest.R`.
- vrtest may be archived on CRAN; it can be installed from the mirror `github.com/cran/vrtest`.

**6. Paper scripts** (`tests/testthat/test-paper-scripts.R`, `skip_on_cran()`).
- The simulated processes: source `system.file("paper", "R", "dgps.R", package = "mdhtest")` and replay the golden draws exactly as `dev/golden/verify_dgps.R` does (copy `dgp_replay_*` to `tests/testthat/fixtures/`). All 50 cases must agree to 1e-10.
- The batteries: run each battery of `inst/paper/R/batteries.R` once on a short series (B = 19), in each variant, and check that its labels include those of `dev/paper_reference/battery_labels.csv` (written from `dev/reference/R/paper_batteries.R`; copy it to the fixtures) and that every value is a p-value in [0, 1] or `NA`.

---------------------------------------------------------------------------------------------

## 6. Performance targets (indicative, on a laptop)

| Call | Target |
|---|---|
| `mdh_reg(y)`, T = 1000, B = 499 (F or LM bootstrap) | < 0.5 s |
| `mdh_reg(..., statistic = "Wald")`, T = 1000, d = 21, B = 499 | < 3 s |
| `mdh_seq(y)`, T = 1000, B = 499 | < 0.5 s |
| `mdh_gs(y)`, T = 1000, B = 499 | < 15 s |
| `mdh_dl(y, p = 1)`, T = 1000, B = 499 | < 2 s |

The reference implementation in `dev/reference/R/ref_impl.R` already meets these targets.

Measured at T = 1000, B = 499:

| Test | Time |
|---|---|
| Regression, additive, d = 21 (F and LM bootstraps) | 0.05 s |
| Regression, tensor, d = 21, with the Wald bootstrap | 0.13 s |
| SEQ2 | 0.02 s |
| GS | 0.7 s |
| DL (p = 1 or 2, dense) | 0.3 s |
| AVR | 0.14 s |

All of these are pure R. Consider Rcpp only if a target is badly missed, and ask the author first: compiled code needs Rtools on Windows. The run time of the paper's simulations (§8.11) is dominated by GS, DL and the Wald bootstrap: the DL sorting for p = 1 is worth doing.

---------------------------------------------------------------------------------------------

## 7. Defaults chosen here that the author may want to revisit

1. **`null = "mean"` is the default of every function.**
   - The paper's §2.5 describes the doobr/doobpy software, whose default is H0^(0).
   - For returns, H0^(mu) is the safer default.
   - The paper's text on the software will need updating whichever is chosen.
2. **`statistic = "auto"` (the d <= T/30 rule) is the default of `mdh_reg()`**, rather than the bootstrap F of the existing software.
3. **`mdh_seq()` defaults to SEQ2 with AN.** This is the paper's "safest single choice".
4. **Function names** use the prefix `mdh_`.

The paper scripts (§8) never rely on these defaults: they pass every argument explicitly, so
the author can change the defaults without changing the simulation results.

---------------------------------------------------------------------------------------------

## 8. Paper replication scripts (`inst/paper/`)

`inst/paper/` holds the R scripts that carry out the paper's Monte Carlo study and its empirical
application with the public API of the package, so that the published code produces the
published numbers. The folder is installed with the package
(`system.file("paper", package = "mdhtest")`), is not run by `R CMD check`, and its outputs are
written outside the package.

### 8.1 Scope

Paper objects are named by their LaTeX labels and files (the numbering may change).

| Paper | Python source (`dev/reference/python/`) | R script |
|---|---|---|
| Tables `tab:size-stats`, `tab:size-tests`, `tab:power`, `tab:boot` (main processes), `tab:seq`, `tab:em`; Appendix B: `tab:size-zero`, `tab:ablation`, `tab:seq-size` | `run_mc.py`, `run_boot_stats.py`, `run_seq_h2h.py`, `run_em_h2h.py` (all on the same series) | `01_sim_main.R` |
| Table `tab:heavy`; rows AR-ARCH and MOM-SV of `tab:boot` | `run_ablation.py`, `run_boot_stats.py` | `02_sim_heavy.R` |
| Table `tab:local-mc`, Figure `fig:localmc` | `run_local_mc.py`, `make_figures.py` | `03_sim_local.R` |
| Table `tab:fsize`, including its asymptotic column | `run_fsize.py`, `theory_checks.py` | `04_sim_fsize.R` |
| Table `tab:em-valid` (Appendix B) | `em_validate.py` | `05_sim_em_validate.R` |
| Table `tab:illustration` and the numbers of §7 | `illustration.py`, `illustration_boot.py`, `illustration_extra.py` | `06_application.R` |
| Computing times quoted in the text | `timing.py` | `07_timing.R` |
| LaTeX tables and figures | `make_tables.py`, `make_extra_tex.py`, `make_seq_tex.py`, `make_illustration_tex.py`, `make_figures.py` | `08_tables.R` |

**Not ported** (they stay in Python, in `dev/reference/python/`): the numerical evaluation of
asymptotic formulas (`local_power_theory.py`, `theory.py`, `seq_local_power.py`,
`em_local_power.py`: Table `tab:rho2`, Figure `fig:localpower`, Table `tab:seq-local`, the local
power of the E&M test in §4.3) and the numerical checks quoted in the text (`check_*.py`). Where
a table combines simulated and asymptotic numbers (the parentheses of `tab:local-mc`, the lines
of `fig:localmc`), the asymptotic numbers are read from `extdata/local_power_theory.csv`.
The asymptotic column of `tab:fsize` is simple and is computed in R.

### 8.2 Layout

```
inst/paper/
  README.md               what each script reproduces (the table of §8.1), how to run, run times
  run_all.R               runs 01-09 in order
  00_setup.R              configuration shared by all scripts (§8.6)
  01_sim_main.R ... 09_compare_python.R
  R/dgps.R                the simulated processes: dev/reference/R/dgps.R, copied unchanged
  R/batteries.R           the per-replication batteries (§8.5), with the public API
  R/runner.R              seeded, parallel, resumable execution of a study (§8.6)
  R/tables.R              rejection rates, LaTeX tables, figures
  extdata/                the files of dev/paper_reference/ (§8.3)
  output/                 created at run time, never committed or built (see §4)
```

### 8.3 Ready-made pieces in this kit

| File | Use |
|---|---|
| `dev/reference/R/dgps.R` | Every simulated process: `NULL_DGPS` (7), `ALT_DGPS` (13), `HEAVY_DGPS` (15), `local_dgp()`, `EMV_DGPS` (7). Copy to `inst/paper/R/dgps.R` unchanged; if you ever edit it, `dev/golden/verify_dgps.R` must still pass. |
| `dev/reference/R/paper_batteries.R` | The batteries, written with `ref_impl.R`. `inst/paper/R/batteries.R` re-implements them with the public API and must return the same labels (§5, test 6). |
| `dev/reference/R/check_batteries.R` | The comparison with the paper's results that `09_compare_python.R` generalises. |
| `dev/paper_reference/python_reference_rates.csv` | The paper's rejection frequencies at 1, 5 and 10%, one row per study, process, T, c and label (7595 rows). |
| `dev/paper_reference/python_fsize_asymptotic.csv` | The asymptotic sizes of `tab:fsize` computed by the paper's code. |
| `dev/paper_reference/python_application.csv` | Every number of the paper's illustration (index, source script, quantity, value). |
| `dev/paper_reference/local_power_theory.csv` | Asymptotic local power curves (direction, test, c, power), input of `tab:local-mc` and `fig:localmc`. |
| `dev/paper_reference/em_published.csv` | Table 1 of Escanciano and Mayoral (2010) as published, input of `tab:em-valid`. |
| `dev/paper_reference/battery_labels.csv` | The labels each battery returns, by variant (null process, alternative, heavy-tail boot cells): fixture of SPEC §5, test 6. |
| `dev/paper/tables/`, `dev/paper/figures/` | The paper's tables and figures: the layout `08_tables.R` reproduces. |

Copy `python_*.csv`, `local_power_theory.csv` and `em_published.csv` to `inst/paper/extdata/`.

### 8.4 Labels

Every p-value of a study has a canonical label: the key of the Python results, as used in
`python_reference_rates.csv`.

| Label | Meaning |
|---|---|
| `<D>.F`, `<D>.HC3`, `<D>.LM` | design D with tabulated critical values: F test; HC3 Wald, W/d against F(d, N−K−1); robust score against χ²_d |
| `<D>.WildBoot`, `<D>.WildBootLM`, `<D>.WildBootW` | wild bootstrap (Rademacher) of F, of LM and of the Wald statistic |
| suffix `.0` | under H0^(0); without suffix, under H0^(mu) |
| `SEQ1.AN`, `SEQ1.OS`, `SEQ1.LMall`; `SEQ1.AN.asy`, `SEQ1.OS.asy` (and `SEQ2.*`) | sequential tests: score bootstrap; asymptotic law |
| `EM.eq18.dd`, `EM.eq18.T3`, `EM.eq4.dd`, `EM.eq4.T3`; `EMc.*` | E&M: data-driven test and test with m0 = 3 components (`$fixed`), components by eq. (18) or (4); `EMc` on the centred series |
| `LB5`, `AQ`, `AVR`, `DL1`, `DL1k`, `DL2`, `DL2k`, `GS` | Ljung–Box with 5 lags; AQ; AVR; DL with p = 1, 2 (CvM; `k`: KS); GS |

Designs D (k = 3 unless stated; lags "d" = the default rule `1:floor(T^0.3)`):

| D | Design | D | Design |
|---|---|---|---|
| `A1` | additive, lag 1 | `T2x` | cross, lags 1–2 |
| `A2` | additive, lags 1–2 | `R2`, `R2q6` | projection, lags 1–2, q = 3, 6 |
| `Ad` | additive, lags d | `Rd`, `Rdq6` | projection, lags d, q = 3, 6 |
| `A1k6` | additive, lag 1, k = 6 | `P1`, `P1lin` | raw polynomial in y_{t−1} of degree 3, 1 (not ranked; ablation only) |
| `T2` | tensor, lags 1–2 | | |

The R batteries may return more labels than the Python results (for example `WildBootLM` for
every design, which comes free with the F bootstrap); they must return at least all of them.

### 8.5 Studies

| Script | Processes | T | Replications | B | Battery |
|---|---|---|---|---|---|
| `01_sim_main.R` | `NULL_DGPS`, `ALT_DGPS` | 100, 300, 1000 | null 2000, alternatives 1000; at T = 1000: 1000 and 500 | 499 | `battery_main` |
| `02_sim_heavy.R` | `HEAVY_DGPS` | 300, 1000 | 2000 | 499 | `battery_heavy` |
| `03_sim_local.R` | `local_dgp()`: linear with c = 0, 1.5, 3, 4.5; quadratic, cos4, product with c = 1.5, 3, 4.5 | 500 | 1000 | 499 | `battery_local` |
| `04_sim_fsize.R` | `NULL_DGPS` | 1000, 5000, 25000 | 2000 | – | `battery_fsize`, plus `fsize_asymptotic()` per process (40 paths of 250 000 observations) |
| `05_sim_em_validate.R` | `EMV_DGPS`, series of length n + 1 | n = 100, 200, 300 | 2000 | – | `battery_emv` |

What each battery computes on one series (exact definitions in `paper_batteries.R`):

- **`battery_main`.** One Rademacher matrix `V <- mdh_weights(B, T)` shared by every regression
  and sequential test (pass `weights = V`).
  - For each design of `MAIN_DESIGNS`: `mdh_reg(..., null = "mean", statistic = "F",
    critical = "bootstrap", weights = V)`; for `A1`, `Ad`, `T2`, `R2` use `statistic = "Wald"`
    instead, which adds the Wald bootstrap. Read `F`, `HC3`, `LM` (asymptotic) and `WildBoot`,
    `WildBootLM` (`WildBootW`) from `$table`.
  - Under H0^(0) (labels `.0`): every design for the null processes; only `A1` for the
    alternatives (Table `tab:em`).
  - `mdh_seq(y, "SEQ1", weights = V)` and `"SEQ2"`: AN, OS and LM from `$table`.
  - `mdh_em()` with `form = "eq4"`, `"eq18"` and `center = FALSE`, `TRUE`: `$p.value` (`dd`) and
    `$fixed$p.value` (`T3`).
  - `stats::Box.test(y, 5, "Ljung-Box")`, `mdh_aq(y)`, `mdh_avr(y, B, wild = "normal")`.
  - One Mammen matrix `W` shared by `mdh_dl(y, 1, weights = W)`, `mdh_dl(y, 2, weights = W)`
    (CvM and KS from `$table`) and `mdh_gs(y, weights = W)`.
- **`battery_heavy`.** `A1`, `A1k6`, `P1`, `P1lin` under both nulls (F, HC3, LM, WildBoot,
  WildBootLM); AQ; DL1 (CvM). For AR-ARCH, MOM-SV and GARCH-t5 also `A1`, `Ad`, `T2`, `R2` with
  the Wald bootstrap (H0^(mu); both nulls for GARCH-t5, the null process).
- **`battery_local`.** `A1`, `A1k6`, `A2`, `T2`, `T2x`, `R2`, `R2q6` under H0^(mu); AQ; DL1, DL2
  (CvM); GS.
- **`battery_fsize`.** `A1`, `A2`, `T2` under H0^(mu) with `critical = "asymptotic"`: F, HC3, LM.
- **`battery_emv`.** `mdh_em(y, form = "eq4")` and `"eq18"`: `dd` and `T3`.

Projection designs draw new directions in every replication (`directions = NULL`); when the
same design is computed twice on one series (both nulls, or F and Wald), reuse
`$design$directions`. P1 and P1lin are built in `batteries.R` and tested with
`mdhtest:::reg_core()` (§8.10). An error or a non-finite statistic in one test gives `NA` for its
labels and must not stop the replication; `08_tables.R` counts `NA` as a rejection for P1, as
the paper does (for LOGISTIC the raw polynomial fits exactly).

### 8.6 Execution

**Configuration (`00_setup.R`)**, read from environment variables so that scripts run unchanged
from RStudio, `Rscript` or a background job:

| Variable | Default | Meaning |
|---|---|---|
| `MDH_PAPER_OUT` | `"output"` (relative to the working directory) | output folder |
| `MDH_PAPER_CORES` | `parallel::detectCores() - 1` | worker processes |
| `MDH_PAPER_QUICK` | `"0"` | `"1"`: quick mode, outputs under `<out>/quick/` |
| `MDH_PAPER_SEED` | `20261206` | base seed |

On the command line, `--quick`, `--full`, `--cores=N` and `--out=DIR` override the variables
(`Rscript run_all.R --quick --cores=4`); `run_all.R` passes them on to each script.

Quick mode checks the whole pipeline in a few minutes: 10 replications per cell, B = 49,
`fsize_asymptotic()` with 4 paths of 25 000 observations, and in the application B = 199 and 9
draws of the projection directions. Its numbers are meaningless; the tables are labelled
"QUICK MODE" in their captions.

**Runner (`R/runner.R`).**
- A study is a list of cells (process, T, c, replications). Each cell is split into blocks of 50
  replications: a block is one task.
- **Seeds.** Each task sets `set.seed(task_seed, kind = "L'Ecuyer-CMRG", normal.kind =
  "Inversion")`, where `task_seed` is a hash of (base seed, study, process, T, c, block) into
  1..2^31−1 (for example a polynomial rolling hash of the string, base R only). Results then
  do not depend on the number of cores, on the order in which tasks run, or on which cells are
  added later.
- **Parallel.** `parallel::makeCluster(cores)` (PSOCK, which works on Windows);
  `clusterEvalQ()` loads mdhtest and sources `R/dgps.R` and `R/batteries.R` on each worker;
  `parLapplyLB()` over the tasks. With `cores = 1`, run in the main process.
- **Checkpoints.** Each task saves `<out>/raw/<study>/<process>_T<T>[_c<c>]_b<k>.rds`: a matrix
  of p-values (replications × labels) with attributes seed, seconds, package version. Existing
  files are skipped, so an interrupted run resumes where it stopped.
- **Log.** One line per finished task in `<out>/logs/<study>.log` (time, cell, block, seconds).
- **Rates.** At the end, `<out>/rates_<study>.csv` with the columns of
  `python_reference_rates.csv`: study, dgp, T, c, test, reps, n_na, rej01, rej05, rej10.
- **Provenance.** `<out>/provenance_<study>.txt`: package version, git commit if available,
  `R.version.string`, `sessionInfo()`, BLAS, RNG kind, base seed, quick or full, cores, date,
  total time.

The scripts do not need a fixed working directory beyond finding their own folder: run them
from `inst/paper/` in the repository, or from a copy made with
`file.copy(system.file("paper", package = "mdhtest"), "<dir>", recursive = TRUE)`. They use the
**installed** mdhtest (`library(mdhtest)`) and record its version.

### 8.7 The application (`06_application.R`)

Data: `datasets::EuStockMarkets`; for each index (DAX, SMI, CAC, FTSE)
`y <- 100 * diff(log(EuStockMarkets[, index]))`, T = 1859. As `illustration.py`,
`illustration_boot.py` and `illustration_extra.py`:

1. T, mean, sd, kurtosis (fourth central moment over the squared variance, both with
   denominator T), first-order autocorrelation of y and of y².
2. Designs A1, A5 (lags 1:5), Ad (default lags, 9), T2; k = 3; H0^(mu): asymptotic p-values of
   F, HC3 and LM; bootstrap of F and LM with B = 9999; bootstrap of the Wald statistic with
   B = 1999; d.
3. Projection designs R2 (lags 1:2, q = 3) and R3 (lags 1:3, q = 6): for s = 1, …, 99 draw the
   directions after `set.seed(1000 + s)` and bootstrap (F and LM, B = 1999) after
   `set.seed(5000 + s)`; report the median, the quartiles and the share of p-values below 0.05.
4. LB5; AQ; AVR (B = 1999); DL1 (B = 1999); DL2 (B = 999); GS (B = 999). Seed: `set.seed(2026)`
   before each index.
5. The fitted conditional mean of the A1 regression at the ranks
   u = 0.02, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.98 (`$coefficients` times
   `cbind(1, b(u))`), the matching quantiles of y (`quantile(type = 7)`), R² and the mean.

Output: `<out>/application/application.csv` with the columns and quantity names of
`python_application.csv`, `tab_illustration.tex`, and `fig_application.pdf` (the fitted
conditional mean of item 5 for the four indices, against the rank of the lagged return).
Deterministic quantities (items 1, 2 asymptotic, 4 LB5/AQ, 5) must equal the paper's to 1e-8:
the reference implementation does. Bootstrap p-values agree within simulation error.

### 8.8 Tables and figures (`08_tables.R`)

From `rates_*.csv` (and the application output) write to `<out>/tables/` the LaTeX tables of
§8.1 with the layout of `dev/paper/tables/tab_*.tex`: same rows, columns, headers, order,
number format (percentages with one decimal, `--` for missing) and caption, with the numbers of
replications and B filled in from the run. Port the logic from the Python scripts:
`make_tables.py` (size-stats, size-tests, power, ablation, size-zero), `make_extra_tex.py`
(heavy, boot, fsize, local-mc), `make_seq_tex.py` (seq with its rows Mean and Shortfall, em,
seq-size, em-valid), `make_illustration_tex.py` (illustration). Also write every table as CSV.
Figure `fig_local_mc.pdf`: four panels (linear, quadratic, oscillating = cos4, interaction =
product), asymptotic curves from `extdata/local_power_theory.csv` as lines and the simulated
rejection frequencies as points, for A1, A1k6, T2, R2, DL1, DL2, as in `make_figures.py`; base
graphics, `grDevices::pdf()`, a colour-blind-safe palette with distinct line types and markers.

The numbers quoted in the paper's text (`numbers_*.tex`, written by `make_text_numbers.py`,
`make_extra_tex.py` and `make_seq_tex.py`) are not part of the package.

### 8.9 Comparison with the paper (`09_compare_python.R`)

Joins `rates_<study>.csv` with `extdata/python_reference_rates.csv` on study, dgp, T, c and test,
and for every pair with both sides available computes the two-sample statistic
z = (r_R − r_Py) / sqrt(p̄(1 − p̄)(1/n_R + 1/n_Py)) at the 5% level (skip pairs with p̄ = 0 or 1).
It writes `<out>/compare_python.csv` and prints: the number of comparisons; mean and sd of z;
the shares beyond ±2 and ±3; the pairs with |z| > 4; Python labels missing from the R results.
Under correct replication z is roughly N(0, 1); it is positively correlated within a cell,
because all tests share the series. It also compares `fsize_asymptotic()` with
`python_fsize_asymptotic.csv` and the application with `python_application.csv` (absolute
differences; deterministic quantities to 1e-8).

**`--check` subset.** `Rscript 09_compare_python.R --check` runs the cells and replications of
`dev/reference/R/check_batteries.R` (16 cells, about 20 core-minutes) through the package
batteries and compares them. The reference batteries gave: 971 comparisons, z with mean −0.16
and sd 1.06, 6.4% beyond ±2, three beyond ±3, largest |z| 3.2, and every Python label of these
cells present. The package batteries should look the same.

### 8.10 Rules for the scripts

- Public API only, with one exception: `mdhtest:::reg_core()` for P1 and P1lin.
- Pass every argument explicitly (designs, lags, k, q, null, statistic, critical, B, weights):
  the simulation must not depend on the package defaults (§7).
- Scripts may call `set.seed()`; package functions never do.
- Base R plus `parallel` and mdhtest only: no tidyverse, data.table or ggplot2. LaTeX with
  `sprintf()`/`writeLines()`, figures with base graphics.
- Never write inside the installed package or into `inst/paper/` other than `output/`.
- Every script runs on its own (`Rscript 03_sim_local.R`) and through `run_all.R`.

### 8.11 Run times

Measured with the reference batteries on one core of a cloud machine (seconds per replication):

| Study | T | Seconds per replication |
|---|---|---|
| main | 100 / 300 / 1000 | null processes 0.27 / 0.67 / 2.5; alternatives 0.18 / 0.60 / 2.1 |
| heavy | 300 / 1000 | 0.08 / 0.5; AR-ARCH, MOM-SV, GARCH-t5 0.2 / 0.9 |
| local | 500 | 0.58 |
| fsize | 1000 / 5000 / 25000 | 0.01 / 0.03 / 0.16 |

In total about 25 core-hours: main 15, heavy 5.5, local 2, fsize 1, the rest a few minutes.
At T = 1000 a replication of the main study spends 0.9 s in GS, 0.75 s in DL1 and DL2 and
0.45 s in the four Wald bootstraps. On an 8-core machine the whole study takes about 3–4 hours;
run it as an RStudio background job or with `Rscript run_all.R`. **Claude Code runs quick mode
and the `--check` subset only; the author starts the full run.** Report measured package
timings in `inst/paper/README.md`.
