# CLAUDE.md — building the R package `mdhtest`

You are building **mdhtest**, an R package implementing the tests of the martingale difference
hypothesis from Matteo Pelagatti's paper (draft in `dev/paper/mdh_paper.pdf`) and the five
competing tests it compares, together with the scripts that reproduce the paper's simulations
and its application (`inst/paper/`). The full specification is **`dev/SPEC.md`**: read it
completely before writing code. This folder is the package root. It must be named `mdhtest`,
and it already contains this file and `dev/`.

## What is already done (do not redo it)

- **Verified numerical core.** `dev/reference/R/ref_impl.R` implements every test in base R.
  `dev/golden/verify_golden.R` shows that it reproduces the Python reference used in the paper on
  1030 golden quantities to 1e-8. Port this code into the package; do not re-derive formulas.
- **Golden values.** `dev/golden/golden_values.csv` plus `series_*.csv`.
- **Deterministic bootstrap weights.** `dev/golden/lcg_weights.R`, which makes bootstrap p-values
  reproducible across languages.
- **Verified simulated processes.** `dev/reference/R/dgps.R` reproduces the paper's Python
  generators exactly (`dev/golden/verify_dgps.R`).
- **Reference test batteries of the simulation studies.** `dev/reference/R/paper_batteries.R`,
  checked against the paper's results (`dev/reference/R/check_batteries.R`), and the paper's
  results as CSV in `dev/paper_reference/`.
- **Decisions already taken by the author.**
  - New API with prefix `mdh_`, as in SPEC §3.
  - All five competitors (AQ, AVR, DL, GS, E&M).
  - GPL (>= 3).
  - **Private** GitHub repository.
  - RStudio project.
  - A folder `inst/paper/` with the scripts that carry out the simulations and the
    application of the paper (SPEC §8).
  - A Python version will follow in a separate repository (`mdhtest-py`, `import mdhtest`)
    that mirrors this API.

## Ask the author before you start

1. The maintainer e-mail address and any co-authors, for `Authors@R`. Never guess an e-mail
   address.
2. Confirm the GitHub account or organisation for the repository: `gh api user --jq .login`
   gives the logged-in account.
3. Mention SPEC §7, the defaults chosen in the spec, and ask whether to keep them.

## Environment (Windows)

- Use `Rscript -e "..."` for R commands.
- Required R packages: devtools, usethis, roxygen2, testthat, knitr, rmarkdown, remotes. Install
  any that are missing from CRAN. `parallel` ships with R.
- Check git with `git --version`, and the GitHub CLI with `gh auth status`. If gh is missing or
  not logged in, ask the author to install it (`winget install GitHub.cli`) and run
  `gh auth login`. Do not try to handle credentials yourself.

## Plan (commit after each phase)

**0. Preflight.**
- Check the environment above.
- From `dev/golden`, run `Rscript verify_golden.R` (0 mismatches) and `Rscript verify_dgps.R`
  (50 of 50 cases). This confirms that the references behave the same on this machine.

**1. Scaffold.**
- `usethis::create_package(".", rstudio = TRUE, open = FALSE)` creates DESCRIPTION, NAMESPACE,
  `R/` and `mdhtest.Rproj`.
- Then, in order: `use_gpl3_license()`, `use_testthat(3)`, `use_roxygen_md()`,
  `use_readme_rmd(open = FALSE)`, `use_news_md(open = FALSE)` and
  `use_vignette("mdhtest", "Testing the martingale difference hypothesis")`.
- Build-ignore: `CLAUDE.md`, `dev`, `.claude`, `data-raw`, `^inst/paper/output$`.
- `.gitignore`: `.Rproj.user`, `.Rhistory`, `.RData`, `dev/paper/`, `inst/paper/output/`. The
  paper and its tables are unpublished and must not go into git.
- `.Rinstignore` with the line `inst/paper/output` (SPEC §4).
- Run `git init`, set the default branch to `main`, and make the first commit.

**2. Core.**
- Port `ref_impl.R` into internal files:
  - `R/core-design.R` (ranks, B-splines, Legendre, designs);
  - `R/core-reg.R`;
  - `R/core-seq.R`;
  - `R/comp-aq.R`, `R/comp-avr.R`, `R/comp-dl.R`, `R/comp-gs.R`, `R/comp-em.R`.
- Keep the numerics identical, and keep the internal function names, arguments and output
  names of `ref_impl.R` (the paper scripts call `mdhtest:::reg_core()`). Refactor only behind
  passing golden tests.
- Make the performance improvements listed in SPEC §3.5 (DL sorting) and §6.

**3. API.**
- `mdh_reg`, `mdh_seq`, `mdh_aq`, `mdh_avr`, `mdh_dl`, `mdh_gs`, `mdh_em`, `mdh_battery`,
  `mdh_regressors`, `mdh_weights`.
- S3 methods `print.mdh_test` and `as.data.frame.mdh_test`.
- Follow SPEC §2 and §3, including the weight-matrix convention, `$table` of `mdh_seq()` and
  `$fixed` of `mdh_em()`.
- Precompute the SEQ1/SEQ2 null laws in `data-raw/` and write them to `R/sysdata.rda`.

**4. Tests.** Implement SPEC §5, tests 1–5. The golden tests must call the public API.

**5. Paper scripts (`inst/paper/`).** SPEC §8.
- Copy `dev/reference/R/dgps.R` to `inst/paper/R/dgps.R` unchanged, and the CSV files of
  `dev/paper_reference/` (except `battery_labels.csv`, a test fixture) to `inst/paper/extdata/`.
- Write `R/batteries.R` with the public API, following `dev/reference/R/paper_batteries.R`
  label by label; then `R/runner.R`, `R/tables.R`, `00_setup.R`, the scripts `01`–`09`,
  `run_all.R` and `README.md`.
- Add SPEC §5 test 6 (simulated processes and battery labels).
- Install the package (`devtools::install()`), then from `inst/paper/`:
  1. **quick mode** end to end: `Rscript run_all.R --quick`. Every script must run and every
     table and figure must be written. Look at the tables against `dev/paper/tables/`: same
     layout.
  2. **the check subset**: `Rscript 09_compare_python.R --check` (about 20 core-minutes). The z
     statistics must look like those of the reference batteries (SPEC §8.9). If they do not,
     find the cause before going on; do not tune anything to make them fit.
  3. Measure single-test timings with `07_timing.R` and put the full-run estimate in
     `inst/paper/README.md`.
- **Do not start the full run** (about 25 core-hours). The author starts it.

**6. Documentation.**
- roxygen2 for every exported function, with formulas, defaults and references taken from
  `dev/paper/mdh_paper.bib`.
- The vignette with the EuStockMarkets illustration and the section "Reproducing the paper".
- README.Rmd, then `devtools::build_readme()`.
- NEWS.md.

**7. Check.**
- `devtools::document()`, then `devtools::check()`. Target: 0 errors, 0 warnings, 0 notes.
- Fix everything. Report any remaining NOTE with its reason.

**8. GitHub.**
- `gh repo create mdhtest --private --source . --remote origin --push --description "Tests of the martingale difference hypothesis (R package)"`
- Add CI with `usethis::use_github_action("check-release")` (Linux only), then commit and push.
  GitHub Actions minutes are limited on private repositories and Windows and macOS jobs count
  several times; switch to `check-standard` when the repository becomes public, and say so in
  NEWS.md.
- Check that the workflow runs: `gh run list`.

**9. Hand back.** Tell the author:
- what was built;
- the test and check results;
- the results of the quick run and of the check subset;
- how to start the full simulation and how long it will take on this machine;
- the repository URL;
- that `mdhtest.Rproj` opens the project in RStudio;
- anything left open, such as the optional `plot()` method of SPEC §3.8 or questions for the
  paper.

## Rules

- **Golden values are the contract.**
  - Never edit `dev/golden/*` or `dev/paper_reference/*`. If you believe a reference value is
    wrong, stop and explain why to the author.
  - Only the author can regenerate the values, with `dev/golden/make_golden.py`,
    `dev/golden/make_dgp_golden.py` and `dev/paper_reference/make_python_reference.py`.
- **Ask before you:**
  - change a numerical definition;
  - add compiled code (Rcpp or C);
  - add a dependency outside SPEC §4;
  - make the repository public;
  - rename a public function;
  - launch a long computation (more than about 30 minutes).
- **Package functions never call `set.seed()`.** Randomness comes from R's RNG or from the
  `weights` argument. The scripts in `inst/paper/` do set seeds (SPEC §8.6).
- Keep examples under 5 s and the tests under about 2 min in total; use `skip_on_cran()` for the
  size simulations and the paper-script tests.
- Write commit messages that say what changed and why.
- `dev/` stays in the repository, apart from `dev/paper/`, as a record of where the numbers come
  from. It is build-ignored.
