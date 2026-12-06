# Reproducing the paper

These scripts reproduce the simulation studies and the application of

> Pelagatti, M. (2026). *Testing the martingale difference hypothesis with rank-transformed
> spline regressions*. Working paper.

They use the **installed** mdhtest package (`library(mdhtest)`), base R and `parallel`.

## What each script reproduces

| Script | Paper objects | Study |
|---|---|---|
| `01_sim_main.R` | Tables `tab:size-stats`, `tab:size-tests`, `tab:power`, `tab:boot` (main processes), `tab:seq`, `tab:em`; Appendix B: `tab:size-zero`, `tab:ablation`, `tab:seq-size` | 7 martingale difference processes and 13 alternatives, T = 100, 300, 1000 |
| `02_sim_heavy.R` | Table `tab:heavy`; rows AR-ARCH and MOM-SV of `tab:boot` | 15 heavy-tailed processes, T = 300, 1000 |
| `03_sim_local.R` | Table `tab:local-mc`, Figure `fig:localmc` | local alternatives, T = 500 |
| `04_sim_fsize.R` | Table `tab:fsize`, with its asymptotic column | tabulated critical values, T = 1000, 5000, 25000 |
| `05_sim_em_validate.R` | Table `tab:em-valid` (Appendix B) | Table 1 of Escanciano and Mayoral (2010) |
| `06_application.R` | Table `tab:illustration`, the numbers of Section 7 | `datasets::EuStockMarkets` |
| `07_timing.R` | computing times quoted in the text | |
| `08_tables.R` | the LaTeX tables (and CSV copies) and figure of the studies | |
| `09_compare_python.R` | comparison with the paper's Python results | |
| `run_all.R` | runs 01 to 09 in order | |

`R/` holds the code the scripts share: the simulated processes (`dgps.R`, an exact port of
the Python generators), the per-replication test batteries (`batteries.R`), the cells of each
study (`studies.R`), the seeded parallel runner (`runner.R`) and the tables (`tables.R`).
`extdata/` holds the paper's results (`python_reference_rates.csv`,
`python_fsize_asymptotic.csv`, `python_application.csv`), the asymptotic local power curves
(`local_power_theory.csv`, computed in Python) and Table 1 of Escanciano and Mayoral (2010) as
published (`em_published.csv`).

Not ported: the numerical evaluation of asymptotic formulas (Table `tab:rho2`, Figure
`fig:localpower`, Table `tab:seq-local`) and the numerical checks quoted in the text. They stay
in Python.

## How to run

Copy the folder somewhere writable, or run it from `inst/paper/` of the source repository:

```r
file.copy(system.file("paper", package = "mdhtest"), "~/mdhtest-paper", recursive = TRUE)
```

Then, from that folder:

```sh
Rscript run_all.R --quick              # the whole pipeline in about 3 minutes, meaningless numbers
Rscript run_all.R                      # the full run (see the run times below)
Rscript 09_compare_python.R --check    # a statistical check against the paper, about 20 core-minutes
Rscript 03_sim_local.R --cores=4       # any script runs on its own
```

From RStudio, open a script and use *Source as Background Job*; the settings are then read from
environment variables.

| Option | Environment variable | Default | Meaning |
|---|---|---|---|
| `--out=DIR` | `MDH_PAPER_OUT` | `output` | output folder, relative to the working directory |
| `--cores=N` | `MDH_PAPER_CORES` | `parallel::detectCores() - 1` | worker processes |
| `--quick` / `--full` | `MDH_PAPER_QUICK` (`1` / `0`) | full | quick mode writes to `<out>/quick/`: 10 replications per cell, B = 49, short paths for the asymptotic sizes, B = 199 and 9 projection draws in the application |
| | `MDH_PAPER_SEED` | `20261206` | base seed |

**Seeds.** Each block of 50 replications is one task, seeded with
`set.seed(s, kind = "L'Ecuyer-CMRG", normal.kind = "Inversion")`, where `s` is a hash of the base
seed, study, process, T, c and block number. Results therefore do not depend on the number of
cores or on the order in which the tasks run.

**Checkpoints.** Each task writes `<out>/raw/<study>/<process>_T<T>[_c<c>]_b<k>.rds` (the
p-values of its replications). Finished tasks are skipped, so an interrupted run resumes where it
stopped when the same command is run again. `<out>/logs/<study>.log` has one line per finished
task.

## Output

| File | Content |
|---|---|
| `rates_<study>.csv` | rejection frequencies at 1, 5 and 10% for each process, T, c and test (the columns of `extdata/python_reference_rates.csv`) |
| `provenance_<study>.txt` | package version, git commit, R and BLAS, seeds, cores, time, `sessionInfo()` |
| `fsize_asymptotic.csv` | asymptotic size of the F test (column $\infty$ of `tab:fsize`) |
| `application/` | `application.csv` (the quantities of `python_application.csv`), `tab_illustration.tex`, `fig_application.pdf` |
| `timing/` | `timing_tests.csv`, `timing_batteries.csv`, `timing_estimate.txt` |
| `tables/` | `tab_*.tex` with the layout of the paper, `tab_*.csv`, `fig_local_mc.pdf` |
| `compare_python.csv` | the z statistics of `09_compare_python.R`; also `compare_fsize_asymptotic.csv`, `compare_application.csv` |
| `check/` | the `--check` subset |

## Comparison with the paper

`09_compare_python.R` joins the rejection frequencies at 5% with those of the paper and computes,
for every pair, z = (r_R - r_Py) / sqrt(pbar (1 - pbar) (1/n_R + 1/n_Py)). If the two
implementations agree, z is roughly N(0, 1), with positive correlation within a cell, because all
tests share the series. The deterministic quantities of the application (descriptive statistics,
asymptotic p-values, AQ, Ljung-Box, the fitted conditional mean) must agree with the paper's to
1e-8; the bootstrap p-values agree within simulation error.

## Run times

Measured with `07_timing.R` (mdhtest 0.1.0, R 4.6.2 with the reference BLAS, Windows 11, Intel
Core i7-8550U laptop: 4 cores, 8 threads), one test or one replication at a time on an otherwise
idle machine.

Milliseconds per call, B = 499:

| T | A1 | Ad | T2 | R2 | A1 LM | A1 Wald | T2 Wald | SEQ2 | AQ | AVR | DL1 | DL2 | GS | E&M |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 300 | 15 | 19 | 21 | 17 | 14 | 38 | 118 | 19 | 0.2 | 63 | 31 | 66 | 460 | 0.5 |
| 1000 | 56 | 73 | 65 | 52 | 43 | 92 | 332 | 57 | 0.5 | 234 | 95 | 528 | 1485 | 1.2 |

Seconds per replication of each battery, and core-hours of the full run (B = 499):

| Study | Script | T | Seconds per replication | Replications | Core-hours |
|---|---|---|---|---|---|
| main | `01` | 100 / 300 / 1000 | null 0.68 / 1.53 / 4.65; alternatives 0.40 / 1.21 / 3.60 | 67 500 | 29.9 |
| heavy | `02` | 300 / 1000 | 0.12 / 0.34 / 0.41; AR-ARCH, MOM-SV, GARCH-t5 0.67 / 2.35 | 60 000 | 8.4 |
| local | `03` | 500 | 1.07 | 13 000 | 3.9 |
| fsize | `04` | 1000 / 5000 / 25000 | 0.03 / 0.08 / 0.31 | 42 000 | 1.6 |
| emv | `05` | 100–300 | < 0.01 | 42 000 | < 0.1 |
| | | | | **Total** | **43.9** |

At T = 1000 a replication of the main study spends about 1.5 s in GS and 0.6 s in DL1 and DL2.
`06_application.R` (B = 9999, 99 projection draws, four indices) has not been timed here;
`07_timing.R` takes about 5 minutes, `08` and `09` a few seconds.

**On this laptop**, 7 worker processes run at about 3.2 times the speed of one idle core (with
all cores busy each worker is 1.7-2.2 times slower, because of hyper-threading and lower turbo
frequencies): the full run takes **about 12-15 hours**, the `--check` subset 18 minutes. The
same scripts with the reference implementation needed about 25 core-hours on a cloud machine,
3-4 hours on 8 cores. Run `07_timing.R` to estimate the run time on another machine: it
writes the core-hours of each study to `<out>/timing/timing_estimate.txt`.
