# The paper's results, for the R replication scripts

Written by `make_python_reference.py` from the raw results of the paper's Python code
(`mdh_paper/results/*.zip`, unzipped). Copy the CSV files except `battery_labels.csv` to
`inst/paper/extdata/`.

| File | Rows | Content | Used by |
|---|---|---|---|
| `python_reference_rates.csv` | 7595 | Rejection frequencies at 1, 5 and 10% of every test in every cell of every study: columns study, dgp, T, c, test, reps, n_na, rej01, rej05, rej10. Studies: `main` (main, boot, seq and em runs, all on the same series), `heavy` (ablation run and the heavy-tail cells of the boot run), `local`, `fsize` and `emv` (5% only). Test labels as in SPEC §8.4. | `09_compare_python.R` |
| `python_fsize_asymptotic.csv` | 21 | Asymptotic size of the nominal 5% F test (Theorem 1(iii)) for designs A1, A2, T2 and the seven null processes, from 10^7 observations, with the values from each quarter of the paths and the range of the eigenvalues. | `09_compare_python.R` |
| `python_application.csv` | 312 | Every number of the illustration: index, source script, quantity, value. | `09_compare_python.R` |
| `local_power_theory.csv` | 1925 | Asymptotic local power curves: direction, test, c (0 to 6 by 0.25), power. | `08_tables.R` (Table `tab:local-mc`, Figure `fig:localmc`) |
| `em_published.csv` | 42 | Table 1 of Escanciano and Mayoral (2010), as published (1000 replications). | `08_tables.R` (Table `tab:em-valid`) |
| `battery_labels.csv` | 511 | The labels returned by each battery of `dev/reference/R/paper_batteries.R`, by variant. Written by R, not by this script. | test fixture (SPEC §5, test 6) |

Spot checks against the paper's tables (all equal): size-tests IID-N T = 100 A1 5.1; power AR
T = 100 A1 30.9 and A1-LM 30.8; size-stats SV T = 1000 T2 F 79.4 and W 6.5; heavy IID-t3
T = 300 WB 4.5; boot MOM-SV T = 1000 A1 LM 82.0; local-mc linear c = 1.5 A1 20.4; seq SIN
T = 100 SEQ1 72.5; em IID-N T = 100 (18) 4.3; fsize IID-N T = 1000 A1 F 4.5; em-valid SV
n = 300 (4) 53.7.

`n_na`: p-values that the Python code could not compute. They occur only for the raw cubic
polynomial (P1) on the LOGISTIC process, which it fits exactly; the paper counts them as
rejections.
