#!/bin/bash
# The complete pipeline, in the order in which it was run. Everything is seeded.
# Total computing time on two cores: about four hours (the main study takes two).
set -e
cd "$(dirname "$0")"

# 1. validation of the implementations
python3 validate_against_doobpy.py       # needs the doobpy sources on PYTHONPATH
python3 validate_against_doobr.py        # needs R and the doobr sources
python3 validate_against_vrtest.py       # needs R and the vrtest sources
python3 validate_score_boot.py           # R sketch of the bootstrap score test against mdtest.py

# 2. asymptotic quantities and checks of the theory
python3 local_power_theory.py            # efficiencies, power curves (Theorem 4, Proposition 3)
python3 theory_checks.py                 # asymptotic size of the F test (Theorem 1(iii))
python3 check_rank_negligibility.py      # Proposition 1
python3 check_local_power_arch.py        # Theorem 4 under an ARCH null
python3 check_fboot_efficiency.py        # bootstrap F against robust statistics, local power
python3 check_dl2_limit.py 2             # two-lag Cramer-von Mises limit

# 3. simulations
python3 run_mc.py --T 100 300 --reps-null 2000 --reps-alt 1000 --procs 2 --out ../results/main
python3 run_mc.py --T 1000 --reps-null 1000 --reps-alt 500 --procs 2 --out ../results/main
python3 run_local_mc.py --T 500 --reps 1000 --procs 2 --out ../results/local
python3 run_local_mc.py --collect ../results/local
python3 run_ablation.py --T 300 1000 --reps 2000 --procs 2 --out ../results/ablation
python3 run_fsize.py 2
python3 run_boot_stats.py --T 100 300 1000 --procs 2     # needs results/main and results/ablation
python3 illustration.py
python3 illustration_extra.py
python3 illustration_boot.py
python3 timing.py

# 3b. sequential tests and the test of Escanciano and Mayoral (needs results/main, results/boot)
python3 em_validate.py 2000              # reproduction of Table 1 of Escanciano and Mayoral (2010)
python3 em_local_power.py                # canonical local power of their test
python3 seq_local_power.py               # asymptotic quantities of Section 5
python3 run_em_h2h.py 100,300,1000       # -> results/em
python3 run_seq_h2h.py 100,300,1000      # -> results/seq

# 4. tables, numbers quoted in the text, figures, paper
python3 make_tables.py ../results/main ../paper
python3 make_text_numbers.py
python3 make_extra_tex.py
python3 make_theory_tex.py
python3 make_illustration_tex.py
python3 make_figures.py
python3 make_seq_tex.py
python3 ../paper/build.py
