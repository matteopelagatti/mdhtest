"""
Golden values for the R port of the simulated processes (dev/reference/R/dgps.R).

Every Python generator of the paper is run with a recording random number generator: each
call to standard_normal / standard_t / beta is logged with its output. dev/golden/verify_dgps.R
feeds exactly these draws, in the same order, to the R generators and checks that the series
coincide. This tests the recursions, the burn-in, the index arithmetic and the order and size
of the draws, independently of the two languages' random number generators.

  cd dev/golden && python make_dgp_golden.py      (needs numpy and numba)
      -> dgp_replay_cases.csv, dgp_replay_draws.csv.gz, dgp_replay_series.csv.gz
"""
import gzip
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "reference", "python"))

import dgps                     # noqa: E402  main study
import run_ablation             # noqa: E402  heavy-tail study (HEAVY_DGPS in R)
import run_local_mc             # noqa: E402  local alternatives
import em_validate              # noqa: E402  Escanciano-Mayoral Table 1


class Recorder:
    """Wraps numpy's Generator and logs every draw, in order."""

    def __init__(self, seed):
        self.g = np.random.default_rng(seed)
        self.log = []

    def _keep(self, kind, x):
        self.log.append((kind, np.atleast_1d(np.asarray(x, dtype=float)).ravel().copy()))
        return x

    def standard_normal(self, size=None):
        return self._keep("norm", self.g.standard_normal(size))

    def standard_t(self, df, size=None):
        return self._keep("t", self.g.standard_t(df, size))

    def beta(self, a, b, size=None):
        return self._keep("beta", self.g.beta(a, b, size))

    def __getattr__(self, name):          # any other method would be a draw R does not replay
        raise AttributeError(f"generator method {name} is not supported by the replay")


T = 30
cases = []          # (family, dgp, T, c, function of rng)
for nm, g in dgps.ALL_DGPS.items():
    cases.append(("main", nm, T, "", g))
for nm, g in run_ablation.DGPS.items():
    cases.append(("heavy", nm, T, "", g))
for kind, k in run_local_mc.KIND.items():
    for c in (0.0, 3.0):
        f = (lambda kk, cc: (lambda TT, rng: run_local_mc._gen(rng.standard_normal(TT + 200),
                                                                cc / np.sqrt(TT), kk)[200:]))(k, c)
        cases.append(("local", kind, T, f"{c:g}", f))
for nm, g in em_validate.DG.items():
    cases.append(("emv", nm, T + 1, "", g))  # em_validate.py calls g(n + 1, rng)

case_rows, draw_rows, series_rows = [], [], []
for i, (fam, nm, TT, c, g) in enumerate(cases, start=1):
    rec = Recorder(seed=1000 + i)
    y = np.asarray(g(TT, rec), dtype=float)
    assert y.size == TT, (fam, nm, y.size)
    case_rows.append(f"{i},{fam},{nm},{TT},{c},{len(rec.log)}")
    for j, (kind, x) in enumerate(rec.log, start=1):
        for p, v in enumerate(x, start=1):
            draw_rows.append(f"{i},{j},{kind},{p},{v:.17g}")
    for p, v in enumerate(y, start=1):
        series_rows.append(f"{i},{p},{v:.17g}")

with open(os.path.join(HERE, "dgp_replay_cases.csv"), "w") as f:
    f.write("case,family,dgp,T,c,n_draws\n" + "\n".join(case_rows) + "\n")
with gzip.open(os.path.join(HERE, "dgp_replay_draws.csv.gz"), "wt") as f:
    f.write("case,draw,kind,pos,value\n" + "\n".join(draw_rows) + "\n")
with gzip.open(os.path.join(HERE, "dgp_replay_series.csv.gz"), "wt") as f:
    f.write("case,pos,value\n" + "\n".join(series_rows) + "\n")
print(f"{len(cases)} cases, {len(draw_rows)} recorded draws, {len(series_rows)} series values")
