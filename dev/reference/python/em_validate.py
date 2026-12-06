"""Reproduce Table 1 of Escanciano & Mayoral (2010): rejection % at 5%, 1000 reps in the paper."""
import numpy as np, json, sys
from numba import njit
from em_test import em_test
from dgps import _garch, _tar, _expar, _bilinear, _ar1, BURN

def iid(n, r): return r.standard_normal(n)
def garch(n, r): return _garch(r.standard_normal(n+BURN), 0.001, 0.01, 0.90, 0.0)[BURN:]
def sv(n, r):
    e = r.standard_normal(n+BURN); h = _ar1(0.32*r.standard_normal(n+BURN), 0.936); return (e*np.exp(h))[BURN:]
def nlma(n, r):
    e = r.standard_normal(n+2); return e[1:-1]*e[:-2]*(e[:-2] + e[2:] + 1.0)
def bil(n, r): return _bilinear(r.standard_normal(n+BURN), 0.15, 0.05)[BURN:]
def setar(n, r): return _tar(r.standard_normal(n+BURN))[BURN:]
def exp_(n, r): return _expar(r.standard_normal(n+BURN), 0.6)[BURN:]
DG = {"IID": iid, "GARCH": garch, "SV": sv, "NLMA": nlma, "BIL": bil, "SETAR": setar, "EXP": exp_}
PAPER = {"dd": {"IID": (6.3, 5.8, 5.3), "GARCH": (6.5, 5.2, 4.1), "SV": (6.6, 5.4, 5.6), "NLMA": (60.2, 73.3, 85.9),
                "BIL": (36.4, 57.0, 72.4), "SETAR": (80.3, 98.7, 100.0), "EXP": (54.0, 85.9, 96.9)},
         "T3": {"IID": (5.0, 4.1, 3.2), "GARCH": (4.4, 4.3, 3.1), "SV": (4.5, 3.4, 3.6), "NLMA": (30.8, 36.7, 46.2),
                "BIL": (19.7, 29.3, 42.9), "SETAR": (76.2, 95.4, 99.1), "EXP": (45.9, 71.1, 86.3)}}
if __name__ == "__main__":
  reps = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
  rng = np.random.default_rng(2010)
  out = {}
  import os
  print(f"{'DGP':7s} {'n':>4s} | T_dd eq4  eq18  paper | T_3 eq4  eq18  paper")
  for name, g in DG.items():
    for k, n in enumerate((100, 200, 300)):
        acc = []
        for _ in range(reps):
            y = g(n+1, rng)
            r4, r18 = em_test(y, form="eq4"), em_test(y, form="eq18")
            acc.append((r4["EMdd"] < .05, r18["EMdd"] < .05, r4["EM3"] < .05, r18["EM3"] < .05))
        a = 100*np.mean(acc, axis=0)
        out[f"{name}_{n}"] = {"dd_eq4": a[0], "dd_eq18": a[1], "dd_paper": PAPER['dd'][name][k],
                              "T3_eq4": a[2], "T3_eq18": a[3], "T3_paper": PAPER['T3'][name][k]}
        print(f"{name:7s} {n:4d} | {a[0]:8.1f} {a[1]:5.1f} {PAPER['dd'][name][k]:6.1f} | {a[2]:7.1f} {a[3]:5.1f} {PAPER['T3'][name][k]:6.1f}", flush=True)
  json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "em_validate.json"), "w"), indent=1)
