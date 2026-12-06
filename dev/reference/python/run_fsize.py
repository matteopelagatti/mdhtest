"""
Convergence of the size of the F, robust Wald and robust score tests to the
limits given by Theorem 1, for long series (no bootstrap needed).

  python run_fsize.py  ->  results/fsize_mc.json
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json, sys, time, zlib
import numpy as np
from dgps import NULL_DGPS
from mdtest import design_matrix, md_pvalues

DESIGNS = {"A1": dict(method="additive", lags=[1], df=3),
           "A2": dict(method="additive", lags=[1, 2], df=3),
           "T2": dict(method="tensor", lags=[1, 2], df=3)}
TS = [1000, 5000, 25000]
REPS = 2000


def cell(args):
    nm, T = args
    rng = np.random.default_rng(np.random.SeedSequence([777, zlib.crc32(nm.encode()), T]))
    rej = {f"{d}.{s}": 0 for d in DESIGNS for s in ("F", "HC3", "LM")}
    for r in range(REPS):
        y = NULL_DGPS[nm](T, rng)
        for d, cfg in DESIGNS.items():
            yv, X = design_matrix(y, **cfg)
            pv = md_pvalues(yv, X, zero_mean=False, want=("F", "HC3", "LM"))
            for s in ("F", "HC3", "LM"):
                rej[f"{d}.{s}"] += pv[s] < 0.05
    return nm, T, {k: v / REPS for k, v in rej.items()}


if __name__ == "__main__":
    from multiprocessing import Pool
    procs = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    cells = [(nm, T) for T in TS for nm in NULL_DGPS]
    out = {}
    t0 = time.time()
    with Pool(procs) as pool:
        for nm, T, r in pool.imap_unordered(cell, cells):
            out.setdefault(nm, {})[str(T)] = r
            print(f"[{time.time()-t0:6.0f}s] {nm:7s} T={T:6d} " + " ".join(f"{k}={100*v:.1f}" for k, v in r.items()), flush=True)
            json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "fsize_mc.json"), "w"), indent=1)
