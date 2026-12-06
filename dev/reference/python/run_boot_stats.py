"""
Which statistic should be bootstrapped?

Wild bootstrap of the F statistic (as in the software) against the wild bootstrap
of the heteroskedasticity-robust Wald (HC3) and score statistics, on EXACTLY the
series, Rademacher draws and random directions of the main study (results/main)
and of the heavy-tail study (results/ablation): the random number stream of each
cell is replayed, and the F-bootstrap p-values are checked against the stored
ones.

  python run_boot_stats.py --T 100 300 1000 --procs 2      ->  results/boot/
"""
from __future__ import annotations

import argparse, os, time, zlib
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import numpy as np

from dgps import ALL_DGPS, NULL_DGPS
from mdtest import default_lags, design_matrix, md_pvalues, rademacher
import run_ablation

HERE = os.path.dirname(os.path.abspath(__file__))
B = 499
DESIGNS = {
    "A1": dict(method="additive", lags=[1], df=3),
    "Ad": dict(method="additive", lags=None, df=3),
    "T2": dict(method="tensor", lags=[1, 2], df=3),
    "R2": dict(method="random", lags=[1, 2], df=3, q=3),
}
WANT = ("WildBoot", "WildBootW", "WildBootLM")
EXTRA = ("MOM-SV", "AR-ARCH", "GARCH-t5")             # cells of the heavy-tail study that are replayed


def replay_main(name, T, reps):
    """Generator of (y, V, directions of R2) with the stream of run_mc.run_cell."""
    rng = np.random.default_rng(np.random.SeedSequence([20261008, zlib.crc32(name.encode()), T]))
    p = len(default_lags(T))
    for _ in range(reps):
        y = ALL_DGPS[name](T, rng)
        V = rademacher(B, T, rng)
        d_r2 = rng.standard_normal((2, 3))            # R2
        rng.standard_normal((2, 6))                   # R2q6
        rng.standard_normal((p, 3))                   # Rd
        rng.standard_normal((p, 6))                   # Rdq6
        rng.standard_normal((B, T))                   # AVR wild bootstrap
        rng.random((B, T))                            # Mammen weights of DL and GS
        yield y, V, d_r2


def replay_ablation(name, T, reps):
    """Same for run_ablation.run_cell (no random design there: R2 gets fresh directions)."""
    rng = np.random.default_rng(np.random.SeedSequence([20261009, zlib.crc32(name.encode()), T]))
    rng2 = np.random.default_rng(np.random.SeedSequence([20261010, zlib.crc32(name.encode()), T]))
    for _ in range(reps):
        y = run_ablation.DGPS[name](T, rng)
        V = rademacher(B, T, rng)
        rng.random((B, T))                            # Mammen weights of DL1
        yield y, V, rng2.standard_normal((2, 3))


def run_cell(args):
    name, T, outdir = args
    path = os.path.join(outdir, f"{name}_T{T}.npz")
    if os.path.exists(path):
        return name, T, 0.0, "skipped"
    extra = name in EXTRA
    src = os.path.join(HERE, "..", "results", "ablation" if extra else "main", f"{name}_T{T}.npz")
    old = dict(np.load(src))
    reps = old["A1.WildBoot"].size
    null = (name in NULL_DGPS) or name == "GARCH-t5"
    res = {}
    t0 = time.time()
    it = replay_ablation(name, T, reps) if extra else replay_main(name, T, reps)
    for r, (y, V, d_r2) in enumerate(it):
        for lab, cfg in DESIGNS.items():
            yv, X = design_matrix(y, directions=d_r2 if lab == "R2" else None, **cfg)
            N = yv.size
            for zm, suf in ((False, ""),) + (((True, ".0"),) if null else ()):
                pv = md_pvalues(yv, X, zero_mean=zm, V=V[:, T - N:], want=WANT)
                for s in WANT:
                    res.setdefault(f"{lab}.{s}{suf}", np.empty(reps, dtype=np.float32))[r] = pv[s]
    # the replayed F-bootstrap p-values must coincide with the stored ones
    chk = ["A1"] if extra else ["A1", "Ad", "T2", "R2"]
    worst = max(float(np.max(np.abs(res[f"{l}.WildBoot"] - old[f"{l}.WildBoot"]))) for l in chk)
    np.savez_compressed(path, **res)
    return name, T, time.time() - t0, f"done, max |p - stored p| = {worst:.1e}"


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--T", type=int, nargs="+", default=[100, 300, 1000])
    ap.add_argument("--procs", type=int, default=2)
    ap.add_argument("--out", default=os.path.join(HERE, "..", "results", "boot"))
    ap.add_argument("--dgps", nargs="*", default=None)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    cells = []
    for T in a.T:
        for nm in (a.dgps or list(ALL_DGPS) + list(EXTRA)):
            if nm in EXTRA and T not in (300, 1000):
                continue
            cells.append((nm, T, a.out))
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(a.procs) as pool:
        for nm, T, dt, status in pool.imap_unordered(run_cell, cells):
            print(f"[{time.time() - t0:7.0f}s] {nm:9s} T={T:5d} {status} ({dt:.0f}s)", flush=True)
