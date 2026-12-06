"""
Monte Carlo study of size and power.

Usage:  python run_mc.py --T 100 300 1000 --reps-null 2000 --reps-alt 1000 \
                         --B 499 --procs 2 --out ../results/main

Each (DGP, T) cell is written to its own .npz file holding the p-values of
every test for every replication, so that rejection frequencies at any level
can be tabulated afterwards (see `make_tables.py`).  Cells already on disk are
skipped, so an interrupted run can be resumed.
"""
from __future__ import annotations

import argparse
import os
import time
import zlib

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np

from competitors import auto_q, auto_vr_boot, dl_test, gs_test, ljung_box, mammen
from dgps import ALL_DGPS, NULL_DGPS
from mdtest import design_matrix, md_pvalues, rademacher

# our test: label -> design
OURS = {
    "A1": dict(method="additive", lags=[1], df=3),
    "A2": dict(method="additive", lags=[1, 2], df=3),
    "Ad": dict(method="additive", lags=None, df=3),
    "A1k6": dict(method="additive", lags=[1], df=6),
    "T2": dict(method="tensor", lags=[1, 2], df=3),      # as in the packages (21 regressors)
    "T2x": dict(method="tensor2", lags=[1, 2], df=3),    # cross-lag products only (15)
    "R2": dict(method="random", lags=[1, 2], df=3, q=3),
    "R2q6": dict(method="random", lags=[1, 2], df=3, q=6),
    "Rd": dict(method="random", lags=None, df=3, q=3),
    "Rdq6": dict(method="random", lags=None, df=3, q=6),
    "P1": dict(method="rawpoly", lags=[1], df=3),        # raw cubic polynomial (ablation)
}
STATS = ("F", "HC3", "LM", "WildBoot")


def one_replication(y, rng, B, competitors=True, strict=False):
    """All tests on one series; returns {label: p-value}."""
    T = y.size
    out = {}
    V = rademacher(B, T, rng)
    for lab, cfg in OURS.items():
        yv, X = design_matrix(y, rng=rng, **cfg)
        N = yv.size
        pv = md_pvalues(yv, X, zero_mean=False, V=V[:, T - N:], want=STATS)
        for s in STATS:
            out[f"{lab}.{s}"] = pv[s]
        if strict:
            pv0 = md_pvalues(yv, X, zero_mean=True, V=V[:, T - N:], want=STATS)
            for s in STATS:
                out[f"{lab}.{s}.0"] = pv0[s]
    if competitors:
        out["LB5"] = ljung_box(y, 5)
        out["AQ"] = auto_q(y, lags=10)
        out["AVR"] = auto_vr_boot(y, B=B, rng=rng, wild="Normal")
        W = mammen(B, T, rng)
        out["DL1"], out["DL1k"] = dl_test(y, B=B, rng=rng, p=1, W=W)
        out["DL2"], out["DL2k"] = dl_test(y, B=B, rng=rng, p=2, W=W)
        out["GS"] = gs_test(y, B=B, rng=rng, W=W)
    return out


def run_cell(args):
    name, T, reps, B, outdir, base_seed = args
    path = os.path.join(outdir, f"{name}_T{T}.npz")
    if os.path.exists(path):
        return name, T, 0.0, "skipped"
    seed = [base_seed, zlib.crc32(name.encode()), T]
    rng = np.random.default_rng(np.random.SeedSequence(seed))
    gen = ALL_DGPS[name]
    strict = name in NULL_DGPS
    t0 = time.time()
    res = None
    for r in range(reps):
        y = gen(T, rng)
        o = one_replication(y, rng, B, strict=strict)
        if res is None:
            res = {k: np.empty(reps, dtype=np.float32) for k in o}
        for k, v in o.items():
            res[k][r] = np.nan if v is None else v
    np.savez_compressed(path, **res)
    return name, T, time.time() - t0, "done"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--T", type=int, nargs="+", default=[100, 300, 1000])
    ap.add_argument("--reps-null", type=int, default=2000)
    ap.add_argument("--reps-alt", type=int, default=1000)
    ap.add_argument("--B", type=int, default=499)
    ap.add_argument("--procs", type=int, default=2)
    ap.add_argument("--seed", type=int, default=20261008)
    ap.add_argument("--out", default="../results/main")
    ap.add_argument("--dgps", nargs="*", default=None)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    names = a.dgps or list(ALL_DGPS)
    cells = [(nm, T, a.reps_null if nm in NULL_DGPS else a.reps_alt, a.B, a.out, a.seed)
             for T in a.T for nm in names]
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(a.procs) as pool:
        for nm, T, dt, status in pool.imap_unordered(run_cell, cells):
            print(f"[{time.time() - t0:8.0f}s] {nm:9s} T={T:5d} {status} ({dt:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
