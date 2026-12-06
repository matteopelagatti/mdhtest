"""
Role of the rank transform: rank-based cubic (A1) against a cubic polynomial in
the raw lag (P1) under heavy tails.  Cheap tests only (no GS, no AVR, no DL2).

  python run_ablation.py --T 300 1000 --reps 2000 --out ../results/ablation
"""
from __future__ import annotations

import argparse, os, time, zlib
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from numba import njit

from competitors import auto_q, dl_test, mammen
from dgps import BURN, _ar1, _expar, _garch, _tar, sv
from mdtest import design_matrix, md_pvalues, rademacher

S3 = np.sqrt(3.0)


def t3(n, rng):                       # standardised Student t with 3 d.f.
    return rng.standard_t(3, n) / S3


@njit(cache=True)
def _sign_ar(e, a):
    n = e.size
    y = np.empty(n)
    y[0] = e[0]
    for t in range(1, n):
        y[t] = a * np.sign(y[t - 1]) + e[t]
    return y


@njit(cache=True)
def _mom_sv(e, h, a):
    n = e.size
    y = np.empty(n)
    y[0] = e[0] * np.exp(h[0])
    for t in range(1, n):
        y[t] = np.exp(h[t]) * (a * np.sign(y[t - 1]) + e[t])
    return y


@njit(cache=True)
def _ar_arch(e, phi, omega, alpha):
    n = e.size
    y = np.empty(n)
    xi_prev, y_prev = 0.0, 0.0
    for t in range(n):
        xi = np.sqrt(omega + alpha * xi_prev * xi_prev) * e[t]
        y[t] = phi * y_prev + xi
        xi_prev, y_prev = xi, y[t]
    return y


def ar_arch(T, rng, phi=0.15):
    return _ar_arch(rng.standard_normal(T + BURN), phi, 0.5, 0.5)[BURN:]


def garch_t5(T, rng):
    e = rng.standard_t(5, T + BURN) / np.sqrt(5.0 / 3.0)
    return _garch(e, 0.001, 0.09, 0.89, 0.0)[BURN:]


def mom_sv(T, rng, a=0.15, phi=0.936, s=0.32):
    e = rng.standard_normal(T + BURN)
    h = _ar1(s * rng.standard_normal(T + BURN), phi)
    return _mom_sv(e, h, a)[BURN:]


DGPS = {
    # nulls
    "IID-t3": lambda T, rng: t3(T, rng),
    "IID-t2.2": lambda T, rng: rng.standard_t(2.2, T),
    "IID-t1.5": lambda T, rng: rng.standard_t(1.5, T),          # infinite variance: outside the theory
    "GARCH-t5": garch_t5,
    "SV": sv,
    # alternatives with heavy tails
    "AR-t3": lambda T, rng: _ar1(t3(T + BURN, rng), 0.2)[BURN:],
    "TAR-t3": lambda T, rng: _tar(t3(T + BURN, rng))[BURN:],
    "EXP-t3": lambda T, rng: _expar(t3(T + BURN, rng), 0.6)[BURN:],
    "SIGN-t3": lambda T, rng: _sign_ar(t3(T + BURN, rng), 0.2)[BURN:],
    "MOM-SV": mom_sv,
    "AR-ARCH": ar_arch,                                         # linear mean, ARCH(1) errors
    # the same alternatives with Gaussian innovations, for reference
    "AR-N": lambda T, rng: _ar1(rng.standard_normal(T + BURN), 0.2)[BURN:],
    "TAR-N": lambda T, rng: _tar(rng.standard_normal(T + BURN))[BURN:],
    "EXP-N": lambda T, rng: _expar(rng.standard_normal(T + BURN), 0.6)[BURN:],
    "SIGN-N": lambda T, rng: _sign_ar(rng.standard_normal(T + BURN), 0.2)[BURN:],
}
NULLS = ("IID-t3", "IID-t2.2", "IID-t1.5", "GARCH-t5", "SV")
OURS = {"A1": dict(method="additive", lags=[1], df=3),
        "A1k6": dict(method="additive", lags=[1], df=6),
        "P1": dict(method="rawpoly", lags=[1], df=3),
        "P1lin": dict(method="rawpoly", lags=[1], df=1)}
STATS = ("F", "HC3", "LM", "WildBoot")


def run_cell(args):
    name, T, reps, B, outdir, base_seed = args
    path = os.path.join(outdir, f"{name}_T{T}.npz")
    if os.path.exists(path):
        return name, T, 0.0
    rng = np.random.default_rng(np.random.SeedSequence([base_seed, zlib.crc32(name.encode()), T]))
    res = None
    t0 = time.time()
    for r in range(reps):
        y = DGPS[name](T, rng)
        V = rademacher(B, T, rng)
        o = {}
        for lab, cfg in OURS.items():
            yv, X = design_matrix(y, **cfg)
            for zm, suf in ((False, ""), (True, ".0")):
                pv = md_pvalues(yv, X, zero_mean=zm, V=V[:, T - yv.size:], want=STATS)
                for s in STATS:
                    o[f"{lab}.{s}{suf}"] = pv[s]
        o["AQ"] = auto_q(y)
        o["DL1"] = dl_test(y, B=B, rng=rng, p=1, W=mammen(B, T, rng))[0]
        if res is None:
            res = {k: np.empty(reps, dtype=np.float32) for k in o}
        for k, v in o.items():
            res[k][r] = np.nan if v is None else v
    np.savez_compressed(path, **res)
    return name, T, time.time() - t0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--T", type=int, nargs="+", default=[300, 1000])
    ap.add_argument("--reps", type=int, default=2000)
    ap.add_argument("--B", type=int, default=499)
    ap.add_argument("--procs", type=int, default=1)
    ap.add_argument("--seed", type=int, default=20261009)
    ap.add_argument("--out", default="../results/ablation")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    cells = [(nm, T, a.reps, a.B, a.out, a.seed) for T in a.T for nm in DGPS]
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(a.procs) as pool:
        for nm, T, dt in pool.imap_unordered(run_cell, cells):
            print(f"[{time.time() - t0:7.0f}s] {nm:9s} T={T} ({dt:.0f}s)", flush=True)
