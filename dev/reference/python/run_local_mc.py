"""
Finite-sample check of the local power formula.

  Y_t = eps_t + (c / sqrt(T)) g(Y_{t-1}, Y_{t-2}),   eps_t iid N(0,1),

for four directions g with E g^2 = 1 under the null, T = 500.

  python run_local_mc.py --T 500 --reps 1000 --out ../results/local
  python run_local_mc.py --collect ../results/local      # -> results/local_mc.json
"""
from __future__ import annotations

import argparse, glob, json, os, time, zlib
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from numba import njit
from math import erf, sqrt, cos, pi

from competitors import auto_q, dl_test, gs_test, mammen
from mdtest import design_matrix, md_pvalues, rademacher

CLIP = 5.0
SQ2 = sqrt(2.0)


@njit(cache=True)
def _phi(x):
    return 0.5 * (1.0 + erf(x / SQ2))


@njit(cache=True)
def _gen(e, a, kind):
    n = e.size
    y = np.empty(n)
    y[0] = e[0]
    y[1] = e[1]
    for t in range(2, n):
        y1 = min(max(y[t - 1], -CLIP), CLIP)
        y2 = min(max(y[t - 2], -CLIP), CLIP)
        if kind == 0:
            g = y1
        elif kind == 1:
            g = (y1 * y1 - 1.0) / SQ2
        elif kind == 2:
            g = SQ2 * cos(4.0 * pi * _phi(y1))
        else:
            g = y1 * y2
        y[t] = e[t] + a * g
    return y


KIND = {"linear": 0, "quadratic": 1, "cos4": 2, "product": 3}
OURS = {
    "A1": dict(method="additive", lags=[1], df=3),
    "A1k6": dict(method="additive", lags=[1], df=6),
    "A2": dict(method="additive", lags=[1, 2], df=3),
    "T2": dict(method="tensor", lags=[1, 2], df=3),
    "T2x": dict(method="tensor2", lags=[1, 2], df=3),
    "R2": dict(method="random", lags=[1, 2], df=3, q=3),
    "R2q6": dict(method="random", lags=[1, 2], df=3, q=6),
}


def run_cell(args):
    gname, c, T, reps, B, outdir, base_seed = args
    path = os.path.join(outdir, f"{gname}_c{c:g}_T{T}.npz")
    if os.path.exists(path):
        return gname, c, 0.0
    rng = np.random.default_rng(np.random.SeedSequence([base_seed, zlib.crc32(gname.encode()), int(round(100 * c)), T]))
    res = None
    t0 = time.time()
    for r in range(reps):
        y = _gen(rng.standard_normal(T + 200), c / np.sqrt(T), KIND[gname])[200:]
        V = rademacher(B, T, rng)
        o = {}
        for lab, cfg in OURS.items():
            yv, X = design_matrix(y, rng=rng, **cfg)
            pv = md_pvalues(yv, X, zero_mean=False, V=V[:, T - yv.size:], want=("WildBoot", "HC3", "LM"))
            o[lab] = pv["WildBoot"]; o[lab + ".HC3"] = pv["HC3"]; o[lab + ".LM"] = pv["LM"]
        W = mammen(B, T, rng)
        o["AQ"] = auto_q(y)
        o["DL1"] = dl_test(y, B=B, rng=rng, p=1, W=W)[0]
        o["DL2"] = dl_test(y, B=B, rng=rng, p=2, W=W)[0]
        o["GS"] = gs_test(y, B=B, rng=rng, W=W)
        if res is None:
            res = {k: np.empty(reps, dtype=np.float32) for k in o}
        for k, v in o.items():
            res[k][r] = v
    np.savez_compressed(path, **res)
    return gname, c, time.time() - t0


def collect(outdir):
    out = {}
    for f in sorted(glob.glob(os.path.join(outdir, "*.npz"))):
        gname, cpart, _ = os.path.basename(f)[:-4].split("_")
        c = float(cpart[1:])
        z = np.load(f)
        out.setdefault(gname, {})[f"{c:g}"] = {k: float(np.mean(z[k] < 0.05)) for k in z.files}
        out[gname][f"{c:g}"]["reps"] = int(len(z[z.files[0]]))
    json.dump(out, open(os.path.join(outdir, "..", "local_mc.json"), "w"), indent=1)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--T", type=int, default=500)
    ap.add_argument("--reps", type=int, default=1000)
    ap.add_argument("--B", type=int, default=499)
    ap.add_argument("--procs", type=int, default=2)
    ap.add_argument("--seed", type=int, default=20261010)
    ap.add_argument("--cs", type=float, nargs="+", default=[1.5, 3.0, 4.5])
    ap.add_argument("--out", default="../results/local")
    ap.add_argument("--collect", default=None)
    a = ap.parse_args()
    if a.collect:
        o = collect(a.collect)
        for g in o:
            for c in o[g]:
                print(g, c, {k: round(v, 3) for k, v in o[g][c].items() if "." not in k})
        raise SystemExit
    os.makedirs(a.out, exist_ok=True)
    cells = [("linear", 0.0, a.T, a.reps, a.B, a.out, a.seed)]
    cells += [(g, c, a.T, a.reps, a.B, a.out, a.seed) for g in KIND for c in a.cs]
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(a.procs) as pool:
        for g, c, dt in pool.imap_unordered(run_cell, cells):
            print(f"[{time.time() - t0:7.0f}s] {g:10s} c={c:g} ({dt:.0f}s)", flush=True)
