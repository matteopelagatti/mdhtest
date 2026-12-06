"""
Numerical evaluation of Theorem 1(iii) / Corollary 1: the asymptotic size of the
homoskedastic F test of nominal level 5% under martingale difference sequences,
computed from the eigenvalues of sigma^{-2} Q^{-1} Omega.

Q, Omega and sigma^2 are estimated by pooling CHUNKS independent paths of CHUNK
observations of each process (10^7 observations in all); the regressors are
built from the ranks within each path, which at this length are
indistinguishable from the population transform.  The spread of the size
computed from each quarter of the paths is reported as a measure of the
numerical accuracy: for processes with very heavy tails (GJR, SV) the sample
second moments of xi_t^2 z_t z_t' converge slowly.

  python theory_checks.py   ->  results/fsize_theory.json
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json
import numpy as np
from scipy import stats as st

from dgps import NULL_DGPS
from mdtest import design_matrix

DESIGNS = {"A1": dict(method="additive", lags=[1], df=3),
           "A2": dict(method="additive", lags=[1, 2], df=3),
           "T2": dict(method="tensor", lags=[1, 2], df=3)}
CHUNK, CHUNKS = 250_000, 40


def size_from(Q, Om, s2, eta):
    lam = np.sort(np.linalg.eigvals(np.linalg.solve(Q, Om)).real / s2)[::-1]
    crit = st.chi2.ppf(0.95, lam.size)
    return float(np.mean((eta[:, :lam.size] ** 2) @ lam > crit)), lam


if __name__ == "__main__":
    rng = np.random.default_rng(31415)
    eta = np.random.default_rng(1).standard_normal((400_000, 21))
    out = {}
    for nm, gen in NULL_DGPS.items():
        acc = {lab: [] for lab in DESIGNS}
        for c in range(CHUNKS):
            y = gen(CHUNK, rng)
            for lab, cfg in DESIGNS.items():
                yv, X = design_matrix(y, **cfg)
                W = X[:, 1:] - X[:, 1:].mean(axis=0)
                xi = yv - yv.mean()
                acc[lab].append((W.T @ W / yv.size, (W * (xi ** 2)[:, None]).T @ W / yv.size, float(xi @ xi / yv.size)))
        out[nm] = {}
        for lab in DESIGNS:
            Q = np.mean([a[0] for a in acc[lab]], axis=0)
            Om = np.mean([a[1] for a in acc[lab]], axis=0)
            s2 = float(np.mean([a[2] for a in acc[lab]]))
            size, lam = size_from(Q, Om, s2, eta)
            parts = []
            for k in range(4):                                  # four disjoint quarters of the paths
                sub = acc[lab][k::4]
                parts.append(size_from(np.mean([a[0] for a in sub], axis=0), np.mean([a[1] for a in sub], axis=0),
                                       float(np.mean([a[2] for a in sub])), eta)[0])
            out[nm][lab] = dict(d=int(lam.size), size=size, size_quarters=parts, mean_ratio=float(lam.sum() / lam.size),
                                lam_max=float(lam.max()), lam_min=float(lam.min()), lam=lam.tolist())
            print(f"{nm:7s} {lab:3s} d={lam.size:2d}  asymptotic size of F test {100*size:5.1f}%  "
                  f"(quarters: {', '.join(f'{100*p:.1f}' for p in parts)})   sum(lam)/d = {lam.sum()/lam.size:5.2f}   "
                  f"lam in [{lam.min():.2f}, {lam.max():.2f}]", flush=True)
        json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "fsize_theory.json"), "w"), indent=1)
