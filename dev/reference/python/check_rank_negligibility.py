"""
Numerical check of Proposition 1(b): N^{-1/2} sum_t (xhat_t - x_t) xi_t -> 0,
where xhat_t uses ranks and x_t the true marginal distribution function.
Prints the root mean square of the discrepancy over 400 replications, for the
three cubic regressors of the one-lag additive design, next to the root mean
square of the score N^{-1/2} sum_t x_t xi_t itself.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy import stats as st
from mdtest import bspline_basis, copula
from dgps import _garch

rng = np.random.default_rng(5)
# marginal cdf of the ARCH(1) process, from an independent path of 2e6 observations
REF = np.sort(_garch(rng.standard_normal(2_000_500), 0.5, 0.5, 0.0, 0.0)[500:])


def one(N, kind):
    if kind == "iid-n":
        y = rng.standard_normal(N + 1); F = st.norm.cdf
    elif kind == "iid-t3":
        y = rng.standard_t(3, N + 1); F = lambda v: st.t.cdf(v, 3)
    else:
        y = _garch(rng.standard_normal(N + 501), 0.5, 0.5, 0.0, 0.0)[500:]
        F = lambda v: np.searchsorted(REF, v) / REF.size
    xi, lag = y[1:], y[:-1]
    bh = bspline_basis(copula(lag), 3)
    bt = bspline_basis(np.clip(F(lag), 1e-12, 1 - 1e-12), 3)
    return (bh - bt).T @ xi / np.sqrt(N), bt.T @ xi / np.sqrt(N)


if __name__ == "__main__":
    for kind in ("iid-n", "iid-t3", "arch"):
        for N in (250, 1000, 4000, 16000, 64000):
            D = np.array([np.concatenate(one(N, kind)) for _ in range(400)])
            print(f"{kind:7s} N={N:6d}  rms discrepancy {np.sqrt(np.mean(D[:, :3] ** 2)):.4f}"
                  f"   rms score {np.sqrt(np.mean(D[:, 3:] ** 2)):.3f}")
