"""
Local power of the wild bootstrap F test against that of the robust statistics
when the null process is conditionally heteroskedastic (Theorem 4(ii)-(iii)).

In the limit experiment S ~ N(c delta, Omega):
   robust Wald / score (and their bootstrap versions):  S' Omega^{-1} S  ~  chi2_d(c^2 lambda);
   bootstrap F:  S' Q^{-1} S = sum_j lam_j (eta_j + m_j)^2, critical value from the case m = 0.
Q, Omega and delta are computed on a long path of the null process; the asymptotic
powers are compared with rejection frequencies at T = 5000.

Cases (one-lag additive design, k = 3, constant-mean null):
   ARCH-lin :  Y_t = (c/sqrt T) Y_{t-1} + xi_t,        xi_t ARCH(1) with (0.5, 0.5)
   ARCH-sign:  Y_t = (c/sqrt T) sign(Y_{t-1}) + xi_t
   SV-sign  :  Y_t = exp(h_t) {(c/sqrt T) sign(Y_{t-1}) + eps_t},  h_t = 0.936 h_{t-1} + 0.32 u_t

  python check_fboot_efficiency.py  ->  results/fboot_efficiency.json
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json, sys
import numpy as np
from numba import njit
from scipy import stats as st
from mdtest import design_matrix, md_pvalues, rademacher

HERE = os.path.dirname(os.path.abspath(__file__))
CFG = dict(method="additive", lags=[1], df=3)


@njit(cache=True)
def gen_arch(e, a, kind):
    n = e.size
    y = np.empty(n)
    g = np.empty(n)
    s2 = np.empty(n)
    xi_prev, y_prev = 0.0, 0.0
    for t in range(n):
        s2[t] = 0.5 + 0.5 * xi_prev * xi_prev
        xi = np.sqrt(s2[t]) * e[t]
        g[t] = y_prev if kind == 0 else (1.0 if y_prev > 0 else -1.0)
        y[t] = a * g[t] + xi
        xi_prev, y_prev = xi, y[t]
    return y, g, s2


@njit(cache=True)
def gen_sv(e, u, a):
    n = e.size
    y = np.empty(n)
    g = np.empty(n)
    s2 = np.empty(n)
    h, y_prev = 0.0, 0.0
    for t in range(n):
        h = 0.936 * h + 0.32 * u[t]
        vol = np.exp(h)
        s2[t] = vol * vol
        g[t] = vol * (1.0 if y_prev > 0 else -1.0)
        y[t] = vol * (a * (1.0 if y_prev > 0 else -1.0) + e[t])
        y_prev = y[t]
    return y, g, s2


def simulate(case, n, a, rng, burn=500):
    if case == "ARCH-lin":
        y, g, s2 = gen_arch(rng.standard_normal(n + burn), a, 0)
    elif case == "ARCH-sign":
        y, g, s2 = gen_arch(rng.standard_normal(n + burn), a, 1)
    else:
        y, g, s2 = gen_sv(rng.standard_normal(n + burn), rng.standard_normal(n + burn), a)
    return y[burn:], g[burn:], s2[burn:]


def population(case, rng, n=2_000_000):
    y, g, s2 = simulate(case, n, 0.0, rng)
    yv, X = design_matrix(y, **CFG)
    N = yv.size
    Z = X[:, 1:] - X[:, 1:].mean(axis=0)
    xi = yv - yv.mean()
    gv, s2v = g[-N:], s2[-N:]
    Q = Z.T @ Z / N
    Om = (Z * (xi ** 2)[:, None]).T @ Z / N
    delta = Z.T @ gv / N
    gt = gv - np.mean(gv / s2v) / np.mean(1.0 / s2v)        # centred in the 1/sigma^2 metric
    return dict(Q=Q, Om=Om, delta=delta, sig2=float(np.mean(xi ** 2)), Gamma=float(np.mean(gt ** 2 / s2v)))


def asy_powers(pm, cs, alpha=0.05, nsim=400_000, seed=5):
    d = pm["delta"].size
    lam = float(pm["delta"] @ np.linalg.solve(pm["Om"], pm["delta"]))
    L = np.linalg.cholesky(pm["Om"])
    M = L.T @ np.linalg.solve(pm["Q"], L)
    ev, U = np.linalg.eigh(M)
    m1 = U.T @ np.linalg.solve(L, pm["delta"])                # standardised drift in the eigenbasis
    eta = np.random.default_rng(seed).standard_normal((nsim, d))
    crit = np.quantile((eta ** 2) @ ev, 1 - alpha)
    rob = [float(st.ncx2.sf(st.chi2.ppf(1 - alpha, d), d, c * c * lam)) if c > 0 else alpha for c in cs]
    fb = [float(np.mean(((eta + c * m1[None, :]) ** 2) @ ev > crit)) for c in cs]
    return dict(lam=lam, eig=(ev / pm["sig2"]).tolist(), share=(m1 ** 2 / np.sum(m1 ** 2)).tolist(), robust=rob, fboot=fb)


if __name__ == "__main__":
    T, R = 5000, 1000
    cs = [0.0, 3.0, 4.0, 5.0]
    out = {}
    rng = np.random.default_rng(2026)
    for case in ("ARCH-lin", "ARCH-sign", "SV-sign"):
        pm = population(case, rng)
        asy = asy_powers(pm, cs)
        print(f"{case}: lambda = {asy['lam']:.3f} per unit c^2, Gamma = {pm['Gamma']:.3f}, rho^2 = {asy['lam'] / pm['Gamma']:.3f}")
        print("   eigenvalues of Q^-1 Omega / sigma^2:", np.round(asy["eig"], 2), " share of the standardised drift:", np.round(asy["share"], 3))
        sim = {}
        for i, c in enumerate(cs):
            rej = {k: 0 for k in ("WildBoot", "WildBootLM", "WildBootW", "HC3", "LM")}
            for r in range(R):
                y = simulate(case, T, c / np.sqrt(T), rng)[0]
                yv, X = design_matrix(y, **CFG)
                pv = md_pvalues(yv, X, zero_mean=False, V=rademacher(499, yv.size, rng), want=tuple(rej))
                for k in rej:
                    rej[k] += pv[k] < 0.05
            sim[f"{c:g}"] = {k: v / R for k, v in rej.items()}
            print(f"   c={c:3.1f}  asymptotic: robust {asy['robust'][i]:.3f}  bootstrap F {asy['fboot'][i]:.3f}   |  T={T}: "
                  + "  ".join(f"{k} {v / R:.3f}" for k, v in rej.items()), flush=True)
        out[case] = dict(lam=asy["lam"], Gamma=pm["Gamma"], eig=asy["eig"], share=asy["share"], cs=cs,
                         asy_robust=asy["robust"], asy_fboot=asy["fboot"], sim=sim, T=T, reps=R)
        json.dump(out, open(os.path.join(HERE, "..", "results", "fboot_efficiency.json"), "w"), indent=1)
