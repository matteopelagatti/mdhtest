"""
Asymptotic local power in the canonical case: i.i.d. N(0,1) null, drift
c * g_t / sqrt(T) with E g_t^2 = 1 (Theorem 4 and Proposition 3 of the paper).

Outputs
  results/local_power_theory.json   efficiencies rho^2 and power curves
  paper/figures/fig_local_power.pdf

All population quantities are computed on a deterministic grid of the unit
square (the copula scale of two lags), so there is no Monte Carlo error in the
efficiencies; the only simulated objects are the laws of weighted sums of
chi-squares (Cramer-von Mises tests) and the average over random directions.
"""
from __future__ import annotations

import json
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
from scipy import stats as st
from scipy.optimize import brentq

from mdtest import design_from_Z

ALPHA = 0.05
OUT = os.path.join(os.path.dirname(__file__), "..", "results")
FIG = os.path.join(os.path.dirname(__file__), "..", "paper", "figures")

# ------------------------------------------------------------------ integration nodes
# One-lag quantities are computed on a fine midpoint grid of (0,1); two-lag
# quantities on a scrambled Sobol sample of the unit square (equal weights, so
# that the rank-based design code can be applied to it unchanged).  Both reach
# far enough into the tails for the unbounded directions (z^2, z1*z2).
N1 = 400_001
u1d = (np.arange(N1) + 0.5) / N1
z1d = st.norm.ppf(u1d)
from scipy.stats import qmc
SOB = qmc.Sobol(d=2, scramble=True, seed=7).random_base2(17)       # 131072 points
ZS = st.norm.ppf(SOB)
SOB_R = SOB[:1 << 16]                                             # 65536 for the random designs
ZS_R = ZS[:1 << 16]


def unit(g):
    g = g - g.mean()
    return g / np.sqrt(np.mean(g ** 2))


def directions(z1, z2, U1):
    """The seven directions, standardised on the supplied nodes."""
    d = {
        "linear": z1, "sign": np.sign(z1), "quadratic": z1 ** 2,
        "cos2": np.cos(2 * np.pi * U1), "cos4": np.cos(4 * np.pi * U1),
    }
    if z2 is not None:
        d["product"] = z1 * z2
        d["signprod"] = np.sign(z1) * np.sign(z2)
    return {k: unit(v) for k, v in d.items()}


NAMES = ["linear", "sign", "quadratic", "cos2", "cos4", "product", "signprod"]
D1 = directions(z1d, None, u1d)                    # on the 1-d grid
D2 = directions(ZS[:, 0], ZS[:, 1], SOB[:, 0])     # on the Sobol sample
D2R = directions(ZS_R[:, 0], ZS_R[:, 1], SOB_R[:, 0])
DIR_LABEL = {
    "linear": r"$\xi_{t-1}$",
    "sign": r"$\mathrm{sign}(\xi_{t-1})$",
    "quadratic": r"$\xi_{t-1}^2-1$",
    "cos2": r"$\cos(2\pi U_{t-1})$",
    "cos4": r"$\cos(4\pi U_{t-1})$",
    "product": r"$\xi_{t-1}\xi_{t-2}$",
    "signprod": r"$\mathrm{sign}(\xi_{t-1}\xi_{t-2})$",
}


def rho2_all(X, G):
    """R^2 of the population regressions of the columns of G on the centred X."""
    W = X[:, 1:] - X[:, 1:].mean(axis=0)
    coef, *_ = np.linalg.lstsq(W, G, rcond=None)
    fit = W @ coef
    return np.mean(fit ** 2, axis=0) / np.mean(G ** 2, axis=0), int(np.linalg.matrix_rank(W))


def chi2_power(lam, d):
    crit = st.chi2.ppf(1 - ALPHA, d)
    return float(st.ncx2.sf(crit, d, lam)) if lam > 1e-12 else ALPHA


# ------------------------------------------------------------------ efficiencies
rho, dims = {}, {}
# one-lag designs: exact zero against the interaction directions (independence)
for lab, df in (("A1k3", 3), ("A1k6", 6)):
    X = design_from_Z(z1d[:, None], method="additive", df=df)
    r, d = rho2_all(X, np.column_stack([D1[g] for g in NAMES[:5]]))
    dims[lab] = d
    for g, v in zip(NAMES[:5], r):
        rho[(lab, g)] = float(v)
    for g in NAMES[5:]:
        rho[(lab, g)] = 0.0
G2 = np.column_stack([D2[g] for g in NAMES])
for lab, cfg in (("A2k3", dict(method="additive", df=3)), ("T2", dict(method="tensor", df=3)),
                 ("T2x", dict(method="tensor2", df=3))):
    X = design_from_Z(ZS, **cfg)
    r, d = rho2_all(X, G2)
    dims[lab] = d
    for g, v in zip(NAMES, r):
        rho[(lab, g)] = float(v)
rho[("A2k3", "product")] = rho[("A2k3", "signprod")] = 0.0     # exact, by independence
rng = np.random.default_rng(2026)
NDIR = 300
rho_R = {}
cache = os.path.join(OUT, "rho2_random_sobol.npz")
if os.path.exists(cache):
    zz = np.load(cache)
    for q in (3, 6):
        rho_R[q] = {gn: zz[f"q{q}_{gn}"] for gn in NAMES}
else:
    G2R = np.column_stack([D2R[g] for g in NAMES])
    for q in (3, 6):
        vals = np.empty((NDIR, len(NAMES)))
        for b in range(NDIR):
            D = rng.standard_normal((2, q))
            X = design_from_Z(ZS_R, method="random", df=3, q=q, directions=D)
            vals[b] = rho2_all(X, G2R)[0]
        rho_R[q] = {gn: vals[:, i] for i, gn in enumerate(NAMES)}
    np.savez(cache, **{f"q{q}_{gn}": rho_R[q][gn] for q in (3, 6) for gn in NAMES})
for q in (3, 6):
    dims[f"R2q{q}"] = 3 * q
rho_lin = {gn: (float(np.mean(D1[gn] * D1["linear"]) ** 2) if gn in D1 else 0.0) for gn in NAMES}
DESIGNS = ["A1k3", "A1k6", "A2k3", "T2", "T2x"]
DIRS = NAMES


# ------------------------------------------------------------------ CvM tests
# Limit law of a CvM statistic:  sum_j (sqrt(lam_j) eta_j + c s_j)^2.  The first J
# components are simulated once (common random numbers for all drifts); the
# remaining ones contribute their mean.
NSIM = 100_000


class CvMLimit:
    def __init__(self, lam, J, seed):
        r = np.random.default_rng(seed)
        self.J = J
        self.E = (r.standard_normal((NSIM, J), dtype=np.float32)
                  * np.sqrt(lam[:J]).astype(np.float32)[None, :])
        self.base = np.sum(self.E.astype(np.float64) ** 2, axis=1) + float(lam[J:].sum())
        self.crit = float(np.quantile(self.base, 1 - ALPHA))

    def power(self, s, cs):
        s = np.asarray(s, float)
        proj = self.E.astype(np.float64) @ s[:self.J]
        ss = float(s @ s)
        return [float(np.mean(self.base + 2 * c * proj + c * c * ss > self.crit)) for c in cs]


# DL with one lag: Brownian bridge, eigenvalues (j pi)^-2, eigenfunctions sqrt2 sin(j pi u)
J1 = 1000
lam1 = 1.0 / (np.pi * np.arange(1, J1 + 1)) ** 2
cvm1 = CvMLimit(lam1, 200, seed=11)
crit1 = cvm1.crit


def dl1_shift(gn):
    """Coordinates of m_g(u) = E[g 1(U1 <= u)] - u E[g] in the sine basis:
    a_j / (j pi) with a_j = E[g sqrt2 cos(j pi U1)].  Zero for the interactions."""
    j = np.arange(1, J1 + 1)
    if gn not in D1:
        return np.zeros(J1)
    step = 250
    a = np.concatenate([(np.sqrt(2) * np.cos(np.pi * np.outer(j[i:i + step], u1d)) @ D1[gn]) / N1
                        for i in range(0, J1, step)])
    return a / (np.pi * j)


# DL with two lags: covariance (u1^u1')(u2^u2') - u1u2u1'u2' on a coarse grid
mc = 36
uc = (np.arange(mc) + 0.5) / mc
A1, A2 = [a.ravel() for a in np.meshgrid(uc, uc, indexing="ij")]
Kc = np.minimum.outer(A1, A1) * np.minimum.outer(A2, A2) - np.outer(A1 * A2, A1 * A2)
ev, evec = np.linalg.eigh(Kc / mc ** 2)
order = np.argsort(ev)[::-1]
lam2 = np.clip(ev[order], 0, None)
phi2 = evec[:, order] * mc                    # eigenfunctions with unit L2 norm
cvm2 = CvMLimit(lam2, 300, seed=12)
crit2 = cvm2.crit


def dl2_shift(gn):
    """m_g(u1,u2) = E[g 1(U1<=u1,U2<=u2)] (g has mean zero) at the coarse grid
    points, from the Sobol sample, expressed in the eigenbasis."""
    g = D2[gn]
    nb = 720                                  # fine bins; coarse midpoints fall on bin edges
    i1 = np.minimum((SOB[:, 0] * nb).astype(int), nb - 1)
    i2 = np.minimum((SOB[:, 1] * nb).astype(int), nb - 1)
    Hh = np.zeros((nb, nb))
    np.add.at(Hh, (i1, i2), g)
    cum = np.cumsum(np.cumsum(Hh, axis=0), axis=1) / g.size
    idx = (np.round(uc * nb).astype(int) - 1)   # edge index of each coarse midpoint
    mg = cum[np.ix_(idx, idx)].ravel()
    return (phi2.T @ mg) / mc ** 2


# ------------------------------------------------------------------ curves
cgrid = np.linspace(0, 6, 25)
curves = {}
for gn in DIRS:
    cv = {"oracle": [chi2_power(c * c, 1) for c in cgrid],
          "linear": [chi2_power(c * c * rho_lin[gn], 1) for c in cgrid]}
    for lab in DESIGNS:
        cv[lab] = [chi2_power(c * c * rho[(lab, gn)], dims[lab]) for c in cgrid]
    for q in (3, 6):
        cv[f"R2q{q}"] = [float(np.mean([chi2_power(c * c * r, 3 * q) for r in rho_R[q][gn]]))
                         for c in cgrid]
    cv["DL1"] = cvm1.power(dl1_shift(gn), cgrid)
    cv["DL2"] = cvm2.power(dl2_shift(gn), cgrid)
    curves[gn] = cv

# non-centrality needed for a given power, as a function of d
need = {int(d): [float(brentq(lambda lam: st.ncx2.sf(st.chi2.ppf(1 - ALPHA, d), d, lam) - pw, 1e-6, 400))
            for pw in (0.5, 0.8)] for d in (1, 3, 6, 9, 15, 18, 21)}

res = dict(
    alpha=ALPHA, cgrid=cgrid.tolist(), dims={k: int(v) for k, v in dims.items()},
    rho2={f"{a}|{b}": v for (a, b), v in rho.items()},
    rho2_R={str(q): {gn: dict(mean=float(v.mean()), q10=float(np.quantile(v, .1)),
                              median=float(np.median(v)), q90=float(np.quantile(v, .9)))
                     for gn, v in rho_R[q].items()} for q in (3, 6)},
    rho2_linear=rho_lin, curves=curves, need=need, crit_dl1=float(crit1), crit_dl2=float(crit2),
)
os.makedirs(OUT, exist_ok=True)
with open(os.path.join(OUT, "local_power_theory.json"), "w") as f:
    json.dump(res, f, indent=1)

print("rho^2 by design (rows) and direction (columns)")
print(f"{'':8s} {'d':>3s} " + " ".join(f"{g:>10s}" for g in DIRS))
for lab in DESIGNS:
    print(f"{lab:8s} {dims[lab]:3d} " + " ".join(f"{rho[(lab, g)]:10.3f}" for g in DIRS))
for q in (3, 6):
    print(f"{'R2q%d' % q:8s} {3 * q:3d} " + " ".join(f"{rho_R[q][g].mean():10.3f}" for g in DIRS))
print(f"{'linear':8s} {1:3d} " + " ".join(f"{rho_lin[g]:10.3f}" for g in DIRS))
print("critical values: DL1 %.4f (exact 0.4614)  DL2 %.4f" % (crit1, crit2))
print("non-centrality needed for 50%/80% power:", {k: np.round(v, 2).tolist() for k, v in need.items()})
for gn in DIRS:
    i = list(cgrid).index(3.0)
    print(gn, "power at c=3:", {k: round(v[i], 3) for k, v in curves[gn].items()})
