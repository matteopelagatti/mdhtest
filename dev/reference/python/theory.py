"""
Numerical evaluation of the asymptotic quantities in the paper.

* population matrices Q, Omega of a design under a given null process, obtained
  from one long simulated path (the rank transform then coincides with the
  population copula transform up to O(n^{-1/2}));
* eigenvalues that govern the limit law of the homoskedastic F statistic
  (Theorem 1) and its asymptotic size;
* non-centrality parameters and asymptotic local power (Theorem 4);
* the asymptotic local power of the Dominguez-Lobato CvM test with one lag under
  an i.i.d. null, from its principal-component representation (Proposition 2).
"""
from __future__ import annotations

import numpy as np
from scipy import stats as st

from mdtest import design_matrix


def population_mats(y, cfg, directions=None, g=None):
    """Sample analogues, on a long path y of the null process, of
       Q~ = Var(w_t), Omega~ = E[xi_t^2 (w_t - Ew)(w_t - Ew)'], sigma^2,
       and (if g is given, aligned with y) delta~ = Cov(w_t, g_t).
       (constant-mean version: everything is centred.)"""
    yv, X = design_matrix(y, directions=directions, **cfg)
    N = yv.size
    W = X[:, 1:] - X[:, 1:].mean(axis=0)
    xi = yv - yv.mean()
    Q = W.T @ W / N
    Om = (W * (xi ** 2)[:, None]).T @ W / N
    out = dict(Q=Q, Om=Om, s2=float(xi @ xi / N), N=N, d=W.shape[1])
    if g is not None:
        gv = np.asarray(g)[-N:]
        out["delta"] = W.T @ (gv - gv.mean()) / N
        out["Eg2"] = float(np.mean((gv - gv.mean()) ** 2))
    return out


def f_limit_eigs(pm):
    """Eigenvalues lambda_j of Q^{-1} Omega / sigma^2: d F -> sum_j lambda_j chi2_1."""
    Qi = np.linalg.inv(pm["Q"])
    ev = np.linalg.eigvals(Qi @ pm["Om"]).real / pm["s2"]
    return np.sort(ev)[::-1]


def weighted_chi2_sf(x, lam, nc=None, nsim=400_000, seed=0):
    """P( sum_j lam_j (eta_j + nc_j)^2 > x ), eta iid N(0,1), by simulation."""
    rng = np.random.default_rng(seed)
    lam = np.asarray(lam, float)
    eta = rng.standard_normal((nsim, lam.size))
    if nc is not None:
        eta = eta + np.asarray(nc)[None, :]
    return float(np.mean((eta ** 2) @ lam > x))


def f_test_asymptotic_size(pm, alpha=0.05):
    lam = f_limit_eigs(pm)
    crit = st.chi2.ppf(1 - alpha, lam.size)
    return weighted_chi2_sf(crit, lam), lam


def noncentrality(pm):
    """lambda = delta' Omega^{-1} delta for a unit drift (robust statistics) and the
    efficiency rho^2 = lambda / E[g^2 / sigma_t^2] when the null is homoskedastic."""
    lam = float(pm["delta"] @ np.linalg.solve(pm["Om"], pm["delta"]))
    return lam


def chi2_power(lam, d, alpha=0.05):
    return float(st.ncx2.sf(st.chi2.ppf(1 - alpha, d), d, lam)) if lam > 0 else alpha


# ----------------------------------------------------------- DL, one lag, iid null
_CVM_CRIT = {0.10: 0.34730, 0.05: 0.46136, 0.01: 0.74346}


def dl_local_power(a, alpha=0.05, nsim=200_000, seed=1, J=None):
    """Asymptotic power of the one-lag DL CvM test under an iid null when the
    drift has cosine coefficients a_j = E[g_t sqrt(2) cos(j pi U_{t-1})] / sigma:
    CvM -> sum_j (j pi)^{-2} (eta_j + a_j)^2."""
    a = np.asarray(a, float)
    J = J or max(200, a.size)
    aa = np.zeros(J)
    aa[:a.size] = a[:J]
    lam = 1.0 / (np.pi * np.arange(1, J + 1)) ** 2
    return weighted_chi2_sf(_CVM_CRIT[alpha], lam, nc=aa, nsim=nsim, seed=seed)


def cosine_coefficients(gfun, J=200, m=20001):
    """a_j / (1/sigma) for g(U) on a fine midpoint grid of the unit interval."""
    u = (np.arange(m) + 0.5) / m
    gu = gfun(u)
    gu = gu - gu.mean()
    j = np.arange(1, J + 1)
    C = np.sqrt(2.0) * np.cos(np.pi * np.outer(j, u))
    return C @ gu / m
