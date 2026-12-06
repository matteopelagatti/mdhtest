"""
Asymptotic quantities for the sequential tests (Section 5) and for the comparison with the
test of Escanciano and Mayoral (Section 4.3).  Writes ../results/seq_local_power.json.

1. One lag, limit experiment under an i.i.d. N(0,1) null: eta ~ N(c theta, I_8), theta_m the
   coefficient of the (unit-variance) direction g on the m-th orthonormal Legendre polynomial of
   the rank; nested tests in order of degree; c = 3.
2. Two lags, design SEQ2 (products P_i(u1) P_j(u2), 1 <= i+j <= 4, blocks by total degree):
   block non-centralities and power of the adaptive Neyman and order selection statistics.
3. Correlation of the sample moments of two orthogonal regressors under the ARCH(1) null.
4. 95% quantile of the order selection statistic for J = infinity (Spitzer's formula).
"""
import json, os
import numpy as np
from scipy.stats import norm, chi2, ncx2
from scipy.special import eval_legendre
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results", "seq_local_power.json")
c, alpha = 3.0, 0.05
leg = lambda m, u: np.sqrt(2*m + 1)*eval_legendre(m, 2*u - 1)
n = 4_000_000
u = (np.arange(n) + .5)/n
x = norm.ppf(u)
DIR = {"linear": x, "sign": np.sign(u - .5), "quadratic": x**2 - 1,
       "cos2": np.cos(2*np.pi*u), "cos4": np.cos(4*np.pi*u)}
res = {"c": c}

# ---------------------------------------------------------------- 1. one lag
K = 8
theta = {}
for k, g in DIR.items():
    gc = (g - g.mean())/g.std()
    theta[k] = np.array([np.mean(gc*leg(m, u)) for m in range(1, K + 1)])
rng = np.random.default_rng(20261201)
kk = np.arange(1, K + 1)

def stats(z):
    LM = np.cumsum(z**2, axis=1)
    jh = np.argmax(LM - kk*np.log(1000), axis=1)
    return {"schwarz1000": LM[np.arange(len(z)), jh],
            "OS": np.max(LM/kk, axis=1),
            "AN": np.max((LM - kk)/np.sqrt(2*kk), axis=1)}

S0 = stats(rng.standard_normal((1_000_000, K)))
crit = {k: float(np.quantile(v, 1 - alpha)) for k, v in S0.items()}
one = {}
for k, th in theta.items():
    row = {"k3": float(ncx2.sf(chi2.ppf(1 - alpha, 3), 3, c*c*np.sum(th[:3]**2))),
           "chi8": float(ncx2.sf(chi2.ppf(1 - alpha, K), K, c*c*np.sum(th**2))),
           "schwarzinf": float(ncx2.sf(chi2.ppf(1 - alpha, 1), 1, c*c*th[0]**2)),
           "share3": float(np.sum(th[:3]**2)), "share8": float(np.sum(th**2))}
    z = rng.standard_normal((400_000, K)) + c*th
    for s, v in stats(z).items():
        row[s] = float(np.mean(v > crit[s]))
    perm = np.argsort(rng.random((400_000, K)), axis=1)
    zr = rng.standard_normal((400_000, K)) + c*th[perm]
    row["ANrandom"] = float(np.mean(stats(zr)["AN"] > crit["AN"]))
    one[k] = row
res["one_lag"] = one
res["one_lag_crit"] = crit
res["oracle"] = float(ncx2.sf(chi2.ppf(1 - alpha, 1), 1, c*c))

# ---------------------------------------------------------------- 2. two lags, SEQ2
blocks = [[(i, m - i) for i in range(m, -1, -1)] for m in range(1, 5)]
d = np.array([len(b) for b in blocks]); D = np.cumsum(d)
a_lin = {m: np.mean(x*leg(m, u)) for m in range(5)}
a_quad = {m: np.mean((x**2 - 1)/np.sqrt(2)*leg(m, u)) for m in range(5)}
def coef(t, i, j):
    if t == "lag1_linear":    return a_lin[i] if j == 0 and i > 0 else 0.0
    if t == "lag1_quadratic": return a_quad[i] if j == 0 and i > 0 else 0.0
    if t == "lag2_linear":    return a_lin[j] if i == 0 and j > 0 else 0.0
    if t == "product":        return a_lin[i]*a_lin[j] if i > 0 and j > 0 else 0.0
rngb = np.random.default_rng(7)
def bstats(L):
    LM = np.cumsum(L, axis=1)
    return {"AN": np.max((LM - D)/np.sqrt(2*D), axis=1), "OS": np.max(LM/D, axis=1)}
B0 = bstats(np.column_stack([chi2.rvs(k, size=1_000_000, random_state=rngb) for k in d]))
critB = {k: float(np.quantile(v, 1 - alpha)) for k, v in B0.items()}
two = {}
for t in ("lag1_linear", "lag1_quadratic", "lag2_linear", "product"):
    sh = [float(sum(coef(t, i, j)**2 for (i, j) in b)) for b in blocks]
    L = np.column_stack([ncx2.rvs(k, c*c*s, size=400_000, random_state=rngb) if s > 1e-12
                         else chi2.rvs(k, size=400_000, random_state=rngb) for k, s in zip(d, sh)])
    two[t] = {"block_shares": sh, **{k: float(np.mean(v > critB[k])) for k, v in bstats(L).items()}}
res["two_lags"] = two
res["two_lags_crit"] = critB

# ---------------------------------------------------------------- 3. ARCH(1) example
# the ARCH(1) null of the Monte Carlo study, sigma_t^2 = 0.5 + 0.5 Y_{t-1}^2 (finite fourth moment)
from numba import njit
from scipy.stats import rankdata
@njit(cache=True)
def _arch(e):
    y = np.empty(e.size); yp = 0.0
    for t in range(e.size):
        yp = np.sqrt(0.5 + 0.5*yp*yp)*e[t]; y[t] = yp
    return y
nn = 4_000_000
y = _arch(np.random.default_rng(3).standard_normal(nn + 500))[500:]
U = rankdata(y[:-1])/nn
Y = y[1:]
p1, p3 = leg(1, U), leg(3, U)
res["arch_example"] = {"omega": 0.5, "alpha": 0.5, "n": nn,
                       "corr_regressors": float(np.corrcoef(p1, p3)[0, 1]),
                       "corr_moments": float(np.mean(Y**2*p1*p3)/np.sqrt(np.mean(Y**2*p1**2)*np.mean(Y**2*p3**2)))}

# ---------------------------------------------------------------- 4. Spitzer
def spitzer_cdf(t, M=2000):
    m = np.arange(1, M + 1)
    return float(np.exp(-np.sum(chi2.sf(m*t, m)/m)))
res["spitzer_q95"] = brentq(lambda t: spitzer_cdf(t) - .95, 1.5, 10)

json.dump(res, open(OUT, "w"), indent=1)
print(json.dumps({k: res[k] for k in ("one_lag", "two_lags", "arch_example", "spitzer_q95")}, indent=1)[:3000])
