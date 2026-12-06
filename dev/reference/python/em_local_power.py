"""Canonical local power (iid N(0,1) null, Y_t = e_t + c N^-1/2 g(U_{t-1}), c = 3) of the actual
E&M test: components sqrt2 cos((j-1/2) pi u) (Brownian motion in variance time = rank time here),
T_{n,3} and the data-driven T_{n,m~} (m0 = 3, d = 11, penalty 2m log n / 2m, q = 2.4, chi2_3 critical
value), raw (zero-mean null) and centred; versus our A1 (H0^(0): d = 4; H0^(mu): d = 3)."""
import numpy as np, json
from scipy.stats import norm, chi2, ncx2
c, d, m0, q = 3.0, 11, 3, 2.4
n = 4_000_000; u = (np.arange(n) + .5)/n; x = norm.ppf(u)
tg = {'linear': x, 'sign': np.sign(u-.5), 'quadratic': x**2-1, 'cos 2pi u': np.cos(2*np.pi*u), 'cos 4pi u': np.cos(4*np.pi*u)}
w = (np.arange(1, d+1) - .5)*np.pi
H = np.sqrt(2)*np.cos(np.outer(u, w))                       # n x d
a = H.mean(0)                                               # E h_j = sqrt2 (-1)^(j+1)/((j-1/2) pi)
print('E h_j^2 (share of each component that is the mean):', np.round(a[:4]**2, 3))
theta = {}
for k, g in tg.items():
    gc = g - g.mean(); gc /= gc.std(); theta[k] = (gc @ H)/n
rho_cubic = {'linear': .988, 'sign': .859, 'quadratic': .760, 'cos 2pi u': .924, 'cos 4pi u': .058}
rng = np.random.default_rng(4); R = 400_000
Cc = np.eye(d) - np.outer(a, a)                             # null covariance of centred components
Lc = np.linalg.cholesky(Cc + 1e-12*np.eye(d))
def dd_rule(z, N):
    T = np.cumsum(z**2, axis=1); m = np.arange(1, d+1)
    big = np.max(np.abs(z), axis=1) > np.sqrt(q*np.log(N))
    pen = np.where(big[:, None], 2*m[None, :], 2*m[None, :]*np.log(N))
    L = np.where(m[None, :] >= m0, T - pen, -np.inf)
    mt = np.argmax(L, axis=1)
    return T[np.arange(len(z)), mt], T[:, m0-1]
cv = chi2.ppf(.95, m0)
res = {}
for label, mu_fun, cov in (('raw', lambda th: c*th, None), ('centred', lambda th: c*th, Lc)):
    for k in list(tg) + ['null']:
        mu = np.zeros(d) if k == 'null' else mu_fun(theta[k])
        z0 = rng.standard_normal((R, d))
        z = (z0 if cov is None else z0 @ cov.T) + mu
        row = {}
        for N in (100, 300, 1000):
            Tdd, T3 = dd_rule(z, N)
            row[f'dd N={N}'] = float(np.mean(Tdd > cv))
        row['T3 (= dd, N->inf)'] = float(np.mean(T3 > cv))
        res[f'{label}:{k}'] = row
for k in tg:
    res[f'ours:{k}'] = {'A1 H0(0) d=4': float(1-ncx2.cdf(chi2.ppf(.95, 4), 4, c*c*rho_cubic[k])),
                        'A1 H0(mu) d=3': float(1-ncx2.cdf(chi2.ppf(.95, 3), 3, c*c*rho_cubic[k]))}
    res[f'theta:{k}'] = {'share first 3 E&M comps': float(np.sum(theta[k][:3]**2)), 'share 11': float(np.sum(theta[k]**2))}
import os; json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'em_local_power.json'), 'w'), indent=1)
for k in ['null'] + list(tg):
    r, cc = res[f'raw:{k}'], res[f'centred:{k}']
    extra = '' if k == 'null' else f"  | A1 H0(0) {res[f'ours:{k}']['A1 H0(0) d=4']:.3f}  A1 H0(mu) {res[f'ours:{k}']['A1 H0(mu) d=3']:.3f}  | E&M share(3) {res[f'theta:{k}']['share first 3 E&M comps']:.3f}"
    print(f"{k:10s} raw: dd100 {r['dd N=100']:.3f} dd300 {r['dd N=300']:.3f} dd1000 {r['dd N=1000']:.3f} T3 {r['T3 (= dd, N->inf)']:.3f} | centred: dd300 {cc['dd N=300']:.3f} T3 {cc['T3 (= dd, N->inf)']:.3f}{extra}")
