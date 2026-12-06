"""
Check of Theorem 4(ii) with a conditionally heteroskedastic null: ARCH(1)
innovations, drift c g(Y_{t-1}) / sqrt(T), one-lag additive design (d = 3).
Predicted power P(chi2_3(c^2 delta' Omega^{-1} delta) > chi2_{3,.95}), with delta
and Omega computed on a long path of the null process, against the simulated
rejection frequencies of the robust Wald (HC3) and score tests at T = 5000.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from numba import njit
from scipy import stats as st
from mdtest import design_matrix, md_pvalues
from theory import population_mats, noncentrality, chi2_power


@njit(cache=True)
def gen(e, a, kind, omega, alpha):
    n = e.size
    y = np.empty(n)
    xi_prev, y_prev = 0.0, 0.0
    for t in range(n):
        s2 = omega + alpha * xi_prev * xi_prev
        xi = np.sqrt(s2) * e[t]
        g = y_prev if kind == 0 else (1.0 if y_prev > 0 else -1.0)
        y[t] = a * g + xi
        xi_prev, y_prev = xi, y[t]
    return y


if __name__ == "__main__":
    import json
    from competitors import auto_q
    rng = np.random.default_rng(8)
    cfg = dict(method="additive", lags=[1], df=3)
    y0 = gen(rng.standard_normal(2_000_500), 0.0, 0, 0.5, 0.5)[500:]
    T, R = 5000, 2000
    out = {}
    for kind, name in ((0, "linear"), (1, "sign")):
        g = np.concatenate([[0.0], y0[:-1]]) if kind == 0 else np.concatenate([[0.0], np.sign(y0[:-1])])
        pm = population_mats(y0, cfg, g=g)
        lam1 = noncentrality(pm)
        # oracle bound Gamma = E[g~^2 / sigma_t^2], g~ centred in the 1/sigma^2 metric
        lag = np.concatenate([[0.0], y0[:-1]])
        s2 = 0.5 + 0.5 * lag ** 2
        gt = g - np.mean(g / s2) / np.mean(1 / s2)
        Gamma = float(np.mean(gt ** 2 / s2))
        # first-order autocorrelation test: instrument Y_{t-1}
        lam_lin = float(np.mean(g * lag) ** 2 / np.mean(s2 * lag ** 2))
        print(f"{name}: lambda per unit c^2: regression test {lam1:.4f}, autocorrelation {lam_lin:.4f}, "
              f"oracle Gamma {Gamma:.4f}; rho^2 = {lam1 / Gamma:.3f}, rho^2_lin = {lam_lin / Gamma:.3f}")
        out[name] = dict(lam=lam1, lam_lin=lam_lin, Gamma=Gamma, cells={})
        for c_ in (0.0, 2.0, 3.0, 4.0, 5.0):
            rej = np.zeros(3)
            for r in range(R):
                y = gen(rng.standard_normal(T + 300), c_ / np.sqrt(T), kind, 0.5, 0.5)[300:]
                yv, X = design_matrix(y, **cfg)
                pv = md_pvalues(yv, X, zero_mean=False, want=("HC3", "LM"))
                rej += [pv["HC3"] < 0.05, pv["LM"] < 0.05, auto_q(y) < 0.05]
            out[name]["cells"][f"{c_:g}"] = dict(pred=chi2_power(c_ * c_ * lam1, 3), wald=rej[0] / R,
                                                score=rej[1] / R, aq=rej[2] / R,
                                                pred_aq=chi2_power(c_ * c_ * lam_lin, 1))
            print(f"   c={c_:3.1f}  predicted {chi2_power(c_ * c_ * lam1, 3):.3f}   simulated: Wald {rej[0] / R:.3f}"
                  f"  score {rej[1] / R:.3f}  |  AQ {rej[2] / R:.3f} (predicted {chi2_power(c_ * c_ * lam_lin, 1):.3f})", flush=True)
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "local_arch.json"), "w"), indent=1)
