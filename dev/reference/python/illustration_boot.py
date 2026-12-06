"""
Illustration, continued: p-values of the bootstrap score (and Wald) versions of the
regression tests on the four stock index return series, with the same designs,
directions and numbers of bootstrap draws as illustration.py.

  python illustration_boot.py  ->  results/illustration_boot.json
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json
import numpy as np
import pandas as pd
from mdtest import design_matrix, md_pvalues

HERE = os.path.dirname(os.path.abspath(__file__))
px = pd.read_csv(os.path.join(HERE, "..", "data", "EuStockMarkets.csv"))
out = {}
for name in px.columns:
    y = 100 * np.diff(np.log(px[name].values))
    rng = np.random.default_rng(2027)
    r = {}
    for lab, cfg in {"A1": dict(method="additive", lags=[1], df=3),
                     "A5": dict(method="additive", lags=[1, 2, 3, 4, 5], df=3),
                     "Ad": dict(method="additive", lags=None, df=3),
                     "T2": dict(method="tensor", lags=[1, 2], df=3)}.items():
        yv, X = design_matrix(y, **cfg)
        r[lab] = md_pvalues(yv, X, zero_mean=False, B=9999, rng=rng, want=("WildBoot", "WildBootLM"))
        r[lab]["WildBootW"] = md_pvalues(yv, X, zero_mean=False, B=1999, rng=rng, want=("WildBootW",))["WildBootW"]
    ps = {"WildBoot": [], "WildBootLM": []}
    for s in range(99):
        yv, X = design_matrix(y, rng=np.random.default_rng(1000 + s), method="random", lags=[1, 2], df=3, q=3)
        pv = md_pvalues(yv, X, zero_mean=False, B=1999, rng=np.random.default_rng(5000 + s), want=tuple(ps))
        for k in ps:
            ps[k].append(pv[k])
    r["R2"] = {k: {"median": float(np.median(v)), "share_below_05": float(np.mean(np.array(v) < 0.05))} for k, v in ps.items()}
    out[name] = r
    print(name, {k: {kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in v.items()} for k, v in r.items()}, flush=True)
json.dump(out, open(os.path.join(HERE, "..", "results", "illustration_boot.json"), "w"), indent=1)
