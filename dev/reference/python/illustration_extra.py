"""Shape of the fitted conditional mean (cubic in the rank of the lagged return)."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, pandas as pd, json
from mdtest import design_matrix, bspline_basis
HERE = os.path.dirname(os.path.abspath(__file__))
px = pd.read_csv(os.path.join(HERE, "..", "data", "EuStockMarkets.csv"))
res = {}
for name in px.columns:
    y = 100 * np.diff(np.log(px[name].values))
    yv, X = design_matrix(y, lags=[1], df=3, method="additive")
    b, *_ = np.linalg.lstsq(X, yv, rcond=None)
    ug = np.array([0.02, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.98])
    fit = np.column_stack([np.ones(ug.size), bspline_basis(ug, 3)]) @ b
    q = np.quantile(y, ug)
    r2 = 1 - np.sum((yv - X @ b) ** 2) / np.sum((yv - yv.mean()) ** 2)
    res[name] = dict(u=ug.tolist(), fit=fit.tolist(), q=q.tolist(), r2=float(r2), mean=float(yv.mean()))
    print(name, "R2 = %.4f, mean %.3f" % (r2, yv.mean()))
    print("   lagged return quantile:", np.round(q, 2))
    print("   fitted E[r_t | rank]  :", np.round(fit, 3))
json.dump(res, open(os.path.join(HERE, "..", "results", "illustration_fit.json"), "w"), indent=1)
