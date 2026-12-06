"""
Reference results of the paper's Python code, as CSV files for the R replication scripts
(inst/paper/09_compare_python.R) and for the tables that combine simulated and asymptotic
numbers. Written once from the raw results of the paper (results/*.zip of mdh_paper, unzipped).

  python make_python_reference.py RESULTS_DIR [OUT_DIR]

RESULTS_DIR must contain main/, boot/, seq/, em/, ablation/, local/ (one .npz per cell) and
fsize_mc.json, fsize_theory.json, em_validate.json, local_power_theory.json,
illustration.json, illustration_boot.json, illustration_fit.json.

Outputs:
  python_reference_rates.csv   one row per (study, dgp, T, c, test): replications, NaNs and
                               rejection frequencies at the 1, 5 and 10% levels. Studies:
                                 main  = main + boot + seq + em (all on the same series),
                                 heavy = ablation + the heavy-tail cells of boot,
                                 local, fsize (5% only), emv (5% only).
  python_fsize_asymptotic.csv  asymptotic size of the F test (Theorem 1(iii)), from 10^7 observations
  local_power_theory.csv       asymptotic local power curves (direction, test, c, power)
  em_published.csv             Table 1 of Escanciano and Mayoral (2010), as published
  python_application.csv       every number of the illustration (index, quantity, value)
"""
import glob
import json
import os
import sys

import numpy as np

RES = sys.argv[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else "."
NOT_PVALUES = (".k_AN", ".m")              # stored per replication but not p-values
BOOT_EXTRA = ("MOM-SV", "AR-ARCH", "GARCH-t5")


def cell_name(path):
    base = os.path.basename(path)[:-4]
    name, t = base.rsplit("_T", 1)
    return name, int(t)


def rates(x):
    x = np.asarray(x, dtype=float)
    ok = x[~np.isnan(x)]
    n = ok.size
    return n, int(np.isnan(x).sum()), *(float(np.mean(ok < a)) if n else np.nan for a in (0.01, 0.05, 0.10))


rows = {}                                    # (study, dgp, T, c, test) -> (reps, n_na, r01, r05, r10)


def add(study, dgp, T, c, test, x):
    key = (study, dgp, T, c, test)
    if key in rows:                          # duplicated keys come from replayed streams: must agree
        new = rates(x)
        assert np.allclose(rows[key], new, equal_nan=True), key
        return
    rows[key] = rates(x)


for sub in ("main", "boot", "seq", "em"):
    for f in sorted(glob.glob(os.path.join(RES, sub, "*.npz"))):
        dgp, T = cell_name(f)
        study = "heavy" if (sub == "boot" and dgp in BOOT_EXTRA) else "main"
        z = np.load(f)
        for k in z.files:
            if not k.endswith(NOT_PVALUES):
                add(study, dgp, T, "", k, z[k])
for f in sorted(glob.glob(os.path.join(RES, "ablation", "*.npz"))):
    dgp, T = cell_name(f)
    z = np.load(f)
    for k in z.files:
        add("heavy", dgp, T, "", k, z[k])
for f in sorted(glob.glob(os.path.join(RES, "local", "*.npz"))):
    kind, cpart, tpart = os.path.basename(f)[:-4].split("_")
    z = np.load(f)
    for k in z.files:
        # local keys: "A1" is the bootstrap F test; rename to the canonical "A1.WildBoot"
        label = k if ("." in k or k in ("AQ", "DL1", "DL2", "GS")) else k + ".WildBoot"
        add("local", kind, int(tpart[1:]), f"{float(cpart[1:]):g}", label, z[k])

fs = json.load(open(os.path.join(RES, "fsize_mc.json")))
for dgp, byT in fs.items():
    for T, r in byT.items():
        for k, v in r.items():
            rows[("fsize", dgp, int(T), "", k)] = (2000, 0, np.nan, float(v), np.nan)

ev = json.load(open(os.path.join(RES, "em_validate.json")))
published = []
for key, r in ev.items():
    dgp, n = key.rsplit("_", 1)
    for stat, lab in (("dd", "dd"), ("T3", "T3")):
        for form in ("eq4", "eq18"):
            rows[("emv", dgp, int(n), "", f"EM.{form}.{lab}")] = (2000, 0, np.nan, r[f"{stat}_{form}"] / 100, np.nan)
        published.append(f"{dgp},{n},EM.{lab},{r[f'{stat}_paper'] / 100:.3f}")

with open(os.path.join(OUT, "python_reference_rates.csv"), "w") as f:
    f.write("study,dgp,T,c,test,reps,n_na,rej01,rej05,rej10\n")
    for (study, dgp, T, c, test), (n, nna, r1, r5, r10) in sorted(rows.items()):
        fmt = lambda v: "" if (v is None or (isinstance(v, float) and np.isnan(v))) else f"{v:.4f}"
        f.write(f"{study},{dgp},{T},{c},{test},{n},{nna},{fmt(r1)},{fmt(r5)},{fmt(r10)}\n")

with open(os.path.join(OUT, "em_published.csv"), "w") as f:
    f.write("dgp,n,test,rej05\n" + "\n".join(published) + "\n")

ft = json.load(open(os.path.join(RES, "fsize_theory.json")))
with open(os.path.join(OUT, "python_fsize_asymptotic.csv"), "w") as f:
    f.write("dgp,design,d,size,size_q1,size_q2,size_q3,size_q4,lam_min,lam_max\n")
    for dgp, byd in ft.items():
        for des, r in byd.items():
            q = r["size_quarters"]
            f.write(f"{dgp},{des},{r['d']},{r['size']:.4f},{q[0]:.4f},{q[1]:.4f},{q[2]:.4f},{q[3]:.4f},"
                    f"{r['lam_min']:.4f},{r['lam_max']:.4f}\n")

lp = json.load(open(os.path.join(RES, "local_power_theory.json")))
with open(os.path.join(OUT, "local_power_theory.csv"), "w") as f:
    f.write("direction,test,c,power\n")
    for g, curves in lp["curves"].items():
        for test, ys in curves.items():
            for c, y in zip(lp["cgrid"], ys):
                f.write(f"{g},{test},{c:g},{y:.6f}\n")

il = json.load(open(os.path.join(RES, "illustration.json")))
ib = json.load(open(os.path.join(RES, "illustration_boot.json")))
fi = json.load(open(os.path.join(RES, "illustration_fit.json")))
with open(os.path.join(OUT, "python_application.csv"), "w") as f:
    f.write("index,source,quantity,value\n")

    def put(idx, src, q, v):
        f.write(f"{idx},{src},{q},{v:.10g}\n")

    for idx, r in il.items():
        for q, v in r.items():
            if isinstance(v, dict):
                for qq, vv in v.items():
                    put(idx, "illustration.py", f"{q}.{qq}", vv)
            else:
                put(idx, "illustration.py", q, v)
        for q, v in ib[idx].items():
            for qq, vv in v.items():
                if isinstance(vv, dict):
                    for s, x in vv.items():
                        put(idx, "illustration_boot.py", f"{q}.{qq}.{s}", x)
                else:
                    put(idx, "illustration_boot.py", f"{q}.{qq}", vv)
        r = fi[idx]
        for u, fit, qy in zip(r["u"], r["fit"], r["q"]):
            put(idx, "illustration_extra.py", f"fit.u{u:g}", fit)
            put(idx, "illustration_extra.py", f"quantile.u{u:g}", qy)
        put(idx, "illustration_extra.py", "fit.r2", r["r2"])
        put(idx, "illustration_extra.py", "fit.mean", r["mean"])

print(len(rows), "rate rows written to", OUT)
