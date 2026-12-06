import numpy as np, json, os
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
from dgps import NULL_DGPS, ALT_DGPS
Ts = (100, 300, 1000)
def rej(p): p = np.asarray(p, float); p = p[~np.isnan(p)]; return 100*np.mean(p < .05)
def load(name, T):
    em = dict(np.load(os.path.join(R, "em", f"{name}_T{T}.npz")))
    mn = dict(np.load(os.path.join(R, "main", f"{name}_T{T}.npz")))
    bt = dict(np.load(os.path.join(R, "boot", f"{name}_T{T}.npz")))
    return em, mn, bt
cols0 = {"E&M eq4": lambda e, m, b: e["EM.eq4.dd"], "E&M eq18": lambda e, m, b: e["EM.eq18.dd"],
         "A1 bootLM": lambda e, m, b: e["A1.WildBootLM.0"], "A1 bootF": lambda e, m, b: e["A1.WildBoot.0"]}
colsm = {"E&Mc eq4": lambda e, m, b: e["EMc.eq4.dd"], "E&Mc eq18": lambda e, m, b: e["EMc.eq18.dd"],
         "A1 bootLM": lambda e, m, b: b["A1.WildBootLM"], "A1 bootF": lambda e, m, b: m["A1.WildBoot"],
         "R2 bootLM": lambda e, m, b: b["R2.WildBootLM"], "T2x bootF": lambda e, m, b: m["T2x.WildBoot"],
         "Ad bootLM": lambda e, m, b: b["Ad.WildBootLM"], "DL1": lambda e, m, b: m["DL1"], "GS": lambda e, m, b: m["GS"]}
out = {}
for title, cols in (("ZERO-MEAN NULL H0(0), one lag (E&M's setting)", cols0), ("CONSTANT-MEAN NULL H0(mu)", colsm)):
    print("\n" + title + "   [rejection % at 5%; T = 100 / 300 / 1000]")
    print(f"{'DGP':9s}" + "".join(f"{c:>18s}" for c in cols))
    for name in list(NULL_DGPS) + list(ALT_DGPS):
        cells = [load(name, T) for T in Ts]
        row = {c: [rej(f(*cell)) for cell in cells] for c, f in cols.items()}
        out[f"{title[:4]}|{name}"] = row
        print(f"{name:9s}" + "".join(f"{'/'.join(f'{v:4.1f}' if v < 99.95 else ' 100' for v in vals):>18s}" for vals in row.values()))
        if name == list(NULL_DGPS)[-1]:
            print("-"*9)
json.dump(out, open(os.path.join(R, "em_summary.json"), "w"), indent=1)
# mean selected m for E&M eq4 / eq18 on a few DGPs
for name in ("SV", "IID-t3", "NLMA", "SIN", "TAR"):
    print(name, {T: (round(float(np.mean(load(name, T)[0]["EM.eq4.m"])), 2), round(float(np.mean(load(name, T)[0]["EM.eq18.m"])), 2)) for T in Ts})
