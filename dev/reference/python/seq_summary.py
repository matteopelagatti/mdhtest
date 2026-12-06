"""Usage (from code/): python run_seq_h2h.py 100,300,1000 (needs ../results/main unzipped), then python seq_summary.py (needs ../results/boot and ../results/em unzipped)."""
import numpy as np, json, os
from dgps import NULL_DGPS, ALT_DGPS
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
Ts = (100, 300, 1000)
def rej(p):
    p = np.asarray(p, float); p = p[~np.isnan(p)]; return 100*np.mean(p < .05)
def cell(name, T):
    return (dict(np.load(f"{R}/seq/{name}_T{T}.npz")), dict(np.load(f"{R}/main/{name}_T{T}.npz")),
            dict(np.load(f"{R}/boot/{name}_T{T}.npz")), dict(np.load(f"{R}/em/{name}_T{T}.npz")))
COLS = {
    "A1": lambda s, m, b, e: b["A1.WildBootLM"],
    "Ad": lambda s, m, b, e: b["Ad.WildBootLM"],
    "R2": lambda s, m, b, e: b["R2.WildBootLM"],
    "T2x": lambda s, m, b, e: m["T2x.WildBoot"],
    "SEQ1-AN": lambda s, m, b, e: s["SEQ1.AN"],
    "SEQ1-OS": lambda s, m, b, e: s["SEQ1.OS"],
    "SEQ2-AN": lambda s, m, b, e: s["SEQ2.AN"],
    "SEQ2-OS": lambda s, m, b, e: s["SEQ2.OS"],
    "SEQ2-all": lambda s, m, b, e: s["SEQ2.LMall"],
    "E&M": lambda s, m, b, e: e["EMc.eq18.dd"],
    "DL1": lambda s, m, b, e: m["DL1"],
    "GS": lambda s, m, b, e: m["GS"],
    "AQ": lambda s, m, b, e: m["AQ"],
}
tab = {}
for name in list(NULL_DGPS) + list(ALT_DGPS):
    cs = [cell(name, T) for T in Ts]
    tab[name] = {c: [rej(f(*x)) for x in cs] for c, f in COLS.items()}
json.dump(tab, open(f"{R}/seq_summary.json", "w"), indent=1)
w = 15
print("Rejection % at 5%, constant-mean null, T = 100/300/1000 (bootstrap p-values for our tests)")
print(f"{'':9s}" + "".join(f"{c:>{w}s}" for c in COLS))
for name in list(NULL_DGPS) + list(ALT_DGPS):
    print(f"{name:9s}" + "".join(f"{'/'.join(('%3.0f' % v) for v in tab[name][c]):>{w}s}" for c in COLS))
    if name == list(NULL_DGPS)[-1]:
        print("-"*9)
print("\nSize: max |rej - 5| over the 7 nulls, per T")
print(f"{'':9s}" + "".join(f"{c:>{w}s}" for c in COLS))
print(f"{'max dev':9s}" + "".join(f"{'/'.join(('%3.1f' % max(abs(tab[n][c][i]-5) for n in NULL_DGPS)) for i in range(3)):>{w}s}" for c in COLS))
alts = [a for a in ALT_DGPS if a != "LOGISTIC"]
print("\nAverage power over the 12 alternatives (LOGISTIC excluded), per T")
print(f"{'':9s}" + "".join(f"{c:>{w}s}" for c in COLS))
print(f"{'mean':9s}" + "".join(f"{'/'.join(('%3.1f' % np.mean([tab[a][c][i] for a in alts])) for i in range(3)):>{w}s}" for c in COLS))
print("\nWorst shortfall vs the best of {A1, Ad, R2, T2x} over the 12 alternatives, per T (points)")
cur = ["A1", "Ad", "R2", "T2x"]
for c in ["A1", "Ad", "R2", "T2x", "SEQ1-AN", "SEQ1-OS", "SEQ2-AN", "SEQ2-OS", "SEQ2-all", "E&M", "DL1", "GS"]:
    sf = [max(max(tab[a][k][i] for k in cur) - tab[a][c][i] for a in alts) for i in range(3)]
    which = [max(alts, key=lambda a: max(tab[a][k][i] for k in cur) - tab[a][c][i]) for i in range(3)]
    print(f"  {c:9s} " + " / ".join(f"{s:5.1f} ({wh})" for s, wh in zip(sf, which)))
