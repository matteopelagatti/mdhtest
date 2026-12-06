"""Quick text summary of rejection frequencies from a results directory."""
import sys, glob, os, numpy as np
from dgps import NULL_DGPS, ALT_DGPS

def load(outdir):
    res = {}
    for f in glob.glob(os.path.join(outdir, "*.npz")):
        nm, T = os.path.basename(f)[:-4].rsplit("_T", 1)
        res[(nm, int(T))] = dict(np.load(f))
    return res

def rej(p, alpha=0.05):
    p = np.asarray(p, float)
    return np.mean(p[np.isfinite(p)] < alpha)

if __name__ == "__main__":
    outdir = sys.argv[1]
    alpha = float(sys.argv[2]) if len(sys.argv) > 2 else 0.05
    res = load(outdir)
    Ts = sorted({k[1] for k in res})
    def table(names, cols, title):
        print("\n" + title)
        print(f"{'DGP':9s} {'T':>5s} " + " ".join(f"{c:>9s}" for c in cols))
        for nm in names:
            for T in Ts:
                if (nm, T) not in res: continue
                r = res[(nm, T)]
                print(f"{nm:9s} {T:5d} " + " ".join(f"{100*rej(r[c], alpha):9.1f}" if c in r else f"{'-':>9s}" for c in cols))
    designs = ["A1", "A2", "Ad", "A1k6", "T2", "R2", "Rd", "P1"]
    comp = ["LB5", "AQ", "AVR", "DL1", "DL2", "GS"]
    table(NULL_DGPS, [f"{d}.WildBoot" for d in designs] + comp, f"SIZE, constant-mean null, wild bootstrap (alpha={alpha})")
    for s in ("F", "HC3", "LM"):
        table(NULL_DGPS, [f"{d}.{s}" for d in designs], f"SIZE, constant-mean null, {s}")
    table(NULL_DGPS, [f"{d}.WildBoot.0" for d in designs], "SIZE, zero-mean null, wild bootstrap")
    table(NULL_DGPS, [f"{d}.LM.0" for d in designs], "SIZE, zero-mean null, LM")
    table(ALT_DGPS, [f"{d}.WildBoot" for d in designs] + comp, "POWER, wild bootstrap")
    table(ALT_DGPS, [f"{d}.LM" for d in designs], "POWER, LM")
