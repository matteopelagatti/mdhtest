"""Head-to-head on EXACTLY the series of the paper's main Monte Carlo (random stream of run_mc
replayed as in run_boot_stats.replay_main): E&M test (eq. 4 as printed, eq. 18; raw and centred)
and our A1 test under the zero-mean null H0^(0) (bootstrap F and bootstrap score)."""
import os, sys, time, zlib
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from dgps import ALL_DGPS, NULL_DGPS
from mdtest import default_lags, design_matrix, md_pvalues, rademacher
from em_test import em_test
B = 499
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results", "em")

def replay_main(name, T, reps):
    rng = np.random.default_rng(np.random.SeedSequence([20261008, zlib.crc32(name.encode()), T]))
    p = len(default_lags(T))
    for _ in range(reps):
        y = ALL_DGPS[name](T, rng)
        V = rademacher(B, T, rng)
        rng.standard_normal((2, 3)); rng.standard_normal((2, 6))
        rng.standard_normal((p, 3)); rng.standard_normal((p, 6))
        rng.standard_normal((B, T)); rng.random((B, T))
        yield y, V

def run_cell(args):
    name, T = args
    path = f"{OUT}/{name}_T{T}.npz"
    if os.path.exists(path):
        return name, T, 0, "skipped"
    old = dict(np.load(os.path.join(HERE, "..", "results", "main", f"{name}_T{T}.npz")))
    reps = old["A1.WildBoot"].size
    res, t0 = {}, time.time()
    chk = []
    for r, (y, V) in enumerate(replay_main(name, T, reps)):
        for form in ("eq4", "eq18"):
            for cen, suf in ((False, ""), (True, "c")):
                o = em_test(y, form=form, center=cen)
                res.setdefault(f"EM{suf}.{form}.dd", np.empty(reps, np.float32))[r] = o["EMdd"]
                res.setdefault(f"EM{suf}.{form}.T3", np.empty(reps, np.float32))[r] = o["EM3"]
                res.setdefault(f"EM{suf}.{form}.m", np.empty(reps, np.float32))[r] = o["m"]
        yv, X = design_matrix(y, method="additive", lags=[1], df=3)
        N = yv.size
        pv = md_pvalues(yv, X, zero_mean=True, V=V[:, T - N:], want=("WildBoot", "WildBootLM", "LM"))
        for s in ("WildBoot", "WildBootLM", "LM"):
            res.setdefault(f"A1.{s}.0", np.empty(reps, np.float32))[r] = pv[s]
        if r < 20:   # replay check against the stored constant-mean F-bootstrap p-value
            chk.append(abs(md_pvalues(yv, X, zero_mean=False, V=V[:, T - N:], want=("WildBoot",))["WildBoot"] - old["A1.WildBoot"][r]))
    np.savez_compressed(path, **res)
    return name, T, time.time() - t0, f"max replay diff {max(chk):.1e}"

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    Ts = [int(t) for t in sys.argv[1].split(",")] if len(sys.argv) > 1 else [100, 300, 1000]
    cells = [(nm, T) for T in Ts for nm in ALL_DGPS]
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(2) as pool:
        for nm, T, dt, st in pool.imap_unordered(run_cell, cells):
            print(f"[{time.time()-t0:6.0f}s] {nm:9s} T={T:5d} {st} ({dt:.0f}s)", flush=True)
