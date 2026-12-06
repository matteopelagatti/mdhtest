"""Sequential test on EXACTLY the series and Rademacher draws of the paper's main Monte Carlo
(random stream of run_mc replayed as in run_boot_stats.replay_main)."""
import os, sys, time, zlib
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from dgps import ALL_DGPS
from mdtest import default_lags, rademacher
from seq_test import seq_design, seq_pvalues, _null_law
B = 499
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results", "seq")
MAIN = os.path.join(HERE, "..", "results", "main")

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
    path = os.path.join(OUT, f"{name}_T{T}.npz")
    if os.path.exists(path):
        return name, T, 0, "skipped"
    reps = np.load(os.path.join(MAIN, f"{name}_T{T}.npz"))["A1.WildBoot"].size
    res, t0 = {}, time.time()
    for r, (y, V) in enumerate(replay_main(name, T, reps)):
        for kind in ("SEQ1", "SEQ2"):
            Y, Z, b = seq_design(y, kind)
            p = seq_pvalues(Y, Z, b, V[:, T - Y.size:])
            for k, v in p.items():
                res.setdefault(f"{kind}.{k}", np.empty(reps, np.float32))[r] = v
    np.savez_compressed(path, **res)
    return name, T, time.time() - t0, "done"

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    _null_law(np.ones(8, int)); _null_law(np.array([2, 3, 4, 5]))
    Ts = [int(t) for t in sys.argv[1].split(",")] if len(sys.argv) > 1 else [100, 300, 1000]
    cells = [(nm, T) for T in Ts for nm in ALL_DGPS]
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(2) as pool:
        for nm, T, dt, st in pool.imap_unordered(run_cell, cells):
            print(f"[{time.time()-t0:6.0f}s] {nm:9s} T={T:5d} {st} ({dt:.0f}s)", flush=True)
