"""
Check of the numerical evaluation of the local limit of the two-lag Cramer-von
Mises statistic of Dominguez and Lobato (the two-lag analogue of Proposition 3),
and of the speed at which it is approached under the interaction alternative.

For Gaussian white noise the null law of the statistic is asymptotically pivotal,
so no bootstrap is needed.  For each T the statistic is simulated under the null
and under  Y_t = eps_t + (c / sqrt T) Y_{t-1} Y_{t-2};  rejection frequencies are
computed with the 95% quantile of the simulated null distribution at that T and
with the asymptotic critical value, and compared with the asymptotic power in
results/local_power_theory.json.

  python check_dl2_limit.py [procs]  ->  results/dl2_limit_check.json
"""
import json, os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from numba import njit
from run_local_mc import _gen, KIND

HERE = os.path.dirname(os.path.abspath(__file__))
CS = (3.0, 4.5)
PLAN = ((500, 8000, 4000), (2000, 8000, 4000), (8000, 2000, 1000))     # T, null replications, alternative replications


@njit(cache=True)
def cvm2(y):
    """C_2 of Dominguez and Lobato (2003), as in vrtest::DLtest with p = 2."""
    n = y.size
    m = 0.0
    for t in range(n):
        m += y[t]
    m /= n
    s2 = 0.0
    for t in range(n):
        s2 += (y[t] - m) ** 2
    N = n - 2
    s2 /= N
    tot = 0.0
    for j in range(2, n):
        a, b = y[j - 1], y[j - 2]
        c = 0.0
        for i in range(2, n):
            if y[i - 1] <= a and y[i - 2] <= b:
                c += y[i] - m
        tot += c * c
    return tot / (s2 * N * N)


def job(args):
    T, c, reps, seed = args
    rng = np.random.default_rng(seed)
    if c == 0.0:
        st = [cvm2(rng.standard_normal(T)) for _ in range(reps)]
    else:
        st = [cvm2(_gen(rng.standard_normal(T + 200), c / np.sqrt(T), KIND["product"])[200:]) for _ in range(reps)]
    return T, c, np.array(st)


if __name__ == "__main__":
    from multiprocessing import Pool
    procs = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    th = json.load(open(os.path.join(HERE, "..", "results", "local_power_theory.json")))
    cg = th["cgrid"]
    crit_asy = th["crit_dl2"]
    jobs = []
    for T, r0, r1 in PLAN:                                    # split the null replications in two for the two workers
        jobs += [(T, 0.0, r0 // 2, [41, T, 0]), (T, 0.0, r0 - r0 // 2, [41, T, 1])]
        jobs += [(T, c, r1, [41, T, int(10 * c)]) for c in CS]
    stats = {}
    with Pool(procs) as pool:
        for T, c, st in pool.imap_unordered(job, jobs):
            stats.setdefault((T, c), []).append(st)
            print("done", T, c, st.size, flush=True)
    res = {"asymptotic": {"crit": crit_asy, **{f"{c:g}": th["curves"]["product"]["DL2"][cg.index(c)] for c in CS}}}
    for T, _, _ in PLAN:
        null = np.concatenate(stats[(T, 0.0)])
        crit = float(np.quantile(null, 0.95))
        res[str(T)] = {"crit": crit, "size_at_asy_crit": float(np.mean(null > crit_asy)), "null_reps": int(null.size)}
        for c in CS:
            st = np.concatenate(stats[(T, c)])
            res[str(T)][f"{c:g}"] = {"sim_crit": float(np.mean(st > crit)), "asy_crit": float(np.mean(st > crit_asy)),
                                    "reps": int(st.size)}
        print(T, res[str(T)], flush=True)
    print("asymptotic", res["asymptotic"])
    json.dump(res, open(os.path.join(HERE, "..", "results", "dl2_limit_check.json"), "w"), indent=1)
