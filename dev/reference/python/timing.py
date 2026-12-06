"""Computing time of one test (B = 499) on a single core."""
import os
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import json, time
import numpy as np
from competitors import auto_q, auto_vr_boot, dl_test, gs_test
from mdtest import md_test

rng = np.random.default_rng(1)
out = {}
for T in (300, 1000):
    y = rng.standard_normal(T)
    tests = {
        "A1": lambda: md_test(y, lags=[1], zero_mean=False, test="WildBoot", random_state=1),
        "Ad": lambda: md_test(y, zero_mean=False, test="WildBoot", random_state=1),
        "T2": lambda: md_test(y, lags=[1, 2], zero_mean=False, method="tensor", test="WildBoot", random_state=1),
        "R2": lambda: md_test(y, lags=[1, 2], zero_mean=False, method="random", test="WildBoot", random_state=1),
        "A1.LM": lambda: md_test(y, lags=[1], zero_mean=False, test="WildBootLM", random_state=1),
        "A1.W": lambda: md_test(y, lags=[1], zero_mean=False, test="WildBootW", random_state=1),
        "R2.LM": lambda: md_test(y, lags=[1, 2], zero_mean=False, method="random", test="WildBootLM", random_state=1),
        "T2.LM": lambda: md_test(y, lags=[1, 2], zero_mean=False, method="tensor", test="WildBootLM", random_state=1),
        "T2.W": lambda: md_test(y, lags=[1, 2], zero_mean=False, method="tensor", test="WildBootW", random_state=1),
        "AQ": lambda: auto_q(y), "AVR": lambda: auto_vr_boot(y, 499, rng),
        "DL1": lambda: dl_test(y, 499, rng, 1), "DL2": lambda: dl_test(y, 499, rng, 2),
        "GS": lambda: gs_test(y, 499, rng, fast=False),
    }
    out[T] = {}
    for k, f in tests.items():
        f()
        t0 = time.perf_counter(); n = 0
        while time.perf_counter() - t0 < 1.5:
            f(); n += 1
        out[T][k] = 1000 * (time.perf_counter() - t0) / n
    print(T, {k: round(v, 1) for k, v in out[T].items()})
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "timing.json"), "w"), indent=1)
