"""
Build the LaTeX tables of the paper from the Monte Carlo output.

  python make_tables.py ../results/main ../paper

writes  tab_size_stats.tex, tab_size_tests.tex, tab_power.tex, tab_ablation.tex,
tab_size_zero.tex, tab_full_*.tex  and  numbers_mc.tex (macros quoted in the
text, so that prose and tables cannot disagree).
"""
from __future__ import annotations

import glob
import json
import os
import sys

import numpy as np

from dgps import ALT_DGPS, NULL_DGPS

ALPHA = 0.05


def load(outdir, boot=True):
    """p-values of the main study; if results/boot (run_boot_stats.py: bootstrap Wald and
    score tests on the same series) is present next to it, its columns are merged in."""
    res = {}
    for f in glob.glob(os.path.join(outdir, "*.npz")):
        nm, T = os.path.basename(f)[:-4].rsplit("_T", 1)
        res[(nm, int(T))] = dict(np.load(f))
        fb = os.path.join(os.path.dirname(os.path.abspath(outdir)), "boot", os.path.basename(f))
        if boot and os.path.exists(fb):
            for k, v in np.load(fb).items():
                if k not in res[(nm, int(T))]:
                    res[(nm, int(T))][k] = v
    return res


def rej(p, alpha=ALPHA, nan_is_reject=False):
    p = np.asarray(p, float)
    bad = ~np.isfinite(p)
    if nan_is_reject:
        p = np.where(bad, 0.0, p)
        return 100.0 * np.mean(p < alpha)
    return 100.0 * np.mean(p[~bad] < alpha)


def fmt(x):
    return "--" if x is None or not np.isfinite(x) else f"{x:.1f}"


def table(res, names, Ts, cols, labels, caption, label, groups=None, note=None,
          size="\\footnotesize", colsep="4pt", nan_reject=()):
    """cols: list of result keys; labels: column headers; groups: list of
    (header, ncols) for a top header row."""
    L = []
    L.append("\\begin{table}[p]\\centering" + size)
    L.append(f"\\setlength{{\\tabcolsep}}{{{colsep}}}")
    L.append(f"\\caption{{{caption}}}")
    L.append(f"\\label{{{label}}}")
    L.append("\\begin{tabular}{@{}lr" + "r" * len(cols) + "@{}}")
    L.append("\\toprule")
    if groups:
        row, c0 = " & ", 3
        cm = []
        for hdr, n in groups:
            row += f" & \\multicolumn{{{n}}}{{c}}{{{hdr}}}"
            if hdr:
                cm.append(f"\\cmidrule(lr){{{c0}-{c0 + n - 1}}}")
            c0 += n
        L.append(row + " \\\\")
        L.append("".join(cm))
    L.append("DGP & $T$ & " + " & ".join(labels) + " \\\\")
    L.append("\\midrule")
    for i, nm in enumerate(names):
        for j, T in enumerate(Ts):
            if (nm, T) not in res:
                continue
            r = res[(nm, T)]
            vals = [fmt(rej(r[c], nan_is_reject=(c in nan_reject)) if c in r else None)
                    for c in cols]
            L.append((nm.replace("IID-t3", "IID-$t_3$") if j == 0 else "") + f" & {T} & " + " & ".join(vals) + " \\\\")
        if i < len(names) - 1:
            L.append("\\addlinespace[2pt]")
    L.append("\\bottomrule")
    L.append("\\end{tabular}")
    if note:
        L.append("\\par\\vspace{3pt}\\begin{minipage}{0.97\\textwidth}\\scriptsize "
                 + note + "\\end{minipage}")
    L.append("\\end{table}")
    return "\n".join(L) + "\n"


def main():
    outdir, paper = sys.argv[1], sys.argv[2]
    res = load(outdir)
    Ts = sorted({k[1] for k in res})
    nulls = [n for n in NULL_DGPS if any((n, T) in res for T in Ts)]
    alt_order = ["AR", "NDAR", "TAR", "EXP", "BIL-I", "BIL-II", "ARCH-M", "NLMA", "NLMA-SQ",
                 "SIN", "NLMA-X", "BIL-X", "LOGISTIC"]
    assert set(alt_order) == set(ALT_DGPS)
    alts = [n for n in alt_order if any((n, T) in res for T in Ts)]
    def reps_text(names):
        n = {T: max(len(next(iter(res[(nm, T)].values()))) for nm in names if (nm, T) in res)
             for T in Ts if any((nm, T) in res for nm in names)}
        vals = sorted(set(n.values()), reverse=True)
        if len(vals) == 1:
            return f"{vals[0]} replications"
        big = [T for T in n if n[T] == vals[-1]]
        return f"{vals[0]} replications ({vals[-1]} for $T={big[0]}$)"
    reps_null, reps_alt = reps_text(nulls), reps_text(alts)

    # ---- Table: size of the four statistics
    des = [("A1", "A, lag 1"), ("Ad", "A, default lags"), ("T2", "T, lags 1--2")]
    stats = [("F", "$F$"), ("HC3", "$W$"), ("LM", "LM"), ("WildBoot", "WB")]
    cols = [f"{d}.{s}" for d, _ in des for s, _ in stats]
    labels = [l for _ in des for _, l in stats]
    t = table(res, nulls, Ts, cols, labels,
              "Empirical size (\\%) of four versions of the regression test at the "
              "nominal $5\\%$ level, null hypothesis $H_0^{(\\mu)}$. $F$: homoskedastic "
              "$F$ test; $W$: HC3 Wald test with $F$ reference distribution; LM: robust "
              "score test with $\\chi^2$ reference distribution; WB: wild bootstrap of the "
              "$F$ statistic with $B=499$. The numbers of restrictions are "
              "$d=3$ for the additive design with one lag, $d=9$, $15$ and $21$ for the additive "
              "design with the default lags at $T=100$, $300$ and $1000$, and $d=21$ for the "
              "pairwise-product design. "
              f"{reps_null}; the Monte Carlo standard error of an entry near "
              "$5$ is about $0.5$ ($0.7$ for $T=1000$).",
              "tab:size-stats", groups=[(l, 4) for _, l in des])
    open(os.path.join(paper, "tab_size_stats.tex"), "w").write(t)

    # ---- Table: size of all tests (wild bootstrap versions + competitors)
    ours = [("A1.WildBoot", "A$_1$"), ("A1.WildBootLM", "A$_1^{\\mathrm{LM}}$"), ("A2.WildBoot", "A$_2$"),
            ("Ad.WildBoot", "A$_{\\mathrm d}$"), ("T2.WildBoot", "T$_2$"), ("T2x.WildBoot", "T$^\\times_2$"),
            ("R2.WildBoot", "R$_2$"), ("Rd.WildBoot", "R$_{\\mathrm d}$")]
    comp = [("AQ", "AQ"), ("AVR", "AVR"), ("DL1", "DL$_1$"), ("DL2", "DL$_2$"), ("GS", "GS")]
    cols = [d for d, _ in ours] + [c for c, _ in comp]
    labels = [l for _, l in ours] + [l for _, l in comp]
    note = ("A: additive; T: pairwise products; T$^\\times$: cross-lag products only; R: random "
            "projections ($q=3$); subscripts: lags $\\{1\\}$, $\\{1,2\\}$ or the default "
            "$\\{1,\\dots,\\lfloor T^{0.3}\\rfloor\\}$. All with the bootstrap $F$ test, except "
            "A$_1^{\\mathrm{LM}}$: design A$_1$ with the bootstrap score test. "
            "AQ: automatic portmanteau; AVR: automatic "
            "variance ratio, wild bootstrap; DL$_p$: Cram\\'er--von Mises test of Dom\\'inguez and "
            "Lobato with $p$ lags; GS: generalized spectral test.")
    t = table(res, nulls, Ts, cols, labels,
              "Empirical size (\\%) at the nominal $5\\%$ level: bootstrap versions of the "
              "regression tests ($k=3$, null $H_0^{(\\mu)}$) and competing tests. "
              f"{reps_null}, $B=499$.",
              "tab:size-tests", groups=[("Regression tests", len(ours)),
                                        ("Competing tests", len(comp))], note=note)
    open(os.path.join(paper, "tab_size_tests.tex"), "w").write(t)

    # ---- Table: power
    t = table(res, alts, Ts, cols, labels,
              "Empirical power (\\%) at the nominal $5\\%$ level: bootstrap versions of the "
              "regression tests ($k=3$, null $H_0^{(\\mu)}$) and competing tests. "
              f"{reps_alt}, $B=499$; the Monte Carlo standard error is at most $1.6$ ($2.2$ for $T=1000$).",
              "tab:power", groups=[("Regression tests", len(ours)),
                                   ("Competing tests", len(comp))], note=note,
              size="\\scriptsize", colsep="4.2pt")
    open(os.path.join(paper, "tab_power.tex"), "w").write(t)

    # ---- Table: ablations (rank transform, number of basis functions, q)
    abl = [("A1", "A$_1$"), ("P1", "raw"), ("A1k6", "A$_1$, $k{=}6$"),
           ("R2", "R$_2$, $q{=}3$"), ("R2q6", "R$_2$, $q{=}6$"),
           ("Rd", "R$_{\\mathrm d}$, $q{=}3$"), ("Rdq6", "R$_{\\mathrm d}$, $q{=}6$")]
    cols = [f"{d}.WildBoot" for d, _ in abl]
    labels = [l for _, l in abl]
    t = table(res, nulls + alts, Ts, cols, labels,
              "Rejection frequencies (\\%) at the nominal $5\\%$ level of variants of the "
              "regression test (bootstrap $F$ test, $H_0^{(\\mu)}$). raw: cubic polynomial in the "
              "unranked first lag; $k=6$: six basis functions; $q$: number of random "
              "projections. For LOGISTIC the raw polynomial fits exactly and the entry "
              "counts this as a rejection.",
              "tab:ablation", size="\\scriptsize", nan_reject=("P1.WildBoot",))
    open(os.path.join(paper, "tab_ablation.tex"), "w").write(t)

    # ---- Table: zero-mean version
    cols = [f"{d}.0" for d, _ in ours]
    labels = [l for _, l in ours]
    t = table(res, nulls, Ts, cols, labels,
              "Empirical size (\\%) at the nominal $5\\%$ level of the bootstrap versions of the "
              f"regression tests for the zero-mean null $H_0^{{(0)}}$ (bootstrap $F$ test, except "
              f"A$_1^{{\\mathrm{{LM}}}}$: bootstrap score test). {reps_null}, $B=499$.",
              "tab:size-zero")
    open(os.path.join(paper, "tab_size_zero.tex"), "w").write(t)

    # ---- numbers quoted in the text
    def R(nm, T, key, **kw):
        return rej(res[(nm, T)][key], **kw) if (nm, T) in res and key in res[(nm, T)] else np.nan

    M = {}
    wb_cols = [d for d, _ in ours if d.endswith(".WildBoot")]          # the seven bootstrap F columns
    allsize = [R(n, T, c) for n in nulls for T in Ts for c in wb_cols]
    M["WBsizeMin"], M["WBsizeMax"] = np.nanmin(allsize), np.nanmax(allsize)
    allsize0 = [R(n, T, c + ".0") for n in nulls for T in Ts for c in wb_cols]
    M["WBzeroMin"], M["WBzeroMax"] = np.nanmin(allsize0), np.nanmax(allsize0)
    for st_, tag in (("F", "F"), ("HC3", "HC"), ("LM", "LM")):
        v = [R(n, T, f"{d}.{st_}") for n in nulls for T in Ts for d in ("A1", "Ad", "T2")]
        M[f"{tag}sizeMin"], M[f"{tag}sizeMax"] = np.nanmin(v), np.nanmax(v)
    json.dump({k: float(v) for k, v in M.items()}, open(os.path.join(outdir, "..", "numbers_mc.json"), "w"), indent=1)
    lines = [f"\\newcommand{{\\{k}}}{{{v:.1f}}}" for k, v in M.items()]
    open(os.path.join(paper, "numbers_mc.tex"), "w").write("\n".join(lines) + "\n")
    print("tables written to", paper, "| Ts:", Ts, "| nulls:", len(nulls), "alts:", len(alts))


if __name__ == "__main__":
    main()
