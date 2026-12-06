"""LaTeX for the experiments other than the main one:
tab_local_mc.tex (finite-sample local power), tab_fsize.tex (F test: limit against
long-sample simulation), tab_heavy.tex (rank transform under heavy tails)."""
import glob, json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
PAP = os.path.join(HERE, "..", "paper")
macros = {}


def pct(x):
    return f"{100 * x:.1f}"


# ---------------------------------------------------------------- local power, T = 500
p = os.path.join(RES, "local_mc.json")
if os.path.exists(p):
    mc = json.load(open(p))
    th = json.load(open(os.path.join(RES, "local_power_theory.json")))
    cg = th["cgrid"]
    cols = [("A1", "A1k3", "A$_1$"), ("A1k6", "A1k6", "A$_1$, $k{=}6$"), ("T2", "T2", "T$_2$"),
            ("T2x", "T2x", "T$^\\times_2$"), ("R2", "R2q3", "R$_2$"), ("DL1", "DL1", "DL$_1$"),
            ("DL2", "DL2", "DL$_2$"), ("AQ", "linear", "AQ"), ("GS", None, "GS")]
    names = [("linear", "linear"), ("quadratic", "quadratic"), ("cos4", "oscillating"), ("product", "interaction")]
    L = [r"\begin{table}[t]\centering\footnotesize", r"\setlength{\tabcolsep}{3.6pt}",
         r"\caption{Local power in finite samples: rejection frequencies (\%) at the $5\%$ level for "
         r"$Y_t=\eps_t+(c/\sqrt T)\,g_t$, $T=500$, $1000$ replications, wild bootstrap with $B=499$, and, "
         r"in parentheses, the asymptotic power of Section~\ref{sec:compare} (for AQ, that of the test "
         r"based on the first autocorrelation). The first row is the size ($c=0$).}",
         r"\label{tab:local-mc}",
         r"\begin{tabular}{@{}lr" + "r" * len(cols) + "@{}}", r"\toprule",
         "Direction & $c$ & " + " & ".join(c[2] for c in cols) + r"\\", r"\midrule"]
    def cell(g, c, sk, tk):
        v = mc[g][f"{c:g}"][sk]
        if tk is None:
            return pct(v)
        t = th["curves"][g][tk][cg.index(c)]
        return f"{pct(v)} ({100 * t:.0f})"
    if "0" in mc.get("linear", {}):
        L.append("-- & 0 & " + " & ".join(pct(mc["linear"]["0"][c[0]]) + ("" if c[1] is None else " (5)") for c in cols) + r"\\")
        L.append(r"\addlinespace[2pt]")
    for g, lab in names:
        if g not in mc:
            continue
        cs = sorted(float(x) for x in mc[g] if float(x) > 0)
        for i, c in enumerate(cs):
            L.append((lab if i == 0 else "") + f" & {c:g} & " + " & ".join(cell(g, c, sk, tk) for sk, tk, _ in cols) + r"\\")
        L.append(r"\addlinespace[2pt]")
    L = L[:-1] + [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    open(os.path.join(PAP, "tab_local_mc.tex"), "w").write("\n".join(L) + "\n")
    # largest absolute gap between simulation and theory, per test with a prediction
    gaps = {}
    for g, _ in names:
        for c in [float(x) for x in mc.get(g, {}) if float(x) > 0]:
            for sk, tk, _ in cols:
                if tk is None or sk == "AQ":
                    continue
                gaps.setdefault(sk, []).append(mc[g][f"{c:g}"][sk] - th["curves"][g][tk][cg.index(c)])
    tag = {"A1": "A", "A1k6": "Asix", "T2": "T", "T2x": "Tx", "R2": "R", "DL1": "DL", "DL2": "DLtwo"}
    for k, v in gaps.items():
        print(f"local MC, {k}: mean gap {100*np.mean(v):+.1f}, max |gap| {100*np.max(np.abs(v)):.1f}")
        macros[f"LocGap{tag[k]}"] = f"{100 * np.mean(v):+.1f}".replace("-", "$-$").replace("+", "$+$")
        macros[f"LocMax{tag[k]}"] = 100 * np.max(np.abs(v))
    allg = np.concatenate([np.array(v) for v in gaps.values()])
    macros["LocMaxGap"] = 100 * np.max(np.abs(allg))
    macros["LocMeanAbsGap"] = 100 * np.mean(np.abs(allg))
    reg = np.concatenate([np.array(gaps[k]) for k in ("A1", "A1k6", "T2", "T2x", "R2")])
    macros["LocMeanAbsGapReg"] = 100 * np.mean(np.abs(reg))
    macros["LocMaxGapReg"] = 100 * np.max(np.abs(reg))
    def P(g, c, k):
        return 100 * mc[g][f"{c:g}"][k]
    def TH(g, c, k):
        return 100 * th["curves"][g][k][cg.index(c)]
    for nm, (g, c, k) in {"LocAlin": ("linear", 3, "A1"), "LocDLlin": ("linear", 3, "DL1"), "LocGSlin": ("linear", 3, "GS"),
                          "LocAQlin": ("linear", 3, "AQ"),
                          "LocAquad": ("quadratic", 3, "A1"), "LocDLquad": ("quadratic", 3, "DL1"),
                          "LocGSquad": ("quadratic", 3, "GS"),
                          "LocAcos": ("cos4", 4.5, "A1"), "LocAsixcos": ("cos4", 4.5, "A1k6"), "LocTcos": ("cos4", 4.5, "T2"),
                          "LocDLcos": ("cos4", 4.5, "DL1"), "LocGScos": ("cos4", 4.5, "GS"),
                          "LocRprod": ("product", 4.5, "R2"), "LocTxprod": ("product", 4.5, "T2x"),
                          "LocTprod": ("product", 4.5, "T2"), "LocDLtwoprod": ("product", 4.5, "DL2"),
                          "LocDLtwoprodThree": ("product", 3, "DL2")}.items():
        macros[nm] = P(g, c, k)
    macros["LocDLtwoprodAsy"] = f"{TH('product', 4.5, 'DL2'):.0f}"
    macros["LocDLtwoprodThreeAsy"] = f"{TH('product', 3.0, 'DL2'):.0f}"
    pw = [P("product", c, k) for c in (1.5, 3, 4.5) for k in ("A1", "A1k6", "A2", "AQ", "DL1", "GS")]
    macros["LocPairMin"], macros["LocPairMax"] = min(pw), max(pw)
    sz = [P("linear", 0, k) for k in ("A1", "A1k6", "A2", "T2", "T2x", "R2", "R2q6", "DL1", "DL2", "GS")]
    macros["LocSizeMin"], macros["LocSizeMax"] = min(sz), max(sz)
    macros["LocSizeAQ"] = P("linear", 0, "AQ")

# ---------------------------------------------------------------- F test: limit vs long samples
p1, p2 = os.path.join(RES, "fsize_theory.json"), os.path.join(RES, "fsize_mc.json")
if os.path.exists(p1) and os.path.exists(p2):
    th, mc = json.load(open(p1)), json.load(open(p2))
    order = ["IID-N", "IID-t3", "GARCH", "GJR", "ARCH", "SV", "PROD"]
    Ts = ["1000", "5000", "25000"]
    L = [r"\begin{table}[t]\centering\footnotesize", r"\setlength{\tabcolsep}{4pt}",
         r"\caption{Size (\%) in long series of the tests with tabulated critical values, nominal level $5\%$: "
         r"rejection frequencies in $2000$ replications of the homoskedastic $F$ test, with the asymptotic size "
         r"implied by Theorem~\ref{thm:null}(iii) in the columns headed $\infty$, and of the robust Wald test "
         r"($W$) and score test (LM) with $d=21$. The asymptotic size is computed from the eigenvalues of "
         r"$\sigma^{-2}Q^{-1}\Omega$, estimated on $10^7$ simulated observations of each process; for "
         r"i.i.d.\ sequences it is exactly $5$.}",
         r"\label{tab:fsize}",
         r"\begin{tabular}{@{}l rrrr rrrr rrr rrr@{}}", r"\toprule",
         r" & \multicolumn{4}{c}{$F$: A, lag 1 ($d=3$)} & \multicolumn{4}{c}{$F$: T, lags 1--2 ($d=21$)} & "
         r"\multicolumn{3}{c}{$W$: T, lags 1--2} & \multicolumn{3}{c}{LM: T, lags 1--2}\\",
         r"\cmidrule(lr){2-5}\cmidrule(lr){6-9}\cmidrule(lr){10-12}\cmidrule(l){13-15}",
         r"$T/1000$ & 1 & 5 & 25 & $\infty$ & 1 & 5 & 25 & $\infty$ & 1 & 5 & 25 & 1 & 5 & 25\\",
         r"\midrule"]
    complete = all(T in mc.get(nm, {}) for nm in order for T in Ts)
    for nm in order:
        if nm not in mc:
            continue
        def lim(d):
            return "5.0" if nm.startswith("IID") else pct(th[nm][d]["size"])
        def g(T, k):
            return pct(mc[nm][T][k]) if T in mc[nm] else "--"
        row = [g(T, "A1.F") for T in Ts] + [lim("A1")] + [g(T, "T2.F") for T in Ts] + [lim("T2")]
        row += [g(T, "T2.HC3") for T in Ts] + [g(T, "T2.LM") for T in Ts]
        L.append(f"{nm.replace('t3', '$t_3$')} & " + " & ".join(row) + r"\\")
    L += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    open(os.path.join(PAP, "tab_fsize.tex"), "w").write("\n".join(L) + "\n")
    print("\n".join(L[-10:]))
    if complete:
        het = ["GARCH", "GJR", "ARCH", "SV", "PROD"]
        for T, tg in (("1000", "One"), ("5000", "Five"), ("25000", "TwentyFive")):
            v = [100 * mc[nm][T]["T2.HC3"] for nm in order]
            macros[f"FsWmin{tg}"], macros[f"FsWmax{tg}"] = min(v), max(v)
            v = [100 * mc[nm][T]["T2.LM"] for nm in order]
            macros[f"FsLMmin{tg}"], macros[f"FsLMmax{tg}"] = min(v), max(v)
        for nm in het:
            for d in ("A1", "T2"):
                tg = nm.replace("ARCH", "Arch").replace("GARCH", "Garch").replace("GJR", "Gjr").replace("PROD", "Prod").replace("SV", "Sv")
                macros[f"FsLim{tg}{d[0]}"] = 100 * th[nm][d]["size"]
                macros[f"FsLong{tg}{d[0]}"] = 100 * mc[nm]["25000"][f"{d}.F"]
        gaps = {(nm, d): 100 * (mc[nm]["25000"][f"{d}.F"] - th[nm][d]["size"]) for nm in het for d in ("A1", "T2")}
        print("F size at T=25000 minus limit:", {k: round(v, 1) for k, v in gaps.items()})
        if "size_quarters" in th["GJR"]["T2"]:
            print("spread of the limit over quarters:", {(nm, d): [round(100 * x, 1) for x in th[nm][d]["size_quarters"]]
                                                          for nm in het for d in ("A1", "T2")})

# ---------------------------------------------------------------- heavy tails
files = glob.glob(os.path.join(RES, "ablation", "*.npz"))
if files:
    res = {}
    for f in files:
        nm, T = os.path.basename(f)[:-4].rsplit("_T", 1)
        res[(nm, int(T))] = dict(np.load(f))
    Ts = sorted({k[1] for k in res})
    nulls = ["IID-t3", "IID-t2.2", "IID-t1.5", "GARCH-t5", "SV"]
    alts = ["AR-N", "AR-t3", "AR-ARCH", "SIGN-N", "SIGN-t3", "TAR-N", "TAR-t3", "EXP-N", "EXP-t3", "MOM-SV"]
    cols = [("A1.WildBoot", "WB"), ("A1.HC3", "$W$"), ("A1.LM", "LM"), ("P1.WildBoot", "WB"), ("P1.HC3", "$W$"),
            ("P1.LM", "LM"), ("P1lin.WildBoot", "WB"), ("AQ", "AQ"), ("DL1", "DL$_1$")]
    def rj(nm, T, c):
        p = np.asarray(res[(nm, T)][c], float)
        return 100 * np.mean(p[np.isfinite(p)] < 0.05)
    L = [r"\begin{table}[p]\centering\footnotesize", r"\setlength{\tabcolsep}{4pt}",
         r"\caption{The rank transform under heavy tails: rejection frequencies (\%) at the $5\%$ level, "
         r"$2000$ replications. Ranks: cubic B-splines of the rank of the first lag (design A, $k=3$); "
         r"raw cubic: regression on $Y_{t-1},Y_{t-1}^2,Y_{t-1}^3$; raw linear: regression on $Y_{t-1}$. "
         r"WB: wild bootstrap of the $F$ statistic; $W$: HC3 Wald and LM: robust score, with tabulated critical values. The suffix indicates the innovations: "
         r"N for $N(0,1)$, $t_\nu$ for standardised Student $t$ (unstandardised in the i.i.d.\ rows). "
         r"IID-$t_{1.5}$ has infinite variance and lies outside the assumptions of the paper. "
         r"SIGN: $Y_t=0.2\,\mathrm{sign}(Y_{t-1})+\eps_t$; AR-ARCH: $Y_t=0.15\,Y_{t-1}+\xi_t$ with the "
         r"ARCH errors of Table~\ref{tab:dgps}; MOM-SV: $Y_t=\mathrm e^{h_t}\{0.15\,\mathrm{sign}(Y_{t-1})+\eps_t\}$ "
         r"with $h_t$ as in the SV process.}",
         r"\label{tab:heavy}",
         r"\begin{tabular}{@{}lr rrr rrr r rr@{}}", r"\toprule",
         r" & & \multicolumn{3}{c}{Ranks} & \multicolumn{3}{c}{Raw cubic} & Raw linear & \multicolumn{2}{c}{Other tests}\\",
         r"\cmidrule(lr){3-5}\cmidrule(lr){6-8}\cmidrule(lr){9-9}\cmidrule(l){10-11}",
         "Process & $T$ & " + " & ".join(c[1] for c in cols) + r"\\", r"\midrule",
         r"\multicolumn{11}{@{}l}{\emph{Martingale difference sequences}}\\"]
    def lab(nm):
        return (nm.replace("t3", "$t_3$").replace("t2.2", "$t_{2.2}$").replace("t1.5", "$t_{1.5}$").replace("t5", "$t_5$"))
    for block, hdr in ((nulls, None), (alts, r"\multicolumn{11}{@{}l}{\emph{Alternatives}}\\")):
        if hdr:
            L += [r"\addlinespace[3pt]", hdr]
        for nm in block:
            for j, T in enumerate(Ts):
                if (nm, T) in res:
                    L.append((lab(nm) if j == 0 else "") + f" & {T} & " + " & ".join(f"{rj(nm, T, c):.1f}" for c, _ in cols) + r"\\")
    L += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    open(os.path.join(PAP, "tab_heavy.tex"), "w").write("\n".join(L) + "\n")
    print("heavy-tail table written;", len(res), "cells")
    if all((nm, T) in res for nm in nulls + alts for T in Ts):
        def rng_(c, names=nulls):
            v = [rj(nm, T, c) for nm in names for T in Ts]
            return min(v), max(v)
        macros["HvWBrankMin"], macros["HvWBrankMax"] = rng_("A1.WildBoot")
        macros["HvWBrawMin"], macros["HvWBrawMax"] = rng_("P1.WildBoot")
        v = [rj(nm, T, c) for nm in nulls for T in Ts for c in ("A1.HC3", "A1.LM")]
        macros["HvAsyRankMin"], macros["HvAsyRankMax"] = min(v), max(v)
        macros["HvWrawIIDMin"], macros["HvWrawIIDMax"] = rng_("P1.HC3", ["IID-t3", "IID-t2.2"])
        macros["HvWrawGARCHMin"], macros["HvWrawGARCHMax"] = rng_("P1.HC3", ["GARCH-t5"])
        macros["HvWrawSVMin"], macros["HvWrawSVMax"] = rng_("P1.HC3", ["SV"])
        macros["HvLMrawMin"], macros["HvLMrawMax"] = rng_("P1.LM")
        macros["HvInfVarMin"], macros["HvInfVarMax"] = rng_("A1.WildBoot", ["IID-t1.5"])
        for tag, nm, T in (("ARARCH", "AR-ARCH", 1000), ("MOM", "MOM-SV", 1000), ("ARt", "AR-t3", 300),
                           ("SIGNt", "SIGN-t3", 300), ("EXPt", "EXP-t3", 300), ("ARARCHTwo", "AR-ARCH", 300),
                           ("MOMTwo", "MOM-SV", 300)):
            macros[f"Hv{tag}rank"], macros[f"Hv{tag}raw"] = rj(nm, T, "A1.WildBoot"), rj(nm, T, "P1.WildBoot")
            macros[f"Hv{tag}rob"] = rj(nm, T, "A1.HC3")
            macros[f"Hv{tag}lm"] = rj(nm, T, "A1.LM")
            macros[f"Hv{tag}lin"], macros[f"Hv{tag}aq"], macros[f"Hv{tag}dl"] = (
                rj(nm, T, "P1lin.WildBoot"), rj(nm, T, "AQ"), rj(nm, T, "DL1"))

# ---------------------------------------------------------------- which statistic to bootstrap
files = glob.glob(os.path.join(RES, "boot", "*.npz"))
if files:
    bres = {}
    for f in files:
        nm, T = os.path.basename(f)[:-4].rsplit("_T", 1)
        bres[(nm, int(T))] = dict(np.load(f))
    BN = ["IID-N", "IID-t3", "GARCH", "GJR", "ARCH", "SV", "PROD"]
    BA = ["AR", "NDAR", "TAR", "EXP", "BIL-I", "BIL-II", "ARCH-M", "NLMA", "NLMA-SQ", "SIN", "NLMA-X", "BIL-X", "LOGISTIC"]
    BX = ["AR-ARCH", "MOM-SV"]
    ST = [("WildBoot", "$F$"), ("WildBootW", "$W$"), ("WildBootLM", "LM")]
    DS = [("A1", "A, lag 1 ($d=3$)"), ("R2", "R, lags 1--2 ($d=9$)"), ("T2", "T, lags 1--2 ($d=21$)")]

    def brj(nm, T, key):
        return 100 * np.mean(np.asarray(bres[(nm, T)][key], float) < 0.05)

    def have(names, Ts_):
        return all((nm, T) in bres for nm in names for T in Ts_)

    L = [r"\begin{table}[p]\centering\footnotesize", r"\setlength{\tabcolsep}{4.2pt}",
         r"\caption{Which statistic should be bootstrapped? Rejection frequencies (\%) at the nominal $5\%$ level of "
         r"the wild bootstrap tests based on the $F$ statistic, on the robust Wald statistic ($W$) and on the robust "
         r"score statistic (LM), null $H_0^{(\mu)}$, $B=499$, on the same simulated series as in "
         r"Tables~\ref{tab:size-tests}, \ref{tab:power} and~\ref{tab:heavy}. Panel A: smallest and largest rejection "
         r"frequency over the seven martingale difference processes of Table~\ref{tab:dgps}. Panel B: alternatives; "
         r"AR-ARCH and MOM-SV are defined in the caption of Table~\ref{tab:heavy}.}",
         r"\label{tab:boot}",
         r"\begin{tabular}{@{}lr rrr rrr rrr@{}}", r"\toprule",
         " & & " + " & ".join(r"\multicolumn{3}{c}{%s}" % d[1] for d in DS) + r"\\",
         r"\cmidrule(lr){3-5}\cmidrule(lr){6-8}\cmidrule(l){9-11}",
         " & $T$ & " + " & ".join(" & ".join(x[1] for x in ST) for _ in DS) + r"\\", r"\midrule",
         r"\multicolumn{11}{@{}l}{\emph{A. Size: range over the seven null processes}}\\"]
    for T in (100, 300, 1000):
        if not have(BN, [T]):
            continue
        cells = []
        for d, _ in DS:
            for k, _ in ST:
                v = [brj(nm, T, f"{d}.{k}") for nm in BN]
                cells.append(f"{min(v):.1f}--{max(v):.1f}")
        L.append(f" & {T} & " + " & ".join(cells) + r"\\")
    L += [r"\addlinespace[3pt]", r"\multicolumn{11}{@{}l}{\emph{B. Power}}\\"]
    for nm in BA + BX:
        first = True
        for T in ((100, 300) if nm in BA else (300, 1000)):
            if (nm, T) not in bres:
                continue
            L.append((nm if first else "") + f" & {T} & " + " & ".join(
                f"{brj(nm, T, f'{d}.{k}'):.1f}" for d, _ in DS for k, _ in ST) + r"\\")
            first = False
    L += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    open(os.path.join(PAP, "tab_boot.tex"), "w").write("\n".join(L) + "\n")
    print("bootstrap table written;", len(bres), "cells")
    if have(BN + BA, (100, 300, 1000)) and have(BX, (300, 1000)):
        allT = (100, 300, 1000)
        for k, tag in (("WildBoot", "F"), ("WildBootW", "W"), ("WildBootLM", "LM")):
            v = [brj(nm, T, f"{d}.{k}") for nm in BN for T in allT for d in ("A1", "Ad", "T2", "R2")]
            macros[f"BtSize{tag}Min"], macros[f"BtSize{tag}Max"] = min(v), max(v)
            z = np.array([(brj(nm, T, f"{d}.{k}") / 100 - 0.05) / np.sqrt(0.05 * 0.95 / bres[(nm, T)][f"{d}.{k}"].size)
                          for nm in BN for T in allT for d in ("A1", "Ad", "T2", "R2")])
            macros[f"BtZ{tag}Mean"] = f"{z.mean():.2f}".replace("-", "$-$")
            macros[f"BtZ{tag}Sd"] = f"{z.std(ddof=1):.2f}"
            v0 = [brj(nm, T, f"{d}.{k}.0") for nm in BN for T in allT for d in ("A1", "Ad", "T2", "R2")]
            macros[f"BtSizeZero{tag}Min"], macros[f"BtSizeZero{tag}Max"] = min(v0), max(v0)
            macros[f"BtAvg{tag}"] = f"{np.mean(v):.2f}"
            macros[f"BtAvgZero{tag}"] = f"{np.mean(v0):.2f}"
        macros["BtSizeAllMin"] = min(macros[f"BtSize{t}Min"] for t in ("F", "W", "LM"))
        macros["BtSizeAllMax"] = max(macros[f"BtSize{t}Max"] for t in ("F", "W", "LM"))
        def P(nm, T, d, k):
            return brj(nm, T, f"{d}.{k}")
        for tag, nm, T, d in (("NLMA", "NLMA", 300, "A1"), ("NLMAThree", "NLMA", 1000, "A1"), ("NLMAOne", "NLMA", 100, "A1"),
                              ("MOM", "MOM-SV", 300, "A1"), ("MOMThree", "MOM-SV", 1000, "A1"),
                              ("ARARCH", "AR-ARCH", 300, "A1"), ("ARARCHThree", "AR-ARCH", 1000, "A1"),
                              ("ARCHM", "ARCH-M", 300, "A1"), ("BIL", "BIL-I", 300, "A1"),
                              ("AR", "AR", 100, "A1"), ("EXP", "EXP", 100, "A1"), ("SIN", "SIN", 100, "A1"),
                              ("TBX", "BIL-X", 100, "T2"), ("TNX", "NLMA-X", 100, "T2"), ("TBXTwo", "BIL-X", 300, "T2"),
                              ("TNXTwo", "NLMA-X", 300, "T2"), ("TARone", "AR", 100, "T2"), ("TARtwo", "AR", 300, "T2"),
                              ("RBX", "BIL-X", 100, "R2"), ("RNX", "NLMA-X", 100, "R2"), ("RNLMA", "NLMA", 300, "R2"),
                              ("RNXTwo", "NLMA-X", 300, "R2"), ("RBXTwo", "BIL-X", 300, "R2"),
                              ("TARCHM", "ARCH-M", 300, "T2"), ("TARCHMThree", "ARCH-M", 1000, "T2"),
                              ("RSQ", "NLMA-SQ", 100, "R2"), ("TSQ", "NLMA-SQ", 100, "T2"),
                              ("TNLMA", "NLMA", 300, "T2"), ("TBILThree", "BIL-I", 1000, "T2"),
                              ("RARCHM", "ARCH-M", 300, "R2"), ("GtSize", "GARCH-t5", 300, "A1")):
            macros[f"Bt{tag}F"], macros[f"Bt{tag}W"], macros[f"Bt{tag}LM"] = (P(nm, T, d, k) for k in ("WildBoot", "WildBootW", "WildBootLM"))
        # conditionally homoskedastic one-lag alternatives: average difference LM - F for A1
        homo = ["AR", "TAR", "EXP", "NLMA-SQ", "SIN"]
        for T, tg in ((100, "One"), (300, "Two")):
            dif = [P(nm, T, "A1", "WildBootLM") - P(nm, T, "A1", "WildBoot") for nm in homo]
            macros[f"BtHomoDiff{tg}"] = f"{np.mean(dif):+.1f}".replace("-", "$-$").replace("+", "$+$")
            macros[f"BtHomoDiffMin{tg}"], macros[f"BtHomoDiffMax{tg}"] = (f"{min(dif):+.1f}".replace("-", "$-$").replace("+", "$+$"),
                                                                        f"{max(dif):+.1f}".replace("-", "$-$").replace("+", "$+$"))
            for d in ("R2", "T2"):
                alln = [nm for nm in BA if nm not in ("LOGISTIC", "NDAR", "NLMA", "ARCH-M", "BIL-I", "BIL-II")]
                dif = [P(nm, T, d, "WildBootLM") - P(nm, T, d, "WildBoot") for nm in alln]
                macros[f"Bt{d}Diff{tg}"] = f"{np.mean(dif):+.1f}".replace("-", "$-$").replace("+", "$+$")
        for T, tg in ((100, "One"), (300, "Two"), (1000, "Three")):
            for k, tag in (("WildBootW", "W"), ("WildBootLM", "LM")):
                v = [brj(nm, T, f"T2.{k}") for nm in BN]
                macros[f"Bt{tag}bigMin{tg}"], macros[f"Bt{tag}bigMax{tg}"] = min(v), max(v)
            for d, dt in (("A1", "A"), ("R2", "R"), ("T2", "T"), ("Ad", "D")):
                dif = {nm: P(nm, T, d, "WildBootLM") - P(nm, T, d, "WildBoot") for nm in BA}
                lo, hi = min(dif, key=dif.get), max(dif, key=dif.get)
                macros[f"BtLoss{dt}{tg}"] = -dif[lo]
                macros[f"BtGain{dt}{tg}"] = dif[hi]
                difw = {nm: P(nm, T, d, "WildBootLM") - P(nm, T, d, "WildBootW") for nm in BA}
                print(f"LM - F, {d}, T={T}: min {dif[lo]:+.1f} ({lo}), max {dif[hi]:+.1f} ({hi}); mean {np.mean(list(dif.values())):+.1f}"
                      f"   | LM - W: min {min(difw.values()):+.1f}, max {max(difw.values()):+.1f}, mean {np.mean(list(difw.values())):+.1f}")
        # rule of thumb: cells with T / d of about 30 or more
        difd = {nm: P(nm, 1000, "Ad", "WildBootLM") - P(nm, 1000, "Ad", "WildBoot") for nm in BA + BX}
        lo = min(difd, key=difd.get)
        macros["BtRuleLossD"] = -difd[lo]
        print("Ad at T=1000: largest loss", lo, round(difd[lo], 1), "; largest gain", round(max(difd.values()), 1))
        ok = [("A1", 100), ("A1", 300), ("A1", 1000), ("R2", 300), ("R2", 1000), ("T2", 1000)]
        dif = {(nm, d, T): P(nm, T, d, "WildBootLM") - P(nm, T, d, "WildBoot") for d, T in ok for nm in BA}
        dif.update({(nm, d, T): P(nm, T, d, "WildBootLM") - P(nm, T, d, "WildBoot")
                    for d, T in ok for nm in BX if T in (300, 1000)})
        lo, hi = min(dif, key=dif.get), max(dif, key=dif.get)
        macros["BtRuleLoss"], macros["BtRuleGain"] = -dif[lo], dif[hi]
        print("rule T/d>=30: largest loss", lo, round(dif[lo], 1), " largest gain", hi, round(dif[hi], 1))
        bad = [("R2", 100), ("T2", 100), ("T2", 300), ("Ad", 100), ("Ad", 300)]
        difb = {(nm, d, T): P(nm, T, d, "WildBootLM") - P(nm, T, d, "WildBoot") for d, T in bad for nm in BA}
        lo = min(difb, key=difb.get)
        print("cells with T/d < 30: largest loss", lo, round(difb[lo], 1), "; mean", round(float(np.mean(list(difb.values()))), 1))
        print({k: v for k, v in macros.items() if k.startswith("Bt")})

# ---------------------------------------------------------------- bootstrap F against robust tests, local power
p = os.path.join(RES, "fboot_efficiency.json")
if os.path.exists(p):
    fb = json.load(open(p))
    if all(k in fb for k in ("ARCH-lin", "ARCH-sign", "SV-sign")):
        i4 = fb["ARCH-lin"]["cs"].index(4.0)
        eig = sorted(fb["ARCH-lin"]["eig"])
        macros["FbEigA"], macros["FbEigB"], macros["FbEigC"] = (f"{e:.2f}" for e in eig)
        macros["FbShare"] = f"{100 * max(fb['ARCH-lin']['share']):.0f}"
        eig = sorted(fb["SV-sign"]["eig"])
        macros["FbEigSVA"], macros["FbEigSVC"] = f"{eig[0]:.2f}", f"{eig[-1]:.2f}"
        for case, tag in (("ARCH-lin", "lin"), ("ARCH-sign", "sign"), ("SV-sign", "sv")):
            macros[f"FbR{tag}"] = f"{fb[case]['asy_robust'][i4]:.2f}"
            macros[f"FbF{tag}"] = f"{fb[case]['asy_fboot'][i4]:.2f}"
            sim = fb[case]["sim"]["4"]
            macros[f"FbSimF{tag}"] = 100 * sim["WildBoot"]
            macros[f"FbSimLM{tag}"] = 100 * sim["WildBootLM"]
            macros[f"FbSimW{tag}"] = 100 * sim["WildBootW"]
            macros[f"FbPredF{tag}"] = 100 * fb[case]["asy_fboot"][i4]
            macros[f"FbPredR{tag}"] = 100 * fb[case]["asy_robust"][i4]
            print(case, "asymptotic (robust, F-boot):", [round(x, 3) for x in fb[case]["asy_robust"]],
                  [round(x, 3) for x in fb[case]["asy_fboot"]], "| sim:", fb[case]["sim"])
        gaps = [abs(100 * fb[c]["sim"][f"{cc:g}"][k] - 100 * fb[c][a][i])
                for c in fb for i, cc in enumerate(fb[c]["cs"]) if cc > 0
                for k, a in (("WildBoot", "asy_fboot"), ("WildBootLM", "asy_robust"))]
        macros["FbMaxGap"] = max(gaps)

# ---------------------------------------------------------------- two-lag CvM limit
p = os.path.join(RES, "dl2_limit_check.json")
if os.path.exists(p):
    dl = json.load(open(p))
    if "8000" in dl and isinstance(dl["8000"].get("4.5"), dict):
        for T, tg in (("500", "A"), ("2000", "B"), ("8000", "C")):
            macros[f"DLtwoSim{tg}"] = 100 * dl[T]["4.5"]["sim_crit"]
            macros[f"DLtwoAsyCrit{tg}"] = 100 * dl[T]["4.5"]["asy_crit"]
            macros[f"DLtwoSimThree{tg}"] = 100 * dl[T]["3"]["sim_crit"]
        macros["DLtwoLimit"] = f"{100 * dl['asymptotic']['4.5']:.0f}"
        print("DL2 check:", {T: dl[T] for T in ("500", "2000", "8000")})

# ---------------------------------------------------------------- computing time
p = os.path.join(RES, "timing.json")
if os.path.exists(p):
    tm = json.load(open(p))
    for T, tg in (("300", "Two"), ("1000", "Three")):
        for k, v in tm[T].items():
            macros[f"Tm{k.replace('.', '').replace('1', 'one').replace('2', 'two')}{tg}"] = (
                f"{v:.0f}" if v >= 10 else f"{v:.1f}")
    print("timing:", tm)

if macros:
    open(os.path.join(PAP, "numbers_extra.tex"), "w").write(
        "\n".join(f"\\newcommand{{\\{k}}}{{{v if isinstance(v, str) else format(v, '.1f')}}}"
                  for k, v in macros.items()) + "\n")
