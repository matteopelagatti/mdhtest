"""
Tables and numbers for the sequential tests (Section 5 and Section 6.7) and for the comparison
with the test of Escanciano and Mayoral (Sections 4.3 and 6.8).

Reads   ../results/{main,boot,em,seq}/<DGP>_T<T>.npz   (unzipped main.zip, boot.zip, em.zip, seq.zip)
        ../results/seq_local_power.json, em_local_power.json, em_validate.json, local_power_theory.json
Writes  ../paper/tab_seq.tex, tab_seq_size.tex, tab_seq_local.tex, tab_em.tex, tab_em_valid.tex,
        ../paper/numbers_seq.tex
and prints checks of the qualitative statements made in the text.
"""
import json, os
import numpy as np
from dgps import NULL_DGPS, ALT_DGPS

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
P = os.path.join(HERE, "..", "paper")
Ts = (100, 300, 1000)
NULLS, ALTS = list(NULL_DGPS), list(ALT_DGPS)
ALT12 = [a for a in ALTS if a != "LOGISTIC"]
_cache = {}


def load(kind, name, T):
    key = (kind, name, T)
    if key not in _cache:
        _cache[key] = dict(np.load(os.path.join(R, kind, f"{name}_T{T}.npz")))
    return _cache[key]


def rej(p):
    p = np.asarray(p, float)
    p = p[~np.isnan(p)]
    return 100.0*np.mean(p < 0.05)


# every test of Tables power, boot and seq, as (source, key)
TESTS = {
    "A1": ("main", "A1.WildBoot"), "A1LM": ("boot", "A1.WildBootLM"), "A1W": ("boot", "A1.WildBootW"),
    "A2": ("main", "A2.WildBoot"), "Ad": ("main", "Ad.WildBoot"), "AdLM": ("boot", "Ad.WildBootLM"),
    "AdW": ("boot", "Ad.WildBootW"), "T2": ("main", "T2.WildBoot"), "T2LM": ("boot", "T2.WildBootLM"),
    "T2W": ("boot", "T2.WildBootW"), "T2x": ("main", "T2x.WildBoot"), "R2": ("main", "R2.WildBoot"),
    "R2LM": ("boot", "R2.WildBootLM"), "R2W": ("boot", "R2.WildBootW"), "Rd": ("main", "Rd.WildBoot"),
    "AQ": ("main", "AQ"), "AVR": ("main", "AVR"), "DL1": ("main", "DL1"), "DL2": ("main", "DL2"),
    "GS": ("main", "GS"), "SEQ1": ("seq", "SEQ1.AN"), "SEQ2": ("seq", "SEQ2.AN"),
    "EMc": ("em", "EMc.eq18.dd"),
}
EXTRA = {"SEQ1asy": ("seq", "SEQ1.AN.asy"), "SEQ2asy": ("seq", "SEQ2.AN.asy"), "SEQ2OS": ("seq", "SEQ2.OS"),
         "SEQ2all": ("seq", "SEQ2.LMall"), "EM18": ("em", "EM.eq18.dd"), "EM4": ("em", "EM.eq4.dd"),
         "A1LM0": ("em", "A1.WildBootLM.0"), "A1F0": ("em", "A1.WildBoot.0"), "EM4c": ("em", "EMc.eq4.dd")}
ALLT = {**TESTS, **EXTRA}
FIXED_REG = ["A1", "A1LM", "A2", "Ad", "T2", "T2x", "R2", "Rd"]          # regression tests of Table power
INTERACTION = ["T2", "T2LM", "T2W", "T2x", "R2", "R2LM", "R2W", "Rd", "DL2"]

pw = {t: {(n, T): rej(load(*ALLT[t][:1], n, T)[ALLT[t][1]]) for n in NULLS + ALTS for T in Ts} for t in ALLT}
mean = {t: [np.mean([pw[t][(a, T)] for a in ALT12]) for T in Ts] for t in ALLT}
best = {(a, T): max(pw[t][(a, T)] for t in FIXED_REG) for a in ALT12 for T in Ts}
short = {t: [max(best[(a, T)] - pw[t][(a, T)] for a in ALT12) for T in Ts] for t in ALLT}

N = {}                                                        # macros
f1 = lambda v: f"{v:.1f}"
f2 = lambda v: f"{v:.2f}"
checks = []


def check(cond, msg):
    checks.append(("OK " if cond else "FAIL ") + msg)

# ------------------------------------------------------------------ local power (Section 5, 4.3)
lp = json.load(open(os.path.join(R, "seq_local_power.json")))
one = lp["one_lag"]
N["NumSqArchCorr"] = f2(lp["arch_example"]["corr_moments"])
N["NumSqSpitzer"] = f2(lp["spitzer_q95"])
N["NumSqBICinfLin"] = f2(one["linear"]["schwarzinf"])
N["NumSqBICquad"] = f2(one["quadratic"]["schwarz1000"])
N["NumSqANlin"] = f2(one["linear"]["AN"])
N["NumSqANquad"] = f2(one["quadratic"]["AN"])
N["NumSqANcosfour"] = f2(one["cos4"]["AN"])
N["NumSqANrandMin"] = f2(min(one[k]["ANrandom"] for k in one))
N["NumSqANrandMax"] = f2(max(one[k]["ANrandom"] for k in one))
N["NumSqChiMin"] = f2(min(one[k]["chi8"] for k in one))
N["NumSqChiMax"] = f2(max(one[k]["chi8"] for k in one))
check(max(one[k]["ANrandom"] for k in one) < max(one[k]["chi8"] for k in one) + 0.005, "AN random order below chi2_8")
two = lp["two_lags"]
N["NumSqTwoLin"], N["NumSqTwoQuad"], N["NumSqTwoProd"] = (f2(two[k]["AN"]) for k in ("lag1_linear", "lag1_quadratic", "product"))
lpt = json.load(open(os.path.join(R, "local_power_theory.json")))
ic = lpt["cgrid"].index(3.0)
cur = lambda g, des: lpt["curves"][g][des][ic]
for lab, des in (("Atwo", "A2k3"), ("Tx", "T2x"), ("R", "R2q3")):
    N[f"NumSq{lab}Lin"] = f2(cur("linear", des))
    N[f"NumSq{lab}Quad"] = f2(cur("quadratic", des))
    if lab != "Atwo":
        N[f"NumSq{lab}Prod"] = f2(cur("product", des))
check(abs(cur("product", "A2k3") - 0.05) < 1e-6, "A2 has power 0.05 against the product")
em_lp = json.load(open(os.path.join(R, "em_local_power.json")))
dirs = [("linear", "Lin"), ("sign", "Sign"), ("quadratic", "Quad"), ("cos 2pi u", "Costwo"), ("cos 4pi u", "Cosfour")]
for k, lab in dirs:
    N[f"NumEmPw{lab}"] = f2(em_lp[f"raw:{k}"]["T3 (= dd, N->inf)"])
    N[f"NumEmApw{lab}"] = f2(em_lp[f"ours:{k}"]["A1 H0(0) d=4"])
N["NumEmLinShare"] = f2(em_lp["theta:linear"]["share first 3 E&M comps"])
N["NumEmMeanShare"] = f"{100*8/np.pi**2:.0f}"
N["NumEmCentSize"] = f1(100*em_lp["centred:null"]["T3 (= dd, N->inf)"])

# ------------------------------------------------------------------ Section 6.7: sequential tests
seq_null = [pw[t][(n, T)] for t in ("SEQ1", "SEQ2") for n in NULLS for T in Ts]
N["NumSqSizeMin"], N["NumSqSizeMax"] = f1(min(seq_null)), f1(max(seq_null))
asy1 = [pw["SEQ2asy"][(n, 100)] for n in NULLS]
N["NumSqAsyMinOne"], N["NumSqAsyMaxOne"] = f1(min(asy1)), f1(max(asy1))
N["NumSqTwoAsyMeanOne"] = f1(mean["SEQ2asy"][0])
words = ("One", "Two", "Three")
for i, w in enumerate(words):
    N[f"NumSqOneMean{w}"] = f1(mean["SEQ1"][i])
    N[f"NumSqAMean{w}"] = f1(mean["A1LM"][i])
    N[f"NumSqTwoMean{w}"] = f1(mean["SEQ2"][i])
    N[f"NumSqTwoShort{w}"] = f1(short["SEQ2"][i])
    N[f"NumSqAllMean{w}"] = f1(mean["SEQ2all"][i])
    N[f"NumSqOSMean{w}"] = f1(mean["SEQ2OS"][i])
N["NumSqOneAROne"], N["NumSqAAROne"] = f1(pw["SEQ1"][("AR", 100)]), f1(pw["A1LM"][("AR", 100)])
N["NumSqOneSINOne"], N["NumSqASINOne"] = f1(pw["SEQ1"][("SIN", 100)]), f1(pw["A1LM"][("SIN", 100)])
N["NumSqOneSINgain"] = f"{pw['SEQ1'][('SIN', 100)] - pw['A1LM'][('SIN', 100)]:.0f}"
check(pw["SEQ1"][("AR", 100)] > pw["A1LM"][("AR", 100)], "SEQ1 ahead of A1LM for AR at T=100")
losses = [pw["A1LM"][(a, 100)] - pw["SEQ1"][(a, 100)] for a in ("TAR", "BIL-I", "BIL-II", "NLMA-SQ", "ARCH-M")]
check(min(losses) > 0, f"SEQ1 behind A1LM at T=100 for TAR, BIL-I/II, NLMA-SQ, ARCH-M: {np.round(losses, 1)}")
N["NumSqOneLossMin"], N["NumSqOneLossMax"] = f"{min(losses):.0f}", f"{max(losses):.0f}"
for i, w in ((1, "Two"), (2, "Three")):
    others = {t: mean[t][i] for t in TESTS if t != "SEQ2"}
    tbest = max(others, key=others.get)
    N[f"NumSqNextMean{w}"] = f1(others[tbest])
    check(mean["SEQ2"][i] > others[tbest], f"SEQ2 highest mean at T={Ts[i]} (next {tbest} {others[tbest]:.1f})")
inter = {t: mean[t][0] for t in INTERACTION}
check(mean["SEQ2"][0] > max(inter.values()), f"SEQ2 highest mean among interaction tests at T=100 (next {max(inter, key=inter.get)} {max(inter.values()):.1f})")
N["NumSqTxMeanOne"], N["NumSqRMeanOne"] = f1(mean["T2x"][0]), f1(mean["R2LM"][0])
for a, lab in (("AR", "AR"), ("NLMA", "NLMA")):
    N[f"NumSqTwo{lab}Two"] = f1(pw["SEQ2"][(a, 300)])
    N[f"NumSqR{lab}Two"] = f1(pw["R2LM"][(a, 300)])
    N[f"NumSqTx{lab}Two"] = f1(pw["T2x"][(a, 300)])
for a, lab in (("NLMA-X", "NX"), ("BIL-X", "BX")):
    N[f"NumSqTwo{lab}Two"] = f1(pw["SEQ2"][(a, 300)])
    N[f"NumSqTx{lab}Two"] = f1(pw["T2x"][(a, 300)])
for a, lab in (("NLMA-SQ", "SQ"), ("SIN", "SIN")):
    N[f"NumSqTwo{lab}One"] = f1(pw["SEQ2"][(a, 100)])
    N[f"NumSqTx{lab}One"] = f1(pw["T2x"][(a, 100)])
    check(pw["SEQ2"][(a, 100)] < pw["T2x"][(a, 100)], f"SEQ2 behind T2x for {a} at T=100")
for i in (1, 2):
    check(short["SEQ2"][i] <= min(short[t][i] for t in TESTS) + 1e-9,
          f"SEQ2 smallest shortfall at T={Ts[i]} ({short['SEQ2'][i]:.1f}; others min {min(short[t][i] for t in TESTS if t != 'SEQ2'):.1f})")
tmin = min((t for t in TESTS if t != "SEQ2"), key=lambda t: short[t][0])
check(tmin == "T2x" and short["SEQ2"][0] - short["T2x"][0] < 2.0,
      f"T=100: smallest shortfall {tmin} {short[tmin][0]:.1f}, SEQ2 {short['SEQ2'][0]:.1f} within two points")
N["NumSqMinShortOne"] = f1(short["T2x"][0])
N["NumSqAShortTwo"], N["NumSqTxShortTwo"] = f1(short["A1LM"][1]), f1(short["T2x"][1])
check(mean["SEQ2"][0] > mean["SEQ2all"][0] and mean["SEQ2"][1] > mean["SEQ2all"][1], "SEQ2 beats LM on all 14 terms")
kk = lambda t, a, j: 100*np.mean(load("seq", a, 300)[f"{t}.k_AN"] == j)
N["NumSqKARone"], N["NumSqKSINfive"] = f"{kk('SEQ1', 'AR', 1):.0f}", f"{kk('SEQ1', 'SIN', 5):.0f}"
N["NumSqKSQtwo"], N["NumSqKNXtwo"] = f"{kk('SEQ1', 'NLMA-SQ', 2):.0f}", f"{kk('SEQ2', 'NLMA-X', 2):.0f}"

# ------------------------------------------------------------------ Section 6.8: Escanciano and Mayoral
val = json.load(open(os.path.join(R, "em_validate.json")))
VD = ["IID", "GARCH", "SV", "NLMA", "BIL", "SETAR", "EXP"]
ns = (100, 200, 300)
diffs = [abs(val[f"{d}_{n}"]["dd_eq4"] - val[f"{d}_{n}"]["dd_paper"]) for d in ("NLMA", "BIL", "SETAR", "EXP") for n in ns]
N["NumEmValMaxDiff"] = f1(max(diffs))
svp = [val[f"SV_{n}"]["dd_paper"] for n in ns]
sv4 = [val[f"SV_{n}"]["dd_eq4"] for n in ns]
N["NumEmValSVpaperMin"], N["NumEmValSVpaperMax"] = f1(min(svp)), f1(max(svp))
N["NumEmValSVfourMin"], N["NumEmValSVfourMax"] = f"{min(sv4):.0f}", f"{max(sv4):.0f}"
eqn = [val[f"{d}_{n}"]["dd_eq18"] for d in ("IID", "GARCH", "SV") for n in ns]
N["NumEmValEqMin"], N["NumEmValEqMax"] = f1(min(eqn)), f1(max(eqn))
N["NumEmValNLMAeightOne"], N["NumEmValNLMAfourOne"] = f1(val["NLMA_100"]["dd_eq18"]), f1(val["NLMA_100"]["dd_eq4"])
N["NumEmValNLMAeightThree"], N["NumEmValNLMAfourThree"] = f1(val["NLMA_300"]["dd_eq18"]), f1(val["NLMA_300"]["dd_eq4"])
N["NumEmValEXPpaperThree"] = f1(val["EXP_300"]["T3_paper"])
N["NumEmValEXPfourThree"], N["NumEmValEXPeightThree"] = f1(val["EXP_300"]["T3_eq4"]), f1(val["EXP_300"]["T3_eq18"])
for d in ("BIL", "EXP"):
    check(all(val[f"{d}_{n}"]["T3_paper"] < min(val[f"{d}_{n}"]["T3_eq4"], val[f"{d}_{n}"]["T3_eq18"]) for n in (200, 300)),
          f"published T_n,3 lower than ours for {d} at n=200,300")
N["NumEmFourSVTwo"] = f1(pw["EM4"][("SV", 300)])
N["NumEmFourTThreeTwo"] = f1(pw["EM4"][("IID-t3", 300)])
N["NumEmFourPRODTwo"] = f1(pw["EM4"][("PROD", 300)])
e18 = [pw["EM18"][(n, T)] for n in NULLS for T in Ts]
N["NumEmEqSizeMin"], N["NumEmEqSizeMax"] = f1(min(e18)), f1(max(e18))
N["NumEmANLMATwo"], N["NumEmEqNLMATwo"] = f1(pw["A1LM0"][("NLMA", 300)]), f1(pw["EM18"][("NLMA", 300)])
N["NumEmABILTwo"], N["NumEmEqBILTwo"] = f1(pw["A1LM0"][("BIL-I", 300)]), f1(pw["EM18"][("BIL-I", 300)])
N["NumEmASINOne"], N["NumEmEqSINOne"] = f1(pw["A1LM0"][("SIN", 100)]), f1(pw["EM18"][("SIN", 100)])
N["NumEmSINmTwo"] = f1(float(np.mean(load("em", "SIN", 300)["EM.eq18.m"])))
N["NumEmAFNLMATwo"] = f1(pw["A1F0"][("NLMA", 300)])
for a in ("AR", "TAR", "BIL-I", "BIL-II", "NLMA", "NLMA-SQ", "ARCH-M"):
    for T in (100, 300):
        check(pw["A1LM0"][(a, T)] >= pw["EM18"][(a, T)] or min(pw["A1LM0"][(a, T)], pw["EM18"][(a, T)]) >= 99.5,
              f"A1LM(H0) >= E&M(18) for {a} at T={T}: {pw['A1LM0'][(a, T)]:.1f} vs {pw['EM18'][(a, T)]:.1f}")
for T in (100, 300):
    check(pw["EM18"][("SIN", T)] > pw["A1LM0"][("SIN", T)], f"E&M(18) ahead for SIN at T={T}")
ec = [pw["EMc"][(n, T)] for n in NULLS for T in Ts]
N["NumEmCSizeMin"], N["NumEmCSizeMax"] = f1(min(ec)), f1(max(ec))
cells = [(a, T) for a in ALTS for T in Ts if min(pw["EMc"][(a, T)], pw["A1LM"][(a, T)]) < 99.5 or
         min(pw["EMc"][(a, T)], pw["SEQ1"][(a, T)]) < 99.5]
wins = [(a, T) for (a, T) in cells if pw["EMc"][(a, T)] >= pw["A1LM"][(a, T)] and min(pw["EMc"][(a, T)], pw["A1LM"][(a, T)]) < 99.5]
numw = ["none", "one", "two", "three", "four", "five", "six"]
desc = ", ".join(f"{a} at $T={T}$ ({pw['EMc'][(a, T)]:.1f}\\% against {pw['A1LM'][(a, T)]:.1f}\\%)" for a, T in wins)
N["NumEmCWinClause"] = "in all of them" if not wins else f"in all but {numw[len(wins)]}, {desc}"
cs = [(a, T) for (a, T) in cells if min(pw["EMc"][(a, T)], pw["SEQ1"][(a, T)]) < 99.5]
gaps = [pw["SEQ1"][c] - pw["EMc"][c] for c in cs]
check(min(gaps) > 0, f"SEQ1 > E&Mc in every cell below 99.5 (min gap {min(gaps):.1f})")
N["NumEmCSeqGapMax"] = f"{max(gaps):.0f}"

# ------------------------------------------------------------------ write macros
with open(os.path.join(P, "numbers_seq.tex"), "w") as fh:
    fh.write("% Written by code/make_seq_tex.py -- do not edit.\n")
    for k, v in N.items():
        fh.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")

# ------------------------------------------------------------------ tables
LAB = {"IID-t3": "IID-$t_3$"}
lab = lambda n: LAB.get(n, n)
NOTE = ("\\par\\vspace{3pt}\\begin{minipage}{0.97\\textwidth}\\scriptsize %s\\end{minipage}\n")


def fmt(v):
    return f"{v:.1f}"


# tab_seq.tex
cols = [("A1LM", "A$_1^{\\mathrm{LM}}$"), ("R2LM", "R$_2^{\\mathrm{LM}}$"), ("T2x", "T$^\\times_2$"),
        ("GS", "GS"), ("EMc", "E\\&M$^{\\mathrm c}$"), ("SEQ1", "SEQ$_1$"), ("SEQ2", "SEQ$_2$")]
L = ["\\begin{table}[p]\\centering\\scriptsize", "\\setlength{\\tabcolsep}{5pt}",
     "\\caption{Sequential tests: size range and empirical power (\\%) at the nominal $5\\%$ level, null "
     "$H_0^{(\\mu)}$. SEQ$_1$ and SEQ$_2$: adaptive Neyman statistic with the score bootstrap "
     "(Section~\\ref{sec:seq-spec}). Same series and Rademacher draws as Table~\\ref{tab:power}; 2000 "
     "replications under the null and 1000 under the alternatives (1000 and 500 for $T=1000$), $B=499$.}",
     "\\label{tab:seq}", "\\begin{tabular}{@{}lr" + "r"*len(cols) + "@{}}", "\\toprule",
     " & & \\multicolumn{5}{c}{Reference tests} & \\multicolumn{2}{c}{Sequential tests}\\\\",
     "\\cmidrule(lr){3-7}\\cmidrule(l){8-9}",
     "DGP & $T$ & " + " & ".join(c[1] for c in cols) + "\\\\", "\\midrule",
     "\\multicolumn{%d}{@{}l}{\\emph{Size: range over the seven martingale difference processes}}\\\\" % (2 + len(cols))]
for i, T in enumerate(Ts):
    L.append(f" & {T} & " + " & ".join(f"{min(pw[c][(n, T)] for n in NULLS):.1f}--{max(pw[c][(n, T)] for n in NULLS):.1f}" for c, _ in cols) + "\\\\")
L.append("\\addlinespace[3pt]")
L.append("\\multicolumn{%d}{@{}l}{\\emph{Power}}\\\\" % (2 + len(cols)))
for a in ALTS:
    for i, T in enumerate(Ts):
        L.append(f"{lab(a) if i == 0 else ''} & {T} & " + " & ".join(fmt(pw[c][(a, T)]) for c, _ in cols) + "\\\\")
    L.append("\\addlinespace[2pt]")
L.append("\\midrule")
for i, T in enumerate(Ts):
    L.append(f"{'Mean' if i == 0 else ''} & {T} & " + " & ".join(fmt(mean[c][i]) for c, _ in cols) + "\\\\")
L.append("\\addlinespace[2pt]")
for i, T in enumerate(Ts):
    L.append(f"{'Shortfall' if i == 0 else ''} & {T} & " + " & ".join(fmt(short[c][i]) for c, _ in cols) + "\\\\")
L += ["\\bottomrule", "\\end{tabular}",
      NOTE % ("A$_1^{\\mathrm{LM}}$, R$_2^{\\mathrm{LM}}$: additive design with one lag and random-projection design "
              "with two lags, bootstrap score test (as in Table~\\ref{tab:boot}); T$^\\times_2$: cross-lag product design, "
              "bootstrap $F$ test; GS: generalized spectral test; E\\&M$^{\\mathrm c}$: test of Escanciano and Mayoral, "
              "form~(18), applied to the centred series. Mean: average power over the twelve alternatives other than "
              "LOGISTIC. Shortfall: largest difference, over the same twelve alternatives, between the power of the most "
              "powerful regression test of Table~\\ref{tab:power} and that of the test."),
      "\\end{table}"]
open(os.path.join(P, "tab_seq.tex"), "w").write("\n".join(L) + "\n")

# tab_seq_size.tex
cols2 = [("SEQ1", "bootstrap"), ("SEQ1asy", "asymptotic"), ("SEQ2", "bootstrap"), ("SEQ2asy", "asymptotic")]
L = ["\\begin{table}[t]\\centering\\footnotesize", "\\setlength{\\tabcolsep}{6pt}",
     "\\caption{Sequential tests: empirical size (\\%) at the nominal $5\\%$ level, null $H_0^{(\\mu)}$, adaptive Neyman "
     "statistic with bootstrap or asymptotic critical values. 2000 replications (1000 for $T=1000$).}",
     "\\label{tab:seq-size}", "\\begin{tabular}{@{}lrrrrr@{}}", "\\toprule",
     " & & \\multicolumn{2}{c}{SEQ$_1$ ($d=8$)} & \\multicolumn{2}{c}{SEQ$_2$ ($d=14$)}\\\\",
     "\\cmidrule(lr){3-4}\\cmidrule(l){5-6}", "DGP & $T$ & bootstrap & asymptotic & bootstrap & asymptotic\\\\", "\\midrule"]
for n in NULLS:
    for i, T in enumerate(Ts):
        L.append(f"{lab(n) if i == 0 else ''} & {T} & " + " & ".join(fmt(pw[c][(n, T)]) for c, _ in cols2) + "\\\\")
    L.append("\\addlinespace[2pt]")
L += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
open(os.path.join(P, "tab_seq_size.tex"), "w").write("\n".join(L) + "\n")

# tab_seq_local.tex
rowsd = [("linear", "$\\xi_{t-1}$"), ("sign", "$\\mathrm{sign}(\\xi_{t-1})$"), ("quadratic", "$\\xi_{t-1}^2$"),
         ("cos2", "$\\cos(2\\pi U_{t-1})$"), ("cos4", "$\\cos(4\\pi U_{t-1})$")]
L = ["\\begin{table}[t]\\centering\\footnotesize", "\\setlength{\\tabcolsep}{5.5pt}",
     "\\caption{Asymptotic local power at the $5\\%$ level of nested and sequential tests in one lag, against the "
     "drift $c\\,g_t/\\sqrt N$ with $c=3$ and $\\E g_t^2=1$, under an i.i.d.\\ $N(0,1)$ null "
     "(Corollary~\\ref{cor:seq}). Components: the orthonormal Legendre polynomials $P_1,\\dots,P_8$ of the rank of "
     "$Y_{t-1}$, in order of degree. Fixed designs: the first three components, which span the cubic design "
     "A$_1$, and all eight. Sequential tests with eight blocks of size one: Schwarz-type selection with "
     "$N=1000$ and in the limit, order selection (OS) and adaptive Neyman (AN), the last also with the "
     "components in random order. The oracle test has power $ORACLE$.}".replace("ORACLE", f2(lp["oracle"])),
     "\\label{tab:seq-local}", "\\begin{tabular}{@{}lrrrrrrr@{}}", "\\toprule",
     " & \\multicolumn{2}{c}{Fixed design} & \\multicolumn{2}{c}{Schwarz} & & \\multicolumn{2}{c}{AN}\\\\",
     "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(l){7-8}",
     "Direction $g_t$ & $d=3$ & $d=8$ & $N=1000$ & $N\\to\\infty$ & OS & ordered & random\\\\", "\\midrule"]
for k, lb in rowsd:
    r = one[k]
    L.append(f"{lb} & " + " & ".join(f2(r[c]) for c in ("k3", "chi8", "schwarz1000", "schwarzinf", "OS", "AN", "ANrandom")) + "\\\\")
L += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
open(os.path.join(P, "tab_seq_local.tex"), "w").write("\n".join(L) + "\n")

# tab_em.tex
cols3 = [("EM18", "(18)"), ("EM4", "(4)"), ("A1LM0", "A$_1^{\\mathrm{LM}}$")]
L = ["\\begin{table}[t]\\centering\\scriptsize", "\\setlength{\\tabcolsep}{4.5pt}",
     "\\caption{The test of Escanciano and Mayoral and the additive regression test with one lag under the zero-mean "
     "null $H_0^{(0)}$: empirical size and power (\\%) at the nominal $5\\%$ level. (18), (4): data-driven test of "
     "Escanciano and Mayoral with the components computed by their equation~(18) or by the Riemann--Stieltjes sum of "
     "their equation~(4); A$_1^{\\mathrm{LM}}$: bootstrap score test of $H_0^{(0)}$, $d=4$. Same series as "
     "Table~\\ref{tab:power}; 2000 replications under the null and 1000 under the alternatives (1000 and 500 for "
     "$T=1000$).}", "\\label{tab:em}", "\\begin{tabular}{@{}l" + "rrr"*3 + "@{}}", "\\toprule",
     " & " + " & ".join(f"\\multicolumn{{3}}{{c}}{{$T={T}$}}" for T in Ts) + "\\\\",
     "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(l){8-10}",
     "DGP & " + " & ".join(" & ".join(c[1] for c in cols3) for _ in Ts) + "\\\\", "\\midrule"]
for n in NULLS:
    L.append(f"{lab(n)} & " + " & ".join(fmt(pw[c][(n, T)]) for T in Ts for c, _ in cols3) + "\\\\")
L.append("\\addlinespace[3pt]")
for a in ALTS:
    L.append(f"{lab(a)} & " + " & ".join(fmt(pw[c][(a, T)]) for T in Ts for c, _ in cols3) + "\\\\")
L += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
open(os.path.join(P, "tab_em.tex"), "w").write("\n".join(L) + "\n")

# tab_em_valid.tex
L = ["\\begin{table}[t]\\centering\\footnotesize", "\\setlength{\\tabcolsep}{5pt}",
     "\\caption{Reproduction of Table~1 of \\citet{EscancianoMayoral2010}: rejection frequencies (\\%) at the "
     "nominal $5\\%$ level of their data-driven test $T_{n,\\tilde m}$ and of the test with three components "
     "$T_{n,3}$. (4), (18): our implementation with the components computed by their equation~(4) or~(18), 2000 "
     "replications; E\\&M: values published by the authors, 1000 replications. GARCH: "
     "$\\sigma_t^2=0.001+0.01\\,Y_{t-1}^2+0.90\\,\\sigma_{t-1}^2$; BIL is BIL-I and SETAR is TAR of "
     "Table~\\ref{tab:dgps}; the other processes are as in Table~\\ref{tab:dgps}.}",
     "\\label{tab:em-valid}", "\\begin{tabular}{@{}lrrrrrrr@{}}", "\\toprule",
     " & & \\multicolumn{3}{c}{$T_{n,\\tilde m}$} & \\multicolumn{3}{c}{$T_{n,3}$}\\\\",
     "\\cmidrule(lr){3-5}\\cmidrule(l){6-8}", "DGP & $n$ & (4) & (18) & E\\&M & (4) & (18) & E\\&M\\\\", "\\midrule"]
for d in VD:
    for i, n in enumerate(ns):
        v = val[f"{d}_{n}"]
        L.append(f"{d if i == 0 else ''} & {n} & " + " & ".join(fmt(v[k]) for k in ("dd_eq4", "dd_eq18", "dd_paper", "T3_eq4", "T3_eq18", "T3_paper")) + "\\\\")
    L.append("\\addlinespace[2pt]")
L += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
open(os.path.join(P, "tab_em_valid.tex"), "w").write("\n".join(L) + "\n")

print(f"{len(N)} macros written to paper/numbers_seq.tex")
print("\n".join(checks))
