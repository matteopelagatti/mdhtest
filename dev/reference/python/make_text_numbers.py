"""
Numbers quoted in the prose of the Monte Carlo section, generated from the
results files so that text and tables cannot disagree.

  python make_text_numbers.py  ->  paper/numbers_text.tex  (+ a printout)
"""
import json, os
import numpy as np
from make_tables import load, rej

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
res = load(os.path.join(RES, "main"))
Ts = sorted({k[1] for k in res})
NULLS = ["IID-N", "IID-t3", "GARCH", "GJR", "ARCH", "SV", "PROD"]
HET = ["GARCH", "GJR", "ARCH", "SV", "PROD"]
OURS = ["A1", "A2", "Ad", "T2", "T2x", "R2", "Rd"]


def R(nm, T, key):
    return rej(res[(nm, T)][key]) if (nm, T) in res and key in res[(nm, T)] else np.nan


def W(nm, T, d):
    return R(nm, T, f"{d}.WildBoot")


M = {}
# ---- size
M["NumFArchTwo"], M["NumFSVTwo"] = R("ARCH", 300, "T2.F"), R("SV", 300, "T2.F")
M["NumFArchThree"], M["NumFSVThree"] = R("ARCH", 1000, "T2.F"), R("SV", 1000, "T2.F")
v = [R(n, T, "A1.HC3") for n in NULLS for T in Ts]
M["NumWsmallMin"], M["NumWsmallMax"] = np.nanmin(v), np.nanmax(v)
for T, tag in ((100, "One"), (300, "Two"), (1000, "Three")):
    v = [R(n, T, "T2.HC3") for n in NULLS]
    M[f"NumWbigMin{tag}"], M[f"NumWbigMax{tag}"] = np.nanmin(v), np.nanmax(v)
    v = [R(n, T, "T2.LM") for n in NULLS]
    M[f"NumLMbigMin{tag}"], M[f"NumLMbigMax{tag}"] = np.nanmin(v), np.nanmax(v)
M["NumLMallMax"] = np.nanmax([R(n, T, f"{d}.LM") for n in NULLS for T in Ts for d in ("A1", "Ad", "T2")])
M["NumAQmaxOne"] = np.nanmax([R(n, 100, "AQ") for n in NULLS])
M["NumGSminOne"] = np.nanmin([R(n, 100, "GS") for n in NULLS])
M["NumAVRsvTwo"], M["NumAVRsvThree"] = R("SV", 300, "AVR"), R("SV", 1000, "AVR")
v = [R(n, 300, "LB5") for n in HET]
M["NumLBminTwo"], M["NumLBmaxTwo"] = np.nanmin(v), np.nanmax(v)
for c in ("AQ", "AVR", "DL1", "DL2", "GS"):
    v = [R(n, T, c) for n in NULLS for T in Ts]
    M[f"NumSize{c}Min"], M[f"NumSize{c}Max"] = np.nanmin(v), np.nanmax(v)
M["NumSizeDLMin"] = min(M["NumSizeDL1Min"], M["NumSizeDL2Min"])
M["NumSizeDLMax"] = max(M["NumSizeDL1Max"], M["NumSizeDL2Max"])
p = os.path.join(RES, "fsize_theory.json")
if os.path.exists(p):
    th = json.load(open(p))
    v = {(n, d): 100 * th[n][d]["size"] for n in HET for d in ("A1", "T2")}
    M["NumFlimMin"], M["NumFlimMax"] = min(v.values()), max(v.values())
    print("asymptotic F size: min at", min(v, key=v.get), "max at", max(v, key=v.get))

# ---- power
T2_ = 300
M["NumARaq"], M["NumARavr"], M["NumARdl"], M["NumARgs"] = (R("AR", T2_, c) for c in ("AQ", "AVR", "DL1", "GS"))
M["NumARa"], M["NumARatwo"], M["NumARad"] = W("AR", T2_, "A1"), W("AR", T2_, "A2"), W("AR", T2_, "Ad")
cols = [f"{d}.WildBoot" for d in OURS] + ["AQ", "AVR", "DL1", "DL2", "GS"]
M["NumNDARmax"] = np.nanmax([R("NDAR", T, c) for T in Ts for c in cols])
for nm, tag in (("BIL-I", "BIL"), ("NLMA", "NLMA"), ("EXP", "EXP"), ("ARCH-M", "ARCHM"), ("TAR", "TAR"),
                ("BIL-II", "BILII"), ("NLMA-SQ", "SQ")):
    M[f"Num{tag}a"], M[f"Num{tag}gs"], M[f"Num{tag}dl"], M[f"Num{tag}aq"] = (
        W(nm, T2_, "A1"), R(nm, T2_, "GS"), R(nm, T2_, "DL1"), R(nm, T2_, "AQ"))
M["NumSQmin"] = min(W("NLMA-SQ", T2_, "A1"), R("NLMA-SQ", T2_, "DL1"), R("NLMA-SQ", T2_, "GS"))
M["NumSINaOne"], M["NumSINsixOne"] = W("SIN", 100, "A1"), W("SIN", 100, "A1k6")
M["NumSINdlOne"], M["NumSINgsOne"] = R("SIN", 100, "DL1"), R("SIN", 100, "GS")
M["NumSINdlTwo"], M["NumSINgsTwo"], M["NumSINaTwo"] = R("SIN", 300, "DL1"), R("SIN", 300, "GS"), W("SIN", 300, "A1")
pair = ["A1.WildBoot", "A2.WildBoot", "Ad.WildBoot", "AQ", "AVR", "DL1", "GS"]
v = [R(n, T, c) for n in ("NLMA-X", "BIL-X") for T in Ts for c in pair]
M["NumXpairMin"], M["NumXpairMax"] = np.nanmin(v), np.nanmax(v)
M["NumNXr"], M["NumBXr"] = W("NLMA-X", T2_, "R2"), W("BIL-X", T2_, "R2")
M["NumNXtx"], M["NumBXtx"] = W("NLMA-X", T2_, "T2x"), W("BIL-X", T2_, "T2x")
M["NumNXt"], M["NumBXt"] = W("NLMA-X", T2_, "T2"), W("BIL-X", T2_, "T2")
M["NumNXdl"], M["NumBXdl"] = R("NLMA-X", T2_, "DL2"), R("BIL-X", T2_, "DL2")
M["NumLOGaq"] = np.nanmean([R("LOGISTIC", T, c) for T in Ts for c in ("AQ", "AVR")])
onelag = ["AR", "TAR", "EXP", "BIL-I", "BIL-II", "ARCH-M", "NLMA", "NLMA-SQ", "SIN"]
cost = {n: W(n, T2_, "A1") - W(n, T2_, "Ad") for n in onelag}
M["NumLagCostMax"] = max(cost.values())
M["NumRdTAR"], M["NumTARaTwo"] = W("TAR", T2_, "Rd"), W("TAR", T2_, "A1")
M["NumKARthree"], M["NumKARsix"] = W("AR", T2_, "A1"), W("AR", T2_, "A1k6")
M["NumKBILthree"], M["NumKBILsix"] = W("BIL-I", T2_, "A1"), W("BIL-I", T2_, "A1k6")
M["NumQNXthree"], M["NumQNXsix"] = W("NLMA-X", T2_, "R2"), W("NLMA-X", T2_, "R2q6")

# ---- additional numbers used in the prose
for T, tag in ((100, "One"), (300, "Two"), (1000, "Three")):
    M[f"NumWbigIID{tag}"] = R("IID-N", T, "T2.HC3")
v = [R(n, T, f"{d}.F") for n in ("IID-N", "IID-t3") for T in Ts for d in ("A1", "Ad", "T2")]
M["NumFiidMin"], M["NumFiidMax"] = np.nanmin(v), np.nanmax(v)
M["NumAQmaxThree"] = np.nanmax([R(n, 1000, "AQ") for n in NULLS])
M["NumTARaOne"], M["NumTARgsOne"], M["NumTARdlOne"] = W("TAR", 100, "A1"), R("TAR", 100, "GS"), R("TAR", 100, "DL1")
M["NumEXPaOne"], M["NumEXPgsOne"], M["NumEXPdlOne"] = W("EXP", 100, "A1"), R("EXP", 100, "GS"), R("EXP", 100, "DL1")
M["NumNLMAaOne"], M["NumNLMAgsOne"] = W("NLMA", 100, "A1"), R("NLMA", 100, "GS")
M["NumNLMAaThree"], M["NumNLMAgsThree"] = W("NLMA", 1000, "A1"), R("NLMA", 1000, "GS")
M["NumBILaOne"], M["NumBILgsOne"] = W("BIL-I", 100, "A1"), R("BIL-I", 100, "GS")
for nm, tag in (("NLMA-X", "NX"), ("BIL-X", "BX")):
    v = [R(nm, T, c) for T in Ts for c in pair]
    M[f"Num{tag}pairMin"], M[f"Num{tag}pairMax"] = np.nanmin(v), np.nanmax(v)
    M[f"Num{tag}dlThree"] = R(nm, 1000, "DL2")
    M[f"Num{tag}rOne"], M[f"Num{tag}dlOne"] = W(nm, 100, "R2"), R(nm, 100, "DL2")
M["NumLOGrdMin"] = min(W("LOGISTIC", T, "Rd") for T in (300, 1000))
v = [R("LOGISTIC", T, c) for T in Ts for c in ("AQ", "AVR")]
M["NumLOGacMin"], M["NumLOGacMax"] = np.nanmin(v), np.nanmax(v)
M["NumRawNLMA"], M["NumRankNLMA"] = W("NLMA", 1000, "P1"), W("NLMA", 1000, "A1")
M["NumRawSIN"], M["NumRankSIN"] = W("SIN", 300, "P1"), W("SIN", 300, "A1")
M["NumRawBIL"], M["NumRankBIL"] = W("BIL-I", 300, "P1"), W("BIL-I", 300, "A1")
M["NumQARthree"], M["NumQARsix"] = W("AR", 300, "R2"), W("AR", 300, "R2q6")
M["NumQSINthree"], M["NumQSINsix"] = W("SIN", 300, "R2"), W("SIN", 300, "R2q6")
M["NumQBXthree"], M["NumQBXsix"] = W("BIL-X", 300, "R2"), W("BIL-X", 300, "R2q6")
M["NumSINtTwo"] = W("SIN", 300, "T2")
kdrop = {n: W(n, T2_, "A1") - W(n, T2_, "A1k6") for n in ["AR", "EXP", "BIL-I", "BIL-II", "ARCH-M", "NLMA"]}
kdrop1 = {n: W(n, 100, "A1") - W(n, 100, "A1k6") for n in ["AR", "TAR", "EXP", "BIL-I", "BIL-II", "ARCH-M", "NLMA", "NLMA-SQ"]}
M["NumKdropMax"] = max(max(kdrop.values()), max(kdrop1.values()))

# ---- bootstrap score version of the one-lag additive test (results/boot merged by load())
def Sc(nm, T):
    return R(nm, T, "A1.WildBootLM")
M["NumNLMAsOne"], M["NumNLMAsTwo"], M["NumNLMAsThree"] = Sc("NLMA", 100), Sc("NLMA", 300), Sc("NLMA", 1000)
allalts = ["AR", "NDAR", "TAR", "EXP", "BIL-I", "BIL-II", "ARCH-M", "NLMA-SQ", "SIN", "NLMA-X", "BIL-X", "LOGISTIC"]
dif = {(n, T): Sc(n, T) - W(n, T, "A1") for n in allalts for T in Ts}
M["NumSFmaxDiff"] = np.nanmax(np.abs(list(dif.values())))
v = [Sc(n, T) for n in NULLS for T in Ts]
M["NumSsizeMin"], M["NumSsizeMax"] = np.nanmin(v), np.nanmax(v)
M["NumARs"], M["NumEXPsOne"], M["NumARsOne"] = Sc("AR", 300), Sc("EXP", 100), Sc("AR", 100)

# ---- local MC
p = os.path.join(RES, "local_mc.json")
if os.path.exists(p):
    mc = json.load(open(p))
    M["NumLocGSlin"], M["NumLocDLlin"] = 100 * mc["linear"]["3"]["GS"], 100 * mc["linear"]["3"]["DL1"]
    M["NumLocGSquad"], M["NumLocDLquad"], M["NumLocAquad"] = (100 * mc["quadratic"]["3"][k] for k in ("GS", "DL1", "A1"))

# wild bootstrap size: are the extremes compatible with sampling error alone?
zs = []
for n in NULLS:
    for T in Ts:
        nrep = res[(n, T)]["A1.WildBoot"].size
        for d in OURS:
            zs.append((W(n, T, d) / 100 - 0.05) / np.sqrt(0.05 * 0.95 / nrep))
zs = np.array(zs)
S = {"NumWBzMean": f"{zs.mean():.2f}", "NumWBzSd": f"{zs.std(ddof=1):.2f}",
     "NumWBzShare": f"{100 * np.mean(np.abs(zs) > 2):.0f}", "NumWBzCells": f"{zs.size}"}

lines = [f"\\newcommand{{\\{k}}}{{{v:.1f}}}" for k, v in M.items() if np.isfinite(v) and k.isalpha()]
lines += [f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in S.items()]
open(os.path.join(HERE, "..", "paper", "numbers_text.tex"), "w").write("\n".join(lines) + "\n")
for k, v in M.items():
    print(f"{k:18s} {v:6.1f}")
print(S)

# ---- checks of the qualitative statements made in the text
print("\nCHECKS")
print("A1 score minus A1 F (largest |difference| by T):", {T: (max(((n, round(dif[(n, T)], 1)) for n in allalts), key=lambda x: abs(x[1]) if np.isfinite(x[1]) else -1)) for T in Ts})
for T in Ts:
    print(f"T={T}: A1 score minus GS:", {n: round(Sc(n, T) - R(n, T, 'GS'), 1) for n in onelag + ['NDAR'] if (n, T) in res})
print("k=6 cost (A1 - A1k6): T=300", {k: round(v, 1) for k, v in kdrop.items()}, " T=100", {k: round(v, 1) for k, v in kdrop1.items()})
print(f"WB size z-scores over {zs.size} cells: min {zs.min():.2f} max {zs.max():.2f} mean {zs.mean():.2f} sd {zs.std():.2f}; |z|>2: {np.mean(np.abs(zs) > 2):.3f}")
for c in ("AQ", "AVR", "DL1", "DL2", "GS"):
    z = np.array([(R(n, T, c) / 100 - 0.05) / np.sqrt(0.05 * 0.95 / res[(n, T)][c].size) for n in NULLS for T in Ts])
    print(f"   {c}: mean z {z.mean():+.2f}, min {z.min():+.2f}, max {z.max():+.2f}")
for st in ("F", "HC3", "LM"):
    for d in ("A1", "Ad", "T2"):
        v = np.array([[R(n, T, f"{d}.{st}") for T in Ts] for n in NULLS])
        print(f"   {d}.{st}: " + " | ".join(f"{n}: " + "/".join(f"{x:.1f}" for x in row) for n, row in zip(NULLS, v)))
print("R2 q=3 vs q=6 (T=100/300/1000):", {n: [(round(W(n, T, 'R2'), 1), round(W(n, T, 'R2q6'), 1)) for T in Ts] for n in onelag + ['NLMA-X', 'BIL-X']})
print("lag cost by DGP (A1 - Ad, T=300):", {k: round(v, 1) for k, v in cost.items()})
for T in Ts:
    worst = {n: min(OURS, key=lambda d: W(n, T, d)) for n in onelag if (n, T) in res}
    print(f"T={T}: weakest regression test per one-lag alternative:", worst)
for T in Ts:
    print(f"T={T}: A1 minus GS:", {n: round(W(n, T, 'A1') - R(n, T, 'GS'), 1) for n in onelag + ['NDAR'] if (n, T) in res})
    print(f"T={T}: A1 minus DL1:", {n: round(W(n, T, 'A1') - R(n, T, 'DL1'), 1) for n in onelag if (n, T) in res})
    print(f"T={T}: LOGISTIC:", {c: round(R('LOGISTIC', T, c), 1) for c in cols if ('LOGISTIC', T) in res})
    print(f"T={T}: interactions R2 / T2x / T2 / DL2:", {n: [round(W(n, T, 'R2'), 1), round(W(n, T, 'T2x'), 1), round(W(n, T, 'T2'), 1), round(R(n, T, 'DL2'), 1)] for n in ('NLMA-X', 'BIL-X') if (n, T) in res})
