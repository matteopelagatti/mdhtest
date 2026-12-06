"""Write tab_rho2.tex and numbers_theory.tex from results/local_power_theory.json."""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
th = json.load(open(os.path.join(HERE, "..", "results", "local_power_theory.json")))
paper = os.path.join(HERE, "..", "paper")
dirs = ["linear", "sign", "quadratic", "cos2", "cos4", "product", "signprod"]
head = [r"$\xi_{t-1}$", r"$\mathrm{sign}(\xi_{t-1})$", r"$\xi_{t-1}^2$", r"$\cos(2\pi U_{t-1})$",
        r"$\cos(4\pi U_{t-1})$", r"$\xi_{t-1}\xi_{t-2}$", r"$\mathrm{sign}(\xi_{t-1}\xi_{t-2})$"]
rows = [("A1k3", "A, lag 1, $k=3$"), ("A1k6", "A, lag 1, $k=6$"), ("A2k3", "A, lags 1--2, $k=3$"),
        ("T2", "T, lags 1--2, $k=3$"), ("T2x", r"T$^\times$, lags 1--2, $k=3$")]
L = [r"\begin{table}[t]\centering\footnotesize", r"\setlength{\tabcolsep}{4.5pt}",
     r"\caption{Approximation efficiency $\rho^2$ of Corollary~\ref{cor:projection} under an "
     r"i.i.d.\ $N(0,1)$ null: the share of the non-centrality of the oracle test that is retained "
     r"by each design, for seven directions $g_t$ of departure (centred and scaled). $d$ is the "
     r"number of restrictions under $H_0^{(\mu)}$. For the random-projection designs the entry is "
     r"the average over directions $\beta_j\sim N(0,I_2)$. The last row refers to tests based on "
     r"the first autocorrelation.}",
     r"\label{tab:rho2}", r"\begin{tabular}{@{}lr" + "r" * len(dirs) + "@{}}", r"\toprule",
     r" & & \multicolumn{5}{c}{one lag} & \multicolumn{2}{c}{interaction}\\",
     r"\cmidrule(lr){3-7}\cmidrule(l){8-9}",
     "Design & $d$ & " + " & ".join(head) + r"\\", r"\midrule"]
for key, lab in rows:
    L.append(f"{lab} & {th['dims'][key]} & " + " & ".join(f"{th['rho2'][key + '|' + g]:.2f}" for g in dirs) + r"\\")
for q in (3, 6):
    r = th["rho2_R"][str(q)]
    L.append(f"R, lags 1--2, $q={q}$ & {3 * q} & " + " & ".join(f"{r[g]['mean']:.2f}" for g in dirs) + r"\\")
L.append(r"\addlinespace[2pt]")
L.append("Autocorrelation, lag 1 & 1 & " + " & ".join(f"{th['rho2_linear'][g]:.2f}" for g in dirs) + r"\\")
L += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
open(os.path.join(paper, "tab_rho2.tex"), "w").write("\n".join(L) + "\n")

c = th["cgrid"]
def at(g, s, cc):
    return th["curves"][g][s][c.index(cc)]
M = {
    "RHOlin": th["rho2"]["A1k3|linear"], "RHOsign": th["rho2"]["A1k3|sign"],
    "RHOquad": th["rho2"]["A1k3|quadratic"], "RHOcostwo": th["rho2"]["A1k3|cos2"],
    "RHOcosfour": th["rho2"]["A1k3|cos4"], "RHOtprod": th["rho2"]["T2|product"],
    "RHOrprod": th["rho2_R"]["3"]["product"]["mean"],
    "RHOrprodLo": th["rho2_R"]["3"]["product"]["q10"], "RHOrprodHi": th["rho2_R"]["3"]["product"]["q90"],
    "PWoracle": at("linear", "oracle", 3.0), "PWdllin": at("linear", "DL1", 3.0),
    "PWalin": at("linear", "A1k3", 3.0), "PWaquad": at("quadratic", "A1k3", 3.0),
    "PWdlquad": at("quadratic", "DL1", 3.0), "PWacosfour": at("cos4", "A1k3", 3.0),
    "PWdlcosfour": at("cos4", "DL1", 3.0), "PWasixcosfour": at("cos4", "A1k6", 3.0),
    "PWtprod": at("product", "T2", 4.0), "PWtxprod": at("product", "T2x", 4.0),
    "PWrprod": at("product", "R2q3", 4.0), "PWdltwoprod": at("product", "DL2", 4.0),
    "PWoraclefour": at("product", "oracle", 4.0),
}
open(os.path.join(paper, "numbers_theory.tex"), "w").write(
    "\n".join(f"\\newcommand{{\\{k}}}{{{v:.2f}}}" for k, v in M.items()) + "\n")
for k, v in M.items():
    print(f"{k:14s} {v:.3f}")
