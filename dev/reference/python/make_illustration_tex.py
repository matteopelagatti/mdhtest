"""LaTeX table of the illustration (results/illustration.json, results/illustration_boot.json)."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(HERE, "..", "results", "illustration.json")))
rb = json.load(open(os.path.join(HERE, "..", "results", "illustration_boot.json")))


def f(p):
    return "$<$0.001" if p < 0.0005 else f"{p:.3f}"


L = [r"\begin{table}[t]\centering\footnotesize", r"\setlength{\tabcolsep}{4.2pt}",
     r"\caption{Daily log returns of four European stock indices, 1991--1998 ($T=1859$): first-order "
     r"autocorrelation of the returns and of their squares, and $p$-values of tests of $H_0^{(\mu)}$. "
     r"Regression tests with $k=3$, with the bootstrap of the $F$ statistic (first line) and of the robust "
     r"score statistic (second line): additive with lag 1 (A$_1$), with lags 1--5 (A$_5$) and with the "
     r"default nine lags (A$_{\mathrm d}$); pairwise products of lags 1--2 (T$_2$); random projections of "
     r"lags 1--2 with $q=3$ (R$_2$), for which the median $p$-value over 99 draws of the directions is "
     r"reported. $B=9999$ bootstrap draws for the regression tests ($1999$ for R$_2$), $B\ge999$ for the other tests.}",
     r"\label{tab:illustration}",
     r"\begin{tabular}{@{}lrrlrrrrrrrrrr@{}}", r"\toprule",
     r" & & & \multicolumn{6}{c}{Regression tests} & \multicolumn{5}{c}{Competing tests}\\",
     r"\cmidrule(lr){4-9}\cmidrule(l){10-14}",
     r"Index & $\widehat\rho_1$ & $\widehat\rho_1(Y^2)$ & & A$_1$ & A$_5$ & A$_{\mathrm d}$ & T$_2$ & R$_2$ & "
     r"AQ & AVR & DL$_1$ & DL$_2$ & GS\\", r"\midrule"]
for nm, v in r.items():
    b = rb[nm]
    L.append(f"{nm} & {v['acf1']:.3f} & {v['acf1_sq']:.3f} & $F$ & {f(v['A1']['WildBoot'])} & {f(v['A5']['WildBoot'])} & "
             f"{f(v['Ad']['WildBoot'])} & {f(v['T2']['WildBoot'])} & {f(v['R2']['median'])} & "
             f"{f(v['AQ'])} & {f(v['AVR'])} & {f(v['DL1'])} & {f(v['DL2'])} & {f(v['GS'])}" + r"\\")
    L.append(f" & & & LM & {f(b['A1']['WildBootLM'])} & {f(b['A5']['WildBootLM'])} & {f(b['Ad']['WildBootLM'])} & "
             f"{f(b['T2']['WildBootLM'])} & {f(b['R2']['WildBootLM']['median'])} & & & & & " + r"\\")
    L.append(r"\addlinespace[2pt]")
L = L[:-1] + [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
open(os.path.join(HERE, "..", "paper", "tab_illustration.tex"), "w").write("\n".join(L) + "\n")
print("\n".join(L[-14:]))
