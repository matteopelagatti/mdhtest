"""
Figures of the paper.

  fig_local_power.pdf   asymptotic local power (theory), 4 directions
  fig_local_mc.pdf      finite-sample check of the local power formula
  fig_fsize.pdf         limit law of the F statistic under conditional heteroskedasticity

Colours follow a validated colour-blind-safe categorical palette, in fixed
order; every series also has its own line style or marker, so the figures
remain readable in grey scale.
"""
from __future__ import annotations

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "paper", "figures")
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 9,
    "axes.titlesize": 9.5, "axes.labelsize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "grid.color": "#d9d8d2", "grid.linewidth": 0.5, "lines.linewidth": 1.5,
    "pdf.fonttype": 42,
})
INK2 = "#52514e"
# series -> (label, colour, linestyle, marker)
STYLE = {
    "oracle": ("known direction (envelope)", "#9b9a94", (0, (1, 1)), None),
    "A1k3": (r"A, 1 lag, $k=3$", "#2a78d6", "-", None),
    "A1k6": (r"A, 1 lag, $k=6$", "#eb6834", (0, (5, 1.5)), None),
    "T2": (r"T, 2 lags ($d=21$)", "#1baf7a", "-", "o"),
    "R2q3": (r"R, 2 lags, $q=3$ ($d=9$)", "#e87ba4", (0, (3, 1, 1, 1)), "s"),
    "linear": ("autocorrelation, 1 lag", "#008300", (0, (1, 1.2)), "^"),
    "DL1": (r"DL, 1 lag", "#4a3aa7", (0, (6, 2)), "D"),
    "DL2": (r"DL, 2 lags", "#e34948", (0, (2, 2)), "v"),
}
ORDER = ["oracle", "A1k3", "A1k6", "T2", "R2q3", "linear", "DL1", "DL2"]


def fig_local_power():
    th = json.load(open(os.path.join(RES, "local_power_theory.json")))
    c = np.array(th["cgrid"])
    panels = [("linear", r"(a) linear: $g_t=\xi_{t-1}$"),
              ("quadratic", r"(b) quadratic: $g_t\propto\xi_{t-1}^2-1$"),
              ("cos4", r"(c) oscillating: $g_t\propto\cos(4\pi U_{t-1})$"),
              ("product", r"(d) interaction: $g_t=\xi_{t-1}\xi_{t-2}$")]
    fig, axes = plt.subplots(2, 2, figsize=(6.6, 5.4), sharex=True, sharey=True)
    handles = {}
    for ax, (key, title) in zip(axes.ravel(), panels):
        cv = th["curves"][key]
        cv = {**cv, "R2q3": cv["R2q3"]}
        for s in ORDER:
            lab, col, ls, mk = STYLE[s]
            (h,) = ax.plot(c, cv[s], color=col, linestyle=ls, marker=mk, markevery=(2 + ORDER.index(s) % 3, 4),
                           markersize=3.2, markerfacecolor="white", markeredgewidth=0.9,
                           linewidth=1.1 if s == "oracle" else 1.5, zorder=3 if s != "oracle" else 2)
            handles[s] = h
        ax.axhline(0.05, color="#c9c8c2", linewidth=0.6, zorder=1)
        ax.set_title(title, loc="left", color="#0b0b0b")
        ax.set_ylim(0, 1.02)
        ax.set_xlim(0, 6)
        ax.grid(True, axis="y")
        ax.tick_params(colors=INK2)
    for ax in axes[1]:
        ax.set_xlabel(r"drift $c$")
    for ax in axes[:, 0]:
        ax.set_ylabel("asymptotic power")
    fig.legend([handles[s] for s in ORDER], [STYLE[s][0] for s in ORDER], loc="lower center",
               ncol=4, frameon=False, handlelength=3.2, columnspacing=1.4, bbox_to_anchor=(0.5, -0.005))
    fig.tight_layout(rect=(0, 0.085, 1, 1))
    fig.savefig(os.path.join(FIG, "fig_local_power.pdf"))
    fig.savefig(os.path.join(FIG, "fig_local_power.png"), dpi=170)
    plt.close(fig)


def fig_local_mc():
    path = os.path.join(RES, "local_mc.json")
    if not os.path.exists(path):
        return
    th = json.load(open(os.path.join(RES, "local_power_theory.json")))
    mc = json.load(open(path))
    c = np.array(th["cgrid"])
    panels = [("linear", r"(a) linear"), ("quadratic", r"(b) quadratic"),
              ("cos4", r"(c) oscillating"), ("product", r"(d) interaction")]
    # theory key -> simulation key
    pairs = [("A1k3", "A1"), ("A1k6", "A1k6"), ("T2", "T2"), ("R2q3", "R2"), ("DL1", "DL1"), ("DL2", "DL2")]
    fig, axes = plt.subplots(2, 2, figsize=(6.6, 5.4), sharex=True, sharey=True)
    handles = {}
    for ax, (key, title) in zip(axes.ravel(), panels):
        cv = th["curves"][key]
        for tk, sk in pairs:
            lab, col, ls, mk = STYLE[tk]
            (h,) = ax.plot(c, cv[tk], color=col, linestyle=ls, linewidth=1.3, zorder=2)
            cs = sorted(float(x) for x in mc[key])
            ys = [mc[key][f"{x:g}"][sk] for x in cs]
            ax.plot(cs, ys, linestyle="none", marker=mk or "o", color=col, markersize=4.6,
                    markerfacecolor="white", markeredgewidth=1.1, zorder=4)
            handles[tk] = matplotlib.lines.Line2D([], [], color=col, linestyle=ls, marker=mk or "o",
                                                  markersize=4.2, markerfacecolor="white", markeredgewidth=1.0)
        ax.axhline(0.05, color="#c9c8c2", linewidth=0.6, zorder=1)
        ax.set_title(title, loc="left")
        ax.set_ylim(0, 1.02)
        ax.set_xlim(0, 6)
        ax.grid(True, axis="y")
        ax.tick_params(colors=INK2)
    for ax in axes[1]:
        ax.set_xlabel(r"drift $c$")
    for ax in axes[:, 0]:
        ax.set_ylabel("power")
    fig.legend([handles[t] for t, _ in pairs], [STYLE[t][0] for t, _ in pairs], loc="lower center",
               ncol=3, frameon=False, handlelength=3.2, columnspacing=1.4, bbox_to_anchor=(0.5, -0.005))
    fig.tight_layout(rect=(0, 0.085, 1, 1))
    fig.savefig(os.path.join(FIG, "fig_local_mc.pdf"))
    fig.savefig(os.path.join(FIG, "fig_local_mc.png"), dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    which = sys.argv[1:] or ["local_power", "local_mc"]
    if "local_power" in which:
        fig_local_power()
    if "local_mc" in which:
        fig_local_mc()
    print("figures written to", FIG)
