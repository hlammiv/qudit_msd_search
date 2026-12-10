#!/usr/bin/env python3
"""Fig. 2: proved raw magic states per output vs target error at p = 7 (data: fig2_data.json from make_fig2_data.py).
Run: python3 paper_scripts/make_fig2.py   (FIGDIR=<dir> sets the output dir)"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import os
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get("FIGDIR", HERE)  # where figures are written
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 8, "axes.linewidth": 0.6,
                     "xtick.direction": "in", "ytick.direction": "in", "legend.frameon": False})
ORANGE, BLUE, RED, INK = "#d9772b", "#1f5fa8", "#b8302f", "#222222"
D = json.load(open(os.path.join(HERE, "fig2_data.json")))
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.4), sharey=True)
fig.subplots_adjust(left=0.075, right=0.99, bottom=0.17, top=0.97, wspace=0.06)
for ax, (eps0, lab) in zip(axs, (("0.01", r"$\epsilon_0=10^{-2}$"), ("0.001", r"$\epsilon_0=10^{-3}$"))):
    rows = D[eps0]; t = np.array([-np.log10(r["target"]) for r in rows])
    for key, col, ls, name in (("known", ORANGE, "-", "known $p=7$ codes"),
                               ("sphere", BLUE, "--", r"$+\,[[1746,270,7]]_7$"),
                               ("paired", RED, "-", r"$+\,[[592,94,8]]_7$")):
        y = np.array([r[key] if r[key] else np.nan for r in rows])
        ax.step(t, y, where="post", color=col, ls=ls, lw=1.1, label=name)
    ax.set_yscale("log"); ax.set_xlabel(r"target $-\log_{10}\epsilon_{\rm out}$")
    ax.text(0.04, 0.94, lab, transform=ax.transAxes, va="top")
axs[0].set_ylabel("raw magic states per output"); axs[0].legend(loc="lower right", fontsize=7)
fig.savefig(os.path.join(OUT, "fig2.pdf")); fig.savefig(os.path.join(OUT, "fig2_preview.png"), dpi=220)
