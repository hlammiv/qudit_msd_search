#!/usr/bin/env python3
"""Fig. 1: overhead exponent gamma against block length n, earlier codes versus this work.
Run: python3 paper_scripts/make_fig1.py   (FIGDIR=<dir> sets the output dir; PAPER_AUX=<main.aux> fills legend reference numbers)"""
import json, itertools, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import os
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get("FIGDIR", HERE)  # where figures are written
from matplotlib.patches import Polygon

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 8,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.direction": "in", "ytick.direction": "in", "legend.frameon": False})
PURPLE = "#7b3fa0"
BLUE, ORANGE, GREY, INK, RED, GREEN = "#1f5fa8", "#d9772b", "#8c8c8c", "#222222", "#b8302f", "#2e8b57"

# ------------------------------------------------------------------ data (p, n, gamma)
lit_an = [(3, 1852445880782154, .990), (5, 152186472515, .980), (7, 96448935471, .990), (11, 18874416, .964),
          (13, 60848853, .975), (17, 77540, .946), (19, 121470, .967), (23, 17, .948), (7, 2331, 1.595)]
lit_se = [(3, 206, 1.239), (3, 215, 1.266), (3, 200, 1.399), (3, 230, 1.603), (5, 519, 0.987)]
lit_kt = [(41, 35, .984), (97, 83, .657)]                                   # Krishna-Tillich explicit punctured RS
lit_qt = [(20, 1.515), (32, 1.300), (62, 1.147), (122, 1.073), (206, 1.043), (302, 1.029), (602, 1.014), (998, 1.009)]  # Prakash-Saha [[6m+2,3m-2,2]]_3
lit_k1b = [(11, 10, 1.661), (17, 16, 1.547), (19, 18, 1.613), (23, 22, 1.486), (29, 28, 1.447), (31, 30, 1.477), (37, 36, 1.442),
           (41, 40, 1.398), (43, 42, 1.416), (47, 46, 1.381), (53, 52, 1.367), (13, 13, 1.594), (19, 19, 1.513), (31, 31, 1.432),
           (37, 37, 1.408), (43, 43, 1.389)]                                 # k = 1 RS (Campbell) and cyclic (Prakash) at p >= 11
lit_nd = [(17, 17, .948), (19, 19, .909), (19, 19, .968), (13, 13, 1.073), (17, 17, 1.078), (11, 11, 1.183)]  # non-diagonal logical form
lit_k1 = [(7, 7, 1.771), (7, 20, 2.16), (5, 16, 2.000), (3, 37, 2.242)]
qubit = (1715, 0.998)
ours_p7 = [(592, .885), (596, .909), (606, .974), (1745, .957), (1746, .959), (1756, .982)]
ours_m2 = [(17, 237, .847), (19, 296, .846), (23, 424, .779), (29, 666, .746), (31, 766, .703)]
ours_rs = [(23, 18, .924), (29, 22, .826), (31, 25, .887), (37, 29, .800), (41, 31, .703), (43, 34, .742),
           (47, 36, .662), (53, 40, .627), (59, 45, .600), (61, 47, .622), (67, 51, .596), (71, 53, .555),
           (73, 56, .573), (79, 60, .553), (83, 62, .521), (89, 67, .507), (97, 73, .506)]
ours_ls = [(11, 13332, .751), (13, 26287, .760), (17, 78455, .649), (19, 123284, .670), (23, 267467, .624),
           (29, 682660, .610), (31, 893420, .615)]
ours_small = [(11, 100, 1.126), (13, 145, 1.118)]
def off_y(g):
    """Label offset (points): below a point just under gamma = 1, so the dashed line never crosses it."""
    return -9.5 if 0.88 < g < 1.0 else 4.5
import re, os
AUX = os.environ.get("PAPER_AUX", os.path.join(OUT, "..", "main.aux"))
REF = dict(re.findall(r"\\bibcite\{([^}]+)\}\{\{(\d+)\}", open(AUX).read())) if os.path.exists(AUX) else {}
def cite(*keys):
    """Reference numbers as printed in the paper (read from main.aux; rebuild the paper, rerun this script, rebuild again)."""
    return " [" + ",".join(REF.get(k, "?") for k in keys) + "]"
BOX = dict(boxstyle="square,pad=0.08", fc="white", ec="none")
XMAX, YMIN, YMAX = 2e8, 0.45, 1.70

fig = plt.figure(figsize=(7.0, 2.8))
ax = fig.add_axes([0.065, 0.135, 0.925, 0.845])
ax.set_xscale("log"); ax.set_xlim(8, XMAX); ax.set_ylim(YMIN, YMAX)
ax.axvspan(8, 2000, ymin=0, ymax=(1 - YMIN) / (YMAX - YMIN), color=BLUE, alpha=0.07, lw=0)
ax.text(2000 / 1.15, YMIN + 0.015, "factory size", color=BLUE, fontsize=6.5, ha="right", va="bottom")
ax.axhline(1, color=INK, lw=0.5, ls=(0, (4, 2)), zorder=0)
L = lambda xs: ([x[-2] for x in xs], [x[-1] for x in xs])

# earlier work
ax.plot(*L([x for x in lit_an if x[1] < XMAX]), "o", ms=4.2, mfc="white", mec=ORANGE, mew=0.9, label="Saha--Prakash, analytic RM" + cite("saha2025"), zorder=4)
ax.plot(*L(lit_se), "s", ms=4.0, mfc="white", mec=ORANGE, mew=0.9, label="Saha--Prakash, searched RM" + cite("saha2025"))
ax.plot(*L(lit_kt), "v", ms=4.2, mfc="white", mec=ORANGE, mew=0.9, label="Krishna--Tillich, punctured RS" + cite("krishna2019"))
ax.plot(*L(lit_qt), ":", color=ORANGE, lw=0.9, label="Prakash--Saha, $p=3$, $d=2$" + cite("prakash2025"))
ax.plot(*L(lit_k1b[:11]), "^", ms=3.4, mfc="white", mec=GREY, mew=0.7, label="Campbell, $k=1$ RS" + cite("campbell2014"))
ax.plot(*L(lit_k1b[11:]), "<", ms=3.4, mfc="white", mec=GREY, mew=0.7, label="Prakash, $k=1$ cyclic" + cite("prakash2026a"))
ax.plot(*L(lit_nd), "x", ms=3.6, color=GREY, mew=0.8, label="Prakash, non-diagonal RS" + cite("prakash2026c"))
ax.plot(*qubit, "*", ms=7, mfc="white", mec=INK, mew=0.7, label="Jain et al., qubit" + cite("jain2026"))
for p, n, g in lit_an + [x for x in lit_se if x[1] in (206, 519)] + lit_kt:
    if n < XMAX: ax.annotate(f"{p}", (n, g), xytext=(7, -1) if n == 206 else ((-6, 0) if n == 17 else (0, off_y(g))), textcoords="offset points", fontsize=6, color=ORANGE,
                             ha="left" if n == 206 else ("right" if n == 17 else "center"), va="center" if n in (206, 17) else "baseline", zorder=6)
off = sorted([x for x in lit_an if x[1] >= XMAX])
ax.annotate("", xy=(XMAX, 1.08), xytext=(XMAX / 8, 1.08), arrowprops=dict(arrowstyle="->", color=ORANGE, lw=0.8))
ax.text(XMAX / 9, 1.08, "$p=3,5,7$: $n\\sim10^{11}$--$10^{15}$", fontsize=5.8, color=ORANGE, ha="right", va="center")
# k = 1 codes at p <= 7 (gamma 1.8-2.2) lie above the plotted range; see caption

# this work: families joined by thin lines, labelled once
ax.plot(*L(ours_rs), "v", ms=3.6, color=BLUE, alpha=0.7, mec="none", label="This work, punctured RS")
RS_LABEL = True
ax.plot(*L(ours_m2), "s", ms=3.6, color=BLUE, mec="none", label="This work, punctured RM")
M2_LABEL = True
ax.plot(*L(ours_ls), "h", ms=5.0, color=PURPLE, mec="none", label="This work, level-set RM")
for p, n, g in ours_ls:
    ax.annotate(f"{p}", (n, g), xytext=(-4 if p == 29 else (4 if p == 31 else 0), -8.5), textcoords="offset points",
                fontsize=6, color=PURPLE, ha="center", zorder=6)
ax.plot(*L(ours_small), "s", ms=3.6, mfc="none", mec=BLUE, mew=0.8)
ax.text(120, 1.165, "$p=11,13$", fontsize=6, color=BLUE, ha="center", zorder=6)
ax.plot(*L(ours_p7), "o", ms=4.8, mfc=RED, mec="white", mew=0.5, label="This work, exponent-weighted RM ($p=7$)", zorder=5)
def along(pts, text, shift, color, **kw):
    """Write text parallel to the least-squares trend of pts (log n, gamma), shifted by `shift` points normal to it."""
    fig.canvas.draw()
    xy = ax.transData.transform([(n, g) for n, g in pts]); A = np.polyfit(xy[:, 0], xy[:, 1], 1)[0]
    ang = np.degrees(np.arctan(A)); c = xy.mean(0); nrm = np.array([-np.sin(np.radians(ang)), np.cos(np.radians(ang))])
    x, y = ax.transData.inverted().transform(c + shift * nrm * fig.dpi / 72)
    ax.text(x, y, text, rotation=ang, rotation_mode="anchor", ha="center", va="center", fontsize=6, color=color, **kw)
along([(n, g) for _, n, g in ours_rs], "$p=23\\to97$", -9, BLUE)
along([(n, g) for _, n, g in ours_m2], "$p=17$--$31$", -13, BLUE)
ax.text(700, 0.885, "paired caps\n$[[592,94,8]]_7$", fontsize=6.3, color=RED, ha="left", va="top", linespacing=1.1)
ax.text(2200, 0.975, "sphere\n$[[1745,271,7]]_7$", fontsize=6.3, color=RED, ha="left", va="top", linespacing=1.1)
ax.set_xlabel("block length $n$"); ax.set_ylabel(r"$\gamma=\ln(n/k)/\ln d$")
ax.legend(loc="upper right", fontsize=6.5, handletextpad=0.3, labelspacing=0.25, ncol=2, columnspacing=1.0,
          bbox_to_anchor=(1.0, 0.99))

fig.savefig(os.path.join(OUT, "fig1.pdf")); fig.savefig(os.path.join(OUT, "fig1_preview.png"), dpi=220)
