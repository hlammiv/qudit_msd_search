"""Concept figure (Fig. 1), in the panel style of kwiky_chiral/topic4/paper_stage/make_concept.py: tinted rounded panels,
labels colored like the data they refer to, one data panel on the right, coordinates in inches.
(a) cultivation on the signed color code; (b) escape: graft into a surface-code patch, gap cut, correlated decoder;
(c) one [[7,1,3]] round on 8 logical patches plus one T-state store; (d) qudits against target output error
(data: plot_figures.staged_cached, the final model of MEAS_DISTILL 5l).
Schematic except panel (d); every number printed is one of MEAS_DISTILL 5k.
    python3 paper/scripts/plot_concept.py        (CONCEPT_DEBUG=1 lists overlapping labels)"""
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle

sys.path.insert(0, str(Path(__file__).parent))
from paper_figure_style import AMBER, BLACK, BLUE, GREEN, ORANGE, PAGE_W, PURPLE, SKY, apply_paper_style  # noqa: E402
import plot_figures as PF  # noqa: E402

apply_paper_style()
INK = BLACK                                   # Okabe-Ito colors only; tints are the same colors at low alpha
W, H = PAGE_W, 2.75
FS, FM, FL = 7.0, 7.5, 8.5
fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")


def box(x0, y0, x1, y1, color, alpha=0.08):
    ax.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0, boxstyle="round,pad=0,rounding_size=0.07",
                                fc=color, ec="none", alpha=alpha, zorder=0))


def arrow(p0, p1, color=INK, lw=0.9, ms=7):
    ax.annotate("", xy=p1, xytext=p0, zorder=6,
                arrowprops=dict(arrowstyle="-|>", color=color, lw=lw, shrinkA=0, shrinkB=0, mutation_scale=ms))


def text(x, y, s, size=FS, color=INK, ha="center", va="center", **kw):
    return ax.text(x, y, s, fontsize=size, color=color, ha=ha, va=va, zorder=7, **kw)


TRI = (AMBER, GREEN, SKY)                    # the three color-code plaquette colors (not the decoder colors)


def color_code(x0, y0, side, n=3, alpha=0.30):
    """Triangular color-code patch: hexagonal plaquettes approximated by a triangle tiling in three colors."""
    h = side * np.sqrt(3) / 2
    s = side / n
    for i in range(n):
        for j in range(n - i):
            px = x0 + (j + 0.5 * i) * s; py = y0 + i * s * np.sqrt(3) / 2
            up = [(px, py), (px + s, py), (px + s / 2, py + s * np.sqrt(3) / 2)]
            ax.add_patch(Polygon(up, closed=True, fc=TRI[(i + 2 * j) % 3], alpha=alpha, ec="white", lw=0.6, zorder=2))
            if j < n - i - 1:
                dn = [(px + s, py), (px + s / 2, py + s * np.sqrt(3) / 2), (px + 1.5 * s, py + s * np.sqrt(3) / 2)]
                ax.add_patch(Polygon(dn, closed=True, fc=TRI[(i + 2 * j + 1) % 3], alpha=alpha, ec="white", lw=0.6, zorder=2))
    ax.add_patch(Polygon([(x0, y0), (x0 + side, y0), (x0 + side / 2, y0 + h)], closed=True, fc="none", ec=INK, lw=0.8, zorder=3))


def surface(x0, y0, side, n, color=SKY, lw=0.4):
    s = side / n
    for k in range(n + 1):
        ax.plot([x0, x0 + side], [y0 + k * s] * 2, color=color, lw=lw, zorder=1)
        ax.plot([x0 + k * s] * 2, [y0, y0 + side], color=color, lw=lw, zorder=1)
    ax.add_patch(Rectangle((x0, y0), side, side, fc="none", ec=INK, lw=0.8, zorder=3))


YH = H - 0.15

# ---------------------------------------------------------------- (a) cultivation
xa0, xa1 = 0.04, 1.62; xa = (xa0 + xa1) / 2
box(xa0, 0.04, xa1, H - 0.04, BLACK, 0.05)
text(xa0 + 0.07, YH, "(a)", FM, ha="left"); text(xa0 + 0.30, YH, "cultivation", FS, ha="left")
color_code(xa - 0.50, 1.20, 1.0)
text(xa, 2.38, r"transversal $T$-check $X S^{\rm odd}$", FS)
text(xa, 2.18, r"($T$, $T^\dagger$ on the two sublattices)", 6.2)
text(xa, 0.98, r"grow $d_1=3\to5$, 56 qudits", FS)
text(xa, 0.72, r"hook errors sampled", FS)
text(xa, 0.50, r"acceptance $0.29$ at $p=10^{-3}$", FS)
text(xa, 0.22, "scored through the escape", FS)

# ---------------------------------------------------------------- (b) escape
xb0, xb1 = 1.72, 3.40; xb = (xb0 + xb1) / 2
box(xb0, 0.04, xb1, H - 0.04, BLUE, 0.08)
text(xb0 + 0.07, YH, "(b)", FM, ha="left"); text(xb0 + 0.30, YH, "escape into the surface code", FS, ha="left")
surface(xb - 0.55, 1.10, 1.10, 15)
color_code(xb - 0.55, 1.10, 0.55, n=2, alpha=0.45)
text(xb + 0.08, 1.98, r"$D=15$", FS)
text(xb, 0.88, "one color class + gap cut", FS)
text(xb, 0.62, r"correlated $X\!\leftrightarrow\!Z$ decoder", FS, color=BLUE)
text(xb, 0.38, r"UL $6.4\times10^{-5}$ at 36.9 attempts", FS, color=BLUE)
text(xb, 0.16, r"frame: UL $1.4\times10^{-4}$ at 40.6", FS, color=ORANGE)

# ---------------------------------------------------------------- (c) the [[7,1,3]] round
xc0, xc1 = 3.50, 5.05; xc = (xc0 + xc1) / 2
box(xc0, 0.04, xc1, H - 0.04, BLACK, 0.05)
text(xc0 + 0.07, YH, "(c)", FM, ha="left"); text(xc0 + 0.30, YH, r"one $[[7,1,3]]$ round", FS, ha="left")
side, gap = 0.26, 0.08
xs = [xc - 2 * side - 1.5 * gap + k * (side + gap) for k in range(4)]
for row, yy in enumerate((1.62, 1.18)):
    for k, x in enumerate(xs):
        surface(x, yy, side, 5, lw=0.3)
for k, x in enumerate(xs):                                  # transversal CSUM between the rows
    ax.plot([x + side / 2] * 2, [1.18 + side, 1.62], color=BLUE, lw=0.9, zorder=4)
text(xc, 2.05, r"8 patches + T store, $D=21$", FS)
text(xc, 0.92, r"1 input + 14 teleported $T$", FS)
text(xc, 0.66, r"logical CSUM: correlated fit", FS, color=BLUE)
text(xc, 0.42, r"$A=1.12$, $p_{\rm th}=9.1\times10^{-3}$", FS, color=BLUE)
text(xc, 0.18, "554 attempts per output", FS)

arrow((xa1 - 0.05, 1.55), (xb0 + 0.05, 1.55)); arrow((xb1 - 0.05, 1.55), (xc0 + 0.05, 1.55))

# ---------------------------------------------------------------- (d) qudits against target
fp, _ = PF.staged_cached()
xd0, wd, yd0, yd1 = 5.55, 1.40, 0.40, H - 0.30
dd = fig.add_axes([xd0 / W, yd0 / H, wd / W, (yd1 - yd0) / H])
tg = np.array(PF.TARGETS)
for p in (1e-3, 5e-4):
    cen = PF.qcol(fp[(p, "central", "transversal")])
    worst = PF.qcol(fp[(p, "worst", "transversal")])
    dd.step(tg, np.array(cen) / 1e3, where="mid", color=PF.PCOL[p], lw=1.1)
    dd.step(tg, np.array(worst) / 1e3, where="mid", color=PF.PCOL[p], lw=0.9, ls="--")
dd.axhline(10, color=INK, ls=":", lw=0.8)
dd.set_xscale("log"); dd.invert_xaxis(); dd.set_xlim(2e-6, 3e-14); dd.set_xticks([1e-6, 1e-9, 1e-12]); dd.set_ylim(0, 22)
dd.tick_params(labelsize=6.5, length=2.5, pad=2)
dd.set_xlabel("target output error", fontsize=FS, labelpad=1); dd.set_ylabel(r"qudits ($10^3$)", fontsize=FS, labelpad=1)
dd.text(1.5e-6, 19.8, r"$p=10^{-3}$", fontsize=FS, color=PF.PCOL[1e-3], ha="left")
dd.text(1.5e-6, 17.6, r"$p=5\times10^{-4}$", fontsize=FS, color=PF.PCOL[5e-4], ha="left")
dd.text(1.5e-6, 11.0, "10k", fontsize=6, color=INK, ha="left")
dd.grid(alpha=0.15)
text(xd0 - 0.30, YH, "(d)", FM, ha="left")

if os.environ.get("CONCEPT_DEBUG"):
    fig.canvas.draw(); rend = fig.canvas.get_renderer()
    T = [t for A in fig.axes for t in A.findobj(matplotlib.text.Text) if t.get_text().strip() and t.get_visible()]
    B = [t.get_window_extent(rend) for t in T]
    for i, bi in enumerate(B):
        x0_, y0_, x1_, y1_ = np.array(bi.extents) / fig.dpi
        if x0_ < 0.03 or y0_ < 0.03 or x1_ > W - 0.03 or y1_ > H - 0.03:
            print("OUTSIDE", T[i].get_text())
        for j in range(i):
            if bi.overlaps(B[j]):
                print("OVERLAP", T[i].get_text(), "|", T[j].get_text())

PF.FIG.mkdir(parents=True, exist_ok=True)
fig.savefig(PF.FIG / "concept.pdf"); fig.savefig(PF.FIG / "concept.png", dpi=250); plt.close(fig)
print("wrote", PF.FIG / "concept.pdf")
