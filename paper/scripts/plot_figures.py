"""Data figures for the Z_{2^k} magic-state paper (draft, 2026-12-01).  Reads tracked data only and runs no simulation;
the footprint and rate figures call scratchpad/t_staging.py (the final model of MEAS_DISTILL 5l), cached in paper/fig/figdata.

    python3 paper/scripts/plot_figures.py [name ...]     (from the repo root; default: all)

Colors (paper_figure_style, Okabe-Ito):  correlated X<->Z decoder BLUE circle, Pauli-frame decoder ORANGE square;
dimension series d = 4 / 8 / 16 / 32 black open circle / triangle / diamond / down-triangle;
physical error rate p = 1e-3 / 7e-4 / 5e-4 BLACK / GREEN / PURPLE; fits and bounds black dotted;
central fit solid, most pessimistic of the four refits dashed.
"""
from __future__ import annotations

import json
import math
import os


import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scratchpad")); sys.path.insert(0, str(Path(__file__).parent))
from paper_figure_style import (AMBER, BLACK, BLUE, COL_W, GREEN, MARKER_KW, ORANGE, PAGE_W, PURPLE, SKY,  # noqa: E402
                                apply_paper_style, finish_axes, shade)

FIG = ROOT / "paper" / "fig"
CORR = dict(color=BLUE, marker="o")
FRAME = dict(color=ORANGE, marker="s")
DCOL = {4: dict(color=BLACK, marker="o"), 8: dict(color=BLACK, marker="^"), 16: dict(color=BLACK, marker="D"),
        32: dict(color=BLACK, marker="v")}                    # dimension: black, one open marker each (d is not a color)
PCOL = {1e-3: BLACK, 7e-4: GREEN, 5e-4: PURPLE, 2e-3: AMBER}  # physical error rate
DMARK = ("o", "s", "^", "D")                                  # code distance D = 5, 7, 9, 11 within one decoder color
PS = {1e-3: r"10^{-3}", 7e-4: r"7\times10^{-4}", 5e-4: r"5\times10^{-4}"}


def garwood(k, n, cl=0.6827):
    """Central Poisson interval on k / n; for k = 0 the 90% upper limit (lo = 0)."""
    if k == 0:
        return 0.0, chi2.ppf(0.9, 2) / 2 / n
    a = 1 - cl
    return chi2.ppf(a / 2, 2 * k) / 2 / n, chi2.ppf(1 - a / 2, 2 * k + 2) / 2 / n


def errbar(ax, x, k, n, style, label=None, open_=False, **kw):
    """Points k/n with Garwood bars; zero-event points drawn as 90% upper limits (down-caret)."""
    x = np.asarray(x, float); k = np.asarray(k); n = np.asarray(n, float)
    fc = "white" if open_ else style["color"]
    nz = k > 0
    if nz.any():
        y = k[nz] / n[nz]
        lo, hi = zip(*(garwood(a, b) for a, b in zip(k[nz], n[nz])))
        ax.errorbar(x[nz], y, yerr=[y - np.array(lo), np.array(hi) - y], ls="none", color=style["color"],
                    marker=style["marker"], mfc=fc, mec=style["color"] if open_ else "white", mew=0.5 if not open_ else 0.8,
                    label=label, **kw)
        label = None
    if (~nz).any():
        ul = [garwood(0, b)[1] for b in n[~nz]]
        ax.plot(x[~nz], ul, ls="none", marker="v", color=style["color"], mfc="white", mew=0.8, label=label)


def save(fig, name):
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG / f"{name}.pdf")
    fig.savefig(FIG / f"{name}.png", dpi=200)
    plt.close(fig)
    print("wrote", FIG / f"{name}.pdf")


# ---------------------------------------------------------------- Fig. 2: cultivation (hooks sampled, scored through the escape)
E2E_CFG = {"par-hooks": (r"$f=0$", dict(color=BLACK, marker="o")), "par-hooks-f1-esc": (r"$f=1$", dict(color=BLACK, marker="s"))}


def cult_e2e():
    """(config, p) -> the largest run in runs/cultivation/cult_escape_e2e.jsonl with common escape noise (CULTIVATION_PLAN 13)."""
    best = {}
    for r in map(json.loads, open(ROOT / "runs/cultivation/cult_escape_e2e.jsonl")):
        if r["config"] in E2E_CFG and "common_noise" in r:
            k = (r["config"], r["p"])
            if k not in best or r["shots"] > best[k]["shots"]:
                best[k] = r
    return best


def fig_cultivation():
    """(a) acceptance of the d1 = 3 -> 5 growth with hook errors sampled, without and with idle noise at every tick;
    (b) residual logical failures per accepted state that reach the escape (escape noise on, before its gap cut).
    The hook-free sweep_grow35 numbers are retracted (CULTIVATION_PLAN 13) and not plotted."""
    best = cult_e2e()
    assert abs(best[("par-hooks-f1-esc", 1e-3)]["accept"] - 0.2877) < 1e-3, best[("par-hooks-f1-esc", 1e-3)]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(PAGE_W, 2.5))
    for cfg, (lab, st) in E2E_CFG.items():
        rows = sorted((r["p"], r) for (c, p_), r in best.items() if c == cfg)
        ps = np.array([p_ for p_, _ in rows])
        ax1.plot(ps, [r["accept"] for _, r in rows], ls="-", lw=0.8, mfc="white", mew=0.8, label=lab, **st)
        errbar(ax2, ps, [r["fails"] for _, r in rows], [r["accepted"] for _, r in rows], st, label=lab, open_=True)
    for ax in (ax1, ax2):
        ax.set_xticks([5e-4, 7e-4, 1e-3], [r"$5\times10^{-4}$", r"$7\times10^{-4}$", r"$10^{-3}$"])
        ax.set_xlim(4.4e-4, 1.06e-3)
    ax2.set_yscale("log")
    finish_axes(ax1, xlabel=r"physical error rate $p$", ylabel=r"acceptance")
    finish_axes(ax2, xlabel=r"physical error rate $p$", ylabel=r"residual failures / accepted")
    ax1.legend(loc="lower left"); ax2.legend(loc="center right")
    ax1.set_title(r"(a)", loc="left"); ax2.set_title(r"(b)", loc="left")
    save(fig, "cultivation")


# ---------------------------------------------------------------- Fig. 3: host patch
def host_points(path=ROOT / "runs/surface/lenore_corr_host_20261130/corr_host_tick1.jsonl"):
    agg = defaultdict(lambda: [0, 0, 0])               # (D, p) -> shots, base, corr (both bases)
    for l in open(path):
        r = json.loads(l)
        if "fails_base_gap" not in r:
            continue
        a = agg[(r["D"], r["p"])]; a[0] += r["shots"]; a[1] += r["fails_base"]; a[2] += r["fails_corr"]
    return agg


def host_fit(agg, key, Dmin=7):
    from primepower_msd.surface_fit import fit
    pts = {("both", D, p): (v[key], v[0]) for (D, p), v in agg.items() if D >= Dmin}
    return fit(pts, "both")


def fig_host():
    agg = host_points()
    fb, fc = host_fit(agg, 1), host_fit(agg, 2)
    assert abs(fc["A"] - 0.2585) < 1e-3 and abs(fc["p_th"] - 9.037e-3) < 1e-5, fc   # corr_host_fit.py 7 (MEAS_DISTILL 5k)
    Ds = sorted({D for D, _ in agg})
    fig, axs = plt.subplots(1, 2, figsize=(PAGE_W, 2.6), sharey=True)
    for ax, (key, st, ft, name) in zip(axs, ((1, FRAME, fb, "Pauli-frame decoder"), (2, CORR, fc, "correlated decoder"))):
        pp = np.geomspace(1.2e-3, 5e-3, 50)
        for j, D in enumerate(Ds):
            col = st["color"]
            pts = sorted((p, v) for (DD, p), v in agg.items() if DD == D)
            errbar(ax, [p for p, _ in pts], [v[key] for _, v in pts], [v[0] for _, v in pts],
                   dict(color=col, marker=DMARK[j % len(DMARK)]), label=rf"$D={D}$", open_=j % 2 == 1)
            if D >= 7:
                ax.plot(pp, ft["A"] * (pp / ft["p_th"]) ** ((D + 1) / 2), ls=":", color=col, lw=1.0)
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(5e-6, 0.3)
        finish_axes(ax, xlabel=r"physical error rate $p$", ylabel=r"logical error after $D$ rounds" if key == 1 else "")
        ax.set_title(rf"{name}: $A={ft['A']:.2f}$, $p_{{\rm th}}={ft['p_th']*1e3:.2f}\times10^{{-3}}$", fontsize=7.5)
        ax.legend(loc="lower right", ncol=2)
    save(fig, "host")


# ---------------------------------------------------------------- Fig. 4: CSUM and two-patch memory
def fig_csum():
    from corr_csum_fit import load
    from csum_tick_fit import joint
    files = [ROOT / "runs/surface/lenore_corr_csum_20261130/corr_csum_tick1.jsonl",
             ROOT / "runs/surface/lenore_corr_csum13_20261201/corr_csum13_tick1.jsonl"]
    agg = defaultdict(lambda: [0, 0])
    for f in files:
        for k, (a, s) in load(str(f)).items():
            agg[k][0] += a; agg[k][1] += s
    small = load(str(files[0]))
    f7 = joint(small, "avg", 7, ("cseq", "cbase"))
    f9 = joint(agg, "avg", 9, ("cseq", "cbase"))
    assert abs(f7["cseq"] - 1.527) < 2e-3 and abs(f9["cseq"] - 0.335) < 2e-3, (f7, f9)
    fr = joint(agg, "avg", 7, ("seq", "base"))
    fig, axs = plt.subplots(1, 2, figsize=(PAGE_W, 2.6), sharey=True)
    for ax, p in zip(axs, (2e-3, 3e-3)):
        DD = np.arange(5, 14)
        for k, st, open_, lab in (("seq", FRAME, False, "CSUM, frame"), ("base", FRAME, True, "memory, frame"),
                                  ("cseq", CORR, False, "CSUM, correlated"), ("cbase", CORR, True, "memory, correlated")):
            pts = sorted((D, v) for (kk, b, D, pp), v in agg.items() if kk == k and b == "avg" and abs(pp - p) < 1e-12)
            if not pts:
                continue
            off = {"seq": -0.15, "base": -0.05, "cseq": 0.05, "cbase": 0.15}[k]
            errbar(ax, [D + off for D, _ in pts], [v[0] for _, v in pts], [v[1] for _, v in pts], st, label=lab, open_=open_)
        n = (DD + 1) / 2
        ax.plot(DD, f7["cseq"] * (p / f7["p_th"]) ** n, color=BLUE, lw=1.0, ls="-", label=r"correlated fit, $D\ge7$")
        ax.plot(DD, f9["cseq"] * (p / f9["p_th"]) ** n, color=BLUE, lw=1.0, ls="--", label=r"refit with $D=13$, $D\ge9$")
        ax.plot(DD, fr["seq"] * (p / fr["p_th"]) ** n, color=ORANGE, lw=1.0, ls=":", label=r"frame fit")
        ax.axvline(12, color=BLACK, lw=0.6, ls=":")
        ax.set_yscale("log"); ax.set_xticks(range(5, 14, 2))
        finish_axes(ax, xlabel=r"code distance $D$", ylabel=r"logical error per experiment" if p == 2e-3 else "")
        ax.set_title(rf"$p={p*1e3:.0f}\times10^{{-3}}$", fontsize=8)
    axs[1].legend(loc="lower left", fontsize=6)
    save(fig, "csum")


# ---------------------------------------------------------------- Fig. 5: escape keep rules
def escape_pooled(rule):
    """pool_corr_res.py: residual failures over seeds 200000-400000 / their weighted kept + seed 400000's clean rate."""
    up = lambda k: chi2.ppf(0.9, 2 * k + 2) / 2
    clean = [json.loads(l) for l in open(ROOT / "runs/surface/lenore_ekr_corr_s400000_20261129/ekr_corr_s400000.jsonl")]
    res = clean + [json.loads(l) for l in open(ROOT / "runs/surface/lenore_corr_res_20261129/ekr_corr_res.jsonl")]
    C = clean[0]
    out = []
    for c in range(4, 14):
        k = f"none:{c},{c}"
        if not all(k in r[rule] for r in res):
            continue
        N = FR = shots = 0
        for r in res:
            v = r[rule][k]; w = (r["accepted"] - r["nontrivial"]) / r["n_clean"]
            N += v["kept_res"] + w * v["kept_clean"]; FR += v["fails_res"]; shots += r["shots"]
        v = C[rule][k]; w4 = (C["accepted"] - C["nontrivial"]) / C["n_clean"]; n4 = v["kept_res"] + w4 * v["kept_clean"]
        out.append(dict(cut=c, err=FR / N + w4 * v["fails_clean"] / n4, ul=up(FR) / N + w4 * up(v["fails_clean"]) / n4,
                        att=shots / N))
    return out


def fig_escape():
    base, corr = escape_pooled("rules_syndrome_gap"), escape_pooled("corr_rules_syndrome_gap")   # closed-window gap (MEAS_DISTILL 5k)
    c7 = next(r for r in corr if r["cut"] == 7)
    assert abs(c7["att"] - 36.9) < 0.1 and abs(c7["ul"] - 6.4e-5) < 0.1e-5, c7     # MEAS_DISTILL 5k table
    fig, ax = plt.subplots(figsize=(COL_W, 2.6))
    for rows, st, lab in ((base, FRAME, "Pauli-frame decoder"), (corr, CORR, "correlated decoder")):
        x = [r["att"] for r in rows]; ul = [r["ul"] for r in rows]
        nz = [r for r in rows if r["err"] > 0]
        ax.plot([r["att"] for r in nz], [r["err"] for r in nz], ls="-", lw=1.0, **st, **MARKER_KW, label=lab)
        ax.plot(x, ul, ls="--", lw=0.8, color=st["color"], marker=st["marker"], mfc="white", mew=0.8)
        for r in rows:
            if r["cut"] in (5, 7, 9, 11) and r["err"] > 0:
                ax.annotate(str(r["cut"]), (r["att"], r["err"]), textcoords="offset points",
                            xytext=(-9, -3) if st is CORR else (4, -7),
                            fontsize=6, color=st["color"])
    ax.set_yscale("log")
    ax.plot([], [], ls="--", color=BLACK, marker="o", mfc="white", label=r"90\% upper limit")
    finish_axes(ax, xlabel=r"cultivation attempts per kept state", ylabel=r"error per kept state")
    ax.legend(fontsize=6)
    save(fig, "escape")


# ---------------------------------------------------------------- Fig. 6: footprint against target, Fig. 7: rate
# Final model of MEAS_DISTILL 5l (scratchpad/t_staging.py): T staging from one storage patch, the 702-qudit factory, X faults
# after the check, output delivered when decoded; central fit solid, most pessimistic of the four refits dashed.
TARGETS = [10 ** (-e / 2) for e in range(12, 31)]          # 1e-6 .. 1e-15
FITS = ("d7", "alld7", "alld9", "p3d9")
LAYOUTS = ("transversal", "compact")


def staged_runs():
    import t_staging as TS
    out = {}
    for p in (1e-3, 7e-4, 5e-4):
        for fits, key in ((TS.CENTRAL, "central"), (TS.ALL, "worst")):
            for lay in LAYOUTS:
                out[(p, key, lay)] = {}
                for t in TARGETS:
                    r = TS.footprint(p, t, fits, lay)
                    out[(p, key, lay)][t] = None if r is None else (r["qudits"], r["attempts"], r["D"])
    rate = {}
    for p, t in ((1e-3, 1e-10), (1e-3, 1e-12), (7e-4, 1e-10), (5e-4, 1e-10)):
        rate[(p, t)] = []
        for F in (1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192):
            r = TS.footprint(p, t, TS.CENTRAL, "transversal", F_fact=F)
            rate[(p, t)].append((F, r["period"], r["qudits"]))
    return out, rate


def staged_cached():
    """staged_runs(), cached in paper/fig/figdata/footprint_staged.json (delete it to recompute)."""
    f = FIG / "figdata" / "footprint_staged.json"
    if not f.exists():
        out, rate = staged_runs()
        f.parent.mkdir(parents=True, exist_ok=True)
        json.dump(dict(fp={f"{p!r}|{k}|{l}": {repr(t): v for t, v in d.items()} for (p, k, l), d in out.items()},
                       rate={f"{p!r}|{t!r}": v for (p, t), v in rate.items()}), open(f, "w"), indent=1)
    raw = json.load(open(f))
    fp = {(float(k.split("|")[0]), k.split("|")[1], k.split("|")[2]): {float(t): (tuple(v) if v else None) for t, v in d.items()}
          for k, d in raw["fp"].items()}
    rate = {(float(k.split("|")[0]), float(k.split("|")[1])): [tuple(x) for x in v] for k, v in raw["rate"].items()}
    return fp, rate


def nearest(t):
    return min(TARGETS, key=lambda x: abs(math.log(x / t)))


def qcol(rows):
    return np.array([np.nan if rows[t] is None else rows[t][0] for t in TARGETS], dtype=float)


def fig_footprint():
    fp, _ = staged_cached()
    t10 = nearest(1e-10)
    assert fp[(1e-3, "central", "transversal")][t10][0] == 8640 and fp[(1e-3, "worst", "transversal")][t10][0] == 10224, \
        "footprint does not match MEAS_DISTILL 5l"
    fig, ax = plt.subplots(figsize=(COL_W, 2.7))
    tg = np.array(TARGETS)
    for p in (1e-3, 7e-4, 5e-4):
        cen, worst = qcol(fp[(p, "central", "transversal")]), qcol(fp[(p, "worst", "transversal")])
        ax.step(tg, cen, where="mid", color=PCOL[p], lw=1.2, label=rf"$p={PS[p]}$")
        ax.step(tg, worst, where="mid", color=PCOL[p], lw=1.0, ls="--")
        ax.fill_between(tg, cen, worst, step="mid", color=PCOL[p], alpha=0.12, lw=0)
    ax.step(tg, qcol(fp[(1e-3, "central", "compact")]), where="mid", color=PCOL[1e-3], lw=0.8, ls=":")
    ax.axhline(1e4, color=BLACK, ls=":", lw=0.6)
    ax.set_xscale("log"); ax.invert_xaxis()
    ax.plot([], [], color=BLACK, ls="--", label="most pessimistic refit")
    ax.plot([], [], color=BLACK, ls=":", lw=0.8, label=r"lattice surgery ($p=10^{-3}$)")
    finish_axes(ax, xlabel=r"target output error", ylabel=r"physical qudits")
    ax.legend(fontsize=6, loc="upper left")
    save(fig, "footprint")


def fig_rate():
    _, rate = staged_cached()
    assert rate[(1e-3, 1e-10)][0][2] == 8640 and abs(rate[(1e-3, 1e-10)][0][1] - 3265) < 1, rate[(1e-3, 1e-10)][0]
    fig, ax = plt.subplots(figsize=(COL_W, 2.6))
    style = {(1e-3, 1e-10): dict(color=BLACK, ls="-"), (1e-3, 1e-12): dict(color=BLACK, ls="--"),
             (7e-4, 1e-10): dict(color=GREEN, ls="-"), (5e-4, 1e-10): dict(color=PURPLE, ls="-")}
    for (p, t), rows in rate.items():
        floor_ = min(r[1] for r in rows)                     # the round itself: stop at the first point that reaches it
        rows = [r for r in rows if r[1] > floor_ + 0.5] + [min((r for r in rows if r[1] <= floor_ + 0.5), key=lambda r: r[2])]
        per, q = [r[1] for r in rows], [r[2] for r in rows]
        lab = rf"$p={PS[p]}$, $10^{{{round(math.log10(t))}}}$"
        ax.plot(per, q, marker="o", ms=2.5, lw=1.0, label=lab, **style[(p, t)])
    ax.axhline(1e4, color=BLACK, ls=":", lw=0.8)
    ax.set_xscale("log"); ax.set_yscale("log")
    finish_axes(ax, xlabel=r"rounds per output", ylabel=r"physical qudits")
    ax.legend(fontsize=6)
    save(fig, "rate")


# ---------------------------------------------------------------- Fig. 8: dependence on d
def fig_dscan():
    from primepower_msd.surface_fit import fit
    fig, axs = plt.subplots(1, 3, figsize=(PAGE_W, 2.3))
    ds = (4, 8, 16, 32)
    A, pt = [], []
    for d in ds:
        pts = defaultdict(lambda: [0, 0])
        for l in open(ROOT / f"runs/surface/zd_d{d}.jsonl"):
            r = json.loads(l)
            if r.get("tick_idle"):
                continue
            a = pts[("both", r["D"], r["p"])]; a[0] += r["fails"]; a[1] += r["shots"]
        f = fit({k: tuple(v) for k, v in pts.items()}, "both"); A.append(f["A"]); pt.append(f["p_th"])
    ax = axs[0]; ax2 = ax.twinx()
    ax.plot(ds, A, color=BLACK, marker="o", **MARKER_KW, label=r"$A$")
    ax2.plot(ds, np.array(pt) * 1e3, color=BLACK, marker="s", ls="--", mfc="white", mew=0.8, label=r"$p_{\rm th}$")
    ax.set_xscale("log", base=2); ax.set_xticks(ds, [str(d) for d in ds]); ax.set_ylim(0, max(A) * 1.6)
    ax2.set_ylim(0, max(pt) * 1.6e3); ax2.set_ylabel(r"$p_{\rm th}\ (10^{-3})$")
    finish_axes(ax, xlabel=r"$d$", ylabel=r"$A$")
    ax.set_title("(a) host memory fit", loc="left", fontsize=7.5)
    h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels(); ax.legend(h1 + h2, l1 + l2, fontsize=6)
    ax = axs[1]
    agg = defaultdict(lambda: [0, 0])
    for d in ds:
        f = "graft_variants.jsonl" if d == 4 else f"graft_variants_d{d}.jsonl"
        for l in open(ROOT / "runs/surface" / f):
            r = json.loads(l)
            if r.get("variant") == "one" and r["d"] == d and r["p"] in (1e-3, 2e-3):
                a = agg[(d, r["p"])]; a[0] += r["fails"]; a[1] += r["kept"]
    for p, st in ((1e-3, dict(color=PCOL[1e-3], marker="o")), (2e-3, dict(color=PCOL[2e-3], marker="s"))):
        pts = [(d, agg[(d, p)]) for d in ds if (d, p) in agg]
        errbar(ax, [d for d, _ in pts], [v[0] for _, v in pts], [v[1] for _, v in pts], st, label=rf"$p={p*1e3:.0f}\times10^{{-3}}$",
               )
    ax.set_xscale("log", base=2); ax.set_xticks(ds, [str(d) for d in ds]); ax.set_yscale("log")
    finish_axes(ax, xlabel=r"$d$", ylabel=r"escape error per kept attempt")
    ax.set_title("(b) escape, one color class", loc="left", fontsize=7.5); ax.legend(fontsize=6)
    ax = axs[2]
    cult = defaultdict(lambda: [0, 0])                 # acceptance only: the hook-free p_L is retracted (CULTIVATION_PLAN 13)
    for d in ds:
        for r in json.load(open(ROOT / f"runs/cultivation/sweep_grow35_d{d}_long.json"))["results"]:
            a = cult[(d, r["p"])]; a[0] += r["accepted"]; a[1] += r["shots"]
    for p, st in ((1e-3, dict(color=PCOL[1e-3], marker="o")), (5e-4, dict(color=PCOL[5e-4], marker="s"))):
        ax.plot(ds, [cult[(d, p)][0] / cult[(d, p)][1] for d in ds], lw=0.8, mfc="white", mew=0.8, label=rf"$p={PS[p]}$", **st)
    ax.set_xscale("log", base=2); ax.set_xticks(ds, [str(d) for d in ds])
    finish_axes(ax, xlabel=r"$d$", ylabel=r"cultivation acceptance (no tick idle)")
    ax.set_title("(c) cultivation", loc="left", fontsize=7.5); ax.legend(fontsize=6)
    fig.tight_layout()
    save(fig, "dscan")


ALL = dict(cultivation=fig_cultivation, host=fig_host, csum=fig_csum, escape=fig_escape, footprint=fig_footprint,
           rate=fig_rate, dscan=fig_dscan)

if __name__ == "__main__":
    apply_paper_style()
    for name in sys.argv[1:] or ALL:
        ALL[name]()
