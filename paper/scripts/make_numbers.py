#!/usr/bin/env python3
"""make_numbers.py -- single source for every number quoted in the paper.

Reads tracked data and the analysis scripts of the repository (never edits them) and writes
  numbers.tex                 LaTeX macros (\\QtenCen, \\EscULseven, ...)
  tables/footprint_rows.tex   footprint table (central and most pessimistic fit, layouts)
  tables/escape_rows.tex      escape keep rules, correlated vs Pauli-frame decoder
  tables/fits_rows.tex        host / CSUM / memory fits, both decoders
Sources:
  escape      plot_figures.escape_pooled (pool_corr_res.py: lenore_ekr_corr_s400000_20261129, lenore_corr_res_20261129)
  host fits   plot_figures.host_points / host_fit (corr_host_fit.py: lenore_corr_host_20261130)
  CSUM fits   corr_csum_fit.load + csum_tick_fit.joint (lenore_corr_csum_20261130, lenore_corr_csum13_20261201)
  footprint   scratchpad/t_staging.py (MEAS_DISTILL 5l final model)
  cultivation runs/cultivation/cult_escape_e2e.jsonl (plot_figures.cult_e2e)
Every value is checked against the MEAS_DISTILL 5k / 5l text with an assert, so a changed input stops the build.

Usage: python3 paper/scripts/make_numbers.py      (from anywhere)
"""
from __future__ import annotations

import json
import math
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
ROOT = PAPER.parent
sys.path[:0] = [str(HERE), str(ROOT), str(ROOT / "scratchpad")]

import plot_figures as PF          # noqa: E402  (data loaders shared with the figures)
import t_staging as TS             # noqa: E402

MACROS: list[tuple[str, str]] = []


def mac(name, value):
    assert name.isalpha(), name
    MACROS.append((name, value))


def thou(n):
    """8640 -> 8{,}640"""
    s = f"{int(round(n)):,}"
    return s.replace(",", "{,}")


def sci(x, digits=2):
    """6.38e-5 -> \\ensuremath{6.4\\times10^{-5}} with `digits` significant figures."""
    if x == 0:
        return "0"
    e = math.floor(math.log10(abs(x)))
    m = round(x / 10 ** e, digits - 1)
    if m >= 10:
        m, e = m / 10, e + 1
    ms = f"{m:.{digits - 1}f}"
    return rf"\ensuremath{{{ms}\times10^{{{e}}}}}" if ms not in ("1", "1.0") else rf"\ensuremath{{10^{{{e}}}}}"


def fix(x, nd):
    return f"{x:.{nd}f}"


# ---------------------------------------------------------------- escape
corr = {r["cut"]: r for r in PF.escape_pooled("corr_rules_syndrome_gap")}
frame = {r["cut"]: r for r in PF.escape_pooled("rules_syndrome_gap")}
assert abs(corr[7]["ul"] - 6.38e-5) < 0.01e-5 and abs(corr[7]["att"] - 36.9) < 0.05
assert abs(corr[9]["ul"] - 2.28e-5) < 0.01e-5 and abs(corr[9]["att"] - 46.1) < 0.05
assert abs(frame[7]["ul"] - 1.36e-4) < 0.01e-4 and abs(frame[7]["att"] - 40.6) < 0.05
for c, tag in ((7, "seven"), (9, "nine")):
    mac(f"EscUL{tag}", sci(corr[c]["ul"], 3)); mac(f"EscErr{tag}", sci(corr[c]["err"])); mac(f"EscAtt{tag}", fix(corr[c]["att"], 1))
    mac(f"EscFrameUL{tag}", sci(frame[c]["ul"])); mac(f"EscFrameAtt{tag}", fix(frame[c]["att"], 1))
rows = []
for c in sorted(set(corr) & set(frame) & set(range(5, 13))):
    a, b = corr[c], frame[c]
    rows.append(f"{c} & {sci(a['err'])} & {sci(a['ul'])} & {a['att']:.1f} & {sci(b['ul'])} & {b['att']:.1f} \\\\")
ESCAPE_ROWS = "\n".join(rows)

# ---------------------------------------------------------------- host and CSUM fits
agg = PF.host_points()
hc, hb = PF.host_fit(agg, 2), PF.host_fit(agg, 1)
assert abs(hc["A"] - 0.2585) < 1e-3 and abs(hc["p_th"] - 9.037e-3) < 1e-5, hc
mac("HostCorrA", fix(hc["A"], 2)); mac("HostCorrPth", sci(hc["p_th"], 3))
mac("HostFrameA", fix(hb["A"], 2)); mac("HostFramePth", sci(hb["p_th"], 2))

from corr_csum_fit import load          # noqa: E402
from csum_tick_fit import joint          # noqa: E402

f_small = ROOT / "runs/surface/lenore_corr_csum_20261130/corr_csum_tick1.jsonl"
f_13 = ROOT / "runs/surface/lenore_corr_csum13_20261201/corr_csum13_tick1.jsonl"
small = load(str(f_small))
allc = defaultdict(lambda: [0, 0])
for f in (f_small, f_13):
    for k, (a, s) in load(str(f)).items():
        allc[k][0] += a; allc[k][1] += s
cx = joint(small, "X", 7, ("cseq", "cbase")); ca = joint(small, "avg", 7, ("cseq", "cbase"))
fx = joint(small, "X", 7, ("seq", "base"))          # same D = 5-11 file as the correlated fit
assert abs(cx["cseq"] - TS.FITS_X["d7"][0]) < 2e-3 and abs(cx["cbase"] - TS.FITS_X["d7"][1]) < 2e-3, cx
assert abs(ca["cseq"] - 1.527) < 2e-3, ca
mac("CsumCorrA", fix(cx["cseq"], 2)); mac("MemCorrA", fix(cx["cbase"], 2)); mac("CsumCorrPth", sci(cx["p_th"], 2))
mac("CsumCorrAvgA", fix(ca["cseq"], 2)); mac("MemCorrAvgA", fix(ca["cbase"], 2)); mac("CsumCorrAvgPth", sci(ca["p_th"], 2))
FITS_ROWS = "\n".join([
    rf"single patch & frame & {hb['A']:.2f} & {sci(hb['p_th'], 2)} \\",
    rf" & correlated & {hc['A']:.2f} & {sci(hc['p_th'], 3)} \\",
    rf"CSUM / mem., $X$ & frame & {fx['seq']:.2f} / {fx['base']:.2f} & {sci(fx['p_th'], 2)} \\",
    rf" & correlated & {cx['cseq']:.2f} / {cx['cbase']:.2f} & {sci(cx['p_th'], 2)} \\",
])

# ---------------------------------------------------------------- cultivation
e2e = PF.cult_e2e()
a1, a0 = e2e[("par-hooks-f1-esc", 1e-3)], e2e[("par-hooks", 1e-3)]
mac("CultAccOne", fix(a1["accept"], 3)); mac("CultAccZero", fix(a0["accept"], 3))
mac("CultResidOne", sci(a1["fails"] / a1["accepted"]))
mac("WX", fix(TS.W_X, 2))

# ---------------------------------------------------------------- footprint (final model)
ex = TS.split_exposures(TS.t_in(1e-3, 36.9))
mac("ExpZgate", fix(ex["z_gate"], 0)); mac("ExpXgate", fix(ex["xpost_gate"], 0)); mac("ExpXrounds", fix(ex["xpost_rounds"], 0))
mac("ExpXpre", fix(ex["xpre"], 0))
CASES = (("ten", 1e-3, 1e-10), ("twelve", 1e-3, 1e-12), ("tenSeven", 7e-4, 1e-10), ("tenFive", 5e-4, 1e-10))
fp = {}
for tag, p, t in CASES:
    for fits, ft in ((TS.CENTRAL, "Cen"), (TS.ALL, "Worst")):
        for lay, lt in (("transversal", ""), ("compact", "Compact"), ("intermediate", "Inter")):
            r = TS.footprint(p, t, fits, lay)
            fp[(tag, ft, lay)] = r
            mac(f"Q{tag}{ft}{lt}", thou(r["qudits"]))
            if lay == "transversal":
                mac(f"D{tag}{ft}", str(r["D"]))
    r = fp[(tag, "Cen", "transversal")]
    mac(f"Att{tag}", thou(r["attempts"])); mac(f"Period{tag}", thou(r["period"]))
assert fp[("ten", "Cen", "transversal")]["qudits"] == 8640 and fp[("ten", "Worst", "transversal")]["qudits"] == 10224
assert fp[("twelve", "Cen", "transversal")]["qudits"] == 11952 and fp[("tenFive", "Cen", "transversal")]["qudits"] == 4752
PS = {1e-3: r"$10^{-3}$", 7e-4: r"$7\times10^{-4}$", 5e-4: r"$5\times10^{-4}$"}
TG = {1e-10: r"$10^{-10}$", 1e-12: r"$10^{-12}$"}
rows = []
for tag, p, t in CASES:
    c, w = fp[(tag, "Cen", "transversal")], fp[(tag, "Worst", "transversal")]
    rows.append(f"{PS[p]} & {TG[t]} & {c['D']} ({w['D']}) & {thou(c['qudits'])} ({thou(w['qudits'])}) & "
                f"{thou(fp[(tag, 'Cen', 'compact')]['qudits'])} & {thou(c['attempts'])} & {thou(c['period'])} \\\\")
FOOT_ROWS = "\n".join(rows)

# ---------------------------------------------------------------- rate (central fit, transversal)
fast, under = {}, {}
for tag, p, t in CASES:
    pts = []
    for F in (1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192):
        r = TS.footprint(p, t, TS.CENTRAL, "transversal", F_fact=F)
        pts.append((F, r["period"], r["qudits"]))
    fl = min(x[1] for x in pts)
    fast[tag] = min((x for x in pts if x[1] <= fl + 0.5), key=lambda x: x[2])
    u = [x for x in pts if x[2] <= 10_000]
    under[tag] = min(u, key=lambda x: x[1]) if u else None
    mac(f"RateFastQ{tag}", thou(fast[tag][2]))
    if under[tag]:
        mac(f"RateUnderRounds{tag}", thou(under[tag][1])); mac(f"RateUnderF{tag}", str(under[tag][0]))
mac("RoundRounds", thou(fl))
assert fast["ten"][2] == 98676 and under["ten"][0] == 2, (fast["ten"], under["ten"])

# ---------------------------------------------------------------- write
(PAPER / "tables").mkdir(exist_ok=True)
with open(PAPER / "numbers.tex", "w") as f:
    f.write("% Auto-generated by scripts/make_numbers.py -- do not edit by hand.\n")
    for k, v in MACROS:
        f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
for name, body in (("footprint_rows", FOOT_ROWS), ("escape_rows", ESCAPE_ROWS), ("fits_rows", FITS_ROWS)):
    (PAPER / "tables" / f"{name}.tex").write_text(body + "\n")
print(f"make_numbers: {len(MACROS)} macros, 3 tables")
for k, v in MACROS:
    print(f"  \\{k} = {v}")
