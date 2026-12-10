"""Fold the m=2 results into Table V (tab:mc) of the paper.
 * proven threshold: runs/certify/w6_census_{LABEL}.json (exact weight-6 census) if present, else unchanged;
 * one-sided MC: pooled checkpoints (local runs/mc_oneside/m2, plus fetched loranne/lenore copies in --remote DIR).
Prints the old and new rows; writes main.tex only with --apply.
usage: fill_m2_results.py MAIN.tex [--remote DIR] [--apply]"""
import sys, re, json, glob, os
args = sys.argv[1:]; tex = args[0]; apply = "--apply" in args
rdir = args[args.index("--remote") + 1] if "--remote" in args else None
CODES = {"424_23": ("424", "105", "6", "23", 0.04), "666_29": ("666", "175", "6", "29", 0.025),
         "766_31": ("766", "195", "7", "31", 0.024)}
def pct(x, nd=2): return f"{100*x:.{nd}f}\\%"
def sig2(x):  # upper bound in percent: round UP to two significant figures
    import math
    v = 100 * x; e = math.floor(math.log10(v)) - 1; u = math.ceil(v / 10**e - 1e-9) * 10**e
    return f"{u:.{max(0, -e)}f}"
s = open(tex).read(); out = s; notes = []
for lab, (n, k, d, p, eps) in CODES.items():
    head = f"$\\code{{{n}}}{{{k}}}{{{d}}}{{{p}}}$ & "
    m = re.search(re.escape(head) + r"([^&]*)&\s*\$([0-9.]+)\\%\$\s*&([^\\]*)\\\\", out)
    if not m: notes.append(f"{lab}: row not found"); continue
    gam, thr = m.group(1).strip(), float(m.group(2)) / 100
    cen = f"runs/certify/w6_census_{lab}.json"
    if os.path.exists(cen):
        c = json.load(open(cen)); assert c["complete"]; thr = c["threshold_census"]
        notes.append(f"{lab}: exact A_6 = {c['A_6']}, threshold {pct(thr)} (was {m.group(2)}%)")
    files = glob.glob(f"runs/mc_oneside/m2/mc{lab}_s*.json.ckpt.json") + (glob.glob(f"{rdir}/mc{lab}_s*.json.ckpt.json") if rdir else [])
    S = N = F = 0
    for f in files:
        st = json.load(open(f)); S += st["done"]; N += st["acc"]; F += st["blk"]
    mc = "-- & & "
    if F: notes.append(f"{lab}: {F} FAILED blocks in {N} accepted -> rule of three does not apply; row left as dash")
    elif N and 3 / N < eps:
        mc = f"${pct(eps, 1)}$ & {N} & $<{sig2(3/N)}\\%$ "
        notes.append(f"{lab}: MC {len(files)} seeds, {S:.3g} shots, N={N}, eps_out < {3/N:.4f} < eps={eps}")
    else: notes.append(f"{lab}: MC not yet conclusive ({len(files)} seeds, {S:.3g} shots, N={N}, need N > {3/eps:.0f})")
    if eps <= thr and mc != "-- & & ": notes.append(f"{lab}: WARNING eps {eps} not above proven threshold {thr:.4f}")
    new = f"{head}{gam} & ${pct(thr)}$ & {mc}\\\\"
    print("OLD", m.group(0)); print("NEW", new)
    out = out.replace(m.group(0), new)
print("\n".join(notes))
if "-- & &" not in out.split("\\label{tab:mc}")[0].split("\\begin{table}")[-1]:
    print("NOTE: no dashes left in tab:mc -> delete the caption sentence 'A dash means ...'")
if "too small to sample" in out and any("eps_out <" in x for x in notes):
    print("NOTE: rewrite the sec:mc sentence 'For the codes at p = 23, 29 and 31, acceptance above the proven bounds is too small to sample'")
if apply and out != s: open(tex, "w").write(out); print("written", tex)
