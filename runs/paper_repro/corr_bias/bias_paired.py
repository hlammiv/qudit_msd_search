"""Table `tab:bias` columns for the paired-cap codes [[592,94,8]]_7, [[596,90,8]]_7, [[606,80,8]]_7.

Word list (complete, as in scratchpad/census_paired_w8.py; every weight-8 word of ker G0 is of one of two kinds):
  (i)  (a' on x1 = 5 | lam * b' on x1 = 6), a', b' weight-4 words of ker(RM(5,3) shortened at Y), matched by their
       G0 syndromes; all weight-4 words by an exact 2+2 meet-in-the-middle;
  (ii) a weight-8 word of ker(RM(6,3) shortened at Y) placed on one hyperplane, from the exact 4+4 census
       runs/weighted/mitm44/v2*_dpp_*.json (w8_mitm44v2.py, "complete": true).
Every word is re-checked here against ker G0 (weight 8, zero syndrome) and classified against the logical rows H1.

Ratios: same definitions as bias_table.py (models() and lead() are copied from it unchanged):
  eps_out ~ sum_classes outputs(c) * sum_{s in F_p^*} prod_j w(s c_j) * eps^d,   ratio = model / uniform,
  pair bias: w = (1-b)/(p-1) + b/2 on a0 and on -a0;  single power: + b on a0;  dephasing: w(a) ~ 1/sin^2(pi a/p).
A class is of +-c form if all its coefficients lie in {+1,-1} after scaling the first to 1 (pm1() of bias_table.py).
d_eff under full pair bias (b = 1) is the smallest weight carrying a logical class of +-c form; it is 8 = d as soon
as one weight-8 logical class has that form.

Sign convention.  The word coefficients are the Z powers on the qudits.  "code" applies the same distribution of the
power to every qudit.  "conj" negates the power on the hyperplane x1 = 6 (exponent -1), which is the model in which
every raw state is a U state with the same power distribution and the U^{-1} inputs are made from it by the
conjugation x -> -x, which maps Z^a to Z^{-a}.  Pair bias and dephasing are even in a, so they agree in the two
conventions; the single-power columns do not, and both are recorded.  At p = 7 the maps x -> 3x and x -> 5x also take
U to U^{-1} (3^3 = 5^3 = -1) and multiply the power by 5 or 3; those two variants are recorded as ratios_mult3 and
ratios_mult5 (a0 = 1; the ratios do not depend on a0).  They are not columns of the table.

usage (from the repository root or from this directory):
  PYTHONPATH=<repo> OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 runs/paper_repro/corr_bias/bias_paired.py [OUT.json]
"""
import sys, os, json, math, time, itertools, numpy as np
from collections import defaultdict
from qmsd.reedmuller import points, rm_generator
from qmsd.weighted import weighted_support, product_of_linear, weighted_code
from qmsd.triorthogonal import shorten_matrix
from qmsd.structured_ad import _rref

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
p = 7
# label, sweep file with the cap Y, t = |Y|, sample, exact part (ii), Table IV (A_8, L_8 to 0.1)
CODES = (("[[592,94,8]]_7", "runs/weighted/grow_Y47_a.json", 47, 0, "runs/weighted/mitm44/v2_dpp_Y47a.json", 18012, 9120.9),
         ("[[596,90,8]]_7", "runs/weighted/pc_smoke.json", 45, 0, "runs/weighted/mitm44/v2local_dpp_t45.json", 6378, 599.1),
         ("[[606,80,8]]_7", "runs/weighted/pc_smoke.json", 40, 0, "runs/weighted/mitm44/v2local_dpp_t40.json", 3360, 252.0))


# ---- copied unchanged from bias_table.py
def models(p, a0):
    u = np.full(p, 1 / (p - 1)); u[0] = 0; M = {"uniform": u}
    for b in (0.5, 0.9, 1.0):
        w = np.full(p, (1 - b) / (p - 1)); w[0] = 0; w[a0] += b / 2; w[p - a0] += b / 2; M[f"pair b={b}"] = w
        w = np.full(p, (1 - b) / (p - 1)); w[0] = 0; w[a0] += b; M[f"single b={b}"] = w
    w = np.array([0] + [1 / math.sin(math.pi * a / p) ** 2 for a in range(1, p)]); M["dephasing"] = w / w.sum()
    return M
def lead(classes, p, w):
    tot = 0.0
    for c in classes:
        cf = np.array(c["coef"]); tot += c["outputs"] * sum(np.prod(w[(s * cf) % p]) for s in range(1, p))
    return tot
def pm1(cf, p):
    cf = np.array(cf); return any(set(((cf * pow(int(s), -1, p)) % p).tolist()) <= {1, p - 1} for s in cf[:1])
# ----


def basis(M):
    R, piv = _rref(np.asarray(M, dtype=np.int64) % p, p); return R[:len(piv)]


def word_list(src, t, s, exf):
    """All weight-8 classes of ker G0: list of dicts (type, cols, coef, hyper, outputs), plus n, k."""
    dr = [d for d in json.load(open(os.path.join(ROOT, src)))["draws"] if d["t"] == t and d["sample"] == s][0]
    Y = dr["Y"]; Yset = set(Y); assert len(Yset) == t
    P3 = np.asarray(points(3, p), dtype=np.int64)
    offY = [x for x in range(p ** 3) if x not in Yset]
    H5 = basis(shorten_matrix(np.asarray(rm_generator(5, 3, p), dtype=np.int64) % p, Y, p))
    N = len(offY); r5 = H5.shape[0]; W = p ** np.arange(r5, dtype=np.int64)
    pairs = np.array(list(itertools.combinations(range(N), 2)), dtype=np.int64); Hc = H5.T % p
    left = {}
    for c in range(1, p):
        syn = (Hc[pairs[:, 0]] + c * Hc[pairs[:, 1]]) % p
        for (i, j), key in zip(pairs, syn @ W): left.setdefault(int(key), []).append((int(i), int(j), c))
    words = set()
    for a in range(1, p):
        for b in range(1, p):
            keys = ((-(a * Hc[pairs[:, 0]] + b * Hc[pairs[:, 1]])) % p) @ W
            for (k, l), key in zip(pairs, keys):
                for (i, j, cj) in left.get(int(key), ()):
                    if len({i, j, int(k), int(l)}) < 4: continue
                    sup = {i: 1, j: cj, int(k): a, int(l): b}; cols = sorted(sup); inv = pow(sup[cols[0]], p - 2, p)
                    words.add(tuple((cc, sup[cc] * inv % p) for cc in cols))
    del left
    words = sorted(words)
    assert all(not (H5[:, [c for c, _ in w]] @ np.array([v for _, v in w]) % p).any() for w in words)
    # full code
    g = product_of_linear(p, 4, [((1, 0, 0, 0), c) for c in range(5)]); GX, X, mu = weighted_support(p, 4, g, 6)
    P4 = np.asarray(points(4, p), dtype=np.int64)[X]; idxX = {tuple(int(v) for v in x): i for i, x in enumerate(P4)}
    S = sorted(idxX[(c,) + tuple(int(v) for v in P3[y])] for y in Y for c in (5, 6))
    G0, H1, coeffs = weighted_code(GX, mu, S, p)
    Sset = set(S); keep = [l for l in range(len(X)) if l not in Sset]; kpos = {l: j for j, l in enumerate(keep)}
    G0b = basis(G0); n = len(keep); kk = H1.shape[0]
    hyper_of = np.array([int(P4[l][0]) for l in keep]); assert set(hyper_of.tolist()) == {5, 6}
    def full_col(hyper, x3): return kpos[idxX[(hyper,) + tuple(int(v) for v in P3[x3])]]
    def vec(entries):
        e = np.zeros(n, dtype=np.int64)
        for col, val in entries: e[col] = (e[col] + val) % p
        return e
    def proj_key(v):
        nz = np.nonzero(v)[0]
        if len(nz) == 0: return (0,)
        inv = pow(int(v[nz[0]]), p - 2, p); return tuple(int(x) for x in (v * inv) % p)
    lift5 = [vec([(full_col(5, offY[c]), a) for c, a in w]) for w in words]
    lift6 = [vec([(full_col(6, offY[c]), a) for c, a in w]) for w in words]
    syn5 = [(G0b @ v) % p for v in lift5]; syn6 = [(G0b @ v) % p for v in lift6]
    by6 = defaultdict(list)
    for j, v in enumerate(syn6): by6[proj_key(v)].append(j)
    full = []
    for i, v in enumerate(syn5):
        for j in by6.get(proj_key((-v) % p), ()):
            nz = np.nonzero(syn6[j])[0][0]; lam = (-int(v[nz]) * pow(int(syn6[j][nz]), p - 2, p)) % p
            full.append(("i-paired" if i == j else "i-cross", (lift5[i] + lam * lift6[j]) % p))
    ex = json.load(open(os.path.join(ROOT, exf))); assert ex["complete"] and ex["t"] == t and ex["sample"] == s
    for w in ex["words"]:
        for hyper in (5, 6):
            full.append(("ii", vec([(full_col(hyper, int(x)), int(a)) for x, a in w])))
    classes = []; seen = set()
    for ty, e in full:
        assert not ((G0b @ e) % p).any() and np.count_nonzero(e) == 8          # weight-8 word of ker G0
        cols = np.nonzero(e)[0]; inv = pow(int(e[cols[0]]), p - 2, p); cf = (e[cols] * inv) % p
        key = (tuple(cols.tolist()), tuple(cf.tolist())); assert key not in seen; seen.add(key)
        classes.append({"type": ty, "cols": cols.tolist(), "coef": cf.tolist(), "hyper": hyper_of[cols].tolist(),
                        "outputs": int(((H1 @ e) % p != 0).sum())})
    return classes, n, kk, len(words), len(ex["words"])


def conj(c, t=p - 1):                                # multiply the power on the U^{-1} hyperplane x1 = 6 by t
    return {"coef": [(t * a) % p if h == 6 else a for a, h in zip(c["coef"], c["hyper"])], "outputs": c["outputs"]}


def row(label, src, t, s, exf, A8_paper, L8_paper):
    T0 = time.time(); classes, n, kk, n4, n8 = word_list(src, t, s, exf)
    cl = [c for c in classes if c["outputs"] > 0]; clc = [conj(c) for c in cl]
    A8 = (p - 1) * len(classes); L8 = (p - 1) * sum(c["outputs"] for c in classes) / kk
    pm = [pm1(c["coef"], p) for c in classes]
    pm_log = [c for c, f in zip(classes, pm) if f and c["outputs"] > 0]
    types = ("i-paired", "i-cross", "ii")
    r = {"n": n, "k": kk, "d": 8, "cap_points": t, "cap_file": src, "exact_part_ii_file": exf,
         "weight4_words_of_shortened_RM53": n4, "weight8_words_of_shortened_RM63": n8,
         "weight8_classes": len(classes), "logical_classes": len(cl),
         "classes_by_type": {k: sum(c["type"] == k for c in classes) for k in types},
         "pm1_form_classes": int(sum(pm)), "pm1_form_logical_classes": len(pm_log),
         "pm1_form_by_type": {k: sum(f and c["type"] == k for c, f in zip(classes, pm)) for k in types},
         "equal_coefficient_classes": sum(len(set(c["coef"])) == 1 for c in classes),
         "pm1_share_of_L8": sum(c["outputs"] for c in pm_log) / sum(c["outputs"] for c in cl),
         "A8": A8, "L8": L8, "A8_tableIV": A8_paper, "L8_tableIV": L8_paper,
         "reproduces_tableIV": bool(A8 == A8_paper and round(L8, 1) == L8_paper),
         "d_eff_pair_b1": 8 if pm_log else None, "ratios": {}, "ratios_conj": {}}
    for a0 in range(1, (p - 1) // 2 + 1):
        M = models(p, a0); base = lead(cl, p, M["uniform"])
        r["ratios"][f"a0={a0}"] = {k: lead(cl, p, w) / base for k, w in M.items() if k != "uniform"}
        r["ratios_conj"][f"a0={a0}"] = {k: lead(clc, p, w) / base for k, w in M.items() if k != "uniform"}
    # the other two Cliffords taking U to U^{-1} at p = 7 (x -> 3x, 5x; 3^3 = 5^3 = -1) multiply the power by 5 or 3
    M = models(p, 1); base = lead(cl, p, M["uniform"])
    for t_ in (3, 5):
        clt = [conj(c, t_) for c in cl]
        r[f"ratios_mult{t_}"] = {"a0=1": {k: lead(clt, p, w) / base for k, w in M.items() if k != "uniform"},
                                 "pm1_form_logical_classes": sum(pm1(c["coef"], p) for c in clt)}
    r["L8_times_dephasing_ratio"] = L8 * r["ratios"]["a0=1"]["dephasing"]
    r["ratios_independent_of_a0"] = bool(all(abs(r[q][f"a0={a0}"][k] - r[q]["a0=1"][k]) <= 1e-9 * max(1.0, r[q]["a0=1"][k])
                                             for q in ("ratios", "ratios_conj") for a0 in (2, 3) for k in r[q]["a0=1"]))
    r["even_models_agree_in_both_conventions"] = bool(all(
        abs(r["ratios"]["a0=1"][k] - r["ratios_conj"]["a0=1"][k]) <= 1e-9 * max(1.0, r["ratios"]["a0=1"][k])
        for k in r["ratios"]["a0=1"] if not k.startswith("single")))
    r["seconds"] = round(time.time() - T0, 1)
    return r


def fmt(x):
    if x == 0: return "0"
    if x >= 100: return f"{x:,.0f}"
    if x >= 10: return f"{x:.1f}"
    if x >= 1: return f"{x:.2f}"
    return f"{x:.3f}" if x >= 0.0995 else f"{x:.2g}"


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "bias_paired.json")
    res = {"columns": "as bias_table.py / tab:bias: ratio of the leading-order eps_out to the uniform model; "
                      "'ratios' = same power distribution on every qudit, 'ratios_conj' = power negated on x1 = 6",
           "codes": {}, "latex_rows": {}, "latex_rows_conj_single": {}}
    for label, src, t, s, exf, A8p, L8p in CODES:
        r = row(label, src, t, s, exf, A8p, L8p); res["codes"][label] = r
        nkd = label.split("]]")[0][2:].split(","); R = r["ratios"]["a0=1"]; C = r["ratios_conj"]["a0=1"]
        head = "$\\code{%s}{%s}{%s}{7}$" % tuple(nkd)
        pairdeph = " & ".join(fmt(R[k]) for k in ("pair b=0.5", "pair b=0.9", "pair b=1.0", "dephasing"))
        res["latex_rows"][label] = f"{head} & {pairdeph} & {fmt(R['single b=0.5'])} & {fmt(R['single b=0.9'])} & {r['d_eff_pair_b1']} \\\\"
        res["latex_rows_conj_single"][label] = f"{head} & {pairdeph} & {fmt(C['single b=0.5'])} & {fmt(C['single b=0.9'])} & {r['d_eff_pair_b1']} \\\\"
        print(label, json.dumps({k: v for k, v in r.items() if not k.startswith("ratios")}), flush=True)
        print("  ratios a0=1      ", {k: round(float(v), 5) for k, v in R.items()}, flush=True)
        print("  ratios_conj a0=1 ", {k: round(float(v), 5) for k, v in C.items()}, flush=True)
        for t_ in (3, 5): print(f"  ratios_mult{t_} a0=1", {k: round(float(v), 5) for k, v in r[f"ratios_mult{t_}"]["a0=1"].items()},
                                "pm1 classes", r[f"ratios_mult{t_}"]["pm1_form_logical_classes"], flush=True)
    res["all_reproduce_tableIV"] = bool(all(r["reproduces_tableIV"] for r in res["codes"].values()))
    json.dump(res, open(out, "w"), indent=1)
    for k in ("latex_rows", "latex_rows_conj_single"):
        print(k)
        for v in res[k].values(): print("  " + v)
    print("all_reproduce_tableIV", res["all_reproduce_tableIV"], "->", out)
