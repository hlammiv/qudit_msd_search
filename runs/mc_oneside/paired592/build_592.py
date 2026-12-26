"""Build MC matrices (G0 = X-checks, H1 = per-output logical rows, p) for the paired-cap code [[592,94,8]]_7 in the
format mc_sparse_oneside.py reads, with the recipe of the certificate scripts (scratchpad/probe_paired_cap.py,
validate_paired_constructive.py, census_paired_w8.py): charge g = x1(x1-1)...(x1-4) on F_7^4 at r = 6
(support X = {x1 = 5} u {x1 = 6}, 686 points, charges +-1), outputs S = Y x {5,6} with Y = the 47-point set of
runs/weighted/grow_Y47_a.json (= runs/weighted/pc_cert_Y47a.json), G0 = shorten_matrix(GX, S), H1 = canonical
logical rows (qmsd.weighted.weighted_code, as for the sphere codes in runs/paper_repro/mc/build_1746s19.py).
Checks -> mc_mats_592_7_checks.json; matrices -> work/runs/certify/mc_mats_592_7.npz.
usage (repo root on PYTHONPATH): python build_592.py"""
import json, os, itertools, numpy as np, galois
from qmsd.weighted import weighted_support, product_of_linear, weighted_code
from qmsd.reedmuller import points, rm_generator
from qmsd.triorthogonal import shorten_matrix
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.abspath(os.path.join(D, "../../..")) + "/"; p = 7; GF = galois.GF(p)
Y = json.load(open(R + "runs/weighted/grow_Y47_a.json"))["draws"][0]["Y"]
Yc = json.load(open(R + "runs/weighted/pc_cert_Y47a.json"))["Y"]
cen = json.load(open(R + "runs/weighted/pc_census_w8_Y47a_exact.json"))
g = product_of_linear(p, 4, [((1, 0, 0, 0), c) for c in range(5)]); GX, X, mu = weighted_support(p, 4, g, 6)
P3 = np.asarray(points(3, p), dtype=np.int64); P4 = np.asarray(points(4, p), dtype=np.int64)[X]
idx3 = {tuple(int(v) for v in x): i for i, x in enumerate(P3)}; idxX = {tuple(int(v) for v in x): i for i, x in enumerate(P4)}
S = sorted(idxX[(c,) + tuple(int(v) for v in P3[y])] for y in Y for c in (5, 6))
G0, H1, coef = weighted_code(GX, mu, S, p)
G0 = np.asarray(G0, dtype=np.int64) % p; H1 = np.asarray(H1, dtype=np.int64) % p; coef = np.asarray(coef, dtype=np.int64) % p
keep = [l for l in range(len(X)) if l not in set(S)]; pos = {l: j for j, l in enumerate(keep)}
G0b = np.asarray(shorten_matrix(GX, S, p), dtype=np.int64) % p         # the call the certificate scripts make
GXi = np.asarray(GX, dtype=np.int64) % p
chk = {"Y_size": len(Y), "Y_same_in_grow_and_cert_records": Y == Yc, "cert_d_code": json.load(open(R + "runs/weighted/pc_cert_Y47a.json"))["d_code"],
       "support_points": len(X), "charges": sorted(set(int(v) for v in np.asarray(mu) % p)),
       "x1_values_on_support": sorted(set(int(v) for v in P4[:, 0])),
       "n": int(G0.shape[1]), "k": int(H1.shape[0]), "G0": list(G0.shape), "H1": list(H1.shape),
       "census_record_n_k_d": [cen["n"], cen["k"], cen["d"]],
       "rank_GX": int(np.linalg.matrix_rank(GF(GXi))),
       "rank_G0": int(np.linalg.matrix_rank(GF(G0))), "rank_G0_H1": int(np.linalg.matrix_rank(GF(np.vstack([G0, H1])))),
       "G0_equals_shorten_matrix(GX,S)": bool(np.array_equal(G0, G0b)),
       "rowspace_G0_H1_equals_GX_off_S": bool(np.linalg.matrix_rank(GF(np.vstack([G0, H1, GXi[:, keep]]))) == np.linalg.matrix_rank(GF(np.vstack([G0, H1]))))}
# weighted orthogonality of the construction (sum_x mu_x f f' = 0)
chk["weighted_G0_diag(coef)_H1T_zero"] = bool(not ((G0 * coef) @ H1.T % p).any())
chk["weighted_G0_diag(coef)_G0T_zero"] = bool(not ((G0 * coef) @ G0.T % p).any())
# tie to the certificate: d' words.  A line of AG(3,7) with 3 points in Y gives a weight-4 word a of RM(5,3)^perp off Y
# (the line indicator); (a | -a) on the two hyperplanes is a weight-8 logical operator: accepted, and it fails outputs.
dirs = sorted({min(tuple(int(v) for v in (c * np.array(d)) % p) for c in range(1, p)) for d in itertools.product(range(p), repeat=3) if any(d)})
LINES = sorted({tuple(sorted(idx3[tuple(int(v) for v in (P3[a] + c * np.array(d)) % p)] for c in range(p))) for a in range(p ** 3) for d in dirs})
Ys = set(Y); onY = [sum(x in Ys for x in L) for L in LINES]
chk["lines"] = len(LINES); chk["max_points_of_Y_on_a_line"] = max(onY); l3 = [L for L, c in zip(LINES, onY) if c == 3]
chk["lines_with_3_points_of_Y"] = len(l3)   # a subfamily of the census's 1860 projective d' words
acc = []; fails = []
for L in l3:
    e = np.zeros(G0.shape[1], dtype=np.int64)
    for x in L:
        if x not in Ys:
            y = tuple(int(v) for v in P3[x]); e[pos[idxX[(5,) + y]]] = 1; e[pos[idxX[(6,) + y]]] = p - 1
    acc.append(not ((G0 @ e) % p).any()); fails.append(int(((H1 @ e) % p != 0).sum()))
chk["line_dprime_lifts_weight"] = 8; chk["line_dprime_lifts_all_accepted"] = all(acc); chk["line_dprime_lifts_failed_outputs_min_max"] = [min(fails), max(fails)]
# the 289 d''-words of the exact census (runs/weighted/mitm44/v2_dpp_Y47a.json), lifted to either hyperplane: weight-8
# logical operators of this G0, H1
ex = json.load(open(R + "runs/weighted/mitm44/v2_dpp_Y47a.json")); acc2 = []; f2 = []; w2 = []
for w in ex["words"]:
    for hyper in (5, 6):
        e = np.zeros(G0.shape[1], dtype=np.int64)
        for x, a in w: e[pos[idxX[(hyper,) + tuple(int(v) for v in P3[int(x)])]]] = int(a) % p
        acc2.append(not ((G0 @ e) % p).any()); f2.append(int(((H1 @ e) % p != 0).sum())); w2.append(int(np.count_nonzero(e)))
chk["census_dpp_words"] = len(ex["words"]); chk["census_dpp_complete"] = ex["complete"]; chk["dpp_lifts"] = len(acc2)
chk["dpp_lifts_all_weight_8"] = all(v == 8 for v in w2); chk["dpp_lifts_all_accepted"] = all(acc2)
chk["dpp_lifts_failed_outputs_min_max"] = [min(f2), max(f2)]
# a single-hyperplane lift (a | 0) of a d' word must be REJECTED (d'' >= 8 > 4)
e = np.zeros(G0.shape[1], dtype=np.int64)
for x in l3[0]:
    if x not in Ys: e[pos[idxX[(5,) + tuple(int(v) for v in P3[x])]]] = 1
chk["one_sided_weight4_lift_rejected"] = bool(((G0 @ e) % p).any())
# every single-qudit error is detected (no zero column of G0)
chk["G0_has_no_zero_column"] = bool((G0 != 0).any(axis=0).all())
print(json.dumps(chk, indent=1)); json.dump(chk, open(D + "/mc_mats_592_7_checks.json", "w"), indent=1)
np.savez_compressed(D + "/work/runs/certify/mc_mats_592_7.npz", G0=G0, H1=H1, p=p)
