"""Pooled capture-recapture estimate of the weight-8 classes of the class block of [[1746,270,7]]_7
(k = 270, draw seed 19) from two sets of 28 Stern searches each:
  set 1: out/s1001..s1014, s2001..s2014 (this directory; isd_census8.py, class-block column indices)
  set 2: runs/stern_p7_w8/stern_w8_seed{1..28}.json (full-code coordinates 0..1745)
Each word is reduced to its projective class (first coefficient 1) on class-block columns, checked against
H of block1746.npz (H w = 0 mod 7, so every word is a class-block codeword), and the two sets are pooled.
Coefficient patterns (first coefficient scaled to 1): "equal_coefficient" = all coefficients equal;
"pm1_form" = all coefficients in {+1,-1} = {1, p-1}, the form that survives full pair bias (it contains the
equal-coefficient classes).  Counts are [set 1, set 2, pooled].  The pooled weight-8 classes of +-1 form are listed
in full-code coordinates and, when ../../mc/mc_mats_1746s19.npz (G0, H1 of the same code) is present, checked
against G0 with the number of outputs each one acts on.
usage: pool_two_searches.py OUTDIR SET2DIR  -> prints and writes pool_two_searches.json"""
import sys, os, json, glob, math
import numpy as np
outdir, set2dir = sys.argv[1], sys.argv[2]
z = np.load("../block1746.npz"); H, p = z["H"] % 7, int(z["p"]); C = [int(c) for c in z["class_cols"]]
col = {c: j for j, c in enumerate(C)}                      # full-code coordinate -> class-block column

def canon(supp, coef):
    pairs = sorted(zip(supp, coef)); inv = pow(pairs[0][1] % p, p - 2, p)
    return tuple((s, c * inv % p) for s, c in pairs)

def check(w):
    x = np.zeros(H.shape[1], dtype=np.int64)
    for s, c in w: x[s] = c
    assert not (H @ x % p).any(), "not a class-block codeword"

S1 = {7: set(), 8: set()}
for f in sorted(glob.glob(f"{outdir}/s[12]0[01][0-9].json")):
    for k, wt in json.load(open(f))["words"].items():
        s, c = k.split("|"); w = canon(map(int, s.split(",")), map(int, c.split(",")))
        if wt in S1: S1[wt].add(w)
S2 = {7: set(), 8: set()}
files2 = sorted(glob.glob(f"{set2dir}/stern_w8_seed*.json"))
for f in files2:
    for supp, coef in json.load(open(f)):
        assert all(s in col for s in supp), "support outside the class block"
        w = canon([col[s] for s in supp], coef)
        if len(w) in S2: S2[len(w)].add(w)
for d in (S1, S2):
    for w in d[7] | d[8]: check(w)
n1, n2, m = len(S1[8]), len(S2[8]), len(S1[8] & S2[8])
Nc = (n1 + 1) * (n2 + 1) / (m + 1) - 1
sd = math.sqrt((n1 + 1) * (n2 + 1) * (n1 - m) * (n2 - m) / ((m + 1) ** 2 * (m + 2)))
def equal(w): return len(set(c for _, c in w)) == 1
def pm1(w): return all(c in (1, p - 1) for _, c in w)          # canon() has scaled the first coefficient to 1
def counts(test, wt): return [sum(test(w) for w in S) for S in (S1[wt], S2[wt], S1[wt] | S2[wt])]
pm8 = sorted(w for w in S1[8] | S2[8] if pm1(w)); pm8_list = []
mats = "../../mc/mc_mats_1746s19.npz"; zz = np.load(mats) if os.path.exists(mats) else None
for w in pm8:
    e = {"support_full": [C[s_] for s_, _ in w], "coef": [c for _, c in w], "all_equal": equal(w),
         "in_set1": w in S1[8], "in_set2": w in S2[8]}
    if zz is not None:
        x = np.zeros(zz["G0"].shape[1], dtype=np.int64); x[e["support_full"]] = e["coef"]
        assert not (zz["G0"] @ x % p).any(), "not accepted by the full code"
        e["outputs"] = int((zz["H1"] @ x % p != 0).sum())
    pm8_list.append(e)
out = {"set2_files": len(files2), "w7_classes": [len(S1[7]), len(S2[7]), len(S1[7] & S2[7])],
       "n1": n1, "n2": n2, "m": m, "N8_LP": n1 * n2 / m, "N8_Chapman": Nc, "N8_Chapman_sd": sd,
       "distinct_w8": len(S1[8] | S2[8]), "law_E8": math.comb(402, 8) * 6 ** 7 / 7 ** 21,
       "equal_coefficient_w8": [sum(len(set(c for _, c in w)) == 1 for w in S) for S in (S1[8], S2[8], S1[8] | S2[8])],
       "pm1_form_w8": counts(pm1, 8), "pm1_form_w7": counts(pm1, 7), "equal_coefficient_w7": counts(equal, 7),
       "pm1_form_w8_in_both_sets": sum(pm1(w) for w in S1[8] & S2[8]),
       "pm1_form_w8_classes": pm8_list,
       "pm1_form_w8_logical": (sum(e["outputs"] > 0 for e in pm8_list) if zz is not None else None)}
assert out["equal_coefficient_w8"] == counts(equal, 8)
print(json.dumps(out, indent=1)); json.dump(out, open("pool_two_searches.json", "w"), indent=1)
