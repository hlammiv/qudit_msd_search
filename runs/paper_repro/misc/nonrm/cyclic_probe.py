"""Punctured triorthogonal cyclic codes of length n = p^2 - 1 at p = 11 and 13: distance at the density gamma < 1 needs.

A cyclic code with spectral support Z (Z_n minus the defining set) is triorthogonal when Z and -Z are disjoint and no
three elements of Z sum to 0 mod n (cyc_engine.py, cyc_search.py; each code used here is also checked with
qmsd.triorthogonal.is_triorthogonal).  We take a maximal such Z found by a randomized greedy search (seed 12345) and
subcodes of it of dimension dimG, puncture k random coordinates on which the code has full rank, and compute the
distance d of the shortened code up to 5 (6 means d >= 6).  gamma < 1 needs d > (n - k)/k, so k >= n/7 is required for
any d <= 6; all such k with between 2 and R checks left are tried (R = 18 at p = 11, 17 at p = 13, the limit of the
distance routine).  Results are written after every (dimG, k) pair and a rerun resumes.
usage: PYTHONPATH=../../../.. python3 cyclic_probe.py P ATTEMPTS  -> cyclic_probe_pP.json"""
import sys, os, json, math, random, time
import numpy as np, galois
from cyc_engine import cyclotomic_cosets, alpha_field, generator_matrix, defining_set_from_cosets
from cyc_search import neg_pairing, maximal_triple_free_greedy
from qmsd.triorthogonal import is_triorthogonal, shorten_matrix
from qmsd.mindist import min_dependent_columns
p, attempts = int(sys.argv[1]), int(sys.argv[2]); n = p * p - 1; R = {11: 18, 13: 17}[p]
out_path = f"cyclic_probe_p{p}.json"
cos = cyclotomic_cosets(n, p); GFq, alpha = alpha_field(n, p); pairs, _ = neg_pairing(cos, n)
Z = maximal_triple_free_greedy(pairs, n, random.Random(12345), restarts=120)
Zcosets = [c for c in cos if set(c) <= set(Z)]; assert defining_set_from_cosets(Zcosets) == set(Z)
def subcode(dimG):
    sub, tot = [], 0
    for c in sorted(Zcosets, key=lambda c: (-len(c), c)):
        if tot + len(c) <= dimG: sub.append(c); tot += len(c)
    return sub if tot == dimG else None
GFp = galois.GF(p)
def distance(G, cols0):
    if int(np.linalg.matrix_rank(GFp(G[:, cols0] % p))) != len(cols0): return None
    G0 = np.asarray(shorten_matrix(G, cols0, p)).astype(np.int64) % p
    try: return int(min_dependent_columns(G0, p, d_max=5))
    except ValueError: return 6
out = json.load(open(out_path)) if os.path.exists(out_path) else {"p": p, "n": n, "max_triorthogonal_dim": len(Z),
      "spectral_support": sorted(int(z) for z in Z), "attempts_per_pair": attempts, "pairs": {}}
assert out["attempts_per_pair"] == attempts
rng = random.Random(2024); kfloor = math.ceil(n / 7); t0 = time.time()
for dimG in range(len(Z), kfloor + 1, -1):
    sub = subcode(dimG)
    if sub is None: continue
    G = generator_matrix(sorted(set(range(n)) - defining_set_from_cosets(sub)), n, p, GFq, alpha)
    if G.shape[0] != dimG or not is_triorthogonal(G, p): continue
    for k in range(kfloor, dimG - 1):
        key = f"{dimG},{k}"
        if not 2 <= dimG - k <= R: continue
        if key in out["pairs"]:
            rng = random.Random(2024 + 1000 * dimG + k); continue          # resume: reseed per pair
        rng = random.Random(2024 + 1000 * dimG + k); hist = {}; skipped = 0
        for _ in range(attempts):
            d = distance(G, sorted(rng.sample(range(n), k)))
            if d is None: skipped += 1
            else: hist[d] = hist.get(d, 0) + 1
        out["pairs"][key] = {"dimG": dimG, "k": k, "checks": dimG - k, "needed_d": math.floor((n - k) / k) + 1,
                             "tested": sum(hist.values()), "not_full_rank": skipped,
                             "histogram": {str(d): c for d, c in sorted(hist.items())}, "max_d": max(hist) if hist else None}
        json.dump(out, open(out_path, "w"), indent=1)
        print(key, out["pairs"][key]["histogram"], f"{time.time()-t0:.0f}s", flush=True)
tot = {}
for v in out["pairs"].values():
    for d, c in v["histogram"].items(): tot[d] = tot.get(d, 0) + c
out["total_tested"] = sum(tot.values()); out["histogram_all"] = dict(sorted(tot.items())); out["max_d_all"] = max(int(d) for d in tot)
out["any_gamma_below_1"] = any(v["max_d"] is not None and v["max_d"] >= v["needed_d"] for v in out["pairs"].values())
json.dump(out, open(out_path, "w"), indent=1); print({k: out[k] for k in ("total_tested", "histogram_all", "max_d_all", "any_gamma_below_1")})
