"""Punctured triorthogonal BCH codes of length n = p^2 - 1 at p = 11 and 13 (companion of cyclic_probe.py).

A BCH code with offset b and designed distance delta has the defining set T = union of the p-cyclotomic cosets of
b, b+1, ..., b+delta-2 (mod n).  All offsets b = 0..n-1 and all delta = 2..n are enumerated.  The code is
triorthogonal when its spectral support Z = Z_n minus T satisfies Z and -Z disjoint and no three elements of Z sum
to 0 mod n; every code that is punctured is also checked with qmsd.triorthogonal.is_triorthogonal.  Distinct codes of
dimension dimG >= n/7 + 2 are punctured at k random coordinates on which the code has full rank, for every k >= n/7
with 2 to R checks left (R = 18 at p = 11, 17 at p = 13), and the distance of the shortened code is computed up to 5.
usage: PYTHONPATH=../../../.. python3 bch_probe.py P ATTEMPTS  -> bch_probe_pP.json"""
import sys, json, math, random, time
import numpy as np, galois
from cyc_engine import cyclotomic_cosets, coset_of, alpha_field, generator_matrix, pair_ok, triple_ok
from qmsd.triorthogonal import is_triorthogonal, shorten_matrix
from qmsd.mindist import min_dependent_columns
p, attempts = int(sys.argv[1]), int(sys.argv[2]); n = p * p - 1; R = {11: 18, 13: 17}[p]
GFq, alpha = alpha_field(n, p); GFp = galois.GF(p); kfloor = math.ceil(n / 7)
codes = {}                                     # spectral support -> list of (b, delta)
for b in range(n):
    T = set()
    for delta in range(2, n + 1):
        T |= set(coset_of(b + delta - 2, n, p)); Z = frozenset(range(n)) - T
        if len(Z) < kfloor + 2: break
        if pair_ok(set(Z), n) and triple_ok(set(Z), n): codes.setdefault(Z, []).append((b, delta))
def distance(G, cols0):
    if int(np.linalg.matrix_rank(GFp(G[:, cols0] % p))) != len(cols0): return None
    G0 = np.asarray(shorten_matrix(G, cols0, p)).astype(np.int64) % p
    try: return int(min_dependent_columns(G0, p, d_max=5))
    except ValueError: return 6
out = {"p": p, "n": n, "triorthogonal_bch_codes": len(codes), "dimensions": sorted({len(Z) for Z in codes}),
       "attempts_per_case": attempts, "codes": []}; tot = {}; t0 = time.time(); below = False
for ci, (Z, params) in enumerate(sorted(codes.items(), key=lambda kv: (-len(kv[0]), sorted(kv[0])))):
    dimG = len(Z); G = generator_matrix(sorted(set(range(n)) - Z), n, p, GFq, alpha)
    assert G.shape[0] == dimG and is_triorthogonal(G, p)
    rec = {"dimG": dimG, "offset_delta": params[:4], "spectral_support": sorted(int(z) for z in Z), "cases": {}}
    for k in range(kfloor, dimG - 1):
        if not 2 <= dimG - k <= R: continue
        rng = random.Random(7000 + 1000 * ci + k); hist = {}; skipped = 0
        for _ in range(attempts):
            d = distance(G, sorted(rng.sample(range(n), k)))
            if d is None: skipped += 1
            else: hist[d] = hist.get(d, 0) + 1; tot[d] = tot.get(d, 0) + 1
        need = math.floor((n - k) / k) + 1; below |= bool(hist) and max(hist) >= need
        rec["cases"][str(k)] = {"checks": dimG - k, "needed_d": need, "not_full_rank": skipped,
                                "histogram": {str(d): c for d, c in sorted(hist.items())}}
    out["codes"].append(rec); print(ci, dimG, params[0], {k: v["histogram"] for k, v in list(rec["cases"].items())[:2]}, f"{time.time()-t0:.0f}s", flush=True)
out["total_tested"] = sum(tot.values()); out["histogram_all"] = {str(d): c for d, c in sorted(tot.items())}
out["max_d_all"] = max(tot) if tot else None; out["any_gamma_below_1"] = below
json.dump(out, open(f"bch_probe_p{p}.json", "w"), indent=1)
print({k: out[k] for k in ("triorthogonal_bch_codes", "dimensions", "total_tested", "histogram_all", "max_d_all", "any_gamma_below_1")})
