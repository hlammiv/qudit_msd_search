"""Independent exact certificate for a punctured RM_3(3,5) code [[243-|S|, |S|, d]]_3:
builds G0 with qmsd.triorthogonal.build_triorthogonal_code (the repo's master builder; also reports full rank),
then counts EVERY word of ker(G0) (= the quantum code's G0^perp) of weight 1..5 by an exhaustive meet-in-the-middle
with exact integer syndrome keys (3^rows < 2^63; no hashing), unique split left = smallest floor(w/2) positions.
No geometry / flats are used, so this is independent of ad_engine215 and of qmsd.structured_ad.
Optionally cross-checks d with qmsd.mindist.min_dependent_columns.
usage: certify215.py SET.json [--mindist]      (SET.json has key "S_1indexed": [...])
       certify215.py ref [--mindist]           (the reference set of qmsd.oracle)"""
import sys, json, time, itertools
import numpy as np
from qmsd.triorthogonal import build_triorthogonal_code

P = 3


def weight_counts(H, wmax=5):
    H = np.asarray(H, dtype=np.int64) % P
    r, n = H.shape
    assert r <= 39
    pow3 = (P ** np.arange(r)).astype(np.int64)
    counts = {}
    for w in range(1, wmax + 1):
        t1 = w // 2; t2 = w - t1
        # left table: all t1-subsets x patterns
        if t1 > 0:
            cmb = np.array(list(itertools.combinations(range(n), t1)), dtype=np.int64).reshape(-1, t1)
            pats = np.array(list(itertools.product(range(1, P), repeat=t1)), dtype=np.int64).reshape(-1, t1)
            Lc = np.repeat(cmb, len(pats), 0); Lf = np.tile(pats, (len(cmb), 1))
            syn = np.zeros((len(Lc), r), dtype=np.int64)
            for i in range(t1):
                syn += H.T[Lc[:, i]] * Lf[:, i:i + 1]
            Lk = (syn % P) @ pow3
            order = np.argsort(Lk, kind="stable"); Lks = Lk[order]; Lmax = Lc[order, -1]
        total = 0
        pats2 = np.array(list(itertools.product(range(1, P), repeat=t2)), dtype=np.int64).reshape(-1, t2)
        for a in range(n):                       # right half chunked by its smallest position a
            if t2 > 1:
                tails = np.array(list(itertools.combinations(range(a + 1, n), t2 - 1)), dtype=np.int64)
                if tails.size == 0:
                    continue
                tails = tails.reshape(-1, t2 - 1)
                Rc = np.concatenate([np.full((len(tails), 1), a), tails], 1)
            else:
                Rc = np.array([[a]], dtype=np.int64)
            Rc = np.repeat(Rc, len(pats2), 0); Rf = np.tile(pats2, (len(Rc) // len(pats2), 1))
            syn = np.zeros((len(Rc), r), dtype=np.int64)
            for i in range(t2):
                syn += H.T[Rc[:, i]] * Rf[:, i:i + 1]
            negk = ((P - syn % P) % P) @ pow3
            if t1 == 0:
                total += int((negk == 0).sum()); continue
            lo = np.searchsorted(Lks, negk, "left"); hi = np.searchsorted(Lks, negk, "right")
            for j in np.nonzero(hi > lo)[0]:
                total += int((Lmax[lo[j]:hi[j]] < a).sum())
        counts[w] = total
    return counts


if __name__ == "__main__":
    t0 = time.time()
    if sys.argv[1] == "ref":
        from qmsd.oracle import load_oracle
        S = sorted({c.label: c for c in load_oracle()}["[[215,28,5]]_3"].puncture_columns_1indexed)
        src = "qmsd.oracle [[215,28,5]]_3"
    else:
        rec = json.load(open(sys.argv[1])); S = sorted(rec["S_1indexed"]); src = sys.argv[1]
    code = build_triorthogonal_code(3, 5, 3, S)
    G0 = np.asarray(code["G0"]).astype(np.int64) % P
    from qmsd.structured_ad import _rref          # plain F_p row reduction (keeps keys < 2^63)
    R_, piv_ = _rref(G0, P); G0 = np.asarray(R_[:len(piv_)], dtype=np.int64) % P
    out = {"source": src, "S_1indexed": S, "n": int(code["n"]), "k": int(code["k"]), "full_rank": bool(code["full_rank"]),
           "G0_shape": list(G0.shape)}
    wc = weight_counts(G0, 5)
    out["weight_counts_1to5"] = wc
    out["d_ge_5"] = all(wc[w] == 0 for w in range(1, 5))
    out["A5"] = wc[5]
    out["seconds_mitm"] = round(time.time() - t0, 1)
    if "--mindist" in sys.argv:
        from qmsd.mindist import min_dependent_columns
        t1 = time.time()
        out["mindist_d"] = int(min_dependent_columns(G0, 3))
        out["seconds_mindist"] = round(time.time() - t1, 1)
    print(json.dumps(out))
