"""Swap hill climb (tabu search) on the puncture set S of RM_3(3,5), |S| = 28, keeping n = 215, k = 28,
full rank and d >= 5 (span<=4 words; span-5 words checked at the end by certify215.py), minimising A_5.
Every step evaluates ALL 28 x 215 swaps exactly (delta matrices from ad_engine215) and takes the best
admissible non-tabu swap (ties broken at random; aspiration if it beats the best).  Checkpoints every step.
usage: climb215.py SEED OUT.json HOURS [TABU]"""
import sys, os, json, time
import numpy as np
import ad_engine215 as E
from certify215 import weight_counts
from qmsd.triorthogonal import build_triorthogonal_code
from qmsd.structured_ad import _rref
from qmsd.oracle import load_oracle
from qmsd.structured_ad import _null_space


def g0_of(S0):
    """Rows of RM_3(3,5) vanishing on S (0-indexed), restricted to the survivors: G0 (23 x 215), row-reduced."""
    S0 = np.asarray(sorted(S0)); U0 = np.setdiff1d(np.arange(243), S0)
    N = _null_space(E.GR[:, S0].T, 3)
    R_, piv_ = _rref((N @ E.GR[:, U0]) % 3, 3)
    return np.asarray(R_[:len(piv_)], dtype=np.int64) % 3


def d_ge5(S0):
    return all(v == 0 for v in weight_counts(g0_of(S0), 4).values())

seed, out, hours = int(sys.argv[1]), sys.argv[2], float(sys.argv[3])
tabu_len = int(sys.argv[4]) if len(sys.argv) > 4 else 10
rng = np.random.default_rng(seed)
ref = sorted({c.label: c for c in load_oracle()}["[[215,28,5]]_3"].puncture_columns_1indexed)

if os.path.exists(out):
    st = json.load(open(out))
    rng = np.random.default_rng([seed, st["step"]])
else:
    st = {"seed": seed, "step": 0, "S": [x - 1 for x in ref], "best_A5": None, "best_S": None, "history": [],
          "mismatches": 0, "seconds": 0.0, "tabu": {}}
Sb = np.zeros(243, bool); Sb[st["S"]] = True
t0 = time.time(); base = st["seconds"]
pred = None
while time.time() - t0 < hours * 3600:
    r = E.evaluate(Sb, use4=False)
    A5 = r["A5_span_le4"]
    if r["violations"]:
        raise RuntimeError("violation in current set")
    if pred is not None and pred != A5:
        st["mismatches"] += 1
    if st["best_A5"] is None or A5 < st["best_A5"]:
        st["best_A5"] = A5; st["best_S"] = [int(x) + 1 for x in np.nonzero(Sb)[0]]
        if time.time() - st.get("_last_cert", 0) > 600 or A5 <= st.get("cert_trigger", 930):
            # exact certificate of the full A_5 (all spans) and d by the independent MITM
            S1 = st["best_S"]; code = {"full_rank": E.full_rank([x - 1 for x in S1])}
            wc = weight_counts(g0_of([x - 1 for x in S1]), 5)
            st.setdefault("certified", []).append({"step": st["step"], "A5_le3": A5, "S_1indexed": S1,
                "full_rank": bool(code["full_rank"]), "weights_1to5": {str(k): int(v) for k, v in wc.items()}})
            st["_last_cert"] = time.time()
            print("  CERT", A5, wc, flush=True)
    st["history"].append([st["step"], A5, r["dim_hist"]])
    st["seconds"] = base + time.time() - t0
    st["S"] = [int(x) for x in np.nonzero(Sb)[0]]
    json.dump(st, open(out + ".tmp", "w")); os.replace(out + ".tmp", out)
    print(st["step"], A5, r["dim_hist"], "best", st["best_A5"], round(st["seconds"]), flush=True)

    dA, V, Sidx, Uidx = r["dA"], r["V"], r["Sidx"], r["Uidx"]
    score = np.where(V == 0, dA, 10 ** 9).astype(np.float64)
    tabu = st["tabu"]
    for ii, a in enumerate(Sidx):           # a point that recently entered S may not leave
        if tabu.get(str(int(a)), -1) >= st["step"]:
            score[ii, :] = np.where(A5 + dA[ii, :] < st["best_A5"], score[ii, :], 1e9)
    for jj, b in enumerate(Uidx):           # a point that recently left S may not re-enter
        if tabu.get(str(int(b)), -1) >= st["step"]:
            score[:, jj] = np.where(A5 + dA[:, jj] < st["best_A5"], score[:, jj], 1e9)
    score += rng.random(score.shape) * 0.5   # random tie-break
    order = np.argsort(score, axis=None)
    moved = False
    for flat in order[:200]:
        ii, jj = np.unravel_index(flat, score.shape)
        if score[ii, jj] >= 1e8:
            break
        S2 = Sb.copy(); S2[Sidx[ii]] = False; S2[Uidx[jj]] = True
        if not E.full_rank(np.nonzero(S2)[0]):
            continue
        if not d_ge5(np.nonzero(S2)[0]):          # span-4/5 words of weight <= 4 (not tracked by the deltas)
            st["d_rejects"] = st.get("d_rejects", 0) + 1
            continue
        a, b = int(Sidx[ii]), int(Uidx[jj])
        Sb = S2; pred = A5 + int(dA[ii, jj])
        tabu[str(b)] = st["step"] + tabu_len; tabu[str(a)] = st["step"] + tabu_len
        moved = True
        break
    if not moved:
        raise RuntimeError("no admissible move")
    st["step"] += 1
