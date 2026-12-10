"""Monte Carlo for the small codes (same noise model as the paper: each input gets Z^j w.p. eps, j uniform
nonzero; accept iff G0 e = 0; output i fails iff H1[i].e != 0).  Own implementation (not qmsd.mc_distill).
  direct: i.i.d. shots; records accepted, total failed outputs H, sum of squares of per-block failures (for an
          honest ratio-estimator error on eps_out_avg = H/(k*acc)), and failed blocks.
  strat:  stratified by error weight w: for each w=1..n draw S uniform weight-w errors; combine with the exact
          Binomial(n, eps) weights.  Same estimand, far smaller variance when eps_out is tiny.
Checkpointed (OUT.ckpt.json holds totals + RNG state).
usage: mc_small.py CODE MODE EPS SHOTS SEED OUT.json     (CODE e.g. '[[18,5,4]]_23'; for strat SHOTS is per weight)"""
import sys, os, json, math, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
name, mode, eps, shots, seed, out = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(float(sys.argv[4])), int(sys.argv[5]), sys.argv[6]
mats = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), "small_mats.npz"))
key = name.replace("[", "").replace("]", "").replace(",", "_")
G0, H1, p = mats[key + "_G0"], mats[key + "_H1"], int(mats[key + "_p"])
r, n = G0.shape; k = H1.shape[0]
rng = np.random.default_rng(seed); ck = out + ".ckpt.json"; B = 200_000
def run_batch(j):
    ok = ~((j @ G0.T) % p).any(axis=1)
    h = ((j[ok] @ H1.T) % p != 0).sum(axis=1)
    return int(ok.sum()), h
if mode == "direct":
    st = {"done": 0, "acc": 0, "H": 0, "H2": 0, "blk": 0}
    if os.path.exists(ck): st = json.load(open(ck)); rng.bit_generator.state = st.pop("rng")
    while st["done"] < shots:
        b = min(B, shots - st["done"])
        j = np.where(rng.random((b, n)) < eps, rng.integers(1, p, size=(b, n)), 0)
        a, h = run_batch(j)
        st["acc"] += a; st["H"] += int(h.sum()); st["H2"] += int((h * h).sum()); st["blk"] += int((h > 0).sum()); st["done"] += b
        if (st["done"] // B) % 100 == 0 or st["done"] >= shots:
            json.dump(dict(st, rng=rng.bit_generator.state), open(ck + ".tmp", "w")); os.replace(ck + ".tmp", ck)
    N, A = st["done"], st["acc"]; pa = A / N; R = st["H"] / (k * A)
    # ratio estimator R = sum h / (k sum a): var ~ E[(h - kRa)^2] / (N (k E[a])^2)
    var_num = (st["H2"] - 2 * k * R * st["H"] + k * k * R * R * A) / N
    res = dict(st, P_acc=pa, P_acc_err=math.sqrt(pa * (1 - pa) / N), eps_out_avg=R,
               eps_out_avg_err=math.sqrt(max(var_num, 0) / (N * (k * pa) ** 2)), eps_out_block=st["blk"] / A)
else:
    lp = [math.lgamma(n + 1) - math.lgamma(w + 1) - math.lgamma(n - w + 1) + w * math.log(eps) + (n - w) * math.log1p(-eps) for w in range(n + 1)]
    pi = [math.exp(x) for x in lp]
    st = {"w": 1, "per_w": {}}
    if os.path.exists(ck): st = json.load(open(ck)); rng.bit_generator.state = st.pop("rng")
    while st["w"] <= n:
        w = st["w"]; acc = H = H2 = 0; done = 0
        while done < shots:
            b = min(B, shots - done)
            pos = np.argsort(rng.random((b, n)), axis=1)[:, :w]
            j = np.zeros((b, n), dtype=np.int64); np.put_along_axis(j, pos, rng.integers(1, p, size=(b, w)), axis=1)
            a, h = run_batch(j); acc += a; H += int(h.sum()); H2 += int((h * h).sum()); done += b
        st["per_w"][str(w)] = {"S": shots, "acc": acc, "H": H, "H2": H2}; st["w"] += 1
        json.dump(dict(st, rng=rng.bit_generator.state), open(ck + ".tmp", "w")); os.replace(ck + ".tmp", ck)
    # P_acc = pi0 + sum pi_w a_w ; F = sum pi_w f_w (f_w = E[h]/k per weight-w shot) ; eps_out = F / P_acc
    Pa = pi[0]; F = 0.0; vPa = vF = cov = 0.0
    for w in range(1, n + 1):
        d = st["per_w"][str(w)]; S = d["S"]; a = d["acc"] / S; f = d["H"] / (k * S)
        va = a * (1 - a) / S; vf = (d["H2"] / k ** 2 / S - f * f) / S; c = (d["H"] / k / S - a * f) / S  # h>0 implies accepted
        Pa += pi[w] * a; F += pi[w] * f; vPa += pi[w] ** 2 * va; vF += pi[w] ** 2 * vf; cov += pi[w] ** 2 * c
    R = F / Pa; vR = (vF - 2 * R * cov + R * R * vPa) / Pa ** 2
    res = {"per_w": st["per_w"], "shots_per_weight": shots, "P_acc": Pa, "P_acc_err": math.sqrt(vPa), "eps_out_avg": R, "eps_out_avg_err": math.sqrt(max(vR, 0))}
res.update(code=name, mode=mode, eps=eps, seed=seed, n=n, k=k, p=p)
json.dump(res, open(out, "w"), indent=1); print(json.dumps({x: res[x] for x in ("code", "mode", "eps", "P_acc", "P_acc_err", "eps_out_avg", "eps_out_avg_err")}), flush=True)
