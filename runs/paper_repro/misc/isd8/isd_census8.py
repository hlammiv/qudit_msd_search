"""One Stern 2+2 ISD 'search' on the 402-column class block of [[1746,270,7]]_7: ITERS iterations,
collect every distinct projective word of weight <= 8 (canonical: leading coefficient 1).
Checkpoints every 200 iterations to OUT (resume-safe).  usage: isd_census8.py BLOCK.npz SEED ITERS OUT.json
isd_fp.py is a verbatim copy of scratchpad/routes/isd/isd_fp.py."""
import sys, os, json, time, numpy as np
from isd_fp import stern_iteration, list_size, verify_word
blk, seed, iters, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
z = np.load(blk); H = np.asarray(z["H"], dtype=np.int64) % 7; p = 7
state = {"seed": seed, "iters_done": 0, "words": {}, "seconds": 0.0}
if os.path.exists(out):
    state = json.load(open(out))
rng = np.random.default_rng([seed, state["iters_done"]])   # deterministic per resume point
t0 = time.time(); base = state["seconds"]
z1 = z2 = 190
while state["iters_done"] < iters:
    words, info = stern_iteration(H, p, 8, rng, t1=2, t2=2, z1=z1, z2=z2)
    for s, c in words:
        ok, wt = verify_word(H, p, s, c)
        assert ok
        state["words"][",".join(map(str, s)) + "|" + ",".join(map(str, c))] = len(s)
    state["iters_done"] += 1
    if state["iters_done"] % 200 == 0 or state["iters_done"] == iters:
        state["seconds"] = base + time.time() - t0; state["params"] = info
        json.dump(state, open(out + ".tmp", "w")); os.replace(out + ".tmp", out)
        if state["iters_done"] % 200 == 0:
            rng = np.random.default_rng([seed, state["iters_done"]])
ws = list(state["words"].values())
print(seed, state["iters_done"], {w: ws.count(w) for w in sorted(set(ws))}, round(state["seconds"]), flush=True)
