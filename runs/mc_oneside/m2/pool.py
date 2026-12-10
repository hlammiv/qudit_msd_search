"""Pool one-sided MC checkpoints for an m=2 code across machines.  With N accepted blocks and no failed block,
eps_out < 3/N at 95% (rule of three).  usage: pool.py LABEL EPS CKPT.json..."""
import sys, json
lab, eps = sys.argv[1], float(sys.argv[2]); S = N = F = 0
for f in sys.argv[3:]:
    st = json.load(open(f)); S += st["done"]; N += st["acc"]; F += st["blk"]
print(f"{lab} eps={eps}: {len(sys.argv)-3} seeds, {S:.3g} shots, {N} accepted, {F} failed blocks, "
      f"eps_out < {3/N if N and not F else float('nan'):.4f}, purifies: {bool(N and not F and 3/N < eps)}")
