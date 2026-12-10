"""Positive controls for the psi-checks: the stored upper-bound witness e (a genuine kernel word) must give
sum_x g(x)e(x) psi_j(x) = 0 for every j; a direct line sum must match the bincount convention.
usage: controls.py g0_pP.npz WITNESS.json"""
import sys, json, numpy as np
from ld_common import load, grid
Z = np.load(sys.argv[1]); psi = Z["psi"].astype(np.int64); p = int(Z["p"])
D = load(p, root="../.."); W = json.load(open(sys.argv[2]))
idx = np.array(W["witness_points_off_O_0based_grid"]); co = np.array(W["coefficients"])
assert not D["inO"][idx].any()
v = (D["g"][idx] * co) % p
print("witness: sum v psi_j =", ((psi[:, idx] * v) % p).sum(1) % p)
# a perturbed witness must fail
v2 = v.copy(); v2[0] = (v2[0] + 1) % p
print("perturbed witness:", ((psi[:, idx] * v2) % p).sum(1) % p)
P = grid(p); rng = np.random.default_rng(1)
x0 = rng.integers(0, p, 4); d = np.array([0, 1, 3, 2])
pts = [(x0 + s * d) % p for s in range(p)]; ii = [int(sum(int(c) * p ** i for i, c in enumerate(q))) for q in pts]
print("direct line sum A(L):", psi[:, ii].sum(1) % p)
