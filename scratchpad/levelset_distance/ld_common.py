"""Shared loaders for the level-set distance work (scratchpad/levelset_distance/).

Grid convention (same as qmsd.reedmuller.points): point index = x0 + p*x1 + p^2*x2 + p^3*x3.
All field arithmetic is exact: powers come from a table built with Python pow(), never np.power.
"""
import json, itertools, numpy as np

SRC = {13: "runs/rm_m4/p13_levelset_q4.json", 19: "runs/rm_m4/p19_levelset_q4.json"}
M4 = 4


def powtab(p):
    return np.array([[pow(x, k, p) for k in range(p)] for x in range(p)], dtype=np.int64)


def grid(p):
    idx = np.arange(p ** M4)
    return np.stack([(idx // p ** i) % p for i in range(M4)], axis=1).astype(np.int64)   # N x 4


def eval_tensor(coef_by_mono, p):
    """Evaluate sum_e c_e x^e on the whole grid by mode products; returns flat array (grid order)."""
    POW = powtab(p)
    C = np.zeros((p,) * M4, dtype=np.int64)              # axes (e3, e2, e1, e0)
    for e, c in coef_by_mono:
        C[e[3], e[2], e[1], e[0]] = (C[e[3], e[2], e[1], e[0]] + c) % p
    T = C
    for ax in range(M4):                                 # contract exponent axis -> point axis, one at a time
        T = np.tensordot(POW, T, axes=([1], [ax]))      # new axis 0 = point coordinate
        T = np.moveaxis(T, 0, ax) % p
    return T.reshape(-1)                                 # (x3, x2, x1, x0) C-order = grid order


def load(p, root="."):
    b = json.load(open(f"{root}/{SRC[p]}"))["best"]
    assert b["p"] == p
    O = np.array(sorted(c - 1 for c in b["puncture_columns_1indexed"]))
    mons = [tuple(e) for e in b["cubic_monomials"]]
    gv = eval_tensor(list(zip(mons, b["cubic_coeffs"])), p)
    gv = (gv - b["level"]) % p
    inO = np.zeros(p ** M4, dtype=bool); inO[O] = True
    assert np.array_equal(gv == 0, inO), "zero set of g - level differs from O"
    return {"p": p, "r": b["r"], "k": b["k"], "O": O, "inO": inO, "g": gv, "g_mons": mons,
            "g_coef": b["cubic_coeffs"], "level": b["level"]}


def monos(p, deg):
    return [e for e in itertools.product(range(p), repeat=M4) if sum(e) <= deg]


def directions(p, m):
    """Normalised directions of F_p^m: first nonzero coordinate = 1."""
    return [np.array(v) for v in itertools.product(range(p), repeat=m)
            if any(v) and v[next(i for i, x in enumerate(v) if x)] == 1]
