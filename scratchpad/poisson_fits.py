"""Poisson-likelihood fits of the correlated CSUM / two-patch memory failure counts with the low-p limit fixed (paper RF-A1,
2026-12-12):

    p_fail = A_k x^n (1 + B x),   x = p / p_th,   n = (D + 1) / 2,   k = CSUM or memory (A per k, p_th and B shared).

At low p the leading term is the weight-(D+1)/2 failure, so the slope in p tends to n; the B x term carries the weight-(D+3)/2
paths that steepen the curves near threshold (a free exponent fits the same data equally well, beta = 1.11-1.13, but carries that
steepening down to p = 1e-3, which the low-p limit does not allow).  Every point with p_fail < 0.1 enters, zero-event ones too.

SAMPLER_PTH: zdsim.FrameSim._rand_nonid put the identity on 4.0% of DEP1 and 0.4% of DEP2 hits until 2026-12-11 (commit fixing
it), so every fitted run saw an effective p of 0.977 p (host and CSUM circuits alike: DEP1 54-56%, DEP2 27-29%, XERR 17-18% of the
noise weight).  Those runs enter the fits at p_eff = SAMPLER_PTH * p; the D = 15 / 17 run (runkit/d17.py, 2026-12-12) used the
fixed sampler and enters at p, so the fitted p_th is at the nominal p.  B is capped at B_MAX: with D = 17 in, the D >= 9 and D >= 13
fits otherwise run to A -> 0, B -> large (the data are steeper than x^n there), which drops the leading term and is optimistic at
low p (paper RF-D2)."""
import math
from collections import defaultdict

import numpy as np
from scipy.optimize import minimize

SAMPLER_PTH = 0.977
B_MAX = 10.0
KEYS = ("cseq", "cbase")


def points(agg, basis="X", Dmin=7, Dmax=99, pmax=None, pscale=1.0):
    """agg[(key, basis, D, p)] = [fails, shots] (corr_csum_fit.load) -> rows (k, D, p, fails, shots)."""
    rows = []
    for (k, b, D, p), (f, s) in agg.items():
        if b != basis or k not in KEYS or D < Dmin or D > Dmax or f / s >= 0.1 or (pmax and p > pmax * (1 + 1e-9)):
            continue
        rows.append((KEYS.index(k), D, p * pscale, f, s))
    return np.array(sorted(rows), float)


def _mu(th, X):
    n = (X[:, 1] + 1) / 2
    lx = np.log(X[:, 2]) - th[2]
    return X[:, 4] * np.exp(th[:2][X[:, 0].astype(int)] + n * lx) * (1 + th[3] * np.exp(lx))


def _nll(th, X):
    mu = _mu(th, X)
    if np.any(mu <= 0):
        return 1e30
    return float(np.sum(mu - X[:, 3] * np.log(mu)))


def _fit_fixedB(X, B):
    f = lambda t: _nll(np.array([t[0], t[1], t[2], B]), X)
    r = minimize(f, np.array([0.0, 0.0, math.log(8e-3)]), method="Nelder-Mead",
                 options=dict(xatol=1e-10, fatol=1e-12, maxiter=80000, maxfev=80000))
    return np.array([*r.x, B])


def fit(X, Bfix=None):
    """-> dict(cseq, cbase, p_th, B, dev, dof, n, se_B, cov, capped).  B free (capped at B_MAX), or fixed at Bfix."""
    capped = False
    if Bfix is not None:
        th = _fit_fixedB(X, Bfix)
    else:
        best = None
        for B0 in (0.0, 1.0, 5.0):
            r = minimize(_nll, np.array([0.0, 0.0, math.log(8e-3), B0]), args=(X,), method="Nelder-Mead",
                         options=dict(xatol=1e-10, fatol=1e-12, maxiter=80000, maxfev=80000))
            if best is None or r.fun < best.fun:
                best = r
        th = best.x
        if th[3] > B_MAX:
            th, capped = _fit_fixedB(X, B_MAX), True
    k, h = 4, 1e-4
    E = np.eye(k)
    if Bfix is not None or capped:
        k, E = 3, np.eye(4)[:3]
    H = np.array([[(_nll(th + h * E[i] + h * E[j], X) - _nll(th + h * E[i] - h * E[j], X) - _nll(th - h * E[i] + h * E[j], X)
                    + _nll(th - h * E[i] - h * E[j], X)) / (4 * h * h) for j in range(k)] for i in range(k)])
    cov = np.linalg.inv(H)
    se_B = float(math.sqrt(cov[3, 3])) if k == 4 else 0.0
    mu, f = _mu(th, X), X[:, 3]
    dev = float(2 * np.sum(np.where(f > 0, f * np.log(np.maximum(f, 1e-300) / mu), 0) - (f - mu)))
    return dict(cseq=math.exp(th[0]), cbase=math.exp(th[1]), p_th=math.exp(th[2]), B=float(th[3]), dev=dev, dof=len(X) - k,
                n=len(X), se_B=se_B, cov=cov.tolist(), th=th.tolist(), capped=capped)


def merge(*aggs):
    out = defaultdict(lambda: [0, 0])
    for a in aggs:
        for k, v in a.items():
            out[k][0] += v[0]; out[k][1] += v[1]
    return out


# the four fits of the footprint: label -> (files, Dmin, pmax); files are keys of FILES
FILES = {"small": "runs/surface/lenore_corr_csum_20261130/corr_csum_tick1.jsonl",
         "d13": "runs/surface/lenore_corr_csum13_20261201/corr_csum13_tick1.jsonl",
         "d15": "runs/surface/runkit_20261211/corr_csum15_tick1.jsonl",
         "d17": "runs/surface/d17_fixed_20261212/d17.jsonl"}
PSCALE = {"small": SAMPLER_PTH, "d13": SAMPLER_PTH, "d15": SAMPLER_PTH, "d17": 1.0}   # old sampler -> effective p
EVERY = ("small", "d13", "d15", "d17")
# alld7 is the fit of the footprint; the other three are checks of the range in D and p (paper RF-D1)
SETS = {"alld7": (EVERY, 7, None), "alld9": (EVERY, 9, None), "p3d9": (EVERY, 9, 3e-3), "hi13": (EVERY, 13, None)}


def set_points(root, lab, basis="X"):
    from corr_csum_fit import load
    fs, Dmin, pmax = SETS[lab]
    P = [points(load(str(root / FILES[f])), basis, Dmin, pmax=pmax, pscale=PSCALE[f]) for f in fs]
    return np.vstack([x for x in P if len(x)])


def all_fits(root, Bfix=None):
    return {lab: fit(set_points(root, lab), Bfix) for lab in SETS}


if __name__ == "__main__":
    import sys
    from pathlib import Path
    root = Path(__file__).resolve().parents[1]
    sys.path[:0] = [str(root), str(root / "scratchpad")]
    for lab, r in all_fits(root).items():
        print(f'"{lab}": ({r["cseq"]:.4f}, {r["cbase"]:.4f}, {r["p_th"]:.4e}, {r["B"]:.3f}),   # n {r["n"]} dev {r["dev"]:.1f}/{r["dof"]} '
              f'B +- {r["se_B"]:.2f}')
