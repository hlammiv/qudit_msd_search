import sys, json, glob, numpy as np
sys.path.insert(0, sys.argv[1]); cid = sys.argv[2]; w = int(sys.argv[3])
from qmsd.results import load_result_catalog; from qmsd.performance import record_matrices
r = next(x for x in load_result_catalog() if x.artifact_id == cid); p = r.p
G0, H1 = record_matrices(r); G0 = np.asarray(G0) % p; H1 = np.asarray(H1) % p; n = G0.shape[1]
S = set((tuple(c), tuple(v)) for g in glob.glob('stern_w8_seed*.json') for c, v in json.load(open(g)) if len(c) == w)
V = []; T = []
for c, v in S:
    for s in range(1, p):
        x = (np.array(v) * s) % p; e = np.zeros(n, dtype=np.int64); e[list(c)] = x
        assert not np.any(G0 @ e % p); V.append(x); T.append(int((H1 @ e % p != 0).sum()))
V = np.array(V); T = np.array(T)
def ratio(wt):
    wt = np.asarray(wt, float); wt = wt / wt.sum()
    return (T * np.prod(wt[V - 1], axis=1)).sum() / (T * (1 / (p - 1)) ** w).sum()
print('classes', len(S), 'words', len(V), 'weight', w, 'p', p)
for j in range(1, (p - 1) // 2 + 1):
    out = []
    for b in (0.5, 0.9, 1.0):
        wt = np.full(p - 1, (1 - b) / (p - 1)); wt[j - 1] += b / 2; wt[p - j - 1] += b / 2; out.append(round(float(ratio(wt)), 4))
    print('pm bias pair', j, 'ratio at b=0.5, 0.9, 1', out)
k = np.arange(1, p); print('dephasing 1/sin^2 ratio', round(float(ratio(1 / np.sin(np.pi * k / p) ** 2)), 4))
