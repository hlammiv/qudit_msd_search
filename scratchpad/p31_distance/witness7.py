"""Explicit weight-7 logical of [[766,195]]_31: on a line l with 14 outputs, f = delta_l * g, g univariate of
degree 10 vanishing at 10 of the 17 non-output points of l; f in RM_31(40,2) = RM_31(19,2)^perp, so its
restriction to non-outputs is in ker G0; checks G0 e = 0 and Gp e != 0.  usage: witness7.py REC.jsonl G0.txt Gp.txt"""
import sys, json
r = [json.loads(l) for l in open(sys.argv[1]) if l.strip()][0]; p = r["p"]; O = {c - 1 for c in r["puncture_columns_1indexed"]}
def load(fn):
    L = open(fn).read().split(); _, R, n = map(int, L[:3]); v = list(map(int, L[3:])); return [v[i*n:(i+1)*n] for i in range(R)]
G0, Gp = load(sys.argv[2]), load(sys.argv[3])
pt = lambda c: (c % p, c // p)
keep = [c for c in range(p * p) if c not in O]; pos = {c: j for j, c in enumerate(keep)}
lines = [[c for c in range(p*p) if (pt(c)[0] + a * pt(c)[1]) % p == b] for a in range(p) for b in range(p)] + \
        [[c for c in range(p*p) if pt(c)[1] == b] for b in range(p)]
ln = max(lines, key=lambda L: sum(c in O for c in L)); no = [c for c in ln if c not in O]
print("outputs on line", sum(c in O for c in ln), "non-outputs", len(no))
# parametrize line by t = index along list; points on a line are affine in a parameter: use x or y coordinate
par = (lambda c: pt(c)[1]) if len({pt(c)[1] for c in ln}) == p else (lambda c: pt(c)[0])
Z = no[:10]; e = [0] * len(keep)
for c in no[10:]:
    val = 1
    for z in Z: val = val * (par(c) - par(z)) % p
    e[pos[c]] = val
# the Z-logical must also be orthogonal to the full dual-code structure: check directly
s0 = [sum(G0[i][j] * e[j] for j in range(len(e))) % p for i in range(len(G0))]
s1 = [sum(Gp[i][j] * e[j] for j in range(len(e))) % p for i in range(len(Gp))]
print("weight", sum(1 for x in e if x), "G0 e == 0:", not any(s0), "Gp e != 0 (logical):", any(s1))
