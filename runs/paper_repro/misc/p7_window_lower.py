"""Lower edge of the open window of unweighted punctured RM_7(7,4) codes: d <= 18 for every set of k >= 3 outputs.

The dual of RM_7(7,4) is RM_7(16,4), whose minimum-weight words have weight 21 and are supported on three parallel
lines of a plane: c(x) = prod_{j=1..4} (L(x) - b_j) on the plane, with L a linear form and b_1..b_4 distinct, vanishes
on four of the seven lines L = const and is constant and nonzero on each of the other three.  If such a word contains
t outputs, its part on the kept qudits is a logical operator of weight 21 - t.  Any three outputs lie in a plane, and
in that plane some direction puts them on three different parallel lines (two points share a line only in the
direction joining them, which excludes at most 3 of the 8 directions), so t >= 3 and d <= 18 for every output set.
gamma < 1 needs d > n/k = (2401 - k)/k, so it is impossible for k <= 126.
Checks: (1) the word is orthogonal to all 326 monomials of RM_7(7,4), for every choice of three lines in one
direction of a coordinate plane; (2) for all C(49,3) triples of points of AG(2,7) a direction with three different
parallel lines exists, and the number of such directions is 5 for non-collinear and 7 for collinear triples;
(3) the largest k with 18 <= (2401 - k)/k.
usage: python3 p7_window_lower.py -> p7_window_lower.json"""
import json, itertools
p, m, r = 7, 4, 7
monos = [e for e in itertools.product(range(p), repeat=m) if sum(e) <= r]; assert len(monos) == 326
# (1) words on the plane x1 = x2 = 0 with L = x3: lines x3 = v, v in V (three values), points (0, 0, v, x4)
ok = 0
for V in itertools.combinations(range(p), 3):
    B = [b for b in range(p) if b not in V]
    c = {v: (v - B[0]) * (v - B[1]) * (v - B[2]) * (v - B[3]) % p for v in V}; assert all(c.values())
    for e in monos:
        s = sum(c[v] * pow(0, e[0], p) * pow(0, e[1], p) * pow(v, e[2], p) * pow(x4, e[3], p) for v in V for x4 in range(p)) % p
        assert s == 0, (V, e)
    ok += 1
# (2) all triples of AG(2,7)
dirs = [(1, a) for a in range(p)] + [(0, 1)]                      # the 8 directions of the plane
def line_id(P, d): return (d[0] * P[1] - d[1] * P[0]) % p          # which line of direction d contains P
pts = list(itertools.product(range(p), repeat=2)); good_counts = {}
for T in itertools.combinations(pts, 3):
    g = sum(len({line_id(P, d) for P in T}) == 3 for d in dirs)
    collinear = any(len({line_id(P, d) for P in T}) == 1 for d in dirs)
    good_counts.setdefault("collinear" if collinear else "non_collinear", set()).add(g)
assert good_counts == {"collinear": {7}, "non_collinear": {5}}
kmax = max(k for k in range(3, 327) if 18 <= (p ** m - k) / k)
out = {"dual_min_weight": 21, "words_checked_orthogonal_to_RM_7(7,4)": ok, "monomials": len(monos),
       "triples_checked": len(pts) * (len(pts) - 1) * (len(pts) - 2) // 6,
       "good_directions": {k: sorted(v) for k, v in good_counts.items()}, "distance_bound": 18,
       "gamma_ge_1_for_k_up_to": kmax, "open_window": [kmax + 1, 312]}
print(json.dumps(out, indent=1)); json.dump(out, open("p7_window_lower.json", "w"), indent=1)
