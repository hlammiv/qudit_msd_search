# Codes that are not Reed-Muller codes (Sec. "Small punctured Reed-Muller codes" of the paper)

Records for the two statements on families outside the affine grid.

## One-point algebraic-geometry codes

`ag_probe.py` -> `ag_probe.json` (45 s). Curves y^2 = f(x) with one point at infinity: all nonsingular
y^2 = x^3 + a x + b over F_7, F_11, F_13 (42, 110, 156 curves) and all monic squarefree quintics over F_7
(14,406 curves, genus 2). For every alpha >= 2 for which the evaluation code of L(alpha P) has dimension at least 2
and is not the whole space, the triorthogonality conditions (pair and triple sums) are checked on the basis x^i y^j.

| family | curves | codes tested | triorthogonal | triorthogonal with y in the code |
|---|---|---|---|---|
| elliptic, p = 7 | 42 | 230 | 0 | 0 |
| elliptic, p = 11 | 110 | 1,045 | 0 | 0 |
| elliptic, p = 13 | 156 | 1,794 | 0 | 0 |
| genus 2, p = 7 | 14,406 | 102,333 | 84 | 0 |

The 84 exceptions are the codes spanned by 1 and x (alpha = 2, 3) on the 42 genus-2 curves with 14 affine points, where
every x in F_7 carries two points: a Reed-Solomon code with each column repeated.

## Punctured cyclic codes of length p^2 - 1

`cyclic_probe.py P ATTEMPTS` -> `cyclic_probe_pP.json`, log `cyclic_probe_pP.log` (run with `PYTHONPATH=../../../..`,
p = 11 with 600 attempts per case and p = 13 with 200). `cyc_engine.py` and `cyc_search.py` are the helper modules
(cyclotomic cosets, generator matrices, the search for a maximal spectral support with no pair or triple summing to 0).
The maximal triorthogonal cyclic codes found have dimension 30 at p = 11 and 51 at p = 13, against 28 and 36 for
RM_11(6,2) and RM_13(7,2). For each subcode dimension and each number k >= n/7 of punctured coordinates with 2 to 18
(17 at p = 13) checks left, random puncture sets on which the code has full rank are drawn and the distance of the
shortened code is computed up to 5. The json holds the histogram for every case; `max_d_all` is the largest distance
found and `any_gamma_below_1` says whether any set reached the distance that gamma < 1 needs.

| p | n | maximal dimension | cases (dimension, k) | puncture sets tested | d = 1 | d = 2 | d >= 3 |
|---|---|---|---|---|---|---|---|
| 11 | 120 | 30 | 36 | 13,010 | 11,871 | 1,139 | 0 |
| 13 | 168 | 51 | 296 | 10,154 | 10,141 | 13 | 0 |

In total 23,164 puncture sets, none with distance above 2, against the d >= 3 to 7 that gamma < 1 needs at these k.

## BCH codes

`bch_probe.py P ATTEMPTS` -> `bch_probe_pP.json` (p = 11 with 1,500 attempts per case, p = 13). All offsets and designed
distances are enumerated. At p = 11 two triorthogonal BCH codes have enough dimension to be punctured at k >= n/7 with
at least two checks left (dimension 21, offsets 0 and 47, designed distance 75); 5,975 random puncture sets at k = 18
and 19 give d = 1 in 1,973 and d = 2 in 4,002, against the d >= 6 that gamma < 1 needs there. At p = 13 no
triorthogonal BCH code has dimension 26 or more. With the cyclic codes above this makes 29,139 puncture sets.

