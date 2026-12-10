# Distance of the quartic level-set codes at p = 13 and p = 19 (2026-12-09)

Codes: G = RM_p(r,4), O = Z(g) for the stored quartic g (runs/rm_m4/p{13,19}_levelset_q4.json), code =
RM(r,4) punctured at O.  A kernel word e on N = F_p^4 \ O is the same thing as a word u of the dual
RM(t0,4), t0 = 4(p-1)-r-1, restricted to N, and v := g*e = g*u is a word of D := RM(t0+4,4) vanishing on O.

**Exact reformulation.**  e is a kernel word iff v in D, v|_O = 0 and sum_x v(x) psi_c(x) = 0 for every
c in G0 = {c in RM(r,4): c|_O = 0}, psi_c = c/g on N, 0 on O.  The rows g*RM(r-4,4) of G0 give exactly
v in D (the published bound d >= d(D)); the remaining dim G0 - dim RM(r-4) checks (177 at p = 13,
1382 at p = 19) are what the old bound ignores.  A single verified c in G0 with sum v psi_c != 0 rules a
candidate v out with exact arithmetic.

## Results

| p | D | old | new rigorous | upper | method |
|---|---|---|---|---|---|
| 13 | RM_13(36,4) = line code of AG(4,13) | 13 | **25** | 33 | weight-13 and weight-24 words of D excluded |
| 19 | RM_19(52,4) | 57 | **72** | 96 | all weight-57 words of D excluded |

Weight structure of D used (all published, q prime):
* min-weight words (DGM 1970; Leducq 2012): p = 13: c 1_L, L a line; p = 19: kappa prod_{16}(l - w_j) on a
  plane = 3 parallel lines with constants c_i = kappa / prod_{k != i}(y_i - y_k).
* second weight (Rolland 2010, Thm 3.8): p = 13 (a = 3, b = 0): 2(q-1) = 24; p = 19 (a = 2, b = 16):
  (q-1)(q-b+1) = 72.  So no word of D has weight in (13,24) resp. (57,72).
* second-weight words (Leducq 2013, Thm 2.4 for b = 0): p = 13 supports are two lines minus two points
  (parallel pair minus a transversal, or intersecting pair minus the meeting point).  All words of the
  line code supported on <= 2 lines are (derived here, checked by control_formulas.py):
  c 1_L; c1 1_L1 + c2 1_L2 (any two lines; v(X) = c1 + c2 at a meeting point); for L1 || L2 also
  (a1 + lam) on L1, (a2 - lam) on L2 with lam affine, lam(dir) = 1.  lines13.py excludes all of them
  (weights 13, 24, 25, 26).  Hence d >= 25 at p = 13.
* p = 19: planar57_19.py excludes every min-weight word (every plane, parallel class, triple of O-free lines:
  second divided difference of the line sums must vanish).  Hence d >= 72.

Checks: g0_checks.py builds 24 random elements of G0 by blocked elimination mod p (exact float32/64 BLAS),
re-verifies E c = 0 exactly and that c vanishes on O; dim G0 = M - k confirms full rank of O again
(1542 at p = 13, 10233 at p = 19).  controls.py: the stored weight-33 witness passes all 24 checks, a
perturbed copy fails.  Control runs with 2-5 checks (p = 13) / 3 checks (p = 19) produce the expected
random survivor counts, so the detectors work.

## Towards d = 33 at p = 13 (one lemma short)

The computation already excludes every v supported on <= 2 lines, i.e. every weight <= 26 word *and*
every heavier word on two lines.  So **d = 33 follows from**

> Lemma A. A word of the line code RM_13(36,4) of weight <= 32 = 3t - 1 (t = p - 2 = 11) is supported on
> at most two lines.

Proved parts (elementary, any p, t = p - 2; v is orthogonal to RM(t,4)):
1. Free-point lemma: if S \ {P} is covered by t hyperplanes avoiding P then v(P) = 0 (product of the
   hyperplane equations is a degree-t test function).
2. |S| <= 2t + 1 = 23: pairing points of S \ {P} on distinct lines through P gives t hyperplanes unless a
   line through P has t + 1 more points, i.e. P lies on a full line in S; so S is one line (two lines
   need 25 points).  (Equivalently Rolland's W2 = 24.)
3. If some line contains >= 11 points of S (|S| <= 32): any P off it is free unless a second line through
   P carries >= 12 points; the rest (<= 10 points) is then free.  So S is in two lines.
Open part: |S| in [25,32] with every line meeting S in <= 10 points.  This is exactly the Cayley-Bacharach
range "3t - 1 points fail to impose independent conditions on degree-t hypersurfaces => t + 2 collinear
or 2t + 2 on a conic" (2t + 2 = 24 points on a conic over F_13 means two lines with >= 12 points).
The extremal example is the planar "odd" word on three concurrent lines, weight 3(p-2) = 33 = 3t, the
affine analogue of Bagchi's 3p - 3 word in PG(2,p), so the range is sharp.  Routes: (i) a char-p,
P^n version of the planar Cayley-Bacharach statement (Ellia-Peskine type; not verified in the
literature here); (ii) induction on t using v -> l_H v (orthogonal to RM(t-1)), plus a finite check of
words supported on 3 lines; (iii) affine adaptation of Adriaensen-Denaux (their projective bound for
q = 13 is only 2(q+1) = 28).

## Upper bounds are optimal among planar parallel-line words

A line not contained in O meets the quartic in <= 4 points, so a non-full line costs >= p - 4 in a
planar dual word.  p = 13: 5-line words; a plane without a full line of the word's class costs >= 45 > 33;
planes through full lines were searched exhaustively (levelset_upper.py): 33 is the planar optimum.
p = 19: 7-line words, >= 7*15 = 105 without a full line, exhaustive through full lines gives 96.  Improving
the upper bounds needs non-planar dual words (quotient circuits of RM(t0,3) through >= 2 full lines of one
direction), which the 20 (p = 13) / 26 (p = 19) full lines of O make unlikely.

## Remaining gap and cost

* p = 13: [25, 33].  Only Lemma A is missing (math, no big compute).  Weight-25..32 words that are not on
  two lines do not exist if Lemma A holds; the 2-line part is already computed.
* p = 19: [72, 96].  Next step = second-weight words (Leducq 2013 Thm 2.3): 4 parallel lines minus a
  transversal (feasible: ~3e10 4-subsets, same scan as planar57) and 4 concurrent lines minus the centre
  (~1e13 (point, plane, 4-subset) configurations: needs a smarter exclusion).  Above 76 the weights of
  RM_19(52,4) are not classified (Leducq 2015 does not cover b >= q/2 + 2), so a proof of d = 96 by this
  route is out of reach; heuristically only words coming from the dual code survive 1382 random-like
  checks, which suggests d = 96.
