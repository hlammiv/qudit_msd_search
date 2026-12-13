# Measurement-based (HHPW) distillation over Z_{2^k}: γ ≈ 1.42 at order 7 with ≈ 2.1k qudits

*2026-10-20/21.  Code: `meas_distill.py`, `outer_code.py`, `outer_hyper.py` (+`_run`), `inner_search2.py`, `meas_sim.py`; tests: `tests/test_meas_distill.py`, `tests/test_outer_code.py`;
data: `runs/meas_distill/`.*

## 1. Mechanism
Haah–Hastings–Poulin–Wecker (arXiv:1703.07847) distil by *measuring* the check H = T X T† on k noisy magic
states held in the logicals of an inner [[n,k,D]] code (T^{-1} · controlled-X^{⊗n} · T on the data: 2n noisy T
per check), and arrange the checks by an outer parity-check matrix M (inputs × checks, column weight s, row weight
k) with 2|Mv| + |v| ≥ D for all nonzero v.  Lemma 4.4 then gives D-th order suppression with
**T per output = 1 + 2 s n/k** (= D + (D−1)(n/k − 1) for s = (D−1)/2), **γ = log(T/out)/log D → 1** as n/k → 1.
Only *level-2* (Clifford) transversality is needed, so the quadruply-even condition behind the γ_T ≈ 2 limit
of transversal-T codes (HAILMARY_FINDINGS.md) does not apply.

## 2. Z_d transfer (verified for d = 4, 8, 16)
* T X T† = X S_{2d}^{a} · (Pauli), with a odd ⇔ T escapes (CULTIVATION_PLAN §10).
* T^{-1} = N T N† · (Clifford), with N: x ↦ −x; q(−x) + q(x) is a Clifford table, so T and T^{-1} each cost one
  magic state (tested).
* **Signed weakly self-dual codes.** A 0/1 X-stabiliser matrix S with signs τ ∈ {±1}ⁿ, Z-stabilisers S·diag(τ),
  Q(s) = Σ_{i∈s} τᵢ ≡ 0 (mod 2d) and B(s,t) = Σ_{i∈s∩t} τᵢ ≡ 0 (mod d).  Then ∏ T^{τᵢ} X T^{−τᵢ} on all n qudits
  (the all-ones check) is a logical Clifford.  Exact integer balance (Q = B = 0 over ℤ) works for **every** d at once.
* **Normal basis.** If some logical has odd weight (HHPW Thm 3.4), Gram–Schmidt with odd pivots gives logical reps
  N_j with G = diag(odd).  The all-ones check then acts as ∏_j X_j^{c_j} S_j^{Q_j} with c_j = (signed weight of
  N_j)/Q_j odd: an independent escaping check on every logical.  This was verified exactly (hosting + separability of
  the induced logical) on [[7,1,3]], [[15,7,3]] (d = 4, 8), [[31,1,7]] and [[63,21,7]].
* **Sub-checks need care.** A check X^u with non-0/1 u, or on a subset of logicals, needs u-weighted balance
  Σ_{s∩t∩u} τ = 0, which the family below does not have.  Hence every check uses all k logicals (row weight w = k),
  as in HHPW Lemma 4.15.

## 3. Inner codes: signed punctured RM (exact balance, all 2^k)
S = monomials of degree 1..r on F₂^m∖{0}, τ(x) = (−1)^{x₁+…+x_{2r+1}} (m ≥ 2r+1): every product of two generators
has degree ≤ 2r, so its signed sum vanishes over ℤ.  Parameters [[2^m − 1, 2^m − 1 − 2Σ_{i≤r} C(m,i), D]].

**Distance theorem (all Z_{2^k}): D = 2^{r+1} − 1.** For a Z-logical z, take the 2-adic layers of z.  Either
z mod 2 ∉ S_bin, so |z| ≥ d(punctured RM(m−r−1,m)) = 2^{r+1} − 1; or z mod 2 is a nonzero stabiliser, so
|z| ≥ 2^{m−r} > 2^{r+1} − 1; or z ≡ 0 mod 2, and the argument recurses on z/2.  The upper bound comes from (d/2)·(a
binary minimum word).  d_X = d_Z via z ↦ τ∘z.  The Z₄/Z₈ MITM confirms d > 6 for [[63,21,7]] at d = 2, 4, 8.

| inner code | D | n/k | T/out (s=(D−1)/2) | γ |
|---|---|---|---|---|
| [[63,21,7]] | 7 | 3.00 | 19.0 | 1.513 |
| [[127,71,7]] | 7 | 1.79 | 11.7 | 1.265 |
| [[255,183,7]] | 7 | 1.39 | 9.4 | 1.149 |
| [[511,253,15]] | 15 | 2.02 | 29.3 | 1.247 |
| [[1023,673,15]] | 15 | 1.52 | 22.3 | 1.146 |
| [[8191,6007,31]] | 31 | 1.36 | 41.9 | 1.088 |

(D = 3 members [[2^m−1, 2^m−1−2m, 3]] need s = 2, so T/out = 1 + 4n/k, γ ≥ 1.46.)

## 4. Outer codes (the real size constraint)
HHPW's sensitivity proof (Lemma 4.15) uses unique-neighbour leaves of high-girth Tanner graphs, so it holds for
**every Z_d alphabet**: a leaf check sees a single nonzero error value.

* **s = 2 (order 5):** the outer code is a w-regular graph (checks = vertices, inputs = edges).  The exact
  criterion is girth ≥ 5 (double edges, triangles and 4-cycles are the only violating configurations of ≤ 4 inputs;
  tested exhaustively against the girth test).  Inputs = m·w/2 ≥ w(w²+1)/2 (Moore bound).
* **s = 3 (order 7):** a 3-uniform hypergraph with point degree w, free of Pasch-, grid- and other dense
  configurations of ≤ 6 inputs.  Lemma 4.15 guarantees this at Tanner girth ≥ 14; girth ≥ 10 is very probably
  enough.  For w = 21 even girth 10 needs ≳ 12k inputs, so this case is open below 10k.

## 5. Concrete protocol under 10k qudits (any d = 2^k)
* inner [[63,21,7]] (signed RM(2,6)), checks of row weight 21;
* outer: 21-regular girth-5 graph on 722 checks.  The biaffine plane over F₁₉ (19-regular, girth 6) plus a greedy
  girth-preserving 2-factor gives 7581 inputs (`runs/meas_distill/outer_w21_girth5_722.json`, girth checked with
  networkx).  The pure biaffine fallback (q = 23, |X| = |M| = 21) is 21-regular with girth 6 and 10 143 inputs;
* **order-5 suppression, T per output = 1 + 2·2·63/21 = 13, γ = log 13/log 5 = 1.594 (< 1.68)**;
* qudits ≈ 7581 (inputs/outputs) + 63 (inner) + 63 (cat) + stabiliser ancillas ≈ 7.8k; one run outputs 7581
  T states.  Error model: only T gates noisy (standard γ accounting); Clifford noise is not included.

## 5b. Order 7 (s = 3) — current best, any d = 2^k
**Outer hypergraphs** (`outer_hyper.py`): exact sensitivity certifier (DFS freeze/add with pruning; agrees with
brute force on 276 random + 35 perturbed + 8 constructed instances) and `construct2` (parallel root scan + random
edge switching until no root has a violator).  Certified (3, w) codes, lenore, `runs/meas_distill/outer7_w*_n*_s*.json`:

| w | certified inputs (checks) | not reached |
|---|---|---|
| 21 | 1470 (210), 2100 | 1050 (stuck at ~40 violating roots after 180 rounds) |
| 26 | **2080 (240)**, 2340, 2600, 3120, 3640 | — |
| 35 | 4900 | 3500 (running) |
| 40 | 5200, 6400 | — |
| 50 | **9500 (570)**, seeds 1 and 2 (`--no4`: 4-cycle pre-pass first, then 1134 / 1163 switches, 9.3 / 13 h) | 9500 without the pre-pass (2694 violating roots at round 0) |
| 71 | — | 7100, 9940 (round 0 only) |

Minimum size grows ≈ 3–4 w², so w ≲ 50 under 10k inputs.  At w ≥ 40 the dominant violators are Tanner 4-cycles
(two inputs sharing two checks: U = 2, t = 2 → 2U + t = 6 < 7), ≈ 18 n²/(2 m²) of them; `remove_4cycles` switches
them out first (rejecting switches that create new ones), after which the certifier repair converges in ~10 rounds.

**Inner codes with D ≥ 7** (`inner_search2.py`: anneal on signed flat collections, objective = number of
≤ 3 + ≤ 3 syndrome collisions, which is 0 iff d_bin(S^⊥) ≥ 7; aligned forbidden flats cap n):
`runs/meas_distill/inner7b/best_inner7.json` — all exactly balanced, normal, Z₄ d > 6, Z₈ d > 5, D ≥ 7 by the 2-adic theorem.

| inner | T/out = 1 + 6n/k | γ (order 7) | outer w | best certified outer |
|---|---|---|---|---|
| [[63,21,7]] signed RM(2,6) | 19.00 | 1.513 | 21 | 1470 inputs |
| **[[64,26,≥7]]** | **15.77** | **1.417** | 26 | **2080 inputs** |
| [[96,40,≥7]] | 15.40 | 1.405 | 40 | 5200 inputs |
| [[112,50,≥7]] | 14.44 | 1.372 | 50 | **9500 inputs** (fault distance 7 confirmed; ≈ 1927 p⁷, §5c) |

[[63,21,7]] hosting re-verified at d = 4, 8 (with distance), 16, 32, 64 (balance, normal basis, all logical S
exponents odd): `runs/meas_distill/rm63_alld.log`.

**Recommended protocol: [[64,26,≥7]] inner + (3,26) outer on 2080 inputs (240 checks).**  Order 7, 15.77 T per
output, γ = 1.417, ≈ 2080 + 64 + ancillas ≈ 2.2k qudits, valid for every d = 2^k.
[[112,50]] + 9500 reaches γ = 1.372 under 10k qudits, but γ counts T gates per output at acceptance 1; with its larger
leading coefficient and acceptance it is never cheaper per accepted output above p ≈ 10⁻⁶ (§5c), so the 2080 protocol stays
the recommendation.

## 5c. Fault model, exact leading order, Monte Carlo (`meas_sim.py`)
Twirled model, Cliffords perfect: inputs carry Z^e (prob p_in), each T gate is followed by Z^a (prob p_T), values
uniform nonzero.  Z commutes with T, so a layer-1 fault shifts the check outcome and stays on the data; a layer-2
fault only stays on the data.  Bookkeeping is linear over Z_d (outcome, X-syndrome S z, logical shift ⟨N_j, z⟩).
* **Validation:** toy instances ([[63,21,7]] with s = 1; [[15,7,3]] with a 7-regular graph on 10 checks).  Exact
  enumeration equals a numba brute force over all ≤ 3-fault patterns (952 = 952); Monte Carlo matches the
  leading-order prediction (241 vs 271, 167/170 vs 167, 22/36 vs 26/39 at d = 8).
* **Fault distance 7 confirmed exactly** for the real protocols: no input set with |v| + 2·#unique ≤ 6 and no inner
  logical below weight 7.  Weight-7 failure patterns (d = 4):

| protocol | single input + 3 flip pairs | 5-input sets | inner logical in last check | per-output p_out |
|---|---|---|---|---|
| [[63,21]] + 1470 | 1 102 707 270 | 39 942 | 970 064 | ≈ 343 p⁷ |
| [[64,26]] + 2600 | 2 044 723 200 | 66 688 | 825 192 | ≈ 360 p⁷ |
| [[64,26]] + 2080 | 1 635 778 560 | 108 288 | 598 328 | ≈ 360 p⁷ (MC at 1e-6, 1e-5: 0 fails, acceptance 96.8 %, 72 %) |
| [[112,50]] + 9500 | 40 040 448 000 | 942 256 | 98 304 | ≈ 1927 p⁷ (MC at 1e-6, 1e-5: 0 fails, acceptance 87.2 %, 25.4 %) |

  Dominant term = N·(d−1)·n³ (one bad input hidden in each of its 3 checks by a layer-1/layer-2 pair Z^a, Z^{−a} on
  one inner qudit), so p_out ≈ n³ p⁷/(d−1)⁶ (d = 8: ≈ 2 p⁷).
  This is why the lower-γ [[112,50]] + 9500 protocol (`runs/meas_distill/count_112_50_n9500_d4.log`, enumeration
  parallel over root inputs, 24 cores, 1.2 h) is not actually cheaper: its coefficient is 5.4× larger (112³ vs 64³)
  and its 4.2× more fault locations (L = 137 180) cost acceptance — at p = 10⁻⁵ it is 57 T per accepted output vs 22 for
  [[64,26]] + 2080; the two tie only below p ≈ 10⁻⁶ (16.6 vs 16.3), where both are far past any fidelity need.
* **Acceptance = exp(−L p)** with L = N(1 + 2sn/k) fault locations (every fault is detected; MC agrees to 3 digits).
  [[64,26]] + 2600: 96 % at p = 10⁻⁶, 66 % at 10⁻⁵.  The protocol wants inputs at ≲ 10⁻⁵ (for example cultivated T
  states); at p = 10⁻⁴ acceptance collapses (6 % for [[63,21]] + 1470).  At such inputs, output fidelity (≈ 10⁻³³) is far
  beyond need, so the binding constraint is acceptance, not order.

**Other dimensions (exact counts, same circuits).**  The dominant term scales as (d−1)⁻⁶ at order 7 and the order-3
coefficients as roughly (d−1)⁻³, so every protocol improves with d at fixed p (the T-count, L and L_C do not change):

| protocol | c at d = 4 | d = 8 | d = 16 | source |
|---|---|---|---|---|
| O7 [[63,21,7]] + 1470 | 343.3 | 2.126 | 0.0220 | `count_63_21_n1470_d16.log`, `input_count_d8.log` |
| O7 [[64,26,7]] + 2080 | 360.0 | 2.229 | 0.0230 | `count_64_26_n2080_d{8,16}.log` |
| O3 [[7,1,3]] single check | 3.148 | 0.539 | 0.114 | §5d |
| O3 [[7,1,3]] two checks | 2.370 | 0.397 | 0.083 | `order3_d{8,16}.json` |
| O3 [[15,7,3]] + K₈ | 0.836 | 0.123 | 0.0237 | |
| O3 [[31,21,3]] + K₂₂ | 1.242 | 0.168 | 0.0297 | |
| O3 [[63,51,3]] + K₅₂ | 2.465 | 0.336 | 0.0582 | |
| O3 [[127,113,3]] + K₁₁₄ | 5.076 | 0.637 | 0.1020 | |

`msd_planner.stages_for_d(d)` builds the d = 8, 16 stage tables (`python -m primepower_msd.msd_planner 8`); the
optimal order-3 plans are acceptance-bound, so their T-per-output is the same at d = 8 as at d = 4 (68.8 at
p = 10⁻³ → 10⁻¹⁵) while reaching lower error.  Cultivation data (§5d, 5f) exist for d = 4 only.

## 5d. Noisy inputs: concatenation, not big outer codes (`msd_planner.py`)
Big order-7 rounds have L ≈ 16·N fault locations, so above p ≈ 10⁻⁵ their acceptance exp(−Lp) collapses.
**Order-3 stages** fix this: inner signed RM(1,m) [[2^m−1, 2^m−1−2m, 3]], outer = complete graph K_{k+1} (inputs = edges,
s = 2; order 3 needs only a simple graph).  Exact d = 4 leading-order coefficients (`runs/meas_distill/order3_d4.json`):

| stage | inputs | T/out | L | p_out per output |
|---|---|---|---|---|
| [[7,1,3]] single check (s = 1) | 1 | 15.0 | 15 | 3.15 p³ |
| [[7,1,3]] | 1 | 29.0 | 29 | 2.37 p³ |
| [[15,7,3]] + K₈ | 28 | 9.57 | 268 | 0.84 p³ |
| [[31,21,3]] + K₂₂ | 231 | 6.90 | 1595 | 1.24 p³ |
| [[63,51,3]] + K₅₂ | 1326 | 5.94 | 7878 | 2.46 p³ |
| [[127,113,3]] + K₁₁₄ | 6441 | 5.50 | 35397 | 5.08 p³ |

**Partial discard fails** (discarding only the inputs of a failed check): a single T fault in a failed check spreads
logical shifts onto several of its inputs.  Those inputs then cancel a real error elsewhere in both of that
input's checks.  That makes 2-fault failures (708 on [[15,7,3]] + K₈, brute force), and the MC shows p_out ∝ p².
Repairing it with "distrust checks that contain discarded inputs" cascades through the dense outer graphs.

**Cheapest plans** (T per output, full post-selection per stage, d = 4, Cliffords perfect):

| input p | target 1e-10 | 1e-15 | 1e-20 |
|---|---|---|---|
| 1e-3 | 69 ([[15,7]] → [[127,113]]) | 69 | 69 |
| 1e-4 | 8.1 ([[31,21]]) | 44.5 ([[31,21]] → [[127,113]]) | 44.5 |
| 1e-5 | 6.4 ([[63,51]]) | 9.6 ([[15,7]]) | 21.9 ([[64,26,7]] + 2080) |
| 1e-6 | 5.7 ([[127,113]]) | 5.7 | 16.3 ([[64,26,7]] + 2080) |

Order 7 only wins for very strict targets at very clean inputs.  Asymptotic γ is not the right figure of merit
here: the order-3 stages (γ 1.65–2.0) win on cost per output at realistic targets.

**End to end with cultivation (d = 4, physical p = 10⁻³)**, counted as front-end attempts per final output:

| target | raw injection | D3 cultivation (20 q) | 3→5 growth (56 q) |
|---|---|---|---|
| 1e-10 | 69 | 9.8 | 12.6 |
| 1e-15 | 69 | 47 | **12.6** ([[127,113,3]]) |
| 1e-20 | 69 | 47 | 36 ([[64,26,7]]) |

At physical p = 5×10⁻⁴: 1e-15 costs 7.3 (D3) / 8.2 (growth) attempts per output.  Growth inputs from the 10⁸-shot
run (`runs/cultivation/sweep_grow35_d4_long.json`: 9.1e-7 at 1e-3, 1.5e-7 at 5e-4).

Clifford noise: see §5e.  The earlier proxy (adding g·p_C to the fault rate) missed a first-order term and is superseded.

## 5e. Circuit-level validation (`meas_circuit.py`)
Explicit Clifford circuit for the zdsim Pauli-frame simulator.  T is replaced by identity: twirled T faults are Z^a,
which commute with T, so the Z statistics are exact.  X-type errors are treated conservatively.  Inputs are |+⟩.
Each check has a CSUM-network CSS encoder (an invertible L whose pivot rows are S and the normal logical basis N,
with the check's inputs as the slot pivots), the controlled transversal X¹ from a |+⟩ control read out in the X
basis, the inverse network, and syndrome readout (S-pivots in X, ancillas in Z).  Every detector is deterministic
(checked at d = 4, 8, 16).

* **The fault model is validated exactly.**  Injecting identical fault patterns into the circuit and the linear model
  gives identical verdicts on all ≤ 3-fault patterns of [[7,1,3]] (13 275 at d = 4, 161 315 at d = 8; 85 / 185 failures
  = the exact enumeration).  On [[15,7,3]] + K₈ it gives identical verdicts on all single faults, 120k random 2-
  and 3-fault patterns, and every planted inner-logical and input-triangle structure (632 failures at d = 4 = C₃;
  1184 at d = 8).
* **Clifford noise is first order** (DEP1/DEP2 on every gate, measurement and reset errors; p_in = p_T = 0;
  `runs/meas_distill/circuit_clifford_d4.json`):

| protocol | per-output error / p_C (Z only) | (Z or X, conservative) | Clifford locations per run |
|---|---|---|---|
| [[7,1,3]] | 0.4 | 2.9–3.1 | 58 |
| [[15,7,3]] + K₈ | 1.1 | 5.0–5.4 | 1979 |

  Faults in the final decoder land on outputs, so the last stage's logical Cliffords need **p_C ≲ target / 5**,
  as in qubit distillation.  Earlier stages only need p_C below their own output error.  Clifford locations (dense
  CSUM encoders, ~n² gates per block) outnumber T locations by about 7× and dominate rejection at equal rates.
* **Sparse encoders** (`sparse_encoder.py`).  The dense cost is a k×k mixing of the input qudits forced by the dense
  Gram–Schmidt normal basis.  A sparse normal basis is grown vector by vector (lightest odd-norm solution orthogonal
  to the vectors so far, by random information sets) with pivots chosen so the encoder matrix is nearly triangular,
  then synthesised in Markowitz order.  CSUMs per encoder (`runs/meas_distill/sparse_encoders.json`):

| inner code | dense (d = 4) | sparse d = 4 | sparse d = 8 | Σ basis weight (d = 4) | T per check |
|---|---|---|---|---|---|
| [[7,1,3]] | 19 | 12 | 12 | 3 | 14 |
| [[15,7,3]] | 111 | 68 | 68 | 41 | 30 |
| [[31,21,3]] | 565 | 273 | 340 | 158 | 62 |
| [[63,51,3]] | 2552 | 1142 | 1415 | 606 | 126 |
| [[64,26,7]] | 2010 | 1345 | 1580 | 479 | 128 |
| [[127,113,3]] | 10554 | 3998 | 5371 | 1902 | 254 |
| [[112,50,7]] | 5370 | 4721 | 5407 | 1647 | 224 |

  Validated like the dense circuit (determinism; all ≤ 3-fault patterns of [[7,1,3]] at d = 4, 8, 16 and
  66–89k random + planted patterns of [[15,7,3]] + K₈ at d = 4, 8, 16 agree exactly with the linear model run on
  the same basis).  The logical basis enters the failure count: [[15,7,3]] + K₈ C₃ = 656 vs 632 (d = 4), so the
  sparse basis trades ≈ 4 % in c for 1.6× fewer Cliffords.  Orthogonality is mod d, so the basis is per-d.
  An exact search on [[15,7,3]] shows a fully sparse normal basis needs weights up to 7 (≤ 5 gives at most 5 of 7);
  the sequential weights grow to ≈ n/2 for the last vectors, which is what remains of the k² term.
* **The first-order term cannot be removed, but it is 14× smaller than the conservative value.**  Single-fault
  census of the circuit (`cliff_census.py`: every Pauli at every DEP1/DEP2/XERR site, weighted by the number of
  bad outputs; reproduces the Monte Carlo coefficients) and an exact statevector simulation of the [[7,1,3]]
  gadget with real T gates on 8 qudits (`dense_gadget.py`: inputs = the +1 eigenstate of the logical check,
  a = Σ_f w_f P(accept | f)(1 − F_out | f)):

| gadget | d | frame model, Z-type a | frame model, any (conservative) | exact statevector |
|---|---|---|---|---|
| [[7,1,3]] single check | 4 | 0.357 | 2.92 | **0.359** |
| [[7,1,3]] single check | 8 | 0.147 | 2.41 | — |
| [[7,1,3]] two checks | 4 | 0.357 | 4.28 | — |
| [[15,7,3]] + K₈ | 4 | 1.02 | 5.22 | — (MC: 1.06–1.10 / 5.0–5.4) |
| [[15,7,3]] + K₈ | 8 | 0.42 | 3.86 | — |

  The exact value equals the Z-type one: every X-type fault counted by the frame model is either detected or
  projected back onto the magic state by the check (the check is a projective measurement onto the correct
  eigenspace, so a single input error is caught or undone), and only Z-type faults survive.  Those all sit in the
  **final decoder of an output's last check**: DEP2 faults on the output wire, or on block qudits whose Z
  propagates onto it through the remaining CSUMs — 91 of the 255 Paulis of one CSUM for [[7,1,3]], i.e. one
  gate's worth.  Any gadget that hands over a *decoded* output has this floor (its last gate can fail), so the term
  is second order only if outputs are consumed while still encoded, which is code switching.  The planner now
  carries a_C per stage (0.36 for [[7,1,3]], 1.02 for K₈, 5 where no census exists).
* Planner (`msd_planner.py`): per-output error c·p^W + a_C·p_C and acceptance exp(−L p − L_C p_C).  With
  p_C ≤ target/6 the §5d costs are unchanged; with larger p_C the target cannot be reached.

## 5f. Physical footprint: cultivation → one small round on a host code (`footprint.py`)
γ and T-per-output ignore where the Cliffords run.  The first-order term forces the last stage's Cliffords onto
logical qudits of a host code with p_L(D) ≲ target / a_C, and at ~2D² physical qudits per logical qudit a
2080-input round is ~10⁵–10⁶ physical qudits.  What fits under 10k is **cultivation (56 physical qudits, p_cult ≈
9×10⁻⁷ at p = 10⁻³; hook-free model, retracted in CULTIVATION_PLAN §13, the pipeline now scores cultivation end to end through
the escape, §5k) → one single-check [[7,1,3]] round on 8 logical qudits** (1 input + 6 block + 1 control):
its output 3.15 p_cult³ ≈ 2×10⁻¹⁸ is far below any target, so the host distance is set entirely by the Clifford
floor 0.36 p_L(D) < target.  Model: p_L(D) = 0.1 (p/p_th)^{(D+1)/2}, F(D) = 2D², escape of the cultivated state
into the host costs one p_L(D) (the host parameters were assumptions when this section was written; §5g measures
them: p_th ≈ 7.6×10⁻³, A ≈ 0.053, which is the "measured" column; §5h measures the escape itself: 4×10⁻⁴ per
kept attempt at p = 10⁻³, which supersedes the "one p_L(D)" charge and changes the attempts column, see §5h).

| p | target | p_th = 5×10⁻³, A = 0.1: D, physical | p_th = 10⁻², A = 0.1: D, physical | **measured Z₄ host (§5g)**: D, physical | cultivation attempts / output |
|---|---|---|---|---|---|
| 10⁻³ | 10⁻¹⁰ | 25, 10 056 | 17, 4 680 | **19  5 832** | 33 |
| 10⁻³ | 10⁻¹² | 31, 15 432 | 21, 7 112 | **23  8 520** | 33 |
| 10⁻³ | 10⁻¹⁵ | 39, 24 392 | 27, 11 720 | 31  15 432 | 33 |
| 5×10⁻⁴ | 10⁻¹⁰ | 17, 4 680 | 13, 2 760 | 15  3 656 | 22 |
| 5×10⁻⁴ | 10⁻¹² | 21, 7 112 | 17, 4 680 | 17  4 680 | 22 |
| 5×10⁻⁴ | 10⁻¹⁵ | 27, 11 720 | 21, 7 112 | 23  8 520 | 22 |

(With the conservative a_C = 5 the first row is D = 27, 11 720 qudits.)  Every other pipeline is larger: the
order-3 K₈ round needs 37 logical qudits, [[127,113,3]] + K₁₁₄ 6513, the order-7 rounds thousands.  The levers,
in order: the host code's threshold (a factor 2 in p_th is 4 steps of D, i.e. 2× in qudits), the physical error
rate, then cultivation acceptance (attempts only, 0.45 → more would cut the 33).  Cultivation alone cannot reach
10⁻¹⁰ at these p (9×10⁻⁷ after 3→5 growth, ~25× per growth step), so one distillation round is needed.

## 5g. The ring Z_{2^k} surface code: threshold and p_L(D) measured (`surface_zd.py`, `surface_sweep.py`, `surface_fit.py`)
**Code.** Signed Z_d rotated planar surface code, distance D: D² data qudits on a grid, checks on the faces
(checkerboard), weight-2 X checks on the left/right boundary and Z checks on the top/bottom.  Signs X^{(−1)^row} for
X checks and Z^{(−1)^col} for Z checks: any two overlapping checks share one row-pair or one column-pair, so the
signs cancel and the group is abelian over every Z_d (verified d = 4, 8; k = 1; logical Z = a column, logical X = a
row with constant sign, overlapping in one qudit, so the logical is a genuine Z_d qudit).  Syndrome extraction with
one ancilla per check: Z checks by CSUM(data → ancilla, w), X checks by F · CSUM(ancilla → data, w) · F†.  Schedule
X: NW SW NE SE, Z: NW NE SW SE — overlapping checks touch their shared pair in the same order (the interleaved
rounds measure the right operators; checked by gauge-randomised determinism), and each ancilla's hook error (its last
two legs) is perpendicular to the error chains that flip a logical (X chains run left–right, Z chains top–bottom).
The first schedule I tried (the N/Z pattern transposed) had the hooks parallel and gave a D = 3 code with fault
distance 2 (5.6% failure at p = 3×10⁻³ instead of 0.7%) — a useful reminder that the rotated code's schedule is tied
to the boundary assignment.

**Noise** (same convention as §5c/§5e: one "p" per location, uniform over the non-identity Paulis): DEP1 on the data
while the ancillas reset, XERR after every reset and before every measurement, DEP1 after F / F†, DEP2 after every
CSUM.  Memory experiment: D rounds, data prepared and measured in the memory basis, detectors = consecutive
differences (first-round and final-round detectors in the memory basis), failure = any nonzero Z_d shift of the
logical (an X² logical error counts).

**Decoder: 2-adic peeling MWPM.**  The detector-error model is built from the circuit by propagating one basis fault
(X¹ or Z¹ on one qudit) per noise location through the frame simulator; every non-identity Pauli at a location is a
Z_d combination of its basis faults.  Faults with ≤ 2 detectors in a sector are edges carrying the Z_d pattern
(c_a, c_b, o) of a unit flow (charges deposited at the two ends, logical shift); faults with more detectors are
decomposed into their single-generator components (stim's decompose_errors; no probability is dropped: hyperedge
share 0 for every D).  Where two fault classes share an edge with incompatible patterns (boundary degeneracies, e.g.
a data error on the logical column vs. a hook on the far side with the same single detector) the more probable
class fixes the pattern.  Decoding level j = 0..k−1 (d = 2^k): binary MWPM (PyMatching) on the detectors whose charge
has 2-adic valuation j, with weights from the probability of a valuation-j fault on each edge; each matched pair is
walked along a shortest path carrying the Z_d charge (flow w with w·c_a = −q at each step, logical shift += w·o),
leaving at the far end a residue divisible by 2^{j+1} for the next level.  After k levels every charge is zero
(no "leftover" in any run).  Sanity check at code capacity (data noise only, perfect syndrome, d = 4): the D =
7/11/15 curves cross at p ≈ 0.17, i.e. an X-error rate of ≈ 13.6% (12/15 of the depolarising Paulis carry an X
part), above the qubit MWPM value 10.3%, as expected for a qudit code.

**Results** (`runs/surface/zd_d4.jsonl`, `zd_d8.jsonl`; 10⁵ shots at p ≤ 2×10⁻³, 4×10⁴ above; p_fail after D rounds).

| d | basis | crossings (3,5) (5,7) (7,9) | fit A, p_th (sub-threshold, p_fail < 0.1, fails ≥ 5) |
|---|---|---|---|
| 4 | Z (X errors) | 6.6, 8.0, 8.3, (9,11) > 8 ×10⁻³ | 0.046, 7.8×10⁻³ |
| 4 | X (Z errors) | 6.3, 7.6, 8.1, (9,11) 7.7 ×10⁻³ | 0.049, 7.2×10⁻³ |
| 8 | Z | 6.9, 7.5, (7,9) > 8 ×10⁻³ | 0.050, 7.6×10⁻³ |
| 8 | X | 6.7, 7.5, (7,9) > 8 ×10⁻³ | 0.051, 7.0×10⁻³ |
| 16 | Z | 6.1, 8.2, 8.3 ×10⁻³ | 0.053, 7.5×10⁻³ |
| 16 | X | 6.3, 7.6, 7.8 ×10⁻³ | 0.066, 7.4×10⁻³ |
| 32 | Z | 6.3, 7.9, 8.1 ×10⁻³ | 0.053, 7.4×10⁻³ |
| 32 | X | 6.4, 7.6, 7.8 ×10⁻³ | 0.069, 7.4×10⁻³ |

**d = 16** (`zd_d16.jsonl`, 80 points, lenore, 2026-11-01; same shots): p_th unchanged; A drifts up 15–25% from d = 4
to d = 16 (refit on identical point sets: Z 0.046 / 0.050 / 0.053, X 0.053 / 0.058 / 0.066 for d = 4 / 8 / 16).  At the
D that matter the raw failure counts agree point by point: D = 7, 9 below 4×10⁻³ give d16/d4 ratios 0.97–1.33 (Poisson
scatter); the excess sits at D = 3 (up to 1.8× at 10⁻³) and near threshold — the extra valuation levels add a few short
uncorrectable chains.  A 20% larger A moves no footprint D, so the host is d-independent for 4 ≤ d ≤ 16.

**d = 32** (`zd_d32.jsonl`, 80 points, local, 2026-11-02; same shots; made feasible by the exact R1/R2 reduction of
`surface_zd.build_dem`, which enumerates only the d^|R1| Pauli rows of a location that touch sector detectors or the
observable instead of all d^m − 1 — identical DEMs at d = 4, 8, 20–60× faster): the drift has stopped.  A = 0.053 (Z) /
0.069 (X), p_th = 7.4×10⁻³ in both bases, equal to d = 16 within the fit scatter; the D = 7, 9 counts below 4×10⁻³ match
d = 16 point by point (Z, D = 9: 0 / 1 / 7 / 20 / 103 vs 0 / 1 / 8 / 18 / 87).  The host is d-independent for 4 ≤ d ≤ 32
up to a saturated +15–30% in A at the larger d, which moves no footprint D.

Selected points at d = 4 (Z memory): p = 10⁻³: D = 3 9.3×10⁻⁴, D = 5 1.7×10⁻⁴, D = 7 4×10⁻⁵, D = 9 < 10⁻⁵;
p = 3×10⁻³: 7.1×10⁻³, 4.0×10⁻³, 1.3×10⁻³, 4.5×10⁻⁴; p = 6×10⁻³: 2.7, 2.4, 1.9, 1.3 ×10⁻².  The crossings drift up
with D as usual; the asymptotic circuit-level threshold is **≈ 0.8–0.85%** for this noise model, and **d = 8 behaves
like d = 4** (the 2-adic decoder reduces every level to binary matching, and the 2-torsion sector dominates).  This is
on par with the qubit rotated surface code under the equivalent circuit model (≈ 0.7–1% depending on the idle/reset
details), so **the ring qudit surface code costs nothing in threshold**.  The fit p_L(D) = A (p/p_th)^{(D+1)/2}
with A ≈ 0.053, p_th ≈ 7.6×10⁻³ (all 129 sub-threshold points of d = 4 and 8, both bases; rms 0.2 in log) replaces
the §5f assumptions (0.1, 5×10⁻³): `footprint.HOST_Z4`, `python -m primepower_msd.footprint measured`:
**19  5 832 physical qudits** (D, count) for 10⁻¹⁰ and 23  8 520 for 10⁻¹² at p = 10⁻³ — the whole
cultivation + one-round pipeline is under 10k with margin.  D = 11 (d = 4) and D = 9 (d = 8) points at
5–8×10⁻³ confirm the crossings keep rising towards ≈ 0.8%.

Caveats: the decoder is a heuristic (a level-j graph with weights from the valuation-j faults only; a joint Z_d
decoder would do better, so the threshold is a lower bound); no idle noise during the CSUM steps; the fit's A and
p_th are effective parameters over 3 ≤ D ≤ 9 (the per-pair crossings say p_th is a little higher).

## 5h. The escape step measured: cultivated colour-code state → surface code (`graft_zd.py`, `graft_run.py`)
§5f charged the escape as one host logical error p_L(D); this section simulates it.  **Construction** (Gidney et al.
arXiv:2409.17595, circuits.zip on Zenodo 10.5281/zenodo.13777072, read as data by `graft_extract.py`): the d₁ = 5
colour code (19 qudits, 9 X + 9 Z plaquettes) is grafted into a D = 15 surface code — 229 data qudits = 19 + 105 fresh
|0⟩ + 105 fresh |+⟩, 228 checks (14 colour plaquettes kept, boundary plaquettes extended into the surface region,
interface checks of weight 2/3/5), measured for r₁ = 5 rounds, then the final matchable code (232 checks, the 8
colour-region Z plaquettes split into weight-2 pairs, k = 2 with the second logical commuting with ours) for r₂ = 5
rounds.  **Z_{2^k} transfer**: the check signs are a GF(2) linear system (an X/Z overlap of size 2m needs m sign
disagreements; the colour-code signature τ is fixed; kept/extended/refined checks equal their parents up to a unit;
the logicals commute) — it is consistent, every one of the 415/399 overlaps sums to exactly 0, so the signed graft is a
valid code for **all** d = 2^k (`graft_signs_solve.py`, `data/graft_d5_z4.json`; `tests/test_graft_zd.py` checks
d = 4, 8).  The logicals extend onto one fresh diagonal each (Z_L = Z^τ(19) × Z^v on 14 fresh |0⟩, X_L = X(19) × X^u
on 14 fresh |+⟩).  Syndrome extraction: one ancilla per check, CSUM schedules from the surface-code study (§5g;
weight-6 plaquettes in two conflict-free layers), the §5g noise model, idle noise on data during resets; detectors are
generated automatically (differences, first-round deterministic checks on fresh qudits, parent/child relations,
extensions) and verified deterministic by the frame simulator.  Decoder: §5g's 2-adic matching with the DEM built on
the kept shots only.

**Postselection** (the part that makes a matching decoder work on the colour region).  (i) Gidney's recipe: the
colour-region plaquettes of one colour class per sector are postselected during the r₁ grafted rounds (X: class 2,
Z: class 0 — chosen from the 9 + 1 combinations by hyperedge share and discard, `graft_run select`).  Without it
1–2% of the fault probability is hyperedges and the escape fails at the percent level.  (ii) Faults that fire a
postselected detector are removed from the error model (masking the detector columns instead left a boundary-edge
class with the wrong observable and a first-order failure equal to the "undetectable" share — found by a
single-fault test, 2026-10-26; that one-off script was not kept, its logs are `runs/surface/single_fault_X*.log`, and the
check lives on as `surface_zd.misdecoded_patterns` below, tested in `primepower_msd/tests/test_surface_zd.py::test_misdecoded_patterns_first_order_certificate`).  (iii) **Decoder-certified first-order postselection**: at build
time every kept single-fault syndrome (52k patterns) is decoded; the patterns the decoder gets wrong are postselected
as well (`surface_zd.misdecoded_patterns`, `pattern_mask`).  The Z sector has none.  The X sector had 8 (mass
0.50 p per attempt): a Z-type fault on a boundary qudit of the colour code during its last round — that qudit sits in
only two colour plaquettes plus an interface check, so a single postselected colour class misses it, and the
resulting weight-3 hyperedge (observable 0) is matched with the wrong parity.  Before certification the X escape
failed at 1.2×10⁻³ with linear scaling in p (half of it this first-order hole); after it the extra discard is
5×10⁻⁴ per attempt and both sectors scale as p².

**Results** (`runs/surface/graft_variants.jsonl`, `graft_run variants`; 2×10⁵ attempts per sector and point, failures
per kept attempt, the discard is the joint one — both sectors' postselected detectors applied to every attempt, as the
error model assumes).  Three recipes: *one* = one colour class per sector (X: 2, Z: 0); *all* = all three classes in
both sectors; *one+flags* = *one* plus a flag qudit on every check of weight ≥ 5 during the grafted rounds (two
cancelling CSUMs bracketing the data CSUMs, flag measurement postselected, `build(flag_weight=5)`; 12 flags):

| p | one: X, Z, total, discard | all: X, Z, total, discard | one+flags: X, Z, total, discard |
|---|---|---|---|
| 5×10⁻⁴ | 2.0×10⁻⁵ (3), 0 (0), 2×10⁻⁵, 25% | 8×10⁻⁶ (1), 0, 8×10⁻⁶, 39% | 0, 8×10⁻⁶ (1), 8×10⁻⁶, 35% |
| 10⁻³ | 9.7×10⁻⁵ (11), 7.9×10⁻⁵ (9), 1.8×10⁻⁴, 43% | 4.0×10⁻⁵ (3), 2.7×10⁻⁵ (2), 6.6×10⁻⁵, 62% | 1.2×10⁻⁴ (10), 2.4×10⁻⁵ (2), 1.4×10⁻⁴, 58% |
| 2×10⁻³ | 5.8×10⁻⁴ (38), 2.6×10⁻⁴ (17), 8.5×10⁻⁴, 67% | 2.8×10⁻⁴ (8), 1.8×10⁻⁴ (5), 4.6×10⁻⁴, 86% | 5.1×10⁻⁴ (18), 3.7×10⁻⁴ (13), 8.8×10⁻⁴, 82% |

The final graft code's own 10-round memory and a plain D = 15 rotated code are 0 failures in 10⁵ at p ≤ 2×10⁻³
(10⁻⁵ and 2×10⁻⁵ at 3×10⁻³), so every escape failure comes from the five grafted rounds (the colour-code round, phase
0, is noiseless in this model).  Scaling of *one*: ×5 per ×2 in p at both steps, i.e. **fault distance 2** (≈ p^2.4);
*all* is ×5 and ×7 on few events.  **Flags do not help**: the X-sector rate (Z errors on data) is unchanged within
statistics, so the p² failures are not ancilla hooks on the weight-6 plaquettes but pairs of data errors in the colour
region whose plaquette syndrome (two unpostselected colours, a Z_d hyperedge) the matching decoder resolves wrongly;
the flags only add 15 points of discard (`flag_weight` stays as an option).  Postselecting all three classes removes
those pairs' escape routes (×3 lower error) for 19 more points of discard.  (The first version of these runs applied only
the decoded sector's postselection, giving X 3.0×10⁻⁴ + Z 1.1×10⁻⁴ with an understated 33% discard —
`graft_d4.jsonl` rows before the `variants` ones; superseded.)  For comparison Gidney's qubit d = 5 escape
(superdense extraction, full colour-region postselection, decoder-gap postselection) reaches ≈ 10⁻⁹ added error at
99% total discard.

**Decoder-certified second-order postselection** (`Escape.certify_pairs`, `surface_zd.misdecoded_pairs`; variants
*one+pairs*, *one+pairs-cap*, *one+pairs2*).  Since the p² failures are decoding failures, the first-order certification
extends to pairs: every unordered pair of single-fault patterns with at least one member firing a detector of a check
that touches the colour qudits is summed and decoded at build time, and the mis-decoded combined syndromes are
postselected like the first-order ones (cached in `runs/surface/cert_pairs_*.json`; 0.05–0.1 ms per pair).  Three
bookkeeping points that matter: (i) the first-order mis-decoded singles must be *excluded* from the candidates —
paired with anything they are mis-decoded again, and without the exclusion the X-sector "pair mass" read 417 p²
(colour × colour, 13M pairs) and 4 472 p² (colour × everything, 254M pairs, 90 min on 5 workers) when the genuine
numbers are **17.6 p²** (4.6k patterns) and ≈ 20 p²; the Z sector (no first-order bad singles) has 2.8 p² of
colour × colour pairs and 3.2 p² of colour × everything pairs (288M pairs, 97 min on 5 workers) — the surface and
interface regions add nothing at second order.  (ii) A postselected combined syndrome also discards every *single* fault whose syndrome
contains it (`pattern_mask` semantics): 186 of the X patterns carry 75 units of first-order mass (7.5% discard at
10⁻³, +2.5 points measured) for 1.3 units of second-order gain; `degenerate_cap` keeps such patterns in decreasing
order of gain/cost up to a first-order budget (2 units = 0.2% discard).  (iii) Genuine pair mass 17.6 + 2.8 ≈ 20 p²
is only a fifth of the measured p² coefficient (≈ 100 at 10⁻³ for *one*), so after first-order certification the
escape failures are mostly **third order and higher**: fault distance 3 with a prefactor ≈ 6×10⁴ p³ (5 105 and 5 688
colour-region patterns, 13.5k kept patterns in all).  Results (2×10⁵ attempts per sector; *one+pairs* = uncapped,
*one+pairs-cap* = cap 2):

| p | one+pairs-cap: X, Z, total, discard | one+pairs (uncapped) | one | all |
|---|---|---|---|---|
| 5×10⁻⁴ | 1.3×10⁻⁵ (2), 0 (0), 1.3×10⁻⁵, 24% | 1.4×10⁻⁵, 26% | 2×10⁻⁵, 25% | 8×10⁻⁶, 39% |
| 10⁻³ | 4.4×10⁻⁵ (5), 4.4×10⁻⁵ (5), 8.8×10⁻⁵, 43% | 8.2×10⁻⁵, 46% | 1.8×10⁻⁴, 43% | 6.6×10⁻⁵, 62% |
| 2×10⁻³ | 6.1×10⁻⁴ (39), 3.6×10⁻⁴ (23), 9.7×10⁻⁴, 68% | 7.5×10⁻⁴, 71% | 8.5×10⁻⁴, 67% | 4.6×10⁻⁴, 86% |

Colour × everything certification (*one+pairs2*, 10⁻³ only) gives the same numbers within statistics — X 4.6×10⁻⁵
(5) / capped 5.3×10⁻⁵ (6), Z 9×10⁻⁶ (1) / capped 4.4×10⁻⁵ (5) — as its genuine extra pair mass predicts, so the
cheap colour × colour scope is sufficient.  The capped recipe keeps the one-class discard (43% at 10⁻³) and halves the error (1.8×10⁻⁴ → 8.8×10⁻⁵; the X
improvement 11 → 5 events is more than the 18% the genuine pair mass predicts, so part of it is statistics); it is
the best recipe at both p and matches *all* in error with 19 points less discard.  Scaling 5×10⁻⁴ → 10⁻³ is ×6–7
(p^2.8), consistent with a third-order residual.  Beyond this the levers are a decoder that handles the colour-region
hyperedges (Z_d hypergraph / union-find on the colour plaquettes, or decoder-gap postselection as in the qubit escape)
— third-order certification (≈ 10¹¹ triples) is out of reach — or a larger colour code (d = 3 → 5 → 7 cultivation).

**Decoder options beyond matching** (`hyperdecoder.py`, variant *one+hyper*).  (a) *Hypergraph decoder*: BP + LSD
(`ldpc` 2.4) per 2-adic level on the exact single-fault patterns — hyperedges included, nothing decomposed; level j
decodes ((σ ≫ j) & 1) over the distinct level-j bit patterns (6 056 columns per level at d = 4), subtracts the chosen
patterns' exact Z_d values (the key whose values match the syndrome), and offers the next level one "unit-flip" column
per chosen pattern (Z vs Z⁻¹ ambiguity, prior 0.4, set per shot with `update_channel_probs`).  2.7 ms per shot
(matching: 0.1 ms).  It is better at first order — one mis-decoded colour-region pattern (mass 0.03 p) against the
matcher's eight (0.33 p) — but **worse in bulk**: X 2.0×10⁻⁴ (23), Z 7.9×10⁻⁵ (9) per kept attempt at p = 10⁻³ against
4.4×10⁻⁵ / 4.4×10⁻⁵ for the certified matcher (X 4.6×10⁻⁵ / Z 1.3×10⁻⁵ at 5×10⁻⁴; 1.4×10⁻³ / 7.5×10⁻⁴ at 2×10⁻³),
the usual BP+OSD/LSD deficit against MWPM on circuit-level surface-code noise.  Tuning does not close it: on one
12.9k-shot kept sample at 2×10⁻³ (X) the matcher fails 7 times, BP+LSD 13–19 for every setting tried (LSD order 0 /
10 with LSD_CS or LSD_E, min-sum with scaling 0.625 and 100 iterations = best at 13, product-sum 19; `hyper_tune.log`).  (b) *Decoder-gap
postselection*: with the observable as an extra parity row, decoding with the bit forced to 0 and to 1 gives the
complementary gap directly in the BP framework, but forcing the unlikely class defeats BP and falls through to LSD on
the full matrix every time (157 ms per shot, 60× the plain decode), and a pure-BP gap converges for only ≈ 40% of
shots in either class (uninformative for ¾ of them).  A matching-based gap needs a logical representative on a patch
boundary so that every observable-flipping edge is a boundary edge; not built.  Net: the certified 2-adic matcher
(*one+pairs-cap*) stays the decoder of record; a gap would need the matching route or a cheaper complementary decode.

**Complementary-gap postselection with the 2-adic matcher** (`PeelDecoder(gap=True)`, `boundary_potential`; variants
*one+gap*, *one+pairs-cap+gap*).  The qubit trick (logical representative on a patch boundary so that every
observable-flipping edge is a boundary edge) does not transfer directly — signed Z_d hooks flip the observable on
interior edges — so the class is forced differently: a parity potential x on the detectors with o + x_a + x_b ≡ 0 on
every interior edge of the level graph (a BFS; zero inconsistent cycles at both levels) absorbs the interior flips,
the boundary is split into two regular nodes B₀/B₁ (a boundary edge goes to B_{x_a + o}), and a correction's logical
class is the parity of its edge-set degree at B₁.  Decoding the level syndrome with (B₀, B₁) excited as (|σ|, 0) and
(|σ|+1, 1) mod 2 gives the two classes exactly; the lighter wins, the weight difference is the level's gap and the
shot's gap is the minimum over levels; charges are then walked along the edge set the matcher returned (its strings may
end on either boundary).  0.7 ms per shot, identical decisions to the plain matcher on every shot
(`primepower_msd/tests/test_surface_zd.py::test_gap_decoder_matches_plain_decoder`).  Failing shots have small gaps: at p = 2×10⁻³
the six failures of a 6.6k-shot sample had gaps 0.3–8 against a median of 21 and a 5th percentile of 12, and in the
2×10⁵-attempt runs (both bases, 5×10⁻⁴–2×10⁻³) discarding the 5% lowest-gap kept shots removes every failure but one
(at 2×10⁻³).  With a fine threshold grid (4×10⁵ attempts per sector at
p = 2×10⁻³, *one+pairs-cap+gap*, `graft_variants_gap_2e-3.log`; total discard without the gap cut 67.7%):

| gap cut | X: fails of 58, p_fail, total discard | Z: fails of 56, p_fail, total discard |
|---|---|---|
| none | 58, 4.5×10⁻⁴, 67.7% | 56, 4.3×10⁻⁴, 67.6% |
| ≥ 3 | 14, 1.1×10⁻⁴, 67.7% | 14, 1.1×10⁻⁴, 67.6% |
| ≥ 5 | 7, 5.4×10⁻⁵, 67.8% | 8, 6.2×10⁻⁵, 67.7% |
| ≥ 8 | 3, 2.4×10⁻⁵, 68.1% | 1, 7.8×10⁻⁶, 67.9% |
| ≥ 10 | 0, < 10⁻⁵, 68.5% | 0, < 10⁻⁵, 68.3% |
| ≥ 15 | 0, —, 71.6% | 0, —, 70.6% |

The failing shots' gaps are 0–9.5 (median 1.5) while the kept shots' median gap is ≈ 18: **a cut at 10 removes every
observed failure for 0.8 points of total discard (2.5% of the kept shots)**, a ≥ 50× reduction of the escape error at
2×10⁻³ for a 1.3% increase in attempts.  At p = 10⁻³ (10⁶ attempts per sector, `graft_variants_gap_1e6.log`; total discard without the cut 43.1%):

| gap cut | X: fails of 38, p_fail, total discard | Z: fails of 14, p_fail, total discard | X + Z |
|---|---|---|---|
| none | 38, 6.7×10⁻⁵, 43.1% | 14, 2.5×10⁻⁵, 43.1% | 9.1×10⁻⁵ |
| ≥ 5 | 4, 7.0×10⁻⁶, 43.2% | 3, 5.3×10⁻⁶, 43.1% | 1.2×10⁻⁵ |
| ≥ 10 | 2, 3.5×10⁻⁶, 43.4% | 0, —, 43.3% | 3.5×10⁻⁶ |
| ≥ 13 | 0, < 4×10⁻⁶ (90% CL), 43.7% | 0, < 4×10⁻⁶, 43.6% | < 8×10⁻⁶ |
| ≥ 15 | 0, —, 44.3% | 0, —, 44.0% | |

(failing shots' gaps 0–12.7, median 1.6; kept shots' median ≈ 24).  **Recipe of record: *one+pairs-cap+gap* with a gap
cut at 13 — escape error < 8×10⁻⁶ per kept attempt (90% CL, no failure in 1.14M kept attempts; ≥ 25× below the
uncertified-gap 9.1×10⁻⁵) for 0.6 points of total discard (43.7%, i.e. 1% more attempts).**  This is what the qubit
escape gets from the complementary gap (Gidney et al.: 6×10⁻¹⁰ → 2×10⁻⁹ end-to-end for the d = 5 state) scaled to our
noisier single-ancilla circuit and smaller statistics; the escape is no longer the pipeline's bottleneck.



**d = 8** (`graft_run variants … 8`, `runs/surface/graft_variants_d8.jsonl`, 2×10⁵ attempts per sector and point, lenore):
the same graft, decoder and recipes run unchanged at d = 8 (Escape(8) builds in 62 min single-threaded, 6 142 edges, no
undecomposed hyperedge mass, 30 postselected detectors) and reproduce the d = 4 numbers:


**d = 16** (`graft_run variants … 16`, `runs/surface/graft_variants_d16.jsonl`, 2×10⁵ attempts per sector and point, local,
2026-11-02; 15–20 min per task once the DEM is built): reproduces d = 8.  One class at 10⁻³: 7 (X) + 8 (Z) failures in
1.08×10⁵ kept per sector, 1.39×10⁻⁴ per kept attempt summed over sectors (d = 8: 1.55×10⁻⁴; the 6.9 / 7.7×10⁻⁵ quoted here
before were per-sector averages), discard 0.459 (d = 8: 0.451); at
2×10⁻³ 31 + 28 in 5.9×10⁴ (d = 8: 45 + 24).  Gap recipe: no failure at cut 13 or 15 in 1.08×10⁵ (10⁻³) and 5.8×10⁴
(2×10⁻³) kept per sector; failing gaps ≤ 9.0 (10⁻³) and ≤ 8.1 (2×10⁻³).  Discard grows by under 1 point from d = 8 to d = 16.
**d = 32** (`graft_variants_d32.jsonl`, 2×10⁵ attempts per sector and point, lenore, finished 2026-11-02): reproduces
d = 8 / 16.  One class at 10⁻³: 9 (X) + 5 (Z) in 1.07×10⁵ kept per sector, 1.3×10⁻⁴ summed, discard 0.464; at 2×10⁻³
38 + 27 in 5.7×10⁴ (1.1×10⁻³), discard 0.713.  Gap recipe: no failure at cut 13 or 15 at either p; failing gaps ≤ 7.8
(10⁻³) and ≤ 7.0 (2×10⁻³); discard at cut 15 0.473 (10⁻³), 0.74 (2×10⁻³).  This escape (one class, readout gap, no tick idle)
is d-independent through d = 32.  The recipe of record (closed-window gap, f = 1, priors) is run only at d ≤ 16, and its
correlated version only at d = 4; at d = 16 its clean floor is ≈ 1.5× d = 4 (§5k).
(The pair-certified recipe, *one+pairs\**, is not run beyond d = 8: certification decodes every pair of colour-region
single-fault patterns, ~10¹⁰ pairs per sector at d = 16.)
| p | recipe | X sector | Z sector | total per kept attempt | joint discard | d = 4 (§5h) |
|---|---|---|---|---|---|---|
| 10⁻³ | one class | 1.0×10⁻⁴ (11) | 5.5×10⁻⁵ (6) | 1.6×10⁻⁴ | 0.451 | 1.8×10⁻⁴, 0.43 |
| 10⁻³ | one class + gap cut 13 | 0 / 1.09×10⁵ kept | 0 / 1.09×10⁵ kept | < 4×10⁻⁵ (90% CL) | 0.454 | < 8×10⁻⁶ (1.14M kept), 0.437 |
| 2×10⁻³ | one class | 7.4×10⁻⁴ (45) | 4.0×10⁻⁴ (24) | 1.1×10⁻³ | 0.698 | — |
| 2×10⁻³ | one class + gap cut 13 | 0 / 5.7×10⁴ kept | 0 / 5.7×10⁴ kept | < 8×10⁻⁵ (90% CL) | 0.715 | — |

Every failing shot at 2×10⁻³ had gap ≤ 8.1 (≤ 10.5 at 10⁻³ without the cut), so the cut at 13 removes all of them at the
same discard as d = 4; the escape, like the host code (§5g) and the cultivation check, is d-independent in practice.

**Footprint** (`footprint.ESCAPE_Z4` = *one*, `ESCAPE_Z4_ALL` = *all*, `ESCAPE_Z4_PAIRS` = *one+pairs-cap*,
`ESCAPE_Z4_GAP` = *one+pairs-cap+gap* cut 13 (cut 15 since the margin run below); `python -m primepower_msd.footprint escape` / `escape-all` /
`escape-pairs` / `escape-gap`): without the gap cut the escape error adds to p_cult (9×10⁻⁷) and dominates it — the
cultivated state leaves the escape at 8×10⁻⁵–1.8×10⁻⁴, worse than the 2×10⁻⁵ of a d = 3 cultivation, and the escape,
not the Clifford floor, sets the pipeline; with the gap cut (< 8×10⁻⁶, 43.7% discard) the Clifford floor is again the
binding constraint and one [[7,1,3]] round reaches 10⁻¹² at p = 10⁻³ (D = 23, 8 520 qudits, 59 attempts/output):

| p | target | pipeline | physical qudits | cultivation attempts / output: one+pairs, one, all (§5f free escape) |
|---|---|---|---|---|
| 10⁻³ | 10⁻¹⁰ | one [[7,1,3]] round, D = 19 | 5 832 | 59, 58, 58, 87 (33) |
| 10⁻³ | 10⁻¹² | one round with the gap recipe (two otherwise), D = 23 | 8 520 | 59, 877, 876, 1 311 (33) |
| 5×10⁻⁴ | 10⁻¹⁰ | one [[7,1,3]] round, D = 15 | 3 656 | 30, 30, 30, 37 (22) |
| 5×10⁻⁴ | 10⁻¹² | one [[7,1,3]] round, D = 17 | 4 680 | 30, 30, 30, 37 (22) |

The qudit count is unchanged (the 8 logical qudits are reused round after round); the escape costs a factor 1.4–1.9 in
time through its discard.  Without the gap cut the 10⁻¹² target at p = 10⁻³ needs a second round
(3.15 × (9×10⁻⁵)³ = 2.3×10⁻¹²); with it one round suffices.  The gap recipe at 5×10⁻⁴ (10⁶ attempts per sector, `graft_variants_gap_5e-4.log`): before the cut 6 + 5 failures (1.5×10⁻⁵ per kept attempt, 24.5% discard), after the cut at 13 no failure in 0.75M kept attempts per sector (< 6×10⁻⁶ total, 90% CL) for 0.4 points of discard (24.9%) — `ESCAPE_Z4_GAP[5e-4]`; with the measured CSUM cost (§5i) the 10⁻¹² row moves to D = 19, 5 832 qudits.

**Floor run at 10⁻³** (lenore, 2026-10-31, `graft_variants_gap_floor.jsonl`, 3 replicas × 4×10⁶ attempts per sector): before the gap cut 389 (X) + 270 (Z) failures in 6.83M kept per sector, 9.6×10⁻⁵ per kept attempt — the one+pairs-cap value of 9.1×10⁻⁵ reproduced; at the cut 13 no failure in 6.77M kept per sector (discard 0.436).  Together with the first 1.14M kept: **no failure in 7.9M kept attempts per sector, < 2.9×10⁻⁷ per sector and < 6×10⁻⁷ in total (90% CL)** — the escape adds less error than the cultivation itself (9×10⁻⁷).  The cut has little margin: the failing gaps reach 12.x in one replica (2 failures per 2.25M kept at cut 12, the lowest zero-failure cut per replica is 10, 11, 11, 11, 12, 13), so the true floor at cut 13 is likely within a factor of a few of the bound; a cut at 15 would cost ~1 more point of discard.  Caveats: no idle noise during CSUM layers; the final-code and D = 15 baselines (no postselection, `graft_d4.jsonl`) had no failure in 10⁵ shots at p ≤ 2×10⁻³, so the escape error is the graft's own and postselecting the baselines would add nothing; the 5×10⁻⁴ points rest on 1–3 events each.

**Margin run at 10⁻³** (lenore, 2026-11-02, `graft_variants_gap_margin.log` + `graft_variants_gap_margin.jsonl`, 6 more replicas ×
4×10⁶ attempts per sector; pooled with the floor run, 20.5M kept per sector).  Before the cut 872 (Z) + 1 156 (X) failures
(9.9×10⁻⁵ per kept attempt; the pairs-recipe rate reproduced).  The bound above was optimistic by the margin it warned of: the tail of failing gaps reaches 13–14.

| gap cut | total discard (Z / X) | Z fails | X fails | p_fail per kept attempt (X + Z) |
|---|---|---|---|---|
| 12 | 0.434 / 0.435 | 5 | 19 | 1.2×10⁻⁶ |
| 13 | 0.436 / 0.437 | 1 | 7 | 3.9×10⁻⁷ |
| 14 | 0.438 / 0.438 | 1 | 2 | 1.5×10⁻⁷ |
| 15 | 0.440 / 0.443 | 0 | 1 | 4.9×10⁻⁸ (90% CL < 3×10⁻⁷) |
| 16–18 | 0.443–0.458 | 0 | 1 | 4.9×10⁻⁸ |

Cut 13 already keeps the escape below the cultivation error (3.9×10⁻⁷ vs 9×10⁻⁷).  **The recipe of record now cuts at 15**: the
escape drops to ~5×10⁻⁸ (one event in 20.5M; it survives to cut 18, so it is the decoder's, not the cut's) for 0.5 points of
discard.  `ESCAPE_Z4_GAP` = (3×10⁻⁷, 0.441) at 10⁻³ (90% CL, both sectors), (6×10⁻⁶, 0.250) at 5×10⁻⁴, where no failure was seen at either cut.  No
footprint D moves: 10⁻¹⁰ at 10⁻³ is still D = 21, 7 112 (census), and 1e-12 is still D = 25, 10 056 (sparse census).  Attempts per output go from 58.9 to 59.4.

## 5i. The logical Clifford layer measured: transversal CSUM between surface-code patches (`logical_csum.py`)

The footprint charged every Clifford fault location (the a_C = 0.36 and L_C counts are CSUM gates) one host logical
error p_L(D) — a single patch idling for D rounds — without measuring a logical gate.  `csum_circuit(D, d, rounds, rounds,
p, basis)` builds two identical signed Z_d rotated patches, D rounds of CSUM-extracted memory, one transversal
CSUM(control → target, weight w = 1) layer (two-qudit depolarizing noise on every gate, idle noise on both patches), D
more rounds, and a transversal readout.  Transversal CSUM is a logical CSUM: X-check_c → X-check_c X-check_t^w and
Z-check_t → Z-check_t Z-check_c^{−w}, so the detectors across the layer are m_t^Z(r) − m_t^Z(r−1) − w·m_c^Z(r−1) and
m_c^X(r) − m_c^X(r−1) + w·m_t^X(r−1) (verified deterministic for d = 4 and 8, both bases); the logical action
X̄_c → X̄_c X̄_t^w, Z̄_t → Z̄_t Z̄_c^{−w} makes |0,0⟩ and |+,+⟩ deterministic for both logicals, and a run fails when
*either* logical readout is wrong.  Pre-layer faults on the source patch are copied: an X error on the control before
the layer becomes X_c X_t^w, a weight-4 hyperedge (control pair + target "shadow" pair) that `build_dem` decomposes.

**Two decoders.**  *Independent*: each patch matched on its own with the decomposed DEM.  *Pauli-frame* (`SequentialDecoder`):
X errors flow control → target and Z errors target → control, so the source patch is decoded first with a DEM restricted
to its own detectors, the traversed edges (with their Z_d multipliers, `PeelDecoder.trace`) are mapped through a shadow
table (sink-detector pattern and sink-observable coefficient per unit multiplier of each source edge, from the basis
propagation of the full circuit, majority vote over faults sharing an edge) onto the sink syndrome and observable, and the
sink is then decoded with a DEM of its own noise only.  Every single fault of the D = 3 circuit is corrected in both bases
(`tests/test_logical_csum.py`).  The independent decoder mis-decodes 6 single faults per sector at D = 3: ancilla faults
equivalent to a *source* measurement error at the pre-layer round, which the cross-layer detector turns into one lone
sink defect that per-patch matching cannot pair.  This is a first-order floor, not a distance effect — the independent
CSUM fails at 0.8–2.4% at p = 10⁻³ (growing with D in proportion to the ancilla count, about 24 p at D = 9), 10³× the
memory at D = 9 — and the independent numbers below are a diagnostic, not a protocol.

**Sweep** (`python -m primepower_msd.logical_csum sweep 4 …`, `runs/surface/csum_d4.jsonl`): d = 4, D = 3, 5, 7, 9,
p = 1, 2, 3, 4, 6 ×10⁻³, 10⁵ shots (4×10⁴ at p ≥ 3×10⁻³), both bases; *base* = the same two patches and 2D rounds with
no gate.  Fits of p_fail = A (p/p_th)^{(D+1)/2} over the 17 (16) sub-threshold points per basis (≥ 5 events, p_fail < 0.1):

| experiment | Z basis (X-type errors): A, p_th, rms | X basis (Z-type errors): A, p_th, rms |
|---|---|---|
| two-patch memory, 2D rounds | 0.190, 7.34×10⁻³, 0.14 | 0.193, 6.95×10⁻³, 0.16 |
| logical CSUM, Pauli-frame decoder | 0.219, 7.34×10⁻³, 0.18 | 0.214, 6.90×10⁻³, 0.34 |
| logical CSUM, Pauli-frame decoder, **d = 8** (lenore, `csum_d8.jsonl`) | 0.250, 7.29×10⁻³, 0.15 | 0.216, 6.49×10⁻³, 0.17 |
| logical CSUM, independent decoder | no scaling (fitted "p_th" 1.1×10⁻³, rms 0.9): first-order floor | same |

Failure counts per 10⁵ shots at p = 10⁻³ / 2×10⁻³ (either logical wrong), Pauli-frame CSUM vs memory:

| D | Z: CSUM | Z: memory | X: CSUM | X: memory |
|---|---|---|---|---|
| 3 | 431 / 1 579 | 357 / 1 397 | 436 / 1 731 | 416 / 1 580 |
| 5 | 81 / 508 | 65 / 521 | 93 / 625 | 75 / 571 |
| 7 | 10 / 151 | 7 / 112 | 9 / 162 | 8 / 156 |
| 9 | 2 / 38 | 2 / 29 | 5 / 36 | 2 / 27 |

The logical CSUM costs 1.1–1.2× the idle two-patch memory at the same threshold; the gate's excess over idling is
A ≈ 0.02–0.03, i.e. about half a single-patch D-round memory error (A = 0.053, §5g; the two-patch 2D-round memory is 3.6×
that, as expected).  Control and target fail at comparable rates (the sink slightly more often in the Z basis, the source
in the X basis).  The two-patch sweep gives p_th 7.0–7.3×10⁻³, a little below the single-patch fit of record (7.55×10⁻³).

**Footprint** (`footprint.CSUM_Z4`, `BASE2_Z4`; `python -m primepower_msd.footprint escape-gap csum` / `csum-excess`):
*csum* charges each Clifford location the whole measured two-patch CSUM experiment error (conservative: it includes 2D
rounds of idling of both patches per gate); *csum-excess* charges one p_L(D) as before plus the gate's measured excess
over idling.  At p = 10⁻³ with the gap escape recipe, one [[7,1,3]] round:

| target | Clifford cost model | D | physical qudits |
|---|---|---|---|
| 10⁻¹⁰ | one p_L(D) per CSUM (§5h) | 19 | 5 832 |
| 10⁻¹⁰ | measured excess (*csum-excess*) | 19 | 5 832 |
| 10⁻¹⁰ | whole CSUM experiment (*csum*) | 21 | 7 112 |
| 10⁻¹² | one p_L(D) per CSUM (§5h) | 23 | 8 520 |
| 10⁻¹² | measured excess / whole experiment | 25 | 10 056 |

The measured Clifford layer moves the 10⁻¹⁰ pipeline by at most one distance step and the 10⁻¹² pipeline by one step to
D = 25, which sits at the 10k budget; the sensitivity is the (D+1)/2 power of p_th (7.1 vs 7.55 ×10⁻³ is a factor 2 at
D = 23), so the 10⁻¹² row should be read as 8.5–10k.  Caveats: the model still has no census of idle rounds between
CSUM layers (the *csum* variant over-charges them, *csum-excess* omits them); the d = 8 sweep (same grid, 40 points) gives the same A and a
threshold 0–6% lower, within the scatter between bases; the shadow table is a majority vote over faults sharing an edge (no
ambiguous edges at D = 3; `SequentialDecoder.ambiguous` reports them).

## 5j. Host-code census of the Clifford layer: the depolarizing a_C under-counts (`host_census.py`)

§5e's a_C = 0.357 assumes every Pauli of a failing logical gate is equally likely (depolarizing p_C), and §5f–5i charged
each Clifford location one host logical error p_L(D) or the whole measured CSUM experiment.  Neither is the host's noise:
a surface-code logical CSUM fails mostly by a *single-wire* logical Pauli, a patch that waits fails per round, a Fourier
gate costs a patch rotation (or nothing, if the frame is tracked), and a readout fails like one round.  `host_census.py`
schedules the [[7,1,3]] s = 1 gadget circuit of `meas_circuit.build` into rounds (CSUM = 1, F/FD = τ_F, R/M = 1; 45 CSUMs,
depth 31), injects every single-wire logical Z^a and X^a at every CSUM wire, idle patch-round, Fourier gate, reset and
readout, and counts the undetected bad outputs per unit of per-location error — the *exposure* N of each location class.
The depolarizing fault set reproduces 0.357 (Z-type) and 2.92 (any) exactly.  Z-type exposures per output at d = 4:

| location class | exposure (weight) | undetected bad outputs, any type | Z-type |
|---|---|---|---|
| CSUM wires (90) | 90 | 4.67 (+ 5.67 X-type) | **4.67** |
| idle patch-rounds (130 at τ_F = 0) | 130 | 5.33 (+ 19.0 X-type) | **5.33** |
| Fourier gates (τ_F = 15 rounds each) | 135 | 0 (+ 30 X-type) | 0 |
| resets (8), readouts (7) | 15 | 2.0 (+0) | 0 |

Only Z-type gate and idle faults survive (the check projects X-type faults away, §5e), Fourier rotations and readouts
contribute nothing of Z type, and a τ_F = 15 rotation per Fourier gate adds 14 idle rounds of exposure (the output waits).
The floor per output is therefore

  floor(p, D) = 4.67 q_gate(D) + 5.33 q_round(D),   q_round = Z-type logical error per patch per round = p_base2,X(D) / 4D,
  q_gate = Z-type error per wire per logical CSUM = (p_csum,X − p_base2,X)/2 + q_round  (X-basis fits of §5i),

against a_C p_L(D) = 0.357 × 0.053 (p/7.55×10⁻³)^{(D+1)/2}.  Why the old coefficient is 10× too small: a_C counts one
gate's worth of *depolarizing* failures, 91 bad of 255 Paulis; the host's failures are concentrated on exactly the
single-wire Z-type Paulis that survive, so per unit of gate-failure probability about 2.3 outputs go bad instead of 0.36,
and the idle rounds, never charged before, add as much again.  At p = 10⁻³:

| D | a_C p_L(D) (§5f–h) | *csum* (§5i, conservative) | census, CSUM excess from the fit | census, CSUM = one extra round |
|---|---|---|---|---|
| 19 | 3.1×10⁻¹¹ | 2.4×10⁻¹⁰ | 4.3×10⁻¹⁰ | 1.3×10⁻¹⁰ |
| 21 | 4.2×10⁻¹² | 3.3×10⁻¹¹ | 6.2×10⁻¹¹ | 1.9×10⁻¹¹ |
| 23 | 5.5×10⁻¹³ | 4.7×10⁻¹² | 9.1×10⁻¹² | 2.8×10⁻¹² |
| 25 | 7.3×10⁻¹⁴ | 6.6×10⁻¹³ | 1.3×10⁻¹² | 4.0×10⁻¹³ |
| 27 | 9.7×10⁻¹⁵ | 9.3×10⁻¹⁴ | 2.0×10⁻¹³ | 6.0×10⁻¹⁴ |

The two census columns bracket the one uncertain input: the CSUM's excess over idling.  The fits give the CSUM experiment
1.11× the two-patch memory, i.e. an excess of ≈ 0.4 D patch-rounds per gate (10 rounds at D = 23), but the per-D ratios
(1.10, 1.09, 1.04, 1.33 in the X basis at D = 3–9) cannot distinguish that from a constant one extra round per wire; the
"one extra round" column is the optimistic reading.  **Fixed-D measurement** (`csum_excess.log`, 10⁶ shots per point, 4 workers,
2.4 h): CSUM over no-gate memory, both decoded as in §5i,

| D | basis | p | CSUM / memory failures | ratio | excess in patch-rounds (4D × (ratio − 1)) | one extra round per patch |
|---|---|---|---|---|---|---|
| 5 | X | 2×10⁻³ | 6 156 / 5 604 | 1.099 ± 0.020 | 2.0 ± 0.4 | 2 |
| 5 | Z | 2×10⁻³ | 5 315 / 4 813 | 1.104 ± 0.022 | 2.1 ± 0.4 | 2 |
| 5 | X, Z | 10⁻³ | 787 / 785, 686 / 655 | 1.00 ± 0.05, 1.05 ± 0.06 | 0.1 ± 1.0, 0.9 ± 1.1 | 2 |
| 7 | X | 2×10⁻³ | 1 699 / 1 496 | 1.136 ± 0.040 | 3.8 ± 1.1 | 2 |
| 7 | X | 3×10⁻³ | 8 532 / 7 685 | 1.110 ± 0.017 | 3.1 ± 0.5 | 2 |
| 7 | Z | 2×10⁻³ | 1 429 / 1 303 | 1.097 ± 0.042 | 2.7 ± 1.2 | 2 |
| 7 | Z | 3×10⁻³ | 7 056 / 6 197 | 1.139 ± 0.020 | 3.9 ± 0.6 | 2 |

The excess grows with D — 2.0 ± 0.3 patch-rounds at D = 5, 3.4 ± 0.4 at D = 7 — as ≈ 0.45 D, which is the fitted
0.11 × 4D; a constant one extra round per patch is excluded at D = 7 (3.5σ).  The copying mechanism explains the
scaling: the layer propagates the control's whole *uncorrected* error history (∝ D rounds) into the target as
correlated shadows, which the Pauli-frame decoder removes only when the source decode is right.  So the **"CSUM excess
from the fit" column is the measured one**; the "one round" column is dropped.  (At D = 5 the 10⁻³ points show less
excess than at 2×10⁻³, 0.5 ± 0.7 vs 2.0 ± 0.3 rounds, hinting at a higher power of p in the excess; resolved below.)
**p-dependence** (`csum_excess_p.log`, 10⁶ shots per point, lenore, finished 2026-11-02; ratio, excess in patch-rounds):

| D | p = 1.5×10⁻³ (X / Z) | 3×10⁻³ (X / Z) | 4×10⁻³ (X / Z) |
|---|---|---|---|
| 5 | 1.14 / 1.13 (2.8 / 2.6 ± 0.7) | 1.11 / 1.14 (2.3 / 2.8 ± 0.3) | 1.14 / 1.14 (2.8 / 2.9 ± 0.2) |
| 7 | 1.13 / 1.06 (3.6 / 1.8 ± 2.0) | (above) | 1.14 / 1.15 (4.0 / 4.3 ± 0.3) |
| 9 | — | 1.14 / 1.13 (5.1 / 4.6 ± 1.2) | 1.14 / 1.20 (4.9 / 7.0 ± 0.6) |

The ratio is p-independent from 1.5×10⁻³ to 4×10⁻³ (1.10–1.15; the D = 5, 10⁻³ points are a 2σ low), so the excess is
the same power of p as the memory and grows ≈ 0.55 D patch-rounds (ratio ≈ 1.13 against the fitted 1.11).  That is a 2%
change in the CSUM error per location: no footprint change.
**Footprint** (`python -m primepower_msd.footprint escape-gap census` /
`census-round`), p = 10⁻³, one [[7,1,3]] round, gap escape:

| target | a_C p_L (§5h) | census (fit) | census (one round) |
|---|---|---|---|
| 10⁻¹⁰ | D = 19, 5 832 | D = 21, 7 112 | D = 21, 7 112 |
| 10⁻¹² | D = 23, 8 520 | D = 27, 11 720 | D = 25, 10 056 |
| 10⁻¹⁰ at 5×10⁻⁴ | D = 15, 3 656 | D = 15, 3 656 | D = 15, 3 656 |
| 10⁻¹² at 5×10⁻⁴ | D = 17, 4 680 | D = 19, 5 832 | D = 19, 5 832 |

The 10⁻¹⁰ pipeline at 10⁻³ is 7 112 qudits with the Clifford layer measured and censused (one distance step above the
§5h figure); 10⁻¹² at 10⁻³ needs D = 27 (11 720, the fit column, now measured), over the 10k budget, and 5.8k at 5×10⁻⁴.  Caveats: the census
takes the logical CSUM's failures as single-wire (correlated two-wire logical failures are not weighted; the Pauli-frame
decoder removes most of the copying, §5i); τ_F = 0 (Fourier gates by frame tracking); the exposures are exact for the
dense encoder of the s = 1 gadget (superseded by the sparse census below); d = 4 exposures.

**Sparse-encoder census** (`host_census.gadget(d, sparse=True)`, `scratchpad/sparse_census_scan.py` →
`runs/meas_distill/sparse_census_d{4,8}.jsonl`, 200 / 100 sparse normal bases and encoder networks, 2026-11-01).  The
exposures depend on *which* single-wire faults the check misses, not on the CSUM count: the 29-CSUM networks (the
12-CSUM encoder of §5e plus the check and decoder) sit at gate 3 / rounds 3, while the best networks (41 CSUMs at d = 4,
43 at d = 8, depth 35–37, N = (3,0,0,0,0,1,1) resp. (7,0,0,0,0,1,1)) reach **gate 1.0 / rounds 2.0** (17 with τ_F = 15),
the same at d = 4 and d = 8 (dense d = 8: 3.71 / 6.14).  The inner coefficient is untouched (C₃ = 85 at d = 4, 185 at
d = 8 for every basis).  Floor at p = 10⁻³, D = 21: 1.4×10⁻¹¹ vs 6.2×10⁻¹¹ dense (4.3× lower).  `footprint escape-gap
census-sparse` (`host_census.EXPOSURE_713_SPARSE`):

| target | census, dense | census, best sparse |
|---|---|---|
| 10⁻¹⁰ at 10⁻³ | D = 21, 7 112 | D = 21, 7 112 (err 1.4×10⁻¹¹) |
| 10⁻¹² at 10⁻³ | D = 27, 11 720 | **D = 25, 10 056** (err 3.1×10⁻¹³) |
| 10⁻¹⁵ at 10⁻³ | D = 33, 17 480 | D = 31, 15 432 |
| 10⁻¹² at 5×10⁻⁴ | D = 19, 5 832 | D = 19, 5 832 |

**Two-wire failures and d-scan** (`host_census.faults_pairs`, `scratchpad/census_dscan.py` →
`runs/meas_distill/census_dscan.jsonl`, 2026-11-02).  Correlated logical Z ⊗ Z failures after every CSUM, either uniform
(all Z^a ⊗ Z^b, weight 1/(d−1)²) or the copy pattern a CSUM makes from one earlier wire error (Z_c^−a Z_t^a, weight
1/(d−1)), counted as undetected bad outputs per unit two-wire failure rate:

| d | dense: gate / rounds | two-wire uniform / copy | best sparse: gate / rounds | two-wire uniform / copy |
|---|---|---|---|---|
| 4 | 4.67 / 5.33 | 1.89 / 1.00 | 1.0 / 2.0 | 0 / 0 |
| 8 | 3.71 / 6.14 | 1.49 / 1.00 | 1.0 / 2.0 | 0 / 0 |
| 16 | 3.33 / 6.07 | 1.25 / 1.00 | 1.0 / 2.0 | 0 / 0 |
| 32 | 3.16 / 6.03 | 1.12 / 1.00 | 1.0 / 2.0 | 0 / 0 |

The best sparse gadget (same network seed at every d: 41 CSUMs at d = 4, 43 at d ≥ 8) is immune to correlated two-wire
CSUM failures — every Z ⊗ Z pattern after a CSUM is caught by the check — so the single-wire caveat above does not apply
to the recipe of record, and its exposures 1.0 / 2.0 are d-independent through d = 32.

10⁻¹⁰ stays at D = 21 (at D = 19 the floor alone is 9.9×10⁻¹¹, no room for the other terms); 10⁻¹² comes within 56 qudits of the budget.

## 5k. Idle noise at every tick (`tick_idle`, `zdsim.add_tick_idle`)

Every model above charges idling once per round (data DEP1 at the reset), and the cultivation circuits not at all.  The
circuit-level "idle at every tick" model adds DEP1(f p) on every live qudit a tick leaves alone: f = 1 is the SD6-style
uniform model (idle as noisy as a gate), f = 0.1 SI1000-like.  Surface memory and logical CSUM: `tick_idle = f` in
`surface_zd.memory_circuit` / `logical_csum.csum_circuit` (F / FD ticks, each of the 4 CSUM steps, the ancilla readout);
any other circuit: `zdsim.add_tick_idle(circ, f p)` (ASAP schedule in circuit order, just-in-time resets, k waiting ticks
composed into one DEP1).

**Host** (d = 4, `zd_d4_tick{1,0.1}.jsonl`, 64 points each, local, 2026-11-02):

| f | p_th (Z / X) | A (Z / X) |
|---|---|---|
| 0 (§5g) | 7.8 / 7.2 ×10⁻³ | 0.046 / 0.053 |
| 0.1 | 7.2 / 7.1 ×10⁻³ | 0.049 / 0.059 |
| 1 | 5.4 / 5.5 ×10⁻³ | 0.084 / 0.092 |

**Logical CSUM** (`csum_d4_tick{1,0.1}.jsonl`, D = 5, 7, 2×10⁵ shots, loranne): CSUM / two-patch-memory ratio 1.03–1.33
at f = 1 and 1.06–1.26 at f = 0.1, the same as without idle (§5i); the excess is 0.5–9 patch-rounds at these statistics
(±2), consistent with ≈ 0.45 D; D = 9, f = 1 (lenore, 4×10⁵ shots, p = 10⁻³ / 1.5×10⁻³): ratio 1.17 (95 / 81 fails) / 1.14
(718 / 631).  So the CSUM and census fits scale with the host, which is what
`scratchpad/footprint_tick_proxy.py` assumes.  Footprint at p = 10⁻³ (escape-gap, sparse census):

| target | f = 0 | f = 0.1 | f = 1 |
|---|---|---|---|
| 10⁻¹⁰ | D = 21, 7 112 | D = 21, 7 112 | D = 25, 10 056 |
| 10⁻¹² | D = 25, 10 056 | D = 25, 10 056 | D = 29, 13 512 |
| 10⁻¹⁰ at 5×10⁻⁴ | D = 15, 3 656 | D = 15, 3 656 | D = 17, 4 680 |

— with the cultivation and escape inputs held at their f = 0 values, which the next paragraph shows is not tenable at f = 1.

**Cultivation** (`cult_sweep --tick f --parallel`, d = 4, grow 3 → 5 r1c2, 10⁷ shots per point, local).  The serial
circuits of §CULTIVATION_PLAN (plaquettes one at a time, linear cat fan-outs) carry ~5 200 idle qudit-ticks at D = 5
against ~860 gate locations, so `ColorCult` / `GrowCult(parallel=True)` adds a parallel schedule: block X / Z plaquette
rounds keeping each plaquette's serial leg order, log-depth cat trees, a second cat register (75 qudits instead of 56),
and a serial final round (the block schedule leaves that round's Z hooks undetected; with it the single-fault scan is 0
again, also under tick idle).  That still leaves ~1 600 idle qudit-ticks (≈ 0.7 idle faults per shot at f = 1, p = 10⁻³):

| f | p = 5×10⁻⁴: accept, p_L | p = 10⁻³: accept, p_L |
|---|---|---|
| 0 (serial, §12) | 0.66, 1.5×10⁻⁷ | 0.45, 9.1×10⁻⁷ |
| 0.1 (parallel) | 0.62, 1.1×10⁻⁶ (7 / 6.2M) | 0.39, 1.05×10⁻⁵ (41 / 3.9M) |
| 1 (parallel) | 0.35, 2.3×10⁻⁴ (789 / 3.5M) | 0.12, 1.7×10⁻³ (2 102 / 1.2M) |

Failures are second order (fault distance 2 holds): long waits compose into DEP1 of a few percent.  At f = 1 these
circuits cannot feed the [[7,1,3]] round, and at f = 0.1 the input error rises 7–12×; the cultivation circuit's depth,
not the host, is the f = 1 bottleneck.  (Superseded by the next two paragraphs: that table was taken without hook
sampling and with a just-in-time-prep bug in `add_tick_idle`; both are fixed, and the f = 1 acceptance at 10⁻³ is 0.29.)

**Hook errors and the end-to-end boundary.**  The cultivation `CSUM` primitive used to apply DEP2 once after a whole
fan-out layer, so an ancilla's hook (a fault part-way through its fan-out) was never sampled.  Only cultivation has such
layers (surface, CSUM, escape and [[7,1,3]] gadgets do not).  With `hooks=True` (DEP2 after each pair) every harmful single
fault sits in the final stabiliser round, where the ideal lookup decode of §12 has nothing after it to catch it: the
lookup p_L at 10⁻³ becomes 1.6×10⁻⁴ (serial) / 4.4×10⁻⁴ (parallel), not 9×10⁻⁷.  That boundary is too pessimistic — in the
pipeline the escape comes next.  `scratchpad/cult_escape_e2e.py` injects each accepted shot's bare residual frame
(`FrameSim(gauge=False)`, qudits mapped by the plaquette isomorphism) into the escape after its noiseless colour-state
prep, in both bases, then runs the escape's own noise, postselection, 2-adic matcher and gap cut 15; a shot fails iff
the net logical (a′, b′) is not a power of the cultivated state's check operator, b′ ≢ a′ (mod 4) (calibrated by injecting
X_L, Z_L, X_L Z_L).  The escape's intrinsic error on trivial frames (`ESCAPE_Z4_GAP`, 3×10⁻⁷) adds on top.
Both bases run with the same escape noise (`Escape.run(chunk_seeded=True)`, same seed: the joint keep decision is one
escape's, agreement 0.9998; an earlier pass with independent seeds squared the residual frames' keep rate and is
superseded), and 2×10⁴ trivial frames per run measure the escape's own keep rate a(cut), so the error is per kept
escape output, p_out = fails / ((accepted − residual) a + kept residual).  Results (`cult_escape_e2e.jsonl`, lines with
`keep_disagree`; 4×10⁶ cultivation shots each at p = 10⁻³, d = 4, grow 3 → 5; 2026-11-03):

| cultivation | escape idle | accept | lookup p_L | p_out, no cut | p_out, cut 12 | p_out, cut 15 | cult. attempts / kept escape (cut 15) |
|---|---|---|---|---|---|---|---|
| serial, no hooks (old model) | 0 | 0.452 | 1.1×10⁻⁶ | 1.6×10⁻⁵ | 0 | 0 (< 3.0×10⁻⁶) | 4.1 |
| serial + hooks | 0 | 0.435 | 1.6×10⁻⁴ | 1.1×10⁻⁴ | 0 | 0 (< 3.2×10⁻⁶) | 4.2 |
| parallel + hooks, f = 0 | 0 | 0.435 | 4.4×10⁻⁴ | 7.2×10⁻⁵ | 1.0×10⁻⁶ (1) | 0 (< 3.1×10⁻⁶) | 4.2 |
| parallel + hooks, f = 0.1 | 0 | 0.417 | 4.6×10⁻⁴ | 1.2×10⁻⁴ | 2.2×10⁻⁶ (2) | 0 (< 3.3×10⁻⁶) | 4.5 |
| parallel + hooks, f = 0.1 | 0.1 | 0.417 | 4.6×10⁻⁴ | 1.1×10⁻⁴ | 2.5×10⁻⁶ (2) | 1.3×10⁻⁶ (1) | 5.4 |
| parallel + hooks, f = 1 | 0 | 0.288 | 9.4×10⁻⁴ | 5.3×10⁻⁴ | 6.8×10⁻⁶ (4) | 1.8×10⁻⁶ (1; < 8.3×10⁻⁶) | 7.0 |
| parallel + hooks, f = 1 | 1 | 0.288 | 9.4×10⁻⁴ | 7.0×10⁻⁴ | 0 (< 1.5×10⁻⁵) | 0 (< 2.6×10⁻⁵) | 34.1 (cut 12: 24.9) |
| one check (r1c1), f = 0 | 0 | 0.520 | 4.5×10⁻⁴ | 8.5×10⁻⁵ | 1.0×10⁻⁵ (12) | 1.1×10⁻⁵ (12) | 3.5 |
| one check, f = 1 | 0 | 0.350 | 9.6×10⁻⁴ | 5.7×10⁻⁴ | 1.4×10⁻⁵ (10) | 1.1×10⁻⁵ (8) | 5.7 |
| one check, f = 1 | 1 | 0.350 | 9.6×10⁻⁴ | 7.1×10⁻⁴ | 1.0×10⁻⁵ (2) | 7.2×10⁻⁶ (1) | 28.9 |

(Bounds 95% CL; the trivial frames never fail at cut ≥ 10.)  The escape removes the hook failures of the two-check
recipe: ≤ 3×10⁻⁶ at f ≤ 0.1 and ≈ 2×10⁻⁶ at f = 1 with an idle-free escape — the same order as the old (hook-free)
9×10⁻⁷.  The one-check recipe leaves ≈ 1.1×10⁻⁵ that no cut touches (wrong states the escape cannot see; 12 events
at every cut 8–18), 10× the two-check recipe for 16% fewer attempts.  The escape's own floor with tick idle
(`graft_variants.jsonl`, variants one+gap-tick{0.1,1}, both bases): f = 0.1, 2×10⁵ shots/basis: discard 49% (cut 15: 52%),
0 fails at cut ≥ 10 (< 3×10⁻⁵); f = 1, 1.5×10⁶ shots/basis: discard 81.5% from the postselection itself (cut 12: 83.5%,
cut 15: 86%), 690 fails before the cut, 1 at cut 12, 0 at cut 15 (< 1.4×10⁻⁵ per basis).  So at f = 1 the escape's
postselection, not the cultivation error, sets the cost.  Footprint (`footprint_tick_proxy.py f cult=a,p escape-gap
census-sparse`): the [[7,1,3]] round is Clifford-floor limited up to p_in ≈ 4×10⁻⁵, so the qudits do not move —
**f = 0: 10⁻¹⁰ at 10⁻³ → D = 21, 7 112 qudits, 63 cultivation attempts/output; f = 0.1 (both): D = 21, 81 attempts;
f = 1, idle-free escape: D = 25, 10 056 qudits, 105 attempts; f = 1 everywhere: D = 25, 10 056 qudits, 511 attempts
(cut 15) or 374 (cut 12); 10⁻¹² → D = 29, 13 512.**
**Lighter escape postselection at f = 1** (variant `none+gap-tick1`: no colour-region postselection, first-order
certification and the gap cut only).  Per sector (10⁶ shots/basis, `graft_variants.jsonl`): Z cut 13 / 14 / 15 →
discard 52 / 61 / 68%, p_fail 2.1×10⁻⁵ / 7.7×10⁻⁶ / 0 (< 9×10⁻⁶); the X gap never reaches 14 (max 13.3), cut 12 / 13 →
62 / 67%, 1.8×10⁻⁵ / 6×10⁻⁶.  Joint two-sector keep on trivial frames with common noise
(`scratchpad/escape_joint_cut.py`, 3×10⁵ frames, `runs/surface/escape_joint_cut.jsonl`):

| variant | cut (Z, X) | joint keep | error (per-sector runs, summed) |
|---|---|---|---|
| one+gap-tick1 (recipe) | (12, 12) | 0.149 | ≈ 4×10⁻⁶ |
| one+gap-tick1 | (15, 15) | 0.108 | < 1.4×10⁻⁵ (0 events) |
| none+gap-tick1 | (13, 13) | 0.223 | ≈ 2.7×10⁻⁵ |
| none+gap-tick1 | (14, 13) | 0.191 | ≈ 1.4×10⁻⁵ |

So dropping the colour postselection buys 1.3× keep at (14, 13) for ≈ 3× the escape error, still under the [[7,1,3]]
tolerance (≈ 4×10⁻⁵): f = 1 everywhere would go from 374 to ≈ 290 cultivation attempts/output, same 10 056 qudits.  Not
adopted — the gain is small, its residual-frame (end-to-end) behaviour is untested, and its Z/X keep decisions disagree
on 6% of shots (the certified-pattern discards see the basis-dependent readout), so its joint keep is uncertain at that
level.  The f = 1 cost is set by the escape's colour-region decoding at 1.7× more locations, not by the cut.
**End to end at 5×10⁻⁴** (lenore, 2×10⁷ cultivation shots per config, common-noise escape, `cult_escape_e2e.jsonl`):

| config | escape | cult. accept | p_out no cut | cut 12 | cut 15 | attempts / kept escape (cut 15) |
|---|---|---|---|---|---|---|
| parallel + hooks, f = 0 | idle-free | 0.660 | 2.9×10⁻⁵ | 6.1×10⁻⁷ (6) | 2.0×10⁻⁷ (2) | 2.04 |
| parallel + hooks, f = 0.1 | f = 0.1 | 0.646 | 5.2×10⁻⁵ | 3.3×10⁻⁷ (3) | 1.1×10⁻⁷ (1) | 2.21 |
| parallel + hooks, f = 1 | idle-free | 0.536 | 2.5×10⁻⁴ | 2.7×10⁻⁶ (21) | 9.1×10⁻⁷ (7) | 2.60 |
| parallel + hooks, f = 1 | f = 1 | 0.536 | 2.7×10⁻⁴ | 3.5×10⁻⁶ (15) | 1.7×10⁻⁶ (7) | 4.87 |

The f = 1 escape keeps 40% of trivial frames at cut 15 (vs 14% at 10⁻³), so the escape cost that dominates at 10⁻³
(34 attempts per kept escape) shrinks to 4.9 at 5×10⁻⁴.  Footprint (`footprint_tick_proxy.py f e2e=p,attempts,p_in
escape-gap census-sparse`, the end-to-end numbers replacing cultivation + escape): **10⁻¹⁰ at 5×10⁻⁴: f ≤ 0.1 → D = 15,
3 656 qudits, 31–33 attempts/output; f = 1 → D = 17, 4 680 qudits, 39 attempts (idle-free escape) or 73 (f = 1
everywhere); 10⁻¹² → D = 19, 5 832 (f ≤ 0.1) / D = 21, 7 112 (f = 1).**

**What p_out counts.**  p_out in the end-to-end tables has only the failures of frames that cultivation left nontrivial in
its numerator; the clean frames, the great majority of kept outputs, enter the denominator only (20 000 of them per run, too
few to see their failure rate).  The total input error is p_in = p_out + the escape's own floor on clean frames, taken from
the separate per-sector runs (`graft_variants.jsonl`): negligible for an idle-free escape (5×10⁻⁸), ≈ 4×10⁻⁶ (cut 12) and
< 2.8×10⁻⁵ summed (cut 15, 0 events) for one+gap-tick1 at 10⁻³; not measured at f = 1 below 10⁻³.  The footprints do not
move: rerunning them with p_in = 3×10⁻⁵ at 5×10⁻⁴ and 7×10⁻⁴ gives the same D, since the round is Clifford-floor limited up
to p_in ≈ 4×10⁻⁵.

**End to end at 7×10⁻⁴** (lenore, 10⁷ shots): parallel + hooks, f = 0: accept 0.558, cut 15 2.7×10⁻⁷ (1), 2.73 attempts per
kept escape; f = 1 everywhere: accept 0.418, cut 15 2.0×10⁻⁶ (2), escape keep 0.255, 10.0 attempts.  Attempts per kept
escape at f = 1 everywhere, cut 15: 34.9 / 10.0 / 4.9 at 10⁻³ / 7×10⁻⁴ / 5×10⁻⁴.  Footprint: 10⁻¹⁰ → f = 0: D = 17, 4 680
qudits, 41 attempts/output; f = 1: D = 19, 5 832, 151 attempts; 10⁻¹² → D = 21, 7 112 / D = 25, 10 056.

**Lighter escape end to end at f = 1, 10⁻³** (lenore, 1.6×10⁷ shots, same cultivation frames, joint cuts (Z, X)):

| escape | cut (Z, X) | joint keep | p_out (events) | floor (§ above, per-sector) | attempts per kept | attempts/output |
|---|---|---|---|---|---|---|
| one+gap-tick1 | (12, 12) | 0.150 | 6.4×10⁻⁶ (4) | ≈ 4×10⁻⁶ | 25.4 | 381 |
| one+gap-tick1 | (15, 15) | 0.111 | 6.5×10⁻⁶ (3) | < 2.8×10⁻⁵ | 34.9 | 523 |
| none+gap-tick1 | (14, 13) | 0.188 | 1.3×10⁻⁶ (1) | ≈ 1.4×10⁻⁵ | 20.4 | 305 |
| none+gap-tick1 | (13, 13) | 0.221 | 1.1×10⁻⁶ (1) | ≈ 2.7×10⁻⁵ | 17.3 | 260 |

The residual frames do not punish the lighter escape.  Superseded below for the floor and the keep rule.

**Keep rules, total error** (`scratchpad/escape_keep_rules.py`, `runs/surface/escape_keep_rules.jsonl`; lenore, residual frames
of 1.6×10⁷ f = 1 cultivation shots + 4×10⁶ clean frames per escape, common noise; every mask-kept shot decoded, so failures
on shots where the certified-pattern discards disagree are sampled; 15 inputs per output).  Total = (residual + clean failures,
clean scaled to the accepted count) / kept:

| escape, rule | cut (Z, X) | keep (clean) | total error (residual + clean events) | attempts/output |
|---|---|---|---|---|
| one+gap-tick1, either | (12, 12) | 0.149 | 9.7×10⁻⁶ (4 + 2) | 385 |
| one+gap-tick1, either | (15, 13) | 0.121 | 4.0×10⁻⁶ (2 + 0) | 474 |
| one+gap-tick1, either | (15, 15) | 0.108 | 0 events (< 6.7×10⁻⁶) | 535 |
| none+gap-tick1, gap only | (12, 12) | 0.280 | 5.8×10⁻⁵ (5 + 62) | 204 |
| **none+gap-tick1, gap only** | **(13, 13)** | **0.222** | **1.3×10⁻⁵ (2 + 10)** | **258** |
| none+gap-tick1, gap only | (14, 13) | 0.191 | 5.1×10⁻⁶ (1 + 3) | 301 |
| none+gap-tick1, gap only | (15, 13) | 0.164 | 2.9×10⁻⁶ (1 + 1) | 350 |

The keep rule no longer matters: the two runs' mask keeps never disagree, certified-pattern hits disagree on 6.8% of shots, and
the gap cut removes them.  At (14, 13) and (15, 13) the four rules (no certified discards, either basis, Z only, X only) give
identical failures; at (13, 13) discarding on a hit changes 12 events to 10.  So the certified discards can be dropped and the
Z / X keep disagreement is gone.  The earlier per-sector floors (≈ 2.7×10⁻⁵, ≈ 1.4×10⁻⁵) were pessimistic by 2–4×.
**Adopted for f = 1 at 10⁻³: no colour postselection, gap only, (13, 13): 1.3×10⁻⁵, 258 attempts/output, against 385 for the
old recipe at (12, 12), D = 25, 10 056 qudits unchanged (tolerance ≈ 4×10⁻⁵; (14, 13) is the choice for a 2.6× smaller
error at 301 attempts).**  Limits: the X gap saturates at 13.3, just above the cut, so the keep is sensitive to it; each
sector's gap is computed with that basis's own final readout, whereas a device continuing in the surface code gets it from
later rounds (not simulated); measured at p = 10⁻³, f = 1 only, so the 7×10⁻⁴ and 5×10⁻⁴ lines above still use the recipe.

**Decision without the final readout** (`Escape(gap_window="syndrome")`, local smoke runs, 10⁵ cultivation shots + 10⁴ clean
frames, same shots as the readout gap; `runs/surface/escape_gap_window_smoke.jsonl`).  A second decoder sees the same
detectors minus the final data readout.  Its gap collapses: max 13.0 / 12.8 (Z / X) against 16.9 / 13.3, keep at a symmetric
cut 10 is 1.9% (readout gap: 41%), with gap correlation 0.36 / 0.55.  Cause: with an open time boundary the split-boundary
matcher labels each last-round time-boundary edge by its potential, so a last-round flip on either side of the logical
representative gives a path B₀ → flip → one data edge → flip → B₁ for ≈ 2 measurement + 1 data weights in every shot,
which caps the gap; a three-round buffer after the escape does not help (max 12.6 / 12.0).  A commit-time observable (only
faults before the buffer count) is not a homology class (825 potential conflicts per level vs 5–8), so that construction is
invalid.  On the same circuits the readout gap does not depend on a buffer between escape and readout: with 3 buffer rounds of
the d₂ = 15 code, keep at (10, 10) / (12, 12) / (13, 13) / (14, 13) = 0.408 / 0.283 / 0.223 / 0.186 vs 0.410 / 0.284 / 0.223 /
0.191 without.  So the gap's information is the escape region's, but it needs a closed time boundary somewhere later (a
logical measurement, e.g. at consumption); an immediate decision with an open boundary is not available with this matcher.
Open: a gap estimator for open windows.

**Deferred decision in the [[7,1,3]] round** (analytic, f = 1, p = 10⁻³, the keep-rules shots above).  The O3 [[7,1,3]] s=1
stage consumes 15 inputs per output, one at a time.  Each input's patch is measured when it is consumed, but the other sector's
boundary closes only when the block is read out, so every input gap is known only when the round ends.  The per-input bins of the
none-escape (weighted residual + clean frames): gap ≥ (13, 13) 20.2% of cultivation-accepted inputs at 1.3×10⁻⁵, [10, 13) 17.8%
at 6.7×10⁻⁴, < 10 62.0% at 0.151.

| policy at the round's end | round acceptance | output error | attempts / output |
|---|---|---|---|
| reject unless all 15 inputs have gap ≥ 13 | 3.9×10⁻¹¹ | 7×10⁻¹⁵ | 1.4×10¹² |
| accept ≤ 1 / 2 / 8 inputs below 13 | 2.1×10⁻⁹ / 5.2×10⁻⁸ / 7.9×10⁻³ | 1.2×10⁻¹¹ / 1.5×10⁻⁸ / 5×10⁻⁴ | 2.5×10¹⁰ / 1.0×10⁹ / 6.6×10³ |
| ignore the gap (inputs at 9.4×10⁻²) | 0.26 | 2.2×10⁻³ | 10⁻¹⁰ unreachable at D ≤ 41 |

(Output error c e₃(q)/C(15,3) over the input errors q, c = 3.148, acceptance exp(−Σq); this averages over input positions.)  So
a gap decision cannot be deferred to the round: 15 inputs at 20% keep each leave nothing.  The gap must be decided per input
before it is consumed, and that needs a closed boundary on the input alone, which would destroy it.

**Immediate-decision recipe.**  The colour-region postselection uses only syndrome-round detectors: final-readout detectors are
built with post = False.  So it is decided before consumption, and frame decoding can still use the later readout.  The one-class
escape with no gap cut (rule none, same shots): 3.59×10⁻³ per kept input, 20.5 attempts per kept escape.  Footprint
(`footprint_tick_proxy.py 1 e2e=1e-3,20.54,3.59e-3 escape-gap census-sparse`): 10⁻¹⁰ at 10⁻³ → D = 25, two [[7,1,3]] rounds
on the same 8 logical qudits, **10 056 qudits (unchanged), 4 877 cultivation attempts/output (vs 258 deferred)**; the same for
10⁻¹².  The 19× is throughput, i.e. factory count or time, not qudits per factory.  Every gap-cut number in §5h–§5k (the cut-15
recipe of record, the 5×10⁻⁴ / 7×10⁻⁴ tables, the (13, 13) adoption) assumes a decision that needs the final readout.  They hold
only where the escaped state can be read out before it is used, which the HHPW round does not allow.  
**Immediate decision with a syndrome-only gap** (variant `one+gap-tick1-syn`: one colour class plus the complementary gap of a
decoder that sees no final readout; f = 1; local, 2026-11-07; `runs/surface/escape_keep_rules.jsonl`, `escape_immediate.log`).
Shots: 4×10⁶ cultivation + 10⁶ clean frames at 10⁻³ and 7×10⁻⁴, 2×10⁶ + 5×10⁵ at 5×10⁻⁴; at 10⁻³ pooled with a replica (1.2×10⁷ + 3×10⁶, EKR_SEED = 100000, 2026-11-08), 1.6×10⁷ shots in all (`scratchpad/pool_syn.py`).  The cut-0 row at 10⁻³ (3.58×10⁻³,
20.5 attempts per kept escape) reproduces the 1.6×10⁷-shot run.  At every p the input error drops 4–6× between symmetric cuts
6 and 7, enough for a single [[7,1,3]] round.  Zero-failure points use 3/N_kept.

| p | cut | input error (events) | attempts / kept | 10⁻¹⁰: D, qudits, rounds | attempts / output | 90% upper limit |
|---|---|---|---|---|---|---|
| 10⁻³ | 0 | 3.6×10⁻³ (688) | 20.5 | 25, 10 056, 2 | 4 876 | – |
| 10⁻³ | **7** | 1.7×10⁻⁴ (21) | 128 | 25, 10 056, 1 | **1 917** | 2.3×10⁻⁴ → 1 919 |
| 10⁻³ | 8 | 7.6×10⁻⁵ (7) | 172 | 25, 10 056, 1 | 2 583 | 1.3×10⁻⁴ → 2 585 |
| 10⁻³ | 9 | 2.1×10⁻⁵ (1) | 341 | 25, 10 056, 1 | 5 123 | – |
| 7×10⁻⁴ | 0 | 1.4×10⁻³ (514) | 8.3 | 19, 5 832, 2 | 1 909 | – |
| 7×10⁻⁴ | **7** | 1.0×10⁻⁴ (11) | 27.2 | 19, 5 832, 1 | **408** | 1.6×10⁻⁴ → 409 |
| 5×10⁻⁴ | 0 | 7.1×10⁻⁴ (222) | 4.5 | 17, 4 680, 2 | 1 034 | – |
| 5×10⁻⁴ | 6 | 2.8×10⁻⁴ (65) | 7.7 | 17, 4 680, 1 | 116 | 3.3×10⁻⁴ → 2 rounds, 1 741 |
| 5×10⁻⁴ | **7** | 4.7×10⁻⁵ (6) | 9.4 | 17, 4 680, 1 | **141** | 8.4×10⁻⁵ → 141 |

**Recipe of record (immediate decision, f = 1):** superseded at 10⁻³ by the closed-window gap below (cut 7, 517 attempts/output); the syndrome-only recipe: one colour class plus a syndrome-only gap cut 7 at every p.  The pooled 10⁻³
run puts cut 7 at 1.7×10⁻⁴ (21 events; the first run's 5 events had suggested 3.4×10⁻⁴ at the upper limit, i.e. two rounds), so
cut 7 replaces cut 8 there.  Qudits are unchanged everywhere (10 056 / 5 832 / 4 680 for 10⁻¹⁰).  Attempts/output are 1 917 / 408 /
141, against 258 / 151 / 73 for the deferred gap, which is infeasible: 7.4×, 2.7× and 1.9×.  10⁻¹² at 10⁻³ needs D = 29 (13 512)
at cut 7 or 8; cut 9 gets it in one round at 5 123 attempts.  At 5×10⁻⁴, cut 7 also gives 10⁻¹² in one round (D = 21, 7 112
qudits, 141 attempts).

**Closed-window gap** (variant `one+gap-tick1-closed`, `gap_window='closed'`, commit a245b37; smoke on loranne 2026-11-08, `runs/surface/escape_keep_rules_closed_smoke.jsonl`,
10⁵ cultivation shots + 10⁴ clean frames at 10⁻³, same seeds as the syndrome-gap run).  The second decoder drops the basis faults
that flip both a final-readout detector and a sector detector, i.e. it closes the time boundary at the last syndrome round
without using the readout.  0 potential conflicts (`runs/surface/closed_window_conflicts.log`), so it is a well-defined homology
window, but it is a heuristic and is scored only against the readout truth.  Its gap reaches 25.5 / 24.6 (the readout gap's
maximum; the syndrome-only gap stops at 13.0 / 12.8).  Keep (clean frames, of all cultivation-accepted):

| cut | 6 | 8 | 10 | 12 | 14 |
|---|---|---|---|---|---|
| readout gap | 0.183 | 0.177 | 0.169 | 0.152 | 0.127 |
| closed window | 0.119 | 0.100 | 0.082 | 0.064 | 0.046 |
| closed window + 3 buffer rounds | 0.126 | 0.107 | 0.091 | 0.074 | 0.054 |
| syndrome only (1.6×10⁷ shots) | 0.040 | 0.022 | 0.0072 | 0.0024 | – |

At cut 8 the closed window keeps 4.5× more than the syndrome-only gap (38 vs 172 attempts per kept escape).  Failures in the smoke
are 1 clean event at cuts 7–8 and none from cut 9, so its error at a cut is not yet known at the 10⁻⁴ level.  If it matches the
syndrome-only gap's error at equal cut, the 10⁻³ recipe drops from 1 917 to about 530 attempts/output (cut 7, 35 per kept).

*Measured* (local, 2026-11-08, 4×10⁶ cultivation shots + 10⁶ clean frames at 10⁻³, EKR_SEED = 0, i.e. the same cultivation
shots as the first syndrome-gap run; `runs/surface/escape_keep_rules.jsonl`).  Events are residual + clean.

| cut | closed window: error (events), 90% UL | attempts / kept | syndrome only (1.6×10⁷ pooled) | attempts / kept |
|---|---|---|---|---|
| 0 | 3.6×10⁻³ (688) | 20.5 | 3.6×10⁻³ | 20.5 |
| 6 | 7.6×10⁻⁴ (96) | 31.6 | 7.9×10⁻⁴ | 95.9 |
| 7 | 1.6×10⁻⁴ (4+14), 2.2×10⁻⁴ | **34.4** | 1.7×10⁻⁴ | 127.5 |
| 8 | 9.5×10⁻⁵ (1+9), 1.5×10⁻⁴ | 37.3 | 7.6×10⁻⁵ | 172 |
| 10 | 3.4×10⁻⁵ (1+2), 7.7×10⁻⁵ | 45.2 | 3.3×10⁻⁵ | 530 |
| 12 | 0, < 3.4×10⁻⁵ | 57.8 | 0 | 1 581 |

The error at a given cut is the same as the syndrome-only gap's (cut 7: 1.6 vs 1.7×10⁻⁴; the 4–6× drop between cuts 6 and 7 is
there too), while the keep is 3.7× higher at cut 7 and 12× at cut 10.  So dropping the bridging faults keeps the gap's
information and removes the open-boundary cap.  Footprint (`footprint_tick_proxy.py 1 e2e=1e-3,A,q escape-gap census-sparse`):
10⁻¹⁰ at 10⁻³ at cut 7 → D = 25, one round, **10 056 qudits, 517 attempts/output** (518 at the upper limit), against 1 917 for
the syndrome-only gap and 258 for the infeasible deferred gap.  10⁻¹² at 10⁻³: cut 12 → D = 29, one round, 13 512 qudits, 867
attempts (robust at the upper limit); cut 10 gives 678 at its central value but two rounds at its upper limit.

*At 7×10⁻⁴ and 5×10⁻⁴* (local, 2026-11-09, 4×10⁶ + 10⁶ and 2×10⁶ + 5×10⁵, the syndrome-gap runs' seeds;
`scratchpad/compare_gap.py p variant`).  Error (residual + clean events) and attempts per kept escape:

| p | cut | closed window | syndrome only |
|---|---|---|---|
| 7×10⁻⁴ | 6 | 4.4×10⁻⁴ (151), 10.9 | 4.5×10⁻⁴ (88), 19.0 |
| 7×10⁻⁴ | **7** | 6.5×10⁻⁵ (6+11), UL 1.0×10⁻⁴, **11.4** | 1.0×10⁻⁴ (11), 27.2 |
| 7×10⁻⁴ | 8 | 3.5×10⁻⁵ (4+5), UL 6.4×10⁻⁵, 12.0 | 8.3×10⁻⁵ (8), 31.2 |
| 7×10⁻⁴ | 10 | 6.6×10⁻⁶ (2+0), UL 2.7×10⁻⁵, 13.2 | 0, 59.4 |
| 5×10⁻⁴ | 6 | 2.9×10⁻⁴ (98), 5.4 | 2.8×10⁻⁴ (65), 7.7 |
| 5×10⁻⁴ | **7** | 2.8×10⁻⁵ (4+3), UL 6.6×10⁻⁵, **5.6** | 4.7×10⁻⁵ (6), 9.4 |
| 5×10⁻⁴ | 12 | 6.6×10⁻⁶ (2+0), UL 3.5×10⁻⁵, 6.6 | 0, 25.5 |

Same pattern as at 10⁻³: equal or lower error at each cut, 2.4× (7×10⁻⁴) and 1.7× (5×10⁻⁴) the keep at cut 7.  A few residual
frames (1–2) fail with closed gaps up to 14; they set a floor near 5×10⁻⁶, well below what one round needs.

**Recipe of record (immediate decision, f = 1, 2026-11-09):** one colour class + closed-window gap cut 7.

| p | 10⁻¹⁰: D, qudits, attempts/output | 10⁻¹²: D, qudits, attempts/output | syndrome-only gap (10⁻¹⁰) | deferred (infeasible) |
|---|---|---|---|---|
| 10⁻³ | 25, 10 056, **517** | 29, 13 512, 867 (cut 12) | 1 917 | 258 |
| 7×10⁻⁴ | 19, 5 832, **171** (171 at UL) | 25, 10 056, 198 (cut 10, robust; cut 8: 180) | 408 | 151 |
| 5×10⁻⁴ | 17, 4 680, **84** (84 at UL) | 21, 7 112, 84 (cut 7; 99 at cut 12, robust) | 141 | 73 |

The immediate decision now costs only 1.1–2× the deferred one, which cannot be built.

*d = 8, closed window* (EKR_D = 8, 4×10⁶ + 10⁶ at 10⁻³, the d = 8 syndrome-gap run's seeds, local 2026-11-09).  The closed gap
again reaches the readout gap's maximum (25.7 / 26.1) and keeps 3.7× more than the syndrome-only gap at cut 7.  But the error
drop moves from cuts 6→7 to cuts 8→9: cut 7 / 8 / 9 / 10 = 3.4×10⁻⁴ (24+7) / 2.9×10⁻⁴ (21+4) / 3.9×10⁻⁵ (0+3, UL 8.6×10⁻⁵) /
2.9×10⁻⁵ (0+2), attempts per kept 43.4 / 47.0 / 51.8 / 57.6.  The surviving failures at cuts 7–8 are residual (cultivation)
frames; the clean-frame errors agree with d = 4.  So at d = 8 some residual-frame failures carry closed gaps of 7–9, about two
units higher than at d = 4 (no such frames above cut 6 there).  The cut is therefore d-dependent and has to be calibrated per
d.  Recipe at d = 8: closed gap cut 9 → 10⁻¹⁰ at 10⁻³ in D = 25, one round, **10 056 qudits, 778 attempts/output** (778 at the
upper limit; d = 4: 517; d = 8 syndrome-only gap cut 7: 2 428, one round only at its central value).  10⁻¹² at 10⁻³: cut 9 or
10 gives D = 29, 13 512 qudits, 778–864 attempts at the central value, two rounds at the upper limits.  
*Why the cut moves with d* (per-shot dumps of the residual frames, `EKR_DUMP=1`, same seeds, `scratchpad/diag_residual_gap.py`,
`diag_pattern.py`, `runs/surface/ekr_dump_*.npz`, 2026-11-09).  The high-gap residual failures are one frame type: a pure Z
error on colour positions {5, 8, 9, 12} (qudits 21, 33, 35, 46) with values (v, −v, −v, v).  It is not a logical: it fires two
first-round X detectors (values 3v and v at d = 4) and has no logical effect itself.  But no single escape fault makes that
detector pair, so the matcher joins the two defects through escape faults in the wrong class.  Every kept frame of this type
fails: 70 / 70 at d = 4 (418 frames, 3.6×10⁻⁴ per accepted), 39 / 39 at d = 8 (215), and they are 22 of the 24 kept residual
failures with closed gap ≥ 7 at d = 8.  Their closed X gap is pinned at 6.2 (d = 4) and 8.2 (d = 8), which is exactly where
the error drops (cuts 6→7 and 8→9).  So the d-dependence is that of one deterministic misdecoding, not of the gap scale.  The
frame presumably comes from a fault after cultivation's last detector.  A decoder of the joint cultivation + escape circuit would
have it as an error mechanism; ours does not because the residuals are injected.  Fix under test: residual-frame priors
(`Escape(priors=...)`, `build_dem(extra=...)`, `EKR_PRIORS`): every distinct residual frame of the seed-0 sample enters both
decoders' models at its frequency (8 310 / 9 184 distinct frames at d = 4 / 8, `scratchpad/make_priors.py`).  It is evaluated
on an independent cultivation sample (EKR_SEED = 100000), with and without priors on the same shots.

*Priors measured* (EKR_SEED = 100000, 4×10⁶ cultivation shots + 10⁵ clean frames per d, closed window, 10⁻³, 2026-11-09).
Same shots per d, without → with priors; events are residual + clean (one clean event weighs w ≈ 10):

| cut | d = 4 err (events), att/kept | d = 4 + priors | d = 8 | d = 8 + priors |
|---|---|---|---|---|
| 4 | 9.0×10⁻⁴ (82+5), 27.2 | 4.4×10⁻⁴ (12+5), 27.9 | 6.6×10⁻⁴ (29+5), 33.4 | 2.0×10⁻⁴ (4+2), 34.1 |
| 5 | 8.0×10⁻⁴ (68+4), 29.5 | 2.9×10⁻⁴ (5+3), 32.5 | 5.9×10⁻⁴ (25+4), 36.3 | 1.2×10⁻⁴ (2+1), 40.1 |
| 6 | 7.3×10⁻⁴ (61+3), 32.0 | 1.1×10⁻⁴ (1+1), 37.6 | 3.5×10⁻⁴ (25+1), 39.5 | 1.3×10⁻⁴ (1+1), 45.6 |
| 7 | 1.4×10⁻⁴ (6+1), 34.9 | 1.0×10⁻⁵ (1+0), 41.2 | 3.5×10⁻⁴ (22+1), 43.5 | 1.3×10⁻⁴ (0+1), 51.4 |
| 8 | 1.3×10⁻⁴ (4+1), 37.9 | 1.1×10⁻⁵ (1+0), 45.0 | 3.7×10⁻⁴ (21+1), 47.3 | 1.4×10⁻⁴ (0+1), 56.1 |
| 9 | 1.4×10⁻⁴ (3+1), 41.7 | 0 (0), 52.1 | 1.3×10⁻⁵ (1+0), 52.1 | 0 (0), 63.9 |

The priors remove the systematic failure: residual failures at cut 7 fall from 6 to 1 (d = 4) and from 22 to 0 (d = 8), and
the d = 8 plateau at cuts 6–8 is gone.  The no-prior columns reproduce the seed-0 runs (d = 4 cut 7 1.4 vs 1.6×10⁻⁴; d = 8 drop
at 8→9), so the earlier diagnosis holds on fresh shots.  The price is keep: at a fixed cut the priors lower the gap of many
clean-ish shots, so attempts per kept rise by 2–18%.  What is left at cut ≥ 7 is the clean-floor event(s), and the clean sample
(10⁵ frames, w ≈ 10) cannot resolve below ~10⁻⁵, so the small numbers are single events.  Footprints at 10⁻³
(`footprint_tick_proxy.py 1 e2e=...`):
- 10⁻¹⁰: still D = 25, 10 056 qudits.  d = 4 no priors cut 7: 525 attempts/output; with priors, cut 6: 565, cut 7: 618.
  d = 8 with priors cut 5: 603, vs 782 without (cut 9).  So priors make the d = 8 recipe 1.3× cheaper and the cut nearly
  d-independent (5–7), but they do not beat the d = 4 recipe at 10⁻¹⁰.
- 10⁻¹²: d = 4 + priors cut 7 (1.0×10⁻⁵, one event) reaches it in one round: D = 29, 13 512 qudits, 618 attempts/output (vs 867 at
  seed-0 cut 12 without priors, 782 for d = 8 without priors at cut 9, also one event).  This rests on single events and needs
  a larger clean sample before it becomes the recipe of record.

*Larger clean sample* (d = 4 + priors, EKR_SEED = 200000, 4×10⁶ shots + 10⁶ clean frames, w ≈ 1.0, 2026-11-10).  The
single-event 1.0×10⁻⁵ at cut 7 was a downward fluctuation of the clean floor:

| cut | err (residual + clean events) | 90% UL | att/kept | 10⁻¹⁰ attempts/output | 10⁻¹² in one round? |
|---|---|---|---|---|---|
| 6 | 1.6×10⁻⁴ (1+16) | 2.5×10⁻⁴ | 37.2 | — | no |
| 7 | 8.2×10⁻⁵ (1+7) | 1.6×10⁻⁴ | 40.6 | 610 | no (two rounds, 9 146) |
| 8 | 3.4×10⁻⁵ (0+3) | 1.0×10⁻⁴ | 44.4 | 666 | central yes (666, 13 512 q); UL no |
| 9 | 1.3×10⁻⁵ (0+1) | 8.0×10⁻⁵ | 51.1 | 767 | central yes (767); UL no |

With priors the residual frames are no longer the limit: 1 residual failure at cut ≥ 7, against 7 clean ones.  The floor is now
the escape's own clean-frame failures, which priors don't touch.  So: (i) at 10⁻¹⁰ the no-prior d = 4 recipe (cut 7, 1.4×10⁻⁴,
525 attempts/output) stays the record, since at this keep the priors buy nothing that isn't needed.  (ii) at 10⁻¹² priors + cut 8
gives 666 attempts/output at the central value (vs 867 at no-prior cut 12), but no cut has a 90% UL inside the one-round window
(≲4×10⁻⁵).  Settling it needs ~10⁷ clean frames.  (iii) at d = 8, priors remain the fix for the moved cut (603 vs 782).

*10⁷ clean frames* (d = 4 + priors, EKR_SEED = 300000, 4×10⁶ shots + 10⁷ clean, w ≈ 0.10; lenore 100 slices + local 306,
per-slice checkpoints; 2026-11-13).  Pooled with seed 200000 (90% UL = residual and clean Poisson limits added):

| cut | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|
| err (res + clean events) | 1.03×10⁻⁴ (4+98) | 5.2×10⁻⁵ (1+55) | 3.1×10⁻⁵ (1+29) | 1.4×10⁻⁵ (0+9) | 1.3×10⁻⁵ (0+6) | 1.2×10⁻⁵ (0+2) |
| 90% UL | 1.5×10⁻⁴ | 8.9×10⁻⁵ | 6.9×10⁻⁵ | 3.7×10⁻⁵ | 3.7×10⁻⁵ | 3.4×10⁻⁵ |
| att/kept | 40.7 | 44.5 | 51.2 | 60.6 | 69.1 | 83.3 |

Settled: **10⁻¹² at 10⁻³ in one [[7,1,3]] round at the 90% UL = d = 4 + priors, closed cut 10: D = 29, 13 512 qudits, 909
attempts/output** (cut 9: one round only at the central value, 768).  Above cut 9 the error is almost all clean-frame (escape
intrinsic) failures, and the UL floor ~3.5×10⁻⁵ is now set by the residual sample (0 events in 2×10⁵ kept), so a further gain
needs more cultivation shots, not more clean frames.  The earlier no-prior 10⁻¹² figure (cut 12, 867) rests on 10⁵ clean
frames and is superseded.  At 10⁻¹⁰ the priors cut 7 gives 611 (UL one round) vs 525 for the no-prior cut 7 at 1.4–1.6×10⁻⁴.

**d = 16, closed window, no priors** (lenore, EKR_D = 16, 4×10⁶ + 10⁶ clean, 10⁻³, 2026-11-11; w ≈ 0.99):

| cut | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|
| err | 4.0×10⁻⁴ | 3.4×10⁻⁴ | 2.1×10⁻⁴ | 1.9×10⁻⁴ | 1.8×10⁻⁴ | 1.8×10⁻⁵ | 2.1×10⁻⁵ |
| events (res + clean) | 15+22 | 14+14 | 12+4 | 11+2 | 10+1 | 1+0 | 1+0 |
| 90% UL | 5.5×10⁻⁴ | 4.9×10⁻⁴ | 3.5×10⁻⁴ | 3.2×10⁻⁴ | 3.2×10⁻⁴ | 1.1×10⁻⁴ | 1.3×10⁻⁴ |
| att/kept | 43.9 | 49.1 | 53.7 | 59.2 | 66.0 | 73.2 | 83.6 |

The residual-frame plateau continues one step further: the error drop is at cut 10→11 (d = 4: 6→7, d = 8: 8→9), i.e. the
cut moves by 2 per doubling of d, as the pinned gap of the misdecoded frame would (6.2, 8.2, ~10.2; not yet confirmed by a
d = 16 dump).  The clean floor is d-independent (clean events at cut ≥ 8 are 4 / 2 / 1, as at d = 4).  Footprints at 10⁻³
without priors: 10⁻¹⁰ = 10 056 qudits at cut 11, 1 098 attempts/output (one round also at the UL); cut 8 is one round only at
its central value (808).  10⁻¹² at cut 11 is one round at the central value (13 512 q, 1 098), two at the UL.  So without
priors the 10⁻¹⁰ cost per output grows 525 → 782 → 1 098 for d = 4 → 8 → 16; priors (d = 8: 603) are expected to remove most
of that, which needs a d = 16 dump → priors → run.

*d = 16 priors and 5×10⁻⁴ priors* (lenore, 2026-11-14; priors from the seed-0 residual frames, `EKR_FRAMES_ONLY` +
`make_priors.py`: 11 724 / 4 847 distinct frames; validated at EKR_SEED = 100000 without → with priors on the same shots,
closed window).
- d = 16, 10⁻³ (4×10⁶ + 10⁵ clean, w ≈ 9.9).  Without priors the replica reproduces seed 0: residual plateau 12 / 12 / 10 / 8 / 8
  events at cuts 6–10, zero from cut 11.  With priors: residual failures 0 from cut 5 (cut 4: 2+3, cut 5: 0+1 → 1.1×10⁻⁴ at
  43.7 att/kept; cut 6: 0+1, 1.2×10⁻⁴; cut 7: 0 events, 57.2).  The cut is d-independent again (5–7 at d = 4, 8, 16).
  10⁻¹⁰ at 10⁻³: cut 5 → 10 056 qudits, 657 attempts/output at the central value (no priors: 1 098), close to d = 8's 603.
  The UL (single clean event of weight 9.9, UL 4.5×10⁻⁴) is limited by the 10⁵-frame clean sample, not by residual frames.
- d = 4, 5×10⁻⁴ (4×10⁶ + 10⁶ clean, w ≈ 2.0).  Same frame type: without priors the residual plateau is 176 events at cut 6
  and drops to 11 at cut 7; with priors 1 at cut 6.  Cut 6 with priors: 1.5×10⁻⁵ (1+5, UL 3.1×10⁻⁵) at 5.6 att/kept; no priors
  cut 7: 3.5×10⁻⁵ (11+7) at 5.6, reproducing seed 0's 2.8×10⁻⁵.  Footprints unchanged (10⁻¹⁰ = 4 680 q, 84 attempts; 10⁻¹² = 7 112
  q, 84 attempts, either way): at 5×10⁻⁴ the escape is not the limit.
- d = 4, 7×10⁻⁴ (4×10⁶ + 10⁶ clean, w ≈ 1.5; resumed from 8/46 checkpointed slices, 2026-11-14).  Without priors the plateau is
  113 residual events at cut 6, 9 at cut 7 (7.8×10⁻⁵, UL 1.2×10⁻⁴, 11.4 att/kept; seed 0: 6.5×10⁻⁵); with priors 0 residual
  events from cut 6 (6.9×10⁻⁵, all clean, 12.0 att/kept).  10⁻¹⁰ unchanged: 5 832 qudits, 171 attempts/output (no priors cut 7).
  10⁻¹² in one round at the 90% UL: no priors cut 9 (2.5×10⁻⁵, UL 5.5×10⁻⁵): D = 25, 10 056 qudits, 189 attempts/output; with
  priors cut 9 (UL 2.9×10⁻⁵): 213.  So at 7×10⁻⁴ (as at 5×10⁻⁴) the priors remove the residual failures but do not change the
  recipe; they matter at 10⁻³ and above d = 4.
- d = 16 priors, larger clean sample (lenore, EKR_SEED = 200000, 4×10⁶ + 10⁶ clean, w ≈ 0.99, 10⁴-shot checkpointed slices,
  2026-11-18), pooled with the seed-100000 priors line (syndrome gap, closed window):

  | cut | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
  |---|---|---|---|---|---|---|---|
  | err | 2.4×10⁻⁴ | 1.6×10⁻⁴ | 5.1×10⁻⁵ | 4.2×10⁻⁵ | 3.1×10⁻⁵ | 1.8×10⁻⁵ | 0 |
  | events (res + clean) | 0+25 | 0+14 | 0+4 | 0+3 | 0+2 | 0+1 | 0+0 |
  | 90% UL | 3.3×10⁻⁴ | 2.4×10⁻⁴ | 1.2×10⁻⁴ | 1.1×10⁻⁴ | 1.0×10⁻⁴ | 9.4×10⁻⁵ | 7.6×10⁻⁵ |
  | att/kept | 43.3 | 49.5 | 56.3 | 61.8 | 69.3 | 80.7 | 94.8 |

  Residual failures stay at 0 from cut 5 (seed 200000: 1 at cut 4, 0 above).  The 10⁵-clean estimate at cut 5 (1 event,
  1.1×10⁻⁴) was low by 2×: with 10⁶ clean frames the clean floor is 2.4×10⁻⁴ at cut 5, as at d = 4.  10⁻¹⁰ at 10⁻³ in one
  round at the 90% UL: **cut 6, D = 25, 10 056 qudits, 745 attempts/output** (cut 5: one round only at the central value, 652;
  cut 7 at the UL: 846).  No priors (seed 0 + seed 100000 pooled, cut 11: 1 + 0 events, UL 7.4×10⁻⁵): 1 099.  So priors save
  1.5× at d = 16, and the 10⁻¹⁰ cost per output with priors is 611 → 603 → 745 for d = 4 → 8 → 16 (no priors 525 → 782 →
  1 098; d = 4 needs no priors at 10⁻¹⁰).  10⁻¹² at d = 16 is not settled: no cut is one round at the UL with or without priors
  (UL floor 7.4–7.6×10⁻⁵ from zero events); no priors cut 11 is one round at the central value (13 512 q, 1 098).  Settling it
  needs ~3× more of both samples (target UL ≈ 3.5×10⁻⁵, as at d = 4).
- d = 16 priors, 10⁻¹² settled (lenore, EKR_SEED = 300000 and 400000, each 4×10⁶ + 10⁶ clean, nice 19, 2026-11-20); pooled
  over the four priors runs (1.6×10⁷ shots, 3.1×10⁶ clean):

  | cut | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
  |---|---|---|---|---|---|---|---|---|
  | err | 2.2×10⁻⁴ | 1.5×10⁻⁴ | 6.3×10⁻⁵ | 4.5×10⁻⁵ | 2.2×10⁻⁵ | 2.0×10⁻⁵ | 1.5×10⁻⁵ | 0 |
  | events (res + clean) | 1+61 | 1+36 | 0+14 | 0+9 | 0+4 | 0+3 | 0+2 | 0+0 |
  | 90% UL | 2.6×10⁻⁴ | 1.9×10⁻⁴ | 9.9×10⁻⁵ | 7.9×10⁻⁵ | 5.5×10⁻⁵ | 5.5×10⁻⁵ | 5.4×10⁻⁵ | 3.7×10⁻⁵ |
  | att/kept | 43.6 | 49.7 | 56.5 | 62.1 | 69.9 | 81.3 | 95.6 | 113.0 |

  Residual failures: 1 event each at cuts 5–6 in 1.6×10⁷ shots, none from cut 7.  **10⁻¹² at 10⁻³ in one [[7,1,3]] round
  at the 90% UL: cut 12, D = 29, 13 512 qudits, 1 696 attempts/output** (d = 4: 909); at the central value cut 9 suffices
  (1 049).  10⁻¹⁰ unchanged: cut 6 at the UL, 10 056 qudits, 748 attempts/output (cut 5 central 656).  The d = 16 clean floor
  sits ~1.5× above d = 4 at cuts 7–11, so 10⁻¹² costs 1.9× d = 4 per output; the footprint in qudits is d-independent.

**The escape's failure types in the [[7,1,3]] round** (`scratchpad/e2e_713_weighted.py`, 2026-11-21).  The planner's
c = 3.148 (d = 4; 0.539 / 0.114 at d = 8 / 16) assumes every input and T-gate error is Z^e with e uniform on 1..d−1.  A
residual frame (a′, b′) shifts the check eigenvalue by e = b′ − σa′ (σ = 1, the cultivation proxy convention), so the measured
e-distribution of the escape's kept failures replaces the uniform one (the T gates are teleported from the same inputs).
- Exact W = 3 count with value weights (input term + inner term, as `meas_sim.leading_order`; uniform weights reproduce
  3.148 / 0.539 / 0.114): **any single value e ≠ d/2 gives c = 0; e = d/2 alone gives c = 35, the qubit 15-to-1 value**.  The
  ring advantage of the uniform c comes from mixed values; order-2 errors behave as qubit errors.
- Measured mix (kept failures, clean frames weighted by w): d = 4 (seed 300000 priors, 10⁷ clean) π(e = 2) = 0.45–0.52 at
  cuts 5–9 (c = 4.0–4.3) but 7 / 8 at cut 10 and 6 / 6 above (c ≈ 23 at cut 10); d = 16 (seeds 200000–400000 priors) π(e = 8)
  = 0.15–0.22 at cuts 4–6 vs 1/15 uniform (c = 0.24–0.45), cuts 7–9 18 events, c = 1.33; cut 12: no events.
- The first-order Clifford floor is value-independent (census exposures 1.0 gate / 2.0 rounds for odd, d/2 and other even
  values at d = 4, 8), so only the third-order term moves.
- Footprints with the measured c (`footprint_tick_proxy.py ... c713=c`): **10⁻¹⁰ unchanged** — d = 4 no priors cut 7: 517
  attempts/output (one round at the UL with c = 4.3), priors cut 7: 612, d = 16 priors cut 6: 748.  With c = 35 (all-order-2
  worst case) each needs two rounds at the UL, but the measured mix at those cuts rests on 37–91 events.  **10⁻¹²: d = 4 cut
  10 is one round only at the central value (908); at the UL (3.1×10⁻⁵, c = 23) it needs two** — the "settled" d = 4 entry
  above is withdrawn.  d = 16 cut 12 is one round at the UL with the cuts-7–9 mix (c = 1.3; 1 696) and two with c = 35; its
  own mix is unmeasured (0 events).
- So at high gap cuts the escape's surviving clean failures are order-2 (top 2-adic level), and they are the ones the
  [[7,1,3]] round does not suppress as a qudit code.  The peel-gap decoder takes the minimum over 2-adic levels of each level's
  binary complementary gap, computed conditional on the lower levels' chosen correction; an over-confident top-level gap is
  the first suspect (tested below: it is not).

**Per-level gaps of the clean failures** (`scratchpad/escape_level_gaps.py`, `PeelDecoder.last_level_gaps`; d = 4, 10⁻³,
priors_d4_s0, 2×10⁶ clean frames, seeds 500000 (lenore) + 600000 (local), 2026-11-21).  Of 371 278 mask-kept shots, 1 004
fail, with e = 1 / 2 / 3 in 335 / 344 / 325 (π(2) = 0.34 at cut 0, 0.45 at cuts 4–5, 11 / 28 at cut 6, 8 / 18 at cut 7,
5 / 13 at cut 8; cuts 9–13: 5 → 1 events, half to all e = 2).  The min over levels equals the stored gap on every shot.
- **The top-level gap is not over-confident.**  For e = 2 failures the top level carries the minimal gap in 287 / 344 at cut 0
  and 36 / 50 at cut 4: the top-level gap flags them correctly, and the gap cut removes them at the rate it removes odd ones.
  The e = 2 failures that survive cuts ≥ 6 have both levels' gaps ≥ 6 in both bases, and often one basis is saturated at
  15.3 / 15.9 on both levels: one basis is decoded with full confidence and the other is wrong with high gap on both levels.
- **A separate top-level cut gains nothing.**  The best (c₀, c₁) pair (lower-level, top-level cut) at no lower keep matches
  the uniform cut to within one event at every cut 4–12 (cut 8: (7, 9) gives 12 fails at 177 928 kept vs 13 at 173 595; cut 12:
  (10, 13) gives 1 at 109 309 vs 1 at 93 516, chosen in-sample).
- So the high-cut clean floor is high-confidence miscorrection, not a gap-estimate artefact of the level-by-level decoder.
  Lowering it needs a better decoder (joint across 2-adic levels or bases), not a different cut.  The order-2 enrichment at
  high cuts stays as measured above (pooled d = 4 cut 10: 8 / 10 e = 2 events).

**d = 8 priors with 10⁶ clean** (EKR_D = 8, seed 200000, priors_d8_s0, pooled with the seed-100000 10⁵-clean run; local,
2026-11-21, `scratchpad/queue_step2.sh A`).  Pooled error per input (90% UL) / attempts per kept: cut 6 1.8×10⁻⁴ (2.7) / 45.4,
cut 7 9.3×10⁻⁵ (1.65×10⁻⁴) / 51.3, cut 8 3.8×10⁻⁵ (1.0×10⁻⁴) / 55.9, cut 9 1.4×10⁻⁵ (7.4×10⁻⁵) / 63.4, cut 10 0 events
(6.05×10⁻⁵) / 74.7.  Residual failures are 0 from cut 7 (no priors: 46 at cut 7, so priors remove the residual floor at d = 8
as at d = 4, 16).
- Failure values (kept failures, clean weighted by w, cuts 4–9, 35 weighted events): π(e = 4) = 0.18 vs 1/7 uniform, so no
  order-2 enrichment at d = 8 as at d = 4; c = 0.77 (`e2e_713_weighted.py`; uniform 0.539; cuts 6–7 alone 0.38).
- Footprint at 10⁻³ (`footprint_tick_proxy.py 1 e2e=1e-3,A,q c713=c escape-gap census-sparse`): **10⁻¹⁰ one round at the UL:
  cut 7, 10 056 q, 771 attempts/output (c = 0.77); cut 8, 840, one round even with c = 35** (was 2 428 at the central value
  without priors).  **10⁻¹²: one round at the UL at cut 10, D = 29, 13 512 q, 1 122 attempts/output with c = 0.77**; with
  c = 35 it needs two (16 823); the cut-10 mix itself is unmeasured (0 events).  At the central values cut 9 is one round
  for either c (951).

**p = 1.5×10⁻³** (d = 4, f = 1, closed window, 4×10⁶ shots + 10⁶ clean, seed 100000, priors from the seed-0 frames
`priors_d4_p1.5e-3_s0`; local, 2026-11-21, `scratchpad/queue_step2.sh B`).  Acceptance 615 697 (15.4%), 105 641 nontrivial.
Error per input (90% UL) / attempts per kept, syndrome gap:

| cut | priors | no priors |
|---|---|---|
| 0 | 1.33×10⁻² (1.40) / 93 | (1.55×10⁻² UL) / 93 |
| 4 | 2.76×10⁻³ (3.28) / 172 | 3.75×10⁻³ (4.40) / 157 |
| 7 | 8.8×10⁻⁴ (14.3) / 329 | 8.4×10⁻⁴ (12.9) / 254 |
| 9 | 2.8×10⁻⁴ (8.8) / 552 | 3.4×10⁻⁴ (8.1) / 377 |
| 10 | 1.9×10⁻⁴ (9.5) / 760 | 1.2×10⁻⁴ (6.0) / 480 |

(ULs in units of 10⁻⁴ from cut 7.)  The floor stops falling at cut 9–10 (2–5 clean events), and priors do not help here
(the residual failures are already ≤ 2 from cut 7 without them).
- Footprint (`footprint_tick_proxy.py 1 e2e=1.5e-3,A,q escape-gap census-sparse`): **10⁻¹⁰ needs D = 31, 15 432 qudits at
  every cut**, with two [[7,1,3]] rounds at the UL; the fewest attempts is cut 0, 25 800 attempts/output.  10⁻¹² is D = 39,
  24 392 q.  One round (max_levels = 1) reaches 10⁻¹⁰ only at the central values (cut 10 no priors: D = 33, 17 480 q, 7 213
  att/out; cut 9 priors: 8 315), never at the UL.  The distance is set by the host's Clifford floor at p/p_th = 0.28, not by
  the escape.  **p = 1.5×10⁻³ is outside the < 10k-qudit target**; 10⁻³ stays the highest p inside it.

**d = 8, syndrome-only gap** (EKR_D = 8, 4×10⁶ + 10⁶ at 10⁻³, 2026-11-08).  Cut 0: 3.1×10⁻³ (516 events) vs 3.6×10⁻³ at d = 4.
Cut 6 / 7 / 8: 2.4×10⁻⁴ (8) / 2.4×10⁻⁴ (6) / 1.7×10⁻⁴ (3) vs 7.9 / 1.7 / 0.76×10⁻⁴; attempts per kept 121 / 161 / 222 vs 96 /
128 / 172 (the d = 8 escape keeps 1.25× less).  The syndrome gap caps at 13.1 / 13.0 as at d = 4.  Within the statistics (3–8
events) the cut-6 to cut-8 errors agree with d = 4 to a factor 1.5–3 either way.  At the central values cut 7 is one round
(10 056 qudits, 2 428 attempts/output); at its 90% upper limit (4.2×10⁻⁴) it needs two.

**Qudits at a given output rate** (`scratchpad/attempt_time.py`, `scratchpad/rate_footprint.py`, `runs/surface/attempt_time.jsonl`,
2026-11-08).  So far the footprint has counted one 56-qudit cultivation block and quoted attempts per output separately.
- *Factory.* Cultivation then escape, run serially on the escape circuit's 702 qudits; cultivation runs in its colour region.
- *Durations.* ASAP ticks of the tick-idle schedule, with 10 ticks per surface-code round.  A cultivation attempt is 59 ticks
  and an escape is 125 ticks to its decision before the readout.
- *Early abort.* An attempt stops at its first firing postselected detector (2 000-shot FrameSim; acceptances reproduce the
  large runs, 0.288 and mask keep 0.176 at 10⁻³).  Mean duration: cultivation 43 / 47 / 50 ticks and escape 54 / 67 / 78
  ticks at 10⁻³ / 7×10⁻⁴ / 5×10⁻⁴.
- *Round.* One [[7,1,3]] s=1 round takes 15 kept inputs and 31 rounds (host-census schedule, τ_F = 0).
- *Qudits.* 8 × 2D² plus F × 702 for F factories; routing is not counted.

| p (D) | factory-rounds per output | one factory: qudits, output period | qudits at a period of 31 / 100 / 1 000 / 10 000 rounds | best rate under 10k qudits |
|---|---|---|---|---|
| 10⁻³ (25, closed cut 7) | 3 051 | 10 702, 3 051 rounds | 79k / 31.8k / 12.8k / 10.7k | none (the 8 patches alone are 10 000) |
| 7×10⁻⁴ (19, closed cut 7) | 1 283 | 6 478, 1 283 rounds | 35k / 14.9k / 7.2k / 6.5k | 6 factories → 214 rounds |
| 5×10⁻⁴ (17, closed cut 7) | 768 | 5 326, 768 rounds | 22k / 10.2k / 5.3k / 5.3k | 7 factories → 110 rounds |

So the "< 10k qudits" footprints are single-factory, slow-rate numbers.  At 10⁻³ one output takes about 3 000 rounds, 3 ms at
1 µs per round.  The round itself could consume one output's inputs every 31 rounds, and keeping up with that takes 22k qudits at
5×10⁻⁴ and 79k at 10⁻³ (closed window; 266k with the syndrome-only gap).  The earlier 10 056 counted the factory as 56 qudits.  If instead the escape grafts into the input slot
(the D = 15 graft fits inside the D = 25 patch), the single-factory figure is 10 000 + 75.  The cultivation attempts dominate
the time: with the syndrome-only gap at 10⁻³ they were 74%, from 128 attempts per kept input; the closed window cuts that to 34.

**Exact-T check of the Clifford proxy, D = 3 stage** (`scratchpad/exact_t_cult.py`, `runs/cultivation/exact_t/`, 2026-11-22).
Recent qubit papers find that the S-gate proxy under-counts cultivation's logical error by 3–30× (arXiv 2609.18922, 2611.24852,
2609.17706, 2604.27058).  Mechanism: an X fault in the cat's GHZ tree spreads onto a branch of data, and the real T removes the
Z part the proxy relies on to detect it.  Our §11 validation had no cat faults, so we re-checked.
- *Simulator.* Hybrid: a Pauli frame carries every Clifford part; at each T layer the data frame is flushed onto a dense
  7-qudit register, the exact T is applied, and each detector is projected on its data observable.  It is exact for Pauli
  noise, and both the exact and the proxy evaluation use the same noise draws.  Self-tests against brute-force dense
  simulation (toy d = 4/8; ColorCult D = 3 at d = 2, 2²⁰ amplitudes) agree to 1e-15.
- *Circuit.* The D = 3 part of the pipeline: one stabiliser round, two checks, then a final round.  Parallel log-depth cat, hook
  sampling, final block, f = 1 tick idle.

| d, p | shots | acceptance, exact / proxy | ε, exact / proxy | ε with a trivial final syndrome, exact / proxy (events) |
|---|---|---|---|---|
| 2, 10⁻³ | 10⁷ | 0.7672 / 0.7672 | 1.810e-3 / 1.839e-3 | 6.67e-6 / 6.99e-6 (50 / 52) |
| 2, 2×10⁻³ | 10⁷ | 0.5886 / 0.5885 | 4.069e-3 / 4.174e-3 | 2.73e-5 / 2.64e-5 (151 / 146) |
| 4, 2×10⁻³ | 6×10⁶ | 0.5765 / 0.5765 | 3.166e-3 / 3.176e-3 | 1.24e-6 / 1.22e-6 (4 / 4) |

The proxy is accurate at this stage: exact ÷ proxy is 0.95 and 1.03 at d = 2, and the 4 d = 4 failures coincide shot for shot.
This is unlike the qubit result (2.8× at d = 3 under SI1000).  Infidelity on shots the proxy calls correct is only
0.3–1.4% of ε.
- *Caveat.* This is the D = 3 stage only; the papers' large gaps are at d₁ = 5, which we cannot reach densely.

**Verified cat** (`verify_cat=True`).  Z_a Z_b⁻¹ is measured on every cat-tree edge before the cat touches the data, and the
outcome is post-selected (Z_d form of the Chan et al. Z flags and the Balada Gaggioli–Mareček verified cats).
- *Scheduling.* `add_tick_idle` had anchored the cat cluster at its verification measurement, so the cat idled before
  coupling.  That gave a spurious 5× worse error and acceptance 0.415.  `no_anchor=` keeps the verified cat just in time.
- *d = 2, 2×10⁻³, 10⁷ exact.* Acceptance falls from 0.589 to 0.499, while ε_triv is 3.20e-5 exact / 3.24e-5 proxy (150 events),
  no better than without the check.  At D = 3 there is no hook gap for it to close.
- *d = 4, 2×10⁻³, 4×10⁶ exact.* Acceptance 0.487 (vs 0.577); ε 3.20e-3 exact / 3.21e-3 proxy; ε_triv 0 events in both
  (90% UL 1.2e-6, the no-check value is 1.2e-6 from 4 events), so no measurable gain.  Its value, if any, is at d₁ = 5.

**Sensitivity of the footprint to a d₁ = 5 proxy under-count** (`scratchpad/proxy_sens_split.py`, `proxy_sens_footprint.py`,
`runs/surface/proxy_sens/`, 2026-11-23).  The exact check cannot reach d₁ = 5 (dense D = 5 at d = 2 is 5.7 s per shot; d = 4
is 4¹⁹).  So we ask instead what a literature-sized under-count would cost.
- *Split.* The closed-window escape error is p_total = (fails_res + w·fails_clean) / kept.  Residual-frame failures (the
  cultivation's errors, after the escape) are 10–23% of p_total at cuts 4–9 at 10⁻³ (d = 4, priors, three seeds pooled; 5 of
  103 weighted events at cut 7) and 0 events from cut 10.  The rest is the escape's own floor on clean frames.
- *Model.* Multiply fails_res by X = 3, 10, 30, the range the qubit papers report at d = 5.  The extra errors are taken to
  look like the proxy's surviving residuals, which at high cuts are syndrome-free logicals, the hardest kind for the escape.
  The UL is X·UL(res) + w·UL(clean).

| p, target | X = 1 | X = 3 | X = 10 | X = 30 |
|---|---|---|---|---|
| 10⁻³, 10⁻¹⁰ (UL) | 10 056 q, 562 att/out | 10 056, 563 | 10 056, 672 | 10 056, 7 475 (two rounds) |
| 10⁻³, 10⁻¹⁰ (central) | 10 056, 562 | 10 056, 563 | 10 056, 615 | 10 056, 672 |
| 7×10⁻⁴, 10⁻¹⁰ (UL) | 5 832, 163 | 5 832, 181 | 5 832, 181 | 5 832, 2 475 (two rounds) |
| 5×10⁻⁴, 10⁻¹⁰ (UL) | 4 680, 79 | 4 680, 79 | 4 680, 84 | 4 680, 84 |
| 10⁻³, 10⁻¹² (UL) | 13 512, 773 | 13 512, 7 313 (two rounds) | same | same |
| 10⁻³, 10⁻¹² (central) | 13 512, 670 | 13 512, 773 | 13 512, 915 | 13 512, 915 |

**The qudit counts do not move at any X**: the host's Clifford floor sets D.  A 10× under-count costs at most 1.2× attempts
at 10⁻¹⁰, because the escape's gap cut removes the cultivation residuals and the optimal cut moves up by 1–2.  The
two-round entries at the UL are driven by X times a zero-event or few-event upper limit, not by measured failures.  At the
central values every case stays one round.
- *Caveat.* The residual statistics are thin (5 events at cut 7).  Extra errors with a different gap distribution, such as
  syndrome-free errors that survive high cuts at the clean keep rate, would make the attempts cost larger.  This bounds the
  cost under the stated model; it does not replace the exact d₁ = 5 check.


**Exact-T check at d₁ = 5** (`scratchpad/branch_t_cult.py`, `runs/cultivation/branch_t/`, 2026-11-23/24).  The circuit is the
pipeline's own cultivation, GrowCult 3 → 5 (par-hooks, f = 1), at d = 4.
- *Simulator.* Branch-sum, exact for Pauli noise.
  - The data register is a sum of Pauli branches on the ideal state.  A real T expands an X-hit qudit into d Z branches;
    detectors post-select branches by their eigen-index shift.
  - Data Cliffords use phase-exact tables.  Branches are merged modulo Z-stabilisers, and X-stabiliser parts are removed
    (with phase) before each check.
  - The growth round's random outcomes and feed-forward are exact: each gauge stabiliser multiplies its branch, and the sum
    over outcome records makes branches with different commutation with the feed-forward Paulis incoherent.
- *Validation.* Shot by shot against the dense hybrid: D = 3 at d = 2 and 4 (2e-15), and D = 5 at d = 2 on 150 accepted
  branching shots (3e-14).  GrowCult in proxy mode (T → S) matches the frame proxy with 0 mismatches in 20k shots, and the
  noiseless run gives w = F = 1.  Speed is 1.2 ms/shot at 10⁻³.

| p | shots | acceptance, exact / proxy | ε, exact / proxy (events) | exact error on proxy-correct shots | ε_triv, exact / proxy (events) |
|---|---|---|---|---|---|
| 10⁻³ | 1.2×10⁸ | 0.28419 / 0.28392 | 9.809e-4 / 9.809e-4, ratio 1.0000 (33 420) | 3.3 (0.01% of ε) | 7.4e-8 / 6.6e-8 (2.2 / 2) |
| 2×10⁻³ | 2×10⁷ | 0.08068 / 0.08053 | 3.092e-3 / 3.093e-3, ratio 0.9994 (4 982) | 0.0 | (0.6 / 0) |

**No proxy gap at d₁ = 5 either.**  The exact run accepts 0.1% more shots, at the same error rate.  The qubit papers find 6–10×
at d = 5 (arXiv 2609.18922, 2611.24852).  So the X factor of the sensitivity table above is 1: the 10 056 / 5 832 / 4 680
footprints need no proxy correction.
- *Overflows.* 50 shots in 1.2×10⁸ exceed the 400k-branch cap and are excluded; 10 of them are proxy-accepted.  The bound on ε
  is ≤ 0.15% even if all were accepted failures.
- *Why: the cat flags.*  Every cat qudit is measured and post-selected after the uncompute.  An X fault in the GHZ tree (the
  papers' hook) flips cat qudits whatever the T does.  Control with the flags recorded but not post-selected
  (`free_tags=flag`), D = 3, d = 2, 10⁻³, 10⁷ shots: ε_triv exact / proxy = 9.05e-6 / 6.73e-6 = **1.34** (68.6 vs 51 events),
  against 0.95 with flags.  The excess comes from shots the proxy rejects that the exact T accepts with an error, which is
  the papers' mechanism.  The flags are the Z_d version of the Z flags / verified cats those papers add; this is also why
  `verify_cat` bought nothing.
- *d₁ = 5 flags-off control: inconclusive, stopped.* GrowCult d = 4, 10⁻³, flags recorded but not post-selected, branch cap
  3M rows, 9.7×10⁶ shots (2026-11-24).
  - Acceptance 0.3036 / 0.3033; ε exact / proxy = 1.0088e-3 / 1.0080e-3, ratio 1.0008 (2 960 events).
  - The exact error on proxy-correct shots is 0, and no shot overflowed (peak 2.1M rows).
  - ε_triv events 3.0 exact / 1 proxy: too few to compare.  At d₁ = 5 these errors are ~10⁻⁶, so a resolving run needs ~10⁸
    shots.  The D = 3 control carries the mechanism.
  - One of the three workers was killed by the kernel OOM killer (3.7 GB on one shot) and not restarted.  A larger run would
    need a lower cap and a per-worker memory limit below the OOM threshold.

*Correlated (X↔Z) escape decoder* (`scratchpad/corr_escape.py`, d = 4, 10⁻³, 10⁶ shots per basis, seed 3, 184 892 shots kept
by both runs, 2026-11-28).  Fowler-style reweighting:
1. Decode the other sector with the plain peel decoder.
2. For each edge it used, reweight the main-sector edges by the exact joint probability. The joint table comes from the
   noise locations' Pauli enumeration, keeping only Paulis whose both projections are graphlike: P' = pP − pJ + J/P_f.
3. Take the complementary gap on the reweighted graph.

About 600 edges change per shot, at ~35 ms/shot.  Joint (b′ − a′ mod d) failures on the same shots, at matched keep (gap
quantile of min(Z, X)):

| keep | base: cut, fails, rate | corr: cut, fails, rate | ratio |
|---|---|---|---|
| 0.75 | 4.2, 72, 5.2×10⁻⁴ | 4.5, 43, 3.1×10⁻⁴ | 1.7 |
| 0.65 | 6.0, 35, 2.9×10⁻⁴ | 6.6, 20, 1.7×10⁻⁴ | 1.75 |
| 0.60 | 6.9, 23, 2.1×10⁻⁴ | 7.8, 9, 8.1×10⁻⁵ | 2.6 |
| 0.55 | 8.0, 14, 1.4×10⁻⁴ | 8.9, 6, 5.9×10⁻⁵ | 2.3 |
| 0.50 | 9.0, 6, 6.5×10⁻⁵ | 10.1, 2, 2.2×10⁻⁵ | 3.0 |
| ≤ 0.45 | 1 event | 1–2 events | — |

Without a cut the improvement is 591 → 286.  At a fixed integer cut the correlated decoder also keeps 4–11% more shots.  So
correlated decoding cuts the clean floor by **1.7–3× at matched keep**.  Equivalently, at fixed error (~2×10⁻⁴) it keeps
0.70 vs 0.60, about 15% fewer attempts.

Shot 513 422 fails with gaps (25, 14.5) under both decoders, so it is a high-confidence logical fault that no reweighting
fixes; it sets a ~10⁻⁵ floor at keep ≤ 0.5.  These are bare-escape rates: clean injection, no cultivation residual frames or
priors, Z/X postselection only.  They are therefore a relative comparison, not the recipe's err column.

Consequence for 10⁻¹² in one round (needs ε ≲ 3.5×10⁻⁵ with c = 23):
- Correlated at keep 0.5 is inside the window at its central value (2.2×10⁻⁵, 2 events), but its UL is not.
- Base at keep 0.5 (6.5×10⁻⁵) is not inside the window.
- Settling it needs ~10⁷ shots and integration with the escape_keep_rules pipeline (priors + residual frames).

**Tick-idle logical CSUM at D = 9, 11** (f = 1, `logical_csum.py sweep 4 ... tick1`, lenore, done 2026-11-28; merged into
`runs/surface/csum_d4_tick1.jsonl`, 56 records, D = 5–11 (+10 at D = 13 below), p = 5×10⁻⁴–3×10⁻³).  This replaces the footprint's tick proxy
(untick CSUM fits rescaled by the single-patch tick factors).
- CSUM (Pauli-frame decoder) over two-patch memory, both bases pooled: 1.06–1.24× at 11 of 13 points.  The outliers are
  D = 7 at 5×10⁻⁴ (1.36×, 19 vs 14 events) and D = 11 at 1.5×10⁻³ (2.3×, 46 vs 20; the memory point is low).  So the gate
  still costs about what it costs untick.
- Joint fit, shared p_th, D ≥ 5 (`scratchpad/csum_tick_fit.py`): per basis CSUM A = 0.70, memory A = 0.63, p_th = 5.77×10⁻³;
  X basis 0.72 / 0.64 / 5.80×10⁻³ (rms 0.15 / 0.20 in log).  The proxy had CSUM A = 0.36 at p_th = 5.10×10⁻³, so the
  measured CSUM is ~0.5× the proxy at D = 21–25, p = 10⁻³.  D ≥ 7 alone gives p_th 6.1×10⁻³ (lower still at large D); the D ≥ 5
  fit is kept.
- Footprint (`footprint_tick_proxy.py 1 e2e=... c713=c csum-tick escape-gap census-sparse`), d = 4 priors pooled record:
  **10⁻¹⁰ at 10⁻³ is now D = 23, 8 520 qudits** (was D = 25, 10 056) at cut 7 (611 attempts/output, central and UL) and at
  cut 10 (909).  10⁻¹² is unchanged at D = 29, 13 512 q: cut 10 one round at the central value (909), two at the UL.
  5×10⁻⁴ unchanged (4 680 / 7 112 q at 10⁻¹⁰ / 10⁻¹²).
- **D = 13 check of the extrapolation** (lenore, 2026-11-28/29, `scratchpad/lenore_csum13*.sh`; 3×10⁵ / 10⁵ / 5×10⁴ shots
  at 1.5 / 2 / 3×10⁻³).  Measured over the D = 5–11 fit's prediction: CSUM 0.86 / 0.83 / 1.00 (29 / 35 / 359 events), memory
  1.16 / 0.94 / 0.89 (35 / 71 / 575).  The fit predicts D = 13 within 17% at every point, so it extrapolates.  The seq X
  points at 2×10⁻³ and 3×10⁻³ failed with MemoryError under the 8 GB ulimit (seq Z covers them).  Refit D = 5–13: CSUM A = 0.715,
  memory 0.640, p_th 5.80×10⁻³ (X basis 0.738 / 0.656 / 5.84×10⁻³); `csum-tick` now uses these.  Footprints unchanged:
  **10⁻¹⁰ at 10⁻³ = D = 23, 8 520 q** (error 4.0–5.4×10⁻¹¹, so the CSUM fit could be ~2× worse and D = 23 would hold);
  10⁻¹² = D = 29, 13 512 q.

**Seed 400000: base + correlated decoder on the same shots** (d = 4 + priors, closed window, 4×10⁶ cultivation shots
+ 1.5×10⁷ clean frames, EKR_CORR = 1, lenore 12 workers, 36.7 h, done 2026-11-29; `scratchpad/lenore_escape.sh`, data
`runs/surface/lenore_ekr_corr_s400000_20261129/`; pooling `scratchpad/pool_corr.py`, which reproduces the seed-200000+300000
table above exactly).  Cultivation is identical to the base-only start (135 460 nontrivial frames).  Error per input
(residual + clean events), 90% UL, attempts per kept:

| cut | base, seed 400000 | base pooled 200000–400000 (2.6×10⁷ clean) | correlated, seed 400000 |
|---|---|---|---|
| 7 | 1.08×10⁻⁴ (1+142), 1.5×10⁻⁴, 40.6 | 1.05×10⁻⁴ (5+240), 1.35×10⁻⁴, 40.7 | 4.6×10⁻⁵ (1+58), 7.9×10⁻⁵, 37.0 |
| 8 | 7.9×10⁻⁵ (1+90), 1.2×10⁻⁴, 44.4 | 6.1×10⁻⁵ (2+145), 9.0×10⁻⁵, 44.4 | 3.3×10⁻⁵ (1+33), 6.8×10⁻⁵, 40.5 |
| 9 | 4.1×10⁻⁵ (0+47), 7.9×10⁻⁵, 51.2 | 3.4×10⁻⁵ (1+76), 6.1×10⁻⁵, 51.2 | 9.4×10⁻⁶ (0+12), 4.1×10⁻⁵, 46.3 |
| 10 | 2.6×10⁻⁵ (0+25), 6.8×10⁻⁵, 60.5 | 1.8×10⁻⁵ (0+34), 3.7×10⁻⁵, 60.5 | 5.5×10⁻⁶ (0+6), 4.1×10⁻⁵, 53.7 |
| 11 | 1.4×10⁻⁵ (0+12), 6.1×10⁻⁵, 69.0 | 1.3×10⁻⁵ (0+18), 3.0×10⁻⁵, 69.1 | 4.2×10⁻⁶ (0+4), 4.4×10⁻⁵, 61.4 |
| 12 | 7.0×10⁻⁶ (0+5), 6.1×10⁻⁵, 83.2 | 1.0×10⁻⁵ (0+7), 2.6×10⁻⁵, 83.3 | 2.4×10⁻⁶ (0+2), 4.8×10⁻⁵, 71.7 |

- **Correlated vs base on the same shots:** 2.3–4.3× lower error at cuts 7–11 while keeping 7–11% more (clean events 58 vs
  142 at cut 7, 12 vs 47 at cut 9).  At matched attempts (~46 per kept) the correlated error is ~6× lower (9.4×10⁻⁶ vs base
  ~6×10⁻⁵ interpolated between cuts 8 and 9).  This confirms the 10⁶-shot bare-escape result (1.7–3×) with priors and residual frames.
- Seed 400000's base clean rate is above seeds 200000+300000 at cut 10 (25 events in 1.5×10⁷ vs 9 in 1.1×10⁷; ~2.5σ); pooled.
- The correlated ULs from cut 9 are set by the residual sample (0 events in one seed's 135 k frames, 2.3/n), not by the
  clean frames.
- **Footprints** (`footprint_tick_proxy.py 1 e2e=1e-3,A,q c713=c csum-tick escape-gap census-sparse`):
  - **10⁻¹² at 10⁻³ in one [[7,1,3]] round at the 90% UL, base decoder, pooled: cut 11 (2.99×10⁻⁵, c = 23) D = 29, 13 512 q,
    1 037 attempts/output; cut 12 (2.55×10⁻⁵) one round even with c = 35 (all-order-2 worst case), 1 250.**  This restores the
    withdrawn "settled" 10⁻¹² entry, now with the worst-case c.
  - Correlated, seed 400000: cut 9 is one round at the central value with c = 35 (695 attempts/output), but not at its UL
    (4.1×10⁻⁵, residual-limited).  Running the correlated decoder over seeds 200000/300000's residual frames would bring its
    UL to ~2×10⁻⁵ at cut 9 (~700 attempts/output).
  - 10⁻¹⁰: unchanged at D = 23, 8 520 q; correlated cut 8 gives 608 attempts/output (vs 611 base cut 7).

**Correlated decoder over three seeds' residual frames** (seeds 200000, 300000 rerun with EKR_CORR = 1, 4×10⁶ cultivation
shots each + a token 5×10⁴ clean frames for the denominator, EKR_SLICE = 10⁴; lenore, low priority, 2026-11-29,
`scratchpad/lenore_corr_res.sh`, data `runs/surface/lenore_corr_res_20261129/`).  Cultivation reproduces the earlier runs
exactly (accepted / nontrivial identical).  The escape noise differs (seeded per slice; the slice size changed), so the
residual failures are a fresh draw on the same frames: base cut 7 kept 2 433 / 2 422 vs 2 425 / 2 389.
Pooling (`scratchpad/pool_corr_res.py`): residual failures over 3 seeds / their weighted kept, plus seed 400000's clean rate.

| cut | correlated: err (res + clean), 90% UL, att/kept | base, same pooling |
|---|---|---|
| 7 | 4.6×10⁻⁵ (3+58), 6.4×10⁻⁵, 36.9 | 1.11×10⁻⁴ (4+142), 1.36×10⁻⁴, 40.6 |
| 8 | 2.6×10⁻⁵ (1+33), 4.2×10⁻⁵, 40.3 | 7.9×10⁻⁵ (3+90), 1.02×10⁻⁴, 44.3 |
| 9 | 9.4×10⁻⁶ (0+12), 2.3×10⁻⁵, 46.1 | 4.9×10⁻⁵ (2+47), 7.2×10⁻⁵, 51.3 |
| 10 | 5.5×10⁻⁶ (0+6), 2.0×10⁻⁵, 53.6 | 2.6×10⁻⁵ (0+25), 4.5×10⁻⁵, 60.2 |

- **10⁻¹² at 10⁻³, one [[7,1,3]] round at the 90% UL with the correlated decoder: cut 9, D = 29, 13 512 q, 692
  attempts/output, even with c = 35** (cut 10: 804).  The base decoder's best is cut 12 at 1 250 (pooled 2.6×10⁷ clean
  frames above), so correlated decoding cuts the 10⁻¹² cost 1.8×.
- 10⁻¹⁰: unchanged at D = 23, 8 520 q, 605 attempts/output (correlated cut 8, UL, c = 23) vs 611 (base cut 7).
- The correlated clean rate rests on one seed (12 events at cut 9).  The UL at cuts ≥ 9 is now about half residual, half clean.
- **Failure-value mix of the correlated decoder** (seed 400000 dump, kept failures, clean weighted by w; e = b′ − a′,
  c from `e2e_713_weighted.py`): cut 7 e = 1/2/3 in 12/35/12 events (π(2) = 0.67, c = 10.8), cut 8 10/16/8 (0.62, c = 8.8),
  cut 9 2/6/4 (0.50, c = 5.1), cuts 10–12 7 events, π(2) = 0.5.  The base decoder on the same shots has π(2) = 0.64–0.76 at
  cuts 9–11 (c = 9–15).  So the correlated decoder does not concentrate its survivors on order-2 values.
  - With the measured c: **10⁻¹² one round at the UL from correlated cut 8 (4.2×10⁻⁵, c = 8.8): 605 attempts/output**
    (cut 9: 692).  With c = 35 cut 8 would need two rounds.
  - 10⁻¹⁰ one round at the UL from correlated cut 7 (6.4×10⁻⁵, c = 10.8): 554 attempts/output (base cut 7: 611).


- **D = 13 CSUM X-basis rerun** (lenore, 12 GB): seq 324/5×10⁴ at 3×10⁻³, 39/10⁵ at 2×10⁻³, matching Z (359, 35).
  Refit with both bases at D = 5–13: Z A = 0.81 / p_th 5.92×10⁻³, X 0.97 / 6.15×10⁻³ (shared with memory).  This moves p_L at D = 23,
  10⁻³ by under 15%, so 10⁻¹⁰ stays D = 23.
- **Correlated (X↔Z) decoding of the host memory** (`scratchpad/corr_host.py`, the escape's CorrGap on the single patch, f = 1 tick,
  D rounds; lenore, 10⁵ shots at 1.5/2×10⁻³, 4×10⁴ at 3/4×10⁻³, same shots for all decoders; data in
  `runs/surface/lenore_corr_host_20261130/`).  Base / base-gap / corr fails, Z basis:

  | D | 1.5e-3 | 2e-3 | 3e-3 | 4e-3 |
  |---|---|---|---|---|
  | 5 | 264/260/88 | 551/548/204 | 669/666/301 | 1431/1432/788 |
  | 7 | 54/55/13 | 222/223/45 | 374/378/105 | 1093/1104/414 |
  | 9 | 24/23/4 | 55/55/8 | 201/202/31 | 786/776/174 |
  | 11 | 5/6/0 | 25/27/1 | 94/90/12 | 486/477/78 |

  X basis is the same within noise.  The gap alone does nothing (base-gap = base), so the whole gain is from the reweighting.
  The gain grows with D: 2–3× at D = 5, 6–8× at D = 11.
  - Fit A (p/p_th)^((D+1)/2) (`scratchpad/corr_host_fit.py 7`: surface_fit.fit, weighted log-linear, ≥ 5 events, p_fail < 0.1),
    D ≥ 7, both bases: base A = 0.14, p_th = 5.9×10⁻³ (the record decoder); **corr A = 0.26, p_th = 9.04×10⁻³**.  D ≥ 5: 0.19 /
    8.4×10⁻³.  (The frame-decoder footprint used the earlier f = 1 fit in `footprint_tick_proxy.TICK`, A 0.084–0.092,
    p_th 5.42×10⁻³; the 0.14 / 5.9×10⁻³ refit here is not used anywhere.)
  - Neither host fit sets a D in the record: with `escape-gap` and `census-sparse` the footprint uses only the X-basis two-patch
    CSUM and memory fits (`host_census.py`), and the host enters only through the 2D² qudits per patch.
  - At D = 21, 10⁻³: 4.4×10⁻¹⁰ (base) → 7.7×10⁻¹² (corr), 57× lower.
- **Correlated decoding of the logical CSUM and two-patch memory** (`scratchpad/corr_csum.py`: the Pauli-frame seq decoder with
  both its source and sink decodes replaced by CorrGap, one other-sector decode over both patches; lenore, D = 5–11,
  1.5/2/3×10⁻³, both bases, 6×10⁴ / 2×10⁴ shots, same shots for seq and corr; `runs/surface/lenore_corr_csum_20261130/`).
  Seq → corr fails, CSUM, Z basis:

  | D | 1.5e-3 | 2e-3 | 3e-3 |
  |---|---|---|---|
  | 5 | 673 → 263 | 1601 → 675 | 1597 → 820 |
  | 7 | 216 → 44 | 631 → 161 | 943 → 318 |
  | 9 | 61 → 5 | 243 → 29 | 550 → 85 |
  | 11 | 13 → 0 | 81 → 5 | 280 → 30 |

  X basis and the two-patch memory behave the same way (e.g. memory D = 11, 2×10⁻³: Z 66 → 5, X 55 → 2).
  - Fit (`scratchpad/corr_csum_fit.py`, the csum_tick_fit method, D ≥ 7, both bases): **corr CSUM A = 1.53, memory 1.17,
    p_th = 9.70×10⁻³** (X: 1.12 / 0.91, 9.10×10⁻³; D ≥ 5: 1.08 / 0.89, 9.06×10⁻³).
  - The seq control on the same shots gives 0.741 / 0.641 / 5.81×10⁻³, which reproduces the csum-tick record fit.
  - The fit rms is 0.23 (vs 0.09 for seq) because the gain still grows with D.  At 1.5–2×10⁻³ the data fall faster with D than
    the fit, so there the pure (D+1)/2 form is conservative.  At 3×10⁻³ it is not: CSUM D = 11 and 13 sit 1.27× and 1.17× above it.
  - The record uses the X-basis fit (1.12 / 0.91 / 9.10×10⁻³), and about 75% of its Clifford floor is the CSUM − memory difference.
    The fit forces CSUM and memory to share p_th.  The pooled X data at D ≥ 9, p ≤ 3×10⁻³ give CSUM/memory 1.46 ± 0.17
    against the fit's 1.235, an excess about 2× the fit (1.3σ).  This still meets 10⁻¹⁰ at D = 19 (≈ 6×10⁻¹¹), and the alld9
    refit (X ratio 1.49) covers it.
  - No fit reports a covariance.  From the D slope, δ ln p_th ≈ 0.05 (1σ), which is a factor ≈ 1.7 at D = 21 and 1.9 at
    D = 25 on p_L.
  - The fit points at different p share seeds (the seed omits p), so their residuals are correlated.
- **Footprints with the correlated host** (`footprint_tick_proxy.py 1 e2e=... c713=... corr-host escape-gap census-sparse`; CSUM and
  memory use the correlated X-basis fits; the single-patch host fit is not used, see above; the escape inputs are those of the
  correlated escape above).  *Superseded by the record below (worst of four refits); kept for the central fit:*
  - 10⁻¹⁰ at 10⁻³: D = 19, 5 832 qudits (was D = 23, 8 520), one round.  It costs 554 attempts/output from correlated cut 7 (err 4.0×10⁻¹¹).
  - 10⁻¹² at 10⁻³: D = 23, 8 520 qudits (was D = 29, 13 512), one round, from correlated cut 9 (UL 2.28×10⁻⁵, c = 5.1).
    It costs 692 attempts/output (err 4.9×10⁻¹³).  Cuts 7/8 need two rounds at D = 23.
  - 5×10⁻⁴ (old escape inputs): 10⁻¹⁰ D = 15, 3 656 q; 10⁻¹² D = 17, 4 680 q (central fit, two rounds, 1 261 attempts/output).
  - With the central fit the 10⁻¹² target is under 10k qudits at 10⁻³.  With the record fit it is not (10 056).
  - **Sensitivity (central fit):** the D ≥ 5 fit gives the same D.  ×2 on every host A gives the same D (10⁻¹² err 9.1×10⁻¹³).
    ×4 gives D = 21 / 25 (7 112 / 10 056 q).  Under the record (worst) fit, ×2 holds at 10⁻¹⁰ (5.8×10⁻¹¹ at D = 21) but not
    at 10⁻¹² (alld9 at D = 25: 1.23×10⁻¹², so D = 27).
  - The 10⁻¹² record at D = 25 needs the measured c = 5.1 (12 events at cut 9).  With the uniform worst case c = 35 the alld9 fit
    gives 1.001×10⁻¹² and just fails.
- **D = 13 check of the correlated CSUM fit** (lenore, 3×10⁴ shots per point, both bases, CSUM and memory;
  `runs/surface/lenore_corr_csum13_20261201/`).  Seq / corr fails vs the D ≥ 7 fit:

  | | seq 3e-3 | corr 3e-3 | seq 4e-3 | corr 4e-3 |
  |---|---|---|---|---|
  | CSUM Z | 204 (pred 218) | 12 (pred 12) | 1405 (1630) | 167 (93) |
  | CSUM X | 211 (218) | 17 (12) | 1423 (1630) | 188 (93) |
  | memory Z | 184 (188) | 7 (9) | 1190 (1410) | 99 (71) |
  | memory X | 184 (188) | 12 (9) | 1274 (1410) | 119 (71) |

  - At 3×10⁻³ the fit holds (CSUM 29 vs 24 summed over bases).  At 4×10⁻³ the correlated rate is 1.4–2× the prediction: the gain
    shrinks near threshold and does not follow the (D+1)/2 slope there.  The seq control matches within 15%.
  - At low p the D ≤ 11 data sit at or below the D ≥ 7 fit (D = 11, 2×10⁻³: CSUM Z 5 / X 6 vs 7.0 predicted per basis; memory 5 / 2
    vs 5.4).
  - Refits including D = 13 (`scratchpad/corr_csum_fit.py Dmin [pmax=3e-3] <D 5–11 file> <D 13 file>`; footprints via
    `footprint_tick_proxy.py ... corr-host corr-fit=d7|alld7|alld9|p3d9`, see its docstring): D ≥ 7 all p gives CSUM 0.79, memory 0.58, p_th 8.26×10⁻³ (X 7.95×10⁻³).  D ≥ 9 all p gives 0.335 / 0.222 /
    7.2×10⁻³.  D ≥ 9, p ≤ 3×10⁻³ gives 0.84 / 0.60 / 8.67×10⁻³.  D ≥ 7, p ≤ 3×10⁻³ gives 1.46 / 1.11 / 9.59×10⁻³ (unchanged).
    The central fit `d7` in the code is the D = 5–11 file alone (1.527 / 1.167 / 9.70×10⁻³), not this D = 13-inclusive refit;
    both give the same D.  The four refits vary only Dmin and pmax: they are a spread, not a bound.
  - **Footprint range at 10⁻³** (correlated host and escape, one [[7,1,3]] round):

    | target | central fit (`d7`) | the three other fits |
    |---|---|---|
    | 10⁻¹⁰ | D = 19, 5 832 q | D = 19–21, 5 832–7 112 q |
    | 10⁻¹² | D = 23, 8 520 q | D = 25, 10 056 q |

    Attempts/output are 554 (10⁻¹⁰) and 692 (10⁻¹²) in every case.
  - The single-patch corr host has no D = 13 point; it uses the D ≥ 7 fit throughout.
  - **Record: 10⁻¹⁰ at 10⁻³ = D = 21, 7 112 q (central D = 19, 5 832); 10⁻¹² = D = 25, 10 056 q (central D = 23, 8 520).**  This is
    1.2–1.3× smaller than the frame decoder (8 520 / 13 512).
- **d = 8 spot check of the correlated decoders** (local, 2026-12-01, `scratchpad/corr_d8_check.py`, `scratchpad/local_corr_d8.sh`;
  `runs/surface/corr_d8_check.jsonl`).  Same shot counts as the d = 4 runs: host 10⁵ / 4×10⁴, CSUM and memory 6×10⁴ / 2×10⁴ at
  2×10⁻³ / 3×10⁻³, D = 5 and 7, both bases.  Fails summed over bases, p and (for CSUM) CSUM/memory:

  | | d = 4 base-gap / corr | d = 8 base-gap / corr | corr d8/d4 |
  |---|---|---|---|
  | host D = 5 | 2505 / 1107 | 2794 / 1289 | 1.16 |
  | host D = 7 | 1203 / 321 | 1294 / 363 | 1.13 |
  | CSUM+memory D = 5 | 12568 / 5442 | 13941 / 6020 | 1.11 |
  | CSUM+memory D = 7 | 6157 / 1610 | 6743 / 1639 | 1.02 |

  - The base→corr gain is d-independent (CSUM+memory 2.3× at D = 5, 3.8× / 4.1× at D = 7).  The d = 8 base decoder fails 5–15%
    more often, and the corr rate tracks it; at D = 7 the CSUM+memory corr rate matches d = 4 to 2%.
  - The host rows' base column is `fails_base_gap` (base alone: d = 8 D = 5 2810, D = 7 1307; base-gap = base within ±2%).
  - Per point, CSUM/memory corr agree within ±17%.  The one outlier is host D = 7 X at 2×10⁻³ (61 vs 40, ~2.1σ as a two-sample
    Poisson test); the host fit does not move any footprint.  The check covers D = 5 and 7 only.
  - A ≤ 15% shift in A changes no D in the footprint (the ×2 sensitivity test above), so the record holds at d = 8.
- **Rate with the correlated decoders** (`scratchpad/rate_footprint.py corr`, 2026-12-01).  Same timing model as the 2026-11-08
  table (`runs/surface/attempt_time.jsonl`, early abort, 10 ticks per round, 702-qudit factory, 31-round [[7,1,3]] gadget).  D is the
  record D (worst of the four fits).  At 7×10⁻⁴ and 5×10⁻⁴ the escape inputs are the old closed-window cut 7 at its UL (correlated
  host and CSUM only); the footprint D there is 17 and 15 for 10⁻¹⁰ (was 19, 17), the same under all four fits.

  | p, target (D, cut) | factory-rounds per output | one factory: qudits | qudits at a period of 31 / 100 / 1 000 rounds | best rate under 10k qudits |
  |---|---|---|---|---|
  | 10⁻³, 10⁻¹⁰ (21, corr 7) | 3 268 | 7 758 | 81k / 30.2k / 9.9k | 4 factories → 817 rounds (was none) |
  | 10⁻³, 10⁻¹² (25, corr 9) | 4 080 | 10 702 | 103k / 38.8k / 13.5k | none (the 8 patches alone are 10 000) |
  | 7×10⁻⁴, 10⁻¹⁰ (17, 7) | 1 284 | 5 326 | 34k / 13.8k / 6.0k | 7 factories → 183 rounds (was 6 → 214) |
  | 5×10⁻⁴, 10⁻¹⁰ (15, 7) | 769 | 4 302 | 21k / 9.2k / 4.3k | 9 factories → 85 rounds (was 7 → 110) |

  - The gadget-speed figures barely move (81k / 34k / 21k vs 79k / 35k / 22k): at a 31-round period the factories dominate, and the
    correlated decoders shrink only the 8 logical patches.  The correlated escape costs slightly more attempts per output at 10⁻³
    (554 vs 517), which offsets the smaller D there.
  - What changes is the < 10k-qudit regime.  At 10⁻³ and 10⁻¹⁰ the freed qudits now hold 4 factories, one output per ~820 rounds
    (~0.8 ms at 1 µs per round), where before even one factory did not fit.  At lower p the period under 10k drops 1.2–1.3×.
  - The single-factory 10⁻¹² figure is 10 702 qudits with a separate factory; grafting the escape into the input slot (as for the
    frame decoder) brings it to ≈ 10 075.
- **Causality of the correlated decoder** (`scratchpad/corr_window.py`, `scratchpad/lenore_corr_window.sh`, lenore 6 workers,
  2026-12-01, 5.4 h; `runs/surface/lenore_corr_window_20261201/`).  The correlated decoders reweight the main sector with one
  decode of the other sector over the whole record.  Here the other sector is instead decoded in sliding windows: for each
  round k, only its detectors in rounds [k − b, k + b] are decoded and the traversed edges starting in round k are kept.  The
  main sector is decoded as before.  Same seeds and shots as the d = 4 sweeps: all 212 base and full-record corr counts
  reproduce the earlier runs exactly.  Fails summed over both bases (CSUM row: CSUM + memory):

  | | p | base | corr (full) | b = 0 | b = 1 | b = 2 | b = 4 |
  |---|---|---|---|---|---|---|---|
  | host D = 5 | 2e-3 / 3e-3 | 1104 / 1403 | 446 / 661 | 743 / 954 | 474 / 702 | 447 / 676 | 446 / 661 |
  | host D = 7 | 2e-3 / 3e-3 | 428 / 772 | 85 / 236 | 235 / 445 | 99 / 264 | 97 / 249 | 85 / 238 |
  | host D = 9 | 2e-3 / 3e-3 | 131 / 421 | 23 / 70 | 73 / 238 | 32 / 105 | 25 / 90 | 24 / 72 |
  | CSUM D = 5 | 2e-3 / 3e-3 | 6149 / 6419 | 2442 / 3000 | 4214 / 4528 | 2554 / 3189 | 2480 / 3029 | 2446 / 2993 |
  | CSUM D = 7 | 2e-3 / 3e-3 | 2488 / 3669 | 565 / 1045 | 1576 / 2520 | 684 / 1264 | 608 / 1155 | 573 / 1040 |

  - b = 0 (each round alone) keeps only about half of the gain, so the test is sensitive to the look-ahead.
  - b = 4 matches the full record to within 3% at every point but one (host D = 9, 2×10⁻³: 24 vs 23, one event).  The deficit
    at fixed b grows with D (b = 1: 1.06 at D = 5, 1.12–1.21 at D = 7, 1.4–1.5 at D = 9; b = 2: ≤ 1.02, 1.05–1.14, 1.09–1.29), so the look-ahead the gain needs grows with D, as
    the buffer of a sliding-window matching decoder does.
  - Limit: these memories have only D rounds, so at D = 9 a window with b = 4 already spans 9 of the 10 detector rounds.  The
    test shows that the reweighting needs only a local look-ahead of order D/2 here.  It does not test b ≈ D on records much
    longer than D, which needs a full sliding-window decoder (future work).
  - Footprint: unchanged if the decoder buffers about D rounds, the usual sliding-window choice.  That buffer at D = 21–25 is an
    extrapolation.  The windowed decode zeroes the other sector's detectors outside the window (pessimistic), and the main
    sector still uses the full record.

## 5l. Referee review (2026-12-02, read-only; three independent passes, nothing rerun)
Every headline number reproduces by hand from the raw data.  These include the 16D² + 56 qudit counts, 554 / 692 attempts per
output, the pooled escape ULs, the D = 21 / 25 record and the rate table.  The correlated decoder and every keep rule of record
use only information available at decision time.  Text errors found in the review are corrected in place above (§5f, §5h d = 16,
§5k).  The following are open, and the record does not yet include them.

**Resource model (could raise the qudit count):**
- *T staging.* The [[7,1,3]] round consumes 15 magic states, 1 input and 14 T gates on the block.  `meas_circuit.py` replaces T
  by identity and `host_census.py` gives T zero duration.  The 8-patch count (1 input + 6 block + 1 control) has no patches
  for the T states, no time to teleport them, and no S-type correction.  *Modeled below: about +1.5k qudits.*
- *Idle while waiting.* The configurations under 10k qudits produce one output per ≈ 820–3 300 rounds.  The error budget
  charges a 31-round gadget with all inputs ready (τ_F = 0).  *Modeled below: free at first order.*
- *Factory area.* The headline counts the factory as 56 qudits and the rate model as 702 (resolved below: 702 throughout).  With a separate factory, 7 112 /
  10 056 become 7 758 / 10 702; with the escape grafted into the input slot they become about +75.
- *Gadget depth.* The rate model uses 31 rounds, which is the dense gadget (resolved below: the staged sparse round takes 39).  The record's sparse gadget has depth 35, which
  gives ≈ 73k instead of 81k at 10⁻³.
- *Uncharged:*
  - growing the D = 15 escape patch to D = 21–25;
  - routing;
  - transversal CSUMs between patches, which assume suitable hardware;
  - Fourier gates, assumed free by frame tracking (τ_F = 15 costs about one D step);
  - two of the 10 ticks per round, which carry no data noise in the memory circuit (8 noisy layers per round).
- *X-type census faults.* The census drops X-type logical faults on the argument that the check projects them away (§5e).
  X^a idle faults on output wires after the check are not undone by it.  The exposure is 19.0 idle and 5.67 gate for the
  dense gadget.  Confirmed for the sparse gadget below: these faults cost one step of D.

**T staging, waiting and X-type faults: modeled 2026-12-02** (`scratchpad/t_staging.py`, `runs/meas_distill/t_staging.jsonl`):
- *Model.* Each T is a teleport from a storage patch, either directly at D or grown from D_s through landing patches.  It
  uses one transversal CSUM on the block wire, then τ_T rounds of measurement, feed-forward and correction.  Factories
  deliver one kept state per Δ = t_in / F rounds, and the block waits for each one.  Resets are just in time.  The host_census
  frame simulation counts the exposures.  `t_staging.py check` reproduces the record, D = 21 / 25.
- *Waiting is free at first order.* With F = 1 the round stretches to about 3 060 rounds, but the Z-type exposures stay at
  1.0 / 2.0 for τ_T = 2 and for τ_T = 21.  The reason is that every waiting wire carries the encoded [[7,1,3]] block, so
  the check or the decoder catches any single-wire fault.
  - The X-type growth seen at first was an artifact: an as-soon-as-possible reset prepared the check control at t = 0, and
    it idled through every wait.
  - Two faults during one wait cost about (7 W q_round)² ≈ 10⁻¹⁷.
- *Best layout.* One storage patch at D and no landing patches.  Storage error p_s = W q_store ≲ 2×10⁻¹⁰ enters only
  cubically.  Staging therefore adds one 2D² patch plus the real factory, 702 qudits instead of 56.
- *X-type faults after the check count.*
  - The census's undetected X-type exposure is 23: gate 7, idle 14, prep 2.
  - The 9 that occur before T layer 1 are projected by the check, as argued in §5e.
  - The rest are decoder-phase faults on the output wire: gate 4 and idle 8, of which 2 are the output idling until the
    gadget ends.  The check cannot project these.
  - On the gadget's actual magic state (the escaping carrier), X^a costs an infidelity of 0.83 on average at d = 4, 0.93 at
    d = 8 and 0.97 at d = 16, with a maximum of 1.
  - All of the record's Z-type round exposure (2.0) is the output idling to the gadget end.  The output can instead be
    delivered as soon as it is decoded.
- *Footprint, worst of four fits, one factory (702 q):*

  | p, target | record convention (Z only) | Z + 0.83 × post-check X, output delivered when decoded | rounds per output |
  |---|---|---|---|
  | 10⁻³, 10⁻¹⁰ | D = 21, 8 640 q (central D = 19, 7 200) | **D = 23, 10 224 q** (central D = 21, 8 640) | 3 265 |
  | 10⁻³, 10⁻¹² | D = 25, 11 952 q | **D = 27, 13 824 q** (central D = 25, 11 952) | 4 079 |
  | 7×10⁻⁴, 10⁻¹⁰ | D = 17, 5 904 q | **D = 19, 7 200 q** (central D = 17, 5 904) | 1 281 |
  | 5×10⁻⁴, 10⁻¹⁰ | D = 15, 4 752 q | **D = 17, 5 904 q** (central D = 15, 4 752) | 768 |

  Qudits = 9 × 2D² + 702.  A second factory adds 702 and halves the period.
- So the staging itself costs about 1.5k qudits, mostly the real factory.  The post-check X faults cost one step of D at
  every p.  At 10⁻³ the most pessimistic fit then gives 10⁻¹⁰ just above 10k, while the central fit stays at 8 640.
- *Clifford gates* (checked 2026-12-02):
  - Fourier gates.  All five F / FD uses in the gadget (`meas_circuit.build`) are |+⟩ preparations or X-basis readouts,
    which the surface code does natively.  So τ_F = 0 is exact, not an assumption.
  - T-teleport correction.  For outcome m the correction is diagonal with C X C† = X Z^{−m} (checked at d = 4 and 8), which
    is an S-type Clifford and never a Pauli.
    - CSUM, F and Paulis cannot make it, so the protocol needs one non-CSS primitive: the resource S^a|+⟩, a stabilizer
      state of the Pauli X Z^a.  It is prepared by a logical mixed-Pauli measurement (twist-based, the analog of the qubit
      Y basis) and teleported in with Pauli feed-forward.  This primitive is assumed, not simulated.
    - It is prepared in the storage patch after that patch's T state is consumed, which needs 2D + 4 ≤ Δ rounds, so it
      adds a patch only at high factory rates.
    - Its faults are single-qudit Clifford errors on a wire of the encoded block, so first-order ones are caught, like the
      teleport faults (tgate: exposure 0).
    - Its time doesn't matter, since the block's wait is free.
  - The diagonal corrections cannot simply be deferred.  They commute with the T layers and stay diagonal through the
    CSUMs, but they do not commute with the X-basis readouts of the control and the S-pivots.
- *Transfer from the graft patch.*  Growing D = 15 → D takes about D rounds at distance ≥ 15.  That is about D q_store(15)
  ≈ 2×10⁻⁸ of error, which enters only cubically.  It is now in p_s.  Grafting directly inside the storage patch costs no
  qudits.
- *Layout* (`t_staging.py table` → `runs/meas_distill/t_staging_table.json`).  Tiles of 2D² are 8 block patches plus
  1 storage patch.
  - Transversal CSUMs between patches (no routing) assume hardware that can couple patches directly, e.g. movable ions or
    atoms.
  - Lattice-surgery estimates use Litinski's block tile counts (arXiv:1808.02892), 1.5 n + 3 (compact) and 2 n + 4
    (intermediate).  These keep the transversal CSUM error model, which is not measured for lattice surgery.  Their
    longer round (≈ 35 D rounds) still fits inside the factory-limited period.

  | p, target | transversal: central (pessimistic) | compact | intermediate |
  |---|---|---|---|
  | 10⁻³, 10⁻¹⁰ | D = 21, 8 640 (D = 23, 10 224) | 15 255 (18 159) | 20 106 (23 978) |
  | 10⁻³, 10⁻¹² | D = 25, 11 952 (D = 27, 13 824) | 21 327 (24 759) | 28 202 (32 778) |
  | 7×10⁻⁴, 10⁻¹⁰ | D = 17, 5 904 (D = 19, 7 200) | 10 239 (12 615) | 13 418 (16 586) |
  | 5×10⁻⁴, 10⁻¹⁰ | D = 15, 4 752 (D = 17, 5 904) | 8 127 (10 239) | 10 602 (13 418) |

- *Rate* (central fit, transversal layout; `paper/fig/figdata/footprint_staged.json`).  The staged round with τ_T = 2 takes
  39 rounds, so that is the fastest possible period.
  - Fastest: 98.7k qudits at 10⁻³ (128 factories); 147k for 10⁻¹²; 50.7k at 7×10⁻⁴; 27.0k at 5×10⁻⁴.
  - Best under 10k: at 10⁻³ and 10⁻¹⁰, 2 factories and one output per 1 630 rounds (9 342 q).  At 7×10⁻⁴, 6 factories
    and 214 rounds.  At 5×10⁻⁴, 6 factories and 135 rounds.  10⁻¹² at 10⁻³ does not fit under 10k.
  - These supersede the 31-round rate table of §5k.

**Robustness of the extrapolation:**
- The fits carry no parameter uncertainty, and the extrapolation spans about 5–7 factors of Λ beyond the data (§5k).
- No test certifies the correlated decoder's fault distance.  `misdecoded_patterns` covers the base decoder only.
- The correlated decoder is tested on one CSUM between two patches, not on the gadget's 41 CSUMs on 8 patches.  It also
  shrinks memory relatively more than the CSUM.
- The d = 16 recipe of record has a ≈ 1.5× higher clean floor.  Cultivation acceptance drifts 0.452 → 0.431 from d = 4 to 32.

**Cultivation and escape:**
- The 9.1×10⁻⁷ / 1.5×10⁻⁷ cultivation numbers (acceptance 0.45 / 0.67) are the hook-free model (CULTIVATION_PLAN §13).
  The pipeline uses `par-hooks-f1`: acceptance ≈ 0.288 at 10⁻³, scored end to end through the escape.  The attempt counts
  already include it.
- The certificate `misdecoded_patterns` is not part of the recipe of record.  The rule is `none`: certificate hits are recorded,
  not discarded.  It could not be used anyway with an immediate decision, since its detectors include the final readout.
- The exact-T check at d₁ = 5 gives 1.0000 on the total error.  The T-sensitive part has 2.2 vs 2 events and cannot exclude a
  gap of several ×.  The strong evidence is the exact error on proxy-correct shots, 3.3 weight units.
  - About 34 weight units (≈ 10⁻⁶ per accepted state) sit on shots the proxy rejects and the exact T accepts.  The escape
    never sees these.  If they are discarded like other residuals the impact is ≈ 3×10⁻⁷ per kept state; in the worst case
    it is ≈ 1.7×10⁻⁵, comparable to the cut-9 UL.
  - The branch_t proxy acceptance (0.2840) differs from the escape runs' (0.2872–0.2880) by ≈ 17σ, for nominally the same
    circuit.  Not yet explained.
- The correlated cuts 7 / 9 and their c values are chosen and evaluated on the same seed-400000 clean sample.  The
  look-elsewhere effect is mild: the curve is monotone and the cuts adjacent.
- The ULs sum Garwood 90% limits of the residual and clean parts separately, so they are conservative, not exact 90% CL.

**Background claims:**
- The transversal-vs-rate no-go for d = 2ⁿ and the T-check "theorem" (CULTIVATION_PLAN) are checked exhaustively at
  d = 4, 8, 16, not proved.
- a_C = 0.36 is exact for the dense gadget under depolarizing logical noise.  The record uses the census instead.
- The "10× under-count" of the depolarizing a_C holds for the dense gadget (14–15× at D = 19–21).  For the sparse gadget of
  the record it is ≈ 3.3×.
- The sparse-encoder ratio is 1.14–2.64× ([[64,26]] 1.49×).  The best-exposure gadget (41 CSUMs, depth 35) is not the
  CSUM-minimal network.

## 5m. Run-kit results (2026-12-11): correlated escape at 5×10⁻⁴ / 7×10⁻⁴, CSUM D = 15, window look-ahead
The three jobs of `runkit/` were cut into tickets and run on lenore, lucia and loranne: about 500 CPU-h in all (escape 229 + 186, CSUM 34, window 44, plus setups).  The merged
records are in `runs/surface/runkit_20261211/`.  Every ticket returned; the escape merges found every residual and clean
slice of both runs (202 slices each, no `--partial`).

- **Correlated escape at low p** (`escape_corr_p{5e-4,7e-4}.jsonl`, pooled with `scratchpad/pool_runkit_escape.py`).  Same
  recipe as the 10⁻³ record: d = 4 priors, closed-window syndrome gap, 2×10⁶ cultivation shots and 10⁷ clean frames per p.
  The 5×10⁻⁴ run includes lenore's first 30 slices (same frame set, the manifests agree).  Error per input at cut c,c, with
  (residual + clean) events, 90% UL and attempts per kept input:

  | p | decoder | cut 6 | cut 7 | cut 9 |
  |---|---|---|---|---|
  | 5×10⁻⁴ | base | 1.7×10⁻⁵ (0+62), 2.7×10⁻⁵, 5.6 | 8.3×10⁻⁶ (0+28), 1.7×10⁻⁵, 5.8 | 2.8×10⁻⁶ (0+9), 1.2×10⁻⁵, 6.2 |
  | 5×10⁻⁴ | corr | 7.4×10⁻⁶ (0+27), 1.6×10⁻⁵, 5.5 | 4.0×10⁻⁶ (0+14), 1.2×10⁻⁵, 5.7 | 1.5×10⁻⁶ (0+5), 9.8×10⁻⁶, 6.1 |
  | 7×10⁻⁴ | base | 5.4×10⁻⁵ (0+118), 7.5×10⁻⁵, 12.0 | 3.2×10⁻⁵ (0+65), 5.2×10⁻⁵, 12.7 | 8.7×10⁻⁶ (0+16), 2.9×10⁻⁵, 14.2 |
  | 7×10⁻⁴ | corr | 2.7×10⁻⁵ (0+61), 4.5×10⁻⁵, 11.5 | 1.5×10⁻⁵ (0+33), 3.3×10⁻⁵, 12.1 | 5.2×10⁻⁶ (0+10), 2.3×10⁻⁵, 13.5 |

  - As at 10⁻³, the correlated decoder halves the clean failures at the same discard.  The base rows reproduce the earlier
    single-seed priors runs (7×10⁻⁴ cut 7: 4.9×10⁻⁵ at 12.8 attempts there).
  - The gap saturates near 14 at 7×10⁻⁴ (near 15 at 5×10⁻⁴), so cut 15 keeps nothing at 7×10⁻⁴.  The merge's printed cut-15
    line is meaningless there; use the table.
  - From cut 6 up no residual frame fails.  The UL is then set by the 2×10⁶ cultivation shots (≈ 2.3 events over the kept
    residuals), so it stays at 1–2×10⁻⁵ however far the cut goes.
  - The slices store only the flip bit, so the failure-value mix (and c) is not measured.  The inputs are charged at c = 35.
- **Footprint at low p** (`scratchpad/t_staging.py table`, now with these inputs at the 90% UL and c = 35).
  - 10⁻¹⁰: the same D as with the old closed-window inputs (7×10⁻⁴: D = 17 central / 19 pessimistic; 5×10⁻⁴: 15 / 17).
    The host and CSUM floor sets D there; the escape now meets the target at the worst-case c, where before it relied on
    uniform c.
  - 10⁻¹²: one [[7,1,3]] round now suffices.  7×10⁻⁴: D = 21, 8 640 q central (D = 23, 10 224 q pessimistic), 202
    attempts/output (cut 9).  5×10⁻⁴: D = 19, 7 200 q under every fit, 82 attempts/output (cut 6).  The old inputs had no
    one-round solution (5×10⁻⁴ needed two rounds and 1 261 attempts/output).
- **CSUM at D = 15** (`corr_csum15_tick1.jsonl`, CSUM only, 66–88 CPU-min and 3.9 GB per 10⁴-shot chunk).  Correlated
  failures: Z 19, X 25 in 10⁵ shots at 3×10⁻³ (avg 2.2×10⁻⁴); Z 101, X 76 in 3×10⁴ at 4×10⁻³ (avg 2.95×10⁻³).
  - At 3×10⁻³ the point falls between the fits: 0.72× the `alld9` prediction (3.0×10⁻⁴) and 1.27× `p3d9` (1.7×10⁻⁴).
    At 4×10⁻³ it matches `alld9` (0.97×).
  - Refits with D = 15 (`corr_csum_fit.py`): `alld9` p_th 7.20 → 7.33×10⁻³, `p3d9` 8.67 → 8.26×10⁻³, `alld7` 8.26 → 8.14×10⁻³.
  - Footprint record (`footprint_tick_proxy.py`, worst of the four fits): 10⁻¹⁰ and 10⁻¹² at 10⁻³ unchanged (D = 21, 7 112 q;
    D = 25, 10 056 q).  10⁻¹⁵ moves from D = 33 (17 480 q) to D = 31 (15 432 q).  The record code still carries the 2026-12-01
    fits.
- **Window look-ahead at larger D** (`window.jsonl`, 44 chunks).  Windowed / full-record correlated failures:

  | | p | full | b = 0 | b = 2 | b = 4 | b = 6 | b = 8 |
  |---|---|---|---|---|---|---|---|
  | host D = 11 | 2e-3 / 3e-3 | 3 / 26 | 9.3 / 6.7 | 1.00 / 0.92 | 1.00 / 1.00 | 1.00 / 1.00 | 1.00 / 1.00 |
  | host D = 13 | 2e-3 / 3e-3 | 0 / 7 | — / 12.7 | — / 1.29 | — / 0.86 | — / 1.00 | — / 1.00 |
  | CSUM D = 9 | 2e-3 / 3e-3 | 63 / 169 | 4.3 / 4.5 | 1.06 / 1.31 | 1.08 / 1.05 | 1.03 / 0.98 | 1.00 / 0.99 |

  - b = 4 matches the full record at every point, and the b = 2 deficit at D = 11–13 (0.92–1.29) is no larger than at D = 9
    (1.09–1.29).  Here b = 4 spans 9 of 14 rounds at D = 13, so unlike the D ≤ 9 test above the window is shorter
    than the record.  The look-ahead the correlated gain needs looks saturated at about 4 rounds through D = 13.
  - Caveat: the host D = 13 points rest on 7–9 events at 3×10⁻³ and none at 2×10⁻³.

## 5n. Fixed sampler, D = 17, d = 8 (2026-12-11 to 12-13)

- **Sampler bug.** `zdsim.FrameSim._rand_nonid` stacked on axis 1, so 4% of DEP1 and 0.4% of DEP2 hits were the identity
  (since 18be38c). Fixed (axis = -1). Host / CSUM runs made before saw p_eff = 0.977 p.
- **Fits** (`scratchpad/poisson_fits.py`): Poisson, p_L = A x^n (1 + B x), x = p / p_th, A per CSUM / memory, p_th and B shared.
  Every file, including the fixed-sampler D = 15 / 17 run (`runkit/d17.py`, `runs/surface/d17_fixed_20261212`, 66 chunks of
  1e4). Old runs enter at 0.977 p, so p_th is nominal. B is capped at 10, because the D >= 9 and D >= 13 sets otherwise run to
  A -> 0. Fits are alld7 (the footprint fit), alld9, p3d9 and hi13; `FITS_X_B0` holds the same sets refitted at B = 0 (the bound).
- **D = 17 test.** The counts are 0.55-1.10x of the fits without them, and 1.06-2.1x the old D = 7-11 central fit.
- **Footprint** (`t_staging.py`). All four fits give D = 21/25/17/15/21/19, so 1e-3 / 1e-10 needs 8,640 q. Headroom on A is
  4.5-5.4x; under B = 0 it is 1.5x. The B = 0 fits give 21/27/19/17/23/19.
- **Attempts** include `att_fix`. Cultivation acceptance drops 0.2875 -> 0.2836 and escape keep per cut is the fixed / old ratio
  on the same seeds (`runs/surface/fixesc_d4_20261212`), so 554 -> 577 at 1e-3. At low p the log of the factor is scaled by
  p / 1e-3. Failures at cut 7 are 9 fixed vs 16 old.
- **d = 8** (`runkit/d8.py`, `runs/surface/d8_runkit_20261212`, old sampler like its d = 4 reference). At D >= 9 the correlated
  CSUM is 1.15 +- 0.07x d = 4 and the host 0.88 +- 0.12x. The escape at 1e-3, cut 7 keeps 0.82x as many states (about 20% more
  attempts) and fails at 7.3e-5 vs 1.4e-4.

## 6. Open / next
Potential future work (2026-12-01, not needed for the record): (a) a small-D end-to-end check of the footprint composition
(cultivation → escape → host → [[7,1,3]] in one simulation at D = 5–7, p ≈ 2–3×10⁻³); (b) biased Z_{2^k} noise (errors weighted
by 2-adic order) on host + CSUM at D = 5–9; (c) done (§5m): the correlated escape at 5×10⁻⁴ and 7×10⁻⁴, now the low-p inputs;
open: dump its failure values to measure c; (d) partly done (§5m): D = 15 correlated CSUM at 3×10⁻³ and 4×10⁻³ (between the
fits); open: the 2×10⁻³ point and the memory reference (`csum.py --with-memory`).
Items 1–9 are a dated log.  Their footprint numbers belong to the recipe of their date; the current record is §5k and its
open caveats are §5l.
1. Done (§5d): concatenated order-3 stages; partial discard ruled out.
2. Done: w = 50 outer on 9500 inputs for [[112,50]] (γ 1.372, ≈ 9.6k qudits).  Open: smaller w = 26 outer (< 2080).
3. Done (§5e): circuit-level model; first-order Clifford floor a_C = 0.36 exact for [[7,1,3]] (cannot be made second order without consuming encoded outputs); sparse encoders 1.5–2.6× fewer CSUMs.  Open: a structured (recursive) sparse normal basis for RM(1,m) to remove the heavy tail.
4. Done: the 10⁸-shot growth run (CULTIVATION_PLAN §12, `sweep_grow35_d4_long.json`) has 41 events at 10⁻³ and 10 at 5×10⁻⁴ (p_L 9.1×10⁻⁷ ± 16 %, 1.5×10⁻⁷ ± 32 %); §5d uses these numbers.
5. Done (§5g): ring Z₄/Z₈ surface-code threshold ≈ 0.8% with a 2-adic matching decoder, A ≈ 0.053, p_th ≈ 7.6×10⁻³ → 5.8k physical qudits at p = 10⁻³ for 10⁻¹⁰.  Open: idle noise during CSUM steps; a joint Z_d decoder.
6. Done (§5h): the escape (Gidney's d₁ = 5 → D = 15 graft, signs consistent for all 2^k) simulated with decoder-certified first-order postselection: 1.8×10⁻⁴ per kept attempt at p = 10⁻³ with one colour class postselected (43% joint discard), 6.6×10⁻⁵ with all three (62%); fault distance 2 from colour-region decoding, not from hooks (flags tested, no gain).  Second-order (pair) certification with a cost cap: 9×10⁻⁵ at 43%.  A BP+LSD hypergraph decoder (hyperdecoder.py) is better at first order but 2–3× worse in bulk; BP-based gap is too slow / uninformative.  **Complementary-gap postselection with the 2-adic matcher** (split boundary + parity potential, exact two-class decode, 0.7 ms/shot): cut at 13 → no failure in 7.9M kept attempts per sector at p = 10⁻³ (< 6×10⁻⁷ total, 90% CL; floor run 2026-10-31) for 0.6 points of discard — the escape is no longer the bottleneck; one [[7,1,3]] round reaches 10⁻¹² at p = 10⁻³ (8 520 qudits, 59 attempts/output).  Gap recipe at 5×10⁻⁴: < 6×10⁻⁶ at 24.9% discard.  Open: idle noise during CSUM layers; margin of the cut (failing gaps reach 12.x).
7. Done (§5i): the logical CSUM measured on two surface-code patches with a Pauli-frame (sequential) decoder: 1.1–1.2× the idle two-patch memory, same threshold; independent per-patch decoding has a first-order floor (24 p at D = 9) from source measurement errors leaking into the cross-layer detectors.  Footprint: 10⁻¹⁰ unchanged to +1 step (5 832–7 112 qudits), 10⁻¹² one step up (D = 25, 10 056).  Done: the d = 8 sweep (A 0.25/0.22, p_th 7.3/6.5×10⁻³) matches.  Open: idle census between CSUM layers.
8. Done (§5h, d = 8 paragraph): the escape at d = 8 reproduces d = 4 (one class 1.6×10⁻⁴ at 45% discard; gap cut 13: 0 failures in 1.09×10⁵ kept per sector at p = 10⁻³).  d = 8 cultivation growth 3 → 5 at 2×10⁷ shots (CULTIVATION_PLAN §12): acceptance 0.439 / 0.662 at p = 10⁻³ / 5×10⁻⁴, 3 failures in 8.8M accepted (3.4×10⁻⁷, 90% CL 0.9–8.8×10⁻⁷) and 0 in 13.2M (< 1.7×10⁻⁷), consistent with d = 4 (9.1×10⁻⁷, 1.5×10⁻⁷).  Gap recipe measured at 5×10⁻⁴ (§5h).  Running: 10⁸-attempt floor of the gap recipe at d = 4.
9. Done (§5j): host-code census of the Clifford layer — the depolarizing a_C = 0.357 under-counts the surface-code host by ~10× (single-wire Z-type failures are the surviving type; idle rounds never charged); floor = 4.67 q_gate + 5.33 q_round per output.  Footprint: 10⁻¹⁰ at 10⁻³ → D = 21, 7 112 qudits; 10⁻¹² → D = 27 (11 720).  The CSUM excess measured at fixed D (10⁶ shots): 2.0 ± 0.3 patch-rounds at D = 5, 3.4 ± 0.4 at D = 7, ≈ 0.45 D — the fit's value, not one extra round.  Done (§5j, sparse census): the best of 200 sparse encoder networks has exposures 1.0 / 2.0 (4.3× lower floor), same at d = 8; 10⁻¹² at 10⁻³ → D = 25, 10 056.  Done (§5g): d = 16 host sweep — p_th unchanged, A +15–25%, no footprint change.  Done (§5g): d = 32 host sweep — A, p_th equal to d = 16 (saturated).  Done (§5j): two-wire CSUM failures — the best sparse gadget is immune (0 / 0); census exposures d-independent through d = 32.  Done (§5h): gap-cut margin — cut 13 gives 3.9×10⁻⁷ (8 events in 20.5M kept per sector), cut 15 gives 5×10⁻⁸ for +0.5 points of discard; the recipe now cuts at 15, no footprint change.  Done (§5j): p-dependence of the excess — ratio 1.10–1.15 at every p from 1.5×10⁻³ to 4×10⁻³, ≈ 0.55 D, no footprint change.  Done (§5h): d = 16 and d = 32 escapes reproduce d = 8.  Done (§5k): idle noise at every tick — host costs one distance step at f = 1 (10⁻¹⁰ at 10⁻³ → 10 056), nothing at f = 0.1; the CSUM ratio is unchanged; cultivation scored with hooks against the escape (end to end, common escape noise): ≤ 3×10⁻⁶ at f ≤ 0.1, ≈ 2×10⁻⁶ at f = 1; with tick idle in the escape too, f = 1 still costs D = 25, 10 056 qudits for 10⁻¹⁰ at 10⁻³ but 374–511 cultivation attempts/output (escape discard 81.5–86%); lighter escape postselection buys only 1.3× (not adopted).
