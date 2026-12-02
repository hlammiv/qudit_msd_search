# Outline: magic states for Z_{2^k} ring qudits with fewer than 10k qudits

Bullets only.  American spelling.  Voice: `~/voice/STYLE_GUIDE.md`.
Numbers: `primepower_msd/MEAS_DISTILL.md` §5k unless noted.
Figures: `paper/scripts/plot_figures.py`, `paper/scripts/plot_concept.py` → `paper/fig/`.

## Page budget (about 8 pages of text, PRA two-column, references unlimited)
- Main text with floats: about 8 pages.
  - Text: about 5.5 pages, roughly 5 000 words.
  - Floats: about 2.5 pages, made of 6 figures and 3 tables.
- Appendices: about 2 pages, for proofs and methods only.
- Per section:
  - I: 0.8 page
  - II: 0.6 page
  - III: 0.4 page
  - IV: 0.5 page
  - V: 0.7 page
  - VI: 1.2 pages
  - VII: 0.9 page
  - VIII: 0.8 page
  - IX: 0.5 page
  - X: 0.3 page
- To fit:
  - Fig. 1(d) shows the footprint, so the full footprint figure merges with the rate figure as two panels.
  - The d-scan figure moves to an appendix.
  - Host and CSUM can share one two-row figure if space is short.

## I. Introduction
- Qudit platforms with 2^k levels: trapped ions, transmons, cavities (cite as in clifford_d_paper).
- Non-Clifford gates come from magic states. For qubits, cultivation (Gidney–Shutty–Jones) made them cheap.
- Gap in the literature:
  - Work on "d = 2^n" reduces to the field GF(2^m).
  - Distillation over the ring Z_{2^k} is unpublished.
  - No qudit cultivation exists.
  - Source: memory note `literature-qudit-msd-scan`.
- In this work:
  - cultivation, then an escape into a ring surface code, then one [[7,1,3]] round
  - every stage simulated at circuit level, with idle noise at every tick.
- Main numbers at p = 10⁻³:
  - quoted at the central fit, with the most pessimistic of four refits as the error bar (§5l, `t_staging.py`)
  - 10⁻¹⁰ in 8 640 qudits (D = 21; pessimistic 10 224, D = 23), 554 attempts per output
  - 10⁻¹² in 11 952 qudits (D = 25; pessimistic 13 824, D = 27), 692 attempts per output
  - both include T staging, the real 702-qudit factory and the post-check X faults
  - one round for both
  - d = 8, 16, 32 reproduce d = 4 for the host and an earlier escape; the recipe of record is checked at d ≤ 16 (Sec. IX).
  - the title (fewer than 10k) holds for 10⁻¹⁰ at 10⁻³ at the central fit, and at every fit for p ≤ 7×10⁻⁴; 10⁻¹² at 10⁻³ needs about 12k.
- Roadmap with "we will".

## II. Background
- Z_{2^k} Paulis, the Clifford hierarchy, and the 2-adic valuation of a syndrome.
- Target gate T_s (BRG, arXiv:2512.20787).
  - A mod-4 cubic phase preserves the 2-torsion Pauli algebra, so a phase of order ≥ 8 is needed.
  - Source: `ring-ccz-not-universal` note.
- Noise model (Table I):
  - one p per location, all non-identity Paulis equally likely
  - idle noise at every tick, f = 1
  - 10 ticks per surface-code round.
  - Source: §5c, §5k.

## III. Why cultivation
- Transversal gates and a high rate cannot both be had for any d = 2ⁿ (checked exhaustively at d = 4, 8, 16, PHASE5; no general proof).
- High-rate check-measurement distillation over Z_{2^k} (Table II, §1–5b):
  - signed punctured RM codes, D = 2^{r+1} − 1 for all Z_{2^k} (proof in App. A)
  - γ = 1.417 for [[64,26,7]] with 2080 inputs, and γ = 1.372 for [[112,50]] with 9500 inputs
  - both cost more per output than one round on cultivated inputs.

## IV. The distillation round
- Order-3 stages: signed RM(1,m) inner codes and a K_{k+1} outer code.
- Discarding only part of a failed check does not work (§5d).
- First-order Clifford error a_C = 0.36, exact for the dense gadget under depolarizing logical noise (§5e).
  - An argument (not a proof) that it cannot be reduced without consuming encoded outputs.
  - The record does not use it: the host census replaces it (Sec. VI).
- Sparse encoders need 1.14–2.64× fewer CSUMs ([[64,26]]: 1.49×).
  - The best-exposure gadget (41 CSUMs, depth 35, exposures 1 and 2) is not the CSUM-minimal network.
  - It is immune to two-wire CSUM failures (§5j).
- Failure values of the escape enter the round through c = 10.8 (cut 7) and 5.1 (cut 9).
  - Source: `scratchpad/e2e_713_weighted.py`.

## V. Cultivation over Z_{2^k}
- The T-check X·S^{odd} is transversal on signed color codes, with T on one sublattice and T† on the other.
  - Checked exhaustively at d = 4, 8, 16 (not proved for all k).
  - Source: CULTIVATION_PLAN §10.
- Growth from d₁ = 3 to 5 by code deformation, on 56 qudits (§12).
- Hook errors are sampled (`par-hooks-f1`), so cultivation is scored end to end through the escape (CULTIVATION_PLAN §13, §5k):
  - acceptance ≈ 0.288 at 10⁻³ with f = 1 (already inside the attempts per output)
  - cultivation → escape error ≈ 2×10⁻⁶ per kept output at f = 1 (CULTIVATION_PLAN §13, earlier escape recipe).
- The hook-free sweep (`sweep_grow35*.json`: 9.1×10⁻⁷, acceptance 0.45) is retracted and must not be quoted as the input error.
  - Acceptance drifts 0.452 → 0.431 from d = 4 to 32.
- Exact-T checks of the Clifford proxy (§5k, §5l):
  - D = 3: ε_triv ratio 0.95–1.03 (151 / 146 events)
  - d₁ = 5: exact error on proxy-correct shots is 3.3 weight units; quote this, not the 1.0000 on the total error
  - cat flags remove the hook errors that the 2026 qubit papers report, shown at D = 3 (flags off: 1.34×)
  - open: ≈ 10⁻⁶ per accepted state on shots the proxy rejects and the exact T accepts; branch_t acceptance 0.2840 vs 0.288 in the escape runs.
  - Data: `runs/cultivation/exact_t`, `branch_t`.
- Fig. 2 (`cult_escape_e2e.jsonl`): at f = 1 about 1.2×10⁻⁴ residual failures per accepted state reach the escape, which its gap cut removes.

## VI. Surface-code host and decoders
- Signed Z_d rotated surface code, 2-adic peeling matcher, detector error model built from the circuit (App. B).
- Pauli-frame decoder:
  - threshold ≈ 0.8% without tick idle
  - A = 0.14, p_th = 5.9×10⁻³ at f = 1 (D ≥ 7 refit; the frame-decoder footprint used 0.084–0.092 / 5.42×10⁻³).
- Correlated X↔Z decoder (App. D):
  - decode the other sector
  - reweight the shared edges from the joint table
  - decode with the gap.
- Host, D ≥ 7, both bases (Fig. 3, `scratchpad/corr_host_fit.py`):
  - A = 0.26, p_th = 9.04×10⁻³
  - 6–8× fewer failures at D = 11
  - shows the decoder; it does not set D in the footprint.
- Logical CSUM and two-patch memory (Fig. 4, `corr_csum_fit.py`):
  - frame decoder: CSUM 1.1–1.2× memory, independent decoding leaves a first-order error
  - correlated decoder, both bases: A = 1.53 and 1.17, p_th = 9.70×10⁻³
  - the footprint uses the X-basis fit: 1.12 / 0.91, p_th = 9.10×10⁻³
  - about 75% of the floor is the CSUM − memory difference; the D ≥ 9 data put it ≈ 2× the fit (1.3σ), covered by the alld9 refit.
- D = 13 check:
  - fit holds at 3×10⁻³
  - 1.4–2× above the fit at 4×10⁻³, near threshold
  - four refits give the spread of the extrapolation, not a bound (App. E)
  - no fit covariance yet: δ ln p_th ≈ 0.05 is a factor ≈ 1.7–1.9 at D = 21–25.
- Not yet tested: the correlated decoder's fault distance, and the correlated decoder on the 8-patch gadget.
- Host census: the depolarizing a_C under-counts the host by 10× for the dense gadget, and ≈ 3.3× for the sparse gadget of the record (§5j).

## VII. Escape from the color code to the surface code
- Graft from d₁ = 5 to D = 15, with signs consistent for all 2^k (§5h).
- Postselection:
  - one color class
  - closed-window complementary-gap cut
  - the decision is immediate: the input patch is consumed, so the readout gap is unavailable and the closed-window gap replaces it.
- The certificate `misdecoded_patterns` (tested) is recorded but not used: its detectors include the final readout.
- Error-model priors remove the systematic failures of d = 8.
- Correlated escape, pooled over 3 seeds (Fig. 5, `pool_corr_res.py`; ULs sum Garwood 90% limits of the residual and clean parts, so they are conservative):

  | cut | correlated, 90% UL | correlated, attempts per kept | frame, 90% UL | frame, attempts per kept |
  |---|---|---|---|---|
  | 7 | 6.4×10⁻⁵ | 36.9 | 1.36×10⁻⁴ | 40.6 |
  | 9 | 2.28×10⁻⁵ | 46.1 | 7.2×10⁻⁵ | 51.3 |

- The correlated cuts and their c values are chosen and evaluated on the same seed-400000 clean sample (mild look-elsewhere).

## VIII. Footprint and rate
- Footprint model:
  - 8 logical patches of 2D² qudits
  - the census for the Clifford layer
  - the escape and cultivation inputs above
  - the most pessimistic of four fits.
  - Source: `footprint_tick_proxy.py corr-host corr-fit=…`.
- Table III, footprint at 10⁻¹⁰ / 10⁻¹², central fit (pessimistic fit in parentheses), one factory, qudits = 9 × 2D² + 702:

  | p | D | qudits | attempts per output | rounds per output |
  |---|---|---|---|---|
  | 10⁻³ | 21 (23) / 25 (27) | 8 640 (10 224) / 11 952 (13 824) | 554 / 692 | 3 265 / 4 079 |
  | 7×10⁻⁴ | 17 (19) / — | 5 904 (7 200) / — | 171 / — | 1 281 |
  | 5×10⁻⁴ | 15 (17) / — | 4 752 (5 904) / — | 84 / — | 768 |

  - 10⁻¹² at 7×10⁻⁴ and 5×10⁻⁴ is pending: the figure fed only cut-7 inputs, which force two rounds (2 569 attempts is an artifact).
    With the frame decoder, one round at cut 10 costs 198 attempts at 7×10⁻⁴ (D = 25).
- T staging (§5l): each T is teleported from one storage patch at D, and the block waits for the factory.
  - Waiting is free at first order: every waiting wire holds the encoded block, so the check or decoder catches single faults.
  - The X-type faults after the check count: X^a infidelity on the escaping carrier is 0.83 at d = 4; they cost one step of D.
  - The output is delivered as soon as it is decoded.

- Doubling every A leaves D unchanged at 10⁻¹⁰.  At 10⁻¹² under the worst fit it moves D = 25 → 27.
- The 10⁻¹² record needs the measured c = 5.1 (12 events); with c = 35 it just fails.
- Cliffords (§5l, App. G): every F / FD is a |+⟩ preparation or X readout (τ_F = 0 is exact).  The T-teleport correction is S-type
  (C X C† = X Z^{−m}), done by teleporting S^a|+⟩, which is prepared in the storage patch by one mixed-Pauli measurement.  This is
  the one assumed non-CSS primitive.  Its faults are caught at first order.
- Layout: transversal CSUMs assume patches that couple directly.  Lattice-surgery blocks (Litinski tile counts) give 15.3k–20.1k
  qudits for 10⁻¹⁰ at 10⁻³ (central), with an unmeasured lattice-surgery CSUM error.
- Rate (Fig. 6(b), `t_staging.footprint`, central fit):
  - the staged round takes 39 rounds; keeping up with it needs 98.7k, 50.7k and 27.0k qudits at 10⁻³, 7×10⁻⁴ and 5×10⁻⁴
  - under 10k qudits: one output per 1 630 rounds at 10⁻³ (2 factories), 214 at 7×10⁻⁴, 135 at 5×10⁻⁴ (6 factories)
  - waiting for factories is in the error budget and costs nothing at first order.

## IX. Systematic checks
- Dependence on d (App. figure, `zd_d*.jsonl`, `graft_variants_d*.jsonl`, `sweep_grow35_d*_long.json`):
  - host fit unchanged at d = 8, 16, 32; the earlier escape (one class, readout gap, no tick idle) unchanged through d = 32
  - recipe of record run at d ≤ 16 (clean floor ≈ 1.5× d = 4 at d = 16); correlated escape at d = 4 only
  - correlated host and CSUM at d = 8, D = 5 and 7: within 2–16% of d = 4 (`corr_d8_check.jsonl`).
- Idle noise: f = 1 costs one step of D for the host.
- Sensitivity to a proxy under-count: no change in qudits.
- Real-time decoding (`corr_window.py`, `lenore_corr_window_20261201/`):
  - decoding the other sector in windows of ±4 rounds matches the full record to within 3% (one point 4%, one event)
  - ±1 round loses a deficit that grows with D (1.06 at D = 5, 1.4–1.5 at D = 9)
  - each round alone keeps only about half of the gain
  - the look-ahead needed grows with D, like the buffer of a sliding-window matcher

## X. Conclusions
- Recap with "we have" and the numbers of Sec. VIII.
- Future work (§6):
  - a full-chain simulation at small D
  - biased noise weighted by 2-adic order
  - correlated escape at 5×10⁻⁴ and 7×10⁻⁴
  - a CSUM point at D = 15
  - a full sliding-window decoder
  - the open items of §5l (T staging, idle exposure, fault distance of the correlated decoder).

## Appendices (about 2 pages)
- A. Distance theorem for signed RM codes.
- B. Detector error models over Z_d, 2-adic peeling.
- C. Complementary gap and closed window.
- D. Correlated reweighting: P′ = P − pJ + J/P_f.
- E. Fit method:
  - weighted log-linear fit over points with ≥ 5 events and p_fail < 0.1
  - the four refits.
- F. Dependence on d (figure) and the timing model for the rate.
- G. Logical Cliffords and T staging: F / FD as preparations and readouts, the S-type teleport correction and its S^a|+⟩ resource, the storage and waiting model, the layouts.

## Figures (all regenerate from tracked data)
- Fig. 1 `concept`: (a) cultivation, (b) escape, (c) one [[7,1,3]] round, (d) qudits against target.
  - Panel style from kwiky_chiral `make_concept.py`: tinted rounded panels, with labels colored like the data they describe.
- Fig. 2 `cultivation`: hooks sampled, f = 0 and f = 1: (a) acceptance against p, (b) residual failures per accepted state that reach the escape (before its gap cut), `cult_escape_e2e.jsonl`.
- Fig. 3 `host`: frame decoder (orange) against correlated decoder (blue), each D a shade, fits dotted.
- Fig. 4 `csum`: CSUM (filled) and memory (open) against D at 2×10⁻³ and 3×10⁻³, with the central fit (solid) and the D = 13 refit (dashed).
- Fig. 5 `escape`: error per kept state against attempts per kept state along the gap cut, with the 90% UL dashed.
- Fig. 6 `footprint` + `rate`: qudits against target (central solid, most pessimistic fit dashed, lattice surgery dotted), and qudits against rounds per output; both from `t_staging.py`.
- App. `dscan`: host fit, escape and cultivation acceptance against d.

## Colors (Okabe–Ito palette only, one meaning per color in every figure)
- Correlated decoder: blue (#0072B2).
- Pauli-frame decoder: vermillion (#D55E00).
- p = 10⁻³ / 7×10⁻⁴ / 5×10⁻⁴ / 2×10⁻³: black / bluish green (#009E73) / reddish purple (#CC79A7) / orange (#E69F00).
- d = 4 / 8 / 16 / 32: black, open circle / triangle / diamond / down-triangle (d is never a color).
- Code distance D within one decoder color: circle / square / triangle / diamond, alternating filled and open.
- Sky blue (#56B4E9) and the three color-code plaquette tints (orange, bluish green, sky blue) only in the schematic of Fig. 1.
- Yellow (#F0E442) is unused, since it is too faint on white.
- Fits and bounds: black dotted. Panel tints are the same colors at low alpha.
