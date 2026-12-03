# Qubit magic-state distillation on qudit hardware: a research program

*Started 2026-12-03. Scope: GF(2^s) ("Galois-qudit") codes that distill **qubit** CS, T and multi-qubit magic
states, run on physical 2^s-level qudits, and the hand-off of their outputs to a separate qubit QPU. This is not
the ring Z_{2^k} program (`primepower_msd/`) and not the cultivation paper.*

**Next session: start at §6a, the task list for the handoff.**

**Tags.** Every number carries a tag:
- **[pub]** is published, with the reference next to it.
- **[der]** is derived here, with the arithmetic shown.
- **[asm]** is an assumption we chose.

Numbers marked "via review" were taken from a review instead of the primary paper. The ledgers behind this file were
read from full texts (pdftotext) on 2026-12-03. Ten key numbers were re-checked against the extracted text: 472p²,
2720p⁴, 414p³, 12p², 35ε³, the 3k+8 protocol, 25 kHz, 128 µs, 96.68(24)%, and 2·10⁻⁹.

---

## 1. The question, and what would count as useful

Gong–Pattison–Rall–Wills (GPRW, arXiv:2608.09727) distill qubit CS, CCZ and TOF# = CCZ₁₂₃CCZ₃₄₅ with codes over
GF(2^s). One GF(2^s) symbol is s qubits. They claim their protocols are on the Pareto frontier for almost every
task [pub, §1.3.2]. Their protocols run on ordinary logical qubits. The question for us is narrower:

> Does running these protocols on physical 2^s-level qudits, one symbol per qudit, lower the cost per output
> state, including the cost of handing the output to a qubit QPU?

The hardware hook is the structure of the codes. In the GF(4) CS family the transversal non-Clifford gate is a
physical CS on the two qubits of each symbol [pub, GPRW App. A, l. 2432 of the text]. On a ququart that is a
phase on one level, a single-qudit gate (§3.1). The same holds for the GF(8) gate U₇, a single CCZ inside one
symbol [pub, §3.2.5]. Errors that hit both qubits of a symbol count as one qudit error, which is exactly what
the qudit distance of these codes protects against.

**Useful means all three of the following:**
- **U1.** The factory, hosted on qudits, beats the same GPRW protocol on qubits in volume per output (qudit-cycles
  × qudits against qubit-cycles × qubits), at equal output error.
- **U2.** It also beats the best qubit-only baseline: cultivation plus 8T→CCZ, or the GPRW frontier itself.
- **U3.** The hand-off to the qubit QPU costs less than the saving from U1 and U2.

The kill criteria in §5 test each one.

---

## 2. Protocol table

Conventions:
- **fp** is the GPRW footprint in logical qubits, equal to (matrix rows) × s [pub, GPRW App. D.1, Prop. C.4].
- **"Error"** is the error per output state given acceptance [pub, GPRW §1.3.2, App. D.2].
- **Time model.** One unit is one T injection. A CS injection costs 2 units, and Clifford and routing costs are
  ignored [pub, GPRW §1.3.2]. The time rate is outputs per unit, and the volume rate is time rate / fp.
- **Search limits.** GPRW searched concatenated distance ≤ 8 with fp ≤ 75 [pub].

### 2.1 The CS+T family (inputs T or CS, output CS or CCZ)
| Chain | Leading error | Error at 10⁻³ / 10⁻⁶ | fp | Time / volume rate | Source |
|---|---|---|---|---|---|
| 4CS→CS (d=2, F₄ RS) | 12p² | 1.20e-5 / 1.20e-11 | 4 | 1.24e-1 / 3.10e-2 | GPRW Table 8 |
| (2k+2)CS→kCS, 34→16 | 472p² | — | 34 | — | GPRW Table 8 |
| 21CS→4CS (d=3, P²_{F₄}) | 123p³ | 1.25e-7 / 1.23e-16 | 14 | 9.12e-2 / 6.52e-3 | GPRW Table 8 |
| 16CS→2CS | 944p⁴ ‡ | 9.48e-10 / 9.44e-22 | 10 | 6.05e-2 / 6.05e-3 | GPRW Table 8 |
| 12T→CS (Campbell–Howard) | 18p² | 1.81e-5 / 1.80e-11 | 4 | 8.23e-2 / 2.06e-2 | GPRW Table 6 |
| (3T→CS)*(21CS→4CS) | 414p³ | 4.22e-7 / 4.14e-16 | 17 | 5.95e-2 / 3.50e-3 | GPRW Table 6 |
| (12T→CS)*(6CS→2CS) | 1296p⁴ | 1.31e-9 / 1.30e-21 | 10 | 2.74e-2 / 2.74e-3 | GPRW Table 6 |
| (20T→4T)*(18T→2CS)*(4CS→CS) | 10^2.96 p⁸ | 9.15e-22 / 9.08e-46 | 63 | 5.44e-3 / 8.64e-5 | GPRW Table 6 |
| (4CS→CS)²*(2CS→CCZ) | 576p⁴ | 5.78e-10 / 5.76e-22 | 12 | 1.55e-2 / 1.29e-3 | GPRW Table 9 |
| (6CS→2CS)*(8CS→3CS)*(4CS→CS)*(2CS→CCZ) | 10^4.22 p⁸ | 1.69e-20 / 1.68e-44 | 70 | 7.72e-3 / 1.10e-4 | GPRW Table 9 |
| 8CS→TOF# (d=2, F₄ Hermitian), 16CS→TOF# (d=3) | not given | — | 7 / 11 binary rows | — | GPRW Table 1 |

‡ Table 8 gives 944p⁴, which is distance-4 behavior, while Table 1 lists 16CS→2CS at d=3. GPRW also give a
separate d=4 16CS→1CS. This is unresolved in the text and goes on the Phase 0 list.

Other facts for this family:
- An asymptotic overhead of 2 CS inputs per CS output is optimal for d=2 F₄-linear CS→CS codes [pub, GPRW App. A.4].
- **CS synthillation** costs (7k+4+(k mod 2)) T for k CS in GPRW's form. That gives 18 T for k=2, matching
  Campbell–Howard Ex. IV.3: 18T→2CS with 45ε² + 294ε³ and P_suc = 1−18ε [pub, arXiv:1606.01904]. Their Eq. 121
  instead gives 7k+3 = 17 for even k, an inconsistency between the sources.
- **Gate identities.** CS = 3 T with one ancilla and 2 CNOTs, CCZ = 7 T, CCZ·CS = 4 T, and 2CS→CCZ [pub, GPRW §2, App. C.1].

### 2.2 The multi-T family (T inputs, several outputs)
| Protocol | Leading error | Notes | Source |
|---|---|---|---|
| 15T→1T (Bravyi–Kitaev) | 35ε³ | | quant-ph/0403025 Eq. 38 |
| (3k+8)T→kT (Bravyi–Haah) | (1+3k)p² per output | P_s = 1−(8+3k)p; p_th ≈ 1/(3k+1); γ → log₂3 = 1.585 | arXiv:1209.2426 |
| 8T→CCZ | 28ε² | P_suc = 1−8ε; fp 4; time rate 1.24e-1, volume rate 3.10e-2 | 1606.01904 Ex. IV.1; GPRW Table 7 |
| 14T→2CCZ | 91ε² | P_suc = 1−14ε | 1606.01904 Ex. IV.2 |
| 12T→TOF# (U2#) | 66ε² | about 3× better than distill-then-synthesize | 1606.01904 Ex. IV.4 |
| 64T→2CCZ (Haah–Hastings, RM) | 2944p⁴ any error; 2368p⁴ per state | fp 17, compressible to 10; error 2.38e-9 at 10⁻³ | 1709.02832; GPRW App. D.1–2 |
| 64T→2CCZ (GPRW, F₁₆ Hermitian trace code) | 2720p⁴ any error; 2368p⁴ per state | same parameters as Haah–Hastings, more space | GPRW Ex. 5.8, fn. 4 |
| 64T→2TOF# (F₂ RM [[64,15,4]]) | 10256p⁴ | | GPRW Fig. 6 |
| (14T→2T)*(64T→2CCZ) | 10^4.46 p⁸ | 2.93e-20 at 10⁻³; fp 32 | GPRW Table 7 |
| (14T→2T)*(64T→2CCZ) before column-permutation randomization | 5 685 568 p⁸ → 29 064 p⁸ | the randomization alone gains ≈ 200× | GPRW Eqs. 186–187 |
| Haah–Hastings large codes | — | 512T→10 Toffoli ([[512,30,8]]); triorthogonal [[887,137,5]], [[912,112,6]], [[937,87,7]] | 1709.02832 |

**Comparisons [der] from these rows:**
- At d=4 for CCZ, CS injection (576p⁴) has 2368/576 = 4.1× lower error than Haah–Hastings. Its volume rate is
  2.92e-3/1.29e-3 = 2.3× lower.
- At d=4 for CS, the CS-injected 16CS→2CS has 6.05/2.74 = 2.2× the volume rate of the T-injected
  (12T→CS)*(6CS→2CS).
- **Where qubit codes still win.** For T injection at p = 10⁻⁶ under the volume metric, 8T→CCZ or Haah–Hastings
  is on the frontier instead of a GF(2^s) code [pub, GPRW §1.3.2].

### 2.3 Qubit-only factory baselines
| Factory | p_phys | Output error | Qubits | Cycles per output | Qubit-cycles | Source |
|---|---|---|---|---|---|---|
| (15-to-1)₁₇,₇,₇ | 10⁻³ | 4.5e-8 | 4 620 | 42.6 | 1.97e5 | Litinski 1905.06903 Table 1 |
| (15-to-1)⁶₁₃,₇,₇ × (8-to-CCZ)₂₅,₁₅,₁₅ | 10⁻³ | 5.2e-11 (CCZ) | 47 000 | 60.0 | 2.82e6 | same |
| (15-to-1)⁶₁₁,₅,₅ × (15-to-1)₂₅,₁₁,₁₁ | 10⁻³ | 2.7e-12 | 30 700 | 82.5 | 2.54e6 | same |
| (15-to-1)⁶₁₇,₇,₇ × (15-to-1)₄₁,₁₇,₁₇ | 10⁻³ | 4.5e-20 | 73 400 | 128 | 9.37e6 | same |
| Gidney–Fowler catalyzed CCZ→2T | 10⁻³ | 2.7e-11 | 148 000 | 202 | 1.49e7 | via Litinski Table 1; 1812.01238 |
| Cultivation, d₁=5 end to end | 10⁻³ | 2e-9 | — | ~100 attempts per kept shot; 99% discard | — | Gidney–Shutty–Jones 2409.17595 Fig. 2, §3.3 |
| Cultivation, d₁=5 end to end | 5×10⁻⁴ | 4e-11 | — | 90% discard | — | same |

Notes:
- Litinski's superscripts and subscripts were re-aligned from the PDF layout and should be re-checked [Phase 0].
- The cultivation paper states qubit·rounds per output only in its Figs. 1 and 15, and never as a number in the text.

### 2.4 The qudit-native relatives (context only)
| Code | Gate | γ | Source |
|---|---|---|---|
| [[42,14,6]]₆₄ | transversal trace-CCZ between symbols | 0.613 (γ_max) | Cervia–Lamm et al. 2512.21874 Table III |
| [[188,52,18]]₂₅₆ | same | 0.445 | same |
| [[708,284,48]]₁₀₂₄ | same | 0.236 | same |
| [[7,1,3]]₈, [[25,7,≥6]]₃₂ | same | — | same §VIII |
| Reduction \|CCZ⟩_{r²} → \|CCZ⟩_{2ⁿ} | ≤ 9 measurements, 12 single-qudit and 9 two-qudit Cliffords | — | same §VII |

The trace-CCZ acts between symbols, as one qubit CCZ for every (i,j,k) with tr(αᵢαⱼα_k) = 1. Expanding it here
[der] gives 6 of 8 possible CCZs for GF(4), 15 of 27 for GF(8), and 52 of 64 for GF(16). This family therefore
does not give the gate-inside-one-qudit saving of §3.1, which is why the program targets the GPRW CS and U₇
families.

---

## 3. Mapping the protocols onto qudits

### 3.1 What becomes a single-qudit gate
Binarize with a self-dual basis, as GPRW do: for GF(4) that is {ω, ω²}, with coordinates bᵢ = tr(γαᵢ).

| Operation | On qubits | On one 2^s-level qudit | Source |
|---|---|---|---|
| Physical CS on one F₄ symbol, CS\|γ⟩ = i^{γ³ − tr γ} | 2-qubit CS | a phase i on the single level γ = 1 = ω+ω², i.e. bits (1,1): diag(1,1,1,i) | GPRW Eq. 17/66 [pub]; level assignment [der] |
| U₇ = (−1)^{tr γ⁷} on one F₈ symbol | 1 CCZ on 3 qubits (up to Paulis) | sign flip on every nonzero level (γ⁷ = 1, tr 1 = 1 in F₈), Pauli-equivalent to a phase on one level | GPRW §3.2.5 [pub]; [der] |
| Norm gate C^{s−1}Z | s-qubit C^{s−1}Z | phase on one level | GPRW Eq. 19–20 [pub] |
| Frobenius γ → γ² | swap of the 2 qubits (F₄, self-dual basis); cyclic shift in a normal basis | a level permutation, 0 entangling gates | GPRW App. A.3 [pub] |
| Multiply by a constant α | CNOT circuit on s qubits (count not given) | a level permutation | GPRW Remark 3.4 [pub] |
| Addition x, x+y between symbols | CNOTs between symbols | **two-qudit gate** (GF(2^s) SUM, not Z_{2^s} CSUM) | GPRW Remark 3.4 |
| Trace-CCZ between symbols | many CCZs | **three-qudit gate** | §2.4 |

**The candidate code.** The concatenated [[4^m, 1, 2^m]]₄ code binarizes to [[2·4^m, 2, d_X = 4·3^{m−1} /
d_Z = 2^m]]₂, which has the parameters of two surface-code patches [pub, GPRW App. A.3]. It supports:
- **Logical CS** between its two logical qubits, from transversal physical CS. On ququarts that is one level phase
  per qudit.
- **Every CNOT-type Clifford**, from qudit-wise scaling and Frobenius maps plus permutations of the qudits. The
  logical SWAP is just a relabeling (the "phantom code" property of Koh et al., arXiv:2601.20927).
- **Logical S**, from X₂CS₁₂X₂CS₁₂ = S₁.
- **Logical H**, from a teleportation gadget.

So on ququart hardware, everything except syndrome extraction and the H gadget becomes a single-qudit gate or a
relabeling [der from pub]. **This code is the first object to study.**

### 3.2 Native gate costs on candidate platforms
| Platform | Single-qudit gate | Gate inside one qudit (the "free" CNOT) | Two-qudit entangler | Coherence | Source |
|---|---|---|---|---|---|
| Transmon ququart (Seifert/Schuster) | H₄ 96.2–96.4% (IRB), 350 ns | CX 96.68(24)% / 98.84(17)%, 176 / 309 ns | — | T1 22.6 / 26.0 / 10.2 µs (01/12/23) | 2304.11159 |
| Transmon ququart (Cao/Leek) | single-transition π/2 error 2.9–5.0e-3 | emulated 2-qubit Clifford 9.5e-2 | — | T1 189 / 119 / 87 µs | 2303.04796 |
| Transmon ququart (Liu) | π/2 error 2.1e-4 / 7.6e-4 / 1.5e-3 | — | — | T1 180 / 101 / 73 µs; readout 91–99% | 2304.11841 |
| Transmon qudits (Nguyen/Siddiqi) | native RB 0.9978 at d=4 (12 native gates per Clifford) | — | Bell state 94.3% raw / 99.3% purified at d=4; CCZ 96.0(3)% | — | 2312.17741 |
| Transmon d=8 (spin-7/2) | displacement fidelity 0.9895, 140 ns; RB 0.9825 | — | — | T1 46 → 13 µs going up the levels | 2405.15857 |
| Best superconducting qudit entangler | — | — | qutrit CZ 97.3(1)%, 580 ns | — | 2206.07216 |
| SRF cavities (SQMS, Kim et al.) | SNAP ≥ 2π/\|χ\| ≈ 14 µs [der from χ = 71 kHz] | — | beamsplitter 99.686%; CSUM synthesized numerically only (96% at d=10) | T1 20.6 / 15.6 ms; Fock states to N=20 at >95% | 2506.03286 |
| SRF, compiled SUM (SQMS ledger) | — | — | d=4: 0.995 coherent (K=14–20 layers × 7.6 µs) | a 1 ms SUM loses 15.5% at d=4 | `~/Desktop/QC/SQMS/archy1/hw_limits/FACTS.md` §6–7 |
| GKP ququart in one oscillator | — | — | — | logical lifetime 620 µs; QEC gain 1.87 | 2409.15065 |
| Ions (Ringbauer) | Clifford error 2e-3 (d=3), 1e-2 (d=5) | — | embedded CNOT 97.5(2)%; controlled increment 93.8(2)% | spin coherence ~100 ms | 2109.06903 |
| Ions (Hrmo, native light-shift gate) | — | — | 97.0(2)% at d=4, ~35 µs; error dominated by local pulses | — | 2206.04104 |
| Ions, 8-level Ca⁺ (John et al.) | two-level RB 99.96(15)%, 50 µs | — | two-level MS 99.2(5)%, 310–315 µs | 50 to several hundred ms | 2605.05841 |

Notes:
- The pairing of the two CX durations with the two orderings in 2304.11159 comes from the pdftotext layout.
- Liu's SU(4) Clifford error of 5.8e-2 came from a garbled table and is left out until checked.

**Status, December 2026.** No two-ququart CSUM or CZ has been *measured* on transmons or SRF cavities [pub, review
arXiv:2611.33299 Table I]. Today the CX inside a transmon ququart costs 1.2–3.3% error, worse than a good qubit CZ
(~0.3%). **So on transmons the saving of §3.1 is negative today.** Ions and cavities are still open.

### 3.3 Published savings from packing qubits into qudits
- **Gate counts for CZs** (review arXiv:2311.12003, Table II). A CZ inside one ququart needs 0 entangling gates. A
  CZ between ququarts needs 4 CPh gates, 1 XX(π), or 4 XX(π/4). A C²Z needs 2 CPh, and a C³Z needs 1 CPh [pub].
- **Compiled circuits** use 2–3× fewer entangling gates: a C³X goes from 14 to 6 (2302.02966), an example
  transpiles from 16 XX gates to 8 (2409.18963), and a random SU(16) goes from 286 to 170 CNOT-equivalents
  (2212.04496) [pub].
- **The cost** is 3.4–11× more single-qudit pulses (2212.04496) [pub]. At 1e-3 to 5e-3 per pulse on transmons
  [pub, §3.2], this can cancel the saving [der].

### 3.4 Bit-to-level ordering
- **Which basis is natural.** The self-dual basis makes the Frobenius map of GF(4) a swap of the two qubits, which
  is the level permutation |01⟩↔|10⟩. That fits a transmon ladder, where transitions between adjacent levels are
  native. A normal basis makes the Frobenius map a cyclic shift.
- **Which levels carry the magic phase.** The CS phase sits on the level that holds bits (1,1). On a Fock-encoded
  cavity, put it on |3⟩, which is also the level that decays fastest (rate n/T1) [der]. Choosing the bit
  labeling so that the most error-prone level carries the least-used basis state is a free design choice
  [Phase 1].

---

## 4. Connecting a qudit factory to a qubit QPU

### 4.1 Demand
| Workload | Non-Clifford count | Runtime | Rate [der] | Source |
|---|---|---|---|---|
| RSA-2048 (Gidney–Ekerå) | 2.7e9 Toffoli + T/2 | 8 h; 28 CCZ factories; 1 µs cycle, 10 µs reaction time | 2.7e9 / 28 800 s = **9.4e4 /s** | 1905.09749 |
| RSA-2048 (Gidney 2025) | 6.5e9 Toffoli | 4.96 days; 6 CCZ factories at one CCZ per 25 µs | average 1.5e4 /s; peak 4e4 CCZ/s, i.e. 3.2e5 T/s into 8T→CCZ | 2505.15917 |
| FeMoco (THC) | 6.7e9 Toffoli for the layout run | 3–4 days; 25 kHz Toffoli rate from 4 factories | 2.6e4 /s | 2011.03494 |
| Chemistry (Beverland, ns gates at 10⁻³) | 5.4e11 T | 2.0 months; one factory gives a T every 128 µs on 33 320 qubits | 1.0e5 T/s | 2211.07629 |
| Lattice gauge theory (SU(2), SU(3) discrete groups) | 1.1e11 (SU(2) BT); 3.5–7.1e12 (Σ(72×3)) | no runtime given | at 1e5/s, 1e11 T takes about 12 days | 2312.10285; 2511.17437; 2611.08161 |

**Target band:** 1e4–1e5 non-Clifford states per second, up to ~1e6 for short jobs [der].

### 4.2 Factory supply per unit [der, asm]
**[asm]** One GPRW time unit τ is one injection by lattice surgery, about d cycles. At d=15 and a 1 µs cycle,
τ ≈ 15 µs. That gives:
- **4CS→CS:** 0.124 / τ = 8.3e3 CS/s per factory, on fp = 4 logical qubits = 2 logical ququarts.
- **(4CS→CS)²*(2CS→CCZ), at 5.8e-10:** 0.0155 / τ = 1.0e3 CCZ/s per factory, on fp 12 = 6 ququarts.
- **Matching the band:** 1e4–1e5/s needs 10–100 such CCZ factories, or 1–12 of the 4CS→CS kind [der].

**Comparison.** Gidney–Fowler gives one CCZ every 5.5d cycles on 12d × 6d, which is 1.2e4 CCZ/s at d=15
[der from 1812.01238].

### 4.3 Mapping protocols for the hand-off
| Route | What it needs | Numbers today | Verdict |
|---|---|---|---|
| **M1. Ship physical states** (raw qudit or raw qubits) | one physical transfer per state | best link infidelity ~1e-2 (Niu 98.2–99.1% transfer; IBM l-coupler 99.00% mean); ~2e-1 between fridges (Storz 80.4%, Magnard 85.8%) | **killed**: 7–10 orders of magnitude above a 10⁻⁹–10⁻¹² target [der]; the factory's output fidelity is thrown away |
| **M2. Logical teleportation** (lattice surgery across the link, consuming Bell pairs on the boundary) | interface error ≲ 10% (with 1% bulk noise) | intra-fridge links at 1–2% pass; between-fridge links at ~20% fail | **viable inside a fridge** |
| **M3. Unpack a qudit into qubits** (cavity → transmons, one photon at a time) | photon-number-selective f0g1 swaps | 150–350 ns per photon swap (2503.10623); cavity-to-cavity beamsplitter >99.98% post-selected, ~100 ns (2303.00959); **no experiment has unpacked a qudit onto qubits** | open; useful only inside the factory, since M1 still applies |
| **M4. Code conversion**: the binarized [[2·4^m,2]] code *is* a qubit code | a qubit-side decoder for that code, then lattice surgery into the surface code | not studied | open [Phase 3] |
| **M5. Microwave-to-optical, between buildings** | heralded remote Bell pairs | Weaver 1e5 Hz × 3e-6 ≈ 0.3 pairs/s; Meesala ≤ 300/s [der]. No heralded qubit–qubit entanglement has been shown, and a ~1000× improvement is needed for 99.7% at MHz rates (2503.10842) | **killed for now** |

Sources: Niu 2302.02751, IBM 2610.29986, Storz Nature 617, 265, Magnard 2008.01642, Weaver 2210.15702, and
Meesala 2303.17684. The ~10% interface tolerance is from Ramette et al. 2302.01296.

### 4.4 Bandwidth for M2 [der]
- **Model:** about d Bell pairs per round for about d rounds, so ~d² pairs per logical state.
- **Pairs needed:** at d = 15 and 1e5 states/s, 2.3e7 pairs/s, and at d = 25, 6.3e7 pairs/s.
- **Pairs available:**
  - measured deterministic rates are 50 kHz (Kurpiers, 1712.08593) and 12.5 kHz (Storz, between fridges)
  - the protocol-time limit is 180–400 ns per pair, i.e. 2.5–5e6 pairs/s per link.
- **Links needed:** 5–25 links at the protocol-time limit, or 460–1250 at today's 50 kHz.
- **So:** bandwidth becomes the limiting factor once fidelity is handled. A lower bound on the transfer distance d_link
  needed for a target error is the first quantity to compute [Phase 3].

### 4.5 Latency [der]
- **Link time.** A link transfer takes 66–400 ns (Niu, Kurpiers, Storz), and propagation over 30 m takes ~110 ns.
  Both are under one 1 µs cycle.
- **Decoder time.** The decoder loop takes 10–63 µs: 63 µs on Willow at d=5 (2408.13687), and the 10 µs
  reaction time assumed in 1905.09749.
- **So:** latency is not the limiting factor, because magic states are consumed in order and can be buffered ahead of
  use.
- **Buffering.** On the factory side, SRF storage with T1 ≈ 20 ms allows a buffer of ~200 cycles at 1% loss per stored photon
  [der: 0.01 × 20 ms = 200 µs at 1 µs per cycle, and higher Fock levels decay n times faster].

### 4.6 Heat load and wiring
- **Lines.** One coax line adds 11.32 nW static at 20 mK and 0.549 µW at the 0.2 K plate [pub, Raicu et al.,
  via `hw_limits/src_paper/Report/factories.tex`]. The cooling capacity of Colossus at 20 mK is 300–500 µW [pub].
- **The SQMS Option B estimate.** A qubit CCZ factory feeding a cavity QPU, with conventional wiring, exceeds the
  whole Colossus budget by 1.6–2.7× (factories.tex). It is the mirror image of the question here, so the same
  wiring model applies.
- **Optical pumping.** At a 140 µW pump and an assumed 1% absorption, a transducer dissipates 1.4 µW each, or
  140 µW for 100 devices [asm, network.tex].

---

## 5. Kill criteria, with current verdicts
| # | Criterion | Today's numbers | Verdict |
|---|---|---|---|
| K1 | A gate inside one qudit must beat a qubit two-qubit gate by ≥3× in error | transmon CX inside a ququart 1.2–3.3% vs qubit CZ ~0.3%; ions: two-level MS 0.8% inside an 8-level ion | **fails on transmons; open on ions and cavities** |
| K2 | The share of Cliffords inside one symbol must be large enough that U1 holds | for the [[4^m,1,2^m]]₄ code, all CNOT-type Cliffords and the magic CS are inside a symbol or relabelings; syndrome extraction is not | **needs Phase 1** (counting) |
| K3 | The hand-off error must be ≲ 10% at the interface (M2) | 1–2% inside a fridge; ~20% between fridges | **passes inside a fridge; fails between fridges** |
| K4 | The link rate must cover the demand | needs 5–25 links at the protocol-time limit, or ~1e3 at today's rates (§4.4) | **marginal; needs Phase 3** |
| K5 | Latency must be below the reaction time | ns transfers against 10–63 µs reaction | **passes** |
| K6 | U2: beat a qubit-only factory (GPRW on qubits, or cultivation + 8T→CCZ) per unit volume | not yet computed | **needs Phase 2** |
| K7 | Between buildings: optical rate ≥ demand | 0.3–300 pairs/s against 1e4–1e5 states/s | **fails by 3–6 orders** |

---

## 6. Work plan
**Phase 0: read and pin down (1–2 days, no code).**
- Read GPRW §3–5 and App. C–D in full. Tabulate the error coefficients missing above (8CS→TOF#, 16CS→TOF#,
  12CS→CS, 16CCZ→2CCZ, 24CCZ→4CCZ). Resolve the d=3 vs d=4 question for 16CS→2CS.
- Read Koh et al. 2601.20927 on phantom codes and qudit binarization.
- Re-check the realigned Litinski rows against the PDF.
- Deliverable: §2 with no "not given" cells.

**Phase 1: count what lands inside a qudit (a small script, exact).**
- For [[4^m,1,2^m]]₄ (m = 2, 3), the d=2 4CS→CS, and the d=3 21CS→4CS, list every operation of the protocol as
  GPRW run it (Prop. C.4), split into:
  - (a) single-qudit gates
  - (b) relabelings
  - (c) two-qudit gates
  - (d) syndrome-extraction gates.
- Score each with the §3.2 numbers.
- Deliverable: the K2 verdict, and the share of physical error that lives inside a qudit.

**Phase 2: cost per output (analytic, then a small Monte Carlo if it survives).**
- Compute volume per output at equal output error for three hosts:
  - GPRW protocols on a qubit surface code (the baseline)
  - the same protocols on packed qudits (the [[4^m,1,2^m]]₄ host, or a surface code with two layers packed per
    ququart)
  - cultivation + 8T→CCZ.
- Error inputs come from the error model of the host's code (qudit distance) instead of independent per-qubit noise.
- Deliverable: the U1 and U2 verdicts (K6).

**Phase 3: the link.**
- Model M2 with d_link, an interface error p_I, and a pair rate R. Derive the minimum number of links for the §4.1
  band, at d_link chosen for 10⁻⁹–10⁻¹².
- Check M4: can the binarized code be teleported into a surface code more cheaply than by generic lattice surgery?
- Deliverable: the K3 and K4 verdicts as a curve.

**Phase 4: co-design with SQMS hardware.**
- Map the winning protocol onto the SRF platform (SNAP plus beamsplitter): level assignment (§3.4), SNAP phase per
  symbol, and SUM through the compiled ladder of FACTS.md §6.
- Compare with ions, which have the cleanest current numbers.
- Deliverable: a hardware requirements table, in the style of FACTS.md §9.

## 6a. Handoff: task list for the next session

**Status at the end of 2026-12-03.**
- **Done.** This file: the protocol, hardware, link, and demand tables (§2–4), the kill criteria (§5), and the
  work plan (§6).
- **Not done.** No code has been written and no simulation has run.
- **Unverified.** Two arXiv IDs come from search summaries only: 2611.33299 (qudit review) and 2507.15799 (Ba⁺
  25-level). The remaining ID gaps are task 0.6 below.

**Before starting.**
- **Ask before running anything long.** The user runs simulations only on request. A counting script (Phase 1) is
  analysis, but confirm it before running any Monte Carlo (Phase 2).
- **Re-download the sources.** The 2026-12-03 text extracts were in the session scratchpad, which may be cleared.
  Put each download in its own new directory, keep the scripts elsewhere, and read with `python -I`.
  - GPRW: `arxiv.org/html/2608.09727`, or the PDF.
  - Koh et al.: on the Desktop as `~/Desktop/2601.20927v1.pdf`.
  - Litinski: 1905.06903.
  - Hardware papers: 2304.11159 and 2304.11841.
- **Library and memory limits.** `galois` (v0.4.6) is installed and used by `qmsd/`. Cap memory per the
  resource-caution memory: `ulimit -v 4000000` and single-thread BLAS.

**Phase 0 tasks (reading, to fill the gaps in §2).**
- **0.1** In GPRW §4.5 and App. C–D, find the leading error coefficients for 8CS→TOF#, 16CS→TOF#, 12CS→CS,
  16CCZ→2CCZ, 24CCZ→4CCZ, 64T→1 F₄-CCZ, and 64T→2TOF# (its fp). Enter them in §2.1–2.2.
- **0.2** Resolve the 16CS→2CS distance: Table 1 says d=3, while Table 8 gives 944p⁴, which behaves as d=4.
- **0.3** Read GPRW Prop. C.4 and App. D.1: exactly how a protocol is run (injection of U[g_i] Pauli-product gates
  on m qudits), and which operations the time model ignores. Phase 1 counts exactly these.
- **0.4** Read Koh et al. 2601.20927. Collect the phantom-code property, the binarization of qudit codes, and the
  Hadamard teleportation gadget (their Fig. 13, cited in GPRW App. A.3). Also record its noisy-simulation numbers
  (1–2 orders of magnitude lower logical infidelity than the surface code for GHZ and Trotter tasks).
- **0.5** Re-check the realigned Litinski Table 1 rows (§2.3) and the two garbled transmon numbers (Liu et al.
  SU(4) Clifford error, and the pairing of the two CX durations in Seifert et al.).
- **0.6** Open each arXiv ID in §8 once and confirm its title. Fix or remove any that fail.
- **Deliverable:** §2 with no "not given" cells, and a short changelog at the end of this file.

**Phase 1 tasks (an exact counting script, `qudit_for_qubit_msd/count_ops.py`).**
- **1.1 Build the codes over GF(4).** Use `galois.GF(4)` and the self-dual basis {ω, ω²}.
  - the d=2 4CS→CS code (GPRW Eq. 70 with k=1)
  - the d=3 21CS→4CS code (projective plane P²_{F₄}, GPRW §4.5 / Eq. 71 family)
  - the concatenated [[4^m,1,2^m]]₄ code for m = 2, 3 (GPRW App. A.3).
- **1.2 Self-tests before any counting:**
  - Triorthogonality checks for CS (GPRW Eq. 67).
  - Binarized parameters: [[2·4^m, 2, d_X = 4·3^{m−1} / d_Z = 2^m]] for the concatenated code, by brute-force
    distance at m = 2.
  - Leading error coefficient of 4CS→CS = 12, by enumerating weight-2 input faults.
  - The level assignment of §3.1: CS|γ⟩ = i^{γ³ − tr γ} puts the phase i on γ = 1 = bits (1,1).
- **1.3 Classify every operation of each protocol as run in 0.3** into (a) single-qudit gates (level phases and
  permutations), (b) relabelings, (c) two-qudit gates (GF(4) SUM), and (d) syndrome-extraction gates.
  - Count each class per output state.
  - Do this in two ways: with the code as a logical layer on surface-code patches (the GPRW model), and with the
    [[4^m]]₄ code as the physical host on ququarts.
- **1.4 Score each count** with the §3.2 gate errors: transmon, SRF, and ion columns, plus a qubit baseline at 0.3%
  CZ and 0.05% single-qubit error [asm]. Report the share of physical error that lives inside a qudit, and the
  break-even ratio of intra-qudit to inter-qudit error.
- **Deliverable:** a "Phase 1 results" section here with the K2 verdict. Commit the script with its self-tests as
  a pytest file, `qudit_for_qubit_msd/test_count_ops.py`.

**Phase 2 tasks (cost per output, with confirmation before any Monte Carlo).**
- **2.1 Analytic volume per output** at equal output error (10⁻⁹ and 10⁻¹²) for three hosts:
  - GPRW on a qubit surface code, with GPRW's time units converted at τ = d cycles [asm, §4.2]
  - the same protocols on packed ququarts
  - cultivation + 8T→CCZ (Gidney–Shutty–Jones, and Gidney 2505.15917).
- **2.2 Answer open question 1** (§7): a correlated two-bit ququart error, against independent bit errors, in the
  binarized code. Count the weight-2 binarized logicals that are a single qudit error.
- **2.3 Only if 2.1 survives:** a small circuit-level simulation of the [[16,1,4]]₄ (m=2) host with ququart noise
  to estimate a threshold (open question 2).
- **Deliverable:** the U1 and U2 verdicts (K6).

**Phase 3 tasks (link model, analytic).**
- **3.1** The pairs per logical state as a function of d_link and interface error p_I for lattice-surgery
  teleportation. This replaces the crude d² of §4.4 with a count from Ramette et al. 2302.01296.
- **3.2** The number of links needed to deliver 1e4–1e5 states/s, as a curve over the pair rate R (12.5 kHz to
  5 MHz).
- **3.3** Route M4: is teleporting the binarized [[2·4^m,2]] code into a surface code cheaper than generic lattice
  surgery?
- **Deliverable:** the K3 and K4 verdicts.

**Phase 4 tasks (only if Phases 1–3 leave a window).** Write the SRF and ion requirement table, mapping the winner
onto SNAP plus beamsplitter (FACTS.md §6) and onto ion light-shift gates.

**Open loose ends.**
- The GPRW per-state versus any-error conventions (2368p⁴ vs 2720p⁴) must be matched when comparing with
  Litinski's p_out.
- §4.2 assumes τ = 15 µs. Phase 2.1 replaces it.
- The demand for lattice gauge theory has T counts but no runtime. Ask the user for a target runtime.

**What this program does not need.**
- The ring Z_{2^k} machinery (2-adic decoders, signed color codes), because the arithmetic here is GF(2^s), not
  Z_{2^s}.
- The Z₄ surface host in `primepower_msd/surface_zd.py`, which does not apply as is. Its Pauli group is Z₄, while a
  GF(4) symbol needs (Z₂)².

---

## 7. Open questions
1. Is a ququart's correlated error (one event that flips both bits of a symbol) better or worse for these codes
   than two independent qubit errors? The qudit distance treats it as one error. But in the binarized qubit code
   it is a weight-2 error.
2. Does the [[4^m,1,2^m]]₄ code have a threshold under circuit noise with ququart syndrome extraction? At what
   physical error?
3. Can a CS factory that is transversal on ququarts beat qubit cultivation, which reaches 2e-9 at 10⁻³ with ~100
   attempts per kept shot?
4. Is the right product a *CS* factory feeding a qubit QPU that uses CS natively? Synthillation-style protocols
   use CS and CCZ directly, so CCZ = 2CS, and Toffoli-heavy algorithms could consume CS.
5. **[Tabled, see the rotation-cost memory]** A qudit-versus-qubit comparison of T-count per algorithm belongs in
   the separate rotation-cost paper.

## 8. References (arXiv IDs as read)
- **Protocols.** GPRW 2608.09727, Koh et al. 2601.20927, Cervia–Lamm et al. 2512.21874, Campbell–Howard
  1606.01904, 1606.01906, Bravyi–Haah 1209.2426, Bravyi–Kitaev quant-ph/0403025, Haah–Hastings 1709.02832,
  Jones 1210.3388, Litinski 1905.06903, Gidney–Fowler 1812.01238, Gidney–Shutty–Jones 2409.17595.
- **Hardware.** 2304.11159, 2303.04796, 2304.11841, 2312.17741, 2405.15857, 2407.17407, 2206.07216, 2506.03286,
  2010.16382, 1810.03703, 2409.15065, 2109.06903, 2206.04104, 2605.05841, 2311.12003, 2611.33299, 2302.02966,
  2409.18963, 2212.04496.
- **Links.** 1712.08593, 2008.01642, Storz et al., Nature 617, 265 (2023), 1712.05832, 2004.06168, Zhong et al.,
  Nature 590, 571 (2021), 2302.02751, 2407.16743, 2502.15034, 2610.29986, 2407.20338, 2608.20462, 2210.15702,
  2303.17684, 2206.15467, 2301.03315, 2503.10842, 2503.10623, 2303.00959, 2302.01296.
- **Injection and demand.** 1410.7808, 2302.07395, 1905.09749, 2505.15917, 2011.03494, 2211.07629, 2107.12769,
  2312.10285, 2511.17437, 2611.08161, 2408.13687, 2411.10343.
- **Local.** `~/Desktop/QC/SQMS/archy1/hw_limits/FACTS.md`, `.../src_paper/Report/{factories,network,qudits}.tex`,
  `GALOIS_QUDIT_INVESTIGATION.md`, `primepower_msd/LITERATURE_DIVERSE_GATES.md` §5.
