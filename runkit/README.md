# Run kit: correlated escape, D = 15 CSUM, and window look-ahead

These are three simulation jobs from the Z_{2^k} magic-state work that need only CPU time.
Each one splits into independent pieces (slices or chunks).
Each piece is saved as soon as it finishes, and a rerun skips what is already on disk.
Several machines can therefore share a job with `--shard i/m`; the outputs are then sent back and merged.

| job | script | what it measures | pieces | CPU cost (estimate) | memory per worker |
|---|---|---|---|---|---|
| escape 5e-4 | `escape.py --p 5e-4` | correlated-decoder escape at p = 5e-4 (finishes the run paused on lenore) | 344 (slice, basis) | ~0.9 CPU-h each (measured), ~300 CPU-h total | 0.64 GB (measured) |
| escape 7e-4 | `escape.py --p 7e-4` | the same at p = 7e-4 (new run) | ~404 | ~350 CPU-h | 0.64 GB |
| CSUM D = 15 | `csum.py` | one more distance for the logical-CSUM fit | 26 chunks of 1e4 shots (+26 memory-reference chunks with `--with-memory`) | ~4 CPU-h per chunk, ~100 CPU-h per tier | ~1–2 GB |
| window | `window.py` | does the look-ahead the correlated decoder needs grow with D? (host D = 11, 13; CSUM D = 9; b = 0, 2, 4, 6, 8) | 44 chunks | ~250 CPU-h | ~1 GB |

The escape costs were measured here (310 CPU-s per 5 000 shots, on a busy box); the CSUM and window costs are extrapolated from smaller D. Run a few pieces first (`--max-slices 2`, `--max-chunks 2`) and look at the `cpu-h` each progress line reports.

## Install

```bash
tar xzf runkit.tar.gz && cd prime_msd_runkit        # or: a clone of the code repo
python3 -m venv venv && . venv/bin/activate
pip install -r runkit/requirements.txt
pip install fusion-blossom==0.2.13                  # optional, for --matcher fb
```

The scripts pin BLAS to one thread, so `--workers` is the number of cores used.
Each worker gets an address-space cap (`--mem-gb`): a worker that runs past it fails with MemoryError, and that piece reruns next time.
`--pause-below-gb X` waits before each piece while less than X GB is free.
It pauses and never kills, which suits a shared machine.

## First: self-tests (about 20 CPU-min in all)

```bash
python runkit/csum.py selftest        # D = 5 CSUM, counts must equal the stored ones
python runkit/window.py selftest      # D = 3 host + CSUM, the same
python runkit/escape.py selftest      # 5 000 escape shots per basis vs lenore's own slice t2 at 5e-4
```

All three should print PASS.
The escape test compares, shot by shot, the keep flags, certified hits, decoded flips and gaps of both decoders against the run on lenore.
With `--matcher fb`, a few shots at exact ties may differ, and the script says so.

## Escape (5e-4 or 7e-4)

```bash
python runkit/escape.py prepare --p 5e-4                    # setup pickles, ~3 CPU-min and <1 GB per basis; manifest
python runkit/escape.py run --p 5e-4 --workers 16 --shard 0/3   # machine 0 of 3 (machines 1/3, 2/3 likewise)
python runkit/escape.py status --p 5e-4
```

`run ... --dry-run` lists what a shard would do without running anything.
`status` counts only the slices in this machine's output directory.

Output goes to `runkit/out/escape/<run name>/t{k}_{Z,X}.npz`, one file per slice and basis, with a `.json` beside each (host, CPU time, peak memory).
Send back the whole `<run name>` directory.

- **5e-4.** Slices 0–29 were done on lenore, and residual slices 0 and 1 are excluded here because they need lenore's frame set.
  The manifest carries that run's cultivation counts (1 072 431 accepted, 64 878 nontrivial), so every slice from any machine is part of the same run.
- **7e-4.** The kit ships the cultivation output (`frames.npz` and `manifest.json` under `runkit/out/escape/`), so `prepare` only builds the setups.
  Every machine must use these same two files.
  Do not delete them or rerun cultivation; `merge` refuses directories whose manifests disagree.

Merge (on the machine that collects everything, including lenore's directory for 5e-4):

```bash
python runkit/escape.py merge --p 5e-4 dirA dirB lenore_dir [--partial]
```

This appends the same json line that `scratchpad/escape_keep_rules.py` writes: the plain and correlated rules, readout and syndrome gaps, and every cut.
`--partial` analyses the clean slices present so far.

## CSUM at D = 15

```bash
python runkit/csum.py prepare --workers 2        # the two D = 15 model pickles (once per machine)
python runkit/csum.py run --workers 8 --shard 0/2
python runkit/csum.py merge runkit/out/csum/*.jsonl other_machine.jsonl
```

Each line has the format of `scratchpad/corr_csum_chunks.py` (seeds 2000 + k), so it merges with the D ≤ 13 data.
`--with-memory` adds the two-patch memory reference (csum = False), which the CSUM/memory ratio needs; run it after the CSUM chunks.

## Window look-ahead

```bash
python runkit/window.py run --workers 8 [--host-D 11,13] [--csum-D 9] [--b 0,2,4,6,8] [--shard 0/2]
python runkit/window.py merge runkit/out/window/*.jsonl
```

`merge` prints, for each (kind, D, p), the full-record failure count and the windowed count for each b, with their ratio.
A ratio near 1 at b means a look-ahead of b rounds is enough.

## What changed for speed and memory (2026-12-10)

- **Fault propagation is sparse and cached.** Building the decoders used to hold a dense faults × detectors matrix (about 3 GB for the escape, about 22 GB for the CSUM at D = 15).
  It is now a sparse matrix built once per circuit, each chunk starting from its first fault.
  The escape setup went from 3 799 s and about 3 GB to 145–161 CPU-s and 0.45–0.97 GB, with **identical** models (every DEM, edge probability and joint table compared).
- **The CSUM setup is split into a p-independent model.** This is the expensive part; it is pickled once and turned into decoders for any p in a minute or two.
  The baseline decoder reuses the correlated decoder's own copy, which removes a duplicate setup.
- **The gap decoders no longer build an all-pairs shortest-path table** (~200 MB per level at 7 000 detectors), and the frame simulator computes detectors with one sparse product.
- **`--matcher fb` (fusion-blossom)** solves the per-shot reweighted matchings without the graph rebuild pymatching does after every weight change.
  It measured 1.8–1.9× faster on the escape's correlated decodes, and was identical on 441 of 441 kept shots tested.
  On the CSUM the gain is only about 1.2×.
  pymatching stays the default.
