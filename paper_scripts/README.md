# Figure scripts for the prime-dimension MSD paper

| script | output | inputs |
|---|---|---|
| `make_fig1.py` | `fig1.pdf` (γ against block length n) | data in the script; `lit_points.json` is the sourced list of literature codes it was built from |
| `make_fig2_data.py` | `fig2_data.json` (proven cost against target) | `runs/weighted/pc_census_w8_Y47a_exact.json`, `qmsd/`, `scratchpad/w8_proved.py`, `scratchpad/paired_heavier.py` |
| `make_fig2.py` | `fig2.pdf` | `fig2_data.json` |

```
PYTHONPATH=.:scratchpad python3 paper_scripts/make_fig2_data.py
FIGDIR=out python3 paper_scripts/make_fig1.py     # PAPER_AUX=path/to/main.aux fills legend reference numbers
FIGDIR=out python3 paper_scripts/make_fig2.py
```
The thresholds, savings and distances in the tables come from the certified codes in `runs/certify`,
`runs/weighted`, `runs/rm_m4` and the scripts in `qmsd/` and `scratchpad/` named in `LEVEL_SETS.md`,
`WEIGHTED_SUPPORTS.md` and `scratchpad/p31_distance/`.
