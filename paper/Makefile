# Build: make          (regenerates numbers/tables, copies them into main.tex, then latexmk and removes the intermediates)
#        make pdf      (main.pdf only)
#        make numbers  (numbers.tex + tables/*_rows.tex + the GENERATED blocks in main.tex)
#        make figures  (paper/fig/*.pdf; delete fig/figdata/*.json to recompute the footprint cache)
# The paper is the single file main.tex; do not hand-edit its GENERATED blocks.
# Pattern of clifford_d_paper/Makefile.
PY ?= python3
.PHONY: all pdf numbers figures clean
all: numbers pdf
pdf:
	latexmk -pdf -interaction=nonstopmode main.tex
	latexmk -c main.tex
	rm -f main.bbl mainNotes.bib
numbers:
	OMP_NUM_THREADS=1 $(PY) scripts/make_numbers.py > /dev/null
	$(PY) scripts/sync_main.py
figures:
	OMP_NUM_THREADS=1 $(PY) scripts/plot_figures.py
	$(PY) scripts/plot_concept.py
clean:
	latexmk -C main.tex
