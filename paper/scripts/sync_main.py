#!/usr/bin/env python3
"""sync_main.py -- copy generated numbers and table rows into the single-file main.tex.

main.tex marks each generated region with a pair of comment lines:

    % BEGIN GENERATED tables/fits_rows.tex
    ...
    % END GENERATED tables/fits_rows.tex

Everything between a pair is replaced by that file's current contents, so edit the generator, not those regions.
Text outside the markers is never touched.  `make` runs this after scripts/make_numbers.py.
(Pattern of clifford_d_paper/scripts/sync_main.py.)
"""
import re
from pathlib import Path

H = Path(__file__).resolve().parent.parent
MAIN = H / "main.tex"
EXPECTED = {"numbers.tex", "tables/footprint_rows.tex", "tables/escape_rows.tex", "tables/fits_rows.tex"}
BLOCK = re.compile(r"^% BEGIN GENERATED (\S+)\n.*?^% END GENERATED \1$", re.M | re.S)


def replacement(m):
    path = m.group(1)
    text = (H / path).read_text().rstrip("\n")
    return "% BEGIN GENERATED {0}\n{1}\n% END GENERATED {0}".format(path, text)


old = MAIN.read_text()
found = [m.group(1) for m in BLOCK.finditer(old)]
if sorted(found) != sorted(EXPECTED):
    raise SystemExit("sync_main: main.tex blocks %s do not match expected %s" % (sorted(found), sorted(EXPECTED)))
new = BLOCK.sub(lambda m: replacement(m), old)
if new != old:
    MAIN.write_text(new)
    print("sync_main: updated main.tex")
else:
    print("sync_main: main.tex already up to date")
