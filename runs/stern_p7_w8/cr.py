import json, glob, re
def load(lo, hi, w):
    s = set()
    for f in glob.glob('stern_w8_seed*.json'):
        if lo <= int(re.findall(r'seed(\d+)', f)[0]) <= hi:
            for c, v in json.load(open(f)):
                if len(c) == w: s.add((tuple(c), tuple(v)))
    return s
for w, true in ((7, 276), (8, None)):
    a = load(1, 14, w); b = load(15, 28, w)
    n1, n2, m = len(a), len(b), len(a & b)
    est = n1 * n2 / m if m else float('nan'); ch = (n1 + 1) * (n2 + 1) / (m + 1) - 1
    print(f"weight {w}  set1 {n1}  set2 {n2}  overlap {m}  estimate {est:.0f}  chapman {ch:.0f}" + (f"  true {true}" if true else ""))
