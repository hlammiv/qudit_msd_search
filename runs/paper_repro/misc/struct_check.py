"""Second, geometric count of A_5 for a saved set: qmsd.structured_ad with jmax=4 (span <= 4 part) and the dim histogram."""
import sys, json, time
from qmsd.structured_ad import structured_ad
S = json.load(open(sys.argv[1]))["S_1indexed"]; t = time.time()
r = structured_ad(3, 5, 3, S, jmax=4)
r["seconds"] = round(time.time() - t, 1); print(json.dumps(r))
