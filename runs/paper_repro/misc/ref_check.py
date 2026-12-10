import time, json
from qmsd.oracle import load_oracle
from qmsd.reedmuller import r_max
from qmsd.structured_ad import structured_ad
oc = {c.label: c for c in load_oracle()}["[[215,28,5]]_3"]
print(oc.m, r_max(oc.m,3), sorted(oc.puncture_columns_1indexed))
t=time.time()
res = structured_ad(3, oc.m, r_max(oc.m, 3), oc.puncture_columns_1indexed, jmax=4)
print({k:v for k,v in res.items()}, time.time()-t)
