"""Shared helpers: code matrices from the catalog (same ids as docs/aanha_mc_guide2/make_figures.py)."""
import numpy as np
from qmsd.results import load_result_catalog
from qmsd.performance import record_matrices
IDS = {"99": "imported-p11-n99-k22-1a07d37d9bc4", "10": "imported-p11-n10-k1-d1a8e54e759e",
       "111": "imported-p11-n111-k10-51e7da182d60"}
_recs = None
def mats(aid):
    global _recs
    if _recs is None:
        _recs = {r.artifact_id: r for r in load_result_catalog()}
    if aid in IDS: aid = IDS[aid]
    G0, H1 = record_matrices(_recs[aid])[:2]
    return np.asarray(G0, dtype=np.int64), np.asarray(H1, dtype=np.int64)
def ids_44():
    global _recs
    if _recs is None:
        _recs = {r.artifact_id: r for r in load_result_catalog()}
    return sorted(k for k in _recs if k.startswith("imported-p7-n44-k5"))
