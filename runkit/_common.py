"""Shared helpers for the run kit: paths, thread and memory caps, sharding, atomic saves, a pause-on-low-memory guard,
and a small process pool.  Import this module FIRST in every entry script (it pins BLAS to one thread before numpy loads)."""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import json
import platform
import resource
import socket
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
KIT = os.path.join(ROOT, "runkit")
for _p in (ROOT, os.path.join(ROOT, "scratchpad")):
    if _p not in sys.path:
        sys.path.insert(0, _p)
os.chdir(ROOT)                      # the drivers use repo-relative paths (runs/surface/...)


def git_rev():
    try:
        return subprocess.check_output(["git", "-C", ROOT, "rev-parse", "--short", "HEAD"], text=True,
                                       stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "unknown"


def host_info():
    return dict(host=socket.gethostname(), machine=platform.machine(), python=platform.python_version(), rev=git_rev())


def cap_memory(gb):
    """Address-space cap for this process (and the workers it forks).  A worker that exceeds it dies with MemoryError
    instead of pushing the machine into swap."""
    if gb and gb > 0:
        b = int(gb * 2**30)
        try:
            resource.setrlimit(resource.RLIMIT_AS, (b, b))
        except (ValueError, OSError):
            print(f"warning: could not set a {gb} GB memory cap on this platform", flush=True)


def peak_rss_gb():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 2**30 if sys.platform == "darwin" else r / 2**20


def mem_available_gb():
    try:
        for line in open("/proc/meminfo"):
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / 2**20
    except OSError:
        pass
    return None


def wait_for_memory(min_gb, poll=60):
    """Pause (never kill) while the machine has less than min_gb available.  Linux only; a no-op elsewhere."""
    if not min_gb:
        return
    warned = False
    while True:
        a = mem_available_gb()
        if a is None or a >= min_gb:
            return
        if not warned:
            print(f"[guard] {a:.1f} GB available < {min_gb} GB: pausing until memory frees up", flush=True)
            warned = True
        time.sleep(poll)


def parse_shard(s):
    """'i/m' -> (i, m), 0 <= i < m.  Item number j belongs to shard j % m."""
    if not s:
        return 0, 1
    i, m = (int(x) for x in s.split("/"))
    assert 0 <= i < m, f"bad shard {s}: need 0 <= i < m"
    return i, m


def parse_range(s, n):
    """'a-b' (inclusive), 'a,b,c', or None (all of 0..n-1)."""
    if not s:
        return list(range(n))
    out = []
    for part in s.split(","):
        if "-" in part:
            a, b = part.split("-")
            out += list(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    return [k for k in out if 0 <= k < n]


def save_npz_atomic(fn, **arrays):
    import numpy as np
    tmp = fn[:-4] + ".tmp.npz"
    np.savez(tmp, **arrays)
    os.replace(tmp, fn)


def save_json_atomic(fn, obj):
    tmp = fn + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1)
    os.replace(tmp, fn)


def append_jsonl(fn, rec):
    """One line per record, appended under an exclusive lock (several workers write the same file)."""
    import fcntl
    with open(fn, "a") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        f.write(json.dumps(rec) + "\n")
        f.flush()
        fcntl.flock(f, fcntl.LOCK_UN)


def read_jsonl(fn):
    if not os.path.exists(fn):
        return []
    out = []
    for line in open(fn):
        line = line.strip()
        if line:
            try:
                out.append(json.loads(line))
            except json.JSONDecodeError:            # a line cut by a crash: ignore it, the chunk reruns
                pass
    return out


def pool_map(fn, tasks, workers, mem_gb=0, on_result=None):
    """Run fn(*task) over tasks in `workers` processes (each capped at mem_gb), calling on_result(task, result) in the parent
    as results arrive.  workers == 1 runs in-process (easier to debug)."""
    if workers <= 1:
        cap_memory(mem_gb)
        for t in tasks:
            r = fn(*t)
            if on_result:
                on_result(t, r)
        return
    import multiprocessing as mp
    from concurrent.futures import ProcessPoolExecutor, as_completed
    ctx = mp.get_context("fork" if sys.platform.startswith("linux") else "spawn")
    nfail = 0
    with ProcessPoolExecutor(max_workers=workers, mp_context=ctx, initializer=cap_memory, initargs=(mem_gb,)) as ex:
        futs = {ex.submit(fn, *t): t for t in tasks}
        for f in as_completed(futs):
            t = futs[f]
            try:
                r = f.result()
            except Exception as e:                  # one failed task does not stop the others; it reruns next time
                print(f"task {t[:6]} FAILED: {type(e).__name__}: {e}", flush=True)
                nfail += 1
                continue
            if on_result:
                on_result(t, r)
    if nfail:                                       # nonzero exit, so ticket.py reports "stopped" rather than "finished"
        print(f"{nfail} of {len(tasks)} pieces failed and were not saved; rerun the same command to retry them", flush=True)
        sys.exit(3)


class Progress:
    def __init__(self, total, label):
        self.total, self.label, self.n, self.t0 = total, label, 0, time.time()

    def tick(self, msg=""):
        self.n += 1
        el = time.time() - self.t0
        eta = el / self.n * (self.total - self.n)
        print(f"[{self.label}] {self.n}/{self.total} done, {el / 3600:.2f} h elapsed, eta {eta / 3600:.2f} h  {msg}", flush=True)
