"""Small fixed work units ("tickets") for people who can give a few CPU-hours at a time.

Every job is cut into numbered tickets of a few CPU-hours.  A coordinator hands out ticket IDs (a shared spreadsheet is
enough); whoever takes one runs it, and sends back the output.  Tickets never overlap, a rerun of the same ticket resumes
where it stopped, and the outputs of all tickets merge with the job's own `merge` command.

    python runkit/ticket.py list [--job esc5|esc7|csum|win] [--markdown]
    python runkit/ticket.py run esc5-017 [--workers 4]
    python runkit/ticket.py show esc5-017               # the command a ticket runs, without running it
"""
import argparse
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _common as C  # noqa: E402

PY = sys.executable
KIT = C.KIT


def escape_tickets(pstr, first, last, per=2):
    tag = "esc5" if pstr == "5e-4" else "esc7"
    out = []
    for n, a in enumerate(range(first, last + 1, per)):
        b = min(a + per - 1, last)
        out.append(dict(id=f"{tag}-{n:03d}", job=f"escape p={pstr}", what=f"slices {a}-{b}, both bases ({2 * (b - a + 1)} runs)",
                        cpu_h=0.9 * 2 * (b - a + 1), mem_gb=0.7, max_workers=2 * (b - a + 1),
                        cmd=[PY, f"{KIT}/escape.py", "run", "--p", pstr, "--slices", f"{a}-{b}"],
                        returns="runkit/out/escape/<run name>/ (the t*.npz and t*.json files)"))
    return out


def csum_tickets(per=2):
    import csum as CS
    T = CS.all_chunks([15], False)
    groups = {}
    for j, t in enumerate(T):                           # one basis per ticket: one D = 15 model to build, not two
        groups.setdefault((t[1], t[3]), []).append(j)
    out = []
    for (b, p), js in groups.items():
        for k in range(0, len(js), per):
            idx = js[k:k + per]
            out.append(dict(id=f"csum-{len(out):02d}", job="CSUM D=15", what=f"basis {b}, p={p:g}, seeds {[T[j][4] for j in idx]}",
                            cpu_h=4.0 * len(idx) + 0.9, mem_gb=5.0, max_workers=len(idx),
                            cmd=[PY, f"{KIT}/csum.py", "run", "--chunks", ",".join(map(str, idx))],
                            returns="runkit/out/csum/csum_D15.jsonl"))
    return out


def window_tickets():
    import window as W
    T = W.all_chunks([11, 13], [9])
    out = []
    for j, t in enumerate(T):
        kind, D, b, p, seed, n = t
        out.append(dict(id=f"win-{j:02d}", job="window look-ahead", what=f"{kind} D={D} basis {b} p={p:g} seed {seed} ({n} shots)",
                        cpu_h=None, mem_gb=1.0, max_workers=1,
                        cmd=[PY, f"{KIT}/window.py", "run", "--chunks", str(j)],
                        returns="runkit/out/window/window.jsonl"))
    return out


def all_tickets():
    return {"esc5": escape_tickets("5e-4", 30, 201), "esc7": escape_tickets("7e-4", 0, 201),
            "csum": csum_tickets(), "win": window_tickets()}


def find(tid):
    for ts in all_tickets().values():
        for t in ts:
            if t["id"] == tid:
                return t
    sys.exit(f"no ticket {tid}; see `python runkit/ticket.py list`")


def cmd_list(args):
    A = all_tickets()
    jobs = [args.job] if args.job else list(A)
    if args.markdown:
        print("| ticket | job | what | CPU-h (est.) | taken by | returned |\n|---|---|---|---|---|---|")
    for j in jobs:
        ts = A[j]
        tot = sum(t["cpu_h"] or 0 for t in ts)
        if not args.markdown:
            print(f"\n{j}: {len(ts)} tickets" + (f", ~{tot:.0f} CPU-h in all" if tot else ", cost not measured yet"))
        for t in ts:
            c = f"{t['cpu_h']:.1f}" if t["cpu_h"] else "?"
            if args.markdown:
                print(f"| {t['id']} | {t['job']} | {t['what']} | {c} | | |")
            else:
                print(f"  {t['id']}  {t['what']:58s} ~{c} CPU-h, {t['mem_gb']} GB/worker")


def cmd_show(args):
    t = find(args.id)
    print(" ".join(t["cmd"]))
    print("returns:", t["returns"])


def cmd_run(args):
    t = find(args.id)
    w = min(args.workers, t["max_workers"])
    cmd = t["cmd"] + ["--workers", str(w)] + (["--pause-below-gb", str(args.pause_below_gb)] if args.pause_below_gb else [])
    if args.mem_gb:
        cmd += ["--mem-gb", str(args.mem_gb)]
    print(f"ticket {t['id']}: {t['job']}, {t['what']}; ~{t['cpu_h'] or '?'} CPU-h on {w} worker(s)", flush=True)
    print("running:", " ".join(cmd), flush=True)
    rc = subprocess.call(cmd)
    if rc == 0:
        print(f"\nticket {t['id']} finished. Send back: {t['returns']}")
    else:
        print(f"\nticket {t['id']} stopped (exit {rc}); rerun the same command to continue")
    sys.exit(rc)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["list", "run", "show"])
    ap.add_argument("id", nargs="?")
    ap.add_argument("--job", choices=["esc5", "esc7", "csum", "win"])
    ap.add_argument("--markdown", action="store_true", help="list as a table to paste into a sign-up sheet")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--pause-below-gb", type=float, default=0)
    ap.add_argument("--mem-gb", type=float, default=0,
                    help="address-space cap per worker in GB (default: the job's own, 4); CSUM D = 15 chunks need more than 4")
    args = ap.parse_args()
    if args.cmd != "list" and not args.id:
        ap.error("give a ticket id, e.g. esc5-017")
    dict(list=cmd_list, run=cmd_run, show=cmd_show)[args.cmd](args)


if __name__ == "__main__":
    main()
