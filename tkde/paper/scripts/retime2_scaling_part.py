"""Part runner for the post hoc re-timing v2 of the scaling suite (PLAN 2026-12-01). retime2_sweep.py runs every (N, window, k)
sequentially on one core; at N = 10^6 on the cDFT-derived family one window takes about 7 minutes, so the remaining jobs of one N
are split across cores. Identical measurement to retime2_sweep.measure (copied verbatim below), same synthetic pool
SC.synth(curves, pairs, N, seed + N), same index parameters and window design (grid:4242:1, k in 1, 10, 50, in the same order);
job j = 3 * window_index + k_index. Writes results/window/retime2_scaling_part_<tag>_N<N>_<j0>-<j1>.jsonl (refuses to
overwrite); merge with retime2_merge_parts.py.
Usage: python3 -B retime2_scaling_part.py <src> <fam> <T> <seed> <N> <j0> <j1>"""
import json, sys, os
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "code/collapse"), str(ROOT / "code/window"), str(ROOT / "code/collapse_cpp")]
import window_cmp as WC  # noqa: E402
import scaling as SC  # noqa: E402
import wcore as W  # noqa: E402
from cindex_cpp import CppIndex  # noqa: E402
from wop_cpp import window_labels_cpp  # noqa: E402

REPS = 3; GCS = (8, 32, 128)


def measure(Pl, cx, e, w, k):
    Q = WC.quad(w); ops = []
    for _ in range(REPS):
        lab, _, st = window_labels_cpp(cx, Q, k, want_area=True); ops.append(st["us_core"] * 1e-6)
    res = dict(op=ops, labels=len(lab))
    for Gc in GCS:
        reps = []
        for _ in range(REPS):
            sl, t, inf = WC.sweep(Pl, cx, e, w, Q, k, Gc)
            pre = inf.get("pre", t); bld = inf.get("build", 0.0)
            reps.append(dict(total=t, pre=pre, build=bld, op=t - pre - bld, equal=sl == lab, unresolved=inf.get("unresolved", 0),
                             swap_guard=inf.get("swap_guard")))
        res[f"Gc{Gc}"] = reps
    return res


src, fam, T, seed, N, j0, j1 = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
tag = f"{src}_{fam.replace('/', '')}_s{seed}"
out = ROOT / f"results/window/retime2_scaling_part_{tag}_N{N}_{j0}-{j1}.jsonl"
if out.exists(): sys.exit(f"refusing to overwrite {out}")
b = [r for r in map(json.loads, (ROOT / f"results/window/scaling_{tag}.jsonl").open()) if r["kind"] == "build" and r["N"] == N][0]
curves, pairs = W.load_pool(src, fam, T); wins = WC.design("grid:4242:1")
jobs = [(w, k) for w in wins for k in (1, 10, 50)][j0:j1]
c, p = SC.synth(curves, pairs, N, seed + N); Pl = W.Pool(c, p)
cx = CppIndex(Pl, 50, 1e-7, float(SC.caps(Pl).max()) * 1.0001, 128)
assert len(cx.B) == b["events"] and len(cx.R) == b["caps"], f"N={N}: index differs from the scaling run"
fo = out.open("w")
fo.write(json.dumps(dict(kind="part", N=N, j0=j0, j1=j1, build=cx.build_seconds, events=len(cx.B), reps=REPS,
                         affinity=sorted(os.sched_getaffinity(0)), loadavg=os.getloadavg())) + "\n"); fo.flush()
e = W.engine(Pl)
for w, k in jobs:
    fo.write(json.dumps(dict(kind="window", N=N, window=w["name"], k=k, **measure(Pl, cx, e, w, k))) + "\n"); fo.flush()
e.close(); fo.close(); print("done", tag, N, j0, j1, flush=True)
