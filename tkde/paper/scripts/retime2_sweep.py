"""Post hoc re-timing v2 (PLAN 2026-12-01, after the tkde_r1 reviews; supersedes retime_sweep_gc.py, whose pre-step time came from
the first repeat while the total was a median of repeats). For every (window, k) of a stored run, in ONE session on one pinned
core: the global window operator (REPS repeats, thread CPU, operator core time as in the original runs) and the index-free
per-window plan at each coarse-cell count G_c in {8, 32, 128} (REPS repeats each). Every repeat stores its components
(pre = support filter + upper-corner exact solve + sort; build = sub-index build; op = sub-index operator), so any convention
(shortlist step included or excluded; fixed G_c or best of three) is a median of per-repeat sums. Labels must equal the
operator's for every G_c. Imports code/ read-only (window_cmp.sweep and scaling.synth/caps, the functions the original runs used).
Usage:
  python3 -B retime2_sweep.py conf1 <stem>                 (reads results/window/wcmp_conf1_<stem>.jsonl)
  python3 -B retime2_sweep.py scaling <src> <fam> <T> <seed> (reads results/window/scaling_<src>_<fam>_s<seed>.jsonl)
Writes results/window/retime2_<...>.jsonl (new files; refuses to overwrite)."""
import json, sys, os
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "code/collapse"), str(ROOT / "code/window"), str(ROOT / "code/collapse_cpp")]
import window_cmp as WC  # noqa: E402  (its run is under __main__)
import scaling as SC  # noqa: E402  (its run is under __main__)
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


mode = sys.argv[1]
if mode == "conf1":
    stem = sys.argv[2]; src_file = ROOT / f"results/window/wcmp_conf1_{stem}.jsonl"; out = ROOT / f"results/window/retime2_conf1_{stem}.jsonl"
    if out.exists(): sys.exit(f"refusing to overwrite {out}")
    rows = [json.loads(l) for l in src_file.open()]; head = rows[0]; recs = [r for r in rows if r["kind"] == "window"]
    curves, pairs = W.load_pool(head["source"], head["family"], head["T"]); Pl = W.Pool(curves, pairs)
    cx = CppIndex(Pl, 50, 1e-7, float(SC.caps(Pl).max()) * 1.0001, 128); e = W.engine(Pl)
    assert Pl.N == head["N"] and len(cx.B) == head["events"], "pool or index differs from the confirmatory run"
    fo = out.open("w")
    fo.write(json.dumps(dict(kind="pool", stem=stem, N=Pl.N, reps=REPS, build=cx.build_seconds, affinity=sorted(os.sched_getaffinity(0)),
                             loadavg=os.getloadavg())) + "\n")
    for r in recs:
        fo.write(json.dumps(dict(kind="window", window=r["window"]["name"], k=r["k"], **measure(Pl, cx, e, r["window"], r["k"]))) + "\n"); fo.flush()
    fo.close(); print("done", stem, len(recs), flush=True)
elif mode == "scaling":
    src, fam, T, seed = sys.argv[2], sys.argv[3], float(sys.argv[4]), int(sys.argv[5])
    tag = f"{src}_{fam.replace('/', '')}_s{seed}"; src_file = ROOT / f"results/window/scaling_{tag}.jsonl"
    out = ROOT / f"results/window/retime2_scaling_{tag}.jsonl"
    if out.exists(): sys.exit(f"refusing to overwrite {out}")
    rows = [json.loads(l) for l in src_file.open()]; builds = [r for r in rows if r["kind"] == "build"]
    curves, pairs = W.load_pool(src, fam, T); wins = WC.design("grid:4242:1"); fo = out.open("w")
    for b in builds:
        N = b["N"]; c, p = SC.synth(curves, pairs, N, seed + N); Pl = W.Pool(c, p)
        cx = CppIndex(Pl, 50, 1e-7, float(SC.caps(Pl).max()) * 1.0001, 128)
        assert len(cx.B) == b["events"] and len(cx.R) == b["caps"], f"N={N}: index differs from the scaling run"
        fo.write(json.dumps(dict(kind="build", N=N, build=cx.build_seconds, events=len(cx.B), reps=REPS,
                                 affinity=sorted(os.sched_getaffinity(0)), loadavg=os.getloadavg())) + "\n"); fo.flush()
        e = W.engine(Pl)
        for w in wins:
            for k in (1, 10, 50):
                fo.write(json.dumps(dict(kind="window", N=N, window=w["name"], k=k, **measure(Pl, cx, e, w, k))) + "\n"); fo.flush()
        e.close(); print("N", N, "done", flush=True)
    fo.close(); print("done", tag, flush=True)
else:
    sys.exit("mode must be conf1 or scaling")
