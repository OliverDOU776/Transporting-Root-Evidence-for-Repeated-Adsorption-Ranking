"""Matched operator timing with and without cap pruning (db B4 of tkde_r1; PLAN 2026-12-01). The frozen operator
(code/collapse_cpp/wop_cpp.window_labels_cpp, read-only import) reads its support lines from idx.R / idx.Rrank; a read-only proxy
of the global index exposes every row as a support line (rank 1), i.e. the operator cuts by all caps instead of R_k. Lemma 4.1
predicts identical labels and areas; the proxy run measures the operator time that pruning saves. Same windows and k as the
confirmatory run, operator thread CPU time median of REPS repeats each, one pinned core. Windows whose all-caps arrangement has more
than FACE_CAP faces (stored descriptive count t2_ablation.faces_all) are skipped and counted ("tractable windows").
Usage: python3 -B prune_timing.py <wcmp_conf1 stem>   -> results/window/prune_timing_conf1_<stem>.jsonl (refuses to overwrite)"""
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

REPS = 3; FACE_CAP = 200000


class AllCaps:
    """read-only view of a built index whose support-line set is every row (rank 1 <= k for all k)."""
    def __init__(self, cx):
        self.B, self.LS, self.VS, self.VSR, self.U, self.a1, self.a2 = cx.B, cx.LS, cx.VS, cx.VSR, cx.U, cx.a1, cx.a2
        U = np.asarray(cx.U, float); self.R = np.argsort(U, kind="stable"); self.Rrank = np.ones(len(U), np.int64)


stem = sys.argv[1]; src = ROOT / f"results/window/wcmp_conf1_{stem}.jsonl"; out = ROOT / f"results/window/prune_timing_conf1_{stem}.jsonl"
if out.exists(): sys.exit(f"refusing to overwrite {out}")
rows = [json.loads(l) for l in src.open()]; head = rows[0]; recs = [r for r in rows if r["kind"] == "window"]
curves, pairs = W.load_pool(head["source"], head["family"], head["T"]); Pl = W.Pool(curves, pairs)
cx = CppIndex(Pl, 50, 1e-7, float(SC.caps(Pl).max()) * 1.0001, 128); ac = AllCaps(cx)
assert len(cx.B) == head["events"]
fo = out.open("w"); fo.write(json.dumps(dict(kind="pool", stem=stem, N=Pl.N, reps=REPS, face_cap=FACE_CAP,
                                             affinity=sorted(os.sched_getaffinity(0)), loadavg=os.getloadavg())) + "\n")
for r in recs:
    w, k = r["window"], r["k"]; Q = WC.quad(w); fa = r.get("t2_ablation", {}).get("faces_all")
    if fa is not None and fa > FACE_CAP:
        fo.write(json.dumps(dict(kind="window", window=w["name"], k=k, skipped=True, faces_all_desc=fa)) + "\n"); continue
    res = dict(kind="window", window=w["name"], k=k, skipped=False, faces_all_desc=fa)
    for name, idx in (("rk", cx), ("all", ac)):
        ts = []
        for _ in range(REPS):
            lab, _, st = window_labels_cpp(idx, Q, k, want_area=True); ts.append(st["us_core"] * 1e-6)
        aQ = st["area_Q"][1]
        res[name] = dict(seconds=float(np.median(ts)), lines=st["lines"], faces=st["faces"], labels=sorted(map(list, lab), key=str),
                         areas={str(list(l)): st["area"][l][1] / aQ for l in lab})
    a, b = res["rk"], res["all"]
    res["equal_labels"] = a["labels"] == b["labels"]
    res["max_area_diff"] = max([abs(a["areas"].get(x, 0) - b["areas"].get(x, 0)) for x in set(a["areas"]) | set(b["areas"])] or [0.0])
    for d in (a, b): d.pop("labels"); d.pop("areas")
    fo.write(json.dumps(res) + "\n"); fo.flush()
fo.close(); print("done", stem, flush=True)
