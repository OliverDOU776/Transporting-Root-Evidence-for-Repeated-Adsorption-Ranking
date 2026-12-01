"""Per-plan status record for the per-window plan (post hoc after tkde_r3, PLAN 2026-12-01): the confirmatory sweep() record keeps
only its contact/unresolved counters, not its own coverage, ambiguous count, closure gap g or piece-floor share D(Q). For every
confirmatory window record (results/window/wcmp_conf1_*.jsonl) this re-runs window_cmp.sweep's body verbatim (copied below; code/
is imported read only) at the RECORDED G_c and records the operator status of the per-window sub-index: below_zmin, beyond,
ambiguous, closure gap g, D(Q) = dropped + tiny share, unresolved, swap_guard, near_tangent, tie_junction, and whether its labels
equal the recorded global labels (count) and the recorded sweep.equal. Writes results/analysis/plan_status_r3.jsonl + summary json
(refuse to overwrite). Usage: python3 -B diag_plan_status.py"""
import json, sys, time, glob
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/analysis/plan_status_r3.jsonl"; SUM = ROOT / "results/analysis/plan_status_r3_summary.json"
if OUT.exists() or SUM.exists(): sys.exit("refusing to overwrite")
sys.path[:0] = [str(ROOT / "code/collapse"), str(ROOT / "code/window"), str(ROOT / "code/collapse_cpp")]
import window_cmp as WC  # noqa: E402
import wcore as W  # noqa: E402
from cindex_cpp import CppIndex  # noqa: E402
from wop_cpp import window_labels_cpp, release as wop_release  # noqa: E402


def sweep_status(Pl, cx, e, w, Q, k, Gc):  # body of window_cmp.sweep (verbatim logic), returning the operator status too
    U, V = cx.U, cx.vU
    g = np.min(np.array([x / U + y / V for x, y in Q]), 0); sl = np.flatnonzero(g <= 1)
    if len(sl) == 0: return {("UNDERFILL",)}, dict(shortlist=0)
    fh1, fh2 = max(x for x, _ in Q), max(y for _, y in Q); Ph = fh1 + fh2
    S, _ = e.batch_scores(np.array([Ph]), np.array([fh1 / Ph]), warm=0); s = S[:, 0]; fin = np.isfinite(s)
    Z = np.sort(fh1 + fh2 / s[fin]); T = Z[k - 1] * (1 + 1e-9) if len(Z) >= k else np.inf
    zmax = min(float(U[sl].max()) * 1.0001, T); zmin = w["P0"] * w["y0"] * (1 - 1e-12)
    sub = CppIndex(Pl, k, zmin, zmax, Gc, rows=sl); lab, _, st = window_labels_cpp(sub, Q, k, assume_filled=np.isfinite(T), want_area=True)
    wop_release(sub)
    out = set()
    for l in lab:
        out.add(("UNDERFILL",) + tuple(sorted(sl[list(l[1:])].tolist())) if l and l[0] == "UNDERFILL" else tuple(sorted(sl[list(l)].tolist())))
    AR = st["area"]; aQ = st["area_Q"][1]; arr = np.array([AR[l][1] for l in lab]) / aQ
    ex = {x: float(v) / (aQ if x.endswith("area") else 1.0) for x, v in st["extra"].items()}
    info = dict(shortlist=int(len(sl)), T=float(T), below_zmin=int(st["below_zmin"]), beyond=int(st["beyond"]),
                closure=float(arr.sum() - 1.0), D=float(ex.get("dropped_area", 0.0) + ex.get("tiny_area", 0.0)),
                g=float(arr.sum() - 1.0 + ex.get("dropped_area", 0.0) + ex.get("tiny_area", 0.0)),
                ambiguous=float(ex.get("ambiguous", 0.0)), near_tangent=int(sub.near_tangent), unresolved=int(sub.unresolved),
                swap_guard=int(sub.swap_guard or 0), tie_junction=int(sub.tie_junction or 0))
    sub._keep = None
    return out, info


fo = OUT.open("x"); summ = {}
for f in sorted(glob.glob(str(ROOT / "results/window/wcmp_conf1_*.jsonl"))):
    head = None; recs = []
    for line in open(f):
        r = json.loads(line)
        if r.get("kind") == "pool": head = r
        elif r.get("kind") == "window": recs.append(r)
    curves, pairs = W.load_pool(head["source"], head["family"], head["T"]); Pl = W.Pool(curves, pairs)
    Cj = np.minimum(Pl.PIMAX[Pl.A], Pl.PIMAX[Pl.B]); U0 = np.where(Cj >= Pl.PIMAX[Pl.A], Pl.PMAX[Pl.A], Pl.inv(Pl.A, np.minimum(Cj, Pl.PIMAX[Pl.A]), iters=60))
    cx = CppIndex(Pl, 50, 1e-7, float(U0.max()) * 1.0001, 128); e = W.engine(Pl)
    assert len(cx.B) == head["events"], ("global build differs from the confirmatory record", len(cx.B), head["events"])
    s = dict(queries=0, label_count_equal=0, nt_match=0, tj_match=0, resolved_old=0, resolved_contact=0, maxD=0.0, maxg=0.0,
             below=0, beyond=0, ambiguous=0, unresolved=0, nt=0, tj=0)
    t0 = time.time()
    for r in recs:
        w = r["window"]; k = r["k"]; Q = WC.quad(w); Gc = r["sweep"]["Gc"]
        lab, info = sweep_status(Pl, cx, e, w, Q, k, Gc)
        rec = dict(pool=Path(f).name, window=w["name"], k=k, Gc=Gc, n_labels=len(lab), exact_labels=r["exact"]["labels"],
                   sweep_equal_recorded=r["sweep"]["equal"], **info)
        fo.write(json.dumps(rec) + "\n")
        s["queries"] += 1; s["label_count_equal"] += len(lab) == r["exact"]["labels"]
        s["nt_match"] += info.get("near_tangent", 0) == r["sweep"].get("near_tangent", 0)
        s["tj_match"] += info.get("tie_junction", 0) == (r["sweep"].get("tie_junction") or 0)
        if info.get("shortlist", 0) == 0: continue
        old = info["below_zmin"] == 0 and info["beyond"] == 0 and info["ambiguous"] == 0 and info["unresolved"] == 0 and info["swap_guard"] == 0 and abs(info["g"]) <= 1e-12
        s["resolved_old"] += old; s["resolved_contact"] += old and info["near_tangent"] == 0 and info["tie_junction"] == 0
        s["maxD"] = max(s["maxD"], info["D"]); s["maxg"] = max(s["maxg"], abs(info["g"]))
        for a, b in (("below", "below_zmin"), ("beyond", "beyond"), ("ambiguous", "ambiguous"), ("unresolved", "unresolved"), ("nt", "near_tangent"), ("tj", "tie_junction")):
            s[a] += info[b] > 0
    e.close(); s["seconds"] = time.time() - t0; summ[Path(f).name] = s; print(Path(f).name, s, flush=True)
fo.close(); SUM.write_text(json.dumps(summ, indent=1))
print("DONE")
