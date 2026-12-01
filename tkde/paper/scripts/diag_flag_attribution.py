"""Post hoc attribution (PLAN 2026-12-01, after tkde_r2) of every contact flag the per-window plans recorded in conf1: near-tangent in
5 nist CO2/H2 queries and tie-junction in 51 nistm CH4/H2 queries (all k = 50). For each flagged query, rebuilds window_cmp.sweep's
sub-index at the recorded G_c exactly as coded, then again without the rows whose companion curves coincide with another row's on
an initial interval (identical first-segment ratio r_j, from source records whose pure-gas tables share a first point), and also
rebuilds the global index without those rows. Read-only use of code/; writes results/analysis/flag_attribution_r2.json (refuses
to overwrite). Usage: python3 -B diag_flag_attribution.py"""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/analysis/flag_attribution_r2.json"
if OUT.exists(): sys.exit("exists")
sys.path[:0] = [str(ROOT / "code/collapse"), str(ROOT / "code/window"), str(ROOT / "code/collapse_cpp")]
import window_cmp as WC, wcore as W  # noqa: E402
from cindex_cpp import CppIndex  # noqa: E402
res = {}
for tag, src, fam, T0, key in (("nist_CO2H2_298", "nist", "CO2/H2", 298, "near_tangent"), ("nistm_CH4H2_298", "nistm", "CH4/H2", 298, "tie_junction")):
    recs = [r for r in map(json.loads, open(ROOT / f"results/window/wcmp_conf1_{tag}.jsonl")) if r["kind"] == "window" and (r.get("sweep") or {}).get(key, 0) > 0]
    curves, pairs = W.load_pool(src, fam, float(T0)); Pl = W.Pool(curves, pairs); N = Pl.N
    pa1, qa1 = Pl.PK[Pl.A, 1], Pl.QK[Pl.A, 1]; pb1, qb1 = Pl.PK[Pl.B, 1], Pl.QK[Pl.B, 1]; r = (qa1 / pa1) / (qb1 / pb1)
    vals, cnt = np.unique(r, return_counts=True); coin = np.flatnonzero(np.isin(r, vals[cnt > 1]))
    Cj = np.minimum(Pl.PIMAX[Pl.A], Pl.PIMAX[Pl.B]); U0 = np.where(Cj >= Pl.PIMAX[Pl.A], Pl.PMAX[Pl.A], Pl.inv(Pl.A, np.minimum(Cj, Pl.PIMAX[Pl.A]), iters=60))
    zmaxG = float(U0.max()) * 1.0001; cx = CppIndex(Pl, 50, 1e-7, zmaxG, 128); U, V = cx.U, cx.vU
    keep = np.setdiff1d(np.arange(N), coin); cg = CppIndex(Pl, 50, 1e-7, zmaxG, 128, rows=keep)
    out = dict(coincident_rows=coin.tolist(), flagged_queries=len(recs), global_full=dict(near_tangent=int(cx.near_tangent), tie_junction=int(cx.tie_junction)),
               global_without=dict(near_tangent=int(cg.near_tangent), tie_junction=int(cg.tie_junction)), queries=[])
    for rec in recs:
        w = rec["window"]; Q = WC.quad(w); k = rec["k"]; s = rec["sweep"]; Gc = s["Gc"]
        g = np.min(np.array([x / U + y / V for x, y in Q]), 0); sl = np.flatnonzero(g <= 1); assert len(sl) == s["shortlist"]
        full = CppIndex(Pl, k, s["zmin"], s["zmax"], Gc, rows=sl); sl2 = np.setdiff1d(sl, coin); red = CppIndex(Pl, k, s["zmin"], s["zmax"], Gc, rows=sl2)
        out["queries"].append(dict(window=w["name"], k=k, Gc=Gc, recorded=s[key], rebuilt=int(getattr(full, key)), without=int(getattr(red, key)),
                                   without_other=int(red.near_tangent if key == "tie_junction" else red.tie_junction), removed=int(len(sl) - len(sl2))))
    q = out["queries"]; out["summary"] = dict(reproduced=sum(x["rebuilt"] == x["recorded"] for x in q), zero_without=sum(x["without"] == 0 and x["without_other"] == 0 for x in q))
    res[tag] = out; print(tag, out["summary"], "global", out["global_full"], "->", out["global_without"], "coin rows", len(coin), flush=True)
OUT.write_text(json.dumps(res, indent=1))
