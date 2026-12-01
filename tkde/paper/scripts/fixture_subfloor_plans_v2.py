"""Both execution plans on the sub-floor split-piece fixture (post hoc after the tkde_r2 cold reviews, PLAN 2026-12-01: four referees
asked whether the global-index operator and the per-window plan return different labels on this input). Rows and window as in
fixture_subfloor.py (functions copied verbatim below, not imported). The per-window plan is code/collapse/window_cmp.sweep at the main-text setting
(fixed G_c = 32), read only. Writes results/analysis/fixture_subfloor_plans_v2.json (refuses to overwrite); v2 adds each plan's discarded share D, closure gap g and status counters.
Usage: python3 -B fixture_subfloor_plans.py"""
import json, math, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/analysis/fixture_subfloor_plans_v2.json"
if OUT.exists(): sys.exit(f"refusing to overwrite {OUT}")
sys.path[:0] = [str(ROOT / "code/collapse"), str(ROOT / "code/window"), str(ROOT / "code/collapse_cpp")]
import window_cmp as WC  # noqa: E402
import wcore as W  # noqa: E402
from cindex_cpp import CppIndex  # noqa: E402
from wop_cpp import window_labels_cpp  # noqa: E402


class FX:  # verbatim copies of fixture_subfloor.EPS, table, pool (importing that script would re-run it and rewrite its outputs)
    EPS = math.sqrt(4 * 1.5e-12)

    @staticmethod
    def table(K, pmax): return dict(p=[1.0, float(pmax)], q=[float(K), float(K * pmax)])

    @staticmethod
    def pool(rows):
        curves, pairs = [], []
        for r, U in rows:
            curves += [FX.table(1.0, U), FX.table(r, 1e4)]; pairs.append((len(curves) - 2, len(curves) - 1))
        return W.Pool(curves, np.array(pairs, np.int64))

Q = [(0.5, 0.5), (1.5, 0.5), (1.5, 1.5), (0.5, 1.5)]
w = dict(P0=1.0, y0=0.5)  # min_Q f_1 = P0 * y0 = 0.5, as the plan's lower sentinel expects
out = {}
for name, rows, names in (("split", [(1, 2.0), (2, 2.5 + FX.EPS), (3, 100.0), (5, 2.5 + FX.EPS / math.sqrt(2))], "ABCE"),
                          ("noE", [(1, 2.0), (2, 2.5 + FX.EPS), (3, 100.0)], "ABC")):
    Pl = FX.pool(rows); U = np.array([u for _, u in rows])
    cx = CppIndex(Pl, 50, 1e-7, float(U.max()) * 1.0001, 128)
    lab_g, _, st = window_labels_cpp(cx, Q, 1, want_area=True)
    aQl = st["area_Q"][1]; ex = st["extra"]
    glob_labels = sorted("+".join(names[i] for i in l) for l in lab_g)
    D_g = (ex["dropped_area"] + ex["tiny_area"]) / aQl
    g_g = sum(st["area"][l][1] / aQl for l in lab_g) + D_g - 1
    glob_status = dict(below=st["below_zmin"], beyond=st["beyond"], ambiguous=ex["ambiguous"], unresolved=int(cx.unresolved),
                       near_tangent=int(cx.near_tangent), K=50, k=1, h=min(len(rows), 51))
    e = W.engine(Pl)
    lab_s, t, inf = WC.sweep(Pl, cx, e, w, Q, 1, 32)
    e.close()
    # the plan's own sub-index and operator call, exactly as in window_cmp.sweep (lines 193-201), to read its diagnostics
    Uc, Vc = cx.U, cx.vU; gsup = np.min(np.array([x / Uc + y / Vc for x, y in Q]), 0); sl = np.flatnonzero(gsup <= 1)
    sub = CppIndex(Pl, 1, inf["zmin"], inf["zmax"], 32, rows=sl)
    lab_l, _, st_l = window_labels_cpp(sub, Q, 1, assume_filled=bool(np.isfinite(inf["T"])), want_area=True)
    aQl_l = st_l["area_Q"][1]; ex_l = st_l["extra"]; D_l = (ex_l["dropped_area"] + ex_l["tiny_area"]) / aQl_l
    g_l = sum(st_l["area"][l][1] / aQl_l for l in lab_l) + D_l - 1
    loc_status = dict(below=st_l["below_zmin"], beyond=st_l["beyond"], ambiguous=ex_l["ambiguous"], unresolved=int(sub.unresolved),
                      near_tangent=int(sub.near_tangent), depth=1, h=min(len(sl), 2), labels=sorted("+".join(names[sl[i]] for i in l) for l in lab_l))
    sweep_labels = sorted("+".join(names[i] for i in l) for l in lab_s)
    out[name] = dict(global_labels=glob_labels, global_D_ly=D_g, global_gap=g_g, global_status=glob_status, local_D_ly=D_l, local_gap=g_l, local_status=loc_status, global_events=len(cx.B), global_dropped=st["dropped"],
                     sweep_labels=sweep_labels, sweep_shortlist=inf["shortlist"], sweep_T=inf["T"], sweep_events=inf["events"],
                     sweep_unresolved=inf["unresolved"], sweep_near_tangent=inf["near_tangent"],
                     shortlisted_rows="".join(names[i] for i in range(len(rows)) if
                                              min(x / U[i] + y / float(cx.vU[i]) for x, y in Q) <= 1))
OUT.write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
