"""Post hoc fixture (PLAN 2026-12-01, after tkde_r2: referees asked to trace the centred-square silent-tie example of Section S1 through
the prototype). Two rows at k = 1 with caps 2: row 1 (smaller identifier) has a four-knot adsorbing-gas table and a linear (q = p)
weak-gas table, so v_1(z) = Pi_a(z); row 2 has identical linear tables, so v_2(z) = z in closed form. The knot value x of row 1 is
tuned by bisection so that Pi_a(1) - 1 = delta (delta = 0: v_1 touches v_2 from below at z = 1 to binary64 rounding; delta = +1e-9:
two nearby crossings; delta = -1e-9: no contact). Runs the frozen global index (K = 50, G_c = 128), its operator on
Q = [0.45, 0.55]^2, the per-window plan (G_c = 32), and the equilibrium re-solve at every returned witness. Read-only use of code/;
writes results/analysis/fixture_contact.json (refuses to overwrite). Usage: python3 -B fixture_contact.py"""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/analysis/fixture_contact.json"
if OUT.exists(): sys.exit("exists")
sys.path[:0] = [str(ROOT / "code/collapse"), str(ROOT / "code/window"), str(ROOT / "code/collapse_cpp")]
import window_cmp as WC, wcore as W  # noqa: E402
from cindex_cpp import CppIndex  # noqa: E402
from wop_cpp import window_labels_cpp  # noqa: E402
LIN = dict(p=[1.0, 2.0], q=[1.0, 2.0])
def pool(x):
    a = dict(p=[0.25, 0.75, 1.0, 2.0], q=[0.2, float(x), 1.0, 1.8])
    return W.Pool([a, LIN, LIN, LIN], np.array([(0, 1), (2, 3)], np.int64))
def pi1(x): return float(pool(x).fpi(np.array([0]), np.array([1.0]))[0])
Q = [(0.45, 0.45), (0.55, 0.45), (0.55, 0.55), (0.45, 0.55)]; w = dict(P0=1.0, y0=0.45)  # P0 * y0 = min_Q f_1 (plan's lower sentinel)
out = {}
for name, delta in (("contact", 0.0), ("cross", 1e-9), ("apart", -1e-9)):
    lo, hi = 0.75, 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if pi1(mid) - 1.0 < delta: lo = mid
        else: hi = mid
    x = hi; Pl = pool(x); zz = np.linspace(0.3, 1.9, 2001)
    gap = Pl.fpi(np.zeros(len(zz), np.int64), zz) - zz  # v_1(z) - v_2(z)
    cx = CppIndex(Pl, 50, 1e-7, 2.0 * 1.0001, 128); e = W.engine(Pl)
    lab, wit, st = window_labels_cpp(cx, Q, 1, want_area=True); aQ = st["area_Q"][1]
    labs = [list(map(int, l)) if l[0] != "UNDERFILL" else ["UNDERFILL"] + list(map(int, l[1:])) for l in lab]
    WP = np.array([wit[l][0] + wit[l][1] for l in lab]); WY = np.array([wit[l][0] for l in lab]) / WP
    Sw, _ = e.batch_scores(WP, WY, warm=0); wl = WC.labels_from_scores(Sw, Pl.N, 1)
    ex = st["extra"]; D = (ex["dropped_area"] + ex["tiny_area"]) / aQ
    sl, t, inf = WC.sweep(Pl, cx, e, w, Q, 1, 32); e.close()
    out[name] = dict(delta_target=delta, x=x, pi_a_1_minus_1=pi1(x) - 1.0, max_gap=float(gap.max()), argmax_gap=float(zz[gap.argmax()]),
                     events=[float(b) for b in cx.B], near_tangent=int(cx.near_tangent), tie_junction=int(cx.tie_junction), unresolved=int(cx.unresolved),
                     labels=labs, witnesses=[[float(wit[l][0]), float(wit[l][1])] for l in lab], resolve_labels=[list(map(int, v)) if not isinstance(v, str) else v for v in wl],
                     witness_fail=int(sum(a != b for a, b in zip(wl, lab))), shares_ly=[float(st["area"][l][1] / aQ) for l in lab], D_ly=D, dropped=st["dropped"],
                     below=st["below_zmin"], beyond=st["beyond"], ambiguous=ex["ambiguous"],
                     plan_labels=sorted(map(list, sl)), plan_events=inf["events"], plan_near_tangent=inf["near_tangent"], plan_tie_junction=inf["tie_junction"])
    print(name, json.dumps(out[name])[:900], flush=True)
OUT.write_text(json.dumps(out, indent=1))
