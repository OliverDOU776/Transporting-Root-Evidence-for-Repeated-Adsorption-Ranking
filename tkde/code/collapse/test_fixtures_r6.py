"""Fixtures from discussion round 6 (GPT r6 Q1) for the window operator v4 (exact areas, resolution flags).
F1 narrow-window tolerance (GPT r6 T3): one row v = z, U = 2 (Henry tables), k = 1, window y in [0.4, 0.6], P in
   [2(1-d), 2(1+d)]. The support line P = 2 halves the window. Expected: d >= 2e-12 -> labels {(0,), UNDERFILL()} each with half
   the area and closure 0; d = 5e-13 (inside the eps = 1e-12 band) -> the operator must FLAG it (ambiguous >= 1 and an area
   closure gap), never return a silently incomplete answer.
F2 one-sided vertex limits (GPT r6 T3): rows v1 = 2z, U1 = 1 and v2 = z, U2 = 4, k = 1; the vertex f = (1/2, 1) lies on row 1's
   support line; windows around it. Truth: exact engine on a 257^2 lattice; every lattice label must be an operator label, every
   operator label must hold at its witness, and the areas must close.
F3 two-row duplicates and tied caps: F2 plus a bitwise duplicate of row 1 (same tables), k = 1, 2.
Output: results/window/fixtures_r6.json"""
import json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
sys.path[:0] = [str(HERE), str(HERE.parent / "window"), str(HERE.parent / "collapse_cpp")]
import wcore as W  # noqa: E402
from cindex_cpp import CppIndex  # noqa: E402
import wop_cpp  # noqa: E402
from window_run import labels_from_scores  # noqa: E402


def quad(P0, P1, y0, y1):
    return [(P0 * y0, P0 * (1 - y0)), (P0 * y1, P0 * (1 - y1)), (P1 * y1, P1 * (1 - y1)), (P1 * y0, P1 * (1 - y0))]


def check(cur, pr, K, k, win, n=257):
    Pl = W.Pool(cur, np.array(pr, np.int64)); cx = CppIndex(Pl, K, 1e-7, 100.0, 8); e = W.engine(Pl)
    lab, wit, st = wop_cpp.window_labels_cpp(cx, quad(*win), k, want_area=True); aQ = st["area_Q"][1]
    P0, P1, y0, y1 = win
    LP, Y = np.meshgrid(np.linspace(np.log(P0), np.log(P1), n), np.linspace(y0, y1, n), indexing="ij")
    S, _ = e.batch_scores(np.exp(LP.ravel()), Y.ravel(), warm=0); lat = set(labels_from_scores(S, Pl.N, k))
    WP = np.array([wit[l][0] + wit[l][1] for l in lab]); WY = np.array([wit[l][0] for l in lab]) / WP
    Sw, _ = e.batch_scores(WP, WY, warm=0); wl = labels_from_scores(Sw, Pl.N, k); e.close()
    return dict(window=win, k=k, labels=sorted(map(str, lab)), lattice_missing=sorted(map(str, lat - lab)),
                witness_fail=int(sum(a != b for a, b in zip(wl, lab))), closure=float(sum(v[1] for v in st["area"].values()) / aQ - 1.0),
                ambiguous=int(st["extra"]["ambiguous"]), ambiguous_area=float(st["extra"]["ambiguous_area"] / aQ),
                area={str(l): st["area"][l][1] / aQ for l in lab})


if __name__ == "__main__":
    out = dict(lib_has_extra=bool(getattr(wop_cpp, "HAS_EXTRA", False)), F1=[], F2=[], F3=[]); fails = []
    one = [dict(p=[2.0], q=[2.0]), dict(p=[2.0], q=[2.0])]
    for d in (5e-13, 2e-12, 1e-9, 1e-3):
        r = check(one, [[0, 1]], 1, 1, (2 * (1 - d), 2 * (1 + d), 0.4, 0.6), n=65); r["d"] = d; out["F1"].append(r)
        flagged = r["ambiguous"] > 0 and abs(r["closure"]) > 1e-9
        clean = r["ambiguous"] == 0 and abs(r["closure"]) < 1e-9 and r["labels"] == sorted(["(0,)", "('UNDERFILL',)"])
        if not (flagged or clean): fails.append(("F1", d))
        r["status"] = "flagged" if flagged else ("exact" if clean else "FAIL")
    two = [dict(p=[1.0], q=[2.0]), dict(p=[2.0], q=[2.0]), dict(p=[4.0], q=[4.0]), dict(p=[4.0], q=[4.0])]  # v1 = 2z (U 1), v2 = z (U 4)
    wins = [(1.4, 1.6, 0.30, 0.37), (1.0, 2.5, 0.2, 0.5), (1.49, 1.51, 0.33, 0.34)]
    for win in wins:
        r = check(two, [[0, 1], [2, 3]], 2, 1, win); out["F2"].append(r)
        if r["lattice_missing"] or r["witness_fail"] or abs(r["closure"]) > 1e-9 or r["ambiguous"]: fails.append(("F2", win))
    dup = two + [dict(p=[1.0], q=[2.0]), dict(p=[2.0], q=[2.0])]
    for win in wins:
        for k in (1, 2):
            r = check(dup, [[0, 1], [2, 3], [4, 5]], 3, k, win); out["F3"].append(r)
            if r["lattice_missing"] or r["witness_fail"] or abs(r["closure"]) > 1e-9 or r["ambiguous"]: fails.append(("F3", win, k))
    out["fails"] = [str(f) for f in fails]
    (ROOT / "results/window/fixtures_r6.json").write_text(json.dumps(out, indent=1))
    for key in ("F1", "F2", "F3"):
        for r in out[key]: print(key, r.get("d", ""), r["window"], "k", r["k"], r["labels"], "miss", r["lattice_missing"], "wf", r["witness_fail"], "closure %.1e" % r["closure"], "amb", r["ambiguous"], r.get("status", ""))
    print("FAILS", fails)
