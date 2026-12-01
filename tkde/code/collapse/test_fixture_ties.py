"""Fixture T (2026-11-27): exact ties on the joint Henry prefix, as in digitized NIST tables whose two isotherms share their
first point (NIST CH4/H2 298 rows 9-11; CO2/CH4 rows 41, 42, 251). Rows (PWL tables; first knot p = 0.14):
  ID 0: v = 2 z on the prefix (a slope 2x b), better;   ID 1, 2, 4: a and b share the first point (v = z on the prefix), with
  different tails beyond it;   ID 3: v = z / 2 on the prefix, worse.
On feeds whose roots lie on the prefix (P < 0.14) rows 1, 2, 4 tie exactly and the top-k must follow ID order; beyond the
prefix their tails decide. Windows: inside the prefix, and straddling its end. Check against the exact engine on a 65 x 65
lattice (every engine top-k set must be a label) and at every witness; also records whether the build terminates.
Variant "staggered" (2026-11-27, the NIST CH4/H2 shape): rows 1, 2, 4 each share their own first point between a and b, at
p = 0.13, 0.14, 0.15 (v = z exactly on each prefix), so one row leaves v = z at second order while the others stay on it.
Variant "identab" (2026-11-28, the NIST CO2/N2 shape): rows 1 and 5 have identical a and b tables (v = z exactly, from two
different tables), rows 2 and 4 share their first point (v = z on the prefix): all four tie exactly on the prefix and rows 1, 5
tie everywhere; libcindex v7i chased double-double noise between such rows without end (smoke8 CO2/N2).
Usage: test_fixture_ties.py <out.json>   (library from CINDEX_LIB or the installed one)"""
import json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; CPP = HERE.parent / "collapse_cpp"
sys.path[:0] = [str(HERE), str(HERE.parent / "window"), str(CPP)]
import wcore as W  # noqa: E402
from window_run import labels_from_scores  # noqa: E402
WINS = [(0.02, 0.12, 0.2, 0.8), (0.03, 0.10, 0.05, 0.95), (0.05, 0.6, 0.2, 0.8), (0.08, 1.5, 0.3, 0.7)]


def pool(variant="shared"):
    p1, q1 = 0.14, 0.03
    s1, t1 = (0.13, 0.028) if variant == "staggered" else (p1, q1)    # ID 1 first point
    s4, t4 = (0.15, 0.033) if variant == "staggered" else (p1, q1)    # ID 4 first point
    cur = [dict(p=[p1, 1.0, 5.0, 20.0], q=[2 * q1, 0.9, 1.6, 2.2]), dict(p=[p1, 2.0, 9.0, 20.0], q=[q1, 0.2, 0.6, 0.9]),   # ID 0
           dict(p=[s1, 1.0, 5.0, 20.0], q=[t1, 0.5, 1.0, 1.5]), dict(p=[s1, 2.0, 9.0, 20.0], q=[t1, 0.2, 0.6, 0.9]),       # ID 1
           dict(p=[p1, 0.8, 6.0, 20.0], q=[q1, 0.3, 1.1, 1.4]), dict(p=[p1, 3.0, 8.0, 20.0], q=[q1, 0.25, 0.5, 0.8]),      # ID 2
           dict(p=[p1, 1.0, 5.0, 20.0], q=[q1 / 2, 0.3, 0.7, 1.0]), dict(p=[p1, 2.0, 9.0, 20.0], q=[q1, 0.2, 0.6, 0.9]),   # ID 3
           dict(p=[s4, 1.5, 4.0, 20.0], q=[t4, 0.7, 1.2, 1.3]), dict(p=[s4, 1.0, 7.0, 20.0], q=[t4, 0.1, 0.4, 0.7])]       # ID 4
    if variant == "identab":
        t1 = dict(p=[p1, 1.0, 5.0, 20.0], q=[q1, 0.5, 1.0, 1.5]); t5 = dict(p=[p1, 2.0, 9.0, 20.0], q=[q1, 0.2, 0.6, 0.9])
        cur[2], cur[3] = dict(t1), dict(t1)  # ID 1: a = b (identical tables)
        cur += [dict(t5), dict(t5)]           # ID 5: a = b, another table
        return cur, np.array([[0, 1], [2, 3], [4, 5], [6, 7], [8, 9], [10, 11]], np.int64)
    return cur, np.array([[0, 1], [2, 3], [4, 5], [6, 7], [8, 9]], np.int64)


def quad(P0, P1, y0, y1):
    return [(P0 * y0, P0 * (1 - y0)), (P0 * y1, P0 * (1 - y1)), (P1 * y1, P1 * (1 - y1)), (P1 * y0, P1 * (1 - y0))]


def main():
    out = sys.argv[1]
    from cindex_cpp import CppIndex
    from wop_cpp import window_labels_cpp
    res = []; tot = dict(cases=0, failing=0, missing=0, extra_not_true=0, witness_fail=0)
    for variant, K in ((vv, KK) for vv in ("shared", "staggered", "identab") for KK in (3, 5)):
        cur, pr = pool(variant); Pl = W.Pool(cur, pr); e = W.engine(Pl); N = Pl.N
        t0 = time.time(); cx = CppIndex(Pl, K, 1e-7, 25.0, 128); tb = time.time() - t0
        for wi, w in enumerate(WINS):
            g = np.linspace(0, 1, 67)[1:-1]
            PP, YY = np.meshgrid(np.exp(np.log(w[0]) + g * (np.log(w[1]) - np.log(w[0]))), w[2] + g * (w[3] - w[2]))
            S, _ = e.batch_scores(PP.ravel(), YY.ravel(), warm=0)
            for k in range(1, min(K, N) + 1):
                lab, wit, st = window_labels_cpp(cx, quad(*w), k); truth = set(labels_from_scores(S, N, k)); L = set(lab)
                WP = np.array([wit[l][0] + wit[l][1] for l in lab]); WY = np.array([wit[l][0] for l in lab]) / WP
                Sw, _ = e.batch_scores(WP, WY, warm=0); wl = labels_from_scores(Sw, N, k); wf = sum(a != b for a, b in zip(wl, lab))
                miss = sorted(map(str, truth - L))
                r = dict(variant=variant, K=K, window=wi, k=k, build_s=tb, events=len(cx.B), labels=sorted(map(str, L)), truth=sorted(map(str, truth)), missing=miss, witness_fail=wf,
                         unresolved=int(cx.unresolved), near_tangent=int(cx.near_tangent), swap_guard=getattr(cx, "swap_guard", None))
                tot["cases"] += 1; tot["missing"] += len(miss); tot["witness_fail"] += wf; tot["failing"] += int(bool(miss) or wf > 0)
                res.append(r)
                if miss or wf: print("FAIL", json.dumps(r), flush=True)
        e.close()
    json.dump(dict(total=tot, cases=res), open(out, "w"), indent=1); print("TOTAL", json.dumps(tot))
    for vv in ("shared", "staggered", "identab"):
        print("example", vv, "(window 0, K 5):", [(r["k"], r["labels"]) for r in res if r["variant"] == vv and r["K"] == 5 and r["window"] == 0])


if __name__ == "__main__":
    main()
