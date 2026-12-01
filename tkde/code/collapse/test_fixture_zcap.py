"""Fixture Z (Gemini r6, 2026-11-27): a relevant cap placed exactly on a coarse-cell boundary zc[c] of the C++ index build.
Claim under test: cell c re-inserts the dead row q (pool / ordered use U >= z0), so the event list at B[m] = U_q still holds q while
the operator counts q as short at B[m] (supU <= B[m]): q is counted twice and the slab search can stop at B[m].
Rows (Henry tables, v_j(z) = s_j z): row 0 v = 100 z, cap U0 = zc[7] (1 + n 2^-52), n in -3..3; row 1 v = 0.2 z, cap 9;
row 2 v = 0.1 z, cap 9. Index: K in {2, 3}, zmin 1e-7, zmax 10, Gc 8 (zc[7] ~ 1) and Gc 16 (zc[14] ~ 1). k in {1, 2}.
Windows (P, y): three boxes with f1 in ~[0.1, 0.25], f2 in ~[0.8, 1.1], where row 0 is supported and Top_2 = {0, 1}.
Check: every label is the engine's top-k at its witness, and every top-k set the engine finds on a 65 x 65 lattice is a label.
Usage: test_fixture_zcap.py <cindex module dir or 'installed'> <out.json>"""
import importlib, json, math, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; CPP = HERE.parent / "collapse_cpp"
sys.path[:0] = [str(HERE), str(HERE.parent / "window"), str(CPP)]
import wcore as W  # noqa: E402
from window_run import labels_from_scores  # noqa: E402
WINS = [(1.0, 1.25, 0.10, 0.20), (0.9, 1.3, 0.12, 0.18), (1.05, 1.2, 0.14, 0.17)]


def zc(zmin, zmax, Gc, c):
    return math.exp(math.log(zmin) + (math.log(zmax) - math.log(zmin)) * float(c) / float(Gc))


def pool(U0):
    cur = [dict(p=[U0], q=[U0]), dict(p=[1e5], q=[1e3]),     # row 0: a Henry 1 up to U0; b Henry 1/100 -> v = 100 z
           dict(p=[9.0], q=[9.0]), dict(p=[1e5], q=[5e5]),    # row 1: v = 0.2 z, cap 9
           dict(p=[9.0], q=[9.0]), dict(p=[1e5], q=[1e6])]    # row 2: v = 0.1 z, cap 9
    return cur, np.array([[0, 1], [2, 3], [4, 5]], np.int64)


def quad(P0, P1, y0, y1):
    return [(P0 * y0, P0 * (1 - y0)), (P0 * y1, P0 * (1 - y1)), (P1 * y1, P1 * (1 - y1)), (P1 * y0, P1 * (1 - y0))]


def main():
    libdir, out = sys.argv[1], sys.argv[2]
    if libdir != "installed": sys.path.insert(0, libdir)
    cm = importlib.import_module("cindex_cpp")
    from wop_cpp import window_labels_cpp
    res = []; tot = dict(cases=0, failing=0, missing=0, witness_fail=0, cap_on_boundary=0)
    for Gc, c in ((8, 7), (16, 14)):
        z = zc(1e-7, 10.0, Gc, c)
        for n in range(-3, 4):
            U0 = z * (1 + n * 2.0 ** -52); cur, pr = pool(U0); Pl = W.Pool(cur, pr); e = W.engine(Pl)
            for K in (2, 3):
                cx = cm.CppIndex(Pl, K, 1e-7, 10.0, Gc); Ucap = float(np.asarray(cx.U)[0]) if hasattr(cx, "U") else float("nan")
                onb = int(Ucap == z); tot["cap_on_boundary"] += onb
                for wi, w in enumerate(WINS):
                    Q = quad(*w); g = np.linspace(0, 1, 67)[1:-1]
                    PP, YY = np.meshgrid(np.exp(np.log(w[0]) + g * (np.log(w[1]) - np.log(w[0]))), w[2] + g * (w[3] - w[2]))
                    P_, Y_ = PP.ravel(), YY.ravel(); S, _ = e.batch_scores(P_, Y_, warm=0)
                    for k in (1, 2):
                        if k > K: continue
                        lab, wit, st = window_labels_cpp(cx, Q, k)
                        truth = set(labels_from_scores(S, Pl.N, k)); L = set(lab)
                        miss = sorted(map(str, truth - L))
                        WP = np.array([wit[l][0] + wit[l][1] for l in lab]); WY = np.array([wit[l][0] for l in lab]) / WP
                        Sw, _ = e.batch_scores(WP, WY, warm=0); wl = labels_from_scores(Sw, Pl.N, k)
                        wf = sum(a != b for a, b in zip(wl, lab))
                        r = dict(Gc=Gc, c=c, n=n, K=K, window=wi, k=k, cap=Ucap, zc=z, cap_on_boundary=onb, labels=sorted(map(str, lab)),
                                 truth=sorted(map(str, truth)), missing=miss, witness_fail=wf)
                        tot["cases"] += 1; tot["missing"] += len(miss); tot["witness_fail"] += wf; tot["failing"] += int(bool(miss) or wf > 0)
                        res.append(r)
                        if miss or wf: print("FAIL", json.dumps(r), flush=True)
            e.close()
    json.dump(dict(total=tot, cases=res), open(out, "w"), indent=1); print("TOTAL", json.dumps(tot))


if __name__ == "__main__":
    main()
