"""Real-window run of the exact window operator (wop_core v3) on the compiled index (CppIndex), with engine checks.
For each window W = [P0,P1] x [y0,y1] and k: labels + witnesses from wop_core; every label is checked by the exact IAST engine
at its own witness (soundness: the engine's answer there equals the label; underfill labels = the engine's supported set);
completeness on a (2^d+1)^2 engine lattice in (log P, y-coordinate): every lattice answer must be a label.
Usage: window_run.py <source> <family> <T> <win,win,...|P0:P1:y0:y1> <k,k,...> <d> [tag]"""
import json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "window"), str(HERE.parent / "collapse_cpp")]
import wcore as W  # noqa: E402
from cindex_cpp import CppIndex  # noqa: E402
from wop_core import window_labels  # noqa: E402


def labels_from_scores(S, N, k):
    out = []
    for c in range(S.shape[1]):
        s = S[:, c]; fin = np.isfinite(s)
        if fin.sum() < k: out.append(("UNDERFILL",) + tuple(np.flatnonzero(fin).tolist())); continue
        s = np.where(fin, s, -np.inf); out.append(tuple(sorted(np.lexsort((np.arange(N), -s))[:k].tolist())))
    return out


def engine_labels(e, N, P, y, k):
    S, _ = e.batch_scores(np.asarray(P, float), np.asarray(y, float), warm=0); return labels_from_scores(S, N, k)


def ids(lab):
    return set(lab[1:]) if lab and lab[0] == "UNDERFILL" else set(lab)


def run(cx, e, N, wspec, k, d, lat_cache):
    if ":" in wspec: P0, P1, y0, y1 = (float(x) for x in wspec.split(":")); yc = "lin"
    else: (P0, P1), (y0, y1), yc = W.WINDOWS[wspec]
    Q = [(P0 * y0, P0 * (1 - y0)), (P0 * y1, P0 * (1 - y1)), (P1 * y1, P1 * (1 - y1)), (P1 * y0, P1 * (1 - y0))]
    t0 = time.perf_counter(); labels, witness, st = window_labels(cx, Q, k); t_op = time.perf_counter() - t0
    L = sorted(labels, key=str); WP = [witness[l][0] + witness[l][1] for l in L]; WY = [witness[l][0] / (witness[l][0] + witness[l][1]) for l in L]
    eng = engine_labels(e, N, WP, WY, k) if L else []
    fails = [dict(label=list(l)[:12], engine=list(t)[:12], P=p, y=y) for l, t, p, y in zip(L, eng, WP, WY) if t != l]
    n = 2 ** d + 1; c1 = np.linspace(np.log(P0), np.log(P1), n); c2 = np.linspace(W.yinv(y0, yc), W.yinv(y1, yc), n)
    LP, CY = np.meshgrid(c1, c2, indexing="ij")
    if wspec not in lat_cache:
        t1 = time.perf_counter(); S, _ = e.batch_scores(np.exp(LP.ravel()), W.ymap(CY.ravel(), yc), warm=0); lat_cache[wspec] = (S, time.perf_counter() - t1)
    S, t_lat = lat_cache[wspec]; lat = set(labels_from_scores(S, N, k))
    pw = set().union(*[ids(l) for l in labels]) if labels else set(); cw = set.intersection(*[ids(l) for l in labels]) if labels else set()
    lpw = set().union(*[ids(l) for l in lat]); lcw = set.intersection(*[ids(l) for l in lat])
    return dict(window=wspec, k=k, lines=st["lines"], faces=st["faces"], labels=len(labels), underfill_labels=sum(l[0] == "UNDERFILL" for l in labels),
                predicates=st["predicates"], clipped=st["clipped"], dropped=st["dropped"], tiny_faces=st["tiny_faces"], seconds_operator_python=t_op,
                witness_ok=len(L) - len(fails), witness_total=len(L), witness_fail=fails[:3],
                lattice_n=n, lattice_answers=len(lat), lattice_missing_from_labels=len(lat - labels), labels_not_on_lattice=len(labels - lat),
                seconds_lattice_engine=t_lat, possible=len(pw), certain=len(cw), lattice_possible=len(lpw), lattice_certain=len(lcw),
                lattice_pw_missed=len(pw - lpw), lattice_cw_false=len(lcw - cw), edge=dict(below_zmin=st["below_zmin"], beyond=st["beyond"]))


if __name__ == "__main__":
    src, fam, T = sys.argv[1], sys.argv[2], float(sys.argv[3]); wins = sys.argv[4].split(","); ks = [int(x) for x in sys.argv[5].split(",")]
    d = int(sys.argv[6]); tag = sys.argv[7] if len(sys.argv) > 7 else ""
    curves, pairs = W.load_pool(src, fam, T); Pl = W.Pool(curves, pairs); N = Pl.N
    Cj = np.minimum(Pl.PIMAX[Pl.A], Pl.PIMAX[Pl.B]); U0 = np.where(Cj >= Pl.PIMAX[Pl.A], Pl.PMAX[Pl.A], Pl.inv(Pl.A, np.minimum(Cj, Pl.PIMAX[Pl.A])))
    cx = CppIndex(Pl, 50, 1e-7, float(U0.max()) * 1.0001, 128); e = W.engine(Pl); res = []
    for w in wins:
        cache = {}
        for k in ks:
            r = run(cx, e, N, w, k, d, cache); r.update(source=src, family=fam, T=T, N=N, build_seconds_cpp=cx.build_seconds, events=len(cx.B), caps=len(cx.R))
            print(json.dumps(r), flush=True); res.append(r)
    e.close()
    out = W.ROOT / f"results/window/wrun3_{src}_{fam.replace('/', '')}_{int(T)}_d{d}{tag}.json"; out.write_text(json.dumps(res, indent=1))
