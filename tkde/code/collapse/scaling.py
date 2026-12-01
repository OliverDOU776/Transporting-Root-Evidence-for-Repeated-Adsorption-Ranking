"""Controlled scaling generator + measurements. Synthetic rows = resampled real rows (pairs of unary PWL tables) with seeded
multiplicative perturbations: per row a loading factor exp(0.2 g) and a pressure factor exp(0.2 g') shared by the row's knots,
per knot exp(0.03 e) on loading and exp(0.03 e') on pressure (knots re-sorted, made strictly increasing); no exact copies.
For N in a list: C++ build (seconds, events, relevant caps, bytes, curve evaluations, certificate splits, near-tangent,
unresolved), then a fixed set of 9 windows (one per shape combination of the design, seed 4242) x k: exact operator time and
labels (operator v4 timed WITH exact areas; 2026-11-27, old file scaling_v1_noarea.py), per-window sweep time (best Gc of 8/32/128) and equality, witness check by the engine on <= 200 labels per case
(<= 20 when N > 1e5, since every engine call solves all N rows).
Also compares synthetic vs held-out real rows: events per row and relevant caps per row at N = len(source).
Usage: scaling.py <src> <fam> <T> <N,N,...> <seed>"""
import json, sys, time, faulthandler
faulthandler.enable()  # a native crash prints the Python stack (2026-11-28)
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; sys.path[:0] = [str(HERE), str(HERE.parent / "window"), str(HERE.parent / "collapse_cpp")]
import wcore as W  # noqa: E402
from cindex_cpp import CppIndex  # noqa: E402
from wop_cpp import window_labels_cpp  # noqa: E402
from window_cmp import design, quad, sweep  # noqa: E402
from window_run import labels_from_scores  # noqa: E402


def perturb(cu, rng, gq, gp):
    p = np.asarray(cu["p"], float) * np.exp(gp + 0.03 * rng.standard_normal(len(cu["p"])))
    q = np.asarray(cu["q"], float) * np.exp(gq + 0.03 * rng.standard_normal(len(cu["q"])))
    o = np.argsort(p); p, q = p[o], q[o]
    for i in range(1, len(p)):
        if p[i] <= p[i - 1]: p[i] = p[i - 1] * (1 + 1e-6)
    return dict(p=p.tolist(), q=np.maximum(q, 1e-12).tolist())


def synth(curves, pairs, N, seed):
    rng = np.random.default_rng(seed); out_c, out_p = [], []
    for t in range(N):
        a, b = pairs[rng.integers(len(pairs))]
        out_c += [perturb(curves[a], rng, 0.2 * rng.standard_normal(), 0.2 * rng.standard_normal()),
                  perturb(curves[b], rng, 0.2 * rng.standard_normal(), 0.2 * rng.standard_normal())]
        out_p.append((2 * t, 2 * t + 1))
    return out_c, np.array(out_p, np.int64)


def caps(Pl):
    Cj = np.minimum(Pl.PIMAX[Pl.A], Pl.PIMAX[Pl.B])
    return np.where(Cj >= Pl.PIMAX[Pl.A], Pl.PMAX[Pl.A], Pl.inv(Pl.A, np.minimum(Cj, Pl.PIMAX[Pl.A]), iters=60))


if __name__ == "__main__":
    src, fam, T = sys.argv[1], sys.argv[2], float(sys.argv[3]); Ns = [int(float(x)) for x in sys.argv[4].split(",")]; seed = int(sys.argv[5])
    curves, pairs = W.load_pool(src, fam, T); out = W.ROOT / f"results/window/scaling_{src}_{fam.replace('/', '')}_s{seed}.jsonl"; fo = out.open("a")
    Pr = W.Pool(curves, pairs); cr = CppIndex(Pr, 50, 1e-7, float(caps(Pr).max()) * 1.0001, 128)
    rec = dict(kind="real", N=Pr.N, events=len(cr.B), caps=len(cr.R), build=cr.build_seconds); fo.write(json.dumps(rec) + "\n"); print(json.dumps(rec), flush=True)
    wins = [w for i, w in enumerate(design("grid:4242:1"))]
    for N in Ns:
        c, p = synth(curves, pairs, N, seed + N); Pl = W.Pool(c, p); U = caps(Pl)
        t0 = time.perf_counter(); cx = CppIndex(Pl, 50, 1e-7, float(U.max()) * 1.0001, 128); twall = time.perf_counter() - t0
        rec = dict(kind="build", N=N, build=cx.build_seconds, build_wall=twall, events=len(cx.B), caps=len(cx.R), bytes=cx.bytes, evals=cx.evals,
                   splits=cx.cert_splits, near_tangent=cx.near_tangent, unresolved=cx.unresolved, pool_median=float(np.median(cx.pool_sizes)),
                   tie_junction=cx.tie_junction, swap_guard=cx.swap_guard, clock="thread_cpu")  # build = thread CPU s, build_wall = wall s (2026-11-28)
        fo.write(json.dumps(rec) + "\n"); fo.flush(); print(json.dumps(rec), flush=True)
        e = W.engine(Pl)
        for w in wins:
            Q = quad(w)
            for k in (1, 10, 50):
                lab, wit, st = window_labels_cpp(cx, Q, k, want_area=True); L = sorted(lab, key=str)[:(200 if N <= 100000 else 20)]  # engine cost grows with N
                aQ = st["area_Q"][1]; ex = st["extra"]; clo = sum(v[1] for v in st["area"].values()) / aQ - 1.0
                WP = np.array([wit[l][0] + wit[l][1] for l in L]); WY = np.array([wit[l][0] for l in L]) / WP
                S, _ = e.batch_scores(WP, WY, warm=0); wf = sum(a != b for a, b in zip(labels_from_scores(S, N, k), L))
                best = None
                for Gc in (8, 32, 128):
                    sl_, t_, inf_ = sweep(Pl, cx, e, w, Q, k, Gc)
                    if best is None or t_ < best[1]: best = (sl_, t_, Gc, inf_)
                r = dict(kind="window", N=N, window=w["name"], k=k, labels=len(lab), lines=st["lines"], faces=st["faces"], us=st["us_core"], us_wall=st["us_wall"],
                         sweep_seconds_wall=best[3].get("seconds_wall"), sweep_unresolved=best[3].get("unresolved", 0), sweep_swap_guard=best[3].get("swap_guard"),
                         witness_checked=len(L), witness_fail=wf, sweep_seconds=best[1], sweep_Gc=best[2], sweep_equal=best[0] == lab,
                         below_zmin=st["below_zmin"], beyond=st["beyond"], pieces=ex["pieces"], ambiguous=ex["ambiguous"],
                         closure_gap=clo + (ex["dropped_area"] + ex["tiny_area"]) / aQ, predicates=st["predicates"])
                fo.write(json.dumps(r) + "\n"); fo.flush()
        e.close(); print("N", N, "done", flush=True)
