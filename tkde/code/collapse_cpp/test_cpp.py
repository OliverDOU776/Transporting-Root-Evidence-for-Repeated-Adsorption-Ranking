"""C++ build vs Python certified build (events, caps) and vs the exact engine (point top-k). Usage: test_cpp.py <src> <fam> <T> <K> <Gc> <nfeeds> [pycheck 0/1]"""
import json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent / "collapse")); sys.path.insert(0, str(HERE.parent / "window"))
import wcore as W  # noqa: E402
from cindex_cpp import CppIndex  # noqa: E402
src, fam, T, K, Gc, NF = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]); pyc = len(sys.argv) > 7 and sys.argv[7] == "1"
curves, pairs = W.load_pool(src, fam, T); Pl = W.Pool(curves, pairs); N = Pl.N
Cj = np.minimum(Pl.PIMAX[Pl.A], Pl.PIMAX[Pl.B]); U0 = np.where(Cj >= Pl.PIMAX[Pl.A], Pl.PMAX[Pl.A], Pl.inv(Pl.A, np.minimum(Cj, Pl.PIMAX[Pl.A])))
zmax = float(U0.max()) * 1.0001
cx = CppIndex(Pl, K, 1e-7, zmax, Gc)
out = dict(source=src, family=fam, N=N, K=K, Gc=Gc, cpp=dict(build_seconds=cx.build_seconds, events=len(cx.B), caps=len(cx.R), curve_evals=cx.evals, splits=cx.cert_splits,
           near_tangent=cx.near_tangent, unresolved=cx.unresolved, bytes=cx.bytes, pool_median=float(np.median(cx.pool_sizes)), pool_max=int(cx.pool_sizes.max())))
if pyc:
    from cindex import CollapseIndex; from test_pools import PoolProvider
    t0 = time.time(); py = CollapseIndex(PoolProvider(Pl), K=K, zmin=1e-7, zmax=zmax, G=24, coarse=Gc); tp = time.time() - t0
    rng = np.random.default_rng(5); zs = np.exp(rng.uniform(np.log(1e-6), np.log(zmax), 20000)); diff = 0
    for z in zs:
        a = py.LS[max(np.searchsorted(py.B, z, side="right") - 1, 0)]; b = cx.LS[max(np.searchsorted(cx.B, z, side="right") - 1, 0)]; diff += not np.array_equal(a[:K], b[:K])
    out["python"] = dict(seconds=tp, events=len(py.B), caps_equal=bool(np.array_equal(py.R, cx.R)), list_mismatch_at_random_z=diff)
e = W.engine(Pl); rng = np.random.default_rng(20261128); Pf = np.exp(rng.uniform(np.log(0.1), np.log(5.0), NF)); Yf = rng.uniform(0.02, 0.7, NF)
t0 = time.perf_counter(); S, _ = e.batch_scores(Pf, Yf, warm=0); te = time.perf_counter() - t0; e.close(); out["engine_seconds_all_feeds"] = te
for k in (1, 10, 50):
    if k > K: continue
    ids, st, pr, tq = cx.points(Pf * Yf, Pf * (1 - Yf), k); ok = tot = fb = 0
    for t in range(NF):
        s = np.where(np.isfinite(S[:, t]), S[:, t], -np.inf)
        if np.isfinite(s).sum() < k: continue
        tot += 1
        if st[t] != 0: fb += 1; continue
        ok += set(ids[t].tolist()) == set(np.lexsort((np.arange(N), -s))[:k].tolist())
    out[f"k{k}"] = dict(agree=ok, total=tot, fallback=fb, query_us=1e6 * tq / NF, predicates_median=float(np.median(pr)))
print(json.dumps(out))
(W.ROOT / f"results/window/cpp_{src}_{fam.replace('/', '')}_{int(T)}_K{K}_Gc{Gc}.json").write_text(json.dumps(out, indent=2))
