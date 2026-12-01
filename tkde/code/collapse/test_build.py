"""Pruned (sound) build vs dense reference build: identical events/lists/caps? curve evaluations, pool sizes, point-query agreement.
Usage: test_build.py <source> <family> <T> <K> <Gc> <Gsub>"""
import json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent / "window"))
import wcore as W  # noqa: E402
from cindex import CollapseIndex  # noqa: E402
from test_pools import PoolProvider  # noqa: E402
src, fam, T, K, Gc, Gs = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
curves, pairs = W.load_pool(src, fam, T); Pl = W.Pool(curves, pairs); pv = PoolProvider(Pl); zmax = float(pv.U.max()) * 1.0001
c0 = Pl.cnt["pi"] + Pl.cnt["inv_iter"]; t0 = time.time(); ref = CollapseIndex(pv, K=K, zmin=1e-7, zmax=zmax, G=3001); tr = time.time() - t0; fr = Pl.cnt["pi"] + Pl.cnt["inv_iter"] - c0
c0 = Pl.cnt["pi"] + Pl.cnt["inv_iter"]; t0 = time.time(); pr = CollapseIndex(pv, K=K, zmin=1e-7, zmax=zmax, G=Gs, coarse=Gc); tp = time.time() - t0; fp = Pl.cnt["pi"] + Pl.cnt["inv_iter"] - c0
# compare: same lists at random abscissae (slab lookup), same relevant caps
rng = np.random.default_rng(3); zs = np.exp(rng.uniform(np.log(1e-6), np.log(zmax), 20000)); diff = 0
for z in zs:
    a = ref.LS[max(np.searchsorted(ref.B, z, side="right") - 1, 0)]; b = pr.LS[max(np.searchsorted(pr.B, z, side="right") - 1, 0)]
    diff += not np.array_equal(a[:K], b[:K])
e = W.engine(Pl); Pf = np.exp(rng.uniform(np.log(0.1), np.log(5.0), 300)); Yf = rng.uniform(0.02, 0.7, 300); S, _ = e.batch_scores(Pf, Yf, warm=0); e.close()
ag = {}
for k in (1, 10, 50):
    ok = tot = 0
    for t in range(300):
        s = np.where(np.isfinite(S[:, t]), S[:, t], -np.inf)
        if np.isfinite(s).sum() < k: continue
        tru = set(np.lexsort((np.arange(Pl.N), -s))[:k].tolist()); g, _ = pr.point(Pf[t] * Yf[t], Pf[t] * (1 - Yf[t]), k); tot += 1; ok += g == tru
    ag[f"k{k}"] = [ok, tot]
out = dict(source=src, family=fam, N=Pl.N, K=K, reference=dict(events=len(ref.B), caps=len(ref.R), curve_evals=ref.evals, forward_units=fr, seconds=tr),
           pruned=dict(Gc=Gc, Gsub=Gs, events=len(pr.B), caps=len(pr.R), curve_evals=pr.evals, forward_units=fp, seconds=tp,
                       pool_median=float(np.median(pr.pool_sizes)), pool_max=int(np.max(pr.pool_sizes)), near_tangent=pr.near_tangent, cert_splits=pr.cert_splits, unresolved=pr.unresolved),
           caps_equal=bool(np.array_equal(ref.R, pr.R)), list_mismatch_at_random_z=diff, point_agree=ag)
print(json.dumps(out))
(W.ROOT / f"results/window/build_{src}_{fam.replace('/', '')}_{int(T)}_K{K}_Gc{Gc}_Gs{Gs}.json").write_text(json.dumps(out, indent=2))
