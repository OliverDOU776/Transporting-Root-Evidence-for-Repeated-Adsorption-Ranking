"""certified kinetic build vs the brute oracle on tiny oscillating pools. Usage: test_kin_tiny.py <seed> <npools>"""
import sys, time, json
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from cindex import CollapseIndex, AnalyticProvider, brute_topk, osc_drange  # noqa: E402


def vfun(p, z):
    p = np.atleast_2d(p); return p[:, 0] * z * np.exp(p[:, 1] * np.sin(p[:, 2] * np.log(z) + p[:, 3]))


seed, npools = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(seed); ok = tot = 0; nt = sp = un = 0; ev = 0; t0 = time.time(); tb = 0
for trial in range(npools):
    N = 40; s = np.exp(rng.normal(0.8, 0.8, N)); amp = rng.uniform(0, 0.45, N); fr = rng.uniform(0.4, 1.9, N); fr = np.minimum(fr, 0.9 / np.maximum(amp, 1e-9))
    ph = rng.uniform(0, 6.28, N); caps = np.exp(rng.uniform(np.log(0.05), np.log(50), N)); sh = rng.random(N) < 0.4; caps[sh] = rng.choice([0.5, 2.0, 10.0], sh.sum())
    prm = np.c_[s, amp, fr, ph]; d = rng.choice(N, 4, replace=False); prm[d[2:]] = prm[d[:2]]; caps[d[2:]] = caps[d[:2]]
    pv = AnalyticProvider(vfun, prm, caps, drange=osc_drange); t1 = time.time(); ix = CollapseIndex(pv, K=12, zmin=1e-7, zmax=1e3, G=24, coarse=64); tb += time.time() - t1
    nt += ix.near_tangent; sp += ix.cert_splits; un += ix.unresolved; ev += len(ix.B)
    for _ in range(150):
        P = np.exp(rng.uniform(np.log(0.01), np.log(20))); y = rng.uniform(0.01, 0.99)
        for k in (1, 3, 10):
            w, S, sup = brute_topk(pv, P * y, P * (1 - y), k)
            if sup.sum() < k: continue
            g, _ = ix.point(P * y, P * (1 - y), k); tot += 1; ok += g == w
print(json.dumps(dict(seed=seed, agree=ok, total=tot, near_tangent=nt, unresolved=un, splits=sp, events=ev, build_s=round(tb, 1), s=round(time.time() - t0, 1))))
