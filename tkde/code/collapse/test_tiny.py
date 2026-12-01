"""Regression + randomized exactness tests of CollapseIndex.point against an independent per-row bisection oracle.
Rows: v(z) = s z exp(amp sin(freq ln z + ph)) (increasing when amp*freq < 1; oscillating selectivity -> repeated crossings).
Constructed cases: GPT r4 equal-z_2 counterexample, Gemini r4 short-winner window, shared caps, duplicated rows (exact ties),
underfill. Usage: test_tiny.py"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent)); from cindex import CollapseIndex, AnalyticProvider, brute_topk  # noqa: E402


def vfun(p, z):
    p = np.atleast_2d(p); return p[:, 0] * z * np.exp(p[:, 1] * np.sin(p[:, 2] * np.log(z) + p[:, 3]))


def henry(svals, caps):
    return AnalyticProvider(vfun, np.array([[s, 0, 0, 0] for s in svals], float), caps)


res = {}
# (a) GPT counterexample
pa = henry([4, 2, 1.5], [1.25, 100, 100]); ia = CollapseIndex(pa, K=3, zmin=1e-6, zmax=1e3, G=2001)
ga = [ia.point(0.25, 3.5, 2)[0], ia.point(1.5, 0.75, 2)[0]]
res["gpt_equal_z2"] = dict(got=[sorted(g) if g else None for g in ga], want=[[0, 1], [1, 2]], ok=[sorted(ga[0] or []) == [0, 1], sorted(ga[1] or []) == [1, 2]])
# (b) Gemini short winner: row0 sigma=100 on (0, 0.5]; rows 1, 2 sigma 2, 1.5; window P in [1,2], y in [0.1, 0.2]
pb = henry([100, 2, 1.5], [0.5, 100, 100]); ib = CollapseIndex(pb, K=3, zmin=1e-6, zmax=1e3, G=2001); okb = 0; nb = 0
for P in np.linspace(1, 2, 7):
    for y in np.linspace(0.1, 0.2, 7):
        g = ib.point(P * y, P * (1 - y), 2)[0]; w = brute_topk(pb, P * y, P * (1 - y), 2)[0]; nb += 1; okb += g == w
res["gemini_short_winner"] = dict(ok=okb, total=nb, relevant_caps=ib.R.tolist())
# (c) underfill: all caps tiny
pc = henry([3, 2, 1.5], [0.01, 0.02, 0.03]); ic = CollapseIndex(pc, K=3, zmin=1e-6, zmax=1e3, G=2001)
res["underfill"] = dict(info=ic.point(1.0, 1.0, 2)[1], brute=sorted(brute_topk(pc, 1.0, 1.0, 2)[0]))
# (d) randomized pools with shared caps and duplicated rows
rng = np.random.default_rng(7); tot = dict(agree=0, total=0, fallback=0, wrong=[])
for trial in range(12):
    N = 40; s = np.exp(rng.normal(0.8, 0.8, N)); amp = rng.uniform(0, 0.45, N); fr = rng.uniform(0.4, 1.9, N); fr = np.minimum(fr, 0.9 / np.maximum(amp, 1e-9))
    ph = rng.uniform(0, 6.28, N); caps = np.exp(rng.uniform(np.log(0.05), np.log(50), N))
    shared = rng.random(N) < 0.4; caps[shared] = rng.choice([0.5, 2.0, 10.0], shared.sum())
    prm = np.c_[s, amp, fr, ph]; dup = rng.choice(N, 4, replace=False); prm[dup[2:]] = prm[dup[:2]]; caps[dup[2:]] = caps[dup[:2]]
    pv = AnalyticProvider(vfun, prm, caps); idx = CollapseIndex(pv, K=12, zmin=1e-7, zmax=1e3, G=int(sys.argv[1]) if len(sys.argv) > 1 else 3001)
    for _ in range(150):
        P = np.exp(rng.uniform(np.log(0.01), np.log(20))); y = rng.uniform(0.01, 0.99); f1, f2 = P * y, P * (1 - y)
        for k in (1, 3, 10):
            w, S, sup = brute_topk(pv, f1, f2, k)
            if sup.sum() < k: continue
            g, info = idx.point(f1, f2, k); tot["total"] += 1
            if g is None: tot["fallback"] += 1; continue
            if g == w: tot["agree"] += 1
            elif len(tot["wrong"]) < 5:
                Ss = np.sort(S[np.isfinite(S)])[::-1]; tot["wrong"].append(dict(trial=trial, k=k, f=[f1, f2], extra=sorted(g - w), missing=sorted(w - g),
                                                                                 gap_k=float(Ss[k - 1] / Ss[k] - 1) if len(Ss) > k else None))
res["random"] = tot
print(json.dumps(res, indent=1, default=str))
