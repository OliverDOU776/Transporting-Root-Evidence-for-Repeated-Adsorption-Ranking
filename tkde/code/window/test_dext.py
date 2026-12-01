"""Regression tests for the exact fixed-threshold verifier (wcore.dext) on hand-built PWL tables.
Case 1 (GPT r3): q_a = (0,.1,2,2,2,2), q_b = (0,.5,1,2,3,4) at p = (0,.5,1,2,3,4), s = 1, z in [1,3]: max D = D(2) = log(2)/5 > 0.
Case 2: gas-swapped minimum. Case 3: equality plateau. Case 4: cap endpoint (z beyond b's table -> -inf).
Each case is also checked against 200,001-point dense sampling."""
import sys, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent)); import wcore as W  # noqa: E402
p = [0.5, 1, 2, 3, 4]; qa = [0.1, 2, 2, 2, 2]; qb = [0.5, 1, 2, 3, 4]


def run(curves, pairs, s, zlo, zhi):
    P = W.Pool(curves, np.array(pairs)); dmin, dmax = W.dext(P, np.arange(len(pairs)), s, zlo, zhi)
    zs = np.linspace(zlo, zhi, 200001); out = []
    for j, (a, b) in enumerate(pairs):
        ok = (zs <= P.PMAX[a]) & (s * zs <= P.PMAX[b]); d = P.fpi(np.full(ok.sum(), a), zs[ok]) - P.fpi(np.full(ok.sum(), b), s * zs[ok])
        out.append((dmin[j], dmax[j], d.min() if len(d) else np.nan, d.max() if len(d) else np.nan))
    return out


ok = True
(r,) = run([{"p": p, "q": qa}, {"p": p, "q": qb}], [[0, 1]], 1.0, 1.0, 3.0)
print("case1 dmin %.6f dmax %.6f sampled max %.6f exact %.6f" % (r[0], r[1], r[3], np.log(2) / 5)); ok &= abs(r[1] - np.log(2) / 5) < 1e-12 and r[1] >= r[3] - 1e-12
(r,) = run([{"p": p, "q": qb}, {"p": p, "q": qa}], [[0, 1]], 1.0, 1.0, 3.0)
print("case2 dmin %.6f sampled min %.6f exact %.6f" % (r[0], r[2], -np.log(2) / 5)); ok &= abs(r[0] + np.log(2) / 5) < 1e-12 and r[0] <= r[2] + 1e-12
(r,) = run([{"p": p, "q": qb}, {"p": p, "q": qb}], [[0, 1]], 1.0, 0.7, 3.5)
print("case3 plateau dmin %.3g dmax %.3g" % (r[0], r[1])); ok &= abs(r[0]) < 1e-12 and abs(r[1]) < 1e-12
(r,) = run([{"p": p, "q": qa}, {"p": [0.5, 1, 2], "q": [0.5, 1, 2]}], [[0, 1]], 1.0, 1.0, 3.0)
print("case4 cap dmin", r[0], "dmax %.6f" % r[1]); ok &= r[0] == -np.inf
print("ALL OK" if ok else "FAILED")
