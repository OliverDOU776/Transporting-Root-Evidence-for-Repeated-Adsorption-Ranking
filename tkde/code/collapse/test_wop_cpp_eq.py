"""C++ window operator (wop_cpp) vs Python v3 (wop_core) on the analytic tiny pools of test_window_tiny.py (same generator)."""
import json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; sys.path[:0] = [str(HERE), str(HERE.parent / "collapse_cpp")]
from cindex import CollapseIndex, AnalyticProvider, osc_drange  # noqa: E402
from wop_core import window_labels  # noqa: E402
from wop_cpp import window_labels_cpp  # noqa: E402
from test_window_tiny import vfun, quad  # noqa: E402
seed = int(sys.argv[1]); npools = int(sys.argv[2]); rng = np.random.default_rng(seed); n = eq = 0; bad = []
for trial in range(npools):
    N = 24; s = np.exp(rng.normal(0.5, 0.9, N)); amp = rng.uniform(0, 0.45, N); fr = rng.uniform(0.4, 1.9, N); fr = np.minimum(fr, 0.9 / np.maximum(amp, 1e-9))
    ph = rng.uniform(0, 6.28, N); caps = np.exp(rng.uniform(np.log(0.05), np.log(20), N)); sh = rng.random(N) < 0.4; caps[sh] = rng.choice([0.5, 2.0, 5.0], sh.sum())
    prm = np.c_[s, amp, fr, ph]; d = rng.choice(N, 4, replace=False); prm[d[2:]] = prm[d[:2]]; caps[d[2:]] = caps[d[:2]]
    pv = AnalyticProvider(vfun, prm, caps, drange=osc_drange); idx = CollapseIndex(pv, K=10, zmin=1e-7, zmax=1e3, G=24, coarse=64)
    for w in range(6):
        P0 = np.exp(rng.uniform(np.log(0.05), np.log(5))); P1 = P0 * np.exp(rng.uniform(0.2, 1.5)); y0 = rng.uniform(0.02, 0.6); y1 = min(0.98, y0 + rng.uniform(0.1, 0.5))
        for k in (1, 3, 8):
            a, _, _ = window_labels(idx, quad(P0, P1, y0, y1), k); b, _, _ = window_labels_cpp(idx, quad(P0, P1, y0, y1), k); n += 1; eq += a == b
            if a != b and len(bad) < 5: bad.append(dict(trial=trial, k=k, py=sorted(map(str, a - b)), cpp=sorted(map(str, b - a))))
print(json.dumps(dict(seed=seed, cases=n, equal=eq, diffs=bad)))
