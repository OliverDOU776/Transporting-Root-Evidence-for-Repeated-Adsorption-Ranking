"""Data for Fig. 2 (threshold selection on real rows): NIST CH4/N2 at 298 K, feed P = 1 bar, y = 0.5 (f = (0.5, 0.5) bar).
For a few real rows: v_j(z) = p_b(H_a(z)) on (0, U_j], the cap point (U_j, v_j(U_j)), the root Z_j (bisection of
G_j(z) = f1/z + f2/v_j(z) = 1) and the selectivity S_j = f2 / (Z_j - f1); the feed curve phi(z) = f2 z / (z - f1) (a row's
root is where v_j meets phi). Rows: the top 3 by root, the rank-7 row (long cap) and the two unsupported rows with the smallest
caps above f1 (their curves end below phi). Run with python -B (no bytecode under code/). Writes paper/figdata/fig2_curves.json."""
import json, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "code/window")]
import wcore as W  # noqa: E402

f1, f2 = 0.5, 0.5
cur, pr = W.load_pool("nistm", "CH4/N2", 298); P = W.Pool(cur, pr); N = P.N
U = P.inv(P.A, P.Cj)


def v(j, z):
    z = np.atleast_1d(np.asarray(z, float))
    return P.inv(np.full(len(z), P.B[j]), P.fpi(np.full(len(z), P.A[j]), z))


Z = np.full(N, np.inf)
for j in range(N):
    if U[j] <= f1 or f1 / U[j] + f2 / v(j, U[j])[0] > 1:
        continue
    lo, hi = f1 * (1 + 1e-12), U[j]
    for _ in range(200):
        m = np.sqrt(lo * hi); lo, hi = (m, hi) if f1 / m + f2 / v(j, m)[0] > 1 else (lo, m)
    Z[j] = hi
order = np.lexsort((np.arange(N), Z)); sup = np.isfinite(Z)
uns = [j for j in np.argsort(U) if not sup[j] and U[j] > f1][:2]
rows = list(order[:3]) + [order[6]] + uns
out = dict(pool="NIST CH4/N2 298 K", feed=dict(P=1.0, y=0.5, f1=f1, f2=f2), n_rows=int(N), n_supported=int(sup.sum()), rows=[])
for rank, j in enumerate(rows):
    zz = np.exp(np.linspace(np.log(0.05), np.log(U[j]), 300))
    out["rows"].append(dict(row=int(j), rank=(int(np.flatnonzero(order == j)[0]) + 1) if sup[j] else None, U=float(U[j]),
                            v_at_U=float(v(j, U[j])[0]), Z=float(Z[j]) if sup[j] else None,
                            S=float(f2 / (Z[j] - f1)) if sup[j] else None, z=zz.tolist(), v=v(j, zz).tolist()))
zf = np.exp(np.linspace(np.log(f1 * 1.02), np.log(30), 300))
out["phi"] = dict(z=zf.tolist(), v=(f2 * zf / (zf - f1)).tolist())
out["z3"] = float(Z[order[2]])
dst = ROOT / "paper/figdata/fig2_curves.json"; dst.parent.mkdir(parents=True, exist_ok=True); dst.write_text(json.dumps(out))
for r in out["rows"]:
    print(r["row"], r["rank"], "U %.4g vU %.4g Z %s S %s" % (r["U"], r["v_at_U"], r["Z"], r["S"]))
print("z3", out["z3"], "supported", out["n_supported"], "of", N)
