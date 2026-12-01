"""Post hoc check (PLAN 2026-12-01, after tkde_r2; raised by gemini-4-carbon-high): inside an exact coincidence interval of two rows
(identical first segments v_j(z) = r_j z, from NIST records whose pure-gas tables share a first point) the per-window plan's stored
prefixes must keep identifier order. For every design window, k in (1, 10, 50) and G_c in (8, 32, 128) on the six pools with such
pairs, rebuilds window_cmp.sweep's sub-index exactly (shortlist, T, z range) and checks every slab that starts inside a pair's
interval and holds both rows; a reversal is label-relevant when exactly one of the two rows lies in the first k positions.
v2 also counts a slab that stores the larger identifier j while the smaller i is shortlisted, alive (U_i > B_m) and absent
(a reversal across the prefix end), and runs the same checks on the global index (K = 50, G_c = 128).
Read-only use of code/; writes results/analysis/coincident_order_plans_r2b.json (refuses to overwrite).
Usage: python3 -B diag_coincident_order_plans.py"""
import json, sys, itertools
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/analysis/coincident_order_plans_r2b.json"
if OUT.exists(): sys.exit("exists")
sys.path[:0] = [str(ROOT / "code/collapse"), str(ROOT / "code/window"), str(ROOT / "code/collapse_cpp")]
import window_cmp as WC, wcore as W  # noqa: E402
from cindex_cpp import CppIndex  # noqa: E402
POOLS = [("nist", "CO2/CH4", 298), ("nist", "CO2/N2", 298), ("nist", "CO2/CH4", 273), ("nistm", "CH4/N2", 298),
         ("nist", "CO2/H2", 298), ("nistm", "CH4/H2", 298)]
res = {}
for src, fam, T0 in POOLS:
    curves, pairs = W.load_pool(src, fam, float(T0)); Pl = W.Pool(curves, pairs); N = Pl.N
    pa1, qa1 = Pl.PK[Pl.A, 1], Pl.QK[Pl.A, 1]; pb1, qb1 = Pl.PK[Pl.B, 1], Pl.QK[Pl.B, 1]
    r = (qa1 / pa1) / (qb1 / pb1); zend = np.minimum(pa1, pb1 / r); groups = {}
    for j in range(N): groups.setdefault(float(r[j]), []).append(j)
    pairsC = [(i, j, float(min(zend[i], zend[j]))) for g in groups.values() if len(g) > 1 for i, j in itertools.combinations(sorted(g), 2)]
    zmaxC = max(p[2] for p in pairsC)
    Cj = np.minimum(Pl.PIMAX[Pl.A], Pl.PIMAX[Pl.B]); U0 = np.where(Cj >= Pl.PIMAX[Pl.A], Pl.PMAX[Pl.A], Pl.inv(Pl.A, np.minimum(Cj, Pl.PIMAX[Pl.A]), iters=60))
    cx = CppIndex(Pl, 50, 1e-7, float(U0.max()) * 1.0001, 128); e = W.engine(Pl); U, V = cx.U, cx.vU
    st = dict(pairs=len(pairsC), zend_max=zmaxC, builds=0, builds_overlapping=0, slab_pair_checks=0, reversals=0, label_relevant=0, cut_reversals=0, examples=[])
    for w in WC.design("grid:20261128:8"):
        Q = WC.quad(w); zmin = w["P0"] * w["y0"] * (1 - 1e-12)
        g = np.min(np.array([x / U + y / V for x, y in Q]), 0); sl = np.flatnonzero(g <= 1)
        if len(sl) == 0: continue
        fh1, fh2 = max(x for x, _ in Q), max(y for _, y in Q); Ph = fh1 + fh2
        S, _ = e.batch_scores(np.array([Ph]), np.array([fh1 / Ph]), warm=0); s = S[:, 0]; fin = np.isfinite(s); Z = np.sort(fh1 + fh2 / s[fin])
        for k in (1, 10, 50):
            T = Z[k - 1] * (1 + 1e-9) if len(Z) >= k else np.inf; zmax = min(float(U[sl].max()) * 1.0001, T)
            for Gc in (8, 32, 128):
                st["builds"] += 1
                if zmin >= zmaxC: continue
                st["builds_overlapping"] += 1; sub = CppIndex(Pl, k, zmin, zmax, Gc, rows=sl)
                inS = set(int(x) for x in sl)
                for m in range(len(sub.B)):
                    lo = sub.B[m]; pos = {int(sl[j]): p for p, j in enumerate(sub.LS[m])}
                    for i, j, ze in pairsC:
                        if lo < ze and j in pos and i not in pos and i in inS and U[i] > lo:
                            st["cut_reversals"] += 1
                            if len(st["examples"]) < 8: st["examples"].append(dict(window=w["name"], k=k, Gc=Gc, slab=m, B=float(lo), i=i, j=j, pos_j=pos[j], cut=True))
                        if lo < ze and i in pos and j in pos:
                            st["slab_pair_checks"] += 1
                            if pos[i] > pos[j]:
                                st["reversals"] += 1; rel = (pos[j] < k) != (pos[i] < k); st["label_relevant"] += int(rel)
                                if len(st["examples"]) < 8: st["examples"].append(dict(window=w["name"], k=k, Gc=Gc, slab=m, B=float(lo), i=i, j=j, pos_i=pos[i], pos_j=pos[j], zend=ze, relevant=rel))
    gl = dict(slab_pair_checks=0, reversals=0, cut_reversals=0)
    for m in range(len(cx.B)):
        lo = cx.B[m]; pos = {int(j): p for p, j in enumerate(cx.LS[m])}
        for i, j, ze in pairsC:
            if lo < ze and j in pos and i not in pos and U[i] > lo: gl["cut_reversals"] += 1
            if lo < ze and i in pos and j in pos: gl["slab_pair_checks"] += 1; gl["reversals"] += int(pos[i] > pos[j])
    st["global"] = gl
    e.close(); res[f"{src}_{fam}_{T0}"] = st
    print(src, fam, T0, {k: v for k, v in st.items() if k != "examples"}, flush=True)
OUT.write_text(json.dumps(res, indent=1))
