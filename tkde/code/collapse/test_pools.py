"""In-domain CollapseIndex on real pools: point top-k vs the exact engine at random feeds (engine used ONLY as referee), index
size, build evaluations, and s = relevant cap lines crossing each named window. Usage: test_pools.py <source> <family> <T> <K> <G> <nfeeds>"""
import json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent / "window"))
import wcore as W  # noqa: E402
from cindex import CollapseIndex  # noqa: E402


class PoolProvider:
    def __init__(self, P):
        self.P = P; self.N = P.N; Cj = np.minimum(P.PIMAX[P.A], P.PIMAX[P.B])
        self.U = np.where(Cj >= P.PIMAX[P.A], P.PMAX[P.A], P.inv(P.A, np.minimum(Cj, P.PIMAX[P.A])))

    def v(self, idx, z):
        idx = np.asarray(idx); z = np.broadcast_to(np.asarray(z, float), idx.shape)
        h = np.minimum(self.P.fpi(self.P.A[idx], z), self.P.PIMAX[self.P.B[idx]]); return self.P.inv(self.P.B[idx], h)

    def _curve_eq(self, a, b):
        P = self.P
        return a == b or (P.NK[a] == P.NK[b] and np.array_equal(P.PK[a, :P.NK[a]], P.PK[b, :P.NK[b]]) and np.array_equal(P.QK[a, :P.NK[a]], P.QK[b, :P.NK[b]]))

    def same(self, i, j):
        return self._curve_eq(self.P.A[i], self.P.A[j]) and self._curve_eq(self.P.B[i], self.P.B[j])

    def _qrange(self, c, x0, x1):
        """range of the PWL loading of curve c over p in [x0, x1] (ends + interior knots; no monotonicity assumed)."""
        P = self.P; n = P.NK[c]; pk = P.PK[c, :n]; qk = P.QK[c, :n]
        e = P.fq(np.array([c, c]), np.array([x0, x1])); inner = qk[(pk > x0) & (pk < x1)]
        vals = np.concatenate([e, inner]); return float(vals.min()), float(vals.max())

    def dlogv_range(self, idx, z0, z1):
        """d ln v_j / d ln z = q_a(z) / q_b(v_j(z)) (from pi_b(v) = pi_a(z)); bounds from loading ranges on [z0, z1] and
        [v(z0), v(z1)] (v increasing)."""
        idx = np.asarray(idx); vv0 = self.v(idx, np.full(len(idx), z0)); vv1 = self.v(idx, np.full(len(idx), z1)); out = []
        for r, j in enumerate(idx):
            alo, ahi = self._qrange(self.P.A[j], z0, z1); blo, bhi = self._qrange(self.P.B[j], vv0[r], vv1[r])
            out.append((alo / bhi if bhi > 0 else 0.0, ahi / blo if blo > 0 else np.inf))
        return out


def main():
    src, fam, T, K, G, NF = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
    curves, pairs = W.load_pool(src, fam, T); Pl = W.Pool(curves, pairs); N = Pl.N
    pv = PoolProvider(Pl)    ; t0 = time.time(); c0 = Pl.cnt["pi"] + Pl.cnt["inv_iter"]
    idx = CollapseIndex(pv, K=K, zmin=1e-7, zmax=float(pv.U.max()) * 1.0001, G=G)
    build = dict(seconds=time.time() - t0, forward_units=Pl.cnt["pi"] + Pl.cnt["inv_iter"] - c0, curve_evals=idx.evals, events=len(idx.B),
                 relevant_caps=len(idx.R), bytes=int(sum(l.nbytes for l in idx.LS) + sum(v.nbytes for v in idx.VS) + idx.B.nbytes))
    e = W.engine(Pl); a1 = np.asarray(e.support_metadata["a1"]); a2 = np.asarray(e.support_metadata["a2"])
    rng = np.random.default_rng(20261128); Pf = np.exp(rng.uniform(np.log(0.1), np.log(5.0), NF)); Yf = rng.uniform(0.02, 0.7, NF)
    S, _ = e.batch_scores(Pf, Yf, warm=0)
    out = dict(source=src, family=fam, T=T, N=N, K=K, G=G, build=build,
               support_normal_maxrel_diff=float(np.max(np.abs(np.r_[idx.a1 / a1 - 1, idx.a2 / a2 - 1]))))
    for k in (1, 10, 50):
        if k > K: continue
        ag = tot = fb = 0; preds = []; wrong = []
        for t in range(NF):
            s = np.where(np.isfinite(S[:, t]), S[:, t], -np.inf)
            if np.isfinite(s).sum() < k: continue
            truth = set(np.lexsort((np.arange(N), -s))[:k].tolist()); g, info = idx.point(Pf[t] * Yf[t], Pf[t] * (1 - Yf[t]), k); tot += 1
            if g is None: fb += 1; continue
            preds.append(info["predicates"]); ag += g == truth
            if g != truth and len(wrong) < 3:
                ss = np.sort(s[np.isfinite(s)])[::-1]; wrong.append(dict(t=t, extra=sorted(g - truth), missing=sorted(truth - g), rel_gap=float(ss[k - 1] / ss[k] - 1)))
        out[f"k{k}"] = dict(agree=ag, total=tot, fallback=fb, predicates_median=float(np.median(preds)) if preds else None, wrong=wrong)
    # s per window: relevant cap lines crossing the window quadrilateral, and those with U_j <= max vertex z_k (k = 10)
    for wname, ((P0, P1), (y0, y1), yc) in W.WINDOWS.items():
        V = [(P0, y0), (P0, y1), (P1, y0), (P1, y1)]
        g = np.array([[idx.a1[j] * p * y + idx.a2[j] * p * (1 - y) for p, y in V] for j in idx.R]) if len(idx.R) else np.zeros((0, 4))
        cross = (g.min(1) <= 1) & (g.max(1) > 1) if len(g) else np.array([], bool)
        Sv, _ = e.batch_scores(np.array([p for p, _ in V]), np.array([y for _, y in V]), warm=0); zk = []
        for c in range(4):
            sv = np.sort(np.where(np.isfinite(Sv[:, c]), Sv[:, c], -np.inf))[::-1]; zk.append(V[c][0] * V[c][1] + V[c][0] * (1 - V[c][1]) / sv[9])
        out[f"s_{wname}"] = dict(cross=int(cross.sum()), cross_and_below_zmax=int((cross & (idx.RU <= max(zk))).sum()), zk_vertices=zk,
                                 by_k={kk: int((cross & (idx.Rrank <= kk)).sum()) for kk in (1, 10, 50) if kk <= K})
    e.close(); print(json.dumps(out))
    (W.ROOT / f"results/window/cindex_{src}_{fam.replace('/', '')}_{int(T)}_K{K}_G{G}.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
