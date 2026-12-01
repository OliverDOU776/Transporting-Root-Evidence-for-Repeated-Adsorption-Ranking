"""Core for window top-k certification (EXPLORATORY prototype, numpy).

Binary IAST candidate j = (a, b): component a has fugacity f1 = P y, b has f2 = P (1 - y); S_j = (x1/y1)/(x2/y2) = p_b(pi*)/p_a(pi*).
PWL pure isotherms with an origin prefix (0, 0); H_i(p) = int_0^p q/t dt in closed form per segment; support cap C_j =
min(H_a(p_a,max), H_b(p_b,max)); no extrapolation.
Counted primitives (Pool.cnt): 'pi' = forward spreading-pressure evaluations (closed form), 'q' = loading lookups, 'inv_iter' =
Newton iterations of the inverse (each one forward evaluation). Cost units used by the scripts: forward evaluations.
Profile index (build_index): per candidate, bins uniform in ln pi on [pi_H, C_j], pi_H = min(q_a1, q_b1, C_j) (below pi_H both
curves are on their origin segment and ln S = ln(K_a/K_b) exactly); per bin certified slope bounds from loading ranges (ends +
interior knots, no monotonicity assumed); range queries use RMQ on interior bins and the exact tent on clipped end bins.
No outward rounding yet (tolerances are reported by the scripts).
"""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]


def load_pool(source, family=None, T=None):
    if source in ("nist", "nistm"):
        path = ROOT / ("c13/data/nist.json" if source == "nist" else "data/processed_nist_multi/nist_multi.json")
        data = json.loads(path.read_text())
        pr = [(p["i"], p["j"]) for p in data["pairs"] if p["family"] == family and float(p["temperature"]) == float(T)]
        art = {c for c in {x for pq in pr for x in pq} if float(data["curves"][c]["p"][0]) < 1e-12 and float(data["curves"][c]["q"][0]) > 0}
        pr = [pq for pq in pr if not (set(pq) & art)]
    elif source == "cdft":
        data = json.loads((ROOT / "data/processed_granderath/cdft_ch4n2.json").read_text()); pr = [(p["i"], p["j"]) for p in data["pairs"]]
    elif source == "cdftd":  # one ID per parent refcode, priority ASR > FSR > ION, then id (rule declared in PLAN 14:31Z)
        import re
        data = json.loads((ROOT / "data/processed_granderath/cdft_ch4n2.json").read_text()); best = {}
        for p in data["pairs"]:
            m = p["material"]; tag = re.findall(r"_(ASR|FSR|ION)(?:_|$)", m)[-1]; par = re.split(r"_(?:ASR|FSR|ION)(?:_|$)", m)[0]
            key = ({"ASR": 0, "FSR": 1, "ION": 2}[tag], m)
            if par not in best or key < best[par][0]: best[par] = (key, (p["i"], p["j"]))
        pr = [v[1] for _, v in sorted(best.items())]
    else:
        raise ValueError(source)
    keep = sorted({x for pq in pr for x in pq}); mp = {v: j for j, v in enumerate(keep)}
    curves = [{"p": [float(v) for v in data["curves"][c]["p"]], "q": [float(v) for v in data["curves"][c]["q"]]} for c in keep]
    return curves, np.array([[mp[a], mp[b]] for a, b in pr], dtype=np.int64)


class Pool:
    def __init__(self, curves, pairs):
        self.curves, self.pairs = curves, pairs; NC = len(curves); K = max(len(c["p"]) for c in curves) + 1; self.K = K
        PK = np.full((NC, K), np.inf); QK = np.zeros((NC, K)); PIK = np.full((NC, K), np.inf); SK = np.zeros((NC, K)); NK = np.zeros(NC, np.int64)
        for c, cu in enumerate(curves):
            p = np.concatenate([[0.0], np.asarray(cu["p"])]); q = np.concatenate([[0.0], np.asarray(cu["q"])]); n = len(p)
            s = np.diff(q) / np.diff(p); pi = [0.0, q[1]]
            for k in range(1, n - 1):
                a_ = q[k] - s[k] * p[k]; pi.append(pi[-1] + a_ * np.log(p[k + 1] / p[k]) + s[k] * (p[k + 1] - p[k]))
            PK[c, :n] = p; QK[c, :n] = q; PIK[c, :n] = pi; SK[c, :n - 1] = s; NK[c] = n
        self.PK, self.QK, self.PIK, self.SK, self.NK = PK, QK, PIK, SK, NK; self.PMAX = PK[np.arange(NC), NK - 1]; self.PIMAX = PIK[np.arange(NC), NK - 1]
        self.A, self.B = pairs[:, 0], pairs[:, 1]; self.N = len(pairs); self.Cj = np.minimum(self.PIMAX[self.A], self.PIMAX[self.B])
        # flattened per-row search keys (rank-preserving transform of log p / log pi into disjoint row intervals)
        self._pk_flat, self._pk_start = self._flat(PK); self._pi_flat, self._pi_start = self._flat(PIK)
        self.cnt = dict(pi=0, q=0, inv_iter=0)

    @staticmethod
    def _key(rows, v):
        return rows * 4096.0 + (np.clip(np.log(np.maximum(v, 1e-300)), -690, 690) + 700.0) * 2.0

    def _flat(self, M):
        NC = M.shape[0]; keys = []; start = np.zeros(NC, np.int64); off = 0
        for r in range(NC):
            v = M[r, 1:self.NK[r]]; start[r] = off; keys.append(self._key(np.full(len(v), r), v)); off += len(v)
        return np.concatenate(keys), start

    def seg(self, c, x):
        """segment index k (0 = origin segment) with PK[c,k] <= x < PK[c,k+1], clipped to the last segment."""
        k = np.searchsorted(self._pk_flat, self._key(c, x), side="right") - self._pk_start[c]
        return np.clip(k, 0, self.NK[c] - 2)

    def fpi(self, c, x):
        """forward H_c(x); nan beyond the table."""
        c = np.asarray(c); x = np.asarray(x, float); self.cnt["pi"] += x.size; k = self.seg(c, x)
        pk, qk, sk, pik = self.PK[c, k], self.QK[c, k], self.SK[c, k], self.PIK[c, k]
        with np.errstate(divide="ignore", invalid="ignore"):
            seg = pik + (qk - sk * pk) * np.log(np.where(k > 0, x / np.where(k > 0, pk, 1.0), 1.0)) + sk * (x - pk)
        out = np.where(k == 0, self.QK[c, 1] / self.PK[c, 1] * x, seg)
        return np.where(x > self.PMAX[c] * (1 + 1e-12), np.nan, out)

    def fq(self, c, x):
        c = np.asarray(c); x = np.asarray(x, float); self.cnt["q"] += x.size; k = self.seg(c, x)
        return self.QK[c, k] + self.SK[c, k] * (x - self.PK[c, k])

    def inv(self, c, pis, iters=60):
        """p_c(pi) by segment search on pi-knots + Newton in ln p (each iteration = one forward evaluation), stopped early once
        every update is below 1e-15 in ln p; rows whose residual stays above 1e-13 relative then get 200 bisection steps on the
        segment (2026-11-27: the old fixed 8 steps left up to 8.9e-6 relative error on cDFT caps; old file wcore_v1_inv8.py)."""
        c = np.asarray(c); pis = np.asarray(pis, float)
        k = np.clip(np.searchsorted(self._pi_flat, self._key(c, pis), side="right") - self._pi_start[c], 0, self.NK[c] - 2)
        p0, p1 = self.PK[c, k], self.PK[c, k + 1]; pi0, pi1 = self.PIK[c, k], self.PIK[c, k + 1]; q0, sk = self.QK[c, k], self.SK[c, k]
        henry = k == 0; out = np.where(henry, pis * self.PK[c, 1] / np.where(self.QK[c, 1] > 0, self.QK[c, 1], 1.0), 0.0)
        m = ~henry
        if m.any():
            lp0, lp1 = np.log(p0[m]), np.log(p1[m]); fr = np.clip((pis[m] - pi0[m]) / (pi1[m] - pi0[m]), 0, 1); u = lp0 + fr * (lp1 - lp0)
            a_ = q0[m] - sk[m] * p0[m]
            it = 0
            for it in range(1, iters + 1):
                ex = np.exp(u); g = pi0[m] + a_ * (u - lp0) + sk[m] * (ex - p0[m]) - pis[m]; dg = a_ + sk[m] * ex
                un = np.clip(u - g / np.where(dg > 0, dg, 1e-300), lp0, lp1); du = np.max(np.abs(un - u)) if un.size else 0.0; u = un
                if du < 1e-15: break
            self.cnt["inv_iter"] += it * int(m.sum())
            g = pi0[m] + a_ * (u - lp0) + sk[m] * (np.exp(u) - p0[m]) - pis[m]; bad = np.abs(g) > 1e-13 * np.maximum(np.abs(pis[m]), 1e-300)
            if bad.any():  # safeguard: bisection in ln p on the bracketing segment (g increasing in u)
                lo, hi = lp0[bad].copy(), lp1[bad].copy(); pb, ab, sb, tb, p0b = pi0[m][bad], a_[bad], sk[m][bad], pis[m][bad], p0[m][bad]
                for _ in range(200):
                    md = 0.5 * (lo + hi); gm = pb + ab * (md - lp0[bad]) + sb * (np.exp(md) - p0b) - tb; up = gm > 0
                    hi = np.where(up, md, hi); lo = np.where(up, lo, md)
                uu = u.copy(); uu[bad] = 0.5 * (lo + hi); u = uu; self.cnt["inv_iter"] += 200 * int(bad.sum())
            out[m] = np.exp(u)
        return np.where(pis >= self.PIMAX[c], self.PMAX[c], out)


class Index:
    """certified ln S_j(pi) envelope per candidate."""

    def __init__(self, pool, G=256):
        P = pool; self.P = P; self.G = G; N = P.N; A, B = P.A, P.B; c0 = dict(P.cnt)
        piH = np.minimum(np.minimum(P.QK[A, 1], P.QK[B, 1]), P.Cj); self.piH = piH
        self.henry = np.log((P.QK[A, 1] / P.PK[A, 1]) / (P.QK[B, 1] / P.PK[B, 1]))
        self.lpi0 = np.log(piH); self.dl = np.maximum((np.log(P.Cj) - self.lpi0) / G, 1e-300)
        grid = np.exp(self.lpi0[:, None] + self.dl[:, None] * np.arange(G + 1)[None, :]); grid[:, -1] = P.Cj; self.grid = grid
        pa = P.inv(np.repeat(A, G + 1), grid.ravel()).reshape(N, G + 1); pb = P.inv(np.repeat(B, G + 1), grid.ravel()).reshape(N, G + 1)
        self.lg = np.log(pb) - np.log(pa)
        qa = P.fq(np.repeat(A, G + 1), pa.ravel()).reshape(N, G + 1); qb = P.fq(np.repeat(B, G + 1), pb.ravel()).reshape(N, G + 1)
        qa_mn, qa_mx = np.minimum(qa[:, :-1], qa[:, 1:]), np.maximum(qa[:, :-1], qa[:, 1:]); qb_mn, qb_mx = np.minimum(qb[:, :-1], qb[:, 1:]), np.maximum(qb[:, :-1], qb[:, 1:])
        jj = np.arange(N)
        for cur, mn, mx in ((A, qa_mn, qa_mx), (B, qb_mn, qb_mx)):
            kpi = P.PIK[cur, 1:]; kq = P.QK[cur, 1:]
            with np.errstate(divide="ignore", invalid="ignore"):
                b = np.floor((np.log(kpi) - self.lpi0[:, None]) / self.dl[:, None])
            ok = np.isfinite(b) & (b >= 0) & (b < G) & (kpi > grid[:, :1]) & (kpi < P.Cj[:, None]); b = np.where(ok, b, 0).astype(np.int64)
            r = np.broadcast_to(jj[:, None], b.shape)[ok]; bb = b[ok]; v = kq[ok]
            np.minimum.at(mn, (r, bb), v); np.maximum.at(mx, (r, bb), v)
        with np.errstate(divide="ignore"):
            self.dmin = 1 / qb_mx - 1 / qa_mn; self.dmax = 1 / qb_mn - 1 / qa_mx
        self.h = grid[:, 1:] - grid[:, :-1]
        up = self._tent_hi(self.lg[:, :-1], self.lg[:, 1:], self.h, self.dmin, self.dmax, 0 * self.h, self.h)
        lo = self._tent_lo(self.lg[:, :-1], self.lg[:, 1:], self.h, self.dmin, self.dmax, 0 * self.h, self.h)
        self.TMX = [up]; self.TMN = [lo]; s = 1
        while (1 << s) <= G:
            w = 1 << (s - 1); self.TMX.append(np.maximum(self.TMX[-1][:, :-w], self.TMX[-1][:, w:])); self.TMN.append(np.minimum(self.TMN[-1][:, :-w], self.TMN[-1][:, w:])); s += 1
        self.build_cost = {k: P.cnt[k] - c0[k] for k in P.cnt}
        self.bytes = int(sum(t.nbytes for t in self.TMX + self.TMN) + self.lg.nbytes + self.dmin.nbytes + self.dmax.nbytes + self.grid.nbytes)

    @staticmethod
    def _tent_hi(l0, l1, h, m, M, t1, t2):
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            tk = np.where(M > m, (l1 - l0 - m * h) / (M - m), t2); t = np.clip(tk, t1, t2)
            return np.fmax(np.minimum(l0 + M * t, l1 - m * (h - t)), -np.inf)

    @staticmethod
    def _tent_lo(l0, l1, h, m, M, t1, t2):
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            tk = np.where(M > m, (M * h - (l1 - l0)) / (M - m), t1); t = np.clip(tk, t1, t2)
            return np.maximum(l0 + m * t, l1 - M * (h - t))

    def _rmq(self, idx, i0, i1):
        """max/min of whole-bin envelopes over bins i0..i1 (i0 <= i1)."""
        n = i1 - i0 + 1; s = np.floor(np.log2(np.maximum(n, 1))).astype(int); mx = np.empty(len(idx)); mn = np.empty(len(idx))
        for sv in np.unique(s):
            m = s == sv; w = 1 << sv
            mx[m] = np.maximum(self.TMX[sv][idx[m], i0[m]], self.TMX[sv][idx[m], i1[m] - w + 1]); mn[m] = np.minimum(self.TMN[sv][idx[m], i0[m]], self.TMN[sv][idx[m], i1[m] - w + 1])
        return mn, mx

    def _tent_range(self, idx, b, t1, t2):
        l0, l1, h, m, M = self.lg[idx, b], self.lg[idx, b + 1], self.h[idx, b], self.dmin[idx, b], self.dmax[idx, b]
        hi = np.maximum(self._tent_hi(l0, l1, h, m, M, t1, t2), np.maximum(self._tent_hi(l0, l1, h, m, M, t1, t1), self._tent_hi(l0, l1, h, m, M, t2, t2)))
        lo = np.minimum(self._tent_lo(l0, l1, h, m, M, t1, t2), np.minimum(self._tent_lo(l0, l1, h, m, M, t1, t1), self._tent_lo(l0, l1, h, m, M, t2, t2)))
        return lo, hi

    def range(self, idx, L, U):
        """certified [min, max] of ln S_j over pi in [L, U] (pi units), vectorised over candidates idx."""
        idx = np.asarray(idx); G = self.G; Cj = self.P.Cj[idx]; piH = self.piH[idx]
        L = np.clip(L, 0, Cj); U = np.clip(np.maximum(U, L), 0, Cj)
        mn = np.full(len(idx), np.inf); mx = np.full(len(idx), -np.inf)
        below = L < piH; mn = np.where(below, np.minimum(mn, self.henry[idx]), mn); mx = np.where(below, np.maximum(mx, self.henry[idx]), mx)
        L2 = np.maximum(L, piH); act = (L2 <= U) & (U > piH) | ((L2 <= U) & ~below)
        if act.any():
            ii = np.flatnonzero(act); j = idx[ii]; l2, u2 = L2[ii], U[ii]; lp0, d = self.lpi0[j], self.dl[j]
            iL = np.clip(np.floor((np.log(l2) - lp0) / d).astype(np.int64), 0, G - 1); iU = np.clip(np.floor((np.log(u2) - lp0) / d).astype(np.int64), 0, G - 1)
            iU = np.maximum(iU, iL); g0 = self.grid[j, iL]
            same = iL == iU
            # left end bin
            lo1, hi1 = self._tent_range(j, iL, np.clip(l2 - g0, 0, self.h[j, iL]), np.where(same, np.clip(u2 - g0, 0, self.h[j, iL]), self.h[j, iL]))
            a_mn, a_mx = lo1, hi1
            if (~same).any():
                s_ = ~same; g1 = self.grid[j[s_], iU[s_]]
                lo2, hi2 = self._tent_range(j[s_], iU[s_], np.zeros(s_.sum()), np.clip(u2[s_] - g1, 0, self.h[j[s_], iU[s_]]))
                a_mn[s_] = np.minimum(a_mn[s_], lo2); a_mx[s_] = np.maximum(a_mx[s_], hi2)
                mid = s_ & (iU - iL >= 2)
                if mid.any():
                    lo3, hi3 = self._rmq(j[mid], iL[mid] + 1, iU[mid] - 1); a_mn[mid] = np.minimum(a_mn[mid], lo3); a_mx[mid] = np.maximum(a_mx[mid], hi3)
            mn[ii] = np.minimum(mn[ii], a_mn); mx[ii] = np.maximum(mx[ii], a_mx)
        return mn, mx


def fsafe(P, c, x):
    ok = (x > 0) & (x <= P.PMAX[c]); v = P.fpi(c[ok], x[ok]); out = np.full(x.shape, np.nan); out[ok] = v; return out


def box_bounds(P, I, act, f1n, f1x, f2n, f2x, rn, rx, Lp=None, Up=None, R=2):
    """seed-free sandwich potential bracket over a condition box + R forward-only refinements; returns (lo, up, L, U) of ln S."""
    A, B = P.A[act], P.B[act]; n = len(act)
    L = np.fmax(fsafe(P, A, np.full(n, f1n)), fsafe(P, B, np.full(n, f2n))); L = np.where(np.isfinite(L), L, P.Cj[act])
    Ua = fsafe(P, A, np.full(n, 2 * f1x)); Ub = fsafe(P, B, np.full(n, 2 * f2x))
    U = np.minimum(P.Cj[act], np.where(np.isfinite(Ua) & np.isfinite(Ub), np.maximum(Ua, Ub), np.inf))
    if Lp is not None:
        L = np.maximum(L, Lp); U = np.minimum(U, Up)
    U = np.maximum(U, L); lo, up = I.range(act, L, U)
    for _ in range(R):
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            el, eu = np.exp(np.clip(lo, -700, 700)), np.exp(np.clip(up, -700, 700))
            x1l = el * rn / (1 + el * rn); x1u = np.where(np.isinf(eu), 1.0, eu * rx / (1 + eu * rx))
            c1 = fsafe(P, A, f1n / x1u); c2 = fsafe(P, B, f2n / (1 - x1l)); c3 = fsafe(P, A, f1x / np.maximum(x1l, 1e-300)); c4 = fsafe(P, B, f2x / np.maximum(1 - x1u, 1e-300))
        L = np.fmax(L, np.fmax(c1, c2)); U = np.maximum(np.fmin(U, np.fmin(c3, c4)), L)
        lo2, up2 = I.range(act, L, U); lo, up = np.maximum(lo, lo2), np.minimum(up, up2)
    return lo, up, L, U


def dext(P, idx, s, zlo, zhi):
    """exact [min, max] of D_{j,s}(z) = H_a(z) - H_b(s z) over [zlo, zhi] (+inf beyond a's table, -inf beyond b's)."""
    A, B = P.A[idx], P.B[idx]; pa, pb = P.PMAX[A], P.PMAX[B] / s; n = len(idx)
    ub = np.minimum(zhi, pb); posinf = (ub > pa) & (ub >= zlo); ua = np.minimum(zhi, pa); neginf = (ua > pb) & (ua >= zlo)
    hi = np.minimum(zhi, np.minimum(pa, pb)); fin = zlo <= hi
    pts = np.concatenate([np.full((n, 1), zlo), P.PK[A], P.PK[B] / s, hi[:, None]], 1)
    pts = np.where((pts >= zlo) & (pts <= hi[:, None]), pts, np.nan); pts = np.sort(pts, 1); m = pts.shape[1]
    rows = np.repeat(np.arange(n), m); flat = pts.ravel(); ok = np.isfinite(flat); gq = np.full(flat.shape, np.nan)
    gq[ok] = P.fq(A[rows[ok]], flat[ok]) - P.fq(B[rows[ok]], s * flat[ok]); gq = gq.reshape(n, m)
    z0, z1, g0, g1 = pts[:, :-1], pts[:, 1:], gq[:, :-1], gq[:, 1:]
    with np.errstate(invalid="ignore", divide="ignore"):
        # sign change OR exact zero at a merged knot (pattern +,0,- found by GPT r3); g0 == g1 == 0 is a plateau (D constant)
        cross = np.isfinite(z0) & np.isfinite(z1) & (g0 * g1 <= 0) & (g0 != g1); zz = np.where(cross, z0 + (z1 - z0) * g0 / (g0 - g1), np.nan)
    cand = np.concatenate([np.full((n, 1), zlo), hi[:, None], zz], 1); cand = np.where(fin[:, None], cand, np.nan)
    r2 = np.repeat(np.arange(n), cand.shape[1]); cf = cand.ravel(); okc = np.isfinite(cf); dv = np.full(cf.shape, np.nan)
    dv[okc] = P.fpi(A[r2[okc]], cf[okc]) - P.fpi(B[r2[okc]], s * cf[okc]); dv = dv.reshape(n, -1)
    dmin = np.where(fin, np.min(np.where(np.isfinite(dv), dv, np.inf), 1), np.inf); dmax = np.where(fin, np.max(np.where(np.isfinite(dv), dv, -np.inf), 1), -np.inf)
    return np.where(neginf, -np.inf, dmin), np.where(posinf, np.inf, dmax)


def engine(P):
    sys.path.insert(0, str(ROOT / "code/bench")); import bench_single as bs  # noqa: E402
    return bs.tk.IASTEngine(P.curves, P.pairs.tolist())


WINDOWS = {  # (P0, P1) bar, (y0, y1) mole fraction of component a, y coordinate
    "near": ((0.3, 1.4), (0.12, 0.28), "lin"), "far": ((0.1, 4.0), (0.02, 0.70), "lin"),
    "feed": ((1.0, 5.0), (0.003, 0.5), "log"), "onebar": ((0.8, 1.25), (0.003, 0.5), "log")}


def ymap(c, ycoord):
    return np.exp(c) if ycoord == "log" else c


def yinv(y, ycoord):
    return np.log(y) if ycoord == "log" else y
