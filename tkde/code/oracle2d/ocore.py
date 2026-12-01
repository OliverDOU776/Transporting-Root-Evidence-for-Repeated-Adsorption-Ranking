"""Independent oracle core (oracle2d): PWL isotherm interpolation, spreading pressure, converged inverses, caps,
row maps v_j(z) = p_b(H_a(z)), roots Z_j(f), Top_k, and a high-precision Decimal twin for spot checks.

Written from the task definitions only (does not import or read the operator's code).
Conventions: knots p_1 < ... < p_n, loadings q_1..q_n, origin (0, 0) prepended; Henry segment q = (q_1/p_1) x on [0, p_1].
H(x) = int_0^x q(t)/t dt; on segment k (p_k <= x <= p_{k+1}, slope s_k):
  H = H_k + q_k ln(x/p_k) + s_k p_k (r - 1 - ln r), r = x/p_k   (algebraically equal to the task's closed form,
  evaluated with log1p and a series for t - log1p(t) to avoid cancellation).
Linear prefix: v_j(z) = c_j z exactly on [0, zL_j] (c_j = K_a/K_b, zL_j found by exact rational comparison of
q_a(z) and q_b(c_j z)); used for closed-form roots so that rows with equal c_j tie bitwise there.
"""
import math, sys
from fractions import Fraction as Fr
from decimal import Decimal, getcontext, localcontext
import numpy as np

# release edit: the frozen file hard-coded the absolute project path of the original host here
R = str(__import__("pathlib").Path(__file__).resolve().parents[2])
EPS = float(np.finfo(float).eps)
SPAN = 128.0


def phi(t):
    """t - log1p(t), accurate for small |t| (Horner series for |t| < 0.1)."""
    t = np.asarray(t, dtype=float)
    out = np.empty_like(t)
    sm = np.abs(t) < 0.1
    if sm.any():
        ts = t[sm]
        acc = np.zeros_like(ts)
        for n in range(22, 1, -1):  # sum_{n>=2} (-1)^n t^n / n = t^2 * sum (-1)^n t^(n-2)/n
            acc = acc * ts + ((-1.0) ** n) / n
        out[sm] = acc * ts * ts
    lg = ~sm
    if lg.any():
        tl = t[lg]
        out[lg] = tl - np.log1p(tl)
    return out


class Curves:
    def __init__(self, curves):
        self.nc = len(curves)
        cnt = np.array([len(c["p"]) for c in curves], dtype=np.int64)
        off = np.zeros(self.nc, dtype=np.int64)
        off[1:] = np.cumsum(cnt)[:-1]
        self.cnt, self.off, self.last = cnt, off, off + cnt - 1
        P = np.concatenate([np.asarray(c["p"], float) for c in curves])
        Q = np.concatenate([np.asarray(c["q"], float) for c in curves])
        assert np.all(P > 0) and np.all(Q > 0)
        self.P, self.Q = P, Q
        self.cid = np.repeat(np.arange(self.nc), cnt)
        S = np.zeros_like(P)
        H = np.zeros_like(P)
        for c in range(self.nc):
            o, n = off[c], cnt[c]
            p, q = P[o:o + n], Q[o:o + n]
            if n > 1:
                assert np.all(np.diff(p) > 0)
                s = np.diff(q) / np.diff(p)
                S[o:o + n - 1] = s
                t = (p[1:] - p[:-1]) / p[:-1]
                inc = q[:-1] * np.log1p(t) + s * p[:-1] * phi(t)
                h = np.empty(n)
                h[0] = q[0]
                acc = q[0]
                for i in range(n - 1):
                    acc = acc + inc[i]
                    h[i + 1] = acc
                H[o:o + n] = h
            else:
                H[o] = q[0]
        assert np.all(np.diff(H)[np.diff(self.cid) == 0] > 0)
        self.S, self.H = S, H
        self.K = Q[off] / P[off]
        self.KEYP = self.cid * SPAN + np.log(P)
        self.KEYH = self.cid * SPAN + np.log(H)
        assert np.all(np.diff(self.KEYP) > 0) and np.all(np.diff(self.KEYH) > 0)
        self.Hend = H[self.last]
        self.Pend = P[self.last]

    def _seg(self, cc, x, keyarr, val):
        """global index g of the largest knot with val[g] <= x within curve cc, or off-1 if x < val[off]."""
        lx = np.log(np.maximum(x, 1e-300))
        key = cc * SPAN + np.clip(lx, -60.0, 60.0)
        g = np.searchsorted(keyarr, key, side="right") - 1
        lo = self.off[cc] - 1
        hi = self.last[cc]
        g = np.clip(g, lo, hi)
        n = len(val)
        for _ in range(64):
            m1 = (g >= self.off[cc]) & (x < val[np.clip(g, 0, n - 1)])
            g = np.where(m1, g - 1, g)
            m2 = (g < hi) & (x >= val[np.clip(g + 1, 0, n - 1)])
            g = np.where(m2, g + 1, g)
            if not (m1.any() or m2.any()):
                break
        else:
            raise RuntimeError("segment search did not settle")
        return g

    def seg_p(self, cc, x):
        return self._seg(cc, x, self.KEYP, self.P)

    def seg_h(self, cc, h):
        return self._seg(cc, h, self.KEYH, self.H)

    def Hx(self, cc, x, g=None):
        cc = np.asarray(cc); x = np.asarray(x, float)
        if g is None:
            g = self.seg_p(cc, x)
        hen = g < self.off[cc]
        gg = np.where(hen, self.off[cc], g)
        p = self.P[gg]
        t = (x - p) / p
        out = self.H[gg] + self.Q[gg] * np.log1p(np.maximum(t, -0.5)) + self.S[gg] * p * phi(t)
        return np.where(hen, self.K[cc] * x, out)

    def qx(self, cc, x, g=None):
        cc = np.asarray(cc); x = np.asarray(x, float)
        if g is None:
            g = self.seg_p(cc, x)
        hen = g < self.off[cc]
        gg = np.where(hen, self.off[cc], g)
        out = self.Q[gg] + self.S[gg] * (x - self.P[gg])
        return np.where(hen, self.K[cc] * x, out)

    def pinv(self, cc, h, stats=None):
        """converged inverse of H on [0, H_end]; values above H_end are clamped to the end knot (flagged)."""
        cc = np.asarray(cc); h = np.asarray(h, float)
        over = h > self.Hend[cc]
        if stats is not None and over.any():
            stats["pinv_over"] = stats.get("pinv_over", 0) + int(over.sum())
            stats["pinv_over_maxrel"] = max(stats.get("pinv_over_maxrel", 0.0),
                                            float(np.max((h[over] - self.Hend[cc][over]) / self.Hend[cc][over])))
        h = np.minimum(h, self.Hend[cc])
        g = self.seg_h(cc, h)
        hen = g < self.off[cc]
        out = np.empty(h.shape)
        if hen.any():
            o = self.off[cc[hen]]
            out[hen] = h[hen] * self.P[o] / self.Q[o]
        at_end = (~hen) & (g == self.last[cc])
        if at_end.any():
            out[at_end] = self.P[g[at_end]]
        m = (~hen) & (~at_end)
        if m.any():
            gm = g[m]
            p0, q0, s0, h0 = self.P[gm], self.Q[gm], self.S[gm], self.H[gm]
            p1, h1 = self.P[gm + 1], self.H[gm + 1]
            D = h[m] - h0
            tmax = (p1 - p0) / p0
            sp = s0 * p0
            lo = np.zeros_like(D); hi = tmax.copy()
            t = tmax * np.clip(D / (h1 - h0), 0.0, 1.0)
            act = np.ones(D.shape, bool)
            for it in range(200):
                ia = np.nonzero(act)[0]
                if ia.size == 0:
                    break
                ta = t[ia]
                F = q0[ia] * np.log1p(ta) + sp[ia] * phi(ta) - D[ia]
                dF = (q0[ia] + sp[ia] * ta) / (1.0 + ta)
                lo[ia] = np.where(F < 0, ta, lo[ia])
                hi[ia] = np.where(F > 0, ta, hi[ia])
                tn = ta - F / dF
                small = np.abs(tn - ta) <= 4 * EPS * np.maximum(np.abs(ta), 1e-300)
                conv = (F == 0) | small | (hi[ia] - lo[ia] <= 2 * EPS * hi[ia])
                outb = ~((tn > lo[ia]) & (tn < hi[ia]))
                tn = np.where(outb & ~small, 0.5 * (lo[ia] + hi[ia]), tn)
                tn = np.where(F == 0, ta, tn)
                t[ia] = np.where(conv, np.clip(np.where(small, tn, ta), 0.0, tmax[ia]), tn)
                act[ia[conv]] = False
            else:
                if stats is not None:
                    stats["pinv_noconv"] = stats.get("pinv_noconv", 0) + int(act.sum())
            out[m] = p0 + p0 * t
        return out


class Pool2:
    def __init__(self, curves, pairs):
        self.cv = Curves(curves)
        self.curves = curves
        pairs = np.asarray(pairs, dtype=np.int64)
        self.A, self.B = pairs[:, 0].copy(), pairs[:, 1].copy()
        self.N = len(pairs)
        cv = self.cv
        Ha, Hb = cv.Hend[self.A], cv.Hend[self.B]
        self.C = np.minimum(Ha, Hb)
        U = np.empty(self.N); vU = np.empty(self.N)
        ma = Ha <= Hb
        U[ma] = cv.Pend[self.A[ma]]
        vU[ma] = np.where(Ha[ma] == Hb[ma], cv.Pend[self.B[ma]], cv.pinv(self.B[ma], self.C[ma]))
        U[~ma] = cv.pinv(self.A[~ma], self.C[~ma])
        vU[~ma] = cv.Pend[self.B[~ma]]
        self.U, self.vU = U, vU
        self.st = {}
        self._linear_prefix()

    def _linear_prefix(self):
        """exact c_j = K_a/K_b and zL_j = sup{z: q_a(t) = q_b(c_j t) on [0, z]}; classes of equal c_j."""
        cl = {}
        self.cF = []
        zl = np.empty(self.N)
        cfl = np.empty(self.N)
        cls = np.empty(self.N, dtype=np.int64)
        for j in range(self.N):
            ca, cb = self.curves[self.A[j]], self.curves[self.B[j]]
            c = (Fr(ca["q"][0]) * Fr(cb["p"][0])) / (Fr(ca["p"][0]) * Fr(cb["q"][0]))
            self.cF.append(c)
            cls[j] = cl.setdefault(c, len(cl))
            cfl[j] = float(c)
            zl[j] = float(self._zl_exact(ca, cb, c))
        self.c = cfl
        # canonical float per class (identical float for identical rational)
        self.cls = cls
        counts = np.bincount(cls)
        self.cls_shared = counts[cls] > 1
        self.zL = np.minimum(zl, self.U)

    @staticmethod
    def _zl_exact(ca, cb, c):
        pa = [Fr(0)] + [Fr(x) for x in ca["p"]]; qa = [Fr(0)] + [Fr(x) for x in ca["q"]]
        pb = [Fr(0)] + [Fr(x) for x in cb["p"]]; qb = [Fr(0)] + [Fr(x) for x in cb["q"]]

        def ev(p, q, x):
            # PWL with origin, x within [0, p[-1]]
            lo, hi = 0, len(p) - 1
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if p[mid] <= x: lo = mid
                else: hi = mid
            return q[lo] + (q[hi] - q[lo]) * (x - p[lo]) / (p[hi] - p[lo])
        zmax = min(pa[-1], pb[-1] / c)
        zH = min(pa[1], pb[1] / c)
        bps = sorted({x for x in pa[1:] if zH < x <= zmax} | {x / c for x in pb[1:] if zH < x / c <= zmax})
        zl = zH
        for z in bps:
            if ev(pa, qa, z) == ev(pb, qb, c * z):
                zl = z
            else:
                break
        return zl

    # ---------------- row maps ----------------
    def v(self, j, z, need_q=False):
        j = np.asarray(j); z = np.asarray(z, float)
        cv = self.cv
        a, b = self.A[j], self.B[j]
        lin = z <= self.zL[j]
        ga = cv.seg_p(a, z)
        h = cv.Hx(a, z, ga)
        vv = cv.pinv(b, h, self.st)
        vv = np.where(lin, self.c[j] * z, vv)
        if not need_q:
            return vv
        qa = cv.qx(a, z, ga)
        qb = cv.qx(b, vv)
        return vv, qa, qb

    def supported(self, j, f1, f2):
        return f1 / self.U[j] + f2 / self.vU[j] <= 1.0

    def roots(self, j, f1, f2):
        """Z_j(f) for supported (j, f) element-wise (caller guarantees support). Converged safeguarded Newton in z
        with a final two-sided bracket check; closed form on the linear prefix."""
        j = np.asarray(j, dtype=np.int64); f1 = np.asarray(f1, float); f2 = np.asarray(f2, float)
        CH = 1_000_000
        if j.size > CH:  # bound memory: element-wise, so chunking does not change any value
            return np.concatenate([self.roots(j[s:s + CH], f1[s:s + CH], f2[s:s + CH]) for s in range(0, j.size, CH)])
        Z = np.empty(j.shape)
        zlin = f1 + f2 / self.c[j]
        lin = zlin <= self.zL[j]
        Z[lin] = zlin[lin]
        idx = np.nonzero(~lin)[0]
        if idx.size == 0:
            return Z
        jj, a1, a2 = j[idx], f1[idx], f2[idx]
        U = self.U[jj]
        lo = np.maximum(a1, self.zL[jj])
        hi = U.copy()
        # G(hi) <= 1 by support; G(lo) > 1
        z = hi.copy()
        act = np.ones(idx.size, bool)
        res = np.empty(idx.size)
        for it in range(200):
            ia = np.nonzero(act)[0]
            if ia.size == 0:
                break
            za = z[ia]
            vv, qa, qb = self.v(jj[ia], za, need_q=True)
            G = a1[ia] / za + a2[ia] / vv
            dG = -(a1[ia] / za + (a2[ia] / vv) * (qa / qb)) / za
            gt = G > 1.0
            lo[ia] = np.where(gt, np.maximum(lo[ia], za), lo[ia])
            hi[ia] = np.where(~gt, np.minimum(hi[ia], za), hi[ia])
            zn = za - (G - 1.0) / dG
            small = np.abs(zn - za) <= 2 * EPS * za
            tight = (hi[ia] - lo[ia]) <= 4 * EPS * hi[ia]
            outb = ~((zn > lo[ia]) & (zn < hi[ia]))
            zn = np.where(outb, 0.5 * (lo[ia] + hi[ia]), zn)
            conv = small | tight | (G == 1.0)
            z[ia] = np.where(conv, za, zn)
            act[ia[conv]] = False
        else:
            self.st["root_noconv"] = self.st.get("root_noconv", 0) + int(act.sum())
        # two-sided verification: G(z(1-d)) > 1 >= G(z(1+d)); anything not verified at d <= 32 ulp is re-solved by
        # plain bisection on its bracket [lo, hi] (invariant G(lo) > 1 >= G(hi)), which always converges
        def verify(m, ladder):
            okm = np.zeros(m.size, bool)
            for d in ladder:
                r = np.nonzero(~okm)[0]
                if r.size == 0:
                    break
                mm = m[r]
                zm = np.maximum(z[mm] * (1 - d), a1[mm] * (1 + EPS))
                zp = np.minimum(z[mm] * (1 + d), U[mm])
                Gm = a1[mm] / zm + a2[mm] / self.v(jj[mm], zm)
                Gp = a1[mm] / zp + a2[mm] / self.v(jj[mm], zp)
                good = (Gm > 1.0) & ((Gp <= 1.0) | (zp >= U[mm]))
                okm[r[good]] = True
                if d > 4 * EPS and good.any():
                    key = "root_bracket_%.0e" % d
                    self.st[key] = self.st.get(key, 0) + int(good.sum())
            return okm
        allm = np.arange(idx.size)
        ok = verify(allm, (4 * EPS, 32 * EPS))
        bad = np.nonzero(~ok)[0]
        if bad.size:
            self.st["root_bisect_fallback"] = self.st.get("root_bisect_fallback", 0) + int(bad.size)
            bl, bh = lo[bad].copy(), hi[bad].copy()
            for _ in range(300):
                act = (bh - bl) > 2 * EPS * bh
                if not act.any():
                    break
                zmid = 0.5 * (bl + bh)
                Gm = a1[bad] / zmid + a2[bad] / self.v(jj[bad], zmid)
                gt = Gm > 1.0
                bl = np.where(act & gt, zmid, bl); bh = np.where(act & ~gt, zmid, bh)
            z[bad] = bh
            ok2 = verify(bad, (4 * EPS, 32 * EPS, 256 * EPS))
            ok[bad[ok2]] = True
        if (~ok).any():
            self.st["root_unverified"] = self.st.get("root_unverified", 0) + int((~ok).sum())
            ex = self.st.setdefault("root_unverified_ex", [])
            for t in np.nonzero(~ok)[0][:max(0, 20 - len(ex))]:
                ex.append([int(jj[t]), float(a1[t]), float(a2[t]), float(z[t]), float(lo[t]), float(hi[t])])
        Z[idx] = z
        return Z

    def zmat(self, rows, F1, F2):
        """matrix Z[p, r] for points p and rows r (inf where unsupported)."""
        rows = np.asarray(rows, dtype=np.int64)
        F1 = np.asarray(F1, float); F2 = np.asarray(F2, float)
        J = np.broadcast_to(rows[None, :], (F1.size, rows.size)).ravel()
        f1 = np.repeat(F1, rows.size); f2 = np.repeat(F2, rows.size)
        sup = self.supported(J, f1, f2)
        Zf = np.full(J.shape, np.inf)
        if sup.any():
            Zf[sup] = self.roots(J[sup], f1[sup], f2[sup])
        return Zf.reshape(F1.size, rows.size)

    def topk_points(self, F1, F2, k, rows=None, chunk=400000):
        """exact-definition Top_k over `rows` (default all) at each point; returns list of answer tuples."""
        rows = np.arange(self.N) if rows is None else np.asarray(rows, dtype=np.int64)
        out = []
        per = max(1, chunk // max(1, rows.size))
        for s in range(0, len(F1), per):
            Zm = self.zmat(rows, F1[s:s + per], F2[s:s + per])
            order = np.argsort(Zm, axis=1, kind="stable")
            for r in range(Zm.shape[0]):
                ns = int(np.isfinite(Zm[r]).sum())
                if ns < k:
                    out.append(("UNDERFILL",) + tuple(sorted(int(x) for x in rows[order[r, :ns]])))
                else:
                    out.append(tuple(sorted(int(x) for x in rows[order[r, :k]])))
        return out

    def gap_report(self, f1, f2, k):
        """float Z of all rows at f; relative gap between k-th and (k+1)-th, near-tie rows and support margins."""
        Zm = self.zmat(np.arange(self.N), np.array([f1]), np.array([f2]))[0]
        order = np.argsort(Zm, kind="stable")
        ns = int(np.isfinite(Zm).sum())
        marg = f1 / self.U + f2 / self.vU - 1.0
        rep = {"n_supported": ns, "min_abs_support_margin": float(np.min(np.abs(marg)))}
        if ns > k:
            zk, zk1 = Zm[order[k - 1]], Zm[order[k]]
            rep["Zk"] = float(zk); rep["Zk1"] = float(zk1); rep["rel_gap_k_k1"] = float((zk1 - zk) / zk)
            rep["row_k"] = int(order[k - 1]); rep["row_k1"] = int(order[k])
        return rep, Zm, marg


# ---------------- high-precision twin (Decimal) ----------------
class MP:
    def __init__(self, pool, prec=60):
        self.pool = pool
        self.prec = prec
        getcontext().prec = prec
        self.cache = {}

    def _curve(self, c):
        if c in self.cache:
            return self.cache[c]
        cur = self.pool.curves[c]
        p = [Decimal(0)] + [Decimal(x) for x in cur["p"]]
        q = [Decimal(0)] + [Decimal(x) for x in cur["q"]]
        H = [Decimal(0), q[1]]
        for k in range(1, len(p) - 1):
            s = (q[k + 1] - q[k]) / (p[k + 1] - p[k])
            H.append(H[-1] + (q[k] - s * p[k]) * (p[k + 1] / p[k]).ln() + s * (p[k + 1] - p[k]))
        self.cache[c] = (p, q, H)
        return self.cache[c]

    def H(self, c, x):
        p, q, H = self._curve(c)
        if x <= p[1]:
            return q[1] / p[1] * x
        k = 1
        while k + 1 < len(p) and p[k + 1] < x:
            k += 1
        k = min(k, len(p) - 2) if len(p) > 2 else 1
        if len(p) == 2:
            raise ValueError("beyond domain")
        s = (q[k + 1] - q[k]) / (p[k + 1] - p[k])
        return H[k] + (q[k] - s * p[k]) * (x / p[k]).ln() + s * (x - p[k])

    def q(self, c, x):
        p, q, H = self._curve(c)
        if x <= p[1]:
            return q[1] / p[1] * x
        k = 1
        while k + 1 < len(p) - 1 and p[k + 1] < x:
            k += 1
        return q[k] + (q[k + 1] - q[k]) / (p[k + 1] - p[k]) * (x - p[k])

    def pinv(self, c, h):
        p, q, H = self._curve(c)
        if h <= H[1]:
            return h * p[1] / q[1]
        k = 1
        while k + 1 < len(p) - 1 and H[k + 1] < h:
            k += 1
        lo, hi = p[k], p[k + 1]
        x = lo + (hi - lo) * (h - H[k]) / (H[k + 1] - H[k])
        tol = Decimal(10) ** (-(self.prec - 5))
        for it in range(2000):
            F = self.H(c, x) - h
            if F > 0: hi = x
            else: lo = x
            if hi - lo <= tol * hi or F == 0:
                return x
            xn = x - F / (self.q(c, x) / x)
            if not (lo < xn < hi) or it % 3 == 2:
                xn = (lo + hi) / 2
            if abs(xn - x) <= tol * x:
                xm, xp = xn * (1 - 4 * tol), xn * (1 + 4 * tol)
                if xm > lo and self.H(c, xm) - h < 0: lo = xm
                if xp < hi and self.H(c, xp) - h >= 0: hi = xp
                if hi - lo <= 16 * tol * hi:
                    return (lo + hi) / 2
                xn = (lo + hi) / 2
            x = xn
        raise RuntimeError("Decimal inverse did not converge")

    def caps(self, j):
        P = self.pool
        a, b = int(P.A[j]), int(P.B[j])
        pa, _, Ha = self._curve(a); pb, _, Hb = self._curve(b)
        C = min(Ha[-1], Hb[-1])
        U = pa[-1] if Ha[-1] <= Hb[-1] else self.pinv(a, C)
        vU = pb[-1] if Hb[-1] <= Ha[-1] else self.pinv(b, C)
        return U, vU

    def v(self, j, z):
        P = self.pool
        return self.pinv(int(P.B[j]), self.H(int(P.A[j]), z))

    def root(self, j, f1, f2):
        """None if unsupported, else Z (Decimal) by bracketed Newton/bisection to ~prec-5 digits."""
        f1 = Decimal(f1); f2 = Decimal(f2)
        U, vU = self.caps(j)
        if f1 / U + f2 / vU > 1:
            return None
        lo, hi = f1, U
        z = (lo + hi) / 2
        tol = Decimal(10) ** (-(self.prec - 8))
        P = self.pool
        a, b = int(P.A[j]), int(P.B[j])
        def Gm1(x):
            return f1 / x + f2 / self.v(j, x) - 1
        for it in range(2000):
            vv = self.v(j, z)
            G = f1 / z + f2 / vv
            if G > 1: lo = z
            else: hi = z
            if hi - lo <= tol * hi:
                return (lo + hi) / 2
            dG = -(f1 / z + (f2 / vv) * (self.q(a, z) / self.q(b, vv))) / z
            zn = z - (G - 1) / dG
            if not (lo < zn < hi) or it % 3 == 2:
                zn = (lo + hi) / 2  # forced bisection every third step: the bracket always shrinks
            if abs(zn - z) <= tol * z:
                # accept only with a two-sided sign check (a tiny Newton step alone is not convergence)
                zm, zp = zn * (1 - 4 * tol), zn * (1 + 4 * tol)
                if zm > lo and Gm1(zm) > 0: lo = zm
                if zp < hi and Gm1(zp) <= 0: hi = zp
                if hi - lo <= 16 * tol * hi:
                    return (lo + hi) / 2
                zn = (lo + hi) / 2
            z = zn
        raise RuntimeError("Decimal root did not converge")

    def topk(self, rows, f1, f2, k):
        Z = []
        for j in rows:
            r = self.root(int(j), f1, f2)
            if r is not None:
                Z.append((r, int(j)))
        Z.sort()
        if len(Z) < k:
            return ("UNDERFILL",) + tuple(sorted(j for _, j in Z)), Z
        return tuple(sorted(j for _, j in Z[:k])), Z
