"""Certified crossing finder for D(z) = ln v_i(z) - ln v_j(z) on a z-range (independent implementation).

Per pair the range is first cut at every breakpoint of the four tables (a-knots, b-knots pulled back through
z = p_a(H_b(p_bk)), and the linear-prefix ends). On an interval, d ln v / d ln z = q_a(z) / q_b(v(z)) is enclosed with
min/max loadings over the interval (endpoints plus any knots inside, found by segment indices; inflated by 1e-13).
  * monotone (enclosure excludes 0): one zero iff the computed signs differ, else none;
  * same sign: excluded when (|D_l|-e)/slope_down + (|D_r|-e)/slope_up > width (in ln z);
  * otherwise bisect.
Intervals that reach the float resolution band (|D| <= e at both ends and the enclosure keeps D within the band) are
merged per pair and re-run with 50-digit Decimal values of D (same certified test, e = 1e-40); whatever remains is
reported as unresolved and gets one event at its midpoint. Zeros are refined by bisection to <= 2 ulp in z.
Pairs with the same exact c_j coincide on [0, min(zL_i, zL_j)] (roots tie bitwise there); the end of the
coincidence is emitted as an event (kind 'ce').
"""
import math
from decimal import Decimal
import numpy as np
from ocore import EPS

INFL = 1e-13
CE_GAP = 1e-12  # coincidence-end pairs: search starts at zE*(1+CE_GAP) (zero of D at zE itself is the 'ce' event)


class XFinder:
    def __init__(self, P, mp=None):
        self.P = P
        self.mp = mp
        cv = P.cv
        # per-row breakpoints in z within (0, U_j]
        self.bp = []
        for j in range(P.N):
            a, b = int(P.A[j]), int(P.B[j])
            U = P.U[j]
            ka = cv.P[cv.off[a]:cv.last[a] + 1]
            ka = ka[ka < U]
            hb = cv.H[cv.off[b]:cv.last[b] + 1]
            hb = hb[hb < P.C[j]]
            zb = cv.pinv(np.full(hb.size, a), hb) if hb.size else np.zeros(0)
            pts = np.concatenate([ka, zb, [P.zL[j]]])
            pts = pts[(pts > 0) & (pts < U)]
            self.bp.append(np.unique(pts))
        self.stats = dict(pairs=0, intervals=0, zeros=0, lowconf=0, bands=0, bands_resolved=0, unresolved=0,
                          coinc_end=0, coinc_full=0, flat_flag=0, max_zero_unc=0.0, dec_evals=0)
        self.unresolved_list = []

    # ---------- evaluation ----------
    def ev_row(self, rows, z):
        P = self.P; cv = P.cv
        a, b = P.A[rows], P.B[rows]
        ga = cv.seg_p(a, z)
        h = cv.Hx(a, z, ga)
        v = cv.pinv(b, h)
        lin = z <= P.zL[rows]
        v = np.where(lin, P.c[rows] * z, v)
        gb = cv.seg_p(b, v)
        qa = cv.qx(a, z, ga)
        qb = cv.qx(b, v, gb)
        # relative condition number of v w.r.t. H: d ln v / d ln H = H / q_b(v) (1 on the exact linear prefix)
        kap = np.where(lin, 1.0, h / np.maximum(qb, 1e-300))
        hen = gb < cv.off[b]
        sb = np.abs(np.where(hen, cv.K[b], cv.S[np.where(hen, cv.off[b], gb)]))
        return v, qa, qb, ga, gb, kap, sb

    def ev_pair(self, I, J, z):
        vi, qai, qbi, gai, gbi, ki, sbi = self.ev_row(I, z)
        vj, qaj, qbj, gaj, gbj, kj, sbj = self.ev_row(J, z)
        li, lj = np.log(vi), np.log(vj)
        D = li - lj
        # error bound of the computed D: log/subtraction rounding + H rounding amplified by the inverse's condition
        e = 2e-14 + 4 * EPS * (np.abs(li) + np.abs(lj)) + 16 * EPS * (ki + kj)
        # error of the computed v (relative): 16 ulp x condition + 2 ulp; q_b at the true v may differ by |slope| * dv
        dvi = (16 * EPS * ki + 2 * EPS) * vi; dvj = (16 * EPS * kj + 2 * EPS) * vj
        return dict(z=z, vi=vi, vj=vj, D=D, e=e, ki=ki, kj=kj, qai=qai, qbi=qbi, gai=gai, gbi=gbi, qaj=qaj, qbj=qbj,
                    gaj=gaj, gbj=gbj, wqi=sbi * dvi, wqj=sbj * dvj)

    def _qrange(self, cc, qL, qR, gL, gR):
        cv = self.P.cv
        lo = np.minimum(qL, qR); hi = np.maximum(qL, qR)
        d = gR - gL
        if d.size and d.max() > 0:
            for s in range(1, int(d.max()) + 1):
                m = d >= s
                if not m.any():
                    break
                g = gL[m] + s
                qq = cv.Q[g]
                lo[m] = np.minimum(lo[m], qq); hi[m] = np.maximum(hi[m], qq)
        return lo, hi

    def dbounds(self, I, J, L, Rr):
        P = self.P
        qa_lo, qa_hi = self._qrange(P.A[I], L["qai"], Rr["qai"], L["gai"], Rr["gai"])
        qb_lo, qb_hi = self._qrange(P.B[I], L["qbi"], Rr["qbi"], L["gbi"], Rr["gbi"])
        w = np.maximum(L["wqi"], Rr["wqi"]); qb_lo = qb_lo - w; qb_hi = qb_hi + w
        with np.errstate(divide="ignore", invalid="ignore"):
            Ri_lo, Ri_hi = qa_lo / qb_hi, np.where(qb_lo > 0, qa_hi / qb_lo, np.inf)
        qa_lo, qa_hi = self._qrange(P.A[J], L["qaj"], Rr["qaj"], L["gaj"], Rr["gaj"])
        qb_lo, qb_hi = self._qrange(P.B[J], L["qbj"], Rr["qbj"], L["gbj"], Rr["gbj"])
        w = np.maximum(L["wqj"], Rr["wqj"]); qb_lo = qb_lo - w; qb_hi = qb_hi + w
        with np.errstate(divide="ignore", invalid="ignore"):
            Rj_lo, Rj_hi = qa_lo / qb_hi, np.where(qb_lo > 0, qa_hi / qb_lo, np.inf)
        sl = INFL * (Ri_hi + Rj_hi)
        with np.errstate(invalid="ignore"):
            lo_, hi_ = Ri_lo - Rj_hi - sl, Ri_hi - Rj_lo + sl
        return np.nan_to_num(lo_, nan=-np.inf), np.nan_to_num(hi_, nan=np.inf)

    @staticmethod
    def _take(d, m):
        return {k: v[m] for k, v in d.items()}

    # ---------- main ----------
    def find(self, pairs, zA, zB, chunk=3000):
        """pairs: (M, 2) int with i < j; zA, zB: ranges. Returns dict (i, j) -> list of (z*, v*, kind)."""
        out = {}
        pairs = np.asarray(pairs, dtype=np.int64)
        assert len({(int(i), int(j)) for i, j in pairs}) == len(pairs), "duplicate pairs"
        assert np.all(pairs[:, 0] < pairs[:, 1])
        for s in range(0, len(pairs), chunk):
            out.update(self._find_chunk(pairs[s:s + chunk], np.asarray(zA[s:s + chunk], float),
                                        np.asarray(zB[s:s + chunk], float)))
        return out

    def _find_chunk(self, pairs, zA, zB):
        P = self.P
        res = {(int(i), int(j)): [] for i, j in pairs}
        self.stats["pairs"] += len(pairs)
        # coincidence handling
        same = P.cls[pairs[:, 0]] == P.cls[pairs[:, 1]]
        zE = np.where(same, np.minimum(P.zL[pairs[:, 0]], P.zL[pairs[:, 1]]), 0.0)
        z0 = zA.copy()
        for t in np.nonzero(same)[0]:
            i, j = int(pairs[t, 0]), int(pairs[t, 1])
            if zE[t] >= zB[t]:
                self.stats["coinc_full"] += 1
                z0[t] = zB[t]
            elif zE[t] >= zA[t]:
                res[(i, j)].append((float(zE[t]), float(P.c[i] * zE[t]), "ce"))
                self.stats["coinc_end"] += 1
                z0[t] = min(zE[t] * (1 + CE_GAP), zB[t])
        keep = z0 < zB
        # initial pieces
        PI, PJ, ZL, ZR, PIDX = [], [], [], [], []
        for t in np.nonzero(keep)[0]:
            i, j = pairs[t]
            b = np.concatenate([self.bp[i], self.bp[j]])
            b = np.unique(b[(b > z0[t]) & (b < zB[t])])
            pts = np.concatenate([[z0[t]], b, [zB[t]]])
            n = pts.size - 1
            ZL.append(pts[:-1]); ZR.append(pts[1:])
            PI.append(np.full(n, i)); PJ.append(np.full(n, j)); PIDX.append(np.full(n, t))
        if not ZL:
            return res
        I = np.concatenate(PI); J = np.concatenate(PJ); zl = np.concatenate(ZL); zr = np.concatenate(ZR)
        T = np.concatenate(PIDX)
        # left endpoint of a coincidence-end range: D(zE) = 0 exactly; evaluate normally (tiny) but it is shared
        L = self.ev_pair(I, J, zl)
        Rr = self.ev_pair(I, J, zr)
        # make shared endpoints identical values (consecutive pieces share points: recompute is deterministic)
        zeros = []  # (T, zl, zr, Dl, Dr, slope_est)
        bands = []  # (T, zl, zr)
        while I.size:
            self.stats["intervals"] += I.size
            dlo, dhi = self.dbounds(I, J, L, Rr)
            Dl, Dr, el, er = L["D"], Rr["D"], L["e"], Rr["e"]
            w = np.log(zr / zl)
            sl = Dl >= 0; sr = Dr >= 0
            mono = (dlo > 0) | (dhi < 0)
            big_l = np.abs(Dl) > el; big_r = np.abs(Dr) > er
            # monotone: decide by computed signs
            one = mono & (sl != sr)
            none_m = mono & (sl == sr)
            # same sign, both clearly away from 0
            pos = sl & sr & big_l & big_r; neg = (~sl) & (~sr) & big_l & big_r
            down = np.maximum(-dlo, 0.0); up = np.maximum(dhi, 0.0)
            with np.errstate(divide="ignore", invalid="ignore"):
                tp = (np.abs(Dl) - el) / np.where(pos, down, up) + (np.abs(Dr) - er) / np.where(pos, up, down)
            excl = (~mono) & (pos | neg) & (tp > w)
            M = np.maximum(np.abs(dlo), np.abs(dhi))
            with np.errstate(over="ignore", invalid="ignore"):
                band = (~mono) & (~excl) & (np.abs(Dl) <= el) & (np.abs(Dr) <= er) & (M * w <= el + er)
            tiny = (~mono) & (~excl) & (~band) & ((zr - zl) <= 1e-14 * zr)
            split = (~mono) & (~excl) & (~band) & (~tiny)
            if one.any():
                m = one
                zeros.append((T[m], I[m], J[m], zl[m], zr[m], Dl[m], 0.5 * (np.abs(dlo[m]) + np.abs(dhi[m]))))
            if band.any() or tiny.any():
                m = band | tiny
                bands.append((T[m], I[m], J[m], zl[m], zr[m]))
            if not split.any():
                break
            m = split
            I, J, T, zl0, zr0 = I[m], J[m], T[m], zl[m], zr[m]
            Lm, Rm = self._take(L, m), self._take(Rr, m)
            zm = 0.5 * (zl0 + zr0)
            Mid = self.ev_pair(I, J, zm)
            I = np.concatenate([I, I]); J = np.concatenate([J, J]); T = np.concatenate([T, T])
            zl = np.concatenate([zl0, zm]); zr = np.concatenate([zm, zr0])
            L = {k: np.concatenate([Lm[k], Mid[k]]) for k in Lm}
            Rr = {k: np.concatenate([Mid[k], Rm[k]]) for k in Rm}
            if I.size > 4_000_000:
                raise RuntimeError("crossing finder blow-up")
        # refine zeros
        if zeros:
            T_ = np.concatenate([x[0] for x in zeros]); I_ = np.concatenate([x[1] for x in zeros])
            J_ = np.concatenate([x[2] for x in zeros]); a = np.concatenate([x[3] for x in zeros])
            b = np.concatenate([x[4] for x in zeros]); sa = np.concatenate([x[5] for x in zeros]) >= 0
            slope = np.concatenate([x[6] for x in zeros])
            for _ in range(80):
                act = (b - a) > 2 * EPS * b
                if not act.any():
                    break
                m = (a + b) * 0.5
                Dm = self.ev_pair(I_, J_, m)["D"]
                left_same = (Dm >= 0) == sa
                a = np.where(act & left_same, m, a); b = np.where(act & ~left_same, m, b)
            zs = 0.5 * (a + b)
            E = self.ev_pair(I_, J_, zs)
            vs = np.sqrt(E["vi"] * E["vj"])
            # location uncertainty with the measured float error of D (~4e-15; 5a check), not the exclusion bound e
            eloc = 5e-15 + 2 * EPS * (np.abs(np.log(E["vi"])) + np.abs(np.log(E["vj"]))) + 4 * EPS * (E["ki"] + E["kj"])
            unc = eloc / np.maximum(slope, 1e-300)
            # near-tangent zeros: the float sign change is uncertain by e/|D'|; re-locate with Decimal signs
            for t in np.nonzero(unc > 1e-13)[0]:
                zz = self._dec_refine(int(I_[t]), int(J_[t]), float(zs[t]), float(unc[t]), bool(sa[t]))
                if zz is not None:
                    zs[t] = zz; unc[t] = 2 * EPS
                    self.stats["dec_refined"] = self.stats.get("dec_refined", 0) + 1
                else:
                    self.stats["dec_refine_fail"] = self.stats.get("dec_refine_fail", 0) + 1
            if zs.size:
                E = self.ev_pair(I_, J_, zs)
                vs = np.sqrt(E["vi"] * E["vj"])
            self.stats["max_zero_unc"] = max(self.stats["max_zero_unc"], float(unc.max()))
            for t, i, j, z, v in zip(T_, I_, J_, zs, vs):
                res[(int(i), int(j))].append((float(z), float(v), "x"))
            self.stats["zeros"] += len(zs)
        if bands:
            self._bands(bands, res)
        for k in res:
            res[k].sort()
        return res

    # ---------- resolution bands: merge per pair and redo with Decimal values ----------
    def _bands(self, bands, res):
        T_ = np.concatenate([x[0] for x in bands]); I_ = np.concatenate([x[1] for x in bands])
        J_ = np.concatenate([x[2] for x in bands]); a = np.concatenate([x[3] for x in bands])
        b = np.concatenate([x[4] for x in bands])
        o = np.lexsort((a, T_))
        T_, I_, J_, a, b = T_[o], I_[o], J_[o], a[o], b[o]
        merged = []
        for t, i, j, x, y in zip(T_, I_, J_, a, b):
            if merged and merged[-1][0] == t and merged[-1][4] >= x:
                merged[-1][4] = max(merged[-1][4], y)
            else:
                merged.append([t, int(i), int(j), x, y])
        self.stats["bands"] += len(merged)
        for t, i, j, x, y in merged:
            zs = self._dec_band(i, j, x, y)
            if zs is None:
                zmid = 0.5 * (x + y)
                v = float(self.ev_row(np.array([i]), np.array([zmid]))[0][0])
                res[(i, j)].append((zmid, v, "ur"))
                self.stats["unresolved"] += 1
                self.unresolved_list.append(dict(i=i, j=j, z_lo=float(x), z_hi=float(y)))
            else:
                self.stats["bands_resolved"] += 1
                for z in zs:
                    v = float(self.ev_row(np.array([i]), np.array([z]))[0][0])
                    res[(i, j)].append((float(z), v, "x"))
                    self.stats["zeros"] += 1

    def _decD(self, i, j, z):
        self.stats["dec_evals"] += 1
        mp = self.mp
        zd = Decimal(z)
        P = self.P
        ci, cj = P.cF[i], P.cF[j]
        vi = Decimal(ci.numerator) / Decimal(ci.denominator) * zd if z <= P.zL[i] else mp.v(i, zd)
        vj = Decimal(cj.numerator) / Decimal(cj.denominator) * zd if z <= P.zL[j] else mp.v(j, zd)
        return (vi / vj).ln()

    def _dec_refine(self, i, j, z, unc, sa):
        """bisection with Decimal signs on [z(1-4u), z(1+4u)] (u = float uncertainty); sa = sign of D left of zero."""
        if self.mp is None:
            return None
        a, b = z * (1 - 4 * unc), z * (1 + 4 * unc)
        if not ((self._decD(i, j, a) >= 0) == sa and (self._decD(i, j, b) >= 0) != sa):
            return None
        while b - a > 2 * EPS * b:
            m = 0.5 * (a + b)
            if (self._decD(i, j, m) >= 0) == sa: a = m
            else: b = m
        return 0.5 * (a + b)

    def _dec_ev_pair(self, i, j, z):
        """endpoint data for dbounds from 50-digit values (v and loadings accurate to ~1e-16 after rounding)."""
        mp, P, cv = self.mp, self.P, self.P.cv
        out = {}
        for tag, r in (("i", i), ("j", j)):
            a, b = int(P.A[r]), int(P.B[r])
            zd = Decimal(z)
            cF = P.cF[r]
            vd = Decimal(cF.numerator) / Decimal(cF.denominator) * zd if z <= P.zL[r] else mp.v(r, zd)
            vf = float(vd)
            out["v" + tag] = np.array([vf])
            out["qa" + tag] = np.array([float(mp.q(a, zd))]); out["qb" + tag] = np.array([float(mp.q(b, vd))])
            out["ga" + tag] = cv.seg_p(np.array([a]), np.array([z])); out["gb" + tag] = cv.seg_p(np.array([b]), np.array([vf]))
            out["wq" + tag] = np.array([4 * EPS * out["qb" + tag][0]])
        return out

    def _dec_band(self, i, j, x, y, maxn=4000):
        """certified recursion with Decimal D values on [x, y]; returns list of zeros or None if unresolved."""
        if self.mp is None:
            return None
        work = [(x, y, self._decD(i, j, x), self._decD(i, j, y))]
        zeros = []
        e = Decimal("1e-40")
        n = 0
        while work:
            n += 1
            if n > maxn:
                return None
            zl, zr, Dl, Dr = work.pop()
            I = np.array([i]); J = np.array([j])
            L = self._dec_ev_pair(i, j, zl); Rr = self._dec_ev_pair(i, j, zr)
            dlo, dhi = [float(u[0]) for u in self.dbounds(I, J, L, Rr)]
            w = Decimal(math.log(zr / zl)) if zr > zl else Decimal(0)
            sl, sr = Dl >= 0, Dr >= 0
            if dlo > 0 or dhi < 0:
                if sl != sr:
                    # bisection in float z with Decimal signs
                    a, b, sa = zl, zr, sl
                    while b - a > 2 * EPS * b:
                        m = 0.5 * (a + b)
                        if (self._decD(i, j, m) >= 0) == sa: a = m
                        else: b = m
                    zeros.append(0.5 * (a + b))
                continue
            if abs(Dl) > e and abs(Dr) > e and sl == sr:
                down = Decimal(max(-dlo, 0.0)); up = Decimal(max(dhi, 0.0))
                if sl:
                    tp = (abs(Dl) - e) / down + (abs(Dr) - e) / up if down > 0 and up > 0 else Decimal(1e300)
                else:
                    tp = (abs(Dl) - e) / up + (abs(Dr) - e) / down if down > 0 and up > 0 else Decimal(1e300)
                if tp > w * Decimal(1 + 1e-9):
                    continue
            if zr - zl <= 4 * EPS * zr:
                return None
            zm = 0.5 * (zl + zr)
            Dm = self._decD(i, j, zm)
            work.append((zl, zm, Dl, Dm)); work.append((zm, zr, Dm, Dr))
        return sorted(zeros)
