"""Window oracle: sound sub-box candidate filter + exact line arrangement per leaf box (independent implementation).

Coordinates: (y, s) with s = 1/P. Every support line f1/U + f2/vU = 1 and every tie line f1/z* + f2/v* = 1 becomes the
straight line s = 1/v + y (1/z - 1/v); a window sub-box [Pa, Pb] x [ya, yb] is the rectangle [ya, yb] x [1/Pb, 1/Pa].
The map (y, s) -> f = (y/s, (1-y)/s) is projective, so trapezoids map to quadrilaterals and areas are computed with
the shoelace (diagonal) formula on the mapped vertices.

Filter per box (f_lo = (Pa ya, Pa (1-yb)), f_hi = (Pb yb, Pb (1-ya))):
  mode 'stated': T = (k+1)-th smallest Z(f_hi) over rows supported at f_hi; candidates C = {a.f_lo <= 1, Z(f_lo) <= T};
                 all support lines of C and all tie lines of pairs in C.
  mode 'tight' : T = k-th smallest; C as above; sure-in rows S (supported at f_hi and at most k-1 other rows can precede
                 them anywhere in the box) are always in Top_k and contribute no lines; lines only from C'' = C - S.
  Both modes: a tie line is kept only if z* lies in [max Z_lo, min Z_hi'] of the pair (else it misses the box) and the
  line meets the box. Children use the parent's C as row universe (their filter result is then a superset of the true
  filter result, still sound).
Leaf: vertical decomposition into trapezoids, faces = components of trapezoids that share a vertical segment of length
> 1e-12 of the box height (conservative: may split a face, never merges two), Top_k evaluated at the interior point of
the largest trapezoid of each face (and of the second largest as a consistency check).
"""
import math, time
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

UF = "UNDERFILL"


def quad(win):
    P0, P1, y0, y1 = win
    return [(P0 * y0, P0 * (1 - y0)), (P0 * y1, P0 * (1 - y1)), (P1 * y1, P1 * (1 - y1)), (P1 * y0, P1 * (1 - y0))]


def quad_area(Q):
    s = 0.0
    for i in range(4):
        x1, y1 = Q[i]; x2, y2 = Q[(i + 1) % 4]
        s += x1 * y2 - x2 * y1
    return abs(s) / 2


class XCache:
    """per-window crossing cache on window-global pair ranges."""

    def __init__(self, P, X, GZlo, GZhi):
        self.P, self.X = P, X
        self.GZlo, self.GZhi = GZlo, GZhi
        self.done = np.zeros((P.N, P.N), bool)
        self.has = np.zeros((P.N, P.N), bool)
        self.xs = {}
        self.sec = 0.0

    def ensure(self, I, J):
        m = ~self.done[I, J]
        if not m.any():
            return
        I, J = I[m], J[m]
        pr = np.unique(np.stack([I, J], 1), axis=0)
        I, J = pr[:, 0], pr[:, 1]
        zA = np.maximum(self.GZlo[I], self.GZlo[J])
        zB = np.minimum(self.GZhi[I], self.GZhi[J])
        ok = zA < zB
        t0 = time.time()
        if ok.any():
            r = self.X.find(pr[ok], zA[ok], zB[ok])
            for (i, j), lst in r.items():
                if lst:
                    zs = np.array([x[0] for x in lst]); vs = np.array([x[1] for x in lst])
                    self.xs[(i, j)] = (zs, vs, [x[2] for x in lst])
                    self.has[i, j] = True
        self.sec += time.time() - t0
        self.done[I, J] = True


def arrange(c, d, ya, yb, sa, sb, tol_rel=1e-12):
    """vertical decomposition of lines s = c + d y in [ya,yb] x [sa,sb]. Returns trapezoid arrays and face labels."""
    L = len(c)
    ev = [np.array([ya, yb])]
    if L >= 2:
        m, n = np.triu_indices(L, 1)
        den = d[m] - d[n]
        nz = den != 0
        m, n, den = m[nz], n[nz], den[nz]
        yx = (c[n] - c[m]) / den
        ok = (yx > ya) & (yx < yb)
        sx = c[m[ok]] + d[m[ok]] * yx[ok]
        ok2 = (sx > sa) & (sx < sb)
        ev.append(yx[ok][ok2])
    if L >= 1:
        nz = d != 0
        for sv in (sa, sb):
            yy = (sv - c[nz]) / d[nz]
            ev.append(yy[(yy > ya) & (yy < yb)])
    Y = np.unique(np.concatenate(ev))
    ns = Y.size - 1
    ym = 0.5 * (Y[:-1] + Y[1:])
    if L:
        V = c[None, :] + d[None, :] * ym[:, None]
        inside = (V > sa) & (V < sb)
        Vs = np.where(inside, V, np.inf)
        order = np.argsort(Vs, axis=1, kind="stable")
        r = inside.sum(1)
    else:
        order = np.zeros((ns, 1), dtype=np.int64); r = np.zeros(ns, dtype=np.int64)
    cnt = r + 1
    nt = int(cnt.sum())
    slab = np.repeat(np.arange(ns), cnt)
    start = np.cumsum(cnt) - cnt
    io = np.arange(nt) - start[slab]
    Lc = max(L, 1)
    low = np.where(io == 0, -1, order[slab, np.clip(io - 1, 0, Lc - 1)])
    upp = np.where(io == r[slab], -2, order[slab, np.clip(io, 0, Lc - 1)])
    if L:
        cc = np.concatenate([c, [sa, sb]]); dd = np.concatenate([d, [0.0, 0.0]])
        li = np.where(low == -1, L, low); ui = np.where(upp == -2, L + 1, upp)
    else:
        cc = np.array([sa, sb]); dd = np.array([0.0, 0.0])
        li = np.zeros(nt, dtype=np.int64); ui = np.ones(nt, dtype=np.int64)
    yl, yr = Y[slab], Y[slab + 1]
    lo_l = cc[li] + dd[li] * yl; up_l = cc[ui] + dd[ui] * yl
    lo_r = cc[li] + dd[li] * yr; up_r = cc[ui] + dd[ui] * yr
    # interior point
    yc = ym[slab]
    sc = 0.5 * ((cc[li] + dd[li] * yc) + (cc[ui] + dd[ui] * yc))
    # mapped vertices and areas (diagonal formula on (y,s)->(y/s,(1-y)/s))
    def mp(y, s):
        return y / s, (1 - y) / s
    x1, y1 = mp(yl, lo_l); x2, y2 = mp(yr, lo_r); x3, y3 = mp(yr, up_r); x4, y4 = mp(yl, up_l)
    area = 0.5 * np.abs((x3 - x1) * (y4 - y2) - (x4 - x2) * (y3 - y1))
    # faces: merge across internal events
    H = sb - sa
    tol = tol_rel * H
    if ns > 1:
        lenr = up_r - lo_r
        cand = np.nonzero((slab < ns - 1) & (lenr > 3 * tol))[0]
        mid = 0.5 * (lo_r[cand] + up_r[cand])
        tgt = slab[cand] + 1
        key_r = np.maximum.accumulate(slab * 2.0 + (lo_l - sa) / H)  # by slab, then lower value at left end
        q = tgt * 2.0 + (mid - sa) / H
        pos = np.searchsorted(key_r, q, side="right") - 1
        pos = np.clip(pos, 0, nt - 1)
        good = (slab[pos] == tgt) & (mid - lo_l[pos] > tol) & (up_l[pos] - mid > tol)
        e1, e2 = cand[good], pos[good]
        g = coo_matrix((np.ones(e1.size), (e1, e2)), shape=(nt, nt))
        nf, lab = connected_components(g, directed=False)
    else:
        nf, lab = nt, np.arange(nt)
    return dict(Y=Y, slab=slab, low=li, upp=ui, cc=cc, dd=dd, order=order, r=r, yc=yc, sc=sc, area=area, nf=nf,
                lab=lab, nt=nt)


class WindowOracle:
    def __init__(self, P, xc, win, k, mode="tight", n0=8, CMAX=40, LMAX=24, DMAX=16, seed=0, log=None):
        self.P, self.xc, self.win, self.k, self.mode = P, xc, win, k, mode
        self.n0, self.CMAX, self.LMAX, self.DMAX = n0, CMAX, LMAX, DMAX
        self.rng = np.random.default_rng(seed)
        self.log = log or (lambda *a: None)
        self.ans = {}   # answer tuple -> [area, best_face_area, f1, f2]
        self.stats = dict(boxes=0, leaves=0, split_cmax=0, split_lmax=0, maxdepth_leaves=0, faces=0, traps=0,
                          max_lines_leaf=0, max_cpp_leaf=0, consist_checked=0, consist_viol=0, area_sum=0.0,
                          eval_points=0)
        self.viol = []
        self.samples = []  # (f1, f2, answer) for point-location full-pool checks

    # ---------- per level box computations ----------
    def _zlohi(self, boxes):
        P = self.P
        Js, F1l, F2l, F1h, F2h, B = [], [], [], [], [], []
        for bi, b in enumerate(boxes):
            u = b["univ"]
            Js.append(u); B.append(np.full(u.size, bi))
            F1l.append(np.full(u.size, b["Pa"] * b["ya"])); F2l.append(np.full(u.size, b["Pa"] * (1 - b["yb"])))
            F1h.append(np.full(u.size, b["Pb"] * b["yb"])); F2h.append(np.full(u.size, b["Pb"] * (1 - b["ya"])))
        J = np.concatenate(Js); f1l = np.concatenate(F1l); f2l = np.concatenate(F2l)
        f1h = np.concatenate(F1h); f2h = np.concatenate(F2h); Bx = np.concatenate(B)
        sl = P.supported(J, f1l, f2l); sh = P.supported(J, f1h, f2h)
        Zl = np.full(J.size, np.inf); Zh = np.full(J.size, np.inf)
        if sl.any():
            Zl[sl] = P.roots(J[sl], f1l[sl], f2l[sl])
        if sh.any():
            Zh[sh] = P.roots(J[sh], f1h[sh], f2h[sh])
        out = []
        st = np.cumsum([0] + [b["univ"].size for b in boxes])
        for bi in range(len(boxes)):
            s, e = st[bi], st[bi + 1]
            out.append((J[s:e], sl[s:e], sh[s:e], Zl[s:e], Zh[s:e]))
        return out

    def _filter(self, b, zz):
        k, P = self.k, self.P
        J, sl, sh, Zl, Zh = zz
        kk = k if self.mode == "tight" else k + 1
        zh_s = np.sort(Zh[sh])
        T = zh_s[kk - 1] if zh_s.size >= kk else np.inf
        cm = sl & (Zl <= T)
        C = J[cm]; Zlc = Zl[cm]; Zhc = Zh[cm]; shc = sh[cm]
        if self.mode == "tight":
            # sure-in: supported at f_hi and #{other candidates with Zlo <= Zhi_i} <= k-1
            zs = np.sort(Zlc)
            cntle = np.searchsorted(zs, Zhc, side="right") - 1  # others with Zlo <= Zhi_i (excluding itself)
            S = shc & (cntle <= k - 1) & np.isfinite(Zhc)
        else:
            S = np.zeros(C.size, bool)
        Zhp = np.where(shc, Zhc, P.U[C])
        if S.sum() >= k:  # k sure-in rows: the answer is constant on the box, no other row matters
            return dict(C=C, S=C[S], Cpp=C[:0], Zl=Zlc[:0], Zhp=Zhp[:0], sh=shc[:0], T=T)
        return dict(C=C, S=C[S], Cpp=C[~S], Zl=Zlc[~S], Zhp=Zhp[~S], sh=shc[~S], T=T)

    def _lines(self, b, f):
        """support and tie lines (c, d) of the box meeting its rectangle."""
        P, xc = self.P, self.xc
        Cpp, Zl, Zhp, sh = f["Cpp"], f["Zl"], f["Zhp"], f["sh"]
        cs, ds = [], []
        ns = ~sh
        if ns.any():
            j = Cpp[ns]
            w = 1.0 / P.vU[j]; u = 1.0 / P.U[j]
            cs.append(w); ds.append(u - w)
        m = Cpp.size
        if m >= 2:
            a, bb = np.triu_indices(m, 1)
            I, J = Cpp[a], Cpp[bb]
            sw = I > J
            I2 = np.where(sw, J, I); J2 = np.where(sw, I, J)
            lo = np.maximum(Zl[a], Zl[bb]); hi = np.minimum(Zhp[a], Zhp[bb])
            ok = lo <= hi
            I2, J2, lo, hi = I2[ok], J2[ok], lo[ok], hi[ok]
            hx = xc.has[I2, J2]
            for i, j, l, h in zip(I2[hx], J2[hx], lo[hx], hi[hx]):
                zs, vs, _ = xc.xs[(int(i), int(j))]
                sel = (zs >= l) & (zs <= h)
                if sel.any():
                    u = 1.0 / zs[sel]; w = 1.0 / vs[sel]
                    cs.append(w); ds.append(u - w)
        if not cs:
            return np.zeros(0), np.zeros(0)
        c = np.concatenate(cs); d = np.concatenate(ds)
        ya, yb, sa, sb = b["ya"], b["yb"], 1.0 / b["Pb"], 1.0 / b["Pa"]
        s1 = c + d * ya; s2 = c + d * yb
        meet = (np.maximum(s1, s2) > sa) & (np.minimum(s1, s2) < sb)
        c, d = c[meet], d[meet]
        if c.size > 1:
            cd = np.unique(np.stack([c, d], 1), axis=0)
            c, d = cd[:, 0], cd[:, 1]
        return c, d

    def _pairs_needed(self, f):
        Cpp, Zl, Zhp = f["Cpp"], f["Zl"], f["Zhp"]
        m = Cpp.size
        if m < 2:
            return None
        a, bb = np.triu_indices(m, 1)
        lo = np.maximum(Zl[a], Zl[bb]); hi = np.minimum(Zhp[a], Zhp[bb])
        ok = lo <= hi
        I, J = Cpp[a[ok]], Cpp[bb[ok]]
        return np.minimum(I, J), np.maximum(I, J)

    @staticmethod
    def _children(b, univ):
        Pm = math.sqrt(b["Pa"] * b["Pb"]); ymid = 0.5 * (b["ya"] + b["yb"])
        out = []
        for (Pa, Pb) in ((b["Pa"], Pm), (Pm, b["Pb"])):
            for (ya, yb) in ((b["ya"], ymid), (ymid, b["yb"])):
                out.append(dict(Pa=Pa, Pb=Pb, ya=ya, yb=yb, depth=b["depth"] + 1, univ=univ))
        return out

    # ---------- main ----------
    def run(self, univ0):
        P0, P1, y0, y1 = self.win
        n0 = self.n0
        Pe = [P0 * (P1 / P0) ** (i / n0) for i in range(n0 + 1)]; Pe[0], Pe[-1] = P0, P1
        ye = [y0 + (y1 - y0) * i / n0 for i in range(n0 + 1)]; ye[0], ye[-1] = y0, y1
        level = [dict(Pa=Pe[i], Pb=Pe[i + 1], ya=ye[j], yb=ye[j + 1], depth=0, univ=univ0)
                 for i in range(n0) for j in range(n0)]
        t0 = time.time()
        while level:
            self.stats["boxes"] += len(level)
            zz = self._zlohi(level)
            filt = [self._filter(b, z) for b, z in zip(level, zz)]
            nxt, keep = [], []
            for b, f in zip(level, filt):
                if f["Cpp"].size > self.CMAX and b["depth"] < self.DMAX:
                    nxt += self._children(b, f["C"]); self.stats["split_cmax"] += 1
                else:
                    keep.append((b, f))
            # crossings for all needed pairs of this level
            Is, Js = [], []
            for b, f in keep:
                pq = self._pairs_needed(f)
                if pq is not None:
                    Is.append(pq[0]); Js.append(pq[1])
            if Is:
                self.xc.ensure(np.concatenate(Is), np.concatenate(Js))
            leaves = []
            for b, f in keep:
                c, d = self._lines(b, f)
                if c.size > self.LMAX and b["depth"] < self.DMAX:
                    nxt += self._children(b, f["C"]); self.stats["split_lmax"] += 1
                else:
                    if b["depth"] >= self.DMAX and (c.size > self.LMAX or f["Cpp"].size > self.CMAX):
                        self.stats["maxdepth_leaves"] += 1
                    leaves.append((b, f, c, d))
            self._leaves(leaves)
            self.log(f"  level depth={level[0]['depth']} boxes={len(level)} leaves={len(leaves)} next={len(nxt)} "
                     f"faces={self.stats['faces']} xpairs={int(self.xc.done.sum())} xsec={self.xc.sec:.1f} t={time.time()-t0:.1f}s")
            level = nxt
        return self.ans

    def _leaves(self, leaves):
        if not leaves:
            return
        P, k = self.P, self.k
        geo = []
        Jf, F1, F2, blk = [], [], [], []
        for b, f, c, d in leaves:
            ya, yb, sa, sb = b["ya"], b["yb"], 1.0 / b["Pb"], 1.0 / b["Pa"]
            A = arrange(c, d, ya, yb, sa, sb)
            nf, lab, area = A["nf"], A["lab"], A["area"]
            # largest and second largest trapezoid per face
            o = np.lexsort((-area, lab))
            first = np.ones(o.size, bool); first[1:] = lab[o][1:] != lab[o][:-1]
            rep = o[first]                        # face f -> rep trapezoid (faces in label order)
            second_m = np.zeros(o.size, bool); second_m[1:] = first[:-1] & ~first[1:]
            sec = o[second_m]                     # second trapezoids of faces with >= 2
            pts = np.concatenate([rep, sec])
            yc, sc = A["yc"][pts], A["sc"][pts]
            f1, f2 = yc / sc, (1 - yc) / sc
            m = f["Cpp"].size
            geo.append((b, f, A, rep, sec, pts.size, m, c, d))
            if m:
                Jf.append(np.tile(f["Cpp"], pts.size)); F1.append(np.repeat(f1, m)); F2.append(np.repeat(f2, m))
            blk.append((pts.size, m, f1, f2))
            self.stats["leaves"] += 1; self.stats["faces"] += int(nf); self.stats["traps"] += int(A["nt"])
            self.stats["max_lines_leaf"] = max(self.stats["max_lines_leaf"], int(c.size))
            self.stats["max_cpp_leaf"] = max(self.stats["max_cpp_leaf"], int(m))
            self.stats["area_sum"] += float(area.sum())
        if Jf:
            J = np.concatenate(Jf); f1a = np.concatenate(F1); f2a = np.concatenate(F2)
            sup = P.supported(J, f1a, f2a)
            Z = np.full(J.size, np.inf)
            if sup.any():
                Z[sup] = P.roots(J[sup], f1a[sup], f2a[sup])
        else:
            Z = np.zeros(0)
        self.stats["eval_points"] += sum(x[5] for x in geo)
        pos = 0
        for (b, f, A, rep, sec, npt, m, c, d), (_, _, f1, f2) in zip(geo, blk):
            Zm = Z[pos:pos + npt * m].reshape(npt, m) if m else np.zeros((npt, 0))
            pos += npt * m
            S = [int(x) for x in f["S"]]
            kk = k - len(S)
            Cpp = f["Cpp"]
            answers = []
            if m:
                order = np.argsort(Zm, axis=1, kind="stable")
                nsup = np.isfinite(Zm).sum(1)
            for r in range(npt):
                if m == 0:
                    ans = tuple(sorted(S)) if len(S) >= k else (UF,) + tuple(sorted(S))
                elif nsup[r] < kk:
                    ans = (UF,) + tuple(sorted(S + [int(x) for x in Cpp[order[r, :nsup[r]]]]))
                else:
                    ans = tuple(sorted(S + [int(x) for x in Cpp[order[r, :max(kk, 0)]]]))
                answers.append(ans)
            nf = len(rep)
            area = A["area"]
            farea = np.bincount(A["lab"], weights=area, minlength=A["nf"])
            for fi in range(nf):
                ans = answers[fi]
                t = rep[fi]
                rec = self.ans.get(ans)
                if rec is None:
                    self.ans[ans] = [float(farea[fi]), float(area[t]), float(f1[fi]), float(f2[fi])]
                else:
                    rec[0] += float(farea[fi])
                    if area[t] > rec[1]:
                        rec[1], rec[2], rec[3] = float(area[t]), float(f1[fi]), float(f2[fi])
            # consistency: second trapezoid of the face must agree
            labs_sec = A["lab"][sec]
            rep_of_lab = {int(A["lab"][t]): i for i, t in enumerate(rep)}
            for i2, lb in enumerate(labs_sec):
                self.stats["consist_checked"] += 1
                a1 = answers[rep_of_lab[int(lb)]]; a2 = answers[nf + i2]
                if a1 != a2:
                    self.stats["consist_viol"] += 1
                    if len(self.viol) < 20:
                        self.viol.append(dict(box=[b["Pa"], b["Pb"], b["ya"], b["yb"]], a1=list(a1), a2=list(a2),
                                              f_rep=[float(f1[rep_of_lab[int(lb)]]), float(f2[rep_of_lab[int(lb)]])],
                                              f_sec=[float(f1[nf + i2]), float(f2[nf + i2])]))
            # random point-location samples for the full-pool check
            ya, yb, sa, sb = b["ya"], b["yb"], 1.0 / b["Pb"], 1.0 / b["Pa"]
            for _ in range(1 if nf == 1 else 2):
                y = self.rng.uniform(ya, yb); s = self.rng.uniform(sa, sb)
                Y = A["Y"]
                t = int(np.clip(np.searchsorted(Y, y, side="right") - 1, 0, Y.size - 2))
                rr = int(A["r"][t]) if c.size else 0
                if rr:
                    ln = A["order"][t, :rr]
                    vals = c[ln] + d[ln] * y
                    if np.min(np.abs(vals - s)) < 1e-9 * (sb - sa):
                        continue
                    idx = int((vals < s).sum())
                else:
                    idx = 0
                trap = int(np.cumsum(A["r"] + 1)[t] - (A["r"][t] + 1) + idx)
                lb = int(A["lab"][trap])
                self.samples.append((y / s, (1 - y) / s, answers[rep_of_lab[lb]]))
