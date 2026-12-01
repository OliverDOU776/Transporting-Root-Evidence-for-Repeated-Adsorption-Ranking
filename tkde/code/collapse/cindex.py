"""CollapseIndex (EXPLORATORY prototype, 2026-11-27): in-domain <=K-level of the query-independent curves v_j(z) = p_b(H_a(z))
on (0, U_j] (one-sided support), relevant caps, and an exact point top-k by binary search over level events.

Theory (notes/PLAN.md, discuss/r4): Z_j(f) <= w  <=>  f1/w + f2/v_j(w) <= 1 for w <= U_j; supported iff a_j . f <= 1 with
a_j = (1/U_j, 1/v_j(U_j)). Top_k(f) = {long rows passing at z_k} U {short rows (U_j < z_k) supported}. Only caps at rank <= K
among rows alive at the cap can matter (support-boundary pruning). count_R(w) = #relevant caps <= w supported +
#alive rows passing at w is < k below z_k(f) and >= k from z_k(f) on, so a binary search over event abscissae locates the slab.

A curve provider supplies: N, U (caps), v(idx, z) (vectorised, z <= U[idx]).
Events are located on a log grid and refined by bisection on the ordered top-(K+1) lists (a pair that swaps twice inside one
grid cell, or a row that enters and leaves inside one cell, is missed: report results at two grid sizes).
"""
import numpy as np


class CollapseIndex:
    def __init__(self, prov, K, zmin, zmax, G, tol=1e-13, pool_extra=8, coarse=None):
        """coarse=None: dense grid of G points over all rows (reference build).
        coarse=Gc: SOUND pruned build -- Gc log cells; each v_j is increasing, so on a cell [z0, z1] its values lie in
        [v_j(z0), v_j(min(z1, U_j))]; rows whose upper value is below the (K+1)-th largest lower value among rows alive through
        the cell can never reach rank K+1 there and are dropped; the survivors are refined on G sub-points per cell."""
        self.prov, self.K = prov, K; N = prov.N; self.U = U = prov.U
        self.vU = prov.v(np.arange(N), U); self.a1, self.a2 = 1.0 / U, 1.0 / self.vU
        self.evals = N; L = K + 1; self.L = L; self.pool_sizes = []
        if coarse is None:
            cells = [(zmin, zmax, None, G)]
        else:
            zc = np.exp(np.linspace(np.log(zmin), np.log(zmax), coarse + 1)); cells = []
            Vc = np.full((N, coarse + 1), np.nan)
            for c, z in enumerate(zc):
                al = np.flatnonzero(U >= z); Vc[al, c] = prov.v(al, z); self.evals += len(al)
            for c in range(coarse):
                z0, z1 = zc[c], zc[c + 1]; thr = np.flatnonzero(U >= z1); part = np.flatnonzero(U > z0)  # strict (fixture Z, Gemini r6)
                lb = Vc[thr, c]; tau = np.sort(lb)[::-1][L - 1] if len(thr) >= L else -np.inf
                ub = np.where(U[part] >= z1, Vc[part, c + 1], self.vU[part]); pool = part[ub >= tau]
                cells.append((z0, z1, pool, G)); self.pool_sizes.append(len(pool))
        B, LS, VS = [], [], []
        self.near_tangent = 0; self.cert_splits = 0; self.unresolved = 0
        for z0, z1, pool, Gs in cells:
            if pool is not None and self.kinetic and hasattr(self.prov, "dlogv_range"):
                # CERTIFIED: kinetic sweep over the whole cell; every adjacent-pair certificate is exact (derivative bounds)
                ids0, vals0 = self._ordered(z0, pool, L)
                if not B or not np.array_equal(LS[-1], ids0): B.append(z0); LS.append(ids0); VS.append(vals0)
                for zc_, ids, vals in self._kinetic(z0, z1, pool, tol, certified=True):
                    B.append(zc_); LS.append(ids); VS.append(vals)
                continue
            zg = np.exp(np.linspace(np.log(z0), np.log(z1), Gs))
            lists = [self._ordered(z, pool, L + (pool_extra if pool is None else 0)) for z in zg]
            if not B: B.append(zg[0]); LS.append(lists[0][0][:L]); VS.append(lists[0][1][:L])
            elif not np.array_equal(LS[-1], lists[0][0][:L]):  # cell boundary: list may differ if a row ends exactly there
                B.append(zg[0]); LS.append(lists[0][0][:L]); VS.append(lists[0][1][:L])
            for g in range(Gs - 1):
                ids_a, ids_b = lists[g][0], lists[g + 1][0]
                if np.array_equal(ids_a[:L], ids_b[:L]): continue
                pl = np.union1d(ids_a, ids_b) if pool is None else pool
                for zc_, ids, vals in self._refine(zg[g], zg[g + 1], ids_a[:L], ids_b[:L], pl, tol):
                    B.append(zc_); LS.append(ids); VS.append(vals)
        self.B = np.array(B); self.LS = LS; self.VS = VS  # slab m = [B[m], B[m+1]) with ordered list LS[m], values at B[m]
        # relevant caps: rows that leave the top-K list by dying (zcap) while at rank <= K
        rel = {}
        for m in range(1, len(B)):
            prev = LS[m - 1][:K]; nxt = set(LS[m].tolist())
            for r_, j in enumerate(prev):
                if U[j] <= B[m] * (1 + 1e-12) and U[j] >= B[m - 1] and j not in nxt: rel[int(j)] = r_ + 1  # rank at its cap
        # also rows whose cap falls before the first grid point but would be in the top-K: not possible if zmin < min U
        self.R = np.array(sorted(rel), int); self.RU = U[self.R]; self.Rrank = np.array([rel[j] for j in self.R], int)
        self.Rrank_from_slab = dict(rel); self.exact_ranks()
        # right-end values: VSR[m] = v of the rows of LS[m] at B[m+1] (slab m is [B[m], B[m+1])); used by one-sided predicates
        self.VSR = [prov.v(LS[m], np.full(len(LS[m]), B[m + 1])) if m + 1 < len(B) and len(LS[m]) else np.array([]) for m in range(len(B))]

    def exact_ranks(self):
        """GPT r5: rank of each row AT ITS INCLUSIVE CAP among rows alive there (U_i >= U_j), by v at U_j then id. Candidates =
        rows appearing in any stored list (others have rank > L at every z they are alive, so also at their cap)."""
        U = self.U; cand = np.unique(np.concatenate([l for l in self.LS if len(l)])) if len(self.LS) else np.array([], int)
        ranks = {}
        for j in cand:
            al = np.flatnonzero(U >= U[j]); vv = self.prov.v(al, np.full(len(al), U[j])); self.evals += len(al)
            vj = vv[al == j][0]; ranks[int(j)] = 1 + int(np.count_nonzero((vv > vj) | ((vv == vj) & (al < j))))
        rel = {j: r for j, r in ranks.items() if r <= self.K}
        self.R = np.array(sorted(rel), int); self.RU = U[self.R]; self.Rrank = np.array([rel[j] for j in self.R], int)

    def _ordered(self, z, pool, n):
        alive = np.flatnonzero(self.U > z) if pool is None else pool[self.U[pool] > z]  # list at z describes (z, z+)
        if len(alive) == 0: return np.array([], int), np.array([])
        v = self.prov.v(alive, z); self.evals += len(alive)
        o = np.lexsort((alive, -v))[:n]; return alive[o], v[o]

    kinetic = True

    def _kinetic(self, a, b, pool, tol, certified=False):
        """kinetic sorted list on (a, b]: sound monotone pruning to rows that can reach rank L, then adjacent-pair crossings
        located by bisection on the two curves only (assumes <= 1 crossing per adjacent pair inside the sub-interval), deaths
        at U_j. Returns recorded events where the ordered top-L list changes."""
        U, L, prov = self.U, self.L, self.prov
        al = pool[U[pool] > a]; va = prov.v(al, np.full(len(al), a)); self.evals += len(al)
        thr = al[U[al] >= b]; tau = np.sort(va[U[al] >= b])[::-1][L - 1] if len(thr) >= L else -np.inf
        ubv = prov.v(al, np.minimum(b, U[al])); self.evals += len(al)
        keep = ubv >= tau; rows = al[keep]; vb = ubv[keep]; vA = va[keep]
        order = list(rows[np.lexsort((rows, -vA))]); end = {int(j): min(b, U[j]) for j in rows}

        def D(i, j, z):
            vv = prov.v(np.array([i, j]), np.array([z, z])); self.evals += 2
            return np.log(vv[0]) - np.log(vv[1])

        def above(i, j, d):
            return d > 0 or (d == 0 and i < j)

        def crossing(i, j, z0):
            """earliest z in (z0, min(end_i, end_j)] where i (above at z0) falls below j, else None."""
            z1 = min(end[i], end[j])
            if z1 <= z0: return None
            if not certified:
                if above(i, j, D(i, j, z1)): return None
                lo, hi = z0, z1
                while hi / lo - 1 > tol:
                    m = np.sqrt(lo * hi)
                    if above(i, j, D(i, j, m)): lo = m
                    else: hi = m
                return hi
            # certified: D(u) = ln v_i - ln v_j, u = ln z; D' in [ri_lo - rj_hi, ri_hi - rj_lo] from the provider's bounds on
            # d ln v / d ln z. Left-first subdivision; an interval is settled when D is monotone on it (<= 1 sign change, read
            # from the end signs) or when a Lipschitz test excludes a zero. Intervals below tol that stay unresolved are counted.
            if hasattr(prov, "same") and prov.same(i, j): return None  # identical curves: id order on the common domain
            stack = [(z0, z1, D(i, j, z0), D(i, j, z1))]; work = 0
            while stack:
                work += 1
                if work > 20000: self.unresolved += 1; return None
                lo, hi, dlo, dhi = stack.pop()
                (ilo, ihi), (jlo, jhi) = prov.dlogv_range(np.array([i, j]), lo, hi)
                rmin, rmax = ilo - jhi, ihi - jlo; du = np.log(hi / lo)
                if rmin == 0 and rmax == 0 and dlo == 0 and dhi == 0: continue  # identical curves on the interval: id order
                a_lo, a_hi = above(i, j, dlo), above(i, j, dhi)
                if rmin >= 0 or rmax <= 0:  # monotone
                    if a_hi: continue  # starts above (or at a tie it wins) and ends above -> no crossing here
                    l_, h_ = lo, hi
                    while h_ / l_ - 1 > tol:
                        m = np.sqrt(l_ * h_)
                        if above(i, j, D(i, j, m)): l_ = m
                        else: h_ = m
                    return h_
                if a_hi and a_lo and dlo > 0 and dhi > 0 and dlo + dhi > max(-rmin, rmax) * du: continue  # Lipschitz exclusion
                if hi / lo - 1 <= tol:
                    if not a_hi: return hi
                    self.near_tangent += 1; continue
                m = np.sqrt(lo * hi); dm = D(i, j, m); self.cert_splits += 1
                stack.append((m, hi, dm, dhi)); stack.append((lo, m, dlo, dm))  # left half popped first
            return None

        import heapq
        ev = []; seq = 0
        for p in range(len(order) - 1):
            zc = crossing(order[p], order[p + 1], a)
            if zc is not None: heapq.heappush(ev, (zc, seq, "x", order[p], order[p + 1])); seq += 1
        for j in rows:
            if U[j] <= b: heapq.heappush(ev, (U[j], seq, "d", int(j), -1)); seq += 1
        out = []; prev_top = order[:L]
        while ev:
            z = ev[0][0]; rounds = 0; zrec = z  # cascade recorded at its LAST event (Gemini r5 bug 1): deaths in it satisfy U <= B
            # apply every event within 4 tol of z, INCLUDING events created by these swaps (cascades through tied or
            # identical rows), before recording: slabs narrower than tol are not recorded (they are tie lines, not regions)
            while ev and ev[0][0] <= z * (1 + 4 * tol):
                rounds += 1
                if rounds > 50 * (len(order) + 1): self.unresolved += 1; break
                batch = []
                while ev and ev[0][0] <= z * (1 + 4 * tol):
                    batch.append(heapq.heappop(ev))
                batch.sort(key=lambda t: 0 if t[2] == "d" else 1)
                for zb, _, kind, i, j in batch:
                    zrec = max(zrec, zb)
                    if kind == "x":
                        if i not in order or j not in order: continue
                        p = order.index(i)
                        if p + 1 >= len(order) or order[p + 1] != j: continue  # stale certificate
                        order[p], order[p + 1] = j, i; touch = [p - 1, p, p + 1]  # the swapped pair itself can cross back
                    else:
                        if i not in order: continue
                        p = order.index(i); order.pop(p); touch = [p - 1]
                    for q in touch:
                        if 0 <= q < len(order) - 1:
                            zc = crossing(order[q], order[q + 1], zb)
                            if zc is not None: heapq.heappush(ev, (zc, seq, "x", order[q], order[q + 1])); seq += 1
            top = order[:L]
            if top != prev_top:
                ids = np.array(top, int); vals = prov.v(ids, np.full(len(ids), zrec)); self.evals += len(ids)
                out.append((zrec, ids, vals)); prev_top = list(top)
        return out

    def _refine(self, za, zb, la, lb, pool, tol):
        """events in (za, zb]: list (z_event, ordered ids right after, values at z_event)."""
        out = []
        stack = [(za, zb, la, lb)]
        while stack:
            a, b, xa, xb = stack.pop()
            if np.array_equal(xa, xb): continue
            if b / a - 1 <= tol:
                ids, vals = self._ordered(b, pool, self.L); out.append((b, ids, vals)); continue
            m = np.sqrt(a * b); xm = self._ordered(m, pool, self.L)[0]
            stack.append((m, b, xm, xb)); stack.append((a, m, xa, xm))
        out.sort(key=lambda t: t[0]); return out

    # ---------------- queries ----------------
    def point(self, f1, f2, k):
        """exact top-k ids (unordered) at feed (f1, f2) > 0, k <= K. Returns (ids, info). No curve evaluations."""
        R, RU = self.R, self.RU; supR = (self.a1[R] * f1 + self.a2[R] * f2) <= 1 + 1e-15
        nB = len(self.B); preds = 0

        def pred(m):
            Z = self.B[m]
            msh = int(np.count_nonzero(supR & (RU <= Z)))
            r = k - msh
            if r <= 0: return True
            if Z <= f1: return False
            vals = self.VS[m]
            if r > len(vals): return False
            return f1 / Z + f2 / vals[r - 1] <= 1.0

        lo, hi = 0, nB  # find first m with pred true
        while lo < hi:
            mid = (lo + hi) // 2; preds += 1
            if pred(mid): hi = mid
            else: lo = mid + 1
        info = dict(predicates=preds, slab=lo)
        if lo == 0 or lo == nB:
            info["fallback"] = "range" if lo == 0 else "underfill_or_beyond"; return None, info
        m = lo - 1  # z_k in (B[m], B[m+1]]
        short = R[supR & (RU <= self.B[m])]; r = k - len(short)
        ids = set(short.tolist()) | set(self.LS[m][:max(r, 0)].tolist()); info["short"] = len(short)
        return ids, info


class AnalyticProvider:
    """rows given by vectorised python callables vfun(params, z) and caps U."""
    def __init__(self, vfun, params, U, drange=None):
        self.vfun, self.params, self.U = vfun, params, np.asarray(U, float); self.N = len(self.U)
        if drange is not None: self.dlogv_range = lambda idx, z0, z1: drange(self.params[idx], z0, z1)

    def same(self, i, j):
        return bool(np.array_equal(self.params[i], self.params[j]))

    def v(self, idx, z):
        z = np.broadcast_to(np.asarray(z, float), np.shape(idx)) if np.ndim(z) == 0 else np.asarray(z, float)
        return self.vfun(self.params[idx], z)


def brute_topk(prov, f1, f2, k):
    """independent oracle: per-row root by bisection on G(z) = f1/z + f2/v(z) = 1 over (0, U]; supported iff G(U) <= 1."""
    N = prov.N; U = prov.U; idx = np.arange(N)
    GU = f1 / U + f2 / prov.v(idx, U); sup = GU <= 1 + 1e-15
    lo = np.full(N, 1e-300); hi = U.copy()
    for _ in range(200):
        mid = np.sqrt(lo * hi) if True else 0.5 * (lo + hi)
        g = f1 / mid + f2 / prov.v(idx, mid); big = g > 1
        lo = np.where(big, mid, lo); hi = np.where(big, hi, mid)
    Zr = hi; S = np.where(sup, f2 / (Zr - f1), -np.inf)
    o = np.lexsort((idx, -S)); nsup = int(sup.sum())
    return set(o[:min(k, nsup)].tolist()), S, sup


def cos_range(a, b):
    """exact range of cos on [a, b] (arrays)."""
    a, b = np.asarray(a, float), np.asarray(b, float); ca, cb = np.cos(a), np.cos(b)
    hi = np.where(np.floor(b / (2 * np.pi)) * 2 * np.pi >= a, 1.0, np.maximum(ca, cb))
    lo = np.where(np.floor((b - np.pi) / (2 * np.pi)) * 2 * np.pi + np.pi >= a, -1.0, np.minimum(ca, cb))
    return lo, hi


def osc_drange(p, z0, z1):
    """d ln v / d ln z for v = s z exp(amp sin(fr ln z + ph)): 1 + amp fr cos(fr ln z + ph); exact range on [z0, z1]."""
    p = np.atleast_2d(p); a = p[:, 2] * np.log(z0) + p[:, 3]; b = p[:, 2] * np.log(z1) + p[:, 3]
    lo, hi = cos_range(np.minimum(a, b), np.maximum(a, b)); k = p[:, 1] * p[:, 2]
    return [(1 + k[r] * lo[r], 1 + k[r] * hi[r]) for r in range(len(k))]
