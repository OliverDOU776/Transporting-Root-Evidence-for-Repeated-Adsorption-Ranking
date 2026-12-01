"""Exact window operator core (engine-free), version 3 (after the GPT r5 and Gemini r5 audits).

Input: index idx (B, LS, VS = values at B[m], VSR = values of the LS[m] rows at B[m+1], U, a1, a2, R, Rrank), a convex window
polygon Q of feeds (f1, f2), k <= K. Output: the generic answers (top-k sets on regions of positive area) and an interior
witness feed for each.

1. Faces = cells of the support lines of R_k (rows of rank <= k at their inclusive cap) that cross Q. Lines with bitwise-equal
   normals (duplicated rows) are cut once; a vertex within eps of a line counts as on it. Each face fixes the support
   pattern of R_k.
2. Underfill (GPT r5 Theorem 2): a face with fewer than k pattern-supported R_k rows is underfill everywhere; roster = those rows.
3. Otherwise, on slab m (B[m], B[m+1]) the rank r = k - #(pattern-supported R_k rows with U <= B[m]) and the row x = the r-th
   row of LS[m] that is not pattern-unsupported are constant, and z_k lies in the slab exactly on the OPEN strip
       f1/B[m] + f2/v_x(B[m]) > 1      and      f1/B[m+1] + f2/v_x(B[m+1]) < 1.
   The face is clipped by both half-planes; the slab's answer is emitted iff the clipped polygon has area above AREA_REL of
   the window, and the clipped polygon's centroid (strictly interior) is its witness. Candidate slabs come from vertex binary
   searches (z_k is quasi-linear on the face, so its extremes are at vertices), widened by one slab on each side.
   Skipping pattern-unsupported rows changes nothing in exact arithmetic (such a row fails the level test below its cap, and
   so does every row below it) but keeps the predicate monotone at vertices within rounding of a support line (Gemini r5).
"""
import numpy as np

AREA_REL = 1e-12


def clip(poly, a, side, c=1.0):
    """part of convex polygon (list of (f1,f2)) with side*(a.f - c) <= 0."""
    out = []; n = len(poly)
    for i in range(n):
        p, q = poly[i], poly[(i + 1) % n]; gp = side * (a[0] * p[0] + a[1] * p[1] - c); gq = side * (a[0] * q[0] + a[1] * q[1] - c)
        if gp <= 0: out.append(p)
        if gp * gq < 0:
            t = gp / (gp - gq); out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    return out if len(out) >= 3 else None


def area(poly):
    if not poly: return 0.0
    x = np.array([p[0] for p in poly]); y = np.array([p[1] for p in poly])
    return 0.5 * abs(float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))


def arrangement(Q, A1, A2, lines, eps=1e-12):
    """faces of the lines a.f = 1 (indices into A1/A2) inside convex Q; each face carries {line: on the a.f <= 1 side}."""
    groups = {}
    for li in lines: groups.setdefault((float(A1[li]), float(A2[li])), []).append(int(li))
    faces = [(Q, {})]
    for members in groups.values():
        li = members[0]; nf = []
        for poly, pat in faces:
            gv = [A1[li] * x + A2[li] * y - 1 for x, y in poly]
            if max(gv) <= eps: nf.append((poly, {**pat, **{m: True for m in members}})); continue
            if min(gv) >= -eps: nf.append((poly, {**pat, **{m: False for m in members}})); continue
            a, b = clip(poly, (A1[li], A2[li]), 1), clip(poly, (A1[li], A2[li]), -1)
            if a: nf.append((a, {**pat, **{m: True for m in members}}))
            if b: nf.append((b, {**pat, **{m: False for m in members}}))
        faces = nf
    return faces


def window_labels(idx, Q, k):
    Rk = idx.R[idx.Rrank <= k]; RUk = idx.U[Rk]; A1, A2 = idx.a1[Rk], idx.a2[Rk]
    g = np.array([[A1[i] * x + A2[i] * y for x, y in Q] for i in range(len(Rk))]) if len(Rk) else np.zeros((0, len(Q)))
    always = g.max(1) <= 1 if len(g) else np.zeros(0, bool); cross = (g.min(1) <= 1) & ~always if len(g) else np.zeros(0, bool)
    lines = np.flatnonzero(cross); faces = arrangement(Q, A1, A2, lines)
    nB = len(idx.B); AQ = area(Q); amin = AREA_REL * AQ
    st = dict(predicates=0, below_zmin=0, beyond=0, underfill_faces=0, tiny_faces=0, clipped=0, dropped=0)

    def row_r(m, r, unsup):
        """position in LS[m] of its r-th row that is not pattern-unsupported (None if fewer)."""
        c = 0
        for p, j in enumerate(idx.LS[m]):
            if int(j) in unsup: continue
            c += 1
            if c == r: return p
        return None

    def rk(m, sup_sel):
        return k - int(np.count_nonzero(sup_sel & (RUk <= idx.B[m])))

    def slab_of(f1, f2, sup_sel, unsup):
        """m with B[m] < z_k <= B[m+1] (weak predicate z_k <= B[m]); -1 below zmin, nB-1 beyond the last event."""
        lo, hi = 0, nB
        while lo < hi:
            mid = (lo + hi) // 2; st["predicates"] += 1; r = rk(mid, sup_sel)
            if r <= 0: ok = True
            else:
                p = row_r(mid, r, unsup); ok = p is not None and f1 / idx.B[mid] + f2 / idx.VS[mid][p] <= 1.0
            if ok: hi = mid
            else: lo = mid + 1
        if lo == 0: st["below_zmin"] += 1
        if lo == nB: st["beyond"] += 1
        return lo - 1

    labels, witness = {}, {}
    for poly, pat in faces:
        A0 = area(poly)
        if A0 <= amin: st["tiny_faces"] += 1; continue
        sup_sel = always.copy()
        for li, v in pat.items(): sup_sel[li] = v
        unsup = set(Rk[~sup_sel].tolist())
        if int(sup_sel.sum()) < k:
            lab = ("UNDERFILL",) + tuple(sorted(Rk[sup_sel].tolist())); st["underfill_faces"] += 1
            if lab not in labels: labels[lab] = None; witness[lab] = np.mean(np.array(poly), 0)
            continue
        ms = [slab_of(x, y, sup_sel, unsup) for x, y in poly]
        for m in range(max(min(ms) - 1, 0), min(max(ms) + 1, nB - 1) + 1):
            r = rk(m, sup_sel)
            if r <= 0: continue
            p = row_r(m, r, unsup)
            if p is None: continue
            st["clipped"] += 1
            reg = clip(poly, (1.0 / idx.B[m], 1.0 / idx.VS[m][p]), -1)  # f1/B[m] + f2/v_x(B[m]) >= 1
            if reg is not None and m + 1 < nB: reg = clip(reg, (1.0 / idx.B[m + 1], 1.0 / idx.VSR[m][p]), 1)  # <= 1 at B[m+1]
            if reg is None or area(reg) <= amin: st["dropped"] += 1; continue
            short = Rk[sup_sel & (RUk <= idx.B[m])]; longs = [int(j) for j in idx.LS[m] if int(j) not in unsup][:r]
            lab = tuple(sorted(set(short.tolist()) | set(longs)))
            if lab not in labels: labels[lab] = (m, int(idx.LS[m][p])); witness[lab] = np.mean(np.array(reg), 0)
    st.update(lines=int(len(lines)), faces=len(faces), labels=len(labels))
    return set(labels), witness, st
