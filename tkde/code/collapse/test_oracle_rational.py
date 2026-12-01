#!/usr/bin/env python
"""Independent exact oracle for wop_core.window_labels on rational power-law pools (2026-11-27).

Written from the mathematical definition only: wop_core*.py, window_op.py, window_run.py and test_window_tiny*.py were not
opened; cindex.py was opened for the constructor signatures only (lines 1-40 and 225-271 were displayed; nothing reused). Rows v_j(z) = s_j z^e_j on (0, U_j],
e_j in {1,2,3}. Parameters and windows are dyadic rationals (exact in binary64) unless a pool is flagged inexact.
Oracle: exact arrangement (fractions.Fraction) of the support lines a_j.f = 1 and the tie lines f1/z* + f2/v* = 1,
clipped to the window quadrilateral Q. Top_k is taken at each face's vertex average (strictly interior) from 80-digit
roots and cross-checked against an exact pairwise comparator (which side of the pair's tie line). Face areas are exact.
Self-check: Top_k from the definition at random rational points equals the label of the face containing the point.
Usage: .venv/bin/python -P code/collapse/test_oracle_rational.py dense|kinetic [--limit N] [--only NAME] [--out PATH] [--cindex MODULE]
"""
import os, sys, json, math, time, random, signal, argparse, traceback, hashlib, importlib
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from functools import cmp_to_key
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ.setdefault(_v, "1")
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path[:0] = [os.path.join(ROOT, "code", "collapse")]
getcontext().prec = 80
SEED = 20261128
RES = F(1, 10 ** 10)            # O_res: total answer area >= RES * area(Q)
DTIE = D(10) ** -70             # decimal roots this close (relative) occur only for exactly tied rows
NSELF = 60                      # definition-level self-check points per window
TIMEOUT = 900                   # seconds per operator call (a hang becomes a recorded crash)
CINDEX = "cindex"                # index module (--cindex selects an archived one for a positive control)
EPS2 = lambda n: F(n, 2 ** 52)  # dyadic relative offsets: 450 -> 0.999e-13, 901 -> 2.0006e-13, 1351 -> 2.9998e-13


# ----------------------------------------------------------------------------------------------- exact helpers
def dec(q): return D(q.numerator) / D(q.denominator)

def fsqrt(q):
    rn, rd = math.isqrt(q.numerator), math.isqrt(q.denominator)
    if rn * rn != q.numerator or rd * rd != q.denominator: raise ValueError("crossing abscissa not rational: sqrt(%s)" % q)
    return F(rn, rd)

def root_dec(s, e, f1, f2):
    """unique z > f1 with f1/z + f2/(s z^e) = 1, i.e. s z^e - s f1 z^(e-1) - f2 = 0, to ~78 digits (independent of U)."""
    if e == 1: return dec(f1 + f2 / s)
    if e == 2: return (dec(f1) + dec(f1 * f1 + 4 * f2 / s).sqrt()) / 2
    a, c = dec(f1), dec(f2 / s); z = a + c ** (D(1) / 3)    # upper bound: (z-a)^3 < z^2 (z-a) = c; g convex there
    for _ in range(400):
        dz = (z * z * (z - a) - c) / (z * (3 * z - 2 * a)); z -= dz
        if abs(dz) <= z * D(10) ** -76: return z
    raise RuntimeError("cubic Newton did not converge")

def topk(rank, k):
    return tuple(sorted(rank[:k])) if len(rank) >= k else ("UNDERFILL",) + tuple(sorted(rank))

def norm(lab): return tuple(x if isinstance(x, str) else int(x) for x in lab)


class Pool:
    def __init__(self, name, fam, rows, exact_lines=True, note=""):
        self.name, self.fam, self.note = name, fam, note
        self.rows = [(F(s), int(e), F(U)) for s, e, U in rows]; N = self.N = len(self.rows)
        self.a = [(1 / U, 1 / (s * U ** e)) for s, e, U in self.rows]
        self.exact_inputs = all(F(float(x)) == x for s, e, U in self.rows for x in (s, U))
        self.cross, self.lines = {}, {}
        if not exact_lines: return
        for j, ab in enumerate(self.a): self.lines.setdefault(ab, []).append("cap%d" % j)
        for i in range(N):
            for j in range(i + 1, N):
                c = self.cross[i, j] = self.cross[j, i] = self.crossing(i, j)
                if isinstance(c, tuple): self.lines.setdefault((1 / c[0], 1 / c[1]), []).append("tie%d,%d" % (i, j))

    def crossing(self, i, j):
        """'dup' for identical curves; (z*, v*) if the curves cross on (0, min(U_i, U_j)]; else None."""
        (si, ei, Ui), (sj, ej, Uj) = self.rows[i], self.rows[j]
        if (si, ei) == (sj, ej): return "dup"
        if ei == ej: return None
        if ei < ej: si, ei, sj, ej = sj, ej, si, ei
        q, m = sj / si, min(Ui, Uj)                     # z*^(ei-ej) = q
        if ei - ej == 1: z = q
        elif q > m * m: return None
        else: z = fsqrt(q)
        return (z, si * z ** ei) if z <= m else None

    def rounded(self):
        """the problem the binary64 operator actually receives (for inexact pools)."""
        return Pool(self.name + "_f64", self.fam, [(F(float(s)), e, F(float(U))) for s, e, U in self.rows], exact_lines=False)

    def cmp(self, i, j, f):
        """exact sign of (Z_i, i) - (Z_j, j) for supported rows: the curve above on the common domain has the smaller
        root; across a crossing (z*, v*) the side of the tie line decides (below: lower exponent first)."""
        (si, ei, _), (sj, ej, _) = self.rows[i], self.rows[j]; c = self.cross[i, j]
        if c == "dup": first = 0
        elif ei == ej: first = 1 if si > sj else -1
        else:
            low = 1 if ei < ej else -1
            if c is None: first = low
            else:
                t = f[0] / c[0] + f[1] / c[1] - 1
                first = low if t < 0 else (-low if t > 0 else 0)
        return (-1 if i < j else 1) if first == 0 else -first

    def rank(self, f, exact=True):
        """(decimal ranking, exact ranking, roots, rows whose root is inconsistent with exact support) at feed f."""
        sup = [j for j, (a1, a2) in enumerate(self.a) if a1 * f[0] + a2 * f[1] <= 1]
        Zc, z = {}, {}
        for j in sup:
            key = self.rows[j][:2]
            if key not in Zc: Zc[key] = root_dec(key[0], key[1], f[0], f[1])
            z[j] = Zc[key]
        def cd(i, j):
            if abs(z[i] - z[j]) <= DTIE * z[i]: return -1 if i < j else 1
            return -1 if z[i] < z[j] else 1
        rd = sorted(sup, key=cmp_to_key(cd)); f1 = dec(f[0])
        bad = [j for j in sup if not (f1 < z[j] <= dec(self.rows[j][2]) * (1 + DTIE))]
        rx = sorted(sup, key=cmp_to_key(lambda i, j: self.cmp(i, j, f))) if exact else rd
        return rd, rx, z, bad


# ----------------------------------------------------------------------------------------------- exact geometry
def quad(W):
    P0, P1, y0, y1 = W
    return [(P0 * y0, P0 * (1 - y0)), (P0 * y1, P0 * (1 - y1)), (P1 * y1, P1 * (1 - y1)), (P1 * y0, P1 * (1 - y0))]

def area(poly): return abs(sum(x0 * y1 - x1 * y0 for (x0, y0), (x1, y1) in zip(poly, poly[1:] + poly[:1]))) / 2

def split(poly, a1, a2):
    """split a convex polygon by a1 x + a2 y = 1 (both pieces have positive area when the line crosses the interior)."""
    d = [a1 * x + a2 * y - 1 for x, y in poly]
    if min(d) >= 0 or max(d) <= 0: return [poly]
    pos, neg, n = [], [], len(poly)
    for i in range(n):
        p, q, dp, dq = poly[i], poly[(i + 1) % n], d[i], d[(i + 1) % n]
        if dp >= 0: pos.append(p)
        if dp <= 0: neg.append(p)
        if dp * dq < 0:
            t = dp / (dp - dq); x = (p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])); pos.append(x); neg.append(x)
    return [pos, neg]

def inside_poly(poly, p):
    s = 0
    for (x0, y0), (x1, y1) in zip(poly, poly[1:] + poly[:1]):
        c = (x1 - x0) * (p[1] - y0) - (y1 - y0) * (p[0] - x0)
        if c == 0 or (s and (c > 0) != (s > 0)): return False
        s = c
    return True

def in_window(W, f, strict):
    P0, P1, y0, y1 = W; P = f[0] + f[1]
    if P <= 0: return False
    y = f[0] / P
    return (P0 < P < P1 and y0 < y < y1) if strict else (P0 <= P <= P1 and y0 <= y <= y1)


def oracle(pool, W, ks):
    Q = quad(W); AQ = area(Q); faces, hit = [Q], []
    for (a1, a2), tags in pool.lines.items():
        d = [a1 * x + a2 * y - 1 for x, y in Q]
        if min(d) < 0 < max(d): hit.extend(tags); faces = [g for f in faces for g in split(f, a1, a2)]
    assert sum(area(f) for f in faces) == AQ, "faces do not tile Q"
    ans = {k: {} for k in ks}; big = {k: {} for k in ks}; short = {k: F(0) for k in ks}
    flab, dis, badroot = [], 0, 0
    for f in faces:
        A = area(f); assert A > 0
        c = (sum(p[0] for p in f) / len(f), sum(p[1] for p in f) / len(f))
        rd, rx, z, br = pool.rank(c); dis += rd != rx; badroot += len(br); lab = {}
        for k in ks:
            l = lab[k] = topk(rd, k); ans[k][l] = ans[k].get(l, 0) + A; big[k][l] = max(big[k].get(l, 0), A)
            if len(rd) >= k and any(pool.rows[j][2] < z[rd[k - 1]] for j in rd[:k]): short[k] += A
        flab.append(lab)
    rng = random.Random("%d|%s|%s" % (SEED, pool.name, [str(x) for x in W])); scbad = scskip = 0
    for _ in range(NSELF):
        P = W[0] + F(rng.randint(1, 10 ** 6 - 1), 10 ** 6) * (W[1] - W[0])
        y = W[2] + F(rng.randint(1, 10 ** 6 - 1), 10 ** 6) * (W[3] - W[2]); p = (P * y, P * (1 - y))
        hits = [i for i, f in enumerate(faces) if inside_poly(f, p)]
        if len(hits) != 1: scskip += 1; continue
        rd, rx, z, br = pool.rank(p); dis += rd != rx
        scbad += sum(topk(rx, k) != flab[hits[0]][k] or topk(rx, k) not in ans[k] for k in ks)
    return dict(Q=Q, AQ=AQ, ans=ans, big=big, short=short, n_faces=len(faces), hit=hit, selfcheck_bad=scbad,
                selfcheck_skip=scskip, disagree=dis, badroot=badroot)


# ----------------------------------------------------------------------------------------------- cases
def R(s, e, U): return (F(s), e, F(U))

def rand_row(rng):
    e = rng.choice((1, 2, 3)); m = rng.randint(8, 32)
    s = F(m * m, 256) if e != 2 else F(rng.randint(16, 1024), 256)   # e=1,3 rows: squares, so (1,3) crossings are rational
    return (s, e, F(rng.randint(8, 64), 16))

def rand_cluster_pool(rng, name, N):
    """rows s z^e passing within +-30% of a common point (z0, v0): many crossings and caps near one z (dyadic inputs)."""
    z0, v0, rows = F(rng.randint(8, 32), 16), F(rng.randint(8, 32), 16), []
    for _ in range(N):
        e = rng.choice((1, 2, 3)); t = float(v0 / z0 ** e) * rng.uniform(0.7, 1.3)
        s = F(round(t * 1024), 1024) if e == 2 else F(round(math.sqrt(t) * 64), 64) ** 2
        rows.append((s, e, z0 * F(rng.randint(14, 40), 16)))
    return Pool(name, [1], rows, note="cluster z0=%s v0=%s" % (z0, v0))

def dyad(x, den=4096): return F(max(1, round(x * den)), den)

def rand_window(rng, pool, kind):
    y0, y1 = sorted(rng.sample(range(1, 1024), 2)); y0, y1 = F(y0, 1024), F(y1, 1024); ym = (y0 + y1) / 2
    ev = sorted(float(1 / (a1 * ym + a2 * (1 - ym))) for a1, a2 in pool.lines)
    if kind == "narrow": e = rng.choice(ev); u = rng.uniform(0.01, 0.15); lo, hi = e * (1 - u), e * (1 + u)
    elif kind == "span":
        e0, e1 = sorted(rng.sample(ev, 2)) if len(ev) > 1 else (ev[0], ev[0]); lo, hi = e0 * rng.uniform(0.9, 1), e1 * rng.uniform(1, 1.1)
    elif kind == "broad": lo, hi = ev[0] * 0.8, ev[-1] * 1.1
    else: lo = rng.uniform(0.02, 1.5 * ev[-1]); hi = lo * rng.uniform(1.05, 3)
    P0, P1 = dyad(lo), dyad(hi)
    return (P0, max(P1, P0 + F(1, 4096)), y0, y1)

def W(P0, P1, y0, y1): return (F(P0), F(P1), F(y0), F(y1))

def beyond_window(pool, y0, y1):
    m = max(1 / (a1 * y + a2 * (1 - y)) for a1, a2 in pool.a for y in (y0, y1))
    P0 = F(2) ** math.ceil(math.log2(float(m) * 1.01)); return (P0, 2 * P0, y0, y1)

def make_cases():
    rng = random.Random(SEED); C = []
    def add(pool, wins, ks=(1, 2, 3), K=None, expect=None):
        C.append(dict(pool=pool, wins=wins, ks=tuple(ks), K=K or max(ks) + 2, expect=expect or {}))
    for p in range(30):                                                       # 1. random rational pools
        pool = Pool("R%02d" % p, [1], [rand_row(rng) for _ in range(rng.randint(4, 12))])
        kinds = ["narrow", "span", "broad" if p % 3 == 0 else "span", "random"]
        add(pool, [rand_window(rng, pool, kd) for kd in kinds])
    for p in range(30):                                                       # 1b. clustered pools: curves near (z0, v0)
        pool = rand_cluster_pool(rng, "RC%02d" % p, rng.randint(6, 12))
        add(pool, [rand_window(rng, pool, kd) for kd in ("narrow", "span", "broad", "random")])
    # 2. duplicates (identical s,e,U) and same curve with different caps
    p2a = Pool("S2a_dups", [2], [R(1, 1, 2), R(1, 1, 2), R(F(9, 16), 2, 3), R(F(1, 4), 3, F(5, 2)), R(F(1, 4), 3, F(5, 2)),
                                 R(F(25, 16), 2, F(7, 4)), R(F(1, 4), 3, F(5, 2)), R(F(9, 4), 1, 1)])
    twin = lambda o, k, wi: None if k == 1 or wi != 2 else any(0 < len(set(l) & g) < len(g) for l, A in o["ans"][k].items()
                                                                if A >= RES * o["AQ"] for g in ({0, 1}, {3, 4, 6}))
    add(p2a, [rand_window(rng, p2a, "narrow"), rand_window(rng, p2a, "span"), W(F(1, 4), 3, F(1, 8), F(7, 8))],
        expect={"w2: a resolvable label splits a twin group (id tie-break)": twin})
    p2b = Pool("S2b_samecurve_diffcap", [2], [R(1, 1, F(3, 2)), R(1, 1, 2), R(F(9, 16), 2, 3), R(F(1, 4), 3, 2),
                                              R(F(1, 4), 3, F(5, 2)), R(4, 1, 1)])
    add(p2b, [rand_window(rng, p2b, "narrow"), rand_window(rng, p2b, "span"), W(F(1, 4), 3, F(1, 8), F(7, 8))])
    # 3. exact cap/tie coincidences: c's cap = z*(a,b) = 3/4; d passes through (3/4, 27/64) at its cap (triple point);
    #    equal caps c,d (3/4) and a,e (2)
    p3 = Pool("S3_cap_eq_cross", [3], [R(F(9, 16), 1, 2), R(F(3, 4), 2, F(3, 2)), R(F(1, 2), 2, F(3, 4)), R(1, 3, F(3, 4)),
                                       R(F(1, 4), 3, 2), R(F(25, 16), 1, F(5, 4))])
    coincide = lambda o, k, wi: any({"cap3", "tie0,1"} <= set(t) for t in p3.lines.values())
    capped_in = lambda o, k, wi: None if k < 4 or wi != 0 else all(any(j in l for l, A in o["ans"][k].items() if A >= RES * o["AQ"]) for j in (2, 3))
    add(p3, [W(F(1, 4), 1, F(1, 4), F(3, 4)), W(F(1, 2), F(5, 8), F(3, 8), F(5, 8)), rand_window(rng, p3, "span")], ks=(1, 2, 3, 4, 5), K=7,
        expect={"cap3 line == tie(0,1) line": coincide, "k4,5 w0: capped rows 2 and 3 in resolvable labels": capped_in})
    # 3h. (coordinator) crossing a-b at z* and the cap of rank-1 row c at z*(1 -/+ delta), delta in {0, 1e-13, 2e-13, 3e-13},
    #     two geometries (z*=2 with v*=z*; z*=3/2 with v*=9/8); and two caps 2e-13 apart / equal. Each at K = 5, 3, 2.
    hx = {"k2 short-winner area >= 5%": lambda o, k, wi: None if k != 2 else o["short"][2] >= o["AQ"] / 20,
          "k2 (0,2),(1,2) resolvable": lambda o, k, wi: None if k != 2 else all(o["ans"][2].get(l, 0) >= RES * o["AQ"] for l in ((0, 2), (1, 2)))}
    hc = {"k2 short-winner area >= 5%": hx["k2 short-winner area >= 5%"]}
    def hazard(name, rows, wins, note, expect):
        for K, ks in ((5, (1, 2, 3)), (3, (1, 2, 3)), (2, (1, 2))):
            ph = Pool("%s_K%d" % (name, K), [3, "hazard"], rows, note=note); assert ph.exact_inputs, name; add(ph, wins, ks, K, expect)
    geo = (("z2", F(2), (0, 450, 901, 1351), lambda Uc: [R(1, 1, 3), R(F(1, 2), 2, 4), R(F(3, 2), 1, Uc), R(F(9, 64), 3, 4)],
            [W(F(3, 2), F(5, 2), F(1, 4), F(3, 4)), W(F(15, 8), F(9, 4), F(1, 2), F(3, 4)), W(F(63, 32), F(5, 2), F(1, 8), F(1, 2))]),
           ("z1.5", F(3, 2), (0, 450, 900, 1350), lambda Uc: [R(F(3, 4), 1, 3), R(F(1, 2), 2, 4), R(F(5, 4), 1, Uc), R(F(3, 16), 3, 4)],
            [W(1, F(7, 4), F(1, 4), F(3, 4)), W(F(9, 8), F(3, 2), F(1, 2), F(3, 4))]))
    for g, z, ns, rows, wins in geo:
        for n in ns:
            for order, sg in (("cap_then_cross", -1), ("cross_then_cap", 1)):
                if n == 0 and sg > 0: continue
                Uc = z * (1 + sg * EPS2(n)); lab = "cap_eq_cross" if n == 0 else "%s_%.0e" % (order, float(EPS2(n)))
                hazard("H_%s_%s" % (g, lab), rows(Uc), wins, "z*(0,1)=%s, U_2=%s (rel %+.4e); row 2 rank-1 at its cap" % (z, Uc, float(Uc / z - 1)), hx)
    for lab, U2 in (("eq", F(2)), ("hi_2e-13", 2 * (1 + EPS2(901))), ("lo_2e-13", 2 * (1 - EPS2(901)))):
        hazard("H_capcap_" + lab, [R(F(3, 2), 1, 2), R(F(5, 4), 1, U2), R(1, 1, 3), R(F(3, 8), 2, 4), R(F(1, 16), 3, 4)],
               [W(F(3, 2), 3, F(1, 4), F(3, 4)), W(F(15, 8), F(5, 2), F(1, 2), F(3, 4))],
               "caps U_0=2, U_1=%s (rel %+.4e); rows 0,1 rank 1,2 at their caps" % (U2, float(U2 / 2 - 1)), hc)
    # 4. N < k, empty roster, partial support (underfill faces)
    p4a = Pool("S4a_N2", [4], [R(1, 1, 2), R(F(9, 16), 2, 3)])
    add(p4a, [W(F(1, 4), 4, F(1, 8), F(7, 8)), W(F(3, 2), 3, F(1, 4), F(3, 4))],
        expect={"k>N all underfill": lambda o, k, wi: None if k <= 2 else all(l[0] == "UNDERFILL" for l in o["ans"][k])})
    p4b = Pool("S4b_N4_k5", [4], [R(1, 1, 2), R(F(9, 16), 2, 3), R(F(1, 4), 3, F(5, 2)), R(F(25, 16), 1, F(3, 2))])
    add(p4b, [W(F(1, 4), 3, F(1, 8), F(7, 8)), rand_window(rng, p4b, "span")], ks=(1, 2, 3, 4, 5), K=7,
        expect={"k>N all underfill": lambda o, k, wi: None if k <= 4 else all(l[0] == "UNDERFILL" for l in o["ans"][k])})
    p4c = Pool("S4c_empty", [4], [rand_row(rng) for _ in range(6)])
    add(p4c, [beyond_window(p4c, F(1, 4), F(3, 4)), beyond_window(p4c, F(1, 16), F(15, 16))],
        expect={"only (UNDERFILL,)": lambda o, k, wi: set(o["ans"][k]) == {("UNDERFILL",)}})
    p4d = Pool("S4d_partial", [4], [R(1, 1, F(1, 2)), R(F(9, 16), 2, 1), R(F(1, 4), 3, 2), R(F(25, 16), 1, F(3, 2)), R(1, 2, 3)])
    add(p4d, [W(F(1, 16), 4, F(1, 4), F(3, 4)), W(F(1, 2), 2, F(1, 8), F(1, 2)), beyond_window(p4d, F(1, 4), F(3, 4))],
        expect={"k3 resolvable underfill with ids (w0,w1)": lambda o, k, wi: None if k != 3 or wi == 2 else any(
            l[0] == "UNDERFILL" and len(l) > 1 and A >= RES * o["AQ"] for l, A in o["ans"][3].items())})
    # 5. window edge on a tie line with v* = z* (rows 0,1 cross at (2,2): line f1 + f2 = 2, i.e. P = 2)
    p5 = Pool("S5_aligned", [5], [R(1, 1, 3), R(F(1, 2), 2, 3), R(F(9, 64), 3, 4), R(F(25, 16), 1, F(5, 2)), R(F(3, 4), 2, F(7, 2))])
    add(p5, [W(2, F(5, 2), F(1, 8), F(7, 8)), W(F(3, 2), 2, F(1, 8), F(7, 8)), W(2, F(9, 4), F(1, 4), F(1, 2))],
        expect={"tie(0,1) on the edge, no split": lambda o, k, wi: "tie0,1" not in o["hit"]})
    # 6. narrow strips: crossings A-C at z=1 and C-B at z=(b/a)^2 (rel 1e-9 / 1e-15); row C is top-1 only on the strip
    for tag, a in (("1e-9", 2 * 10 ** 9), ("1e-15", 2 * 10 ** 15)):
        b = a + 1; p6 = Pool("S6_strip_" + tag, [6], [R(1, 1, 3), R(1, 2, 3), R(F(a * a, b * b), 3, 3), R(F(9, 16), 2, F(5, 2)),
                                                     R(4, 1, F(1, 2))], note="inexact: s_2=a^2/b^2, a=%d" % a)
        want = (lambda o, k, wi: None if k != 1 else o["ans"][1].get((1,), 0) >= RES * o["AQ"]) if tag == "1e-9" else \
               (lambda o, k, wi: None if k != 1 else 0 < o["ans"][1].get((1,), 0) < RES * o["AQ"])
        add(p6, [W(F(1, 2), F(3, 2), F(1, 4), F(3, 4)), W(F(15, 16), F(17, 16), F(1, 2), F(3, 4))],
            expect={"strip label (1,) " + ("resolvable" if tag == "1e-9" else "below resolution"): want})
    # 7. support normals differing by ~1e-14: rotated (lines cross inside Q) and parallel (same curve, caps 2 and 2(1-eps))
    eps = EPS2(45)
    sliver = lambda o, k, wi: None if k == 1 else any(0 < A < RES * o["AQ"] for A in o["ans"][k].values())
    p7a = Pool("S7a_rotated", [7], [R(1, 1, 2), R(1 + 2 * eps, 1, 2 - 2 * eps), R(1, 2, 4), R(F(9, 64), 3, 4)])
    p7b = Pool("S7b_parallel", [7], [R(1, 1, 2 - 2 * eps), R(1, 1, 2), R(1, 2, 4), R(F(9, 64), 3, 4)])
    for p7 in (p7a, p7b):
        add(p7, [W(F(3, 2), F(5, 2), F(1, 4), F(3, 4)), W(F(15, 8), F(17, 8), F(3, 8), F(5, 8))],
            expect={"sub-resolution sliver label exists": sliver})
    for c in C:
        for w in c["wins"]:
            assert w[0] < w[1] and 0 < w[2] < w[3] < 1
            assert all(F(float(x)) == x for v in quad(w) for x in v), ("Q not binary64-exact", c["pool"].name, w)
    return C


# ----------------------------------------------------------------------------------------------- operator
def vfun(params, z):
    params = np.atleast_2d(params); return params[:, 0] * np.power(z, params[:, 1])

def drange(params, z0, z1):
    params = np.atleast_2d(params); return [(float(e), float(e)) for e in params[:, 1]]

class Timeout(Exception): pass
def _alarm(sig, frm): raise Timeout("operator call exceeded %d s" % TIMEOUT)

def timed(fn, *a, **kw):
    signal.alarm(TIMEOUT); t = time.time()
    try: return fn(*a, **kw), time.time() - t
    finally: signal.alarm(0)

def make_index(pool, K, build):
    cm = importlib.import_module(CINDEX); CollapseIndex, AnalyticProvider = cm.CollapseIndex, cm.AnalyticProvider
    prov = AnalyticProvider(vfun, np.array([[float(s), float(e)] for s, e, U in pool.rows], float),
                            np.array([float(U) for s, e, U in pool.rows], float), drange=drange)
    zmax = 1.5 * float(max(U for s, e, U in pool.rows))
    if build == "dense": return CollapseIndex(prov, K=K, zmin=1e-7, zmax=zmax, G=3001)
    return CollapseIndex(prov, K=K, zmin=1e-7, zmax=zmax, G=24, coarse=64)


def check_witness(pool, rpool, W, raw, k, lab):
    w = (F(float(raw[0])), F(float(raw[1])))
    pos = "inside" if in_window(W, w, True) else ("boundary" if in_window(W, w, False) else "outside")
    t_ex = topk(pool.rank(w)[1], k); t64 = t_ex if rpool is None else topk(rpool.rank(w, exact=False)[0], k)
    on = [t for (a1, a2), tags in pool.lines.items() if a1 * w[0] + a2 * w[1] == 1 for t in tags]
    on += ["Q-edge"] if pos == "boundary" else []
    return dict(w=[float(w[0]), float(w[1])], pos=pos, truth=list(t_ex), truth_f64=list(t64), ok=t64 == lab,
                ok_exact=t_ex == lab, on_lines=on)

def jsonable(x):
    try: json.dumps(x); return x
    except TypeError: return {str(k): (v if isinstance(v, (int, float, str, bool, type(None))) else str(v)) for k, v in x.items()} \
        if isinstance(x, dict) else str(x)

def compare(case, W, orc, k, labels, witness):
    pool = case["pool"]; rpool = None if pool.exact_inputs else pool.rounded()
    O, AQ = orc["ans"][k], orc["AQ"]; Ores = {l for l, A in O.items() if A >= RES * AQ}
    L = {norm(raw): raw for raw in labels}
    missing = sorted(Ores - set(L), key=str); extra = sorted(set(L) - set(O), key=str)
    below = sorted((set(O) - Ores) - set(L), key=str)
    wit = {}
    for lab, raw in L.items():
        rw = witness.get(raw) if witness is not None else None
        wit[lab] = check_witness(pool, rpool, W, rw, k, lab) if rw is not None else dict(pos="none", ok=False, ok_exact=False)
    wfail = [l for l in L if not wit[l]["ok"]]
    extra_true = [l for l in extra if wit[l].get("truth_f64") == list(l)]
    rec = dict(missing=[list(l) for l in missing], extra=[list(l) for l in extra], extra_true_at_witness=[list(l) for l in extra_true],
               below_resolution=len(below), witness_fail=[list(l) for l in wfail],
               witness_outside_Q=[list(l) for l in L if wit[l]["pos"] in ("outside", "none")],
               witness_on_Q_boundary=[list(l) for l in L if wit[l]["pos"] == "boundary"],
               witness_rounding_artifact=[list(l) for l in L if wit[l]["ok"] and not wit[l]["ok_exact"]],
               L=sorted([list(l) for l in L], key=str),
               oracle=sorted([[list(l), float(A / AQ)] for l, A in O.items()], key=lambda t: str(t[0])))
    rec["fail"] = bool(missing or extra or wfail or rec["witness_outside_Q"])
    if rec["fail"] or rec["witness_on_Q_boundary"] or rec["witness_rounding_artifact"]:
        rec["detail"] = dict(pool_exact=[[str(s), e, str(U)] for s, e, U in pool.rows], AQ=str(AQ),
                             oracle_exact=sorted([[list(l), str(A), float(A / AQ), float(orc["big"][k][l] / AQ)]
                                                  for l, A in O.items()], key=lambda t: str(t[0])),
                             witness={str(list(l)): wit[l] for l in L}, lines_in_Q=orc["hit"])
    return rec


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("build", choices=("dense", "kinetic"))
    ap.add_argument("--limit", type=int, default=0); ap.add_argument("--only", default=""); ap.add_argument("--out", default="")
    ap.add_argument("--cindex", default="cindex"); ap.add_argument("--op", choices=("py", "cpp"), default="py")
    args = ap.parse_args(); signal.signal(signal.SIGALRM, _alarm)
    global CINDEX; CINDEX = args.cindex
    if args.op == "cpp":  # 2026-11-27: same cases through the compiled operator (wop.cpp) that the confirmatory runs use
        sys.path.insert(0, os.path.join(ROOT, "code", "collapse_cpp")); from wop_cpp import window_labels_cpp as window_labels
    else:
        from wop_core import window_labels
    out = args.out or os.path.join(ROOT, "results", "window", "oracle_rational_%s%s.json" % (args.build, "_cpp" if args.op == "cpp" else ""))
    if CINDEX != "cindex" and not args.out: sys.exit("control runs with --cindex must write elsewhere (--out)")
    cases = [c for c in make_cases() if args.only in c["pool"].name]
    if args.limit: cases = cases[:args.limit]
    keys = ("cases", "missing", "extra", "extra_true_at_witness", "witness_fail", "witness_outside_Q", "witness_on_Q_boundary",
            "witness_rounding_artifact", "below_resolution", "crashes", "failing_cases", "expect_fail", "oracle_selfcheck_fail",
            "oracle_rank_disagree", "oracle_bad_root")
    T = dict.fromkeys(keys, 0); fam, hazard = {}, {}; t0 = time.time(); top = tor = 0.0
    fh = open(out, "w")
    for c in cases:
        pool = c["pool"]; base = dict(pool=pool.name, family=pool.fam, N=pool.N, K=c["K"], exact_inputs=pool.exact_inputs, note=pool.note)
        try:
            idx, tb = timed(make_index, pool, c["K"], args.build); top += tb; berr = None
            base["build"] = dict(seconds=round(tb, 4), kinetic=jsonable(getattr(idx, "kinetic", "absent")),
                                 **{a: jsonable(getattr(idx, a, None)) for a in ("unresolved", "near_tangent", "cert_splits")})
        except Exception: berr = traceback.format_exc()
        for wi, Wn in enumerate(c["wins"]):
            t1 = time.time(); orc = oracle(pool, Wn, c["ks"]); tor += time.time() - t1
            T["oracle_selfcheck_fail"] += orc["selfcheck_bad"]; T["oracle_rank_disagree"] += orc["disagree"]; T["oracle_bad_root"] += orc["badroot"]
            for k in c["ks"]:
                rec = dict(case="%s_w%d_k%d" % (pool.name, wi, k), k=k, window=[str(x) for x in Wn], **base,
                           n_faces=orc["n_faces"], n_lines_in_Q=len(orc["hit"]), selfcheck_bad=orc["selfcheck_bad"],
                           selfcheck_skip=orc["selfcheck_skip"], short_area_frac=float(orc["short"][k] / orc["AQ"]))
                ex = {name: fn(orc, k, wi) for name, fn in c["expect"].items()}; ex = {n: v for n, v in ex.items() if v is not None}
                if ex: rec["expect"] = ex
                T["expect_fail"] += sum(not v for v in ex.values())
                try:
                    if berr: raise RuntimeError("index build failed:\n" + berr)
                    (labels, witness, stats), tc = timed(window_labels, idx, quad_f(Wn), k); top += tc
                    rec["op_seconds"] = round(tc, 4); rec["stats"] = jsonable(stats); rec.update(compare(c, Wn, orc, k, labels, witness))
                except Exception:
                    rec["error"] = traceback.format_exc(); rec["fail"] = True; T["crashes"] += 1
                    rec["detail"] = dict(pool_exact=[[str(s), e, str(U)] for s, e, U in pool.rows],
                                         oracle_exact=sorted([[list(l), str(A), float(A / orc["AQ"])] for l, A in orc["ans"][k].items()], key=str))
                T["cases"] += 1; T["failing_cases"] += rec["fail"]
                for kk in ("missing", "extra", "extra_true_at_witness", "witness_fail", "witness_outside_Q", "witness_on_Q_boundary",
                           "witness_rounding_artifact"):
                    T[kk] += len(rec.get(kk, []))
                T["below_resolution"] += rec.get("below_resolution", 0)
                g = fam.setdefault(str(pool.fam[0]), dict(cases=0, failing=0, missing=0, extra=0, witness_fail=0, below_resolution=0))
                g["cases"] += 1; g["failing"] += rec["fail"]; g["below_resolution"] += rec.get("below_resolution", 0)
                for kk in ("missing", "extra", "witness_fail"): g[kk] += len(rec.get(kk, []))
                if "hazard" in pool.fam: hazard[rec["case"]] = "FAIL" if rec["fail"] else "pass"
                fh.write(json.dumps(rec) + "\n"); fh.flush()
                if rec["fail"]: print("FAIL", rec["case"], {kk: rec.get(kk) for kk in ("missing", "extra", "witness_fail", "error")}, flush=True)
        print("done", pool.name, "cases so far", T["cases"], "failing", T["failing_cases"], "t=%.0fs" % (time.time() - t0), flush=True)
    T["sha256"] = {f: hashlib.sha256(open(os.path.join(ROOT, "code", "collapse", f), "rb").read()).hexdigest()[:16] for f in ("wop_core.py", CINDEX + ".py")}
    if args.op == "cpp": T["sha256"].update({f: hashlib.sha256(open(os.path.join(ROOT, "code", "collapse_cpp", f), "rb").read()).hexdigest()[:16] for f in ("wop.cpp", "libwop.so")})
    T["op"] = args.op
    T.update(seconds=round(time.time() - t0, 1), op_seconds=round(top, 1), oracle_seconds=round(tor, 1), build=args.build,
             per_family=fam, hazard_cases=hazard)
    fh.write(json.dumps({"TOTAL": T}) + "\n"); fh.close()
    print("TOTAL", json.dumps(T), flush=True)

def quad_f(W): return [(float(x), float(y)) for x, y in quad(W)]


if __name__ == "__main__":
    main()
