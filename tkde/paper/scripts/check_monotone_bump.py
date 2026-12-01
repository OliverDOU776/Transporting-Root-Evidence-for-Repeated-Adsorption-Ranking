"""Numeric check (50-digit mpmath) of the strictly increasing piecewise-linear construction that replaces the trapezoid bump in
Section S2.2 (Proposition 6.2), after the tkde_r1 reviews (app B4; PLAN 2026-12-01). Construction (GPT-6.2 discussion r9_rev1):
  M = floor(1 / (2 eps)), h = 1 / M, eta = h^2 / 16384, c = 1 - eta; strip J_r = [a, b] = [1 + (r - 1) h, 1 + r h];
  unit tents T+ on [a + h/16, a + h/8] and T- on [b - h/8, b - h/16] (peaks at midpoints), I_pm = int T_pm(p) / p dp,
  d(p) = 3 eta (T+(p) / I+ - T-(p) / I-);  q_b(p) = p,  q_a(p) = c p + d(p);  v(z) = H_b^{-1}(H_a(z)) = c z + beta(z),
  beta(z) = int_0^z d(p) / p dp.
Checks for M in {1, 2, 10, 100} and every strip r: (1) every segment slope of q_a is >= c - 3/8 > 0 (strictly increasing,
positive Henry slope c on [0, 1]); (2) beta = 3 eta on the plateau [a + h/8, b - h/8] and 0 outside (a + h/16, b - h/16);
(3) v' = q_a(z) / z > 0; (4) on the central half of J_r row 1 (v) beats row 0 (v0(z) = z) at the window feeds, i.e. its root
Z_1 < Z_0 = f_1 + f_2; (5) outside J_r the root of row 1 equals the baseline root u = f_1 + f_2 / c.
Window (S2.2): u(f) = f_1 + f_2 / c in [1, 2], f_2 in [0.1, 0.2]. Prints PASS/FAIL per check; exits nonzero on any failure."""
import sys
import mpmath as mp

mp.mp.dps = 50


def tent_int(lo, hi):  # int of unit tent on [lo, hi] (peak at mid) divided by p, closed form
    m = (lo + hi) / 2; s = 1 / (m - lo)
    up = s * ((m - lo) - lo * mp.log(m / lo))          # int_lo^m (p - lo) s / p dp
    dn = s * (hi * mp.log(hi / m) - (hi - m))          # int_m^hi (hi - p) s / p dp
    return up + dn


def tent(p, lo, hi):
    m = (lo + hi) / 2
    if p <= lo or p >= hi: return mp.mpf(0)
    return (p - lo) / (m - lo) if p <= m else (hi - p) / (hi - m)


def build(M, r):
    h = mp.mpf(1) / M; eta = h ** 2 / 16384; c = 1 - eta; a = 1 + (r - 1) * h; b = a + h
    tp = (a + h / 16, a + h / 8); tm = (b - h / 8, b - h / 16); Ip, Im = tent_int(*tp), tent_int(*tm)
    d = lambda p: 3 * eta * (tent(p, *tp) / Ip - tent(p, *tm) / Im)
    qa = lambda p: c * p + d(p)
    knots = [mp.mpf(0), tp[0], (tp[0] + tp[1]) / 2, tp[1], tm[0], (tm[0] + tm[1]) / 2, tm[1], mp.mpf(10)]

    def beta(z):
        tot = mp.mpf(0)
        for lo, hi in zip(knots[:-1], knots[1:]):
            if z <= lo: break
            e = min(z, hi)
            if e > lo and lo > 0: tot += mp.quad(lambda p: d(p) / p, [lo, e])
        return tot
    v = lambda z: c * z + beta(z)
    return dict(h=h, eta=eta, c=c, a=a, b=b, tp=tp, tm=tm, qa=qa, v=v, beta=beta, knots=knots)


def root(v, f1, f2, lo=mp.mpf("0.5"), hi=mp.mpf(3)):
    g = lambda z: f1 / z + f2 / v(z) - 1  # decreasing in z
    return mp.findroot(g, (lo, hi), solver="bisect", tol=mp.mpf(10) ** -40)


fails = 0
for M in (1, 2, 10, 100):
    for r in sorted({1, (M + 1) // 2, M}):
        B = build(M, r); h, eta, c, a, b = B["h"], B["eta"], B["c"], B["a"], B["b"]
        sl = [(B["qa"](y) - B["qa"](x)) / (y - x) for x, y in zip(B["knots"][:-1], B["knots"][1:])]
        ok1 = min(sl) >= c - mp.mpf(3) / 8 and min(sl) > 0
        plate = [B["beta"](a + h / 8 + t * (h - h / 4)) for t in (0, mp.mpf("0.5"), 1)]
        ok2 = all(abs(x - 3 * eta) < mp.mpf(10) ** -35 for x in plate) and abs(B["beta"](a + h / 16)) < mp.mpf(10) ** -40 \
            and abs(B["beta"](b - h / 16)) < mp.mpf(10) ** -35 and abs(B["beta"](mp.mpf(10))) < mp.mpf(10) ** -35
        ok3 = all(B["qa"](z) / z > 0 for z in (a, a + h / 16 + h / 32, b - h / 16 - h / 32, b, mp.mpf(10)))
        ok4 = True
        for t in (mp.mpf("0.25"), mp.mpf("0.5"), mp.mpf("0.75")):
            for f2 in (mp.mpf("0.1"), mp.mpf("0.2")):
                u = a + h / 4 + t * (h / 2); f1 = u - f2 / c; Z0 = f1 + f2
                ok4 &= root(B["v"], f1, f2) < Z0
        ok5 = True
        for u in ([a - h / 3] if r > 1 else []) + ([b + h / 3] if r < M else []) + [mp.mpf(1), mp.mpf(2)]:
            if a < u < b: continue
            for f2 in (mp.mpf("0.1"), mp.mpf("0.2")):
                f1 = u - f2 / c; ok5 &= abs(root(B["v"], f1, f2) - u) < mp.mpf(10) ** -30
        res = all((ok1, ok2, ok3, ok4, ok5)); fails += not res
        print(f"M={M:3d} r={r:3d} slopes_min={mp.nstr(min(sl), 6)} plateau/3eta={mp.nstr(plate[1] / (3 * eta), 12)} "
              f"checks={[ok1, ok2, ok3, ok4, ok5]} {'PASS' if res else 'FAIL'}")
print("ALL PASS" if fails == 0 else f"{fails} FAIL"); sys.exit(1 if fails else 0)
