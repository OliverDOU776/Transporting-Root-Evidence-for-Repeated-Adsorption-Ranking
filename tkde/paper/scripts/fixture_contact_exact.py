"""Exact (60-digit) analysis of the tabulated silent-tie fixture of fixture_contact.py (PLAN 2026-12-01): from the binary64 table
values, the exact gap v_1(z) - v_2(z) = Pi_a(z) - z at z = 1, the exact lens ends where v_1 > v_2 on each side of z = 1, and the
exact (ln P, y) share of Q = [0.45, 0.55]^2 on which row 1 wins (the lens, where z_1(f) = f_1 + f_2), next to the prototype's.
Writes results/analysis/fixture_contact_exact.json (refuses to overwrite). Usage: python3 -B fixture_contact_exact.py"""
import json, sys
from pathlib import Path
import mpmath as mp
mp.mp.dps = 60
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/analysis/fixture_contact_exact.json"
if OUT.exists(): sys.exit("exists")
d = json.load(open(ROOT / "results/analysis/fixture_contact.json"))
F = mp.mpf
def pi_a(z, x):  # exact spreading pressure of the row-1 adsorbing-gas table (knots (0,0), (.25,.2), (.75,x), (1,1), (2,1.8))
    P, Qv = [F(0), F(0.25), F(0.75), F(1.0), F(2.0)], [F(0), F(0.2), x, F(1.0), F(1.8)]; tot = F(0)
    for i in range(4):
        p0, q0, p1, q1 = P[i], Qv[i], P[i + 1], Qv[i + 1]; hi = min(z, p1)
        if hi <= p0: break
        if i == 0: tot += q1 / p1 * hi; continue
        s = (q1 - q0) / (p1 - p0); tot += (q0 - s * p0) * mp.log(hi / p0) + s * (hi - p0)
    return tot
def share(a, b):  # (ln P, y) measure of {f in Q : a < f1 + f2 < b} over that of Q
    yr = lambda P: max(F(0), min(F(0.55) / P, 1 - F(0.45) / P) - max(F(0.45) / P, 1 - F(0.55) / P))
    tot = mp.quad(lambda P: yr(P) / P, [F(0.9), F(1), F(1.1)])
    return mp.quad(lambda P: yr(P) / P, [a, b]) / tot
out = {}
for name in ("contact", "cross"):
    x = F(d[name]["x"]); g1 = pi_a(F(1), x) - 1
    L = mp.findroot(lambda z: pi_a(z, x) - z, (F(1) - 2 * mp.sqrt(abs(g1)) * 10, F(1) - mp.sqrt(abs(g1)) / 10), solver="anderson")
    R = mp.findroot(lambda z: pi_a(z, x) - z, (F(1) + mp.sqrt(abs(g1)) / 10, F(1) + 10 * mp.sqrt(abs(g1)) * 10), solver="anderson")
    ev = d[name]["events"][1:-1]
    out[name] = dict(gap_at_1=float(g1), lens_left=float(1 - L), lens_right=float(R - 1), proto_left=float(1 - F(ev[0])), proto_right=float(F(ev[1]) - 1),
                     share_exact=float(share(L, R)), share_proto=d[name]["shares_ly"][0], share_proto_recomputed=float(share(F(ev[0]), F(ev[1]))))
    print(name, out[name])
OUT.write_text(json.dumps(out, indent=1))
