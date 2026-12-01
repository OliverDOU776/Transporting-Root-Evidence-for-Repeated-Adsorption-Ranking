"""Data for Fig. 3 (index and window operator on the running example of Section 3). Exact rational arithmetic.

Rows (Section 3): row 1: p_a = l, p_b = 2 l on (0, 2]  ->  v_1(z) = 2 z, U_1 = 2, a_1 = (1/2, 1/4).
                  row 2: p_a = l, p_b = 4 l^2 on (0, 1] ->  v_2(z) = 4 z^2, U_2 = 1, a_2 = (1, 1/4).
k = 1. Window: P in [0.4, 3.0], y in [0.4, 0.6]; feed f = (P y, P (1 - y)).
Index: events B = {1/2 (crossing), 1 (cap of row 2), 2 (cap of row 1)}; slab lists; inclusive cap ranks (R_1).
Operator: support lines of R_1 crossing Q, open faces with their support sets, strips per face and slab, labels, piece polygons
and centroid witnesses; every label is re-checked by solving the roots at the witness. Writes paper/figdata/fig3_example.json."""
import json
from fractions import Fraction as Fr
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
U = {1: Fr(2), 2: Fr(1)}
v = {1: lambda z: 2 * z, 2: lambda z: 4 * z * z}
a = {j: (1 / U[j], 1 / v[j](U[j])) for j in (1, 2)}
k = 1
P0, P1, y0, y1 = Fr(2, 5), Fr(3), Fr(2, 5), Fr(3, 5)
Q = [(P0 * y0, P0 * (1 - y0)), (P0 * y1, P0 * (1 - y1)), (P1 * y1, P1 * (1 - y1)), (P1 * y0, P1 * (1 - y0))]

# index: alive prefix ordered by (v desc, id asc) on each open slab, strict alive rule U > B_m
B = [Fr(0), Fr(1, 2), Fr(1), Fr(2)]
slabs = []
for m in range(len(B) - 1):
    zm = (B[m] + B[m + 1]) / 2
    alive = [j for j in (1, 2) if U[j] > B[m]]
    slabs.append(dict(lo=str(B[m]), hi=str(B[m + 1]), order=sorted(alive, key=lambda j: (-v[j](zm), j))))
rank = {}
for j in (1, 2):
    alive = [i for i in (1, 2) if U[i] >= U[j]]
    rank[j] = 1 + sum(1 for i in alive if i != j and (v[i](U[j]) > v[j](U[j]) or (v[i](U[j]) == v[j](U[j]) and i < j)))
R1 = [j for j in (1, 2) if rank[j] <= k]


def clip(poly, c, side):
    """part of the convex polygon with side * (c . f - 1) <= 0 (exact)."""
    out = []
    for i in range(len(poly)):
        p, q = poly[i], poly[(i + 1) % len(poly)]
        gp = side * (c[0] * p[0] + c[1] * p[1] - 1); gq = side * (c[0] * q[0] + c[1] * q[1] - 1)
        if gp <= 0: out.append(p)
        if gp * gq < 0:
            t = gp / (gp - gq); out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    dedup = []
    for p in out:
        if not dedup or dedup[-1] != p: dedup.append(p)
    if len(dedup) > 1 and dedup[0] == dedup[-1]: dedup.pop()
    return dedup if len(dedup) >= 3 else None


def area(poly):
    return abs(sum(poly[i][0] * poly[(i + 1) % len(poly)][1] - poly[(i + 1) % len(poly)][0] * poly[i][1] for i in range(len(poly)))) / 2


def centroid(poly):
    A = 0; cx = 0; cy = 0
    for i in range(len(poly)):
        x0, y0_ = poly[i]; x1, y1_ = poly[(i + 1) % len(poly)]; c = x0 * y1_ - x1 * y0_
        A += c; cx += (x0 + x1) * c; cy += (y0_ + y1_) * c
    return (cx / (3 * A), cy / (3 * A))


# faces of the R_1 support lines crossing int(Q)
faces = [(Q, {})]
lines = [j for j in R1 if min(a[j][0] * x + a[j][1] * y for x, y in Q) < 1 < max(a[j][0] * x + a[j][1] * y for x, y in Q)]
for j in lines:
    nf = []
    for poly, pat in faces:
        s, u = clip(poly, a[j], 1), clip(poly, a[j], -1)
        if s: nf.append((s, {**pat, j: True}))
        if u: nf.append((u, {**pat, j: False}))
    faces = nf
always = [j for j in R1 if j not in lines and max(a[j][0] * x + a[j][1] * y for x, y in Q) <= 1]


def roots(f):
    """exact top-1 by bisection-free closed forms: row 1: Z = f1 + f2/2; row 2: f1/z + f2/(4 z^2) = 1 (quadratic)."""
    import math
    f1, f2 = float(f[0]), float(f[1]); Z = {}
    if float(a[1][0]) * f1 + float(a[1][1]) * f2 <= 1: Z[1] = f1 + f2 / 2
    if float(a[2][0]) * f1 + float(a[2][1]) * f2 <= 1: Z[2] = (f1 + math.sqrt(f1 * f1 + f2)) / 2  # z^2 - f1 z - f2/4 = 0
    return Z


pieces = []
for poly, pat in faces:
    S = sorted(set(always) | {j for j, s in pat.items() if s}); unsup = {j for j, s in pat.items() if not s}
    if len(S) < k:
        c = centroid(poly); pieces.append(dict(face_support=S, slab=None, x=None, label="underfill " + str(S), poly=poly, witness=c)); continue
    for m, sl in enumerate(slabs):
        short = [j for j in S if U[j] <= B[m]]; r = k - len(short)
        elig = [j for j in sl["order"] if j not in unsup]
        if r <= 0 or len(elig) < r: continue
        x = elig[r - 1]
        reg = poly
        if B[m] > 0: reg = clip(reg, (1 / B[m], 1 / v[x](B[m])), -1)
        if reg: reg = clip(reg, (1 / B[m + 1], 1 / v[x](B[m + 1])), 1)
        if not reg or area(reg) == 0: continue
        lab = sorted(set(short) | set(elig[:r]))
        pieces.append(dict(face_support=S, slab=m, x=x, label=str(lab), poly=reg, witness=centroid(reg)))

for p in pieces:  # check every piece label at its witness by solving the roots
    Z = roots(p["witness"]); top = sorted(Z, key=lambda j: (Z[j], j))[:k]
    want = ("underfill " + str(sorted(Z))) if len(Z) < k else str(sorted(top))
    assert want == p["label"], (p["label"], want, p["witness"])

fl = lambda q: [float(q[0]), float(q[1])]
out = dict(rows={1: dict(v="2z", U=2, a=[0.5, 0.25]), 2: dict(v="4z^2", U=1, a=[1.0, 0.25])}, k=k,
           window=dict(P=[0.4, 3.0], y=[0.4, 0.6], feed_vertices=[fl(q) for q in Q]),
           events=[str(b) for b in B[1:]], slabs=slabs, cap_rank=rank, R1=R1, support_lines=lines,
           faces=[dict(support=sorted(set(always) | {j for j, s in pat.items() if s}), poly=[fl(q) for q in poly], area=float(area(poly))) for poly, pat in faces],
           pieces=[dict(label=p["label"], face_support=p["face_support"], slab=p["slab"], x=p["x"], poly=[fl(q) for q in p["poly"]],
                        area=float(area(p["poly"])), witness=fl(p["witness"])) for p in pieces],
           strip_lines={"2 f1 + f2 = 1": "G_1(1/2) = G_2(1/2) = 1 (slab boundary B = 1/2, the crossing)"})
labs = sorted({p["label"] for p in pieces}); out["answers"] = labs
dst = ROOT / "paper/figdata/fig3_example.json"; dst.write_text(json.dumps(out, indent=1))
print("slabs", slabs); print("cap ranks", rank, "R1", R1, "lines", lines)
for p in out["pieces"]: print(p["label"], "slab", p["slab"], "x", p["x"], "area %.4f" % p["area"], "witness", ["%.4f" % t for t in p["witness"]])
print("answers", labs)
