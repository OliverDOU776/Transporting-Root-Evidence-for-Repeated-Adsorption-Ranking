"""Answer-map data for one real window (teaser / operator figure). Read-only use of code/ (run with python -B).

  python -B make_fig1_data.py <src> <fam> <T> <window name> <k> <out.json> [conf1 jsonl]

Rebuilds the same global index as the confirmatory harness (K = 50, zmin = 1e-7, zmax = 1.0001 max U, 128 cells), runs the
operator loop of wop_core.window_labels while keeping each emitted piece polygon (and each underfill face), and checks that
the label set equals the C++ operator's. If the conf1 file is given, the time-matched lattice size n* of that window and k is
read from it and the lattice labels are recomputed with the index point query; the answers the lattice misses are marked.
Polygons are stored in feed space (f1, f2) and, densified, in the design coordinates (ln P, y) where the window is a
rectangle and the lattice is uniform."""
import json, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "code/collapse"), str(ROOT / "code/window"), str(ROOT / "code/collapse_cpp")]
import wcore as W  # noqa: E402
from cindex_cpp import CppIndex  # noqa: E402
from wop_cpp import window_labels_cpp  # noqa: E402
import wop_core as WC  # noqa: E402
from window_cmp import design, quad, lattice_pts, IndexPoints, pwcw  # noqa: E402

src, fam, T, wname, k, out = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4], int(sys.argv[5]), Path(sys.argv[6])
conf = Path(sys.argv[7]) if len(sys.argv) > 7 else None
curves, pairs = W.load_pool(src, fam, T); Pl = W.Pool(curves, pairs); N = Pl.N
Cj = np.minimum(Pl.PIMAX[Pl.A], Pl.PIMAX[Pl.B])
U0 = np.where(Cj >= Pl.PIMAX[Pl.A], Pl.PMAX[Pl.A], Pl.inv(Pl.A, np.minimum(Cj, Pl.PIMAX[Pl.A]), iters=60))
cx = CppIndex(Pl, 50, 1e-7, float(U0.max()) * 1.0001, 128)
w = [x for x in design("grid:20261128:8") if x["name"] == wname]
assert len(w) == 1, wname
w = w[0]; Q = quad(w)


def pieces(idx, Q, k):
    """wop_core.window_labels, keeping every positive-area piece polygon with its label."""
    Rk = idx.R[idx.Rrank <= k]; RUk = idx.U[Rk]; A1, A2 = idx.a1[Rk], idx.a2[Rk]
    g = np.array([[A1[i] * x + A2[i] * y for x, y in Q] for i in range(len(Rk))]) if len(Rk) else np.zeros((0, len(Q)))
    always = g.max(1) <= 1 if len(g) else np.zeros(0, bool); cross = (g.min(1) <= 1) & ~always if len(g) else np.zeros(0, bool)
    lines = np.flatnonzero(cross); faces = WC.arrangement(Q, A1, A2, lines); nB = len(idx.B); amin = WC.AREA_REL * WC.area(Q)

    def row_r(m, r, unsup):
        c = 0
        for p, j in enumerate(idx.LS[m]):
            if int(j) in unsup: continue
            c += 1
            if c == r: return p
        return None

    def rk(m, sup_sel): return k - int(np.count_nonzero(sup_sel & (RUk <= idx.B[m])))

    def slab_of(f1, f2, sup_sel, unsup):
        lo, hi = 0, nB
        while lo < hi:
            mid = (lo + hi) // 2; r = rk(mid, sup_sel)
            if r <= 0: ok = True
            else:
                p = row_r(mid, r, unsup); ok = p is not None and f1 / idx.B[mid] + f2 / idx.VS[mid][p] <= 1.0
            if ok: hi = mid
            else: lo = mid + 1
        return lo - 1

    out, face_polys = [], []
    for poly, pat in faces:
        if WC.area(poly) <= amin: continue
        sup_sel = always.copy()
        for li, v in pat.items(): sup_sel[li] = v
        unsup = set(Rk[~sup_sel].tolist()); face_polys.append([list(map(float, p)) for p in poly])
        if int(sup_sel.sum()) < k:
            out.append(dict(label=["UNDERFILL"] + sorted(Rk[sup_sel].tolist()), poly=poly, slab=None, x=None)); continue
        ms = [slab_of(x, y, sup_sel, unsup) for x, y in poly]
        for m in range(max(min(ms) - 1, 0), min(max(ms) + 1, nB - 1) + 1):
            r = rk(m, sup_sel)
            if r <= 0: continue
            p = row_r(m, r, unsup)
            if p is None: continue
            reg = WC.clip(poly, (1.0 / idx.B[m], 1.0 / idx.VS[m][p]), -1)
            if reg is not None and m + 1 < nB: reg = WC.clip(reg, (1.0 / idx.B[m + 1], 1.0 / idx.VSR[m][p]), 1)
            if reg is None or WC.area(reg) <= amin: continue
            short = Rk[sup_sel & (RUk <= idx.B[m])]; longs = [int(j) for j in idx.LS[m] if int(j) not in unsup][:r]
            out.append(dict(label=sorted(set(short.tolist()) | set(longs)), poly=reg, slab=int(m), x=int(idx.LS[m][p])))
    return out, face_polys, [int(Rk[i]) for i in lines]


def to_design(poly, n=40):
    """densify a feed-space polygon's edges and map to (ln P, y)."""
    pts = []
    for i in range(len(poly)):
        a, b = np.array(poly[i]), np.array(poly[(i + 1) % len(poly)])
        for t in np.linspace(0, 1, n, endpoint=False): pts.append(a + t * (b - a))
    pts = np.array(pts); P = pts.sum(1); return np.c_[np.log(P), pts[:, 0] / P].tolist()


pcs, faces, lines = pieces(cx, Q, k)
lab_cpp, wit, st = window_labels_cpp(cx, Q, k, want_area=True)
key = lambda l: tuple(l) if l[0] != "UNDERFILL" else ("UNDERFILL",) + tuple(l[1:])
labs_py = {key(p["label"]) for p in pcs}
assert labs_py == set(lab_cpp), ("python/C++ label sets differ", len(labs_py), len(lab_cpp))
aQ = st["area_Q"][1]; AR = {l: st["area"][l][1] / aQ for l in lab_cpp}
pw, cw = pwcw(lab_cpp)
res = dict(source=src, family=fam, T=T, N=int(N), window=w, k=k, n_labels=len(lab_cpp), pw=sorted(pw), cw=sorted(cw),
           support_lines=lines, faces=[to_design(f) for f in faces], pieces=[], lattice=None)
res["label_area_frac"] = [dict(label=list(l), area_frac=AR[l]) for l in sorted(lab_cpp, key=lambda l: -AR[l])]  # exact, from the operator
assert abs(sum(AR.values()) - 1) < 1e-6, ("label areas do not close", sum(AR.values()))
for p in pcs:  # label_area_frac = the whole material region's share of the window in (ln P, y), NOT this piece's share
    l = key(p["label"]); res["pieces"].append(dict(label=list(l), label_area_frac=AR[l], slab=p["slab"], x=p["x"],
                                                     feed=[list(map(float, q)) for q in p["poly"]], design=to_design(p["poly"])))
if conf is not None:
    rec = [json.loads(s) for s in conf.open()]
    rec = [r for r in rec if r.get("kind") == "window" and r["window"]["name"] == wname and r["k"] == k]
    assert len(rec) == 1; rec = rec[0]; n = int(rec["ilat_tm"]["n"])
    P, y = lattice_pts(w, n); ip = IndexPoints(cx); labs, _ = ip.labels(P, y, k); found = set(labs)
    missing = sorted(set(lab_cpp) - found, key=lambda l: -AR[l])
    assert len(missing) == rec["ilat_tm"]["missing"], ("lattice recount differs from the stored record", len(missing), rec["ilat_tm"]["missing"])
    res["lattice"] = dict(n=n, lnP=np.log(P).tolist(), y=y.tolist(), label=[list(l) for l in labs], missing=[list(l) for l in missing],
                          missing_area=[AR[l] for l in missing], stored=rec["ilat_tm"], exact_us=rec["exact"]["us"])
out.parent.mkdir(parents=True, exist_ok=True); out.write_text(json.dumps(res))
print(src, fam, T, wname, "k", k, "labels", len(lab_cpp), "pieces", len(pcs), "lines", len(lines), "pw", len(pw), "cw", len(cw))
if res["lattice"]: print("lattice n", res["lattice"]["n"], "missing", len(res["lattice"]["missing"]), "areas", ["%.2e" % a for a in res["lattice"]["missing_area"]])
