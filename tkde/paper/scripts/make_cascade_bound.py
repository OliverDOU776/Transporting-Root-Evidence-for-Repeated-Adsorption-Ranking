"""Scale of a merged event cascade and the index's cap range (generated/cascade.tex), post hoc after the tkde_r1 reviews
(PLAN 2026-12-01). Reads the pools read-only through code/window/wcore.py; builds each global index once (code/collapse_cpp, as in
the confirmatory run) only to read its first stored abscissa.
Facts used (code/collapse_cpp/cindex.cpp, build loop): a cascade collects every pending event with z <= z_first (1 + 4 tol),
tol = 1e-13, z_first fixed for the cascade, so the band whose intermediate orders are not stored has relative width <= 4e-13.
Bound: along a constant-y ray the cutoff z_k is increasing in ln P with slope >= 1 / max(1, L), L = sup of the companion curves'
log-elasticity z v_j'(z) / v_j(z) = q_{j,a}(z) / q_{j,b}(v_j(z)) on the cutoff range; so one cascade mislabels at most a
ln P-length max(1, L) ln(1 + 4e-13) per ray, i.e. a (ln P, y) share <= max(1, L) ln(1 + 4e-13) / ln(P1 / P0) of a rectangular
window. L is bounded rigorously per row on elementary intervals (between knots of q_a and preimages of knots of q_b), where q_a
is linear in z and q_b linear in v: sup <= max q_a(ends) / min q_b(v(ends)), on sub-intervals refined geometrically (ratio 1.01); on the joint Henry interval the ratio is exactly 1.
Cutoff range: z > f_1 >= P0 y0 >= ZLO for every design window.
Usage: python3 -B make_cascade_bound.py"""
import json, math, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "code/collapse"), str(ROOT / "code/window"), str(ROOT / "code/collapse_cpp")]
import wcore as W  # noqa: E402
import scaling as SC  # noqa: E402
import window_cmp as WC  # noqa: E402
from cindex_cpp import CppIndex  # noqa: E402

TOL = 1e-13
# 2026-12-01 (proof read, PLAN): the band of TRUE events. Stored abscissae of one cascade span at most a factor 1 + 4 tol; every
# stored event lies within relative tol of its true root (crossings: upper end of a bisection bracket of relative width <= tol;
# caps: root tolerance 1e-13), counted on both sides, so the true events of one cascade span at most (1 + 4 tol)(1 + tol)^2.
CAS = math.log1p(4 * TOL) + 2 * math.log1p(TOL)
PRIMARY = ["nist_CO2CH4_298", "nist_CO2N2_298", "nist_CO2CH4_273", "nistm_CH4N2_298", "nistm_CH4N2_273", "nistm_C2H6C2H4_298",
           "nistm_C3H6C3H8_298", "cdftd_CH4N2_298"]
wins = [r["window"] for f in sorted((ROOT / "results/window").glob("wcmp_conf1_*.jsonl")) for r in map(json.loads, f.open()) if r["kind"] == "window"]
ZLO = min(w["P0"] * w["y0"] for w in wins); DLNP = min(math.log(w["P1"] / w["P0"]) for w in wins)  # the confirmatory windows
RATIO = 1.01  # sub-intervals have z1 / z0 <= 1.01 in addition to the knot breakpoints
BIG = 1e3  # rows with a larger elasticity bound are reported separately


def row_sup(Pl, j, U):
    a, b = int(Pl.A[j]), int(Pl.B[j])
    v = lambda z: Pl.inv(np.full(np.size(z), b), Pl.fpi(np.full(np.size(z), a), np.atleast_1d(z)))
    vinv = lambda p: Pl.inv(np.full(np.size(p), a), Pl.fpi(np.full(np.size(p), b), np.atleast_1d(p)))
    ka = Pl.PK[a, :Pl.NK[a]]; kb = Pl.PK[b, :Pl.NK[b]]
    vU = float(v(U)[0])
    zb = vinv(kb[(kb > 0) & (kb < vU)]) if np.any((kb > 0) & (kb < vU)) else np.array([])
    z_henry = min(Pl.PK[a, 1], float(vinv(np.array([Pl.PK[b, 1]]))[0]))  # both on origin segments below this: ratio exactly 1
    grid = ZLO * RATIO ** np.arange(int(math.log(max(U, ZLO) / ZLO) / math.log(RATIO)) + 1)  # geometric refinement (tightens the bound)
    br = np.unique(np.concatenate([[max(ZLO, 0.0), U], ka[(ka > ZLO) & (ka < U)], zb[(zb > ZLO) & (zb < U)], grid[grid < U]]))
    br = br[(br >= ZLO) & (br <= U)]
    if len(br) < 2: return 1.0
    z0, z1 = br[:-1], br[1:]
    qa = np.maximum(Pl.fq(np.full(len(z0), a), z0), Pl.fq(np.full(len(z1), a), z1))
    qb = np.minimum(Pl.fq(np.full(len(z0), b), v(z0)), Pl.fq(np.full(len(z1), b), v(z1)))
    e = np.where(z1 <= z_henry, 1.0, qa / qb)
    return float(e.max())


out = {}; M = {}
for f in sorted((ROOT / "results/window").glob("wcmp_conf1_*.jsonl")):
    stem = f.stem.replace("wcmp_conf1_", ""); head = json.loads(f.open().readline())
    curves, pairs = W.load_pool(head["source"], head["family"], head["T"]); Pl = W.Pool(curves, pairs); U = SC.caps(Pl)
    cx = CppIndex(Pl, 50, 1e-7, float(U.max()) * 1.0001, 128)
    sups = np.array([row_sup(Pl, j, float(U[j])) for j in range(Pl.N)])
    out[stem] = dict(N=Pl.N, L=float(sups.max()), n_big=int((sups > BIG).sum()), L_rest=float(sups[sups <= BIG].max()),
                     first_q_min=float(Pl.QK[:, 1].min()), L_med=float(np.median(sups)), U_min=float(U.min()), B0=float(cx.B[0]), z_min=1e-7,
                     share_bound=max(1.0, float(sups.max())) * CAS / DLNP)
    print(stem, out[stem], flush=True)
P = [out[s] for s in PRIMARY]; A = list(out.values())


def sci(x, up=False):
    e = int(math.floor(math.log10(abs(x)))); m = x / 10 ** e
    if up: m = math.ceil(m * 100 - 1e-9) / 100  # upper bounds are rounded up (proof read 2026-12-01: 7.36e-10 was printed as 7.3)
    if m >= 10: m, e = m / 10, e + 1
    return "\\ensuremath{" + (f"{m:.2f}" if up else f"{m:.1f}") + f"\\times 10^{{{e}}}" + "}"


Bd = [p for p in A if p["L"] <= BIG]; Ob = [p for p in A if p["L"] > BIG]
M = dict(CasTolRel=sci(4 * TOL), CasRootTol=sci(TOL), CasPools=str(len(A)), CasPoolsBounded=str(len(Bd)), CasElastMaxBounded=f"{max(p['L'] for p in Bd):.0f}",
         CasShareMaxBounded=sci(max(p["share_bound"] for p in Bd), up=True), CasBigRows=str(sum(p["n_big"] for p in A)),
         CasElastRestMax=f"{max(p['L_rest'] for p in A):.0f}", CasElastMedMax=f"{max(p['L_med'] for p in A):.1f}",
         CasBigFirstQ=sci(min(p["first_q_min"] for p in Ob)) if Ob else "--", CasDlnPMin=f"{DLNP:.3f}", CasZlo=sci(ZLO),
         CapUminAll=sci(min(p["U_min"] for p in A)))
assert all(p["U_min"] > p["z_min"] for p in A), "a cap lies below z_min"
(ROOT / "paper/generated/cascade.tex").write_text("% generated by paper/scripts/make_cascade_bound.py; do not edit\n" +
                                                "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in M.items()))
(ROOT / "results/analysis/cascade_bound.json").write_text(json.dumps(out, indent=1))
for k, v in M.items(): print(k, "=", v)
