"""DP-1 kill test (pre-registered in notes/PLAN.md): Raoult dew-point ranking over Landolt Antoine curves, plain numpy.

y1 P / p1(T) + y2 P / p2(T) = 1, p_i(T) = exp(A - B/(T + C)) [Pa], support [Tlo, Thi] = [max Tmin, min Tmax] (two-sided).
Score lnS = ln p2(T*) - ln p1(T*) (S = (x1/x2)/(y1/y2)). Variants: DP-max (lnS desc), DP-target (|lnS| asc).
Gates (PLAN.md): G1 residue, G2 static orders, G3 dc_4x2 oracle visits vs seed-free ends-only level bounds.
Validity rule (data, before results): drop rows with B <= 0, Tmax <= Tmin, or Tmin + C <= 0.
Usage: dp_kill.py <out.json>
"""
import hashlib
import json
import sys
import time
from pathlib import Path

import chemicals
import numpy as np
import pandas as pd

SEED, NPAIRS, MINW, KS = 20261128, 100_000, 10.0, (1, 10, 50)
TOL = 1e-7  # v2 bug fix (2026-11-27): inclusive comparisons in ln S; logit(x) via 1-x loses digits when x ~ 1 (GPT r1 audit)
t0 = time.time()
src = Path(chemicals.__file__).parent / "Vapor Pressure" / "Landolt_antoine_V20.tsv"
d = pd.read_csv(src, sep="\t")
rep = {"source": str(src.name), "sha256": hashlib.sha256(src.read_bytes()).hexdigest(), "chemicals": chemicals.__version__, "rows": len(d)}
d = d.sort_values(["CAS"], kind="stable")
d["w"] = d.Tmax - d.Tmin
d = d.loc[d.groupby("CAS")["w"].idxmax()]  # widest range per CAS (no duplicates in V20; rule kept for the record)
d = d[(d.B > 0) & (d.Tmax > d.Tmin) & (d.Tmin + d.C > 0)].reset_index(drop=True)
if __import__("os").environ.get("DP_CLEAN") == "1":  # EXPLORATORY post-hoc amendment (not pre-registered): placeholder ranges, implausible ends
    _lo = d.A - d.B / (d.Tmin + d.C); _hi = d.A - d.B / (d.Tmax + d.C)
    d = d[(d.Tmin > 1.0) & (_lo >= np.log(1e-2)) & (_hi <= np.log(1e8))].reset_index(drop=True); rep["clean_filter"] = True
rep["valid_compounds"] = len(d)
A, B, C, Tmin, Tmax = (d[c].to_numpy(float) for c in ("A", "B", "C", "Tmin", "Tmax"))
n = len(d)
# eligible pairs: joint width >= MINW
iu, ju = np.triu_indices(n, 1)
wj = np.minimum(Tmax[iu], Tmax[ju]) - np.maximum(Tmin[iu], Tmin[ju])
el = np.flatnonzero(wj >= MINW); rep["eligible_pairs"] = int(len(el)); rep["all_pairs"] = int(len(iu))
pick = np.random.Generator(np.random.PCG64(SEED)).choice(len(el), NPAIRS, replace=False)
I, J = iu[el[pick]], ju[el[pick]]; del iu, ju, wj
Tlo = np.maximum(Tmin[I], Tmin[J]); Thi = np.minimum(Tmax[I], Tmax[J]); Tmid = 0.5 * (Tlo + Thi)
lp = lambda k, T: A[k] - B[k] / (T + C[k])  # noqa: E731
swap = lp(I, Tmid) > lp(J, Tmid)  # component 1 = lower pressure at the joint-range midpoint
c1 = np.where(swap, J, I); c2 = np.where(swap, I, J)
L1lo, L2lo, L1hi, L2hi = lp(c1, Tlo), lp(c2, Tlo), lp(c1, Thi), lp(c2, Thi)  # ln p at support ends
# window from pressure-range coverage only: pair supported for every y iff P in [max_i p_i(Tlo), min_i p_i(Thi)]
plo = np.maximum(L1lo, L2lo); phi = np.minimum(L1hi, L2hi)
lgrid = np.linspace(np.log(1e1), np.log(1e8), 701)
cov = np.array([np.mean((plo <= g) & (g <= phi)) for g in lgrid]); peak = float(cov.max())
if peak >= 0.5:
    win = lgrid[cov >= 0.5]; lP0, lP1 = float(win.min()), float(win.max())
else:
    gpk = float(lgrid[cov.argmax()]); lP0, lP1 = gpk - np.log(10), gpk + np.log(10)
rep["window"] = dict(peak_coverage=peak, P_bar=[float(np.exp(lP0) / 1e5), float(np.exp(lP1) / 1e5)])
Ps = np.exp(np.linspace(lP0, lP1, 16)); ys = np.linspace(0.05, 0.95, 16)
cells = [(float(P), float(y)) for y in ys for P in Ps]; m = len(cells)
print("valid", n, "eligible", len(el), "window bar", rep["window"], flush=True)


def solve(P, y, mask=None):
    """Exact lnS (NaN where unsupported) and x1 at condition (P, y); also support masks above/below."""
    lf1, lf2 = np.log(P * y), np.log(P * (1 - y))
    ghi = np.exp(lf1 - L1hi) + np.exp(lf2 - L2hi); glo = np.exp(lf1 - L1lo) + np.exp(lf2 - L2lo)
    sup = (ghi <= 1) & (glo >= 1)
    lo, hi = Tlo[sup].copy(), Thi[sup].copy(); a, b = c1[sup], c2[sup]
    for _ in range(56):
        mid = 0.5 * (lo + hi); g = np.exp(lf1 - lp(a, mid)) + np.exp(lf2 - lp(b, mid))
        big = g > 1; lo = np.where(big, mid, lo); hi = np.where(big, hi, mid)
    T = 0.5 * (lo + hi); lnS = np.full(NPAIRS, np.nan); x1 = np.full(NPAIRS, np.nan)
    lnS[sup] = lp(b, T) - lp(a, T); x1[sup] = np.exp(lf1 - lp(a, T))
    Tst = np.full(NPAIRS, np.nan); Tst[sup] = T
    return lnS, x1, sup, ghi > 1, glo < 1, Tst


def logit_lnS(x, y):
    with np.errstate(divide="ignore", invalid="ignore"):
        xc = np.clip(x, 0.0, 1.0)
        return np.log(xc) - np.log1p(-xc) - np.log(y / (1 - y))


LNS = np.full((NPAIRS, m), np.nan); X1 = np.full((NPAIRS, m), np.nan); TS = np.full((NPAIRS, m), np.nan)
RLO = np.full((NPAIRS, m), np.nan); RHI = np.full((NPAIRS, m), np.nan)  # residue lnS interval for unsupported
ELO = np.full((NPAIRS, m), np.nan); EHI = np.full((NPAIRS, m), np.nan)  # seed-free ends-only lnS interval for supported
for t, (P, y) in enumerate(cells):
    lnS, x1, sup, above, below, T = solve(P, y); LNS[:, t] = lnS; X1[:, t] = x1; TS[:, t] = T
    f1, f2 = P * y, P * (1 - y)
    q1hi, q2hi, q1lo, q2lo = f1 / np.exp(L1hi), f2 / np.exp(L2hi), f1 / np.exp(L1lo), f2 / np.exp(L2lo)
    xl = np.where(above, 1 - q2hi, np.where(below, q1lo, np.nan)); xu = np.where(above, q1hi, np.where(below, 1 - q2lo, np.nan))
    RLO[:, t] = logit_lnS(xl, y); RHI[:, t] = logit_lnS(xu, y)
    el_ = np.maximum(q1hi, 1 - q2lo); eu = np.minimum(q1lo, 1 - q2hi)
    ELO[:, t] = np.where(sup, logit_lnS(el_, y), np.nan); EHI[:, t] = np.where(sup, logit_lnS(eu, y), np.nan)
print("solved", m, "cells", round(time.time() - t0, 1), "s; supported per cell median", float(np.median(np.isfinite(LNS).sum(0))), flush=True)
SUP = np.isfinite(LNS)
rep["supported_per_cell"] = dict(median=float(np.median(SUP.sum(0))), min=int(SUP.sum(0).min()), max=int(SUP.sum(0).max()))

# dc_4x2 seeds: blocks of 4 log-P x 2 y over the grid; dominating corner per block
lPc = np.log([c[0] for c in cells]); Yc = np.array([c[1] for c in cells])
bp = np.minimum(3, ((lPc - lPc.min()) / np.ptp(lPc) * 4).astype(int)); by = np.minimum(1, ((Yc - Yc.min()) / np.ptp(Yc) * 2).astype(int))
F1 = np.array([c[0] * c[1] for c in cells]); F2 = np.array([c[0] * (1 - c[1]) for c in cells])
blocks = []
for a in range(4):
    for b in range(2):
        idx = np.flatnonzero((bp == a) & (by == b))
        if len(idx):
            f1s, f2s = F1[idx].max(), F2[idx].max(); Psd = f1s + f2s; _, xs, sups, *_ = solve(Psd, f1s / Psd)
            blocks.append((idx, f1s, f2s, xs, sups))


def lnS_bounds_from_x(xl, xu, y):
    return logit_lnS(xl, y), logit_lnS(xu, y)


def lower_abs(lo, hi):
    return np.where((lo <= 0) & (hi >= 0), 0.0, np.minimum(np.abs(lo), np.abs(hi)))


def ov(order_true, order_other, k):
    return len(set(order_true[:k]) & set(order_other[:k])) / k


out = {}
center = 8 * 16 + 8
for var in ("DP-max", "DP-target"):
    key = (lambda v: -v) if var == "DP-max" else (lambda v: np.abs(v))  # smaller key = better
    K = np.where(SUP, key(LNS), np.inf)
    res = {}
    for k in KS:
        cut = np.sort(K, axis=0)[k - 1]  # k-th best key per cell (exact)
        # G1 residue: unsupported provably at least as good as the k-th
        if var == "DP-max":
            Rm = np.isfinite(RLO) & (-RLO <= cut[None, :] + TOL)
        else:
            Rm = np.isfinite(RLO) & np.isfinite(RHI) & (np.maximum(np.abs(RLO), np.abs(RHI)) <= cut[None, :] + TOL)
        per = Rm.sum(0); dist = int(Rm.any(1).sum())
        g1 = dict(residue_median=float(np.median(per)), residue_p90=float(np.percentile(per, 90)), residue_distinct=dist,
                  residue_distinct_frac=dist / NPAIRS, pass_=bool(np.median(per) <= 1 and dist <= 0.02 * NPAIRS))
        # G3 oracle visits (exact cut); A = seed-free ends-only bounds; B = min(transport, ends-only)
        if var == "DP-max":
            visA = int((SUP & (-EHI <= cut[None, :] + TOL)).sum())
        else:
            visA = int((SUP & (lower_abs(ELO, EHI) <= cut[None, :] + TOL)).sum())
        visB = 0
        for idx, f1s, f2s, xs, sups in blocks:
            for t in idx:
                P, y = cells[t]; c1t, c2t = P * y / f1s, P * (1 - y) / f2s
                tl, tu = lnS_bounds_from_x(c1t * xs, 1 - c2t * (1 - xs), y)  # NaN where unsupported at seed
                lo = np.where(np.isfinite(tl), np.maximum(tl, ELO[:, t]), ELO[:, t]); hi = np.where(np.isfinite(tu), np.minimum(tu, EHI[:, t]), EHI[:, t])
                visB += int((SUP[:, t] & ((-hi <= cut[t] + TOL) if var == "DP-max" else (lower_abs(lo, hi) <= cut[t] + TOL))).sum())
        g3 = dict(visits_exhaustive=int(SUP.sum()), visits_seedfree_ends=visA, visits_dc4x2=visB, ratio=visB / max(visA, 1),
                  pass_=bool(visB <= 0.5 * visA))
        res[k] = dict(G1=g1, G3=g3)
    # G2 static orders (restricted to candidates supported at the target cell), top-10 / top-1 overlap
    true_ord = np.argsort(K, axis=0, kind="stable")
    Thi_g = None
    statics = {}
    lnS_mid = (A[c2] - B[c2] / (Tmid + C[c2])) - (A[c1] - B[c1] / (Tmid + C[c1]))
    statics["ratio_at_midpoint"] = key(lnS_mid)
    statics["stale_centre_cell"] = np.where(np.isfinite(LNS[:, center]), key(LNS[:, center]), np.inf)
    for name, s in statics.items():
        o10, o1 = [], []
        for t in range(m):
            ks = np.where(SUP[:, t], s, np.inf); oo = np.argsort(ks, kind="stable")
            o10.append(ov(true_ord[:, t], oo, 10)); o1.append(ov(true_ord[:, t], oo, 1))
        statics[name] = dict(top10_median=float(np.median(o10)), top1_mean=float(np.mean(o1)))
    gord = {}
    for sign, nm in ((1, "g_cap_desc"), (-1, "g_cap_asc")):
        o10 = []
        for t, (P, y) in enumerate(cells):
            g = P * y / np.exp(L1hi) + P * (1 - y) / np.exp(L2hi); ks = np.where(SUP[:, t], -sign * g, np.inf); oo = np.argsort(ks, kind="stable")
            o10.append(ov(true_ord[:, t], oo, 10))
        gord[nm] = dict(top10_median=float(np.median(o10)))
    statics.update(gord)
    best = max(v["top10_median"] for v in statics.values())
    # boundary diagnostics for the top-1
    tops = true_ord[0]; Tt = TS[tops, np.arange(m)]; wid = Thi[tops] - Tlo[tops]
    edge = np.minimum(Tt - Tlo[tops], Thi[tops] - Tt) / wid
    out[var] = dict(k=res, G2=dict(static=statics, best_top10_median=best, pass_=bool(best <= 0.5)),
                    top1_edge_distance_median=float(np.nanmedian(edge)), top1_within_1pct_of_edge=float(np.mean(edge < 0.01)),
                    top1_distinct=int(len(set(tops.tolist()))))
    print(var, json.dumps(out[var], default=float), flush=True)
rep["variants"] = out; rep["seconds"] = round(time.time() - t0, 1)
Path(sys.argv[1]).parent.mkdir(parents=True, exist_ok=True); Path(sys.argv[1]).write_text(json.dumps(rep, indent=2, default=float))
print("DP1_DONE", rep["seconds"], "s")
