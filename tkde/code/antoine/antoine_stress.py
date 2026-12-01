"""Antoine two-sided-support stress test (protocol section 8). For every window of the design:
 (a) endpoint filters over all 8.27M eligible pairs: rows eligible throughout W (both support tests at the four vertices),
     nowhere (all vertices fail the same side; exact, the eligible set at a point is the strip a_hi.f <= 1 <= a_lo.f), partly
     (split into upper-crossing only = lower-supported throughout, and lower-crossing);
 (b) one-sided index (C++ AntoineIndex, K = 50) on the ROSTER = rows lower-supported throughout W and supported somewhere in W
     (their upper support lines may cross W: the one-sided case, handled by the R_k arrangement) + exact window operator for
     k = 1/10/50; witness check of <= 200 labels per k: exact top-k at the witness under the (root, local id) order of the index
     (roots by bisection in T) over the supported roster rows; a mismatch is 'within resolution' when the k-th and (k+1)-th
     roots differ by <= 1e-10 relative (ties of duplicated or near-duplicated Antoine curves), else a failure;
 (c) n x n lattice (log P, y): does any partly eligible pair, supported at the point, enter the top-k of the full two-sided
     roster? Candidates pre-filtered soundly: a partly eligible row can enter somewhere in W only if max(L_j, root_j(f_lo)) <
     t_hi = k-th smallest throughout root at f_hi (roots are nondecreasing in f1 and f2; k-th order statistics too);
 (d) compound-cached full scan (bisection on ln t over all supported pairs, T_c(t) cached per compound) at 3 lattice points
     per window and k: time per point, and its top-k equals the (c) path (throughout top-k merged with entering candidates),
     both under the (root, ID) order (2026-11-28: rows tied at the k-th root, i.e. identical Antoine rows from compounds with
     the same (A, B, C) under different CAS numbers, are resolved by ID; scan_below_kth records the untied count); a
     disagreement whose swapped rows all have roots within 1e-10 (relative) of the scan's k-th root is within resolution, as in (b).
Times are per-thread CPU seconds (time.thread_time; 2026-11-28, robust to time-slicing on the shared host).
Usage: antoine_stress.py <design-seed> <ncorner> <tag> [first_window:last_window] [n_lattice]"""
import json, os, resource, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
sys.path[:0] = [str(HERE), str(ROOT / "code/collapse_cpp"), str(ROOT / "code/collapse")]
import ant_common as AC  # noqa: E402
from cindex_cpp import AntoineIndex  # noqa: E402
from wop_cpp import window_labels_cpp  # noqa: E402

DP1 = json.loads((ROOT / "results/dp1/dp1_kill_clean_EXPLORATORY.json").read_text())["window"]["P_bar"]
LMIN, LMAX, YMIN, YMAX = np.log(DP1[0] * 1e5), np.log(DP1[1] * 1e5), 0.01, 0.99  # Pa
KS = (1, 10, 50)


def design(seed, nc):
    rng = np.random.default_rng(seed); out = []
    for wf in (0.05, 0.20, 0.60):
        for hf in (0.05, 0.20, 0.60):
            for c in range(nc):
                u, v = rng.uniform(0, 1 - wf), rng.uniform(0, 1 - hf); l0 = LMIN + u * (LMAX - LMIN); y0 = YMIN + v * (YMAX - YMIN)
                out.append(dict(name=f"w{wf}_h{hf}_c{c}", P0=float(np.exp(l0)), P1=float(np.exp(l0 + wf * (LMAX - LMIN))), y0=float(y0), y1=float(y0 + hf * (YMAX - YMIN))))
    return out


def quad(w):
    P0, P1, y0, y1 = w["P0"], w["P1"], w["y0"], w["y1"]
    return [(P0 * y0, P0 * (1 - y0)), (P0 * y1, P0 * (1 - y1)), (P1 * y1, P1 * (1 - y1)), (P1 * y0, P1 * (1 - y0))]


def rss_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6


def kth_root_hi(R, thr, f1, f2, k):
    sup = thr[R.supported(f1, f2, thr)]; z = np.full(len(thr), np.inf)
    z[np.isin(thr, sup, assume_unique=True)] = R.roots(f1, f2, sup)
    return np.sort(z)[[kk - 1 for kk in k]]


def full_scan(R, cmp, f1, f2, k):
    """compound-cached exact top-k at one point over all pairs (two-sided support)."""
    A, B, C = cmp[:3]; t0 = time.thread_time(); sup = np.flatnonzero(R.supported(f1, f2)); lo, hi = np.log(f1), float(R.lUa[sup].max()) + 1e-9
    if len(sup) < k: return None, time.thread_time() - t0, len(sup), len(sup)
    for _ in range(64):
        m = 0.5 * (lo + hi); t = np.exp(m)
        with np.errstate(invalid="ignore", divide="ignore"): Tc = B / (A - m) - C
        c = int(R.below(t, f1, f2, sup, Tc).sum())
        if c >= k: hi = m
        else: lo = m
    with np.errstate(invalid="ignore", divide="ignore"): Tc = B / (A - hi) - C
    S = sup[R.below(np.exp(hi), f1, f2, sup, Tc)]
    # (root, ID) order of the protocol: rows tied at the k-th root (identical Antoine rows) are resolved by ID (2026-11-28)
    Sk = S[np.lexsort((S, R.roots(f1, f2, S)))[:k]] if len(S) > k else S
    return set(Sk.tolist()), time.thread_time() - t0, len(sup), len(S)


def scan_agreement(R, f1, f2, S, mine, rel=1e-10):
    """(d): (equal, within_resolution); within resolution as in (b): every swapped row's root lies within rel of the scan's k-th root."""
    if S is None or S == mine: return S == mine, False
    zk = float(R.roots(f1, f2, np.array(sorted(S))).max()); zs = R.roots(f1, f2, np.array(sorted(S ^ mine)))
    return False, bool(np.all(np.abs(zs / zk - 1) <= rel))


if __name__ == "__main__":
    seed, nc, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    span = [int(x) for x in sys.argv[4].split(":")] if len(sys.argv) > 4 else None; NLAT = int(sys.argv[5]) if len(sys.argv) > 5 else 33
    out = ROOT / f"results/antoine/astress_{tag}_s{seed}.jsonl"; out.parent.mkdir(exist_ok=True); fo = out.open("a")
    t0 = time.thread_time(); cmp, meta = AC.load(); ia, ib, Tlo, Thi = AC.pairs(*cmp); R = AC.Rows(cmp, ia, ib, Tlo, Thi); tprep = time.thread_time() - t0
    N = len(ia); head = dict(kind="head", **meta, pairs=N, prep_seconds=tprep, rss_gb=rss_gb(), domain_Pa=[float(np.exp(LMIN)), float(np.exp(LMAX))], seed=seed, nlat=NLAT, clock="thread_cpu", affinity=sorted(os.sched_getaffinity(0)), loadavg=os.getloadavg())
    fo.write(json.dumps(head) + "\n"); fo.flush(); print(json.dumps(head), flush=True)
    W = design(seed, nc); W = W[span[0]:span[1]] if span else W
    for w in W:
        Q = quad(w); rec = dict(kind="window", **w)
        # (a)
        t1 = time.thread_time()
        gh = np.max([R.hi1 * q[0] + R.hi2 * q[1] for q in Q], 0); ghmin = np.min([R.hi1 * q[0] + R.hi2 * q[1] for q in Q], 0)
        gl = np.min([R.lo1 * q[0] + R.lo2 * q[1] for q in Q], 0); glmax = np.max([R.lo1 * q[0] + R.lo2 * q[1] for q in Q], 0)
        now_m = (ghmin > 1) | (glmax < 1); ros_m = (gl >= 1) & ~now_m; thr = np.flatnonzero(ros_m); par = np.flatnonzero(~ros_m & ~now_m)
        rec.update(filter_seconds=time.thread_time() - t1, throughout=int(((gh <= 1) & (gl >= 1)).sum()), nowhere=int(now_m.sum()), roster=len(thr),
                   upper_crossing_in_roster=int(((gh > 1) & ros_m).sum()), lower_crossing=len(par))
        del gh, ghmin, gl, glmax, ros_m, now_m
        print(w["name"], "filters %.1fs roster %d lower-crossing %d" % (rec["filter_seconds"], len(thr), len(par)), flush=True)
        # (b)
        f1v = [q[0] for q in Q]; f2v = [q[1] for q in Q]; zmin = 0.5 * min(f1v); U = np.exp(R.lUa[thr])
        ix = AntoineIndex(R.params(thr), 50, zmin, float(U.max()) * 1.0001, 128); print("  build %.1fs events %d caps %d" % (ix.build_seconds, len(ix.B), len(ix.R)), flush=True)
        rec.update(build_seconds=ix.build_seconds, events=len(ix.B), caps=len(ix.R), bytes=ix.bytes, near_tangent=ix.near_tangent, unresolved=ix.unresolved,
                   pool_median=float(np.median(ix.pool_sizes)), rss_gb=rss_gb())
        rec["k"] = {}
        for k in KS:
            t3 = time.thread_time(); lab, wit, st = window_labels_cpp(ix, Q, k); L = sorted(lab, key=str)[:200]; wf = 0; wres = 0; tie = 0; gaps = []
            for l in L:
                f1, f2 = wit[l]; S = np.asarray([j for j in l if j != "UNDERFILL"], np.int64); supl = np.flatnonzero(R.supported(f1, f2, thr))
                if l and l[0] == "UNDERFILL": wf += set(supl.tolist()) != set(S.tolist()); continue
                if not np.isin(S, supl).all(): wf += 1; continue
                t = float(R.roots(f1, f2, thr[S]).max()); C = supl[R.below(t * (1 + 1e-9), f1, f2, thr[supl])]
                zc = R.roots(f1, f2, thr[C]); o = np.lexsort((C, zc)); top = set(C[o[:k]].tolist())
                zo = np.sort(zc); gap = (zo[k] / zo[k - 1] - 1) if len(zo) > k else np.inf; gaps.append(float(min(gap, 1.0)))
                tie += int(gap <= 1e-6)
                if top != set(S.tolist()):
                    if gap <= 1e-10: wres += 1
                    else: wf += 1
            rec["k"][k] = dict(labels=len(lab), us=st["us_core"], lines=st["lines"], faces=st["faces"], predicates=st["predicates"], witness_checked=len(L),
                               witness_fail=wf, witness_within_resolution=wres, near_tie_1e6=tie, min_gap=min(gaps) if gaps else None, below_zmin=st["below_zmin"], beyond=st["beyond"],
                               underfill=sum(1 for l in lab if l and l[0] == "UNDERFILL"), check_seconds=time.thread_time() - t3)
            print("  k", k, "labels", len(lab), "wf", wf, "within-res", wres, "us %.0f" % st["us_core"], "lines", st["lines"], "faces", st["faces"], "check %.1fs" % (time.thread_time() - t3), flush=True)
        # (c)
        fhi = (max(f1v), max(f2v)); flo = (min(f1v), min(f2v)); thi = kth_root_hi(R, thr, fhi[0], fhi[1], KS)
        lp = np.linspace(np.log(w["P0"]), np.log(w["P1"]), NLAT); ys = np.linspace(w["y0"], w["y1"], NLAT)
        PP, YY = np.meshgrid(np.exp(lp), ys); F1 = (PP * YY).ravel(); F2 = (PP * (1 - YY)).ravel()
        for kk, k in enumerate(KS):
            t2 = time.thread_time(); cand = par[R.below(thi[kk], flo[0], flo[1], par)] if np.isfinite(thi[kk]) else par
            ids, stt, _, tpt = ix.points(F1, F2, k); enter_pts = 0; enter_rows = set(); n_enter = []; scans = []
            pick = set(np.linspace(0, len(F1) - 1, 3).astype(int).tolist())
            under_entry = 0
            for p in range(len(F1)):
                f1, f2 = F1[p], F2[p]; top = ids[p][ids[p] >= 0]; cs = cand[R.supported(f1, f2, cand)]
                if stt[p] != 0: n_enter.append(-1); under_entry += len(cs) > 0; continue
                zt = R.roots(f1, f2, thr[top]); tk = float(zt.max())
                e = cs[R.below(tk, f1, f2, cs)] if len(cs) else cs
                n_enter.append(len(e)); enter_pts += len(e) > 0; enter_rows.update(e.tolist())
                if p in pick:
                    ze = R.roots(f1, f2, e) if len(e) else np.zeros(0); allz = np.concatenate([zt, ze]); allid = np.concatenate([thr[top], e])
                    mine = set(allid[np.lexsort((allid, allz))[:k]].tolist()); S, ts, nsup, nraw = full_scan(R, cmp, f1, f2, k)
                    eq, wr = scan_agreement(R, f1, f2, S, mine)
                    scans.append(dict(point=p, equal=eq, within_resolution=wr, seconds=ts, supported=nsup, scan_below_kth=nraw))
            ne = np.array(n_enter)
            rec["k"][k].update(lattice=dict(points=len(F1), candidates=len(cand), t_hi=float(thi[kk]), points_with_entry=int(enter_pts), frac_points_with_entry=enter_pts / len(F1),
                                             entering_rows=len(enter_rows), entering_median=float(np.median(ne[ne >= 0])) if (ne >= 0).any() else None,
                                             underfill_points=int((ne < 0).sum()), underfill_points_with_candidate=under_entry, index_point_seconds=tpt,
                                             seconds=time.thread_time() - t2, scans=scans))
            print("  lattice k", k, "cand", len(cand), "entry frac %.3f" % (enter_pts / len(F1)), "entering rows", len(enter_rows), "scans", [(sc["equal"], round(sc["seconds"], 1)) for sc in scans], "%.0fs" % (time.thread_time() - t2), flush=True)
        rec["rss_gb_end"] = rss_gb(); fo.write(json.dumps(rec, default=lambda o: o.item() if hasattr(o, "item") else str(o)) + "\n"); fo.flush()
        print(w["name"], "roster", len(thr), "lower-crossing", len(par), "build %.1fs ev %d" % (ix.build_seconds, len(ix.B)),
              {k: (v["labels"], v["witness_fail"], round(v["us"]), v["lattice"]["frac_points_with_entry"], v["lattice"]["candidates"], [s["equal"] for s in v["lattice"]["scans"]]) for k, v in rec["k"].items()}, flush=True)
        del ix
