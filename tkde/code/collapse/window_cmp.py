"""Window comparison harness (PILOT / confirmatory runner). Per pool: one global C++ index (K 50). Per window W and k:
  exact   : C++ window operator (wop_cpp) on the global index; labels, PW, CW, core time.
  sweep   : per-window exact baseline WITHOUT a global index: shortlist (rows supported somewhere in Q, from row caps), reachable
            z range [P0 y0, min(max U_shortlist, T)] with T = k-th smallest root at f_hi = (max f1, max f2) over Q (one engine
            call; sound since roots are monotone in f1, f2 and support is down-closed), certified sweep at K = k on the
            shortlist, same operator; labels must equal the exact labels; time = shortlist + engine call + build + operator.
  ilat_n  : lattice of n x n index point queries (1 us class) in (log P, y), n in NL; underfill points get the roster from
            the R_k support test (GPT r5 Theorem 2).
  elat_n  : lattice of exact engine solves (the status quo), n in NE.
  adapt_D : adaptive corner+centre quadtree on index points to depth D (stop when the 5 probes of a cell agree).
  centre  : one index point query at the window centre.
  ilat_tm : (v3, 2026-11-27) time-matched index lattice: n* = max(2, floor(sqrt(t_op / c))) with c the per-point C++ core
            cost of the same window's 257^2 lattice (median of REPS) and t_op the operator's core time WITH exact areas.
  adapt_tm: budgeted adaptive quadtree (level-order refinement of cells whose 5 probes disagree, unlimited depth) stopped
            when its probe count reaches ilat_tm's n^2 (equal probe budget).
For every sampler: answers found, missing answers, PW false negatives, CW false positives, time; with areas (v3): the total and
the largest (ln P, y) area of the missed answers as fractions of the window area. Older file: window_cmp_v2_noarea.py.
Usage: window_cmp.py <src> <fam> <T> <design: named | grid:<seed>:<ncorner>> <k,k,..> <NE e.g. 33,65> <tag>"""
import json, sys, time, faulthandler
faulthandler.enable()  # a native crash prints the Python stack (2026-11-28)
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; sys.path[:0] = [str(HERE), str(HERE.parent / "window"), str(HERE.parent / "collapse_cpp")]
import wcore as W  # noqa: E402
from cindex_cpp import CppIndex  # noqa: E402
from wop_cpp import window_labels_cpp, release as wop_release  # noqa: E402
from window_run import labels_from_scores  # noqa: E402

LMIN, LMAX, YMIN, YMAX = np.log(0.01), np.log(10.0), 0.01, 0.99  # design domain (bar, mole fraction of a)
NL = (3, 5, 9, 17, 33, 65, 129, 257); DS = (4, 6, 8)
import os
REPS = int(os.environ.get("WCMP_REPS", "1"))  # timing repeats (median); labels from the first run, later runs must agree


def design(spec):
    if spec == "named":
        return [dict(name=w, P0=W.WINDOWS[w][0][0], P1=W.WINDOWS[w][0][1], y0=W.WINDOWS[w][1][0], y1=W.WINDOWS[w][1][1]) for w in ("near", "far", "feed", "onebar")]
    _, seed, nc = spec.split(":"); rng = np.random.default_rng(int(seed)); out = []
    for wf in (0.05, 0.20, 0.60):
        for hf in (0.05, 0.20, 0.60):
            for c in range(int(nc)):
                u, v = rng.uniform(0, 1 - wf), rng.uniform(0, 1 - hf); l0 = LMIN + u * (LMAX - LMIN); y0 = YMIN + v * (YMAX - YMIN)
                out.append(dict(name=f"w{wf}_h{hf}_c{c}", P0=float(np.exp(l0)), P1=float(np.exp(l0 + wf * (LMAX - LMIN))), y0=float(y0), y1=float(y0 + hf * (YMAX - YMIN))))
    return out


def quad(w):
    P0, P1, y0, y1 = w["P0"], w["P1"], w["y0"], w["y1"]
    return [(P0 * y0, P0 * (1 - y0)), (P0 * y1, P0 * (1 - y1)), (P1 * y1, P1 * (1 - y1)), (P1 * y0, P1 * (1 - y0))]


def ids(l):
    return set(l[1:]) if l and l[0] == "UNDERFILL" else set(l)


def pwcw(labels):
    if not labels: return set(), set()
    return set().union(*[ids(l) for l in labels]), set.intersection(*[ids(l) for l in labels])


class IndexPoints:
    def __init__(self, cx): self.cx = cx; self.Rall = cx.R; self.Uall = cx.U; self.a1, self.a2 = cx.a1, cx.a2

    def labels(self, P, y, k):
        # time charged = the C++ point-query core only (in the sampler's favour: label hashing and underfill rosters are free)
        f1, f2 = P * y, P * (1 - y); idsm, st, _, tcore = self.cx.points(f1, f2, k); out = []
        # status 0 = filled; 2 = no indexed threshold passes = underfill (all caps are indexed, T2); 1 = cutoff below zmin =
        # range failure (cannot occur when zmin < min f1; counted, labelled RANGE so that it can never match an exact answer)
        self.range_fail = getattr(self, "range_fail", 0) + int((st == 1).sum())
        Rk = self.Rall[self.cx.Rrank <= k]; A1, A2 = self.a1[Rk], self.a2[Rk]
        for t in range(len(P)):
            if st[t] == 0: out.append(tuple(sorted(idsm[t].tolist())))
            elif st[t] == 2: out.append(("UNDERFILL",) + tuple(sorted(Rk[A1 * f1[t] + A2 * f2[t] <= 1].tolist())))
            else: out.append(("RANGE",))
        return out, tcore


def lattice_pts(w, n):
    LP, Y = np.meshgrid(np.linspace(np.log(w["P0"]), np.log(w["P1"]), n), np.linspace(w["y0"], w["y1"], n), indexing="ij"); return np.exp(LP.ravel()), Y.ravel()


def adaptive(ip, w, k, D):
    """corner+centre quadtree on the dyadic grid of resolution 2^D (cached probes); returns labels, probes, seconds."""
    R = 2 ** D; cache = {}; tsum = [0.0]

    def probe(pts):
        new = [q for q in pts if q not in cache]
        if new:
            u = np.array([q[0] for q in new]) / (2 * R); v = np.array([q[1] for q in new]) / (2 * R)
            P = np.exp(np.log(w["P0"]) + u * (np.log(w["P1"]) - np.log(w["P0"]))); y = w["y0"] + v * (w["y1"] - w["y0"])
            labs, t = ip.labels(P, y, k); tsum[0] += t
            for q, l in zip(new, labs): cache[q] = l
    cells = [(0, 0, 2 * R)]  # half-integer grid units: corners at multiples of s, centre at s/2
    while cells:
        pts = set()
        for (i, j, s) in cells: pts |= {(i, j), (i + s, j), (i, j + s), (i + s, j + s), (i + s // 2, j + s // 2)}
        probe(pts); nxt = []
        for (i, j, s) in cells:
            labs = {cache[(i, j)], cache[(i + s, j)], cache[(i, j + s)], cache[(i + s, j + s)], cache[(i + s // 2, j + s // 2)]}
            if len(labs) > 1 and s > 2:
                h = s // 2; nxt += [(i, j, h), (i + h, j, h), (i, j + h, h), (i + h, j + h, h)]
        cells = nxt
    return set(cache.values()), len(cache), tsum[0]


def score(found, exact, pw, cw, areas=None, aQ=None):
    fpw, fcw = pwcw(found); r = dict(answers=len(found), missing=len(exact - found), not_exact=len(found - exact), pw_missed=len(pw - fpw), cw_false=len(fcw - cw))
    if areas is not None:
        miss = [areas[l][1] / aQ for l in exact - found]; r.update(missed_area=float(sum(miss)), missed_area_max=float(max(miss, default=0.0)))
    return r


def adaptive_budget(ip, w, k, budget):
    """level-order corner+centre refinement without a depth limit, stopped once `budget` distinct probes are used (the last level
    is processed cell by cell until the budget is reached). Probes are on a dyadic grid fine enough for 30 levels."""
    R = 2 ** 30; cache = {}; tsum = [0.0]

    def probe(pts):
        new = [q for q in pts if q not in cache][:max(budget - len(cache), 0)]
        if new:
            u = np.array([q[0] for q in new]) / (2 * R); v = np.array([q[1] for q in new]) / (2 * R)
            P = np.exp(np.log(w["P0"]) + u * (np.log(w["P1"]) - np.log(w["P0"]))); y = w["y0"] + v * (w["y1"] - w["y0"])
            labs, t = ip.labels(P, y, k); tsum[0] += t
            for q, l in zip(new, labs): cache[q] = l
    cells = [(0, 0, 2 * R)]
    while cells and len(cache) < budget:
        nxt = []
        for (i, j, s) in cells:
            pts = [(i, j), (i + s, j), (i, j + s), (i + s, j + s), (i + s // 2, j + s // 2)]; probe(pts)
            if any(q not in cache for q in pts): break
            if len({cache[q] for q in pts}) > 1 and s > 2:
                h = s // 2; nxt += [(i, j, h), (i + h, j, h), (i, j + h, h), (i + h, j + h, h)]
        cells = nxt
    return set(cache.values()), len(cache), tsum[0]


def time_matched_n(ip, w, k, t_op, t257):
    """deterministic time matching (advisor 2026-11-27: a walk on noisy timings only moves n* down): c = per-point core cost of
    the same window's 257^2 lattice (median of REPS, measured in the ilat loop), n* = max(2, floor(sqrt(t_op / c)));
    returns n*, its labels and its measured core seconds."""
    c = t257 / 257 ** 2; n = max(2, int(np.floor(np.sqrt(t_op / max(c, 1e-15)))))
    P, y = lattice_pts(w, n); runs = [ip.labels(P, y, k) for _ in range(REPS)]
    return n, runs[0][0], float(np.median([r[1] for r in runs]))


def t2_ablation(cx, Q, k):
    """E10 (Gemini r6, descriptive, untimed): support lines crossing the window and faces of their arrangement inside it
    (1 + s + interior pairwise intersections; general position) for the R_k lines the operator cuts by, versus for every row
    supported somewhere in the window (what an operator without T2 would have to cut by)."""
    V = np.array(Q, float); U, vU = np.asarray(cx.U, float), np.asarray(cx.vU, float)
    G = V[:, :1] / U[None, :] + V[:, 1:] / vU[None, :]; cross = (G.min(0) < 1) & (G.max(0) > 1)
    rk = np.zeros(len(U), bool); rk[np.asarray(cx.R)[np.asarray(cx.Rrank) <= k]] = True
    E = np.roll(V, -1, 0) - V; sgn = np.sign(E[0, 0] * (V.mean(0)[1] - V[0, 1]) - E[0, 1] * (V.mean(0)[0] - V[0, 0]))

    def faces(idx):
        a1, a2 = 1.0 / U[idx], 1.0 / vU[idx]; s_ = len(idx); I = 0
        for i0 in range(0, s_, 512):
            b1, b2 = a1[i0:i0 + 512, None], a2[i0:i0 + 512, None]; det = b1 * a2[None, :] - a1[None, :] * b2
            with np.errstate(divide="ignore", invalid="ignore"):
                x = (a2[None, :] - b2) / det; y = (b1 - a1[None, :]) / det
            ok = np.isfinite(x) & np.isfinite(y) & (np.arange(i0, i0 + len(b1))[:, None] < np.arange(s_)[None, :])
            for t in range(len(V)):
                ok &= sgn * (E[t, 0] * (y - V[t, 1]) - E[t, 1] * (x - V[t, 0])) > 0
            I += int(ok.sum())
        return s_, 1 + s_ + I
    sR, fR = faces(np.flatnonzero(cross & rk)); sA, fA = faces(np.flatnonzero(cross))
    return dict(lines_rk=sR, faces_rk=fR, lines_all=sA, faces_all=fA, supported_somewhere=int((G.min(0) <= 1).sum()))


def support_only(Pl, cx, e, w, k, n=129):
    """Support-only (frozen-cutoff) model, a descriptive decomposition (GPT r5 risk 4): freeze the cutoff at the window centre's
    z_c = z_k(centre) and let answers change only through support. At each lattice point: supported rows with U_j < z_c win (if
    more than k, the k with the largest caps), the rest are filled from supported rows alive at z_c by v_j(z_c) descending, then
    id. Labels found on the n x n lattice are compared with the exact answer sets; exact sets it misses are crossing-driven."""
    N = Pl.N; Pc, yc = np.sqrt(w["P0"] * w["P1"]), 0.5 * (w["y0"] + w["y1"]); f1c, f2c = Pc * yc, Pc * (1 - yc)
    S, _ = e.batch_scores(np.array([Pc]), np.array([yc]), warm=0); s = S[:, 0]; fin = np.isfinite(s)
    Z = np.sort(f1c + f2c / s[fin]); zc = float(Z[k - 1]) if len(Z) >= k else np.inf
    U = cx.U; alive = U >= zc; vz = np.full(N, -np.inf)
    if alive.any():
        h = np.minimum(Pl.fpi(Pl.A[alive], np.full(int(alive.sum()), zc)), Pl.PIMAX[Pl.B[alive]]); vz[alive] = Pl.inv(Pl.B[alive], h)
    longord = np.lexsort((np.arange(N), -vz)); shortord = np.lexsort((np.arange(N), -U))
    P, y = lattice_pts(w, n); F1, F2 = P * y, P * (1 - y); out = set()
    for t in range(len(P)):
        sup = cx.a1 * F1[t] + cx.a2 * F2[t] <= 1
        if sup.sum() < k: out.add(("UNDERFILL",) + tuple(np.flatnonzero(sup).tolist())); continue
        sh = shortord[(sup & ~alive)[shortord]][:k]; lo = longord[(sup & alive)[longord]][:k - len(sh)]
        out.add(tuple(sorted(np.concatenate([sh, lo]).tolist())))
    return out, zc


def sweep(Pl, cx, e, w, Q, k, Gc=128):
    t0, c0 = time.perf_counter(), time.thread_time(); U, V = cx.U, cx.vU  # thread CPU time charged; wall time recorded (2026-11-28)
    g = np.min(np.array([x / U + y / V for x, y in Q]), 0); sl = np.flatnonzero(g <= 1)
    if len(sl) == 0: return {("UNDERFILL",)}, time.thread_time() - c0, dict(shortlist=0, seconds_wall=time.perf_counter() - t0)
    fh1, fh2 = max(x for x, _ in Q), max(y for _, y in Q); Ph = fh1 + fh2
    S, _ = e.batch_scores(np.array([Ph]), np.array([fh1 / Ph]), warm=0); s = S[:, 0]; fin = np.isfinite(s)
    Z = np.sort(fh1 + fh2 / s[fin]); T = Z[k - 1] * (1 + 1e-9) if len(Z) >= k else np.inf
    zmax = min(float(U[sl].max()) * 1.0001, T); zmin = w["P0"] * w["y0"] * (1 - 1e-12); t_pre, t_pre_wall = time.thread_time() - c0, time.perf_counter() - t0
    # T finite => >= k rows supported at f_hi, hence on all of Q (down-closed support): no underfill, so caps above zmax are
    # irrelevant (no short winner beyond z_k <= T) and the operator must not run the R_k underfill test on this truncated index
    sub = CppIndex(Pl, k, zmin, zmax, Gc, rows=sl); lab, _, st = window_labels_cpp(sub, Q, k, assume_filled=np.isfinite(T), want_area=True)  # same output as the operator
    wop_release(sub)  # free the sub-index's operator cache entry (outside every timed region; 2026-11-28)
    out = set()
    for l in lab:
        out.add(("UNDERFILL",) + tuple(sorted(sl[list(l[1:])].tolist())) if l and l[0] == "UNDERFILL" else tuple(sorted(sl[list(l)].tolist())))
    # the sub-index G3 counters are recorded (advisor 2026-11-28: a guarded or unresolved comparator build must not pass silently)
    sub._keep = None
    return out, t_pre + sub.build_seconds + st["us_core"] * 1e-6, dict(shortlist=int(len(sl)), zmin=zmin, zmax=zmax, T=float(T),
                                                                        build=sub.build_seconds, events=len(sub.B), pre=t_pre,
                                                                        seconds_wall=t_pre_wall + sub.build_wall + st["us_wall"] * 1e-6,
                                                                        near_tangent=int(sub.near_tangent), unresolved=int(sub.unresolved),
                                                                        swap_guard=sub.swap_guard, tie_junction=sub.tie_junction)


if __name__ == "__main__":
    src, fam, T = sys.argv[1], sys.argv[2], float(sys.argv[3]); wins = design(sys.argv[4]); ks = [int(x) for x in sys.argv[5].split(",")]
    NE = [int(x) for x in sys.argv[6].split(",")] if sys.argv[6] != "-" else []; tag = sys.argv[7]
    curves, pairs = W.load_pool(src, fam, T); Pl = W.Pool(curves, pairs); N = Pl.N
    Cj = np.minimum(Pl.PIMAX[Pl.A], Pl.PIMAX[Pl.B]); U0 = np.where(Cj >= Pl.PIMAX[Pl.A], Pl.PMAX[Pl.A], Pl.inv(Pl.A, np.minimum(Cj, Pl.PIMAX[Pl.A]), iters=60))
    cx = CppIndex(Pl, 50, 1e-7, float(U0.max()) * 1.0001, 128); e = W.engine(Pl); ip = IndexPoints(cx)
    out = W.ROOT / f"results/window/wcmp_{tag}_{src}_{fam.replace('/', '')}_{int(T)}.jsonl"; fo = out.open("a")
    breps = [cx.build_seconds] + [CppIndex(Pl, 50, 1e-7, float(U0.max()) * 1.0001, 128).build_seconds for _ in range(REPS - 1)]  # thread CPU s
    head = dict(kind="pool", source=src, family=fam, T=T, N=N, build_seconds=float(np.median(breps)), build_wall_first=float(cx.build_wall), clock="thread_cpu", events=len(cx.B), caps=len(cx.R), bytes=cx.bytes,
                reps=REPS, affinity=sorted(os.sched_getaffinity(0)), loadavg=os.getloadavg(),
                near_tangent=int(cx.near_tangent), unresolved=int(cx.unresolved), tie_junction=getattr(cx, "tie_junction", None),
                refined=getattr(cx, "refined", None))  # gate G3 counters of the global build (tie_junction/refined: libcindex v7g)
    fo.write(json.dumps(head) + "\n"); fo.flush(); print(json.dumps(head), flush=True)
    for w in wins:
        Q = quad(w); elat = {}
        for n in NE:
            P, y = lattice_pts(w, n); t0, c0 = time.perf_counter(), time.thread_time(); S, _ = e.batch_scores(P, y, warm=0); elat[n] = (S, time.thread_time() - c0, time.perf_counter() - t0)
        for k in ks:
            lab, wit, st = window_labels_cpp(cx, Q, k, want_area=True); pw, cw = pwcw(lab); us_rep = [st["us_core"]]; uw_rep = [st["us_wall"]]
            for _ in range(REPS - 1):
                l2, _, s2 = window_labels_cpp(cx, Q, k, want_area=True); assert l2 == lab; us_rep.append(s2["us_core"]); uw_rep.append(s2["us_wall"])
            st["us_core"] = float(np.median(us_rep)); st["us_wall"] = float(np.median(uw_rep)); AR = st["area"]; aQ = st["area_Q"][1]
            arr = np.array([AR[l][1] for l in lab]) / aQ
            WP = np.array([wit[l][0] + wit[l][1] for l in lab]); WY = np.array([wit[l][0] for l in lab]) / WP
            Sw, _ = e.batch_scores(WP, WY, warm=0); wl = labels_from_scores(Sw, N, k); wfail = sum(a != b for a, b in zip(wl, lab))
            best = None  # the baseline gets the best coarse-cell count per window (tuned in its favour)
            for Gc in (8, 32, 128):
                sl_, t_, inf_ = sweep(Pl, cx, e, w, Q, k, Gc); inf_["Gc"] = Gc; trep = [t_]
                for _ in range(REPS - 1): trep.append(sweep(Pl, cx, e, w, Q, k, Gc)[1])
                t_ = float(np.median(trep))
                if best is None or t_ < best[1]: best = (sl_, t_, inf_)
                if sl_ != lab: best = (sl_, t_, inf_); break
            sw_lab, sw_t, sw_info = best
            r = dict(kind="window", window=w, k=k, exact=dict(labels=len(lab), underfill=sum(l[0] == "UNDERFILL" for l in lab), pw=len(pw), cw=len(cw),
                     lines=st["lines"], faces=st["faces"], predicates=st["predicates"], us=st["us_core"], us_wall=st["us_wall"], below_zmin=st["below_zmin"], beyond=st["beyond"],
                     tiny_faces=st["tiny_faces"], witness_fail=wfail, area_closure=float(arr.sum() - 1.0), area_min=float(arr.min()),
                     **{x: float(v) / (aQ if x.endswith("area") else 1.0) for x, v in st["extra"].items()},
                     area_median=float(np.median(arr)), n_area_lt_1e4=int((arr < 1e-4).sum()), n_area_lt_1e6=int((arr < 1e-6).sum())),
                     sweep=dict(equal=sw_lab == lab, seconds=sw_t, **sw_info), ilat={}, elat={}, adapt={})
            for n in NL:
                P, y = lattice_pts(w, n); labs, t = ip.labels(P, y, k); tc, tw = [t], [cx.last_point_wall]
                for _ in range(REPS - 1): tc.append(ip.labels(P, y, k)[1]); tw.append(cx.last_point_wall)
                r["ilat"][n] = dict(seconds=float(np.median(tc)), seconds_wall=float(np.median(tw)), **score(set(labs), lab, pw, cw, AR, aQ))
            for n in NE:
                S, t, tw = elat[n]; r["elat"][n] = dict(seconds=t, seconds_wall=tw, **score(set(labels_from_scores(S, N, k)), lab, pw, cw, AR, aQ))
            for D in DS:
                found, probes, t = adaptive(ip, w, k, D); t = float(np.median([t] + [adaptive(ip, w, k, D)[2] for _ in range(REPS - 1)]))
                r["adapt"][D] = dict(probes=probes, seconds=t, **score(found, lab, pw, cw, AR, aQ))
            ntm, ltm, ttm = time_matched_n(ip, w, k, st["us_core"] * 1e-6, r["ilat"][257]["seconds"]); r["ilat_tm"] = dict(n=ntm, seconds=ttm, **score(set(ltm), lab, pw, cw, AR, aQ))
            fb, pb, tb = adaptive_budget(ip, w, k, ntm * ntm); r["adapt_tm"] = dict(probes=pb, seconds=tb, **score(fb, lab, pw, cw, AR, aQ))
            cP, cy = np.array([np.sqrt(w["P0"] * w["P1"])]), np.array([0.5 * (w["y0"] + w["y1"])]); c, t = ip.labels(cP, cy, k)
            t = float(np.median([t] + [ip.labels(cP, cy, k)[1] for _ in range(REPS - 1)]))
            r["centre"] = dict(seconds=t, **score(set(c), lab, pw, cw, AR, aQ))
            so, zc = support_only(Pl, cx, e, w, k); r["support_only"] = dict(zc=zc, **score(so, lab, pw, cw, AR, aQ))
            r["point_range_fail"] = int(getattr(ip, "range_fail", 0)); ip.range_fail = 0
            r["t2_ablation"] = t2_ablation(cx, Q, k)
            fo.write(json.dumps(r) + "\n"); fo.flush()
            print(w["name"], k, r["exact"]["labels"], "sweep_eq", r["sweep"]["equal"], "tm n", ntm, "miss", r["ilat_tm"]["missing"], "pw", r["ilat_tm"]["pw_missed"],
                  "area %.1e" % r["ilat_tm"]["missed_area"], "| adapt_tm miss", r["adapt_tm"]["missing"], "pw", r["adapt_tm"]["pw_missed"], "| closure %.1e" % r["exact"]["area_closure"], flush=True)
    e.close()
