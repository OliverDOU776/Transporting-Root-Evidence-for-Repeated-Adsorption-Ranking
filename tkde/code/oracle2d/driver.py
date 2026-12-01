"""Driver: phase 'oracle' (independent answers, persisted before the operator is imported) and phase 'compare'
(operator through its interface only; comparison; high-precision re-evaluation of every discrepancy).

usage: driver.py oracle SRC FAM T WINDOWS KS [--mode tight|stated] [--deadline SEC]
       driver.py compare SRC FAM T
"""
import sys, os, json, time, math, subprocess, signal
import numpy as np
from decimal import Decimal
# release edit: the frozen file hard-coded the absolute project path of the original host here
R = str(__import__("pathlib").Path(__file__).resolve().parents[2])
sys.path[:0] = [R + "/code/oracle2d", R + "/code/window"]
import wcore as W  # only load_pool and Pool (operator argument) are used
from ocore import Pool2, MP, EPS
from xing import XFinder
from arr import WindowOracle, XCache, quad, quad_area, UF

WINDOWS = {"near": (0.3, 1.4, 0.12, 0.28), "far": (0.1, 4.0, 0.02, 0.70), "feed": (1.0, 5.0, 0.003, 0.5),
           "onebar": (0.8, 1.25, 0.003, 0.5)}
OUT = R + "/results/oracle2d"


def now():
    return subprocess.run(["date", "-u", "+%Y-%m-%dT%H:%M:%SZ"], capture_output=True, text=True).stdout.strip()


def tag(src, fam, T):
    return f"{src}_{fam.replace('/', '')}_{T}"


class Deadline(Exception):
    pass


def log_to(path):
    f = open(path, "a")

    def log(*a):
        s = " ".join(str(x) for x in a)
        print(s, flush=True); f.write(s + "\n"); f.flush()
    return log


def ans_key(a):
    return json.dumps(list(a))


def full_topk(P, F1, F2, k, chunk=400000):
    return P.topk_points(np.asarray(F1, float), np.asarray(F2, float), k, chunk=chunk)


def phase_oracle(src, fam, T, wins, ks, mode="tight", deadline=2400.0, cmax=40, lmax=24, suffix="", clock="wall"):
    # clock="cpu" (orchestrator harness, 2026-11-28): the deadline counts process CPU time (ITIMER_PROF), not wall time, so that
    # host contention cannot turn a case intractable; the oracle logic is unchanged
    tg = tag(src, fam, T)
    os.makedirs(OUT + "/oracle", exist_ok=True)
    os.makedirs(OUT + "/logs", exist_ok=True)
    log = log_to(OUT + f"/logs/oracle_{tg}_{'-'.join(wins)}_k{'-'.join(str(k) for k in ks)}_{mode}{suffix}.txt")
    log(f"[{now()}] oracle start {tg} wins={wins} ks={ks} mode={mode} pid={os.getpid()}")
    curves, pairs = W.load_pool(src, fam, T)
    P = Pool2(curves, pairs)
    mp = MP(P, 50)
    X = XFinder(P, mp)
    log(f"  N={P.N} coincidence classes: " + json.dumps({str(float(P.cF[j])): [int(x) for x in np.nonzero(P.cls == P.cls[j])[0]]
                                                       for j in sorted({int(np.nonzero(P.cls == c)[0][0]) for c in set(P.cls[P.cls_shared].tolist())})}))
    for wn in wins:
        win = WINDOWS[wn]
        P0, P1, y0, y1 = win
        Flo = (P0 * y0, P0 * (1 - y1)); Fhi = (P1 * y1, P1 * (1 - y0))
        rows = np.arange(P.N)
        sl = P.supported(rows, Flo[0], Flo[1]); sh = P.supported(rows, Fhi[0], Fhi[1])
        GZlo = np.full(P.N, np.inf); GZhi = P.U.copy()
        GZlo[sl] = P.roots(rows[sl], np.full(sl.sum(), Flo[0]), np.full(sl.sum(), Flo[1]))
        GZhi[sh] = P.roots(rows[sh], np.full(sh.sum(), Fhi[0]), np.full(sh.sum(), Fhi[1]))
        univ0 = rows[sl]
        xc = XCache(P, X, GZlo, GZhi)
        Q = quad(win); AQ = quad_area(Q)
        for k in ks:
            fn = OUT + f"/oracle/{tg}_{wn}_k{k}_{mode}{suffix}.json"
            if os.path.exists(fn):
                log(f"  skip existing {fn}"); continue
            t0 = time.time()
            log(f"[{now()}] case {tg} {wn} k={k} mode={mode}")
            WO = WindowOracle(P, xc, win, k, mode=mode, CMAX=cmax, LMAX=lmax, seed=1000 + k, log=log)

            def alarm(sig, frm):
                raise Deadline()
            if clock == "cpu": signal.signal(signal.SIGPROF, alarm); signal.setitimer(signal.ITIMER_PROF, float(deadline))
            else: signal.signal(signal.SIGALRM, alarm); signal.alarm(int(deadline))
            try:
                ans = WO.run(univ0)
                if clock == "cpu": signal.setitimer(signal.ITIMER_PROF, 0.0)
                else: signal.alarm(0)
            except Deadline:
                rec = dict(src=src, fam=fam, T=T, window=wn, k=k, mode=mode, intractable=True,
                           reason=f"oracle exceeded {deadline:.0f} s" + (" of CPU time" if clock == "cpu" else ""), stats=WO.stats, finished_utc=now())
                json.dump(rec, open(fn, "w"), indent=1)
                log(f"[{now()}] INTRACTABLE {tg} {wn} k={k}")
                continue
            t_or = time.time() - t0
            # validation 5b: point-location samples vs full-pool exact Top_k
            smp = WO.samples
            rng = np.random.default_rng(99 + k)
            cap = 1500 if P.N > 1000 else 4000
            if len(smp) > cap:
                smp = [smp[i] for i in sorted(rng.choice(len(smp), cap, replace=False))]
            full = full_topk(P, [s[0] for s in smp], [s[1] for s in smp], k) if smp else []
            bad5b = [dict(f=[s[0], s[1]], oracle=list(s[2]), full=list(a)) for s, a in zip(smp, full) if tuple(s[2]) != a]
            # validation 5c: blind uniform samples in (log P, y) must be in O
            nb = 300 if P.N > 1000 else 600
            lp = rng.uniform(math.log(P0), math.log(P1), nb); yy = rng.uniform(y0, y1, nb)
            Pp = np.exp(lp)
            fb = full_topk(P, Pp * yy, Pp * (1 - yy), k)
            bad5c = [dict(f=[float(a), float(b)], full=list(x)) for a, b, x in zip(Pp * yy, Pp * (1 - yy), fb) if x not in ans]
            nx = sum(len(v[0]) for v in xc.xs.values())
            kinds = {}
            for v in xc.xs.values():
                for kd in v[2]:
                    kinds[kd] = kinds.get(kd, 0) + 1
            rec = dict(src=src, fam=fam, T=T, window=wn, win=list(win), k=k, mode=mode, intractable=False,
                       Q=[list(q) for q in Q], areaQ=AQ, n_answers=len(ans), params=dict(CMAX=cmax, LMAX=lmax, n0=8, DMAX=16),
                       answers=[dict(ans=list(a), area=v[0], area_rel=v[0] / AQ, feed=[v[2], v[3]], feed_trap_area=v[1])
                                for a, v in sorted(ans.items(), key=lambda kv: -kv[1][0])],
                       area_sum_rel_err=(WO.stats["area_sum"] - AQ) / AQ, stats=WO.stats, consist_viol=WO.viol,
                       check5b=dict(n=len(smp), bad=len(bad5b), examples=bad5b[:10]),
                       check5c=dict(n=nb, bad=len(bad5c), examples=bad5c[:10]),
                       xing=dict(pairs_searched=int(xc.done.sum()), pairs_with_crossing=len(xc.xs), crossings=nx, kinds=kinds,
                                 finder_stats=dict(X.stats), unresolved=X.unresolved_list[:20], sec=xc.sec),
                       root_stats=dict(P.st), sec_oracle=t_or, sec_total=time.time() - t0, finished_utc=now())
            json.dump(rec, open(fn, "w"), indent=1)
            log(f"[{now()}] done {tg} {wn} k={k}: answers={len(ans)} faces={WO.stats['faces']} leaves={WO.stats['leaves']} "
                f"area_err={rec['area_sum_rel_err']:.2e} consist_viol={WO.stats['consist_viol']} 5b_bad={len(bad5b)}/{len(smp)} "
                f"5c_bad={len(bad5c)}/{nb} xings={nx} t={t_or:.1f}s")
    log(f"[{now()}] oracle end {tg}")


# ---------------- comparison ----------------
def hp_topk(P, mp, f1, f2, k, rel=1e-9):
    """exact Top_k at f: float roots for all rows, then 50-digit Decimal roots for every row whose support margin or
    root is within `rel` of the k / k+1 boundary (rows farther away cannot change side under ~1e-15 float error)."""
    rep, Zm, marg = P.gap_report(f1, f2, k)
    fin = np.isfinite(Zm)
    order = np.argsort(Zm, kind="stable")
    ns = int(fin.sum())
    unc = set(np.nonzero(np.abs(marg) < rel)[0].tolist())
    if ns >= 1:
        zk = Zm[order[min(k, ns) - 1]]
        zk1 = Zm[order[k]] if ns > k else zk
        near = fin & (Zm >= zk * (1 - rel)) & (Zm <= zk1 * (1 + rel))
        unc |= set(np.nonzero(near)[0].tolist())
    lst = [(Decimal(float(Zm[j])), int(j)) for j in range(P.N) if fin[j] and j not in unc]
    det = []
    for j in sorted(unc):
        z = mp.root(int(j), f1, f2)
        det.append(dict(row=int(j), Z_hp=(str(z)[:40] if z is not None else None), Z_float=float(Zm[j]),
                        support_margin=float(marg[j])))
        if z is not None:
            lst.append((z, int(j)))
    lst.sort()
    if len(lst) < k:
        ans = (UF,) + tuple(sorted(j for _, j in lst))
    else:
        ans = tuple(sorted(j for _, j in lst[:k]))
    return ans, rep, det


def norm_label(l):
    out = []
    for x in l:
        if isinstance(x, str):
            out.append(UF if x.upper().startswith("UNDER") else x)
        else:
            out.append(int(x))
    return tuple(out)


def phase_compare(src, fam, T, mode="tight", only=None):
    tg = tag(src, fam, T)
    os.makedirs(OUT + "/logs", exist_ok=True)
    log = log_to(OUT + f"/logs/compare_{tg}.txt")
    log(f"[{now()}] compare start {tg}")
    curves, pairs = W.load_pool(src, fam, T)
    P = Pool2(curves, pairs)
    mp = MP(P, 50)
    sys.path[:0] = [R + "/code/collapse", R + "/code/collapse_cpp"]
    for attempt in range(40):
        stamp = op_stamp()
        try:
            from cindex_cpp import CppIndex
            from wop_core import window_labels
            break
        except Exception as e:  # operator being rebuilt by its owner: wait, do not touch it
            log(f"[{now()}] operator import failed ({type(e).__name__}: {str(e)[:160]}); retry in 60 s")
            for m in [m for m in list(sys.modules) if m in ("cindex_cpp", "wop_core", "wop_cpp", "cindex")]:
                del sys.modules[m]
            time.sleep(60)
    else:
        raise RuntimeError("operator import kept failing")
    log(f"  operator stamp: {json.dumps(stamp)}")
    Pl = W.Pool(curves, pairs)
    zmax = 1.0001 * float(np.max(P.U))
    t0 = time.time()
    cx = CppIndex(Pl, 50, 1e-7, zmax, 128)
    t_build = time.time() - t0
    cU = np.asarray(cx.U, float); cvU = np.asarray(cx.vU, float)
    caps = dict(max_rel_U=float(np.max(np.abs(cU - P.U) / P.U)), max_rel_vU=float(np.max(np.abs(cvU - P.vU) / P.vU)),
                argmax_U=int(np.argmax(np.abs(cU - P.U) / P.U)), argmax_vU=int(np.argmax(np.abs(cvU - P.vU) / P.vU)),
                build_sec=t_build)
    log(f"  caps vs cx: {caps}")
    fn_out = OUT + f"/{tg}.json"
    prev = json.load(open(fn_out)) if os.path.exists(fn_out) else {}
    cases = prev.get("cases", {})
    files = sorted(os.listdir(OUT + "/oracle"))
    for fnm in files:
        if not fnm.startswith(tg + "_") or not fnm.endswith(f"_{mode}.json"):
            continue
        orc = json.load(open(OUT + "/oracle/" + fnm))
        cid = f"{orc['window']}_k{orc['k']}"
        if only and cid not in only:
            continue
        if cid in cases and cases[cid].get("oracle_file") == fnm and cases[cid].get("oracle_finished") == orc.get("finished_utc") \
                and cases[cid].get("op_stamp") == stamp:
            continue
        if cid in cases and cases[cid].get("op_stamp") not in (None, stamp) and not cases[cid].get("intractable"):
            hist = prev.setdefault("history", [])
            old_rec = {k: v for k, v in cases[cid].items() if k in ("window", "k", "n_oracle", "n_oracle_res", "n_labels", "n_missing",
                                                                 "n_extra", "n_below", "n_witness_fail", "errors", "op_stamp",
                                                                 "compared_utc", "missing", "witness_fail")}
            hist.append(old_rec)
        if orc.get("intractable"):
            cases[cid] = dict(window=orc["window"], k=orc["k"], intractable=True, reason=orc["reason"], oracle_file=fnm,
                              oracle_finished=orc.get("finished_utc"))
            log(f"  {cid}: intractable (oracle)"); continue
        k = orc["k"]
        Q = [tuple(q) for q in orc["Q"]]; AQ = orc["areaQ"]
        O = {tuple(norm_label(a["ans"])): a for a in orc["answers"]}
        Ores = {a for a, r in O.items() if r["area_rel"] >= 1e-10}
        t1 = time.time()
        labels, witness, ost = window_labels(cx, Q, k)
        t_op = time.time() - t1
        Lmap = {}
        for l in labels:
            Lmap[norm_label(l)] = l
        L = set(Lmap)
        missing = sorted(Ores - L, key=lambda a: -O[a]["area"])
        extra = sorted(L - set(O), key=str)
        below = sorted((set(O) - Ores) - L, key=lambda a: -O[a]["area"])
        # witness checks with exact Top_k (float, then high precision for near-ties)
        wl = sorted(L, key=str)
        WF1 = [float(witness[Lmap[l]][0]) for l in wl]; WF2 = [float(witness[Lmap[l]][1]) for l in wl]
        wt = full_topk(P, WF1, WF2, k)
        wfail = []
        for l, a, f1, f2 in zip(wl, wt, WF1, WF2):
            if a != l:
                hp, rep, det = hp_topk(P, mp, f1, f2, k)
                inQ = point_in_quad(Q, (f1, f2))
                wfail.append(dict(label=list(l), witness=[f1, f2], exact_topk_float=list(a), exact_topk_hp=list(hp),
                                  hp_equals_label=(hp == l), gap=rep, hp_rows=det[:12], witness_in_Q=inQ,
                                  label_oracle_area_rel=(O[l]["area_rel"] if l in O else None)))
        miss_rec = []
        for a in missing:
            r = O[a]
            hp, rep, det = hp_topk(P, mp, r["feed"][0], r["feed"][1], k)
            miss_rec.append(dict(answer=list(a), oracle_area_rel=r["area_rel"], oracle_area=r["area"], feed=r["feed"],
                                 feed_trap_area_rel=r["feed_trap_area"] / AQ, exact_topk_hp_at_feed=list(hp),
                                 hp_confirms=(hp == a), gap=rep, hp_rows=det[:12]))
        extra_rec = []
        for l in extra:
            f1, f2 = float(witness[Lmap[l]][0]), float(witness[Lmap[l]][1])
            a = full_topk(P, [f1], [f2], k)[0]
            hp, rep, det = hp_topk(P, mp, f1, f2, k)
            extra_rec.append(dict(label=list(l), witness=[f1, f2], exact_topk_float=list(a), exact_topk_hp=list(hp),
                                  witness_answer_equals_label=(hp == l), gap=rep, witness_in_Q=point_in_quad(Q, (f1, f2))))
        below_rec = [dict(answer=list(a), oracle_area_rel=O[a]["area_rel"], feed=O[a]["feed"]) for a in below]
        rec = dict(window=orc["window"], k=k, intractable=False, oracle_file=fnm, oracle_finished=orc.get("finished_utc"),
                   n_oracle=len(O), n_oracle_res=len(Ores), n_labels=len(L), missing=miss_rec, extra=extra_rec,
                   below_resolution=below_rec, witness_fail=wfail, n_missing=len(missing), n_extra=len(extra),
                   n_below=len(below), n_witness_fail=len(wfail),
                   errors=len(missing) + len(wfail), op_sec=t_op, op_stats=to_jsonable(ost),
                   oracle_checks=dict(area_sum_rel_err=orc["area_sum_rel_err"], consist_viol=orc["stats"]["consist_viol"],
                                      check5b_bad=orc["check5b"]["bad"], check5b_n=orc["check5b"]["n"],
                                      check5c_bad=orc["check5c"]["bad"], check5c_n=orc["check5c"]["n"],
                                      unresolved=orc["xing"]["finder_stats"].get("unresolved", 0),
                                      maxdepth_leaves=orc["stats"]["maxdepth_leaves"]),
                   crossings_window=orc["xing"]["crossings"], crossing_kinds=orc["xing"]["kinds"],
                   pairs_searched=orc["xing"]["pairs_searched"], op_stamp=stamp, compared_utc=now())
        cases[cid] = rec
        log(f"[{now()}] {tg} {cid}: O={len(O)} O_res={len(Ores)} L={len(L)} missing={len(missing)} extra={len(extra)} "
            f"below={len(below)} witness_fail={len(wfail)} op={t_op:.1f}s")
        save(fn_out, src, fam, T, caps, cases, prev.get("history"))
    save(fn_out, src, fam, T, caps, cases, prev.get("history"))
    tot = json.load(open(fn_out))["TOTAL"]
    log(f"TOTAL {tg}: {json.dumps(tot)}")


def point_in_quad(Q, f):
    s = []
    for i in range(4):
        (x1, y1), (x2, y2) = Q[i], Q[(i + 1) % 4]
        s.append((x2 - x1) * (f[1] - y1) - (y2 - y1) * (f[0] - x1))
    return bool(all(v > 0 for v in s) or all(v < 0 for v in s))


def to_jsonable(o):
    if isinstance(o, dict):
        return {str(k): to_jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [to_jsonable(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist() if o.size < 50 else f"array{o.shape}"
    if isinstance(o, (int, float, str, bool)) or o is None:
        return o
    return str(o)


def op_stamp():
    """operator provenance from file metadata only (the operator's files are not opened)."""
    st = {}
    for d, names in ((R + "/code/collapse_cpp", None), (R + "/code/collapse", ("wop_core.py", "cindex.py"))):
        for n in sorted(os.listdir(d)):
            if (names is None and (n.endswith(".so") or n.endswith(".py") or n.endswith(".cpp"))) or (names and n in names):
                s = os.stat(os.path.join(d, n))
                st[os.path.basename(d) + "/" + n] = [time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(s.st_mtime)), s.st_size]
    keep = {k: v for k, v in st.items() if k.split("/")[1] in ("libcindex.so", "cindex_cpp.py", "cindex.cpp", "wop_core.py",
                                                             "cindex.py", "libwop.so", "wop_cpp.py", "wop.cpp")}
    return keep


def save(fn, src, fam, T, caps, cases, history=None):
    done = [c for c in cases.values() if not c.get("intractable")]
    tot = dict(cases=len(cases), compared=len(done), intractable=[f"{c['window']}_k{c['k']}" for c in cases.values() if c.get("intractable")],
               missing=sum(c["n_missing"] for c in done), witness_fail=sum(c["n_witness_fail"] for c in done),
               extra=sum(c["n_extra"] for c in done), below_resolution=sum(c["n_below"] for c in done),
               errors=sum(c["errors"] for c in done),
               failing_cases=[f"{c['window']}_k{c['k']}" for c in done if c["errors"] > 0],
               oracle_answers=sum(c["n_oracle"] for c in done), operator_labels=sum(c["n_labels"] for c in done),
               caps_max_rel_U=caps["max_rel_U"], caps_max_rel_vU=caps["max_rel_vU"])
    tot["operator_stamps"] = sorted({json.dumps(c.get("op_stamp"), sort_keys=True) for c in done})
    json.dump(dict(src=src, fam=fam, T=T, caps=caps, cases=cases, TOTAL=tot, history=history or [], updated_utc=now()),
              open(fn, "w"), indent=1)


if __name__ == "__main__":
    a = sys.argv[1:]
    mode = "tight"; deadline = 2400.0; only = None
    if "--mode" in a:
        i = a.index("--mode"); mode = a[i + 1]; del a[i:i + 2]
    if "--deadline" in a:
        i = a.index("--deadline"); deadline = float(a[i + 1]); del a[i:i + 2]
    cmax, lmax, suffix = 40, 24, ""
    if "--cmax" in a:
        i = a.index("--cmax"); cmax = int(a[i + 1]); del a[i:i + 2]
    if "--lmax" in a:
        i = a.index("--lmax"); lmax = int(a[i + 1]); del a[i:i + 2]
    if "--suffix" in a:
        i = a.index("--suffix"); suffix = a[i + 1]; del a[i:i + 2]
    if "--only" in a:
        i = a.index("--only"); only = a[i + 1].split(","); del a[i:i + 2]
    src, fam, T = a[1], a[2], (float(a[3]) if "." in a[3] else int(a[3]))
    if a[0] == "oracle":
        phase_oracle(src, fam, T, a[4].split(","), [int(x) for x in a[5].split(",")], mode=mode, deadline=deadline,
                     cmax=cmax, lmax=lmax, suffix=suffix)
    elif a[0] == "compare":
        phase_compare(src, fam, T, mode=mode, only=only)
