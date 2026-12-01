"""Independent exhaustive check of the window operator on analytic pools (no index data in the oracle).
Oracle: the arrangement of ALL support lines (every row) and ALL tie lines (for every pair i, j and every crossing z_c of v_i, v_j
below both caps, the feeds whose common root is z_c: f1/z_c + f2/v(z_c) = 1) inside the window polygon; brute-force top-k at
one interior point per face (per-row bisection roots). Generic answers = answers on full-dimensional faces.
Checks: missing = oracle generic answers not among operator labels (completeness); extra = labels not attained on any face;
each extra label is tested at its witness feed with the brute oracle (attained on a lower-dimensional set or wrong).
Cases: random oscillating pools (shared caps, duplicates, some reverse-selective rows) x random windows, plus a constructed
Gemini r4 crack-2 case (short a-capped winner loses support at P = P1 and hands off to a reverse-selective survivor).
Usage: test_window_tiny.py <npools> <nwin> <build: dense|kinetic>"""
import json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
from cindex import CollapseIndex, AnalyticProvider, osc_drange  # noqa: E402
from wop_core import arrangement, window_labels  # noqa: E402


def vfun(p, z):
    p = np.atleast_2d(p); return p[:, 0] * z * np.exp(p[:, 1] * np.sin(p[:, 2] * np.log(z) + p[:, 3]))


def brute_many(pv, F1, F2, k):
    """top-k id tuples at many feeds (vectorised per-row bisection on G(z) = f1/z + f2/v(z) = 1)."""
    N = pv.N; U = pv.U; idx = np.arange(N); M = len(F1)
    GU = F1[None, :] / U[:, None] + F2[None, :] / pv.v(idx, U)[:, None]; sup = GU <= 1 + 1e-15
    lo = np.full((N, M), 1e-300); hi = np.repeat(U[:, None], M, 1); rows = np.repeat(idx[:, None], M, 1)
    for _ in range(120):
        mid = np.sqrt(lo * hi); g = F1[None, :] / mid + F2[None, :] / pv.v(rows.ravel(), mid.ravel()).reshape(N, M); big = g > 1
        lo = np.where(big, mid, lo); hi = np.where(big, hi, mid)
    S = np.where(sup, F2[None, :] / (hi - F1[None, :]), -np.inf); out = []
    for t in range(M):
        o = np.lexsort((idx, -S[:, t])); ns = int(sup[:, t].sum())
        out.append(tuple(sorted(o[:min(k, ns)].tolist())) if ns >= k else None)
    return out


def tie_lines(pv, zlo, zhi, n=200001):
    """crossing abscissae z_c of every pair, with v at z_c (fine log scan + bisection)."""
    zs = np.exp(np.linspace(np.log(zlo), np.log(zhi), n)); N = pv.N; L = np.array([np.log(pv.v(np.full(n, j), zs)) for j in range(N)])
    out = []
    for i in range(N):
        for j in range(i + 1, N):
            zmax = min(pv.U[i], pv.U[j]); d = L[i] - L[j]; ok = zs <= zmax; d = d[ok]
            if len(d) < 2 or np.all(d == 0): continue
            sg = np.sign(d); nz = np.flatnonzero(sg != 0); zz = zs[ok]
            for a_, b_ in zip(nz[:-1], nz[1:]):  # consecutive nonzero samples with opposite signs; zero samples between them
                if b_ - a_ >= 3:  # run of exact zeros = coincident arc (id order inside): both ends are tie lines, any signs
                    for zc in (zz[a_ + 1], zz[b_ - 1]): out.append((zc, pv.v(np.array([i]), np.array([zc]))[0]))
                    continue
                if sg[a_] == sg[b_]: continue
                if b_ - a_ == 2:  # one exact zero sample: the crossing is there
                    out.append((zz[a_ + 1], pv.v(np.array([i]), np.array([zz[a_ + 1]]))[0])); continue
                lo_, hi_ = zz[a_], zz[b_]
                for _ in range(80):
                    m = np.sqrt(lo_ * hi_); dm = np.log(pv.v(np.array([i]), np.array([m]))[0]) - np.log(pv.v(np.array([j]), np.array([m]))[0])
                    if np.sign(dm) == sg[a_]: lo_ = m
                    else: hi_ = m
                zc = hi_; vc = pv.v(np.array([i]), np.array([zc]))[0]; out.append((zc, vc))
    return out


def check(pv, idx, Q, k, ties):
    labels, witness, st = window_labels(idx, Q, k)
    N = pv.N; a1 = 1 / pv.U; a2 = 1 / pv.v(np.arange(N), pv.U)
    A1 = list(a1) + [1 / zc for zc, vc in ties]; A2 = list(a2) + [1 / vc for zc, vc in ties]
    g = np.array([[A1[i] * x + A2[i] * y for x, y in Q] for i in range(len(A1))]); lines = np.flatnonzero((g.min(1) < 1) & (g.max(1) > 1))
    faces = arrangement(Q, A1, A2, lines); C = np.array([np.mean(np.array(p), 0) for p, _ in faces])
    ans = brute_many(pv, C[:, 0], C[:, 1], k); under = sum(a is None for a in ans)
    oracle = {a for a in ans if a is not None}
    if under:  # underfill faces: answer = supported set, tagged
        sup = (np.array(A1[:N])[:, None] * C[None, :, 0] + np.array(A2[:N])[:, None] * C[None, :, 1]) <= 1
        oracle |= {("UNDERFILL",) + tuple(np.flatnonzero(sup[:, t]).tolist()) for t, a in enumerate(ans) if a is None}
    missing = oracle - labels; extra = labels - oracle
    ex2 = [l for l in extra if l in witness]
    wit = brute_many(pv, np.array([witness[l][0] for l in ex2]), np.array([witness[l][1] for l in ex2]), k) if ex2 else []
    extra_witnessed = sum(w == l for w, l in zip(wit, ex2))
    allw = [l for l in labels if l in witness and l[0] != "UNDERFILL"]  # every non-underfill label checked at its own witness
    wa = brute_many(pv, np.array([witness[l][0] for l in allw]), np.array([witness[l][1] for l in allw]), k) if allw else []
    witness_fail = sum(w != l for w, l in zip(wa, allw))
    return dict(k=k, op_lines=st["lines"], op_faces=st["faces"], labels=len(labels), oracle_lines=int(len(lines)), oracle_faces=len(faces),
                oracle_answers=len(oracle), oracle_underfill_faces=under, missing=len(missing), extra=len(extra), extra_witnessed=extra_witnessed,
                witness_fail=witness_fail, edge={x: st[x] for x in ("below_zmin", "beyond", "underfill_faces", "tiny_faces", "dropped")})


def quad(P0, P1, y0, y1):
    return [(P0 * y0, P0 * (1 - y0)), (P0 * y1, P0 * (1 - y1)), (P1 * y1, P1 * (1 - y1)), (P1 * y0, P1 * (1 - y0))]


if __name__ == "__main__":
    npools, nwin, build = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; res = []; t0 = time.time()
    mk = (lambda pv, K: CollapseIndex(pv, K=K, zmin=1e-7, zmax=1e3, G=3001)) if build == "dense" else \
         (lambda pv, K: CollapseIndex(pv, K=K, zmin=1e-7, zmax=1e3, G=24, coarse=64))
    # constructed case (Henry rows, sigma constant): k = 1; row 0 sigma 10 short a-cap; row 1 sigma 0.5 long; row 2 sigma 2 cap mid
    prm = np.array([[10, 0, 0, 0], [0.5, 0, 0, 0], [2.0, 0, 0, 0], [1.5, 0, 0, 0]], float); caps = np.array([0.6, 100, 3.0, 1.2])
    pv = AnalyticProvider(vfun, prm, caps, drange=osc_drange); idx = mk(pv, 4); ties = tie_lines(pv, 1e-7, 1e3, 20001)
    for (P0, P1, y0, y1) in [(0.5, 2.0, 0.05, 0.9), (0.3, 1.5, 0.2, 0.95), (1.0, 4.0, 0.01, 0.6)]:
        for k in (1, 2):
            r = check(pv, idx, quad(P0, P1, y0, y1), k, ties); r.update(case="constructed", window=[P0, P1, y0, y1]); res.append(r); print(json.dumps(r), flush=True)
    # GPT r5 fixture: v0 = z^2, v1 = z, caps 4, k 1, window P [1, 2], y [1/4, 3/4]; only answer {0} (the {1} slab touches P = 1 only)
    def vpow(p, z):
        p = np.atleast_2d(p); return p[:, 0] * np.power(z, p[:, 1])
    def dpow(p, z0, z1):
        p = np.atleast_2d(p); return [(float(e), float(e)) for e in p[:, 1]]
    pvg = AnalyticProvider(vpow, np.array([[1.0, 2.0], [1.0, 1.0]]), np.array([4.0, 4.0]), drange=dpow); ixg = mk(pvg, 2)
    tg = tie_lines(pvg, 1e-7, 1e3, 20001)
    for (P0, P1, y0, y1) in [(1.0, 2.0, 0.25, 0.75), (0.5, 2.0, 0.25, 0.75), (1.0 + 1e-9, 2.0, 0.25, 0.75)]:
        r = check(pvg, ixg, quad(P0, P1, y0, y1), 1, tg); r.update(case="gpt_r5_fixture", window=[P0, P1, y0, y1]); res.append(r); print(json.dumps(r), flush=True)
    rng = np.random.default_rng(int(sys.argv[4]) if len(sys.argv) > 4 else 20261127)
    for trial in range(npools):
        N = 24; s = np.exp(rng.normal(0.5, 0.9, N)); amp = rng.uniform(0, 0.45, N); fr = rng.uniform(0.4, 1.9, N); fr = np.minimum(fr, 0.9 / np.maximum(amp, 1e-9))
        ph = rng.uniform(0, 6.28, N); caps = np.exp(rng.uniform(np.log(0.05), np.log(20), N)); sh = rng.random(N) < 0.4; caps[sh] = rng.choice([0.5, 2.0, 5.0], sh.sum())
        prm = np.c_[s, amp, fr, ph]; d = rng.choice(N, 4, replace=False); prm[d[2:]] = prm[d[:2]]; caps[d[2:]] = caps[d[:2]]
        pv = AnalyticProvider(vfun, prm, caps, drange=osc_drange); idx = mk(pv, 10); ties = tie_lines(pv, 1e-7, 1e3)
        for w in range(nwin):
            P0 = np.exp(rng.uniform(np.log(0.05), np.log(5))); P1 = P0 * np.exp(rng.uniform(0.2, 1.5)); y0 = rng.uniform(0.02, 0.6); y1 = min(0.98, y0 + rng.uniform(0.1, 0.5))
            for k in (1, 3, 8):
                r = check(pv, idx, quad(P0, P1, y0, y1), k, ties); r.update(case=f"random{trial}", window=[P0, P1, y0, y1]); res.append(r); print(json.dumps(r), flush=True)
    tot = dict(cases=len(res), missing=sum(r["missing"] for r in res), extra=sum(r["extra"] for r in res),
               extra_witnessed=sum(r["extra_witnessed"] for r in res), witness_fail=sum(r["witness_fail"] for r in res), labels=sum(r["labels"] for r in res), oracle=sum(r["oracle_answers"] for r in res),
               seconds=time.time() - t0, build=build)
    print("TOTAL", json.dumps(tot))
    out = Path(__file__).resolve().parents[2] / (f"results/window/wtiny3_{build}_{npools}x{nwin}" + (f"_s{sys.argv[4]}" if len(sys.argv) > 4 else "") + ".json"); out.write_text(json.dumps(dict(total=tot, cases=res), indent=1))
