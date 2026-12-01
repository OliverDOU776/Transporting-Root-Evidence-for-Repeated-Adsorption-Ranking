"""(v2 2026-11-27 adds the v3-harness lines: ilat_tm, adapt_tm, support_only, areas; v1 = summ_wcmp_v1.py.) Summarise window_cmp jsonl files: design sanity + time-matched sampler errors. Time-matched index lattice = the LARGEST n
whose lattice time <= the exact operator's core time (n = 3 if none); time-matched adaptive = largest D with time <= operator."""
import json, sys
import numpy as np
for f in sys.argv[1:]:
    rows = [json.loads(l) for l in open(f)]; head = rows[0]; R = [r for r in rows if r["kind"] == "window"]
    print(f"== {head['source']} {head['family']} {head['T']} N={head['N']} build={head['build_seconds']:.3f}s windows*k={len(R)}"
          f" | G3 build near_tangent {head.get('near_tangent', 'n/a')} unresolved {head.get('unresolved', 'n/a')} tie_junction {head.get('tie_junction', 'n/a')}"
          f" | load {head.get('loadavg', ['n/a'])[0]}")
    su = [r for r in R if r["sweep"].get("unresolved", 0) > 0 or (r["sweep"].get("swap_guard") or 0) > 0]  # protocol G3 (2026-11-28)
    print(f"   G3 sweep sub-index: windows*k with unresolved > 0 or swap_guard > 0: {len(su)} (excluded from E5); near_tangent sum "
          f"{sum(r['sweep'].get('near_tangent', 0) for r in R)}; tie_junction sum {sum((r['sweep'].get('tie_junction') or 0) for r in R)}")
    for k in sorted({r["k"] for r in R}):
        S = [r for r in R if r["k"] == k]; A = np.array([r["exact"]["labels"] for r in S]); uf = np.array([r["exact"]["underfill"] for r in S])
        op = np.array([r["exact"]["us"] for r in S]) * 1e-6; sw = np.array([r["sweep"]["seconds"] - r["sweep"].get("pre", 0.0) for r in S]); swf = np.array([r["sweep"]["seconds"] for r in S])  # charged: C++ build + op core
        tm = []; ta = []; e129 = []
        for r in S:
            ns = [int(n) for n in r["ilat"] if r["ilat"][n]["seconds"] <= r["exact"]["us"] * 1e-6]; n = max(ns) if ns else 3; tm.append(r["ilat"][str(n)] | {"n": n})
            ds = [int(D) for D in r["adapt"] if r["adapt"][D]["seconds"] <= r["exact"]["us"] * 1e-6]; ta.append(r["adapt"][str(max(ds))] | {"D": max(ds)} if ds else None)
            e129.append(r["ilat"]["129"])
        frac = lambda L, key: np.mean([x[key] > 0 for x in L if x is not None]) if any(x is not None for x in L) else float("nan")  # noqa: E731
        print(f" k={k:<2} |A| med {np.median(A):.0f} max {A.max()} single {np.mean(A == 1):.2f} all-underfill {np.mean(uf == A):.2f} | wfail {sum(r['exact']['witness_fail'] for r in S)} "
              f"sweep_eq {sum(r['sweep']['equal'] for r in S)}/{len(S)} edge {sum(r['exact']['below_zmin'] + r['exact']['beyond'] for r in S)} | op med {1e3 * np.median(op):.2f} ms max {1e3 * op.max():.1f} "
              f"| sweep med {1e3 * np.median(sw):.1f} ms | breakeven Q* med {np.median(head['build_seconds'] / np.maximum(sw - op, 1e-9)):.1f}")
        print(f"       time-matched ilat (n med {np.median([x['n'] for x in tm]):.0f}): P(miss set) {frac(tm, 'missing'):.2f} P(PW FN) {frac(tm, 'pw_missed'):.2f} P(CW FP) {frac(tm, 'cw_false'):.2f} "
              f"| ilat129: P(miss) {frac(e129, 'missing'):.2f} P(PW FN) {frac(e129, 'pw_missed'):.2f} P(CW FP) {frac(e129, 'cw_false'):.2f} "
              f"| adapt@time: P(miss) {frac(ta, 'missing'):.2f} P(PW FN) {frac(ta, 'pw_missed'):.2f} | centre P(PW FN) {np.mean([r['centre']['pw_missed'] > 0 for r in S]):.2f}"
              f" | elat33 P(miss) {np.mean([r['elat']['33']['missing'] > 0 for r in S]) if S[0]['elat'] else float('nan'):.2f}")
        if "ilat_tm" in S[0]:  # v3 harness: exact time matching, budgeted adaptive, missed areas, support-only
            for key in ("ilat_tm", "adapt_tm", "support_only"):
                X = [r[key] for r in S]
                print(f"       {key:<12} P(miss set) {frac(X, 'missing'):.2f} P(PW FN) {frac(X, 'pw_missed'):.2f} P(CW FP) {frac(X, 'cw_false'):.2f} "
                      f"| missed sets med {np.median([x['missing'] for x in X]):.0f} share {np.median([x['missing'] / max(r['exact']['labels'], 1) for x, r in zip(X, S)]):.2f} "
                      f"| missed area med {np.median([x['missed_area'] for x in X]):.1e} max {max(x['missed_area'] for x in X):.1e} largest single {max(x['missed_area_max'] for x in X):.1e}"
                      + (f" | n med {np.median([x['n'] for x in X]):.0f}" if key == "ilat_tm" else ""))
            print(f"       areas: closure max |.| {max(abs(r['exact']['area_closure']) for r in S):.1e} | answers < 1e-4 of W: {sum(r['exact']['n_area_lt_1e4'] for r in S)} of {A.sum()}")
            X = [r["ilat_tm"] for r in S]
            print(f"       E1 windows with >= 1 missed set {np.mean([x['missing'] > 0 for x in X]):.2f} | pooled share of sets missed {sum(x['missing'] for x in X) / A.sum():.3f} "
                  f"| E1b missed area: median {np.median([x['missed_area'] for x in X]):.1e}, p90 {np.quantile([x['missed_area'] for x in X], 0.9):.1e}")
            if "multi_area" in S[0]["exact"]:
                ex = [r["exact"] for r in S]; gap = [abs(e["area_closure"] + e["dropped_area"] + e["tiny_area"]) for e in ex]
                print(f"       cutoff-driven (fixed support): windows with a multi-label face {np.mean([e['multi_faces'] > 0 for e in ex]):.2f} | area in such faces med {np.median([e['multi_area'] for e in ex]):.2f} "
                      f"| answers in such faces {sum(e['labels_in_multi'] for e in ex) / A.sum():.2f} | G8: ambiguous {sum(e['ambiguous'] for e in ex):.0f}, closure gap max {max(gap):.1e}, "
                      f"point RANGE {sum(r.get('point_range_fail', 0) for r in S)}")
            if "t2_ablation" in S[0]:
                fr = np.array([r["t2_ablation"]["faces_all"] / max(r["t2_ablation"]["faces_rk"], 1) for r in S])
                print(f"       E10 T2: lines R_k med {np.median([r['t2_ablation']['lines_rk'] for r in S]):.0f} vs all {np.median([r['t2_ablation']['lines_all'] for r in S]):.0f} "
                      f"| faces R_k med {np.median([r['t2_ablation']['faces_rk'] for r in S]):.0f} vs all {np.median([r['t2_ablation']['faces_all'] for r in S]):.0f} | ratio med {np.median(fr):.1f} p90 {np.quantile(fr, 0.9):.1f}"
                      f" | sweep full (incl. Python pre) med {1e3 * np.median(swf):.1f} ms")
            NLs = sorted(int(n) for n in S[0]["ilat"]); c2c = []
            for r in S:
                ok = [n for n in NLs if r["ilat"][str(n)]["missing"] == 0]; c2c.append((ok[0], r["ilat"][str(ok[0])]["seconds"] / (r["exact"]["us"] * 1e-6)) if ok else (None, None))
            done = [x for x in c2c if x[0]]
            print(f"       E9 cost to completeness: windows complete by n 257 {len(done)}/{len(S)} | smallest complete n median {np.median([x[0] for x in done]) if done else float('nan'):.0f} "
                  f"| its time / t_op median {np.median([x[1] for x in done]) if done else float('nan'):.2f} p90 {np.quantile([x[1] for x in done], 0.9) if done else float('nan'):.2f}")
            SE = [r for r in S if r["sweep"].get("unresolved", 0) == 0 and not (r["sweep"].get("swap_guard") or 0)]  # E5 excludes G3-flagged sweeps
            rng = np.random.default_rng(20261128); order = rng.permutation(len(SE)); sav = np.array([SE[i]["sweep"]["seconds"] - SE[i]["sweep"].get("pre", 0.0) - SE[i]["exact"]["us"] * 1e-6 for i in order])
            cs = np.cumsum(sav); hit = np.flatnonzero(cs >= head["build_seconds"]); qstar = int(hit[0]) + 1 if len(hit) else None
            print(f"       reuse: cumulative break-even q* (seeded order) {qstar if qstar else 'never (>' + str(len(SE)) + ')'} (windows {len(SE)} of {len(S)}) | B / mean saving {head['build_seconds'] / max(sav.mean(), 1e-12):.1f} windows")
