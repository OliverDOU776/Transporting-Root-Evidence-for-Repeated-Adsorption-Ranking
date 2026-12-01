"""Macros for the 2D-oracle check (G5), the scaling study, the Antoine stress test and extra window endpoints (E1b, E4, E5
per-window Q*, gates). Reads (read only) results/g5conf1/*_cpp.json, results/window/scaling_*_s20261130.jsonl,
results/antoine/astress_conf1_s20261129.jsonl, results/window/wcmp_conf1_*.jsonl. Writes paper/generated/results2.tex and
results/analysis/more_summary.json. Usage: python3 make_more_macros.py [--partial]"""
import json, math, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
GEN = ROOT / "paper/generated"; PARTIAL = "--partial" in sys.argv
sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_result_macros import POOLS, NWIN, KNAME, wilson  # noqa: E402

M = {}; S = {}


def put(k, v): M[k] = v


def num(x): return f"{x:,}".replace(",", "{,}")


def sci(x, d=0):
    if x == 0: return "0"
    e = int(math.floor(math.log10(abs(x)))); m = x / 10 ** e
    return "\\ensuremath{" + (f"{m:.{d}f}\\times 10^{{{e}}}" if d or round(m) != 1 else f"10^{{{e}}}") + "}"

def sci_up(x, d=1):
    """upper bounds ("at most", "within"): mantissa rounded UP (PLAN 2026-12-01; 5.23e-10 had been printed as <= 5.2e-10)."""
    if x == 0: return "0"
    e = int(math.floor(math.log10(abs(x)))); m = math.ceil(abs(x) / 10 ** e * 10 ** d - 1e-9) / 10 ** d
    if m >= 10: m, e = m / 10, e + 1
    return "\\ensuremath{" + f"{m:.{d}f}\\times 10^{{{e}}}" + "}"



# ---------------- G5: 2D oracle on the frozen subset ----------------
g5 = sorted((ROOT / "results/g5conf1").glob("*_cpp.json")); tot = dict(cases=0, compared=0, intractable=0, missing=0, extra=0, witness_fail=0,
                                                                    below_resolution=0, errors=0, oracle_answers=0, pools=0)
for f in g5:
    T = json.loads(f.read_text())["TOTAL"]; tot["pools"] += 1
    for key in tot:
        if key == "pools": continue
        v = T.get(key, 0); tot[key] += len(v) if isinstance(v, list) else int(v)
S["g5"] = tot
if tot["pools"] < 8 and not PARTIAL: sys.exit(f"G5: {tot['pools']} pools compared, expected 8")
if not PARTIAL:
    assert tot["cases"] == 198, ("G5 subset must have 198 cases (22 pool x k cells x 9 shapes)", tot["cases"])
    assert tot["compared"] + tot["intractable"] == tot["cases"], ("compared + timed out != cases", tot)
put("GFivePools", str(tot["pools"])); put("GFiveCases", num(tot["cases"])); put("GFiveCompared", num(tot["compared"]))
put("GFiveTimeout", num(tot["intractable"])); put("GFiveMissing", str(tot["missing"])); put("GFiveExtra", str(tot["extra"]))
put("GFiveWitnessFail", str(tot["witness_fail"])); put("GFiveBelowRes", str(tot["below_resolution"])); put("GFiveAnswers", num(tot["oracle_answers"]))
# post hoc (2026-11-28, PLAN): per-answer area agreement with the oracle (paper/scripts/g5_area_agree.py)
fa = ROOT / "results/analysis/g5_area_agree.json"
if fa.exists():
    A = json.loads(fa.read_text())["summary"]; S["g5_area"] = A
    if not PARTIAL: assert A["cases"] == tot["compared"], ("area check must cover every compared case; rerun g5_area_agree.py", A["cases"], tot["compared"])
    assert A["max_oracle_only_area"] == 0 and A["max_op_only_area"] == 0, A
    put("GFiveAreaCases", num(A["cases"])); put("GFiveAreaAnswers", num(A["answers"]))
    put("GFiveAreaMaxAbs", sci_up(A["max_abs"], 1)); put("GFiveAreaBound", sci(10 ** math.ceil(math.log10(A["max_abs"]))))
    put("GFiveAreaMaxRel", sci(A["max_rel_ge1e6"], 1))
elif not PARTIAL: sys.exit("missing results/analysis/g5_area_agree.json")

# ---------------- scaling ----------------
_orig = []  # (plan seconds, repay windows) at the largest N under the original convention
for src, tag in (("nist_CO2CH4", "Nist"), ("cdftd_CH4N2", "Cdft")):
    f = ROOT / f"results/window/scaling_{src}_s20261130.jsonl"
    if not f.exists():
        if PARTIAL: continue
        sys.exit(f"missing {f}")
    R = [json.loads(l) for l in f.open()]; B = {r["N"]: r for r in R if r["kind"] == "build"}; Wn = [r for r in R if r["kind"] == "window"]
    Ns = sorted(B); Nmax = Ns[-1]; nw = {N: sum(1 for r in Wn if r["N"] == N) for N in Ns}
    if (Nmax != 1_000_000 or nw[Nmax] != 27) and not PARTIAL: sys.exit(f"scaling {src}: N max {Nmax}, windows {nw[Nmax]}")
    real = [r for r in R if r["kind"] == "real"]
    s = dict(N=Ns, build=[B[N]["build"] for N in Ns], events=[B[N]["events"] for N in Ns], caps=[B[N]["caps"] for N in Ns],
             bytes=[B[N]["bytes"] + (B[N]["bytes"] - 8 * B[N]["events"]) // 2 + 8 * B[N]["events"] + 40 * B[N]["caps"] for N in Ns],  # query-read size (PLAN 2026-12-01; = make_result_macros.query_bytes)
             pool_median=[B[N]["pool_median"] for N in Ns],
             unresolved=sum(B[N]["unresolved"] for N in Ns), near_tangent=sum(B[N]["near_tangent"] for N in Ns),
             swap_guard=sum(B[N].get("swap_guard", 0) or 0 for N in Ns),
             op_us_med={N: {k: float(np.median([r["us"] for r in Wn if r["N"] == N and r["k"] == k])) for k in (1, 10, 50)
                            if any(r["N"] == N and r["k"] == k for r in Wn)} for N in Ns},
             sweep_ms_med={N: float(1e3 * np.median([r["sweep_seconds"] for r in Wn if r["N"] == N])) for N in Ns if nw[N]},
             sweep_ms_med_k={N: {k: float(1e3 * np.median([r["sweep_seconds"] for r in Wn if r["N"] == N and r["k"] == k])) for k in (1, 10, 50)
                                 if any(r["N"] == N and r["k"] == k for r in Wn)} for N in Ns if nw[N]},
             witness_fail=sum(r["witness_fail"] for r in Wn), witness_checked=sum(r["witness_checked"] for r in Wn),
             sweep_unequal=sum(not r["sweep_equal"] for r in Wn), edge=sum(r["below_zmin"] + r["beyond"] for r in Wn),
             ambiguous=float(sum(r.get("ambiguous", 0) for r in Wn)), closure_max=float(max(abs(r["closure_gap"]) for r in Wn)),
             real=real[0] if real else None)
    # 2026-12-01 (tkde_r1 reviews, PLAN): per-window plan times from the re-timing v2 (results/window/retime2_scaling_*): fixed
    # G_c = 32 with the shortlist step charged (median of 3 repeats), operator from the same session; the stored best-of-three
    # values are kept as sweep_best_ms_med_k for the sensitivity statement.
    f2 = ROOT / f"results/window/retime2_scaling_{src}_s20261130.jsonl"
    R2 = [json.loads(l) for l in f2.open()] if f2.exists() else []
    # part files (retime2_scaling_part.py): the cDFT-derived run at N = 10^6 was split across cores after 2 of 27 windows
    for fp in sorted(ROOT.glob(f"results/window/retime2_scaling_part_{src}_s20261130_N*.jsonl")):
        R2 += [json.loads(l) for l in fp.open()]
    W2 = [r for r in R2 if r["kind"] == "window"]
    assert len({(r["N"], r["window"], r["k"]) for r in W2}) == len(W2), f"retime2 {src}: duplicate (N, window, k)"
    if len(W2) == len(Wn):
        s["sweep_best_ms_med_k"] = s["sweep_ms_med_k"]
        for r in W2:
            assert all(x["equal"] for g in (8, 32, 128) for x in r[f"Gc{g}"]), f"retime2 {src}: labels differ"
        main = lambda r: float(np.median([x["total"] for x in r["Gc32"]]))
        s["sweep_ms_med"] = {N: float(1e3 * np.median([main(r) for r in W2 if r["N"] == N])) for N in Ns if nw[N]}
        s["sweep_ms_med_k"] = {N: {k: float(1e3 * np.median([main(r) for r in W2 if r["N"] == N and r["k"] == k])) for k in (1, 10, 50)
                                   if any(r["N"] == N and r["k"] == k for r in W2)} for N in Ns if nw[N]}
        # operator times stay the confirmatory ones (Sc*OpMs* macros, Fig. 4(b) operator points); the same-session operator
        # time is used only for the per-window saving in the repay count, as for conf1 (make_timing_macros.py)
        s["op_us_med_session"] = {N: {k: float(1e6 * np.median([np.median(r["op"]) for r in W2 if r["N"] == N and r["k"] == k])) for k in (1, 10, 50)
                                      if any(r["N"] == N and r["k"] == k for r in W2)} for N in Ns}
        s["timing_rule"] = "fixed G_c = 32, shortlist step charged (retime2)"
    elif not PARTIAL:
        sys.exit(f"retime2 scaling {src} incomplete ({len(W2)} of {len(Wn)} windows)")
    S["scaling_" + tag] = s
    i1, iM = Ns.index(1000) if 1000 in Ns else 0, len(Ns) - 1
    slope = lambda y: float(np.polyfit(np.log(Ns[i1:]), np.log(np.array(y[i1:], float)), 1)[0])
    put(f"Sc{tag}NMax", num(Nmax)); put(f"Sc{tag}BuildMax", f"{s['build'][iM]:.0f}"); put(f"Sc{tag}EventsMax", num(s["events"][iM]))
    put(f"Sc{tag}CapsMax", num(s["caps"][iM])); put(f"Sc{tag}MBMax", f"{s['bytes'][iM] / 1e6:.1f}")
    put(f"Sc{tag}EventsSlope", f"{slope(s['events']):.2f}"); put(f"Sc{tag}BuildSlope", f"{slope(s['build']):.2f}")
    put(f"Sc{tag}PoolMedMax", f"{s['pool_median'][iM]:.0f}")
    for k in (1, 10, 50):
        if k in s["op_us_med"].get(Nmax, {}):
            put(f"Sc{tag}OpMsMax{KNAME[k]}", f"{s['op_us_med'][Nmax][k] / 1e3:.2f}")
        if k in s["op_us_med"].get(Ns[0], {}):
            put(f"Sc{tag}OpMsMin{KNAME[k]}", f"{s['op_us_med'][Ns[0]][k] / 1e3:.2f}")
    if Nmax in s["sweep_ms_med"]: put(f"Sc{tag}SweepMsMax", f"{s['sweep_ms_med'][Nmax]:.0f}")
    put(f"Sc{tag}NMin", num(Ns[0]))
    # windows after which the index repays at the largest N: build seconds / (per-window plan - operator) per window, per k
    for k in (1, 10, 50):
        if k in s["sweep_ms_med_k"].get(Nmax, {}) and k in s["op_us_med"].get(Nmax, {}):
            sw, op = s["sweep_ms_med_k"][Nmax][k] / 1e3, s.get("op_us_med_session", s["op_us_med"])[Nmax][k] / 1e6
            put(f"Sc{tag}SweepS{KNAME[k]}", f"{sw:.1f}"); put(f"Sc{tag}RepayWin{KNAME[k]}", str(int(math.ceil(s['build'][iM] / (sw - op)))))
        # sensitivity (PLAN 2026-12-01): the scaling run's original convention (best G_c after the fact, shortlist excluded,
        # confirmatory operator), kept as sweep_best_ms_med_k
        if k in s.get("sweep_best_ms_med_k", {}).get(Nmax, {}) and k in s["op_us_med"].get(Nmax, {}):
            swb, opc = s["sweep_best_ms_med_k"][Nmax][k] / 1e3, s["op_us_med"][Nmax][k] / 1e6
            _orig.append((swb, int(math.ceil(s['build'][iM] / (swb - opc)))))
    put(f"Sc{tag}WitnessFail", str(s["witness_fail"])); put(f"Sc{tag}WitnessChecked", num(s["witness_checked"]))
    put(f"Sc{tag}SweepUnequal", str(s["sweep_unequal"])); put(f"Sc{tag}Unresolved", str(s["unresolved"] + s["swap_guard"]))

if _orig: put("ScOrigSweepSMin", f"{min(x for x, _ in _orig):.0f}"); put("ScOrigSweepSMax", f"{max(x for x, _ in _orig):.0f}"); \
    put("ScOrigRepayWinMin", str(min(r for _, r in _orig))); put("ScOrigRepayWinMax", str(max(r for _, r in _orig)))
_rw = [int(M[f"Sc{t}RepayWin{K}"]) for t in ("Nist", "Cdft") for K in ("One", "Ten", "Fifty") if f"Sc{t}RepayWin{K}" in M]
if _rw: put("ScRepayWinMin", str(min(_rw))); put("ScRepayWinMax", str(max(_rw)))
_sw = [float(M[f"Sc{t}SweepS{K}"]) for t in ("Nist", "Cdft") for K in ("One", "Ten", "Fifty") if f"Sc{t}SweepS{K}" in M]
if _sw: put("ScSweepSMin", f"{min(_sw):.0f}"); put("ScSweepSMax", f"{max(_sw):.0f}")
# ---------------- Antoine stress test ----------------
f = ROOT / "results/antoine/astress_conf1_s20261129.jsonl"
A = [json.loads(l) for l in f.open()]; head = A[0]; Wa = [r for r in A if r["kind"] == "window"]
if len(Wa) != 18 and not PARTIAL: sys.exit(f"Antoine: {len(Wa)} windows, expected 18")
ks = [(r, k, c) for r in Wa for k, c in r["k"].items()]
sc = [s_ for _, _, c in ks for s_ in c["lattice"]["scans"]]
a = dict(windows=len(Wa), compounds=int(head["compounds"]), pairs=int(head["pairs"]),
         roster_med=float(np.median([r["roster"] for r in Wa])), roster_max=int(max(r["roster"] for r in Wa)),
         lower_med=float(np.median([r["lower_crossing"] for r in Wa])), filter_s_med=float(np.median([r["filter_seconds"] for r in Wa])),
         build_s_med=float(np.median([r["build_seconds"] for r in Wa])), build_s_max=float(max(r["build_seconds"] for r in Wa)),
         events_med=float(np.median([r["events"] for r in Wa])), unresolved=int(sum(r["unresolved"] for r in Wa)),
         near_tangent=int(sum(r["near_tangent"] for r in Wa)), rss_max=float(max(r["rss_gb_end"] for r in Wa)),
         labels_max=int(max(c["labels"] for _, _, c in ks)), op_ms_med={k: float(np.median([c["us"] for _, kk, c in ks if kk == k]) / 1e3) for k in ("1", "10", "50")},
         witness_checked=int(sum(c["witness_checked"] for _, _, c in ks)), witness_fail=int(sum(c["witness_fail"] for _, _, c in ks)),
         witness_within=int(sum(c["witness_within_resolution"] for _, _, c in ks)), edge=int(sum(c["below_zmin"] + c["beyond"] for _, _, c in ks)),
         entry_frac={k: [c["lattice"]["frac_points_with_entry"] for _, kk, c in ks if kk == k] for k in ("1", "10", "50")},
         entering_rows_max=int(max(c["lattice"]["entering_rows"] for _, _, c in ks)),
         scans=len(sc), scans_equal=int(sum(bool(s_["equal"]) for s_ in sc)), scans_within=int(sum(bool(s_.get("within_resolution")) for s_ in sc)),
         scan_s_med=float(np.median([s_["seconds"] for s_ in sc])),
         point_us_med=float(np.median([1e6 * c["lattice"]["index_point_seconds"] / c["lattice"]["points"] for _, _, c in ks])))
S["antoine"] = a
put("AntCompounds", num(a["compounds"])); put("AntPairs", num(a["pairs"])); put("AntWindows", str(a["windows"]))
put("AntRosterMed", f"{a['roster_med'] / 1e6:.1f}"); put("AntRosterMax", f"{a['roster_max'] / 1e6:.1f}")
put("AntLowerMed", f"{a['lower_med'] / 1e6:.2f}"); put("AntFilterS", f"{a['filter_s_med']:.1f}")
put("AntBuildSMed", f"{a['build_s_med']:.0f}"); put("AntBuildSMax", f"{a['build_s_max']:.0f}"); put("AntEventsMed", num(int(a["events_med"])))
put("AntUnresolved", str(a["unresolved"] + a["near_tangent"])); put("AntRssMax", f"{a['rss_max']:.1f}"); put("AntLabelsMax", num(a["labels_max"]))
for k in ("1", "10", "50"):
    K = KNAME[int(k)]; put(f"AntOpMsMed{K}", f"{a['op_ms_med'][k]:.1f}")
    ef = a["entry_frac"][k]; put(f"AntEntryMed{K}", f"{100 * float(np.median(ef)):.0f}"); put(f"AntEntryMax{K}", f"{100 * max(ef):.0f}")
    put(f"AntEntryWin{K}", str(sum(x > 0 for x in ef)))
put("AntWitnessChecked", num(a["witness_checked"])); put("AntWitnessFail", str(a["witness_fail"])); put("AntWitnessWithin", str(a["witness_within"]))
put("AntEnteringRowsMax", num(a["entering_rows_max"])); put("AntScans", str(a["scans"])); put("AntScansEqual", str(a["scans_equal"]))
put("AntScansWithin", str(a["scans_within"])); put("AntScanSMed", f"{a['scan_s_med']:.1f}"); put("AntPointUsMed", f"{a['point_us_med']:.1f}")

# ---------------- extra window endpoints from the raw conf1 records ----------------
groups = {"Prim": [], "Extra": [], "Sens": []}
for src, fam, T, disp, tag, role, kk in POOLS:
    f = ROOT / f"results/window/wcmp_conf1_{src}_{fam.replace('/', '')}_{T}.jsonl"
    if not f.exists():
        if PARTIAL: continue
        sys.exit(f"missing {f}")
    rows = [json.loads(l) for l in f.open()]; head = rows[0]; Wr = [r for r in rows if r["kind"] == "window"]
    if len(Wr) != NWIN * len(kk) and not PARTIAL: sys.exit(f"{tag}: {len(Wr)} windows")
    g = {"primary": "Prim", "extra": "Extra", "sensitivity": "Sens"}[role]
    for r in Wr: groups[g].append((tag, head, r))
for g, L in groups.items():
    if not L: continue
    tm = [r["ilat_tm"] for _, _, r in L]
    ma = np.array([x["missed_area"] for x in tm]); hit = ma[ma > 0]
    put(f"Res{g}MissAreaMed", sci(float(np.median(hit)), 1) if len(hit) else "0"); put(f"Res{g}MissAreaMax", sci(float(ma.max()), 1))
    put(f"Res{g}MissAreaPNinety", sci(float(np.quantile(hit, 0.9)), 1) if len(hit) else "0")
    put(f"Res{g}WinMissAny", num(int((ma > 0).sum()))); put(f"Res{g}WinTotal", num(len(L)))
    for name, key in (("Ad", "adapt_tm"), ("Lat", "ilat"), ("Eng", "elat")):
        if key == "ilat": X = [r["ilat"]["129"] for _, _, r in L]
        elif key == "elat": X = [r["elat"]["33"] for _, _, r in L if r.get("elat") and "33" in r["elat"]]
        else: X = [r[key] for _, _, r in L]
        if not X: continue
        for lab, kk_ in (("Miss", "missing"), ("PwFn", "pw_missed"), ("CwFp", "cw_false")):
            put(f"Res{g}{name}{lab}Win", num(sum(x[kk_] > 0 for x in X)))
        put(f"Res{g}{name}N", num(len(X)))
    # per-window Q* = B_I / (t_sweep - t_op) over unflagged sweeps with a positive saving; medians per k
    for k in (1, 10, 50):
        q = []
        for tag, head, r in L:
            if r["k"] != k or r["sweep"].get("unresolved", 0) > 0 or (r["sweep"].get("swap_guard") or 0) > 0: continue
            sav = r["sweep"]["seconds"] - r["sweep"].get("pre", 0.0) - r["exact"]["us"] * 1e-6
            q.append(head["build_seconds"] / sav if sav > 0 else math.inf)
        if q:
            put(f"Res{g}QwinMed{KNAME[k]}", "never" if np.median(q) == math.inf else f"{np.median(q):.0f}")
    put(f"Res{g}GateEdge", str(sum(r["exact"]["below_zmin"] + r["exact"]["beyond"] for _, _, r in L)))
    put(f"Res{g}GateRange", str(sum(r.get("point_range_fail", 0) for _, _, r in L)))
    put(f"Res{g}GateBuild", str(sum((h.get("unresolved") or 0) + (h.get("near_tangent") or 0) for h in {t: h for t, h, _ in L}.values())))
    put(f"Res{g}TieJunction", str(sum((h.get("tie_junction") or 0) for h in {t: h for t, h, _ in L}.values())))
    put(f"Res{g}OpMsMax", f"{max(r['exact']['us'] for _, _, r in L) / 1e3:.1f}")
    put(f"Res{g}AnswersMax", num(max(r["exact"]["labels"] for _, _, r in L)))
    put(f"Res{g}NMin", num(min(h["N"] for _, h, _ in L))); put(f"Res{g}NMax", num(max(h["N"] for _, h, _ in L)))
    # cells, E2 spread with Wilson intervals, completeness of the 257^2 lattice, adaptive budget use, speed ratios
    cells = {}
    for tag, head, r in L: cells.setdefault((tag, r["k"]), []).append((head, r))
    for k in (1, 10, 50):
        put(f"Res{g}Cells{KNAME[k]}", str(sum(1 for (t, kk) in cells if kk == k)))
    e2 = []
    for (t, k), X in cells.items():
        x = sum(r["ilat_tm"]["pw_missed"] > 0 for _, r in X); n = len(X); lo, hi = wilson(x, n); e2.append((x / n, x, n, lo, hi, t, k))
    e2.sort(key=lambda z: (z[0], z[5], z[6])); top = e2[-1]; med = float(np.median([z[0] for z in e2]))
    put(f"Res{g}ETwoMedAll", f"{100 * med:.0f}"); put(f"Res{g}ETwoTopX", str(top[1])); put(f"Res{g}ETwoTopN", str(top[2]))
    put(f"Res{g}ETwoTopPct", f"{100 * top[0]:.0f}"); put(f"Res{g}ETwoTopLo", f"{100 * top[3]:.0f}"); put(f"Res{g}ETwoTopHi", f"{100 * top[4]:.0f}")
    put(f"Res{g}ETwoPosCells", str(sum(z[1] > 0 for z in e2))); put(f"Res{g}CellsAll", str(len(e2)))
    S.setdefault("e2_cells", {})[g] = [dict(pool=z[5], k=z[6], x=z[1], n=z[2], lo=z[3], hi=z[4]) for z in e2]
    inc = [sum(all(r["ilat"][str(n)]["missing"] > 0 for n in r["ilat"]) for _, r in X) for X in cells.values()]
    put(f"Res{g}LatIncompleteWin", num(sum(inc))); put(f"Res{g}LatIncompleteCells", str(sum(x > 0 for x in inc)))
    put(f"Res{g}LatIncompleteMaxCell", str(max(inc)))
    ad = [(r["adapt_tm"]["probes"] / max(r["ilat_tm"]["n"] ** 2, 1), r["adapt_tm"]["missing"] > 0) for _, _, r in L]
    put(f"Res{g}AdBudgetMed", f"{np.median([a for a, _ in ad]):.2f}")
    put(f"Res{g}AdMissFullBudget", num(sum(m for a, m in ad if a >= 1.0))); put(f"Res{g}AdMissAll", num(sum(m for _, m in ad)))
    rat = [float(np.median([r["elat"]["33"]["seconds"] / (r["exact"]["us"] * 1e-6) for _, r in X])) for X in cells.values() if X[0][1].get("elat")]
    if rat: put(f"Res{g}EngOverOpMin", f"{min(rat):,.0f}".replace(",", "{,}")); put(f"Res{g}EngOverOpMax", f"{max(rat):,.0f}".replace(",", "{,}"))
    rs = [float(np.median([r["elat"]["33"]["seconds"] / (r["sweep"]["seconds"] - r["sweep"].get("pre", 0.0)) for _, r in X])) for X in cells.values() if X[0][1].get("elat")]
    if rs: put(f"Res{g}EngOverSweepMin", f"{min(rs):,.0f}".replace(",", "{,}")); put(f"Res{g}EngOverSweepMax", f"{max(rs):,.0f}".replace(",", "{,}"))
    opm = [float(np.median([r["exact"]["us"] for _, r in X])) / 1e3 for X in cells.values()]
    put(f"Res{g}OpMsCellMin", f"{min(opm):.2f}"); put(f"Res{g}OpMsCellMax", f"{max(opm):.1f}")
    swm = [float(np.median([r["sweep"]["seconds"] - r["sweep"].get("pre", 0.0) for _, r in X])) * 1e3 for X in cells.values()]
    put(f"Res{g}SweepMsCellMin", f"{min(swm):.1f}"); put(f"Res{g}SweepMsCellMax", f"{max(swm):.0f}")
    egm = [float(np.median([r["elat"]["33"]["seconds"] for _, r in X])) for X in cells.values() if X[0][1].get("elat")]
    if egm: put(f"Res{g}EngSCellMin", f"{min(egm):.2f}"); put(f"Res{g}EngSCellMax", f"{max(egm):.0f}")
    k1 = [r["ilat_tm"]["missed_area"] for _, _, r in L if r["k"] == 1 and r["ilat_tm"]["pw_missed"] > 0]
    if k1:
        put(f"Res{g}KOnePwWin", str(len(k1))); put(f"Res{g}KOnePwAreaMed", sci(float(np.median(k1)), 1)); put(f"Res{g}KOnePwAreaPNinety", sci(float(np.quantile(k1, 0.9)), 1))
    # (post hoc, PLAN 2026-11-28) individual missed winners at k = 1 above area thresholds; equal-cost lattice and engine grid
    for key, nm in (("ilat_tm", "Tm"), ("e33", "EngThree")):
        mm = [(r["ilat_tm"] if key == "ilat_tm" else r["elat"]["33"]).get("missed_area_max", 0.0) for _, _, r in L if r["k"] == 1 and (key == "ilat_tm" or r.get("elat"))]
        put(f"Res{g}KOne{nm}WinAreaMilli", str(sum(m >= 1e-3 for m in mm))); put(f"Res{g}KOne{nm}WinAreaCenti", str(sum(m >= 1e-2 for m in mm)))
    put(f"Res{g}KOneWindows", num(sum(1 for _, _, r in L if r["k"] == 1)))
    # (post hoc) cost-to-completeness ladder per k: share of windows with a missed set / possible winner, lattice cost / operator
    lad = {}
    for k in (1, 10, 50):
        X = [r for _, _, r in L if r["k"] == k]
        if not X: continue
        lad[k] = {}
        for s in sorted(X[0]["ilat"], key=int):
            lad[k][s] = dict(n=len(X), miss=int(sum(r["ilat"][s]["missing"] > 0 for r in X)), pw=int(sum(r["ilat"][s]["pw_missed"] > 0 for r in X)),
                             cost_med=float(np.median([r["ilat"][s]["seconds"] / (r["exact"]["us"] * 1e-6) for r in X])))
        E = [r for r in X if "33" in r.get("elat", {})]
        lad[k]["e33"] = dict(n=len(E), miss=int(sum(r["elat"]["33"]["missing"] > 0 for r in E)), pw=int(sum(r["elat"]["33"]["pw_missed"] > 0 for r in E)),
                             cost_med=float(np.median([r["elat"]["33"]["seconds"] / (r["exact"]["us"] * 1e-6) for r in E])))
        tm = dict(n=len(X), miss=int(sum(r["ilat_tm"]["missing"] > 0 for r in X)), pw=int(sum(r["ilat_tm"]["pw_missed"] > 0 for r in X)),
                  cwfp=int(sum(r["ilat_tm"]["cw_false"] > 0 for r in X)))
        ad = dict(n=len(X), miss=int(sum(r["adapt_tm"]["missing"] > 0 for r in X)), pw=int(sum(r["adapt_tm"]["pw_missed"] > 0 for r in X)),
                  cwfp=int(sum(r["adapt_tm"]["cw_false"] > 0 for r in X)))
        lad[k]["tm"] = tm; lad[k]["adapt"] = ad
        K = KNAME[k]; top = lad[k]["257"]; e = lad[k]["e33"]
        put(f"Res{g}LadWin{K}", num(top["n"])); put(f"Res{g}LadTopMiss{K}", num(top["miss"])); put(f"Res{g}LadTopPw{K}", num(top["pw"]))
        put(f"Res{g}LadTopMissPct{K}", f"{100 * top['miss'] / top['n']:.0f}"); put(f"Res{g}LadTopPwPct{K}", f"{100 * top['pw'] / top['n']:.1f}")
        put(f"Res{g}LadTopCost{K}", f"{top['cost_med']:.0f}")
        put(f"Res{g}LadMidMiss{K}", num(lad[k]["129"]["miss"])); put(f"Res{g}LadMidPw{K}", num(lad[k]["129"]["pw"])); put(f"Res{g}LadMidCost{K}", f"{lad[k]['129']['cost_med']:.0f}")
        put(f"Res{g}EngMiss{K}", num(e["miss"])); put(f"Res{g}EngPw{K}", num(e["pw"])); put(f"Res{g}EngMissPct{K}", f"{100 * e['miss'] / max(e['n'], 1):.0f}")
        put(f"Res{g}EngCost{K}", f"{e['cost_med']:,.0f}".replace(",", "{,}"))
        for nm, d in (("Tm", tm), ("Ad", ad)):
            put(f"Res{g}{nm}Miss{K}", num(d["miss"])); put(f"Res{g}{nm}Pw{K}", num(d["pw"])); put(f"Res{g}{nm}CwFp{K}", num(d["cwfp"]))
    # (post hoc, PLAN 2026-11-28 ~05:10Z) area floors: windows whose LARGEST missed answer set holds >= tau of the window area
    TAUS = (("Tenk", 1e-4), ("Milli", 1e-3), ("Centi", 1e-2))
    floor_costs = []
    for k in lad:
        X = [r for _, _, r in L if r["k"] == k]; K = KNAME[k]
        def over(get, tau): return int(sum(get(r).get("missed_area_max", 0.0) >= tau for r in X if get(r) is not None))
        for s in [s for s in lad[k] if s.isdigit()]:
            for nm, tau in TAUS: lad[k][s][f"miss_{nm}"] = over(lambda r: r["ilat"][s], tau)
        for nm, tau in TAUS:
            lad[k]["e33"][f"miss_{nm}"] = over(lambda r: r["elat"].get("33") if r.get("elat") else None, tau)
            lad[k]["tm"][f"miss_{nm}"] = over(lambda r: r["ilat_tm"], tau); lad[k]["adapt"][f"miss_{nm}"] = over(lambda r: r["adapt_tm"], tau)
            put(f"Res{g}TmMiss{nm}{K}", num(lad[k]["tm"][f"miss_{nm}"])); put(f"Res{g}EngMiss{nm}{K}", num(lad[k]["e33"][f"miss_{nm}"]))
            put(f"Res{g}AdMiss{nm}{K}", num(lad[k]["adapt"][f"miss_{nm}"]))
            put(f"Res{g}LadTopMiss{nm}{K}", num(lad[k]["257"][f"miss_{nm}"])); put(f"Res{g}LadMidMiss{nm}{K}", num(lad[k]["129"][f"miss_{nm}"]))
        n = len(X)
        put(f"Res{g}TmMissMilliPct{K}", f"{100 * lad[k]['tm']['miss_Milli'] / n:.0f}"); put(f"Res{g}EngMissMilliPct{K}", f"{100 * lad[k]['e33']['miss_Milli'] / max(lad[k]['e33']['n'], 1):.0f}")
        sides = sorted([s for s in lad[k] if s.isdigit()], key=int)
        ok = [s for s in sides if lad[k][s]["miss_Milli"] == 0]
        if ok:
            s0 = ok[0]; put(f"Res{g}LadFloorSide{K}", s0); put(f"Res{g}LadFloorCost{K}", f"{lad[k][s0]['cost_med']:.0f}"); floor_costs.append(lad[k][s0]["cost_med"])
        put(f"Res{g}LadTopAreaMax{K}", sci(max(r["ilat"]["257"].get("missed_area_max", 0.0) for r in X), 1) if any(r["ilat"]["257"]["missing"] for r in X) else "0")
    if floor_costs: put(f"Res{g}LadFloorCostMin", f"{min(floor_costs):.0f}"); put(f"Res{g}LadFloorCostMax", f"{max(floor_costs):.0f}")
    # (post hoc, PLAN 2026-11-28) size of the largest missed set in LATTICE CELLS: missed_area_max x (n - 1)^2 (lattice includes the
    # window edges, so the cell share is 1 / (n - 1)^2 in (ln P, y)); over windows with a miss
    cells_all = []
    for k in lad:
        X = [r for _, _, r in L if r["k"] == k]; K = KNAME[k]
        tmc = [r["ilat_tm"]["missed_area_max"] * (r["ilat_tm"]["n"] - 1) ** 2 for r in X if r["ilat_tm"]["missing"] > 0]
        for s in [s for s in lad[k] if s.isdigit() and int(s) >= 9]:
            c = [r["ilat"][s]["missed_area_max"] * (int(s) - 1) ** 2 for r in X if r["ilat"][s]["missing"] > 0]
            lad[k][s]["cells_med"] = float(np.median(c)) if len(c) >= 10 else None; lad[k][s]["cells_max"] = float(max(c)) if c else None  # median only with >= 10 missed windows
            cells_all += [(v, k, s) for v in c]
        if tmc:
            lad[k]["tm"]["cells_med"] = float(np.median(tmc)); lad[k]["tm"]["cells_p90"] = float(np.percentile(tmc, 90)); lad[k]["tm"]["cells_max"] = float(max(tmc))
            put(f"Res{g}TmCellMed{K}", f"{np.median(tmc):.1f}"); put(f"Res{g}TmCellPNinety{K}", f"{np.percentile(tmc, 90):.0f}"); put(f"Res{g}TmCellMax{K}", f"{max(tmc):.0f}")
    if cells_all:
        meds = [lad[k][s]["cells_med"] for k in lad for s in lad[k] if s.isdigit() and int(s) >= 9 and lad[k][s].get("cells_med") is not None]
        put(f"Res{g}LadCellMedMin", f"{min(meds):.1f}"); put(f"Res{g}LadCellMedMax", f"{max(meds):.1f}")
        v, kx, sx = max(cells_all); put(f"Res{g}LadCellMax", f"{v:.0f}"); put(f"Res{g}LadCellMaxSide", sx); put(f"Res{g}LadCellMaxK", str(kx))
    S.setdefault("ladder", {})[g] = lad
    # (post hoc) no sampled point ever returns a top-k set outside the operator's answer: count evaluations and sampled points
    ev = pts = bad = 0; evE = ptsE = badE = 0
    for _, _, r in L:
        for key in ("ilat_tm", "adapt_tm"):
            ev += 1; bad += r[key]["not_exact"]; pts += r[key].get("probes", r[key].get("n", 0) ** 2)
        for s, v in r["ilat"].items(): ev += 1; bad += v["not_exact"]; pts += int(s) ** 2
        for s, v in r.get("adapt", {}).items(): ev += 1; bad += v["not_exact"]; pts += v.get("probes", 0)
        for s, v in r.get("elat", {}).items(): evE += 1; badE += v["not_exact"]; ptsE += int(s) ** 2
    assert bad == 0 and badE == 0, (g, bad, badE)
    put(f"Res{g}SampEvals", num(ev + evE)); put(f"Res{g}SampPointsM", f"{(pts + ptsE) / 1e6:.0f}"); put(f"Res{g}SampEnginePointsM", f"{ptsE / 1e6:.1f}")
    put(f"Res{g}SampOutside", str(bad + badE))

lines = ["% generated by paper/scripts/make_more_macros.py; do not edit"] + (["% PARTIAL: do not use for the paper"] if PARTIAL else [])
lines += [f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in M.items()]
(GEN / "results2.tex").write_text("\n".join(lines) + "\n")
(ROOT / "results/analysis/more_summary.json").write_text(json.dumps(S, indent=1, default=float))
(ROOT / "paper/figdata/results_summary.json").write_text(json.dumps(S, indent=1, default=float))  # plotting copy inside the writer workspace
print(len(M), "macros"); [print(f"  {k} = {v}") for k, v in M.items()]
