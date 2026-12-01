"""Per-window plan timing under a deployable rule and break-even sensitivity (generated/timing.tex, results/analysis/
timing_cells.json), post hoc after the tkde_r1 reviews (PLAN 2026-12-01). Reads (read only) the re-timing v2 records
results/window/retime2_conf1_*.jsonl (paper/scripts/retime2_sweep.py: one session per pool, per-repeat components) and, for the
index-free 33 x 33 grid and the global build time, the confirmatory records results/window/wcmp_conf1_*.jsonl.
Conventions for the per-window plan on one (window, k), each a median over the 3 repeats of a per-repeat sum:
  main   = fixed G_c = 32, shortlist step charged (support filter + upper-corner exact solve + sort + C++ build + operator)
  kernel = fixed G_c = 32, shortlist step excluded (the convention of the submitted paper, but at a fixed G_c)
  best   = best of G_c in {8, 32, 128} chosen after the fact, shortlist step charged
  orig   = best of G_c chosen after the fact AND shortlist step excluded (the submitted paper's convention, re-measured)
Operator: median of 3 repeats in the same session. Savings per window = plan - operator; break-even q* = first window count
whose cumulative saving reaches the build time, over NPERM random orders per pool x k cell (seeded by the cell name): median,
5th and 95th percentiles among orders that reach it, and the share of orders that never reach it within the cell's windows.
Usage: python3 -B make_timing_macros.py [--partial]"""
import json, sys, math, zlib
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]; NPERM = 1000; PARTIAL = "--partial" in sys.argv
PRIMARY = ["nist_CO2CH4_298", "nist_CO2N2_298", "nist_CO2CH4_273", "nistm_CH4N2_298", "nistm_CH4N2_273", "nistm_C2H6C2H4_298",
           "nistm_C3H6C3H8_298", "cdftd_CH4N2_298"]
EXTRA = ["nist_CO2H2_298", "nistm_CH4H2_298", "nistm_N2O2_298", "nistm_C3H8CH4_298"]
SENS = ["cdft_CH4N2_298"]  # un-deduplicated cDFT pool: sensitivity only (table rows; not in the Prim/Extra macros)
KN = {1: "One", 10: "Ten", 50: "Fifty"}
med = lambda a: float(np.median(a))


def plan(reps, kernel=False):
    return med([(x["total"] - x["pre"]) if kernel else x["total"] for x in reps])


def qstar(sav, build, seed):
    rng = np.random.default_rng(seed); q = []
    for _ in range(NPERM):
        cs = np.cumsum(sav[rng.permutation(len(sav))]); hit = np.flatnonzero(cs >= build); q.append(int(hit[0]) + 1 if len(hit) else None)
    qq = [x for x in q if x is not None]
    return dict(never=1 - len(qq) / NPERM, med=(med(qq) if len(qq) >= NPERM / 2 else None),
                p5=(float(np.quantile(qq, 0.05)) if qq else None), p95=(float(np.quantile(qq, 0.95)) if qq else None),
                total_saving=float(sav.sum()), build=float(build))


cells = []
for stem in PRIMARY + EXTRA + SENS:
    p2 = ROOT / f"results/window/retime2_conf1_{stem}.jsonl"
    if not p2.exists():
        assert PARTIAL, f"missing {p2}"; continue
    R2 = [json.loads(l) for l in p2.open()]; W2 = {(r["window"], r["k"]): r for r in R2 if r["kind"] == "window"}
    R1 = [json.loads(l) for l in (ROOT / f"results/window/wcmp_conf1_{stem}.jsonl").open()]; head = R1[0]
    W1 = [r for r in R1 if r["kind"] == "window"]
    if len(W2) != len(W1):
        assert PARTIAL, f"{stem}: re-timing incomplete"; continue
    for k in sorted({r["k"] for r in W1}):
        X = [(r, W2[(r["window"]["name"], k)]) for r in W1 if r["k"] == k]
        for _, x in X:
            for g in (8, 32, 128):
                assert all(rep["equal"] and rep["unresolved"] == 0 and not rep["swap_guard"] for rep in x[f"Gc{g}"]), f"{stem} k={k} G_c={g}"
        op = np.array([med(x["op"]) for _, x in X])
        main = np.array([plan(x["Gc32"]) for _, x in X]); kern = np.array([plan(x["Gc32"], True) for _, x in X])
        best = np.array([min(plan(x[f"Gc{g}"]) for g in (8, 32, 128)) for _, x in X])
        orig = np.array([min(plan(x[f"Gc{g}"], True) for g in (8, 32, 128)) for _, x in X])
        grid = np.array([r["elat"]["33"]["seconds"] for r, _ in X]) if X[0][0].get("elat") else None
        seed = zlib.crc32(f"{stem}|{k}".encode()); B = head["build_seconds"]
        c = dict(stem=stem, k=k, n=len(X), primary=stem in PRIMARY, role="primary" if stem in PRIMARY else "extra" if stem in EXTRA else "sens", build=B, op_ms=1e3 * med(op), op_ms_stored=med([r["exact"]["us"] for r, _ in X]) / 1e3,
                 main_ms=1e3 * med(main), kern_ms=1e3 * med(kern), best_ms=1e3 * med(best),
                 grid_over_main=(med(grid / main) if grid is not None else None),
                 q_main=qstar(main - op, B, seed), q_kern=qstar(kern - op, B, seed), q_best=qstar(best - op, B, seed),
                 q_orig=qstar(orig - op, B, seed), orig_ms=1e3 * med(orig),
                 qwin_main=med([B / s if s > 0 else math.inf for s in main - op]))
        cells.append(c)


def num(x): return f"{x:,.0f}".replace(",", "{,}")


def qtxt(q): return num(q["med"]) if q["med"] is not None else "$>$72"


M = {}
for grp, sel in (("Prim", "primary"), ("Extra", "extra")):
    C = [c for c in cells if c["role"] == sel]
    if not C: continue
    M[f"Tim{grp}SweepMsCellMin"] = f"{min(c['main_ms'] for c in C):.1f}"; M[f"Tim{grp}SweepMsCellMax"] = f"{max(c['main_ms'] for c in C):.0f}"
    g = [c["grid_over_main"] for c in C if c["grid_over_main"]]
    if g: M[f"Tim{grp}EngOverSweepMin"] = num(min(g)); M[f"Tim{grp}EngOverSweepMax"] = num(max(g))
    M[f"Tim{grp}QstarNeverAll"] = str(sum(c["q_main"]["med"] is None for c in C))
    for k, n in KN.items():
        Ck = [c for c in C if c["k"] == k and c["q_main"]["med"] is not None]
        if Ck: M[f"Tim{grp}QstarMin{n}"] = num(min(c["q_main"]["med"] for c in Ck)); M[f"Tim{grp}QstarMax{n}"] = num(max(c["q_main"]["med"] for c in Ck))
        Cq = [c for c in C if c["k"] == k]
        if Cq:
            qw = [c["qwin_main"] for c in Cq]; M[f"Tim{grp}QwinMed{n}"] = "never" if med(qw) == math.inf else num(med(qw))
    # sensitivity: how far the order and the convention move q*
    span = [c["q_main"]["p95"] - c["q_main"]["p5"] for c in C if c["q_main"]["never"] == 0]
    if span: M[f"Tim{grp}QstarSpanMax"] = num(max(span))
    M[f"Tim{grp}QstarNeverKern"] = str(sum(c["q_kern"]["med"] is None for c in C))
    M[f"Tim{grp}QstarNeverBest"] = str(sum(c["q_best"]["med"] is None for c in C))
    M[f"Tim{grp}QstarNeverOrig"] = str(sum(c["q_orig"]["med"] is None for c in C))
    ro_ = [c["q_orig"]["med"] / c["q_main"]["med"] for c in C if c["q_orig"]["med"] and c["q_main"]["med"]]
    if ro_: M[f"Tim{grp}QstarOrigOverMainMax"] = f"{max(ro_):.1f}"
    fl = [c for c in C if c["q_orig"]["med"] is None and c["q_main"]["med"] is not None]  # cells that repay only under the main rule
    if fl:
        M[f"Tim{grp}OrigFlipMsMax"] = f"{max(c['orig_ms'] for c in fl):.0f}"; M[f"Tim{grp}MainFlipMsMin"] = f"{min(c['main_ms'] for c in fl):.0f}"
        print(grp, "repay only under the main rule:", [(c["stem"], c["k"], round(c["main_ms"], 1), round(c["orig_ms"], 1)) for c in fl])
    for k, n in KN.items():
        Cb = [c for c in C if c["k"] == k and c["q_best"]["med"] is not None]
        if Cb: M[f"Tim{grp}QstarBestMin{n}"] = num(min(c["q_best"]["med"] for c in Cb)); M[f"Tim{grp}QstarBestMax{n}"] = num(max(c["q_best"]["med"] for c in Cb))
    rbq = [c["q_best"]["med"] / c["q_main"]["med"] for c in C if c["q_best"]["med"] and c["q_main"]["med"]]
    if rbq: M[f"Tim{grp}QstarBestOverMainMax"] = f"{max(rbq):.1f}"
    rk = [c["q_kern"]["med"] / c["q_main"]["med"] for c in C if c["q_kern"]["med"] and c["q_main"]["med"]]
    if rk: M[f"Tim{grp}QstarKernOverMainMax"] = f"{max(rk):.1f}"
    rb = [c["best_ms"] / c["main_ms"] for c in C]; M[f"Tim{grp}BestOverMainMin"] = f"{min(rb):.2f}"
    rr = [c["main_ms"] / c["kern_ms"] for c in C]; M[f"Tim{grp}MainOverKernMed"] = f"{med(rr):.2f}"; M[f"Tim{grp}MainOverKernMax"] = f"{max(rr):.1f}"
    ro = [c["op_ms"] / c["op_ms_stored"] for c in C]; M[f"Tim{grp}OpSessionRatioMin"] = f"{min(ro):.2f}"; M[f"Tim{grp}OpSessionRatioMax"] = f"{max(ro):.2f}"
# choice of the fixed G_c: total per-window plan time over every query of all 13 pools for each fixed value and for the
# per-window best of three (all chosen after the fact); per-window ratio of the fixed value 32 to the best
tot = {g: 0.0 for g in (8, 32, 128)}; tot["best"] = 0.0; ratio = []
for stem in PRIMARY + EXTRA + SENS:
    p2 = ROOT / f"results/window/retime2_conf1_{stem}.jsonl"
    if not p2.exists(): continue
    for r in (json.loads(l) for l in p2.open()):
        if r["kind"] != "window": continue
        t = {g: plan(r[f"Gc{g}"]) for g in (8, 32, 128)}; b = min(t.values())
        for g in t: tot[g] += t[g]
        tot["best"] += b; ratio.append(t[32] / b)
assert min(tot[8], tot[32], tot[128]) == tot[32], "G_c = 32 is not the best single value"
M.update(TimTotSecEight=f"{tot[8]:.0f}", TimTotSecThirtyTwo=f"{tot[32]:.0f}", TimTotSecOneTwentyEight=f"{tot[128]:.0f}",
         TimTotSecBest=f"{tot['best']:.0f}", TimFixedOverBestMed=f"{np.median(ratio):.2f}", TimFixedOverBestPNinety=f"{np.quantile(ratio, 0.9):.2f}",
         TimFixedOverBestMax=f"{max(ratio):.1f}", TimQueries=num(len(ratio)))
M["TimPerms"] = num(NPERM); M["TimFixedGc"] = "32"
(ROOT / "paper/generated/timing.tex").write_text("% generated by paper/scripts/make_timing_macros.py; do not edit\n" +
                                               "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in M.items()))
(ROOT / "results/analysis/timing_cells.json").write_text(json.dumps(cells, indent=1))
for k, v in M.items(): print(k, "=", v)
for c in cells:
    print(f"{c['stem'][:22]:22s} k={c['k']:2d} op {c['op_ms']:.3f}/{c['op_ms_stored']:.3f} main {c['main_ms']:.2f} kern {c['kern_ms']:.2f} best {c['best_ms']:.2f} "
          f"q main {qtxt(c['q_main'])} [{c['q_main']['p5']},{c['q_main']['p95']}] never {c['q_main']['never']:.2f} | kern {qtxt(c['q_kern'])} | best {qtxt(c['q_best'])} | orig {qtxt(c['q_orig'])} ({c['orig_ms']:.2f} ms)")
