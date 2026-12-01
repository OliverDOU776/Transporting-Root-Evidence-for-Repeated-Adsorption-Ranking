"""Macros for the W10 repairs (PLAN 2026-12-01, after the tkde_r3 cold reviews and the calibration anchors), written to
generated/diag3.tex. Reads (read only): results/window/wcmp_conf1_*.jsonl (frozen confirmatory records),
results/analysis/conf1_cells.json (pool roles), results/analysis/plan_status_r3.jsonl (read-only per-window plan rerun,
scripts/diag_plan_status.py), results/g5conf1/oracle/*_tight.json (independent oracle).
  TmRatio*        measured equal-cost lattice time / operator time (same record), primary medians per k and pooled P10/P90
  OrcTmMiss*      equal-cost lattice misses of a set >= 0.1% of the (ln P, y) window on the oracle-completed cases, and on all
                  primary windows (AllTmMiss*)
  GFiveUnresBands unresolved crossing bands reported by the oracle on completed cases
  Stat*           status per plan with contact counts in RESOLVED (near-tangent, tie-junction in the build the answer reads)
Refuses to overwrite. Usage: python3 -B make_diag3_macros.py"""
import json, glob, math, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "paper/generated/diag3.tex"
if OUT.exists(): sys.exit(f"refusing to overwrite {OUT}")
def num(n): return f"{int(n):,}".replace(",", "{,}")
def sci_up(x):
    m, e = f"{x:.1e}".split("e"); m = float(m); e = int(e)
    if m * 10 ** e < x: m = round(m + 0.1, 1)
    if m >= 10: m, e = m / 10, e + 1
    return f"\\ensuremath{{{m:.1f}\\times 10^{{{e}}}}}"
def f2(x): return f"{x:.2f}"
roleN = {p["N"]: p["role"] for p in json.loads((ROOT / "results/analysis/conf1_cells.json").read_text()).values()}
recs = {}; heads = {}
for f in sorted(glob.glob(str(ROOT / "results/window/wcmp_conf1_*.jsonl"))):
    for line in open(f):
        r = json.loads(line)
        if r.get("kind") == "pool": head = r; heads[Path(f).name] = r
        elif r.get("kind") == "window": recs[(head["source"], head["family"], int(head["T"]), r["window"]["name"], r["k"])] = (roleN[head["N"]], Path(f).name, r)
assert len(recs) == 2520
# equal-cost lattice time ratio (primary)
rat = {1: [], 10: [], 50: []}; miss_all = {1: [0, 0], 10: [0, 0], 50: [0, 0]}
for (s, fam, T, w, k), (role, fn, r) in recs.items():
    if role != "primary": continue
    rat[k].append(r["ilat_tm"]["seconds"] / (r["exact"]["us"] * 1e-6))
    miss_all[k][0] += r["ilat_tm"]["missed_area_max"] >= 1e-3; miss_all[k][1] += 1
pooled = np.concatenate([rat[k] for k in rat]); assert len(pooled) == 1584
assert [miss_all[k] for k in (1, 10, 50)] == [[29, 576], [61, 576], [41, 432]], miss_all  # = ResPrimTmMissMilli* of results2.tex
# oracle-completed subset
orc = {1: [0, 0], 10: [0, 0], 50: [0, 0]}; unres = 0; ncase = 0; nint = 0
for f in sorted(glob.glob(str(ROOT / "results/g5conf1/oracle/*_tight.json"))):
    o = json.loads(open(f).read()); ncase += 1
    if o.get("intractable"): nint += 1; continue
    unres += o["xing"]["finder_stats"]["unresolved"]
    role, fn, r = recs[(o["src"], o["fam"], int(float(o["T"])), o["window"], o["k"])]; assert role == "primary"
    orc[o["k"]][0] += r["ilat_tm"]["missed_area_max"] >= 1e-3; orc[o["k"]][1] += 1
assert ncase == 198 and nint == 7 and sum(v[1] for v in orc.values()) == 191, (ncase, nint, orc)
om = sum(v[0] for v in orc.values()); am = sum(v[0] for v in miss_all.values())
# status per plan with contact counts
plan = [json.loads(l) for l in open(ROOT / "results/analysis/plan_status_r3.jsonl")]; assert len(plan) == 2520
res = {"global": {}, "plan": {}}; dmax = gmax = 0.0; last_slab = empty = 0
for p in plan:
    s_, fam, T_ = heads[p["pool"]]["source"], heads[p["pool"]]["family"], int(heads[p["pool"]]["T"])
    role, fn, r = recs[(s_, fam, T_, p["window"], p["k"])]; h = heads[fn]
    assert p["n_labels"] == r["exact"]["labels"] and r["sweep"]["equal"]
    if p.get("shortlist", 0) == 0: ok = True; empty += 1; assert role == "primary"
    else:
        assert p["below_zmin"] == 0 and p["ambiguous"] == 0 and p["unresolved"] == 0 and p["swap_guard"] == 0 and abs(p["g"]) <= 1e-12
        assert p["beyond"] == 0 or math.isfinite(p["T"]); last_slab += p["beyond"] > 0
        ok = p["near_tangent"] == 0 and p["tie_junction"] == 0
        dmax = max(dmax, p["D"]); gmax = max(gmax, abs(p["g"]))
    res["plan"].setdefault(role, [0, 0]); res["plan"][role][0] += ok; res["plan"][role][1] += 1
    e = r["exact"]; assert e["below_zmin"] == 0 and e["beyond"] == 0 and e["ambiguous"] == 0
    gok = (h["near_tangent"] or 0) == 0 and (h["tie_junction"] or 0) == 0 and (h["unresolved"] or 0) == 0
    res["global"].setdefault(role, [0, 0]); res["global"][role][0] += gok; res["global"][role][1] += 1
for pl in ("global", "plan"):
    assert res[pl]["primary"] == [1584, 1584] and res[pl]["sensitivity"] == [216, 216], res
gdisc = max(r["exact"]["dropped_area"] + r["exact"]["tiny_area"] for _, _, r in recs.values())
ggap = max(abs(r["exact"]["area_closure"] + r["exact"]["dropped_area"] + r["exact"]["tiny_area"]) for _, _, r in recs.values())
M = dict(TmRatioMedOne=f2(np.median(rat[1])), TmRatioMedTen=f2(np.median(rat[10])), TmRatioMedFifty=f2(np.median(rat[50])),
         TmRatioPTen=f2(np.percentile(pooled, 10)), TmRatioPNinety=f2(np.percentile(pooled, 90)),
         OrcTmMissOne=f"{orc[1][0]}/{orc[1][1]}", OrcTmMissTen=f"{orc[10][0]}/{orc[10][1]}", OrcTmMissFifty=f"{orc[50][0]}/{orc[50][1]}",
         OrcTmMiss=str(om), OrcTmMissPct=f"{100 * om / 191:.1f}", AllTmMiss=str(am), AllTmMissPct=f"{100 * am / 1584:.1f}",
         GFiveUnresBands=str(unres),
         StatExtraResGlob=str(res["global"]["extra"][0]), StatExtraResPlan=str(res["plan"]["extra"][0]),
         StatExtraIncGlob=str(res["global"]["extra"][1] - res["global"]["extra"][0]),
         StatExtraIncPlan=str(res["plan"]["extra"][1] - res["plan"]["extra"][0]),
         StatPlanDMax=sci_up(dmax), StatPlanGapMax=sci_up(gmax), StatDMaxBoth=sci_up(max(dmax, gdisc)), StatGapMaxBoth=sci_up(max(gmax, ggap)),
         StatPlanLastSlab=num(last_slab), StatPlanEmpty=str(empty))
OUT.write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in M.items()))
print(OUT.read_text()); print("global disc", gdisc, "gap", ggap, "plan", dmax, gmax, res)
