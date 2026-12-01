"""Post hoc (after the tkde_r4 cold reviews, PLAN 2026-12-01): paired CPU-time ratio of the equal-probe-budget adaptive quadtree to the
operator, read from the frozen conf1 records (no new runs). adapt_tm.seconds = summed C++ label-probe thread CPU time of the quadtree
(code/collapse/window_cmp.py adaptive_budget: Python queue management and caching are not timed), operator time = exact.us.
Writes generated/diag4.tex (refuses to overwrite).
  AdRatioMed{One,Ten,Fifty}  primary medians per k;  AdRatioPTen/PNinety  pooled primary 10th/90th percentiles
  AdBudgetFull               primary windows (all k) whose quadtree used its whole n*^2 budget, of AdWindows"""
import glob, json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "paper/generated/diag4.tex"
if OUT.exists(): sys.exit(f"refusing to overwrite {OUT}")
roleN = {p["N"]: p["role"] for p in json.loads((ROOT / "results/analysis/conf1_cells.json").read_text()).values()}
recs = {}
for f in sorted(glob.glob(str(ROOT / "results/window/wcmp_conf1_*.jsonl"))):
    for line in open(f):
        r = json.loads(line)
        if r.get("kind") == "pool": head = r
        elif r.get("kind") == "window": recs[(head["source"], head["family"], int(head["T"]), r["window"]["name"], r["k"])] = (roleN[head["N"]], r)
assert len(recs) == 2520, len(recs)
rat = {1: [], 10: [], 50: []}; full = n = 0
for (s, fam, T, w, k), (role, r) in recs.items():
    if role != "primary": continue
    a, tm = r["adapt_tm"], r["ilat_tm"]
    rat[k].append(a["seconds"] / (r["exact"]["us"] * 1e-6)); n += 1; full += a["probes"] >= tm["n"] ** 2
assert [len(rat[k]) for k in (1, 10, 50)] == [576, 576, 432] and n == 1584
pooled = rat[1] + rat[10] + rat[50]
f2 = lambda x: f"{x:.2f}"
M = dict(AdRatioMedOne=f2(np.median(rat[1])), AdRatioMedTen=f2(np.median(rat[10])), AdRatioMedFifty=f2(np.median(rat[50])),
         AdRatioPTen=f2(np.percentile(pooled, 10)), AdRatioPNinety=f2(np.percentile(pooled, 90)),
         AdBudgetFull=f"{full:,}".replace(",", "{,}"), AdWindows=f"{n:,}".replace(",", "{,}"))
OUT.write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in M.items()))
print(OUT.read_text())
