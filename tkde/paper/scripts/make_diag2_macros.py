"""Macros for the W9c consistency repairs (PLAN 2026-12-01, after the discuss/r14_consistency read), written to generated/diag2.tex.
Reads (read only): results/analysis/conf1_cells.json (per-pool cells, written by make_result_macros.py) and
results/window/v7j/filter_probe.json (binary64 vs binary128 comparison errors, as in make_filter_macros.py).
  PlanUnequalAll   label-set differences between the global-index operator and the per-window plan over ALL adsorption
                   queries (primary + additional NIST + all-structure cDFT sensitivity), asserted to sum to 2,520 queries
  SensWitnessFail / SensAnswers   witness re-solves on the sensitivity pool
  DchnTmMissFifty  equal-cost misses at k = 50 on the primary deduplicated cDFT pool (of 72 windows); k = 1 and 10 asserted
                   equal to the all-structure sensitivity pool's
  FiltPoolMarginFloor  a lower bound on the measured comparison margin consistent with the displayed (rounded-up) error:
                   threshold / displayed error, asserted <= the raw margin
Refuses to overwrite. Usage: python3 -B make_diag2_macros.py"""
import json, math, re, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "paper/generated/diag2.tex"
if OUT.exists(): sys.exit(f"refusing to overwrite {OUT}")
def num(n): return f"{int(n):,}".replace(",", "{,}")
P = json.loads((ROOT / "results/analysis/conf1_cells.json").read_text())
tot = {}
for p in P.values():
    t = tot.setdefault(p["role"], [0, 0, 0, 0])
    for c in p["cells"].values():
        t[0] += c["windows"]; t[1] += c["windows"] - c["sweep_equal"]; t[2] += c["witness_fail"]; t[3] += c["answers_total"]
assert set(tot) == {"primary", "extra", "sensitivity"}, tot
assert (tot["primary"][0], tot["extra"][0], tot["sensitivity"][0]) == (1584, 720, 216), tot
assert sum(t[0] for t in tot.values()) == 2520
unequal = sum(t[1] for t in tot.values())
d, s = P["DCHN"]["cells"], P["DCHNall"]["cells"]
assert all(d[k]["tm_miss_n"] == 72 and s[k]["tm_miss_n"] == 72 for k in ("1", "10", "50"))
assert d["1"]["tm_miss_x"] == s["1"]["tm_miss_x"] and d["10"]["tm_miss_x"] == s["10"]["tm_miss_x"]
FILT = float(re.search(r"#define FILT_VAL ([0-9.eE+-]+)", (ROOT / "code/collapse_cpp/cindex.cpp").read_text()).group(1))
F = json.loads((ROOT / "results/window/v7j/filter_probe.json").read_text()); assert len(F) == 13
pool_err = max(v["diag"]["maxerr"] for v in F.values())
m, e = f"{pool_err:.1e}".split("e"); shown = float(f"{m}e{e}")
if shown < pool_err: shown = (float(m) + 0.1) * 10 ** int(e)  # same rounding up as make_filter_macros.sci_up
floor = int(FILT / shown + 1e-9)
assert floor <= FILT / pool_err, (floor, FILT / pool_err)
M = dict(PlanUnequalAll=str(unequal), SensWitnessFail=str(tot["sensitivity"][2]), SensAnswers=num(tot["sensitivity"][3]),
         DchnTmMissFifty=str(d["50"]["tm_miss_x"]), FiltPoolMarginFloor=str(floor))
OUT.write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in M.items()))
print(OUT.read_text(), "raw margin", FILT / pool_err, "shown err", shown)
