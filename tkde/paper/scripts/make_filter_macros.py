"""Macros for the floating-point filter of the index (generated/filter.tex). Reads the FILT_DIAG probes, which compare the
binary64 comparison quantity D = ln v_i - ln v_j with a binary128 evaluation over every comparison of a build:
  results/window/v7j/filter_probe.json   13 pools (index arrays of v7j and the installed v7k are bit-identical on all 13 pools,
                                         results/window/v7k/hash_regress_v7j_v7k.json, asserted below)
  results/window/v7j/fprobe_antoine.json 18 Antoine rosters of a design with seed 4242 (not the confirmatory windows)
  results/window/v7h/fprobe_synth_*.json, results/window/v7i/fprobe_synth_*_1e6.json  synthetic pools 1e4 to 1e6 rows
The threshold FILT = 1e-11 is a chosen value; these probes measure its margin, they do not prove a bound.
Usage: python3 -B make_filter_macros.py"""
import json, math, re
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]; RW = ROOT / "results/window"
FILT = float(re.search(r"#define FILT_VAL ([0-9.eE+-]+)", (ROOT / "code/collapse_cpp/cindex.cpp").read_text()).group(1))
reg = json.loads((RW / "v7k/hash_regress_v7j_v7k.json").read_text())
assert reg["all_identical"] and len(reg["pools"]) == 13, "probed arrays must equal the installed library's"
P = json.loads((RW / "v7j/filter_probe.json").read_text()); assert len(P) == 13
pool_err = max(v["diag"]["maxerr"] for v in P.values()); pool_n = sum(v["diag"]["n"] for v in P.values())
pool_dd = max(v["diag"]["dd_vs_binary128"] for v in P.values())
assert all(v["diag"]["unresolved"] == 0 and v["diag"]["near_tangent"] == 0 for v in P.values())
A = json.loads((RW / "v7j/fprobe_antoine.json").read_text()); ant_err = max(r["maxerr"] for r in A); ant_n = sum(r["n"] for r in A)
S = []
for f in sorted((RW / "v7h").glob("fprobe_synth_*.json")) + sorted((RW / "v7i").glob("fprobe_synth_*_1e6.json")):
    S += json.loads(f.read_text())
syn_err = max(r["maxerr"] for r in S); syn_n = sum(r["n"] for r in S); syn_Nmax = max(r["N"] for r in S)
allmax = max(pool_err, ant_err, syn_err)
# every suite: no unresolved or near-tangent comparison; double-double vs binary128 over all suites (2026-12-01)
assert all(r["unresolved"] == 0 and r["near_tangent"] == 0 for r in A + S)
dd_all = max(pool_dd, max(r["dd_vs_binary128"] for r in A), max(r["dd_vs_binary128"] for r in S))


def sci(x, d=1):
    e = int(math.floor(math.log10(abs(x)))); m = x / 10 ** e
    return "\\ensuremath{" + (f"{m:.{d}f}\\times 10^{{{e}}}" if d or round(m) != 1 else f"10^{{{e}}}") + "}"

def sci_up(x, d=1):
    """upper bounds ("at most", "within"): mantissa rounded UP (PLAN 2026-12-01; 5.23e-10 had been printed as <= 5.2e-10)."""
    if x == 0: return "0"
    e = int(math.floor(math.log10(abs(x)))); m = math.ceil(abs(x) / 10 ** e * 10 ** d - 1e-9) / 10 ** d
    if m >= 10: m, e = m / 10, e + 1
    return "\\ensuremath{" + f"{m:.{d}f}\\times 10^{{{e}}}" + "}"



def num(x): return f"{x:,}".replace(",", "{,}")


M = dict(FiltThreshold=sci(FILT, 0), FiltPoolMaxErr=sci_up(pool_err), FiltPoolComparisons=num(pool_n),
         FiltPoolMarginX=num(int(FILT / pool_err)), FiltDDvsQuad=sci_up(dd_all), FiltAntMaxErr=sci_up(ant_err),
         FiltAntComparisons=num(ant_n), FiltSynthMaxErr=sci_up(syn_err), FiltSynthComparisons=num(syn_n), FiltSynthNMax=num(syn_Nmax),
         FiltAllMarginX=num(int(FILT / allmax)))
(ROOT / "paper/generated/filter.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in M.items()))
for k, v in M.items(): print(k, "=", v)
