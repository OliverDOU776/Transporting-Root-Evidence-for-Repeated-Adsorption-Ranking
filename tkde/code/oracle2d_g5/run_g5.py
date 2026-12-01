"""G5 (notes/PROTOCOL_window_v1.md Section 7a): independent 2D-arrangement oracle on the frozen confirmatory subset.
Subset: for each of the 8 primary pools (Section 2 order) and each k of the pool (ascending), the 9 shapes of the design
grid:20261128:8, one corner per shape c = rng.integers(8) with rng = numpy.random.default_rng(20261131) drawn in exactly that
order (pool, k, shape). Oracle: code/oracle2d/driver.phase_oracle, mode tight, default CMAX/LMAX, deadline 1200 s per case,
outputs under results/g5conf1/ (the oracle agent's results/oracle2d/ is not touched). Then compare: driver.phase_compare with
(a) the Python operator wop_core.window_labels and (b) the compiled operator wop_cpp.window_labels_cpp (injected under the
same name), each on the same C++ index; results/g5conf1/<tag>_py.json and <tag>_cpp.json.
Usage: run_g5.py <design seed> <subset seed> <out dir> list | oracle <pool 0-7> | compare <pool 0-7>
The confirmatory seeds (20261128 / 20261131) are refused unless notes/PLAN.md holds the FROZEN line of the current protocol sha.
Throwaway smoke: run_g5.py 4242 4243 results/g5smoke ..."""
import json, os, sys, types
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "code/oracle2d"), str(ROOT / "code/collapse"), str(ROOT / "code/window"), str(ROOT / "code/collapse_cpp")]
POOLS = [("nist", "CO2/CH4", 298, (1, 10, 50)), ("nist", "CO2/N2", 298, (1, 10, 50)), ("nist", "CO2/CH4", 273, (1, 10, 50)),
         ("nistm", "CH4/N2", 298, (1, 10, 50)), ("nistm", "CH4/N2", 273, (1, 10, 50)), ("nistm", "C2H6/C2H4", 298, (1, 10)),
         ("nistm", "C3H6/C3H8", 298, (1, 10)), ("cdftd", "CH4/N2", 298.15, (1, 10, 50))]


def frozen_ok():
    import hashlib, re
    h = hashlib.sha256((ROOT / "notes/PROTOCOL_window_v1.md").read_bytes()).hexdigest()
    return re.search(r"FROZEN .* sha256=" + h, (ROOT / "notes/PLAN.md").read_text()) is not None


def subset(dseed, sseed):
    from window_cmp import design
    D = design(f"grid:{dseed}:8"); byname = {w["name"]: w for w in D}; shapes = []
    for w in D:
        s = w["name"].rsplit("_c", 1)[0]
        if s not in shapes: shapes.append(s)
    rng = np.random.default_rng(sseed); out = []
    for pi, (src, fam, T, ks) in enumerate(POOLS):
        for k in ks:
            for s in shapes:
                c = int(rng.integers(8)); out.append((pi, k, byname[f"{s}_c{c}"]))
    return out


if __name__ == "__main__":
    dseed, sseed, OUT, cmd = int(sys.argv[1]), int(sys.argv[2]), str(ROOT / sys.argv[3]), sys.argv[4]
    if (dseed == 20261128 or sseed == 20261131) and not frozen_ok(): sys.exit("confirmatory seeds before the protocol freeze: refused")
    S = subset(dseed, sseed)
    if cmd == "list":
        for pi, k, w in S: print(pi, POOLS[pi][:3], k, w["name"])
        print(len(S), "cases"); sys.exit()
    pi = int(sys.argv[5]); src, fam, T, ks = POOLS[pi]
    import driver
    driver.OUT = OUT
    mine = [(k, w) for p, k, w in S if p == pi]
    for k, w in mine: driver.WINDOWS[w["name"]] = (w["P0"], w["P1"], w["y0"], w["y1"])
    if cmd == "oracle":
        for k, w in mine: driver.phase_oracle(src, fam, T, [w["name"]], [k], mode="tight", deadline=1200.0, clock="cpu")  # CPU-time deadline (2026-11-28)
    elif cmd == "compare":
        tg = driver.tag(src, fam, T); only = [f"{w['name']}_k{k}" for k, w in mine]
        for op in ("py", "cpp"):
            if op == "cpp":
                import wop_cpp
                fake = types.ModuleType("wop_core"); fake.window_labels = wop_cpp.window_labels_cpp; sys.modules["wop_core"] = fake
            driver.phase_compare(src, fam, T, mode="tight", only=only)
            os.replace(f"{OUT}/{tg}.json", f"{OUT}/{tg}_{op}.json")
            d = json.load(open(f"{OUT}/{tg}_{op}.json")); print(op, json.dumps(d.get("TOTAL", {k: v for k, v in d.items() if k != "cases"}))[:600], flush=True)
