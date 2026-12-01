"""Post hoc (2026-11-28): do the operator's per-answer AREAS agree with the independent 2D-arrangement oracle?
The confirmatory oracle comparison (code/oracle2d_g5/run_g5.py, driver.phase_compare) compared label sets only. This script
reads the stored oracle outputs (results/g5conf1/oracle/*_tight.json), reruns the compiled operator on the same C++ index and
window (want_area=True, feed-space areas) and compares area shares of the window for every answer. Nothing under code/ is
changed; run with python -B. Output: results/analysis/g5_area_agree.json.
Usage: python -B paper/scripts/g5_area_agree.py"""
import json, os, sys, glob, time
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "code/oracle2d"), str(ROOT / "code/collapse"), str(ROOT / "code/window"), str(ROOT / "code/collapse_cpp")]
import driver
from ocore import Pool2
from cindex_cpp import CppIndex
from wop_cpp import window_labels_cpp
POOLS = [("nist", "CO2/CH4", 298), ("nist", "CO2/N2", 298), ("nist", "CO2/CH4", 273), ("nistm", "CH4/N2", 298),
         ("nistm", "CH4/N2", 273), ("nistm", "C2H6/C2H4", 298), ("nistm", "C3H6/C3H8", 298), ("cdftd", "CH4/N2", 298.15)]
OUT = ROOT / "results/analysis/g5_area_agree.json"
res = {}
for src, fam, T in POOLS:
    tg = driver.tag(src, fam, T)
    files = sorted(glob.glob(str(ROOT / f"results/g5conf1/oracle/{tg}_*_tight.json")))
    if not files: continue
    curves, pairs = driver.W.load_pool(src, fam, T)
    P = Pool2(curves, pairs); Pl = driver.W.Pool(curves, pairs)
    cx = CppIndex(Pl, 50, 1e-7, 1.0001 * float(np.max(P.U)), 128)
    cases = []
    for f in files:
        orc = json.load(open(f))
        if orc.get("intractable"): continue
        k = orc["k"]; Q = [tuple(q) for q in orc["Q"]]; AQo = orc["areaQ"]
        O = {tuple(driver.norm_label(a["ans"])): a["area"] / AQo for a in orc["answers"]}
        labels, wit, st = window_labels_cpp(cx, Q, k, want_area=True)
        AQ = st["area_Q"][0]
        A = {tuple(driver.norm_label(l)): st["area"][l][0] / AQ for l in labels}
        both = sorted(set(O) & set(A), key=str)
        d = np.array([abs(O[l] - A[l]) for l in both]) if both else np.zeros(0)
        r = np.array([abs(O[l] - A[l]) / O[l] for l in both if O[l] >= 1e-6]) if both else np.zeros(0)
        cases.append(dict(case=os.path.basename(f), k=k, n_oracle=len(O), n_op=len(A), n_both=len(both),
                          oracle_only_area=float(sum(O[l] for l in set(O) - set(A))),
                          op_only_area=float(sum(A[l] for l in set(A) - set(O))),
                          max_abs=float(d.max()) if len(d) else 0.0, max_rel_ge1e6=float(r.max()) if len(r) else 0.0,
                          areaQ_rel=abs(AQ - AQo) / AQo))
    res[tg] = cases
    print(tg, len(cases), "cases; max abs share diff", max(c["max_abs"] for c in cases), "max rel (>=1e-6)",
          max(c["max_rel_ge1e6"] for c in cases), "max oracle-only area", max(c["oracle_only_area"] for c in cases), flush=True)
allc = [c for v in res.values() for c in v]
summ = dict(cases=len(allc), answers=sum(c["n_both"] for c in allc), max_abs=max(c["max_abs"] for c in allc),
            max_rel_ge1e6=max(c["max_rel_ge1e6"] for c in allc), max_oracle_only_area=max(c["oracle_only_area"] for c in allc),
            max_op_only_area=max(c["op_only_area"] for c in allc), max_areaQ_rel=max(c["areaQ_rel"] for c in allc),
            run_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
print(json.dumps(summ))
OUT.parent.mkdir(parents=True, exist_ok=True); json.dump(dict(summary=summ, pools=res), open(OUT, "w"), indent=1)
