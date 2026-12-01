"""Granderath et al. (MSDE 2026, doi 10.1039/d6me00066e; Zenodo 21132903) CoRE MOF 2025 cDFT unary CH4 and N2 isotherms,
298.15 K, pore blocking. Curation (declared before any ranking run): keep converged points only; pressure Pa -> bar; loading
mol/kg = mmol/g; drop points with non-positive pressure or loading; require strictly increasing pressure after exact-duplicate
removal (curves with a disagreeing duplicate are dropped) and >= 6 points per gas. Non-monotone loadings are kept (the
methods do not assume monotone loading). Pairs: (CH4 curve, N2 curve) of the same structure ID. Output:
data/processed_granderath/cdft_ch4n2.json and cdft_inventory.json. Reads the zip read-only."""
import hashlib, json, math, re, zipfile, collections
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
ZIP = ROOT / "data/raw/zenodo21132903_granderath_cdft/CoRE_MOF_cDFT_isotherms.zip"
pat = re.compile(r"cDFT_CoRE_MOF_isotherms/(.+)_(methane|nitrogen)_1\.0_298\.15K_poreblocking\.json$")
zf = zipfile.ZipFile(ZIP); reasons = collections.Counter(); cur = {}
for name in zf.namelist():
    m = pat.match(name)
    if not m:
        reasons["name_pattern"] += 1; continue
    sid, gas = m.group(1), m.group(2)
    d = json.loads(zf.read(name))
    P = d.get("pressure [Pa]"); L = d.get("loading [mol/kg]"); C = d.get("convergence")
    if not P or not L or C is None or len(L) != 1 or len(L[0]) != len(P) or len(C) != len(P):
        reasons["schema"] += 1; continue
    pts = [(float(p) / 1e5, float(q)) for p, q, c in zip(P, L[0], C) if c]
    pts = [(p, q) for p, q in pts if math.isfinite(p) and math.isfinite(q) and p > 0 and q > 0]
    merged = {}; bad = False
    for p, q in pts:
        if p in merged and merged[p] != q: bad = True; break
        merged[p] = q
    if bad: reasons["duplicate_disagreement"] += 1; continue
    p = sorted(merged); q = [merged[v] for v in p]
    if len(p) < 6: reasons[f"too_few_points_{gas}"] += 1; continue
    cur[(sid, gas)] = {"id": f"{sid}_{gas}", "structure": sid, "gas": "CH4" if gas == "methane" else "N2", "temperature": 298.15, "p": p, "q": q,
                       "source": name, "henry_coefficient_mol_per_kg_Pa": (d.get("henry_coefficient [mol/kgPa]") or [None])[0]}
ids = sorted({s for s, g in cur if (s, "methane") in cur and (s, "nitrogen") in cur})
curves = []; pairs = []
for s in ids:
    a = len(curves); curves.append(cur[(s, "methane")]); b = len(curves); curves.append(cur[(s, "nitrogen")])
    pairs.append({"id": s, "i": a, "j": b, "family": "CH4/N2", "temperature": 298.15, "material": s})
dest = ROOT / "data/processed_granderath"; dest.mkdir(exist_ok=True)
out = dest / "cdft_ch4n2.json"; out.write_text(json.dumps({"dataset": "Granderath et al. 2026 CoRE MOF 2025 cDFT (Zenodo 21132903)", "zip_sha256": hashlib.sha256(ZIP.read_bytes()).hexdigest(),
                                                           "curves": curves, "pairs": pairs, "units": {"pressure": "bar", "loading": "mmol/g"}}, separators=(",", ":")))
import numpy as np
npts = {g: [len(c["p"]) for c in curves if c["gas"] == g] for g in ("CH4", "N2")}; pmax = {g: [c["p"][-1] for c in curves if c["gas"] == g] for g in ("CH4", "N2")}
pmin = {g: [c["p"][0] for c in curves if c["gas"] == g] for g in ("CH4", "N2")}
nonmono = sum(any(np.diff(c["q"]) < 0) for c in curves)
inv = {"curated_curves": len(cur), "pairs": len(pairs), "exclusions": dict(reasons), "nonmonotone_curves": int(nonmono),
       **{f"{g}_points_p10_p50_p90": list(np.percentile(npts[g], [10, 50, 90])) for g in npts},
       **{f"{g}_pmin_bar_p50": float(np.median(pmin[g])) for g in pmin}, **{f"{g}_pmax_bar_p10_p50": list(np.percentile(pmax[g], [10, 50])) for g in pmax},
       "output_sha256": hashlib.sha256(out.read_bytes()).hexdigest()}
(dest / "cdft_inventory.json").write_text(json.dumps(inv, indent=2)); print(json.dumps(inv, indent=2))
