"""Confirmatory window comparison -> per-cell endpoint summary, LaTeX macros and tables (protocol Section 6 endpoints).
Reads results/window/wcmp_conf1_*.jsonl (read only). Writes results/analysis/conf1_cells.json, paper/generated/results.tex,
paper/generated/tab_main.tex, paper/generated/tab_workloads.tex. Definitions follow notes/PROTOCOL_window_v1.md Section 6 and
code/analysis/summ_wcmp.py (time-matched sampler = ilat_tm; E5 excludes sweeps with unresolved > 0 or swap_guard > 0; seeded
order 20261128). Usage: python3 make_result_macros.py [--partial]   (--partial allows incomplete cells and marks them)"""
import json, math, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results/window"
GEN = ROOT / "paper/generated"
OUTJ = ROOT / "results/analysis/conf1_cells.json"
PARTIAL = "--partial" in sys.argv

# (source, family, T, display, macro tag, role); ks from the launcher
POOLS = [
    ("nist", "CO2/CH4", 298, r"CO$_2$/CH$_4$, 298\,K", "NCOCHf", "primary", (1, 10, 50)),
    ("nist", "CO2/N2", 298, r"CO$_2$/N$_2$, 298\,K", "NCONf", "primary", (1, 10, 50)),
    ("nist", "CO2/CH4", 273, r"CO$_2$/CH$_4$, 273\,K", "NCOCHt", "primary", (1, 10, 50)),
    ("nistm", "CH4/N2", 298, r"CH$_4$/N$_2$, 298\,K", "NCHNf", "primary", (1, 10, 50)),
    ("nistm", "CH4/N2", 273, r"CH$_4$/N$_2$, 273\,K", "NCHNt", "primary", (1, 10, 50)),
    ("nistm", "C2H6/C2H4", 298, r"C$_2$H$_6$/C$_2$H$_4$, 298\,K", "NCCe", "primary", (1, 10)),
    ("nistm", "C3H6/C3H8", 298, r"C$_3$H$_6$/C$_3$H$_8$, 298\,K", "NCCp", "primary", (1, 10)),
    ("cdftd", "CH4/N2", 298, r"cDFT CH$_4$/N$_2$, 298.15\,K", "DCHN", "primary", (1, 10, 50)),
    ("nist", "CO2/H2", 298, r"CO$_2$/H$_2$, 298\,K", "NCOH", "extra", (1, 10, 50)),
    ("nistm", "CH4/H2", 298, r"CH$_4$/H$_2$, 298\,K", "NCHH", "extra", (1, 10, 50)),
    ("nistm", "N2/O2", 298, r"N$_2$/O$_2$, 298\,K", "NNO", "extra", (1, 10)),
    ("nistm", "C3H8/CH4", 298, r"C$_3$H$_8$/CH$_4$, 298\,K", "NCCm", "extra", (1, 10)),
    ("cdft", "CH4/N2", 298, r"cDFT all structures, 298.15\,K", "DCHNall", "sensitivity", (1, 10, 50)),
]
NWIN = 72
KNAME = {1: "One", 10: "Ten", 50: "Fifty"}


def wilson(x, n, z=1.959963984540054):
    if n == 0:
        return (float("nan"), float("nan"))
    p = x / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def frac(L, key):
    L = [x for x in L if x is not None]
    return (sum(x[key] > 0 for x in L), len(L))


def cell(head, S):
    A = np.array([r["exact"]["labels"] for r in S]); uf = np.array([r["exact"]["underfill"] for r in S])
    op = np.array([r["exact"]["us"] for r in S])
    tm = [r["ilat_tm"] for r in S]; ad = [r["adapt_tm"] for r in S]; l129 = [r["ilat"]["129"] for r in S]
    e33 = [r["elat"]["33"] for r in S] if S[0].get("elat") else []
    so = [r["support_only"] for r in S]
    c = dict(windows=len(S), answers_total=int(A.sum()), answers_med=float(np.median(A)), answers_max=int(A.max()),
             single=int((A == 1).sum()), all_underfill=int((uf == A).sum()),
             witness_fail=int(sum(r["exact"]["witness_fail"] for r in S)), sweep_equal=int(sum(bool(r["sweep"]["equal"]) for r in S)),
             edge=int(sum(r["exact"]["below_zmin"] + r["exact"]["beyond"] for r in S)),
             ambiguous=int(sum(r["exact"]["ambiguous"] for r in S)),
             closure_gap_max=float(max(abs(r["exact"]["area_closure"] + r["exact"]["dropped_area"] + r["exact"]["tiny_area"]) for r in S)),
             point_range_fail=int(sum(r.get("point_range_fail", 0) for r in S)),
             sweep_flagged=int(sum(1 for r in S if r["sweep"].get("unresolved", 0) > 0 or (r["sweep"].get("swap_guard") or 0) > 0)),
             op_us_med=float(np.median(op)), op_us_p95=float(np.quantile(op, 0.95)), op_us_max=float(op.max()),
             lines_med=float(np.median([r["exact"]["lines"] for r in S])), faces_med=float(np.median([r["exact"]["faces"] for r in S])),
             pieces_med=float(np.median([r["exact"]["pieces"] for r in S])), predicates_med=float(np.median([r["exact"]["predicates"] for r in S])),
             n_tm_med=float(np.median([x["n"] for x in tm])))
    for name, L in (("tm", tm), ("ad", ad), ("l129", l129), ("e33", e33), ("so", so)):
        if not L:
            continue
        for key, lab in (("missing", "miss"), ("pw_missed", "pwfn"), ("cw_false", "cwfp")):
            x, n = frac(L, key); lo, hi = wilson(x, n)
            c[f"{name}_{lab}_x"] = x; c[f"{name}_{lab}_n"] = n; c[f"{name}_{lab}_lo"] = lo; c[f"{name}_{lab}_hi"] = hi
        c[f"{name}_share_missed"] = float(sum(x["missing"] for x in L) / max(A.sum(), 1))
    ma = np.array([x["missed_area"] for x in tm]); mm = np.array([x["missed_area_max"] for x in tm])
    c.update(tm_marea_med=float(np.median(ma)), tm_marea_p90=float(np.quantile(ma, 0.9)), tm_marea_max=float(ma.max()), tm_marea_single_max=float(mm.max()))
    # E5 reuse
    SE = [r for r in S if r["sweep"].get("unresolved", 0) == 0 and not (r["sweep"].get("swap_guard") or 0)]
    rng = np.random.default_rng(20261128); order = rng.permutation(len(SE))
    sav = np.array([SE[i]["sweep"]["seconds"] - SE[i]["sweep"].get("pre", 0.0) - SE[i]["exact"]["us"] * 1e-6 for i in order])
    cs = np.cumsum(sav); hit = np.flatnonzero(cs >= head["build_seconds"])
    c.update(e5_windows=len(SE), qstar=(int(hit[0]) + 1 if len(hit) else None), b_over_saving=float(head["build_seconds"] / max(sav.mean(), 1e-12)),
             sweep_ms_med=float(1e3 * np.median([r["sweep"]["seconds"] - r["sweep"].get("pre", 0.0) for r in S])),
             saving_ms_med=float(1e3 * np.median(sav)) if len(sav) else float("nan"))
    # E8 cutoff-driven, E9 cost to completeness, E10 T2 effect
    ex = [r["exact"] for r in S]
    c.update(e8_multi_win=int(sum(e["multi_faces"] > 0 for e in ex)), e8_answers_in_multi=float(sum(e["labels_in_multi"] for e in ex) / max(A.sum(), 1)))
    NL = sorted(int(n) for n in S[0]["ilat"]); comp = []
    for r in S:
        ok = [n for n in NL if r["ilat"][str(n)]["missing"] == 0]
        comp.append((ok[0], r["ilat"][str(ok[0])]["seconds"] / (r["exact"]["us"] * 1e-6)) if ok else (None, None))
    done = [x for x in comp if x[0]]
    c.update(e9_complete=len(done), e9_n_med=float(np.median([x[0] for x in done])) if done else float("nan"),
             e9_ratio_med=float(np.median([x[1] for x in done])) if done else float("nan"),
             e9_ratio_p90=float(np.quantile([x[1] for x in done], 0.9)) if done else float("nan"))
    if "t2_ablation" in S[0]:
        fr = np.array([r["t2_ablation"]["faces_all"] / max(r["t2_ablation"]["faces_rk"], 1) for r in S])
        c.update(e10_lines_rk_med=float(np.median([r["t2_ablation"]["lines_rk"] for r in S])),
                 e10_lines_all_med=float(np.median([r["t2_ablation"]["lines_all"] for r in S])),
                 e10_ratio_med=float(np.median(fr)), e10_ratio_p90=float(np.quantile(fr, 0.9)))
    return c


def query_bytes(stored, E, caps):
    """2026-12-01 (PLAN): the stored 'bytes' counted only the event abscissae (8E) and the left-end slab arrays LS, VS
    (8EL each). Report what a query reads: + right-end ordinates VSR (8EL = (stored - 8E)/2) + slab counts CNT (8E) + per-row
    identifier, inclusive rank, cap and support normal (a1, a2) of each row in R_K (40 bytes per cap)."""
    return stored + (stored - 8 * E) // 2 + 8 * E + 40 * caps


def load():
    out = {}
    for src, fam, T, disp, tag, role, ks in POOLS:
        f = RES / f"wcmp_conf1_{src}_{fam.replace('/', '')}_{T}.jsonl"
        rows = [json.loads(l) for l in f.open()] if f.exists() else []
        if not rows:
            if PARTIAL:
                continue
            sys.exit(f"missing {f}")
        head = rows[0]; R = [r for r in rows if r["kind"] == "window"]
        pool = dict(display=disp, tag=tag, role=role, N=head["N"], build_s=head["build_seconds"], events=head["events"],
                    caps=head["caps"], bytes=query_bytes(head["bytes"], head["events"], head["caps"]), near_tangent=head.get("near_tangent"), unresolved=head.get("unresolved"),
                    tie_junction=head.get("tie_junction"), cells={})
        for k in ks:
            S = [r for r in R if r["k"] == k]
            if len(S) != NWIN and not PARTIAL:
                sys.exit(f"{tag} k={k}: {len(S)} windows, expected {NWIN}")
            if S:
                pool["cells"][k] = cell(head, S) | dict(complete=len(S) == NWIN)
                # 2026-12-01 (tkde_r1 reviews, PLAN): the table's q* is the median over random window orders under the
                # deployable per-window rule (fixed G_c = 32, shortlist step charged; paper/scripts/make_timing_macros.py)
                tc = RES.parent / "analysis/timing_cells.json"
                if tc.exists():
                    m = [c for c in json.loads(tc.read_text()) if c["stem"] == f"{src}_{fam.replace('/', '')}_{T}" and c["k"] == k]
                    if m:
                        q = m[0]["q_main"]["med"]; pool["cells"][k]["qstar"] = None if q is None else int(round(q))
                    elif not PARTIAL:
                        sys.exit(f"timing cell missing for {tag} k={k}")
        out[tag] = pool
    return out


def f2(x):
    return f"{x:.2f}"


def pct(x, n):
    return f"{100 * x / n:.0f}" if n else "--"


def main():
    P = load()
    OUTJ.parent.mkdir(parents=True, exist_ok=True); OUTJ.write_text(json.dumps(P, indent=1, default=float))
    M = {}
    def put(name, val):
        M[name] = val
    prim = [p for p in P.values() if p["role"] == "primary"]; extra = [p for p in P.values() if p["role"] == "extra"]
    for grp, G in (("Prim", prim), ("Extra", extra)):
        cells = [(p, k, c) for p in G for k, c in p["cells"].items()]
        if not cells:
            continue
        put(f"Res{grp}Pools", str(len(G))); put(f"Res{grp}Cells", str(len(cells)))
        put(f"Res{grp}Windows", f"{sum(c['windows'] for _, _, c in cells):,}".replace(",", "{,}"))
        put(f"Res{grp}Answers", f"{sum(c['answers_total'] for _, _, c in cells):,}".replace(",", "{,}"))
        put(f"Res{grp}WitnessFail", str(sum(c["witness_fail"] for _, _, c in cells)))
        put(f"Res{grp}SweepUnequal", str(sum(c["windows"] - c["sweep_equal"] for _, _, c in cells)))
        put(f"Res{grp}Ambiguous", str(sum(c["ambiguous"] for _, _, c in cells)))
        put(f"Res{grp}SweepFlagged", str(sum(c["sweep_flagged"] for _, _, c in cells)))
        put(f"Res{grp}ClosureGapMax", "\\ensuremath{" + f"{max(c['closure_gap_max'] for _, _, c in cells):.0e}".replace("e-", "\\times 10^{-") + "}}")
        for k in (1, 10, 50):
            ck = [c for p, kk, c in cells if kk == k]
            if not ck:
                continue
            K = KNAME[k]
            e1 = [c["tm_miss_x"] / c["tm_miss_n"] for c in ck]
            put(f"Res{grp}EOneMin{K}", pct(min(e1), 1)); put(f"Res{grp}EOneMax{K}", pct(max(e1), 1))
            put(f"Res{grp}EOneMed{K}", pct(float(np.median(e1)), 1))
            put(f"Res{grp}EOneShareMed{K}", pct(float(np.median([c["tm_share_missed"] for c in ck])), 1))
            put(f"Res{grp}ETwoCells{K}", str(sum(c["tm_pwfn_x"] > 0 for c in ck)))
            put(f"Res{grp}EThreeCells{K}", str(sum(c["tm_cwfp_x"] > 0 for c in ck)))
            put(f"Res{grp}ETwoMax{K}", pct(max(c["tm_pwfn_x"] / c["tm_pwfn_n"] for c in ck), 1))
            put(f"Res{grp}EThreeMax{K}", pct(max(c["tm_cwfp_x"] / c["tm_cwfp_n"] for c in ck), 1))
            put(f"Res{grp}NstarMed{K}", f"{np.median([c['n_tm_med'] for c in ck]):.0f}")
            put(f"Res{grp}OpMsMed{K}", f"{np.median([c['op_us_med'] for c in ck]) / 1e3:.2f}")
            q = [c["qstar"] for c in ck]
            put(f"Res{grp}QstarNever{K}", str(sum(x is None for x in q)))
            qq = [x for x in q if x is not None]
            if qq:
                put(f"Res{grp}QstarMin{K}", str(min(qq))); put(f"Res{grp}QstarMax{K}", str(max(qq)))
            put(f"Res{grp}SoShareMed{K}", pct(1 - float(np.median([c["so_share_missed"] for c in ck])), 1))
            put(f"Res{grp}EnineRatioMed{K}", f"{np.median([c['e9_ratio_med'] for c in ck]):.1f}")
            if "e10_ratio_med" in ck[0]:
                put(f"Res{grp}ETenRatioMed{K}", f"{np.median([c['e10_ratio_med'] for c in ck]):.1f}")
        # ranges over all cells of the group (frozen-cutoff share missed; face reduction by cap relevance)
        so = [c["so_share_missed"] for _, _, c in cells]
        put(f"Res{grp}SoMissMin", pct(min(so), 1)); put(f"Res{grp}SoMissMax", pct(max(so), 1))
        er = [c["e10_ratio_med"] for _, _, c in cells if "e10_ratio_med" in c]
        if er: put(f"Res{grp}ETenRatioMin", f"{min(er):.1f}"); put(f"Res{grp}ETenRatioMax", f"{max(er):.1f}")
        put(f"Res{grp}QstarNeverAll", str(sum(c["qstar"] is None for _, _, c in cells)))
        pools = {id(p): p for p, _, _ in cells}.values()
        put(f"Res{grp}BuildSMin", f"{min(p['build_s'] for p in pools):.2f}"); put(f"Res{grp}BuildSMax", f"{max(p['build_s'] for p in pools):.2f}")
        put(f"Res{grp}MBMax", f"{max(p['bytes'] for p in pools) / 1e6:.1f}")
    lines = ["% generated by paper/scripts/make_result_macros.py from results/window/wcmp_conf1_*.jsonl; do not edit"]
    if PARTIAL:
        lines.append("% PARTIAL: some cells incomplete; do not use for the paper")
    lines += [f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in M.items()]
    GEN.mkdir(parents=True, exist_ok=True); (GEN / "results.tex").write_text("\n".join(lines) + "\n")
    # Table: main results per pool x k
    T = [r"% generated by paper/scripts/make_result_macros.py; do not edit",
         r"\begin{tabular}{@{}llrrrrrrr@{}}", r"\toprule",
         r"Pool & $k$ & $|\mathcal{A}|$ med (max) & $n^*$ & miss.\ sets & PW FN & CW FP & $t_{\mathrm{op}}$ (ms) & $q^*$ \\", r"\midrule"]
    for role in ("primary", "extra"):
        G = [p for p in P.values() if p["role"] == role]
        if role == "extra" and G:
            T.append(r"\midrule")
        for p in G:
            for j, (k, c) in enumerate(sorted(p["cells"].items())):
                name = p["display"] if j == 0 else ""
                miss = f"{pct(c['tm_miss_x'], c['tm_miss_n'])}\\%"; pw = f"{pct(c['tm_pwfn_x'], c['tm_pwfn_n'])}\\%"; cw = f"{pct(c['tm_cwfp_x'], c['tm_cwfp_n'])}\\%"
                q = str(c["qstar"]) if c["qstar"] else "$>$72"
                star = "" if c["complete"] else "$^\\dagger$"
                T.append(f"{name} & {k}{star} & {c['answers_med']:.0f} ({c['answers_max']}) & {c['n_tm_med']:.0f} & {miss} & {pw} & {cw} & {c['op_us_med'] / 1e3:.2f} & {q} \\\\")
    T += [r"\bottomrule", r"\end{tabular}"]
    (GEN / "tab_main.tex").write_text("\n".join(T) + "\n")
    W = [r"% generated by paper/scripts/make_result_macros.py; do not edit", r"\begin{tabular}{@{}lrrrr@{}}", r"\toprule",
         r"Pool & $N$ & events & index (MB) & build (s) \\", r"\midrule"]
    for role in ("primary", "extra"):
        G = [p for p in P.values() if p["role"] == role]
        if role == "extra" and G:
            W.append(r"\midrule")
        for p in G:
            W.append(f"{p['display']} & " + f"{p['N']:,} & {p['events']:,} & {p['bytes'] / 1e6:.2f} & {p['build_s']:.2f} \\\\".replace(",", "{,}"))
    W += [r"\bottomrule", r"\end{tabular}"]
    (GEN / "tab_workloads.tex").write_text("\n".join(W) + "\n")
    print(f"{len(M)} macros; cells:", {t: {k: (c['windows'], c['complete']) for k, c in p['cells'].items()} for t, p in P.items()})


if __name__ == "__main__":
    main()
