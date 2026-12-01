"""Hazard family for the C++ index on PWL tables (cascade folding and inclusive-cap ranks), extending fixture C.
Rows (Henry / two-segment tables; v_j(z) = p_b(H_a(z))):
  row 1: a Henry 1, b q = p to p = 1 then slope s;  row 2: a Henry 1, b Henry 1/1.5 (v = 1.5 z)
  rows 1/2 cross at z* solving pi_b(1.5 z*) = z* (50-digit Decimal bisection)
  row 0: v = 1000 z with cap U0 = z* (1 + n 2^-52), n in {-1351, -901, -450, 0, 450, 901, 1351}  ("cap then crossing" for n < 0)
  capcap variant adds row 3: v = 800 z with cap U3 = U0 (1 + m 2^-52), m in {-901, 0, 901}
For each pool, K in {2, 3, 5} (capcap: 3, 5) and k in {1, 2, 3} (k <= K): the C++ window operator over the C++ index, against the
independent exact engine (code/window/wcore.engine): (i) every label is the engine's top-k at its witness; (ii) every top-k set the
engine finds on a 129 x 129 lattice of the window is a label (missing); windows are chosen so that every lattice label covers
positive area. Positive control: the archived first-z source cindex_v2_firstz.cpp compiled into a scratch library.
Usage: test_cpp_hazard.py <out.json> [scratch_dir]"""
import importlib, json, shutil, subprocess, sys
from decimal import Decimal as Dm, getcontext
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; CPP = HERE.parent / "collapse_cpp"
sys.path[:0] = [str(HERE), str(HERE.parent / "window"), str(CPP)]
import wcore as W  # noqa: E402
from window_run import labels_from_scores  # noqa: E402
getcontext().prec = 50
OFFS = (-1351, -901, -450, 0, 450, 901, 1351)
WINS = [(6.0, 11.0, 0.25, 0.75), (7.5, 10.5, 0.30, 0.60), (5.5, 9.5, 0.40, 0.90)]  # P0, P1, y0, y1


def zstar(s):  # pi_b(p) = p (p <= 1), 1 + (1 - s) ln p + s (p - 1) (p > 1); solve pi_b(1.5 z) = z on (2, 40)
    lo, hi = Dm(2), Dm(40); s = Dm(str(s))
    for _ in range(220):
        m = (lo + hi) / 2; p = Dm("1.5") * m; g = 1 + (1 - s) * p.ln() + s * (p - 1) - m
        if g > 0: lo = m
        else: hi = m
    return float((lo + hi) / 2)


def pool(s, n, m=None):
    zs = zstar(s); U0 = zs * (1 + n * 2.0 ** -52)
    cur = [dict(p=[U0], q=[U0]), dict(p=[1e5], q=[100.0]),                       # row 0: v = 1000 z, cap U0
           dict(p=[100.0], q=[100.0]), dict(p=[1.0, 100.0], q=[1.0, 1.0 + s * 99.0]),  # row 1
           dict(p=[100.0], q=[100.0]), dict(p=[1000.0], q=[1000.0 / 1.5])]          # row 2: v = 1.5 z
    pr = [[0, 1], [2, 3], [4, 5]]
    if m is not None:
        U3 = U0 * (1 + m * 2.0 ** -52); cur += [dict(p=[U3], q=[U3]), dict(p=[1e5], q=[125.0])]; pr.append([6, 7])  # row 3: v = 800 z
    return cur, np.array(pr, np.int64), zs, U0


def quad(P0, P1, y0, y1):
    return [(P0 * y0, P0 * (1 - y0)), (P0 * y1, P0 * (1 - y1)), (P1 * y1, P1 * (1 - y1)), (P1 * y0, P1 * (1 - y0))]


def run(libdir, tag, truth_cache):
    sys.path.insert(0, str(libdir)); cm = importlib.import_module("cindex_cpp"); importlib.reload(cm); sys.path.pop(0)
    from wop_cpp import window_labels_cpp
    import wop_cpp; wop_cpp._cache.clear()
    res = []; tot = dict(cases=0, failing=0, missing=0, witness_fail=0)
    configs = [(s, n, None) for s in (0.5, 0.3) for n in OFFS] + [(0.5, 0, m) for m in (-901, 0, 901)] + [(0.5, 901, m) for m in (-901, 901)]
    for s, n, m in configs:
        cur, pr, zs, U0 = pool(s, n, m); Pl = W.Pool(cur, pr); N = Pl.N; e = W.engine(Pl)
        for K in ((3, 5) if m is not None else (2, 3, 5)):
            cx = cm.CppIndex(Pl, K, 1e-7, 150.0, 128)
            for wi, (P0, P1, y0, y1) in enumerate(WINS):
                key = (s, n, m, wi)
                if key not in truth_cache:
                    LP, Y = np.meshgrid(np.linspace(np.log(P0), np.log(P1), 129), np.linspace(y0, y1, 129), indexing="ij")
                    S, _ = e.batch_scores(np.exp(LP.ravel()), Y.ravel(), warm=0); truth_cache[key] = S
                S = truth_cache[key]
                for k in range(1, min(K, 3) + 1):
                    lab, wit, st = window_labels_cpp(cx, quad(P0, P1, y0, y1), k)
                    lat = labels_from_scores(S, N, k); latset = set(lat)
                    WP = np.array([wit[l][0] + wit[l][1] for l in lab]); WY = np.array([wit[l][0] for l in lab]) / WP
                    Sw, _ = e.batch_scores(WP, WY, warm=0); wl = labels_from_scores(Sw, N, k)
                    wfail = [list(map(str, l)) for a, l in zip(wl, lab) if a != l]; miss = [list(map(str, l)) for l in latset - lab]
                    area = {str(l): lat.count(l) / len(lat) for l in latset}
                    r = dict(s=s, n=n, m=m, K=K, window=wi, k=k, zstar=zs, U0=U0, labels=sorted(map(str, lab)), lattice=area, missing=miss, witness_fail=wfail,
                             events=len(cx.B), R=cx.R.tolist(), Rrank=cx.Rrank.tolist(), fail=bool(miss or wfail))
                    res.append(r); tot["cases"] += 1; tot["failing"] += r["fail"]; tot["missing"] += len(miss); tot["witness_fail"] += len(wfail)
        e.close()
    print(tag, json.dumps(tot), flush=True)
    return dict(total=tot, cases=res)


if __name__ == "__main__":
    out = Path(sys.argv[1]); scratch = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "results/window/hazard_oldlib"
    scratch.mkdir(parents=True, exist_ok=True); shutil.copy(CPP / "cindex_cpp.py", scratch / "cindex_cpp.py")
    subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-shared", "-fPIC", "-o", str(scratch / "libcindex.so"), str(CPP / "cindex_v2_firstz.cpp")], check=True)
    import hashlib
    sha = {f: hashlib.sha256((CPP / f).read_bytes()).hexdigest()[:12] for f in ("cindex.cpp", "libcindex.so", "wop.cpp", "libwop.so", "cindex_v2_firstz.cpp")}
    tc = {}; cur = run(CPP, "current", tc); old = run(scratch, "control_v2_firstz", tc)
    out.write_text(json.dumps(dict(sha=sha, current=cur, control_v2_firstz=old), indent=1)); print("wrote", out)
