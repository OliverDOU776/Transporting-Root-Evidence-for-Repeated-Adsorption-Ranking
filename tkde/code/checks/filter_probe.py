"""Floating-point filter probe (2026-11-27, before the freeze). For each pool (K 50, Gc 128, zmax as in cindex_label_regress):
(a) with a FILT_DIAG build: the largest |binary64 D - binary128 D| over every curve comparison the build makes (the error the
filter threshold must exceed) and, for the double-double build (v7d), the largest |double-double D - binary128 D|; (b) build seconds, events and binary128 refinements for each listed library.
Usage: filter_probe.py <diag.so> <out.json> <name=lib.so> [<name=lib.so> ...]"""
import json, os, subprocess, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
POOLS = [("nist", "CO2/CH4", 298), ("nist", "CO2/N2", 298), ("nist", "CO2/CH4", 273), ("nistm", "CH4/N2", 298), ("nistm", "CH4/N2", 273),
         ("nistm", "C2H6/C2H4", 298), ("nistm", "C3H6/C3H8", 298), ("cdftd", "CH4/N2", 298.15), ("cdft", "CH4/N2", 298.15),
         ("nist", "CO2/H2", 298), ("nistm", "CH4/H2", 298), ("nistm", "N2/O2", 298), ("nistm", "C3H8/CH4", 298)]
CHILD = r'''
import json, sys, time, ctypes as C
R = sys.argv[1]; sys.path[:0] = [R + "/code/collapse", R + "/code/window", R + "/code/collapse_cpp"]
import numpy as np, wcore as W
import cindex_cpp as cc
diag = sys.argv[3] == "diag"; store = {}
if diag:
    cc.LIB.ci_diag.restype = C.c_double; cc.LIB.ci_diag.argtypes = [C.c_void_p, C.POINTER(C.c_int64)]; orig = cc.LIB.ci_free
    def patched(h):
        n = C.c_int64(); store["maxerr"] = cc.LIB.ci_diag(h, C.byref(n)); store["n"] = n.value
        if hasattr(cc.LIB, "ci_diag_dd"):
            cc.LIB.ci_diag_dd.restype = C.c_double; cc.LIB.ci_diag_dd.argtypes = [C.c_void_p]; store["dd_vs_binary128"] = cc.LIB.ci_diag_dd(h)
        orig(h)
    cc.LIB.ci_free = patched
src, fam, T = json.loads(sys.argv[2]); c, p = W.load_pool(src, fam, T); Pl = W.Pool(c, p)
Cj = np.minimum(Pl.PIMAX[Pl.A], Pl.PIMAX[Pl.B]); U0 = np.where(Cj >= Pl.PIMAX[Pl.A], Pl.PMAX[Pl.A], Pl.inv(Pl.A, np.minimum(Cj, Pl.PIMAX[Pl.A]), iters=60))
bs = []
for rep in range(1 if diag else 3):
    cx = cc.CppIndex(Pl, 50, 1e-7, float(U0.max()) * 1.0001, 128); bs.append(cx.build_seconds)
print(json.dumps(dict(build_min=min(bs), events=len(cx.B), refined=getattr(cx, "refined", None), unresolved=cx.unresolved, near_tangent=cx.near_tangent, **store)))
'''


def main():
    diag, outp = sys.argv[1], sys.argv[2]; libs = [("diag", diag)] + [tuple(a.split("=", 1)) for a in sys.argv[3:]]; res = {}
    for spec in POOLS:
        tag = "%s_%s_%s" % (spec[0], spec[1].replace("/", ""), spec[2]); res[tag] = {}
        for name, lib in libs:
            env = dict(os.environ, CINDEX_LIB=lib, OMP_NUM_THREADS="1")
            try:
                r = subprocess.run([sys.executable, "-P", "-c", CHILD, str(ROOT), json.dumps(spec), "diag" if name == "diag" else "time"],
                                   env=env, capture_output=True, text=True, timeout=600)
                res[tag][name] = json.loads(r.stdout.strip().splitlines()[-1]) if r.returncode == 0 else dict(error=r.stderr[-600:])
            except subprocess.TimeoutExpired:
                res[tag][name] = dict(error="timeout 600 s")
        print(tag, json.dumps(res[tag]), flush=True)
    json.dump(res, open(outp, "w"), indent=1)


if __name__ == "__main__":
    main()
