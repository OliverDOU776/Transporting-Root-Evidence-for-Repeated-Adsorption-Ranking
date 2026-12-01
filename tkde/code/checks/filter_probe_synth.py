"""Floating-point filter probe on inputs beyond the 13 real pools (2026-11-27, before the freeze; advisor): synthetic scaling
pools (scaling.synth, seed + N, as scaling.py) and Antoine one-sided rosters (antoine_stress.py filters on a throwaway window
design). With a FILT_DIAG build of the installed source: the largest |binary64 D - binary128 D| over every curve comparison of
the build, its argument, the |D| decade histogram and the largest |double-double D - binary128 D|; plus near_tangent,
unresolved, tie_junction and refined. Usage:
  filter_probe_synth.py <diag.so> <out.json> synth <src> <fam> <T> <N,N,..> <seed>
  filter_probe_synth.py <diag.so> <out.json> antoine <design-seed> <ncorner> <first:last>"""
import ctypes as C, json, os, sys, time
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
os.environ["CINDEX_LIB"] = sys.argv[1]
sys.path[:0] = [str(ROOT / "code/collapse"), str(ROOT / "code/window"), str(ROOT / "code/collapse_cpp"), str(ROOT / "code/antoine")]
import numpy as np  # noqa: E402
import cindex_cpp as cc  # noqa: E402
store = {}
cc.LIB.ci_diag.restype = C.c_double; cc.LIB.ci_diag.argtypes = [C.c_void_p, C.POINTER(C.c_int64)]
cc.LIB.ci_diag2.restype = None; cc.LIB.ci_diag2.argtypes = [C.c_void_p, C.POINTER(C.c_double), C.POINTER(C.c_int64), C.POINTER(C.c_int64)]
cc.LIB.ci_diag_dd.restype = C.c_double; cc.LIB.ci_diag_dd.argtypes = [C.c_void_p]
_free = cc.LIB.ci_free


def _patched(h):
    n = C.c_int64(); store["maxerr"] = cc.LIB.ci_diag(h, C.byref(n)); store["n"] = n.value
    a = (C.c_double * 7)(); hist = (C.c_int64 * 20)(); big = C.c_int64(); cc.LIB.ci_diag2(h, a, hist, C.byref(big))
    store["argmax"] = list(a); store["hist"] = list(hist); store["err_gt_1e13"] = big.value; store["dd_vs_binary128"] = cc.LIB.ci_diag_dd(h)
    _free(h)


cc.LIB.ci_free = _patched


def rec_of(ix, extra):
    return dict(extra, build=ix.build_seconds, events=len(ix.B), near_tangent=ix.near_tangent, unresolved=ix.unresolved,
                tie_junction=getattr(ix, "tie_junction", None), refined=getattr(ix, "refined", None), **store)


def main():
    out, mode = sys.argv[2], sys.argv[3]; res = []
    if mode == "synth":
        import wcore as W
        from scaling import synth
        src, fam, T, Ns, seed = sys.argv[4], sys.argv[5], float(sys.argv[6]), [int(x) for x in sys.argv[7].split(",")], int(sys.argv[8])
        curves, pairs = W.load_pool(src, fam, T)
        for N in Ns:
            cu, pr = synth(curves, pairs, N, seed + N); Pl = W.Pool(cu, pr)
            Cj = np.minimum(Pl.PIMAX[Pl.A], Pl.PIMAX[Pl.B]); U0 = np.where(Cj >= Pl.PIMAX[Pl.A], Pl.PMAX[Pl.A], Pl.inv(Pl.A, np.minimum(Cj, Pl.PIMAX[Pl.A]), iters=60))
            store.clear(); ix = cc.CppIndex(Pl, 50, 1e-7, float(U0.max()) * 1.0001, 128); r = rec_of(ix, dict(mode=mode, src=src, fam=fam, T=T, N=N, seed=seed + N))
            res.append(r); print(json.dumps({k: v for k, v in r.items() if k != "hist"}), flush=True)
    else:
        import ant_common as AC
        import antoine_stress as AS
        seed, nc, span = int(sys.argv[4]), int(sys.argv[5]), [int(x) for x in sys.argv[6].split(":")]
        cmp, meta = AC.load(); ia, ib, Tlo, Thi = AC.pairs(*cmp); R = AC.Rows(cmp, ia, ib, Tlo, Thi)
        for w in AS.design(seed, nc)[span[0]:span[1]]:
            Q = AS.quad(w); gl = np.min([R.lo1 * q[0] + R.lo2 * q[1] for q in Q], 0); ghmin = np.min([R.hi1 * q[0] + R.hi2 * q[1] for q in Q], 0)
            glmax = np.max([R.lo1 * q[0] + R.lo2 * q[1] for q in Q], 0); now_m = (ghmin > 1) | (glmax < 1); thr = np.flatnonzero((gl >= 1) & ~now_m)
            f1v = [q[0] for q in Q]; zmin = 0.5 * min(f1v); U = np.exp(R.lUa[thr])
            store.clear(); ix = cc.AntoineIndex(R.params(thr), 50, zmin, float(U.max()) * 1.0001, 128)
            r = rec_of(ix, dict(mode=mode, window=w["name"], roster=len(thr), seed=seed)); res.append(r)
            print(json.dumps({k: v for k, v in r.items() if k != "hist"}), flush=True)
            del ix
    json.dump(res, open(out, "w"), indent=1); print("wrote", out)


if __name__ == "__main__":
    main()
