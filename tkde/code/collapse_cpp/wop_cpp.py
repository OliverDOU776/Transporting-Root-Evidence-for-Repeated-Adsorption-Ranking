"""ctypes wrapper for libwop.so (window operator v3 in C++). window_labels_cpp(idx, Q, k) returns the same (labels, witness,
stats) as wop_core.window_labels for any index exposing B, LS, VS, VSR, U, a1, a2, R, Rrank (CppIndex or CollapseIndex);
stats['us_core'] = time inside the C++ call (microseconds), excluding the Python marshalling: per-thread CPU time from libwop v5
(2026-11-28; wall time in stats['us_wall']); archived libraries report wall time in both.
want_area=True (library v4, wop_run2): stats['area'] = {label: (f-space area, (ln P, y) area)}, stats['area_Q'] = the same for Q,
stats['extra'] = dict(ambiguous, ambiguous_area, dropped_area, tiny_area, multi_faces, multi_area, labels_in_multi, pieces)
((ln P, y) areas, absolute). want_area=2 also returns stats['pieces'] = [(label, x array, y array)] in f-space.
The library path can be overridden with WOP_LIB (regression checks)."""
import ctypes as C, os
from pathlib import Path
import numpy as np

LIB = C.CDLL(os.environ.get("WOP_LIB") or str(Path(__file__).resolve().parent / "libwop.so"))
dp, ip = np.ctypeslib.ndpointer(np.float64, flags="C"), np.ctypeslib.ndpointer(np.int64, flags="C")
LIB.wop_run.restype = C.c_void_p
LIB.wop_run.argtypes = [C.c_int64, C.c_int64, dp, ip, dp, dp, ip, C.c_int64, ip, dp, dp, dp, C.c_int64, C.c_int64, dp, dp, C.c_int64, C.c_double, C.c_double, C.c_int64]
HAS_AREA = hasattr(LIB, "wop_run2")
if HAS_AREA:
    LIB.wop_run2.restype = C.c_void_p; LIB.wop_run2.argtypes = LIB.wop_run.argtypes + [C.c_int64]
    LIB.wop_nareas.restype = C.c_int64; LIB.wop_nareas.argtypes = [C.c_void_p]; LIB.wop_areas.argtypes = [C.c_void_p, dp]
    HAS_EXTRA = hasattr(LIB, "wop_extra")
    if HAS_EXTRA:
        LIB.wop_extra.argtypes = [C.c_void_p, dp]; LIB.wop_npolys.restype = C.c_int64; LIB.wop_npolys.argtypes = [C.c_void_p]; LIB.wop_polys.argtypes = [C.c_void_p, dp]
NT = 1  # trailing timing values in wit: archived libraries 1 (wall us); libwop v5 2 (thread CPU us, wall us)
if hasattr(LIB, "wop_timing_fields"): LIB.wop_timing_fields.restype = C.c_int64; NT = int(LIB.wop_timing_fields())
LIB.wop_sizes.argtypes = [C.c_void_p, ip]; LIB.wop_fill.argtypes = [C.c_void_p, ip, dp, ip]; LIB.wop_free.argtypes = [C.c_void_p]
_cache = {}  # id(index) -> flattened arrays; holds the index, so an id cannot be reused while its entry exists


def release(idx):
    """Drop the flattened copy of a temporary index (2026-11-28: per-window sweep sub-indices accumulated here, ~1.4 GB each at
    N = 3e5, and a scaling run reached 97 GB RSS before it crashed). Call before the index is discarded."""
    _cache.pop(id(idx), None)


def flat(idx):
    key = id(idx)
    if key not in _cache:
        M = len(idx.B); L = max([len(l) for l in idx.LS] + [1]); CNT = np.array([len(l) for l in idx.LS], np.int64)
        LS = np.zeros((M, L), np.int64); VS = np.zeros((M, L)); VSR = np.zeros((M, L))
        for m in range(M):
            c = CNT[m]; LS[m, :c] = idx.LS[m]; VS[m, :c] = idx.VS[m]
            if m + 1 < M: VSR[m, :c] = idx.VSR[m][:c]
        _cache[key] = (idx, M, L, np.ascontiguousarray(idx.B, np.float64), LS.ravel(), VS.ravel(), VSR.ravel(), CNT)
    return _cache[key][1:]


def window_labels_cpp(idx, Q, k, eps=1e-12, area_rel=1e-12, assume_filled=False, want_area=False):
    M, L, B, LS, VS, VSR, CNT = flat(idx)
    Rk = np.ascontiguousarray(idx.R[idx.Rrank <= k], np.int64); RU = np.ascontiguousarray(idx.U[Rk]); A1 = np.ascontiguousarray(idx.a1[Rk]); A2 = np.ascontiguousarray(idx.a2[Rk])
    QX = np.ascontiguousarray([q[0] for q in Q], np.float64); QY = np.ascontiguousarray([q[1] for q in Q], np.float64)
    args = (M, L, B, LS, VS, VSR, CNT, len(Rk), Rk, RU, A1, A2, len(idx.U), len(Q), QX, QY, k, eps, area_rel, int(assume_filled))
    if want_area:
        assert HAS_AREA, "library without wop_run2"
        h = LIB.wop_run2(*args, int(want_area)); ar = np.zeros(int(LIB.wop_nareas(h))); LIB.wop_areas(h, ar)
        ex = np.zeros(8); pl = np.zeros(0)
        if HAS_EXTRA:
            LIB.wop_extra(h, ex); pl = np.zeros(int(LIB.wop_npolys(h))); LIB.wop_polys(h, pl)
    else:
        h = LIB.wop_run(*args)
    sz = np.zeros(2, np.int64); LIB.wop_sizes(h, sz); lab = np.zeros(int(sz[0]), np.int64); wit = np.zeros(int(sz[1])); st = np.zeros(10, np.int64)
    LIB.wop_fill(h, lab, wit, st); LIB.wop_free(h)
    labels, witness, p, t = set(), {}, 0, 0
    while p < len(lab):
        n = int(lab[p]); seg = lab[p + 1:p + 1 + n].tolist(); p += 1 + n
        key = ("UNDERFILL",) + tuple(seg[1:]) if seg and seg[0] == -1 else tuple(seg)
        labels.add(key); witness[key] = np.array([wit[2 * t], wit[2 * t + 1]]); t += 1
    stats = dict(lines=int(st[0]), faces=int(st[1]), labels=int(st[2]), predicates=int(st[3]), clipped=int(st[4]), dropped=int(st[5]),
                 below_zmin=int(st[6]), beyond=int(st[7]), tiny_faces=int(st[8]), underfill_faces=int(st[9]), us_core=float(wit[-NT]), us_wall=float(wit[-1]))
    if want_area:
        order = []; p = 0
        while p < len(lab):
            n = int(lab[p]); seg = lab[p + 1:p + 1 + n].tolist(); p += 1 + n
            order.append(("UNDERFILL",) + tuple(seg[1:]) if seg and seg[0] == -1 else tuple(seg))
        stats["area"] = {l: (float(ar[2 * i]), float(ar[2 * i + 1])) for i, l in enumerate(order)}; stats["area_Q"] = (float(ar[-2]), float(ar[-1]))
        stats["extra"] = dict(zip(("ambiguous", "ambiguous_area", "dropped_area", "tiny_area", "multi_faces", "multi_area", "labels_in_multi", "pieces"), map(float, ex)))
        if want_area == 2:
            pcs, q = [], 0
            while q < len(pl):
                li, nv = int(pl[q]), int(pl[q + 1]); pcs.append((order[li], pl[q + 2:q + 2 + nv].copy(), pl[q + 2 + nv:q + 2 + 2 * nv].copy())); q += 2 + 2 * nv
            stats["pieces"] = pcs
    return labels, witness, stats
