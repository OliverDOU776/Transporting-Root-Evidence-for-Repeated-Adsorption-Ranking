"""ctypes wrapper for libcindex.so: CppIndex(pool, K, zmin, zmax, Gc, tol) exposes the same fields as cindex.CollapseIndex
(B, LS, VS, U, vU, a1, a2, R, RU, Rrank, evals, cert_splits, near_tangent, unresolved, pool_sizes) and a batched point query."""
import ctypes as C
import time
from pathlib import Path
import numpy as np

import os
LIB = C.CDLL(os.environ.get("CINDEX_LIB") or str(Path(__file__).resolve().parent / "libcindex.so"))
dp, ip = np.ctypeslib.ndpointer(np.float64, flags="C"), np.ctypeslib.ndpointer(np.int64, flags="C")
LIB.ci_build.restype = C.c_void_p
LIB.ci_build.argtypes = [C.c_int64, C.c_int64, dp, dp, dp, dp, ip, C.c_int64, ip, ip, C.c_int64, C.c_double, C.c_double, C.c_int64, C.c_double]
_HAS_REFINED = hasattr(LIB, "ci_refined")
if _HAS_REFINED: LIB.ci_refined.argtypes = [C.c_void_p]; LIB.ci_refined.restype = C.c_int64
_HAS_TJ = hasattr(LIB, "ci_tie_junction")
if _HAS_TJ: LIB.ci_tie_junction.argtypes = [C.c_void_p]; LIB.ci_tie_junction.restype = C.c_int64
_HAS_SG = hasattr(LIB, "ci_swap_guard")
if _HAS_SG: LIB.ci_swap_guard.argtypes = [C.c_void_p]; LIB.ci_swap_guard.restype = C.c_int64
LIB.ci_sizes.argtypes = [C.c_void_p, ip]; LIB.ci_fill.argtypes = [C.c_void_p, dp, ip, dp, ip, dp, dp, ip]; LIB.ci_free.argtypes = [C.c_void_p]
LIB.ci_fill2.argtypes = [C.c_void_p, dp, ip, ip]
LIB.ci_point.argtypes = [C.c_int64, C.c_int64, dp, dp, ip, C.c_int64, ip, dp, dp, dp, C.c_int64, dp, dp, C.c_int64, ip, ip, ip]
HAS_T = hasattr(LIB, "ci_point_t")  # older libraries (regression references) lack the C++-timed entry point
if HAS_T: LIB.ci_point_t.argtypes = [C.c_int64, C.c_int64, dp, dp, ip, C.c_int64, ip, dp, dp, dp, C.c_int64, dp, dp, C.c_int64, ip, ip, ip, dp]
HAS_T2 = hasattr(LIB, "ci_point_t2")  # v7k: thread CPU and wall time
if HAS_T2: LIB.ci_point_t2.argtypes = LIB.ci_point_t.argtypes


class CppIndex:
    def __init__(self, P, K, zmin, zmax, Gc=128, tol=1e-13, rows=None):
        """rows: optional subset of pair indices (per-window baseline); then all row ids of this index are LOCAL (rows[local])."""
        self.K, self.L = K, K + 1
        self._keep = [np.ascontiguousarray(x) for x in (np.where(np.isfinite(P.PK), P.PK, 0.0), P.QK, np.where(np.isfinite(P.PIK), P.PIK, 0.0), P.SK)]
        PK, QK, PIK, SK = self._keep; NK = np.ascontiguousarray(P.NK, np.int64); A = np.ascontiguousarray(P.A if rows is None else P.A[rows], np.int64); B = np.ascontiguousarray(P.B if rows is None else P.B[rows], np.int64)
        self._keep += [NK, A, B]
        t0, c0 = time.perf_counter(), time.thread_time()  # build_seconds = thread CPU time (2026-11-28), build_wall = wall time
        h = LIB.ci_build(PK.shape[0], PK.shape[1], PK, QK, PIK, SK, NK, len(A), A, B, K, zmin, zmax, Gc, tol)
        self.build_seconds, self.build_wall = time.thread_time() - c0, time.perf_counter() - t0
        self._finish(h, len(A), K)

    def _finish(self, h, n, K):
        sz = np.zeros(8, np.int64); LIB.ci_sizes(h, sz); M, L = int(sz[0]), int(sz[1])
        Bv = np.zeros(M); LS = np.zeros(M * L, np.int64); VS = np.zeros(M * L); CNT = np.zeros(M, np.int64)
        U = np.zeros(n); vU = np.zeros(n); pools = np.zeros(int(sz[6]), np.int64)
        LIB.ci_fill(h, Bv, LS, VS, CNT, U, vU, pools)
        VSR = np.zeros(M * L); rrow = np.zeros(int(sz[7]), np.int64); rval = np.zeros(int(sz[7]), np.int64); LIB.ci_fill2(h, VSR, rrow, rval)
        self.refined = int(LIB.ci_refined(h)) if _HAS_REFINED else None  # filter re-evaluations in double-double (libcindex v7b+)
        self.tie_junction = int(LIB.ci_tie_junction(h)) if _HAS_TJ else None  # width-tol order checks at an exact tie (v7g+)
        self.swap_guard = int(LIB.ci_swap_guard(h)) if _HAS_SG else None  # kinetic cells stopped by the termination guard (v7j+; also in unresolved)
        LIB.ci_free(h)
        self.evals, self.cert_splits, self.near_tangent, self.unresolved = (int(x) for x in sz[2:6]); self.pool_sizes = pools
        self.B, self.U, self.vU = Bv, U, vU; self.a1, self.a2 = 1.0 / U, 1.0 / vU
        LS = LS.reshape(M, L); VS = VS.reshape(M, L); self.LSm, self.VSm = LS, VS
        self.LS = [LS[m, :CNT[m]] for m in range(M)]; self.VS = [VS[m, :CNT[m]] for m in range(M)]
        VSR = VSR.reshape(M, L); self.VSR = [VSR[m, :CNT[m]] for m in range(M)]
        rel_slab = {}
        for m in range(1, M):
            prev = self.LS[m - 1][:K]; nxt = set(self.LS[m].tolist())
            for r_, j in enumerate(prev):
                if U[j] <= Bv[m] * (1 + 1e-12) and U[j] >= Bv[m - 1] and j not in nxt: rel_slab[int(j)] = r_ + 1
        self.Rrank_from_slab = rel_slab
        rel = dict(zip(rrow.tolist(), rval.tolist()))  # exact inclusive cap ranks <= K (computed in the sweep)
        self.R = np.array(sorted(rel), np.int64); self.RU = U[self.R]; self.Rrank = np.array([rel[j] for j in self.R], np.int64)
        o = np.argsort(self.RU, kind="stable"); self._Rs = np.ascontiguousarray(self.R[o]); self._RUs = np.ascontiguousarray(self.RU[o])
        self._a1s = np.ascontiguousarray(self.a1[self._Rs]); self._a2s = np.ascontiguousarray(self.a2[self._Rs])
        self.bytes = int(Bv.nbytes + LS.nbytes + VS.nbytes)

    def points(self, F1, F2, k):
        F1 = np.ascontiguousarray(F1, np.float64); F2 = np.ascontiguousarray(F2, np.float64); nq = len(F1)
        ids = np.zeros(nq * k, np.int64); st = np.zeros(nq, np.int64); pr = np.zeros(nq, np.int64)
        us = np.zeros(1)  # time measured inside C++ (2026-11-27: the Python timer added ~25 us of ctypes overhead per call)
        args = (len(self.B), self.L, self.B, np.ascontiguousarray(self.VSm.ravel()), np.ascontiguousarray(self.LSm.ravel()), len(self._Rs),
                self._Rs, self._RUs, self._a1s, self._a2s, nq, F1, F2, k, ids, st, pr)
        if HAS_T2:  # thread CPU time (returned) and wall time (self.last_point_wall), both measured inside C++ (2026-11-28)
            us2 = np.zeros(2); LIB.ci_point_t2(*args, us2); self.last_point_wall = float(us2[1]) * 1e-6; return ids.reshape(nq, k), st, pr, float(us2[0]) * 1e-6
        if HAS_T: LIB.ci_point_t(*args, us); self.last_point_wall = float(us[0]) * 1e-6; return ids.reshape(nq, k), st, pr, float(us[0]) * 1e-6
        t0 = time.perf_counter(); LIB.ci_point(*args); return ids.reshape(nq, k), st, pr, time.perf_counter() - t0

    def point(self, f1, f2, k):  # same interface as CollapseIndex.point (for wop_core / tests)
        ids, st, pr, _ = self.points(np.array([f1]), np.array([f2]), k)
        if st[0] != 0: return None, dict(predicates=int(pr[0]), fallback="range" if st[0] == 1 else "underfill_or_beyond")
        return set(ids[0][ids[0] >= 0].tolist()), dict(predicates=int(pr[0]))


if hasattr(LIB, "ci_build_antoine"):  # absent in archived libraries used as controls
    LIB.ci_build_antoine.restype = C.c_void_p
    LIB.ci_build_antoine.argtypes = [C.c_int64, dp, C.c_int64, C.c_double, C.c_double, C.c_int64, C.c_double]


class AntoineIndex(CppIndex):
    """Same index over Antoine pair rows (eligible-throughout roster of a window): params (N, 8) = Aa, Ba, Ca, Ab, Bb, Cb, Tlo, Thi
    with ln p = A - B / (T + C) [Pa]; z = p_a(T), v = p_b(T_a(z)), cap U = p_a(Thi); below p_a(Tlo) the curve is continued by
    proportionality (never reached by a row supported throughout the window, see cindex.cpp AntCurves)."""
    def __init__(self, params, K, zmin, zmax, Gc=128, tol=1e-13):
        self.K, self.L = K, K + 1; Pm = np.ascontiguousarray(params, np.float64); assert Pm.ndim == 2 and Pm.shape[1] == 8; self._keep = [Pm]
        t0, c0 = time.perf_counter(), time.thread_time(); h = LIB.ci_build_antoine(len(Pm), Pm, K, zmin, zmax, Gc, tol)
        self.build_seconds, self.build_wall = time.thread_time() - c0, time.perf_counter() - t0
        self._finish(h, len(Pm), K)
