"""Shared Antoine (Landolt, chemicals 1.5.2) loading, cleaning and pair construction for the two-sided stress test.
Cleaning = DP-1 validity rule (B > 0, Tmax > Tmin, Tmin + C > 0) + the recorded clean filter (Tmin > 1 K, ln p(Tmin) >= ln 1e-2,
ln p(Tmax) <= ln 1e8 Pa). Pairs: joint range >= 10 K; component a = lower vapour pressure at the joint-range midpoint (DP-1).
Row r: params (Aa, Ba, Ca, Ab, Bb, Cb, Tlo, Thi); z = p_a(T); ranking = dew-point liquid fraction x_a = f1 / z descending
(= root z ascending = DP-max order of ln S at fixed y)."""
import hashlib
from pathlib import Path
import numpy as np

MINW = 10.0


def load():
    import chemicals, pandas as pd
    src = Path(chemicals.__file__).parent / "Vapor Pressure" / "Landolt_antoine_V20.tsv"
    d = pd.read_csv(src, sep="\t").sort_values(["CAS"], kind="stable"); d["w"] = d.Tmax - d.Tmin
    d = d.loc[d.groupby("CAS")["w"].idxmax()]
    d = d[(d.B > 0) & (d.Tmax > d.Tmin) & (d.Tmin + d.C > 0)].reset_index(drop=True)
    lo = d.A - d.B / (d.Tmin + d.C); hi = d.A - d.B / (d.Tmax + d.C)
    d = d[(d.Tmin > 1.0) & (lo >= np.log(1e-2)) & (hi <= np.log(1e8))].reset_index(drop=True)
    meta = dict(source=src.name, sha256=hashlib.sha256(src.read_bytes()).hexdigest(), chemicals=chemicals.__version__, compounds=len(d))
    return tuple(d[c].to_numpy(float) for c in ("A", "B", "C", "Tmin", "Tmax")), meta


def pairs(A, B, C, Tmin, Tmax):
    n = len(A); iu, ju = np.triu_indices(n, 1)
    wj = np.minimum(Tmax[iu], Tmax[ju]) - np.maximum(Tmin[iu], Tmin[ju]); el = np.flatnonzero(wj >= MINW)
    I, J = iu[el].astype(np.int32), ju[el].astype(np.int32); del iu, ju, wj
    Tlo = np.maximum(Tmin[I], Tmin[J]); Thi = np.minimum(Tmax[I], Tmax[J]); Tm = 0.5 * (Tlo + Thi)
    swap = (A[I] - B[I] / (Tm + C[I])) > (A[J] - B[J] / (Tm + C[J]))
    ia = np.where(swap, J, I); ib = np.where(swap, I, J)
    return ia, ib, Tlo, Thi


class Rows:
    """Per-row arrays for a pair set (ia, ib compound indices) with support lines in f = (f1, f2) [Pa]."""
    def __init__(self, cmp, ia, ib, Tlo, Thi):
        A, B, C = cmp[:3]; self.A, self.B, self.C = A, B, C; self.ia, self.ib, self.Tlo, self.Thi = ia, ib, Tlo, Thi
        lpa = lambda T: A[ia] - B[ia] / (T + C[ia])  # noqa: E731
        lpb = lambda T: A[ib] - B[ib] / (T + C[ib])  # noqa: E731
        self.lLa, self.lUa, self.lLb, self.lUb = lpa(Tlo), lpa(Thi), lpb(Tlo), lpb(Thi)
        self.hi1, self.hi2 = np.exp(-self.lUa), np.exp(-self.lUb)  # upper support line: f.a_hi <= 1
        self.lo1, self.lo2 = np.exp(-self.lLa), np.exp(-self.lLb)  # lower support line: f.a_lo >= 1

    def params(self, sel):
        A, B, C, a, b = self.A, self.B, self.C, self.ia[sel], self.ib[sel]
        return np.stack([A[a], B[a], C[a], A[b], B[b], C[b], self.Tlo[sel], self.Thi[sel]], 1)

    def supported(self, f1, f2, sel=slice(None)):
        return (self.hi1[sel] * f1 + self.hi2[sel] * f2 <= 1.0) & (self.lo1[sel] * f1 + self.lo2[sel] * f2 >= 1.0)

    def below(self, t, f1, f2, sel, Tc=None):
        """root_j < t for supported rows sel (two-sided roots in [L_j, U_j]); Tc = compound-cached T_c(t) (optional)."""
        A, B, C, a, b = self.A, self.B, self.C, self.ia[sel], self.ib[sel]; lt = np.log(t)
        Ta = (B[a] / (A[a] - lt) - C[a]) if Tc is None else Tc[a]
        inside = (lt > self.lLa[sel]) & (lt <= self.lUa[sel])
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            g = f1 / t + f2 * np.exp(-(A[b] - B[b] / (Ta + C[b])))
        return np.where(lt > self.lUa[sel], True, np.where(inside, g < 1.0, False))

    def roots(self, f1, f2, sel, it=100):
        """two-sided dew-point roots z = p_a(T*) of rows sel (assumed supported) by bisection in T."""
        A, B, C, a, b = self.A, self.B, self.C, self.ia[sel], self.ib[sel]; lo, hi = self.Tlo[sel].copy(), self.Thi[sel].copy()
        for _ in range(it):
            m = 0.5 * (lo + hi); g = f1 * np.exp(-(A[a] - B[a] / (m + C[a]))) + f2 * np.exp(-(A[b] - B[b] / (m + C[b])))
            big = g > 1; lo = np.where(big, m, lo); hi = np.where(big, hi, m)
        T = 0.5 * (lo + hi); return np.exp(A[a] - B[a] / (T + C[a]))
