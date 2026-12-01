// Compiled CollapseIndex: certified build of the in-domain ordered top-L list of the curves v_j(z) = p_{j,b}(H_{j,a}(z))
// on (0, U_j] (PWL isotherm tables with an origin prefix), plus batched point top-k queries. Mirrors code/collapse/cindex.py
// (coarse log cells, sound monotone pruning, kinetic sorted list with certified pair certificates, cascade folding).
// Build: g++ -O3 -march=native -shared -fPIC -o libcindex.so cindex.cpp -lquadmath
#include <algorithm>
#include <chrono>
#include <ctime>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <queue>
#include <vector>
#include <quadmath.h>

namespace {
const double INF = std::numeric_limits<double>::infinity();
typedef __float128 Q;
// Floating-point filter (2026-11-27, v7b): a comparison of two curves at the same abscissa is decided in binary64 when
// |ln v_i - ln v_j| > FILT, and otherwise re-evaluated in binary128 from the same table data. Rows that coincide on a range
// (joint Henry prefix of digitized tables that share their first point) separate only at second order beyond it
// (D ~ c (z/p1 - 1)^2), which binary64 cannot resolve for z/p1 - 1 < ~1e-8; the chained binary64 evaluation then produced
// spurious alternating swaps (tie fixture T) or an endless swap cascade (NIST CH4/H2 298 rows 9-11).
#ifndef FILT_VAL
#define FILT_VAL 1e-11
#endif
const double FILT = FILT_VAL;

// Double-double arithmetic (~106-bit significand; TwoSum/TwoProd with fma, QD-library style) for the filter's refinement:
// 10-20x faster than libquadmath. binary128 versions are kept for the FILT_DIAG cross-check only.
struct DD { double hi, lo; };
inline DD dd(double a) { return {a, 0.0}; }
inline DD two_sum(double a, double b) { double s = a + b, bb = s - a, e = (a - (s - bb)) + (b - bb); return {s, e}; }
inline DD quick_two_sum(double a, double b) { double s = a + b, e = b - (s - a); return {s, e}; }
inline DD two_prod(double a, double b) { double p = a * b, e = std::fma(a, b, -p); return {p, e}; }
inline DD operator+(DD a, DD b) { DD s = two_sum(a.hi, b.hi), t = two_sum(a.lo, b.lo); s.lo += t.hi; s = quick_two_sum(s.hi, s.lo); s.lo += t.lo; return quick_two_sum(s.hi, s.lo); }
inline DD operator-(DD a) { return {-a.hi, -a.lo}; }
inline DD operator-(DD a, DD b) { return a + (-b); }
inline DD operator*(DD a, DD b) { DD p = two_prod(a.hi, b.hi); p.lo += a.hi * b.lo + a.lo * b.hi; return quick_two_sum(p.hi, p.lo); }
inline DD operator/(DD a, DD b) {
  double q1 = a.hi / b.hi; DD r = a - b * dd(q1); double q2 = r.hi / b.hi; r = r - b * dd(q2); double q3 = r.hi / b.hi;
  return quick_two_sum(q1, q2) + dd(q3);
}
inline DD ldexp_dd(DD a, int e) { return {std::ldexp(a.hi, e), std::ldexp(a.lo, e)}; }
inline DD sloppy_add(DD a, DD b) { DD s = two_sum(a.hi, b.hi); s.lo += a.lo + b.lo; return quick_two_sum(s.hi, s.lo); }  // no cancellation here
const DD INVF[9] = {{0.5, 0.0}, {0.16666666666666666, 9.25185853854297e-18}, {0.041666666666666664, 2.3129646346357427e-18},
                    {0.008333333333333333, 1.1564823173178714e-19}, {0.001388888888888889, -5.300543954373577e-20},
                    {0.0001984126984126984, 1.7209558293420705e-22}, {2.48015873015873e-05, 2.1511947866775882e-23},
                    {2.7557319223985893e-06, -1.858393274046472e-22}, {2.755731922398589e-07, 2.3767714622250297e-23}};  // 1/i!, i = 2..10
inline DD dd_exp(DD a) {  // e^a: a = k ln2 + r, r / 512, Taylor expm1 to r^10, nine doublings e^{2x} - 1 = 2(e^x - 1) + (e^x - 1)^2
  const DD LN2 = {6.931471805599452862e-01, 2.319046813846299558e-17};  // max rel. error 8.4e-32 vs binary128 on [-20, 20]
  double k = std::nearbyint(a.hi / LN2.hi);
  DD r = ldexp_dd(a - LN2 * dd(k), -9), p = r, s = r;
  for (int i = 0; i < 9; ++i) { p = p * r; s = sloppy_add(s, p * INVF[i]); }
  for (int i = 0; i < 9; ++i) s = sloppy_add(ldexp_dd(s, 1), s * s);
  return ldexp_dd(s + dd(1.0), int(k));
}
inline DD dd_log(DD a) { DD y = dd(std::log(a.hi)); return y + a * dd_exp(-y) - dd(1.0); }  // one Newton step from binary64

struct Tables {
  int64_t NC, KS;            // curves, knot stride
  const double *PK, *QK, *PIK, *SK;
  const int64_t* NK;
  double pmax(int64_t c) const { return PK[c * KS + NK[c] - 1]; }
  double pimax(int64_t c) const { return PIK[c * KS + NK[c] - 1]; }
  int64_t seg(int64_t c, double x) const {  // k with PK[k] <= x < PK[k+1], clipped to [0, n-2]
    const double* p = PK + c * KS; int64_t n = NK[c];
    int64_t k = int64_t(std::upper_bound(p + 1, p + n, x) - (p + 1));  // #knots 1..n-1 that are <= x
    return std::min<int64_t>(std::max<int64_t>(k, 0), n - 2);
  }
  // Segment integral in a cancellation-free form (libcindex v7h, 2026-11-27). On segment k, q(t) = q_k + s (t - p_k) and
  //   pi(x) = PI_k + q_k L + s p_k psi(L),  L = ln(x / p_k) = log1p((x - p_k) / p_k),  psi(L) = expm1(L) - L >= 0,
  // which equals PI_k + (q_k - s p_k) L + s (x - p_k). The earlier form cancels when s p_k >> q_k (a loading step that starts
  // near zero) and x is near p_k: the binary64 error of ln v reached 3e-11 on synthetic cDFT rows (results/window/v7g).
  static double psi(double L) {
    if (std::fabs(L) < 1e-2) { return L * L * (0.5 + L * (1.0 / 6 + L * (1.0 / 24 + L * (1.0 / 120 + L * (1.0 / 720 + L * (1.0 / 5040)))))); }
    return std::expm1(L) - L;
  }
  double fpi(int64_t c, double x) const {
    int64_t k = seg(c, x); const double* p = PK + c * KS; const double* q = QK + c * KS;
    if (k == 0) return q[1] / p[1] * x;
    double s = SK[c * KS + k], L = std::log1p((x - p[k]) / p[k]);
    return PIK[c * KS + k] + q[k] * L + s * p[k] * psi(L);
  }
  double fq(int64_t c, double x) const {
    int64_t k = seg(c, x); return QK[c * KS + k] + SK[c * KS + k] * (x - PK[c * KS + k]);
  }
  double inv(int64_t c, double pi) const {
    const double* p = PK + c * KS; const double* q = QK + c * KS; const double* P = PIK + c * KS; int64_t n = NK[c];
    if (pi >= P[n - 1]) return p[n - 1];
    int64_t k = int64_t(std::upper_bound(P + 1, P + n, pi) - (P + 1)); k = std::min<int64_t>(std::max<int64_t>(k, 0), n - 2);
    if (k == 0) return pi * p[1] / (q[1] > 0 ? q[1] : 1.0);
    // safeguarded Newton in L = ln(p / p_k) on [0, ln(p_{k+1} / p_k)], same cancellation-free form as fpi (v7h);
    // g(L) = (PI_k - pi) + q_k L + s p_k psi(L) is increasing, g'(L) = q_k + s p_k expm1(L) = q(p).
    double s = SK[c * KS + k], sp = s * p[k], r = pi - P[k], Lk = std::log(p[k + 1] / p[k]);
    double fr = std::min(1.0, std::max(0.0, r / (P[k + 1] - P[k]))), L = fr * Lk, lo = 0.0, hi = Lk;
    for (int it = 0; it < 60; ++it) {
      double g = q[k] * L + sp * psi(L) - r, dg = q[k] + sp * std::expm1(L);
      if (g > 0) hi = L; else lo = L;
      double Ln = dg > 0 ? L - g / dg : 0.5 * (lo + hi);
      if (!(Ln >= lo && Ln <= hi)) Ln = 0.5 * (lo + hi);
      if (std::fabs(Ln - L) <= 2e-16 * std::fabs(Ln) || hi - lo <= 2e-16 * hi) { L = Ln; break; }
      L = Ln;
    }
    return p[k] * std::exp(L);
  }
  mutable std::vector<std::vector<DD>> LPKC;  // lazily cached ln of each curve's knots (double-double)
  const DD& lnp(int64_t c, int64_t m) const {
    std::vector<DD>& L = LPKC[c];
    if (L.empty()) { L.resize(NK[c]); for (int64_t t = 0; t < NK[c]; ++t) L[t] = dd_log(dd(PK[c * KS + t])); }
    return L[m];
  }
  DD fpid(int64_t c, double x, DD lx) const {  // double-double evaluation of the same piecewise definition; lx = ln x
    int64_t k = seg(c, x); const double* p = PK + c * KS; const double* q = QK + c * KS;
    if (k == 0) return two_prod(q[1], x) / dd(p[1]);
    double s = SK[c * KS + k];
    return dd(PIK[c * KS + k]) + (dd(q[k]) - two_prod(s, p[k])) * (lx - lnp(c, k)) + dd(s) * two_sum(x, -p[k]);
  }
  DD linvd(int64_t c, DD pi, double guess) const {  // double-double ln of the inverse, Newton in u = ln p from the binary64 root
    const double* p = PK + c * KS; const double* q = QK + c * KS; const double* P = PIK + c * KS; int64_t n = NK[c];
    if (pi.hi > P[n - 1] || (pi.hi == P[n - 1] && pi.lo >= 0)) return lnp(c, n - 1);
    int64_t k = int64_t(std::upper_bound(P + 1, P + n, pi.hi) - (P + 1)); k = std::min<int64_t>(std::max<int64_t>(k, 0), n - 2);
    if (k == 0) return dd_log(pi * dd(p[1]) / dd(q[1] > 0 ? q[1] : 1.0));
    double s = SK[c * KS + k]; DD a = dd(q[k]) - two_prod(s, p[k]), lp0 = lnp(c, k), u = dd(std::log(guess > 0 ? guess : p[k]));
    for (int it = 0; it < 8; ++it) {  // stop once the quadratic error estimate |g''/(2 g')| du^2 is below 1e-31 (1 + |u|)
      DD ex = dd_exp(u), g = dd(P[k]) + a * (u - lp0) + dd(s) * (ex - dd(p[k])) - pi, dg = a + dd(s) * ex;
      if (!(dg.hi > 0)) break;
      DD du = g / dg; u = u - du;
      double cq = std::fabs(s * ex.hi) / (2 * dg.hi);
      if (cq * du.hi * du.hi <= 1e-31 * (1 + std::fabs(u.hi))) break;
    }
    return u;
  }
  Q fpiq(int64_t c, double x) const {  // binary128 evaluation of the same piecewise definition (data taken as exact)
    int64_t k = seg(c, x); const double* p = PK + c * KS; const double* q = QK + c * KS;
    if (k == 0) return Q(q[1]) * Q(x) / Q(p[1]);
    Q s = SK[c * KS + k];
    return Q(PIK[c * KS + k]) + (Q(q[k]) - s * Q(p[k])) * logq(Q(x) / Q(p[k])) + s * (Q(x) - Q(p[k]));
  }
  Q linvq(int64_t c, Q pi, double guess) const {  // binary128 ln of the inverse, Newton in u = ln p from the binary64 root
    const double* p = PK + c * KS; const double* q = QK + c * KS; const double* P = PIK + c * KS; int64_t n = NK[c];
    if (pi >= Q(P[n - 1])) return logq(Q(p[n - 1]));
    double pid = double(pi);
    int64_t k = int64_t(std::upper_bound(P + 1, P + n, pid) - (P + 1)); k = std::min<int64_t>(std::max<int64_t>(k, 0), n - 2);
    if (k == 0) return logq(pi * Q(p[1]) / Q(q[1] > 0 ? q[1] : 1.0));
    Q s = SK[c * KS + k], a = Q(q[k]) - s * Q(p[k]), lp0 = logq(Q(p[k])), u = Q(std::log(guess > 0 ? guess : p[k]));
    for (int it = 0; it < 12; ++it) {  // quadratic convergence from ~1e-16: a step below 1e-20 leaves an error below 1e-38
      Q ex = expq(u), g = Q(P[k]) + a * (u - lp0) + s * (ex - Q(p[k])) - pi, dg = a + s * ex;
      if (!(dg > 0)) break;
      Q du = g / dg; u -= du;
      if (fabsq(du) <= Q(1e-20) * (1 + fabsq(u))) break;
    }
    return u;
  }
  std::pair<double, double> qrange(int64_t c, double x0, double x1) const {
    double a = fq(c, x0), b = fq(c, x1), lo = std::min(a, b), hi = std::max(a, b);
    const double* p = PK + c * KS; const double* q = QK + c * KS;
    for (int64_t m = 0; m < NK[c]; ++m) if (p[m] > x0 && p[m] < x1) { lo = std::min(lo, q[m]); hi = std::max(hi, q[m]); }
    return {lo, hi};
  }
};

struct PwlCurves {  // v_j(z) = p_{j,b}(H_{j,a}(z)) on (0, U_j]
  Tables T; const int64_t *A, *B;
  // rows whose a and b tables are identical: p_b = H_a^{-1}, so v_j(z) = z exactly on (0, U_j] (v7j, 2026-11-28). Evaluated in
  // that closed form: the generic chain left double-double noise (~1e-32, random sign) against other v = z rows (a shared-
  // first-point row on its joint Henry prefix), and the kinetic sweep chased a crossing at every sign flip (NIST CO2/N2 298
  // row 85 vs row 238; the sweep sub-index of a smoke window never finished).
  std::vector<char> ident;
  bool eqc(int64_t a, int64_t b) const {
    if (a == b) return true;
    if (T.NK[a] != T.NK[b]) return false;
    for (int64_t m = 0; m < T.NK[a]; ++m)
      if (T.PK[a * T.KS + m] != T.PK[b * T.KS + m] || T.QK[a * T.KS + m] != T.QK[b * T.KS + m]) return false;
    return true;
  }
  void init(int64_t N) { ident.assign(size_t(N), 0); for (int64_t j = 0; j < N; ++j) ident[size_t(j)] = eqc(A[j], B[j]) ? 1 : 0; }
  bool unit(int64_t j, double z) const { return ident[size_t(j)] && z <= T.pmax(B[j]); }
  // joint Henry prefix (z below a's first knot and K_a z below b's first-knot spreading pressure): v_j(z) = (K_a / K_b) z exactly.
  // Evaluated in that closed form so that rows with equal (K_a, K_b) (e.g. digitized tables sharing their first point) have
  // bitwise-equal curves there and tie by ID (2026-11-27: the chained p_b(H_a(z)) form left ulp noise that made the kinetic
  // sweep chase spurious crossings between such rows, NIST CH4/H2 298 rows 9-11).
  bool henry(int64_t j, double z) const {
    const double* pa = T.PK + A[j] * T.KS; const double* qa = T.QK + A[j] * T.KS; const double* Pb = T.PIK + B[j] * T.KS;
    const double* qb = T.QK + B[j] * T.KS;
    return qa[1] > 0 && qb[1] > 0 && z < pa[1] && qa[1] / pa[1] * z < Pb[1];
  }
  double hr(int64_t j) const {
    const double* pa = T.PK + A[j] * T.KS; const double* qa = T.QK + A[j] * T.KS; const double* pb = T.PK + B[j] * T.KS; const double* qb = T.QK + B[j] * T.KS;
    return (qa[1] / pa[1]) / (qb[1] / pb[1]);
  }
  double v(int64_t j, double z) const {
    if (ident[size_t(j)]) return std::min(z, T.pmax(B[j]));
    if (henry(j, z)) return hr(j) * z;
    double h = std::min(T.fpi(A[j], z), T.pimax(B[j])); return T.inv(B[j], h);
  }
  // double-double ln v_j(z) - ln z; the joint Henry ratio as a quotient of exact products (the ln z term then cancels in D)
  DD lxd(int64_t j, double z, double guess, DD lz) const {
    const double* pa = T.PK + A[j] * T.KS; const double* qa = T.QK + A[j] * T.KS; const double* pb = T.PK + B[j] * T.KS; const double* qb = T.QK + B[j] * T.KS;
    if (unit(j, z)) return dd(0.0);
    if (henry(j, z)) return dd_log(two_prod(qa[1], pb[1]) / two_prod(pa[1], qb[1]));
    DD h = T.fpid(A[j], z, lz); double pm = T.pimax(B[j]); if (h.hi > pm || (h.hi == pm && h.lo > 0)) h = dd(pm);
    return T.linvd(B[j], h, guess) - lz;
  }
  // binary128 ln v_j(z) - ln z; the joint Henry ratio as an exact-product quotient (the ln z term then cancels in D)
  Q lxq(int64_t j, double z, double guess, Q lz) const {
    const double* pa = T.PK + A[j] * T.KS; const double* qa = T.QK + A[j] * T.KS; const double* pb = T.PK + B[j] * T.KS; const double* qb = T.QK + B[j] * T.KS;
    if (unit(j, z)) return Q(0);
    if (henry(j, z)) return logq((Q(qa[1]) * Q(pb[1])) / (Q(pa[1]) * Q(qb[1])));
    Q h = T.fpiq(A[j], z), pm = T.pimax(B[j]); if (h > pm) h = pm;
    return T.linvq(B[j], h, guess) - lz;
  }
  std::pair<double, double> drange(int64_t j, double z0, double z1, double v0, double v1) const {
    if (unit(j, z1) || henry(j, z1)) return {1.0, 1.0};  // d ln v / d ln z = 1 exactly (identical tables; joint Henry prefix)
    auto a = T.qrange(A[j], z0, z1); auto b = T.qrange(B[j], v0, v1);
    return {b.second > 0 ? a.first / b.second : 0.0, b.first > 0 ? a.second / b.first : INF};
  }
  bool same(int64_t i, int64_t j) const { return eqc(A[i], A[j]) && eqc(B[i], B[j]); }
  double identical_from(int64_t, int64_t) const { return HUGE_VAL; }  // PWL rows: identical only when same() (checked first)
  double cap(int64_t j) const {
    double Cj = std::min(T.pimax(A[j]), T.pimax(B[j]));
    return Cj >= T.pimax(A[j]) ? T.pmax(A[j]) : T.inv(A[j], std::min(Cj, T.pimax(A[j])));
  }
};

// Antoine pair rows for the eligible-throughout roster of a window (two-sided support made one-sided): params per row
// (Aa, Ba, Ca, Ab, Bb, Cb, Tlo, Thi), ln p = A - B/(T + C), p in Pa. z = p_a(T); on [L_j, U_j] = [p_a(Tlo), p_a(Thi)]
// v_j(z) = p_b(T_a(z)); below L_j the curve is extended by v_j(L_j) z / L_j (G stays decreasing and exceeds G(L_j) >= 1, so
// a row eligible throughout the window never passes a level test below L_j: the fixed-roster problem is one-sided).
struct AntCurves {
  const double* Pm; std::vector<double> Lz, vL;
  void init(int64_t N) {
    Lz.resize(N); vL.resize(N);
    for (int64_t j = 0; j < N; ++j) { const double* q = Pm + 8 * j; Lz[j] = std::exp(q[0] - q[1] / (q[6] + q[2])); vL[j] = std::exp(q[3] - q[4] / (q[6] + q[5])); }
  }
  double Tz(int64_t j, double z) const { const double* q = Pm + 8 * j; return q[1] / (q[0] - std::log(z)) - q[2]; }
  double v(int64_t j, double z) const {
    if (z <= Lz[j]) return vL[j] * z / Lz[j];
    const double* q = Pm + 8 * j; return std::exp(q[3] - q[4] / (Tz(j, z) + q[5]));
  }
  DD lxd(int64_t j, double z, double, DD lz) const {  // double-double ln v_j(z) - ln z
    const double* q = Pm + 8 * j;
    if (z <= Lz[j]) return (dd(q[3]) - dd(q[4]) / (dd(q[6]) + dd(q[5]))) - (dd(q[0]) - dd(q[1]) / (dd(q[6]) + dd(q[2])));
    DD Tq = dd(q[1]) / (dd(q[0]) - lz) - dd(q[2]); return (dd(q[3]) - dd(q[4]) / (Tq + dd(q[5]))) - lz;
  }
  Q lxq(int64_t j, double z, double, Q lz) const {  // binary128 ln v_j(z) - ln z
    const double* q = Pm + 8 * j;
    if (z <= Lz[j]) {  // ln(vL / L), without exp
      return (Q(q[3]) - Q(q[4]) / (Q(q[6]) + Q(q[5]))) - (Q(q[0]) - Q(q[1]) / (Q(q[6]) + Q(q[2])));
    }
    Q Tq = Q(q[1]) / (Q(q[0]) - lz) - Q(q[2]); return (Q(q[3]) - Q(q[4]) / (Tq + Q(q[5]))) - lz;
  }
  double r(int64_t j, double T) const {  // d ln v / d ln z on the Antoine part
    const double* q = Pm + 8 * j; double a = T + q[2], b = T + q[5]; return (q[4] / (b * b)) / (q[1] / (a * a));
  }
  std::pair<double, double> drange(int64_t j, double z0, double z1, double, double) const {
    if (z1 <= Lz[j]) return {1.0, 1.0};
    double za = std::max(z0, Lz[j]), ra = r(j, Tz(j, za)), rb = r(j, Tz(j, z1)), lo = std::min(ra, rb), hi = std::max(ra, rb);  // r monotone in T
    if (z0 < Lz[j]) { lo = std::min(lo, 1.0); hi = std::max(hi, 1.0); }
    return {lo, hi};
  }
  bool same(int64_t i, int64_t j) const { for (int m = 0; m < 8; ++m) if (Pm[8 * i + m] != Pm[8 * j + m]) return false; return true; }
  // Rows with the same six Antoine coefficients and different validity limits coincide for z >= max(Lz_i, Lz_j), where both
  // use the Antoine branch with identical inputs (D = 0 exactly). v7i, 2026-11-27: without this the crossing search bisected
  // such an interval to width tol everywhere and stopped at its work limit (unresolved; Antoine rosters, results/window/v7g).
  double identical_from(int64_t i, int64_t j) const {
    for (int m = 0; m < 6; ++m) if (Pm[8 * i + m] != Pm[8 * j + m]) return HUGE_VAL;
    return std::max(Lz[i], Lz[j]);
  }
  double cap(int64_t j) const { const double* q = Pm + 8 * j; return std::exp(q[0] - q[1] / (q[7] + q[2])); }
};

struct Ev { double z; int64_t seq; int kind; int64_t i, j; };  // kind 0 = death, 1 = swap
struct EvCmp { bool operator()(const Ev& a, const Ev& b) const { return a.z > b.z || (a.z == b.z && a.seq > b.seq); } };

struct IndexBase {  // build outputs shared by every curve family (the exported accessors work on this)
  int64_t N; int64_t K, L; double tol;
  std::vector<double> U, vU;
  std::vector<double> EB; std::vector<int64_t> ELS; std::vector<double> EVS; std::vector<int64_t> ECNT;  // events
  uint64_t evals = 0, splits = 0, near_tangent = 0, unresolved = 0, tie_junction = 0, swap_guard = 0; std::vector<int64_t> pool_sizes;
  std::vector<int64_t> rank_row, rank_val; std::vector<char> ranked;  // exact inclusive cap ranks (<= K) of rows dying in a pool
  std::vector<double> EVR;  // right-end values: v of LS[m] rows at B[m+1]
  std::vector<int64_t> pos;
  virtual ~IndexBase() {}
};

template <class CV> struct IndexT : IndexBase {
  CV C;

  double v(int64_t j, double z) { ++evals; return C.v(j, z); }
  uint64_t refined = 0; double lz_z = -1.0; DD lz_v = {0.0, 0.0};
  // filtered log-difference from given binary64 values vi = v_i(z), vj = v_j(z)
  double diag_maxerr = 0.0, diag_dd_maxerr = 0.0; uint64_t diag_n = 0, diag_big = 0; double diag_arg[7] = {0}; uint64_t diag_hist[20] = {0};  // FILT_DIAG builds only: max |binary64 D - binary128 D| over all comparisons
  double Dv(int64_t i, int64_t j, double z, double vi, double vj) {
    double d = std::log(vi) - std::log(vj);
#ifdef FILT_DIAG
    { Q lz = logq(Q(z)); Q dQ = C.lxq(i, z, vi, lz) - C.lxq(j, z, vj, lz); double dq = double(dQ), e = std::fabs(d - dq); ++diag_n;
      DD lzd = dd_log(dd(z)), dD = C.lxd(i, z, vi, lzd) - C.lxd(j, z, vj, lzd);
      diag_dd_maxerr = std::max(diag_dd_maxerr, double(fabsq((Q(dD.hi) + Q(dD.lo)) - dQ)));
      if (e > diag_maxerr) { diag_maxerr = e; diag_arg[0] = double(i); diag_arg[1] = double(j); diag_arg[2] = z; diag_arg[3] = d; diag_arg[4] = dq; diag_arg[5] = vi; diag_arg[6] = vj; }
      int dec = std::fabs(d) == 0 ? 0 : std::min(19, std::max(1, int(-std::floor(std::log10(std::fabs(d))))));  // bucket by |d| decade
      ++diag_hist[dec]; if (e > 1e-13) ++diag_big; }
#endif
    if (std::fabs(d) > FILT) return d;
    ++refined;
    if (z != lz_z) { lz_z = z; lz_v = dd_log(dd(z)); }  // sorts and cap ranks compare many pairs at one abscissa
    DD lz = lz_v, x = C.lxd(i, z, vi, lz) - C.lxd(j, z, vj, lz);
    if (x.hi == 0 && x.lo == 0) return 0.0;
    return x.hi + x.lo;
  }
  double D(int64_t i, int64_t j, double z) { return Dv(i, j, z, v(i, z), v(j, z)); }
  static bool above(int64_t i, int64_t j, double d) { return d > 0 || (d == 0 && i < j); }
  bool before(int64_t i, int64_t j, double z, double vi, double vj) { return i != j && above(i, j, Dv(i, j, z, vi, vj)); }
  bool same(int64_t i, int64_t j) const { return C.same(i, j); }
  std::pair<double, double> drange(int64_t j, double z0, double z1) { double v0 = v(j, z0), v1 = v(j, z1); return C.drange(j, z0, z1, v0, v1); }
  // earliest z in (z0, zend] where i (above at z0) falls below j, or -1
  double crossing(int64_t i, int64_t j, double z0, double zend) {
    if (zend <= z0) return -1;
    if (same(i, j)) return -1;
    struct Iv { double lo, hi, dlo, dhi; };
    std::vector<Iv> st; st.push_back({z0, zend, D(i, j, z0), D(i, j, zend)}); int64_t work = 0;
    double ztie = st[0].dlo == 0 ? z0 : (st[0].dhi == 0 ? zend : -1.0);  // last abscissa where the pair tied exactly (D = 0)
    const double zid = C.identical_from(i, j);  // the rows coincide identically on [zid, inf) (HUGE_VAL: never)
    while (!st.empty()) {
      Iv w = st.back(); st.pop_back();
      if (++work > 20000) { ++unresolved; return -1; }
      auto ri = drange(i, w.lo, w.hi), rj = drange(j, w.lo, w.hi);
      double rmin = ri.first - rj.second, rmax = ri.second - rj.first, du = std::log(w.hi / w.lo);
      if (rmin == 0 && rmax == 0) continue;  // D constant on [lo, hi] in exact arithmetic: no sign change (2026-11-27)
      if (w.dlo == 0 && w.dhi == 0 && w.lo >= zid) continue;  // identical rows on [lo, hi]: D = 0 throughout, ID order (v7i)
      bool alo = above(i, j, w.dlo), ahi = above(i, j, w.dhi);
      if (rmin >= 0 || rmax <= 0) {
        if (ahi) continue;
        double l = w.lo, h = w.hi;
        while (h / l - 1 > tol) { double m = std::sqrt(l * h); if (above(i, j, D(i, j, m))) l = m; else h = m; }
        return h;
      }
      if (ahi && alo && w.dlo > 0 && w.dhi > 0 && w.dlo + w.dhi > std::max(-rmin, rmax) * du) continue;
      if (w.hi / w.lo - 1 <= tol) {
        if (!ahi) return w.hi;
        // both ends keep the order; a double crossing inside a width-tol interval cannot be excluded. Within 1e-9 (relative)
        // of an exact tie of the pair (D = 0: rows coinciding up to a shared knot, e.g. a shared first point) this is the
        // second-order separation of tied rows, counted apart (tie_junction, reported); otherwise near_tangent (gate G3).
        bool nearTie = ztie > 0 && std::min(std::fabs(std::log(w.lo / ztie)), std::fabs(std::log(w.hi / ztie))) <= 1e-9;
        if (w.dlo == 0 || w.dhi == 0 || nearTie) ++tie_junction; else ++near_tangent;
        continue;
      }
      double m = std::sqrt(w.lo * w.hi), dm = D(i, j, m); ++splits;
      if (dm == 0) ztie = m;
      st.push_back({m, w.hi, dm, w.dhi}); st.push_back({w.lo, m, w.dlo, dm});
    }
    return -1;
  }
  void record(double z, const std::vector<int64_t>& top) {
    EB.push_back(z); int64_t c = int64_t(top.size()); ECNT.push_back(c);
    for (int64_t r = 0; r < L; ++r) { ELS.push_back(r < c ? top[r] : -1); EVS.push_back(r < c ? v(top[r], z) : NAN); }
  }
  bool last_equals(const std::vector<int64_t>& top) const {
    if (EB.empty()) return false; int64_t m = int64_t(EB.size()) - 1;
    if (ECNT[m] != int64_t(top.size())) return false;
    for (int64_t r = 0; r < ECNT[m]; ++r) if (ELS[m * L + r] != top[r]) return false;
    return true;
  }
  void kinetic(double a, double b, const std::vector<int64_t>& pool) {
    std::vector<int64_t> al; std::vector<double> va;
    for (int64_t j : pool) if (U[j] > a) { al.push_back(j); va.push_back(v(j, a)); }  // alive on (a, b]: strict (fixture Z, Gemini r6)
    std::vector<double> lbs; for (size_t t = 0; t < al.size(); ++t) if (U[al[t]] >= b) lbs.push_back(va[t]);
    double tau = -INF;
    if (int64_t(lbs.size()) >= L) { std::nth_element(lbs.begin(), lbs.begin() + (L - 1), lbs.end(), std::greater<double>()); tau = lbs[L - 1]; }
    std::vector<int64_t> rows; std::vector<double> vrow;
    for (size_t t = 0; t < al.size(); ++t) { double ub = v(al[t], std::min(b, U[al[t]])); if (ub >= tau * (1 - 1e-12)) { rows.push_back(al[t]); vrow.push_back(va[t]); } }
    std::vector<int64_t> idx(rows.size()); for (size_t t = 0; t < idx.size(); ++t) idx[t] = int64_t(t);
    std::sort(idx.begin(), idx.end(), [&](int64_t x, int64_t y) { return before(rows[x], rows[y], a, vrow[x], vrow[y]); });
    std::vector<int64_t> order(rows.size()); for (size_t t = 0; t < idx.size(); ++t) order[t] = rows[idx[t]];
    for (size_t t = 0; t < order.size(); ++t) pos[order[t]] = int64_t(t);
    auto endz = [&](int64_t j) { return std::min(b, U[j]); };
    std::priority_queue<Ev, std::vector<Ev>, EvCmp> ev; int64_t seq = 0;
    for (size_t p = 0; p + 1 < order.size(); ++p) {
      double zc = crossing(order[p], order[p + 1], a, std::min(endz(order[p]), endz(order[p + 1])));
      if (zc > 0) ev.push({zc, seq++, 1, order[p], order[p + 1]});
    }
    for (int64_t j : rows) if (U[j] <= b) ev.push({U[j], seq++, 0, j, -1});
    std::vector<int64_t> prev(order.begin(), order.begin() + std::min<size_t>(L, order.size()));
    // termination guard (v7j): crossings of pairs at sign flips of rounding noise could otherwise advance z by ~tol per event
    int64_t nswap = 0; const int64_t swapmax = 1000000 + 50 * int64_t(order.size()) * int64_t(order.size());
    while (!ev.empty()) {
      double z = ev.top().z, zrec = z; int64_t rounds = 0;  // cascade recorded at its LAST event (Gemini r5 bug 1)
      while (!ev.empty() && ev.top().z <= z * (1 + 4 * tol)) {
        if (++rounds > 50 * (int64_t(order.size()) + 1)) { ++unresolved; break; }
        std::vector<Ev> batch;
        while (!ev.empty() && ev.top().z <= z * (1 + 4 * tol)) { batch.push_back(ev.top()); ev.pop(); }
        std::stable_sort(batch.begin(), batch.end(), [](const Ev& x, const Ev& y) { return x.kind < y.kind; });
        for (const Ev& e : batch) zrec = std::max(zrec, e.z);
        for (const Ev& e : batch) {  // exact rank at the inclusive cap, before any death of this batch is applied
          if (e.kind != 0 || pos[e.i] < 0 || ranked[e.i]) continue;
          ranked[e.i] = 1; double vj = v(e.i, U[e.i]); int64_t r = 1;
          for (int64_t x : order) {
            if (x == e.i || U[x] < U[e.i]) continue;  // rank among rows alive at the inclusive cap
            double vx = v(x, U[e.i]); if (before(x, e.i, U[e.i], vx, vj)) ++r;
            if (r > K) break;
          }
          if (r <= K) { rank_row.push_back(e.i); rank_val.push_back(r); }
        }
        for (const Ev& e : batch) {
          std::vector<int64_t> touch;
          if (e.kind == 1) {
            int64_t p = pos[e.i];
            if (p < 0 || pos[e.j] < 0 || p + 1 >= int64_t(order.size()) || order[p + 1] != e.j) continue;
            std::swap(order[p], order[p + 1]); pos[order[p]] = p; pos[order[p + 1]] = p + 1; touch = {p - 1, p, p + 1};
            if (++nswap > swapmax) { ++unresolved; ++swap_guard; while (!ev.empty()) ev.pop(); break; }
          } else {
            int64_t p = pos[e.i]; if (p < 0) continue;
            order.erase(order.begin() + p); pos[e.i] = -1;
            for (size_t t = size_t(p); t < order.size(); ++t) pos[order[t]] = int64_t(t);
            touch = {p - 1};
          }
          for (int64_t q : touch)
            if (q >= 0 && q + 1 < int64_t(order.size())) {
              double zc = crossing(order[q], order[q + 1], e.z, std::min(endz(order[q]), endz(order[q + 1])));
              if (zc > 0) ev.push({zc, seq++, 1, order[q], order[q + 1]});
            }
        }
      }
      std::vector<int64_t> top(order.begin(), order.begin() + std::min<size_t>(L, order.size()));
      if (top != prev) { record(zrec, top); prev = top; }
    }
    for (int64_t j : order) pos[j] = -1;
  }
  void ordered(double z, const std::vector<int64_t>& pool, std::vector<int64_t>& top) {
    std::vector<std::pair<double, int64_t>> t;
    for (int64_t j : pool) if (U[j] > z) t.push_back({v(j, z), j});  // list at abscissa z describes (z, z+): strict (fixture Z)
    size_t n = std::min<size_t>(L, t.size());
    std::partial_sort(t.begin(), t.begin() + n, t.end(), [&](const std::pair<double, int64_t>& x, const std::pair<double, int64_t>& y) {
      return before(x.second, y.second, z, x.first, y.first); });
    top.clear(); for (size_t r = 0; r < n; ++r) top.push_back(t[r].second);
  }
  void build(double zmin, double zmax, int64_t Gc) {
    U.resize(N); vU.resize(N); pos.assign(N, -1); ranked.assign(N, 0);
    for (int64_t j = 0; j < N; ++j) {
      U[j] = C.cap(j); vU[j] = v(j, U[j]);
    }
    std::vector<double> zc(Gc + 1);
    for (int64_t c = 0; c <= Gc; ++c) zc[c] = std::exp(std::log(zmin) + (std::log(zmax) - std::log(zmin)) * double(c) / double(Gc));
    std::vector<double> V0(N), V1(N);
    for (int64_t j = 0; j < N; ++j) V1[j] = U[j] >= zc[0] ? v(j, zc[0]) : NAN;
    std::vector<int64_t> top;
    for (int64_t c = 0; c < Gc; ++c) {
      double z0 = zc[c], z1 = zc[c + 1]; std::swap(V0, V1);
      for (int64_t j = 0; j < N; ++j) V1[j] = U[j] >= z1 ? v(j, z1) : NAN;
      std::vector<double> lbs; for (int64_t j = 0; j < N; ++j) if (U[j] >= z1) lbs.push_back(V0[j]);
      double tau = -INF;
      if (int64_t(lbs.size()) >= L) { std::nth_element(lbs.begin(), lbs.begin() + (L - 1), lbs.end(), std::greater<double>()); tau = lbs[L - 1]; }
      std::vector<int64_t> pool;
      for (int64_t j = 0; j < N; ++j) if (U[j] > z0) { double ub = U[j] >= z1 ? V1[j] : vU[j]; if (ub >= tau * (1 - 1e-12)) pool.push_back(j); }
      pool_sizes.push_back(int64_t(pool.size()));
      ordered(z0, pool, top);
      if (!last_equals(top)) record(z0, top);
      kinetic(z0, z1, pool);
    }
    int64_t M = int64_t(EB.size()); EVR.assign(size_t(M) * L, NAN);
    for (int64_t m = 0; m + 1 < M; ++m)
      for (int64_t r = 0; r < ECNT[m]; ++r) EVR[m * L + r] = v(ELS[m * L + r], EB[m + 1]);
  }
};
using Index = IndexT<PwlCurves>;
using AIndex = IndexT<AntCurves>;
}  // namespace

extern "C" {
void* ci_build_antoine(int64_t N, const double* params, int64_t K, double zmin, double zmax, int64_t Gc, double tol) {
  AIndex* ix = new AIndex(); ix->C.Pm = params; ix->C.init(N); ix->N = N; ix->K = K; ix->L = K + 1; ix->tol = tol;
  ix->build(zmin, zmax, Gc); return static_cast<void*>(static_cast<IndexBase*>(ix));
}
void* ci_build(int64_t NC, int64_t KS, const double* PK, const double* QK, const double* PIK, const double* SK, const int64_t* NK,
               int64_t N, const int64_t* A, const int64_t* B, int64_t K, double zmin, double zmax, int64_t Gc, double tol) {
  Index* ix = new Index(); ix->C.T = Tables{NC, KS, PK, QK, PIK, SK, NK}; ix->C.T.LPKC.resize(NC); ix->C.A = A; ix->C.B = B; ix->N = N; ix->K = K; ix->L = K + 1; ix->tol = tol;
  ix->C.init(N); ix->build(zmin, zmax, Gc); return static_cast<void*>(static_cast<IndexBase*>(ix));
}
void ci_sizes(void* h, int64_t* out) {
  IndexBase* ix = static_cast<IndexBase*>(h); out[0] = int64_t(ix->EB.size()); out[1] = ix->L; out[2] = int64_t(ix->evals); out[3] = int64_t(ix->splits);
  out[4] = int64_t(ix->near_tangent); out[5] = int64_t(ix->unresolved); out[6] = int64_t(ix->pool_sizes.size()); out[7] = int64_t(ix->rank_row.size());
}
void ci_fill2(void* h, double* VSR, int64_t* rrow, int64_t* rval) {
  IndexBase* ix = static_cast<IndexBase*>(h);
  std::memcpy(VSR, ix->EVR.data(), ix->EVR.size() * sizeof(double));
  std::memcpy(rrow, ix->rank_row.data(), ix->rank_row.size() * sizeof(int64_t)); std::memcpy(rval, ix->rank_val.data(), ix->rank_val.size() * sizeof(int64_t));
}
void ci_fill(void* h, double* B, int64_t* LS, double* VS, int64_t* CNT, double* U, double* vU, int64_t* pools) {
  IndexBase* ix = static_cast<IndexBase*>(h); size_t M = ix->EB.size();
  std::memcpy(B, ix->EB.data(), M * sizeof(double)); std::memcpy(LS, ix->ELS.data(), M * ix->L * sizeof(int64_t));
  std::memcpy(VS, ix->EVS.data(), M * ix->L * sizeof(double)); std::memcpy(CNT, ix->ECNT.data(), M * sizeof(int64_t));
  std::memcpy(U, ix->U.data(), ix->N * sizeof(double)); std::memcpy(vU, ix->vU.data(), ix->N * sizeof(double));
  std::memcpy(pools, ix->pool_sizes.data(), ix->pool_sizes.size() * sizeof(int64_t));
}
void ci_free(void* h) { delete static_cast<IndexBase*>(h); }
double ci_diag(void* h, int64_t* n) {  // FILT_DIAG builds: max |binary64 D - binary128 D| and the number of comparisons
  IndexBase* b = static_cast<IndexBase*>(h);
  if (auto* p = dynamic_cast<Index*>(b)) { *n = int64_t(p->diag_n); return p->diag_maxerr; }
  if (auto* p = dynamic_cast<AIndex*>(b)) { *n = int64_t(p->diag_n); return p->diag_maxerr; }
  return -1.0;
}
void ci_diag2(void* h, double* arg7, int64_t* hist20, int64_t* big) {
  IndexBase* b = static_cast<IndexBase*>(h);
  if (auto* p = dynamic_cast<Index*>(b)) { for (int t = 0; t < 7; ++t) arg7[t] = p->diag_arg[t]; for (int t = 0; t < 20; ++t) hist20[t] = int64_t(p->diag_hist[t]); *big = int64_t(p->diag_big); }
}
double ci_diag_dd(void* h) {  // FILT_DIAG builds: max |double-double D - binary128 D|
  IndexBase* b = static_cast<IndexBase*>(h);
  if (auto* p = dynamic_cast<Index*>(b)) return p->diag_dd_maxerr;
  if (auto* p = dynamic_cast<AIndex*>(b)) return p->diag_dd_maxerr;
  return -1.0;
}
int64_t ci_tie_junction(void* h) { return int64_t(static_cast<IndexBase*>(h)->tie_junction); }
int64_t ci_swap_guard(void* h) { return int64_t(static_cast<IndexBase*>(h)->swap_guard); }
int64_t ci_refined(void* h) {  // binary128 re-evaluations by the floating-point filter (v7b)
  IndexBase* b = static_cast<IndexBase*>(h);
  if (auto* p = dynamic_cast<Index*>(b)) return int64_t(p->refined);
  if (auto* p = dynamic_cast<AIndex*>(b)) return int64_t(p->refined);
  return -1;
}

// batched point top-k on a built index given as arrays (works for an index built anywhere):
// B (M), VS (M x L, row-major), LS (M x L), R (nR relevant caps, sorted by RU ascending), RU, a1R, a2R.
// out_ids (nq x k), out_status (0 ok, 1 below range, 2 underfill/beyond), out_preds.
void ci_point(int64_t M, int64_t L, const double* B, const double* VS, const int64_t* LS, int64_t nR, const int64_t* R, const double* RU,
              const double* a1R, const double* a2R, int64_t nq, const double* F1, const double* F2, int64_t k, int64_t* out_ids,
              int64_t* out_status, int64_t* out_preds);
// per-thread CPU time in microseconds (2026-11-28: the primary clock of every reported time; robust to time-slicing by other
// tenants of the shared host); wall time is reported beside it
static double thread_cpu_us() { timespec ts; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts); return double(ts.tv_sec) * 1e6 + double(ts.tv_nsec) * 1e-3; }
// same, plus the wall time inside C++ (microseconds) in *out_us: the sampler is charged like the window operator (core time only)
void ci_point_t(int64_t M, int64_t L, const double* B, const double* VS, const int64_t* LS, int64_t nR, const int64_t* R, const double* RU,
                const double* a1R, const double* a2R, int64_t nq, const double* F1, const double* F2, int64_t k, int64_t* out_ids,
                int64_t* out_status, int64_t* out_preds, double* out_us) {
  auto t0 = std::chrono::steady_clock::now();
  ci_point(M, L, B, VS, LS, nR, R, RU, a1R, a2R, nq, F1, F2, k, out_ids, out_status, out_preds);
  *out_us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count();
}
// same with out_us[0] = thread CPU time, out_us[1] = wall time (microseconds) (2026-11-28)
void ci_point_t2(int64_t M, int64_t L, const double* B, const double* VS, const int64_t* LS, int64_t nR, const int64_t* R, const double* RU,
                 const double* a1R, const double* a2R, int64_t nq, const double* F1, const double* F2, int64_t k, int64_t* out_ids,
                 int64_t* out_status, int64_t* out_preds, double* out_us) {
  auto t0 = std::chrono::steady_clock::now(); const double c0 = thread_cpu_us();
  ci_point(M, L, B, VS, LS, nR, R, RU, a1R, a2R, nq, F1, F2, k, out_ids, out_status, out_preds);
  out_us[0] = thread_cpu_us() - c0; out_us[1] = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count();
}
void ci_point(int64_t M, int64_t L, const double* B, const double* VS, const int64_t* LS, int64_t nR, const int64_t* R, const double* RU,
              const double* a1R, const double* a2R, int64_t nq, const double* F1, const double* F2, int64_t k, int64_t* out_ids,
              int64_t* out_status, int64_t* out_preds) {
  std::vector<double> sRU; std::vector<int64_t> sR;
  for (int64_t t = 0; t < nq; ++t) {
    double f1 = F1[t], f2 = F2[t]; sRU.clear(); sR.clear();
    for (int64_t r = 0; r < nR; ++r) if (a1R[r] * f1 + a2R[r] * f2 <= 1 + 1e-15) { sRU.push_back(RU[r]); sR.push_back(R[r]); }  // RU ascending
    int64_t lo = 0, hi = M, preds = 0;
    while (lo < hi) {
      int64_t mid = (lo + hi) / 2; ++preds; double Z = B[mid];
      int64_t msh = int64_t(std::upper_bound(sRU.begin(), sRU.end(), Z) - sRU.begin()), rr = k - msh; bool ok;
      if (rr <= 0) ok = true; else if (Z <= f1) ok = false; else if (rr > L) ok = false;
      else { double vv = VS[mid * L + rr - 1]; ok = std::isfinite(vv) && f1 / Z + f2 / vv <= 1.0; }
      if (ok) hi = mid; else lo = mid + 1;
    }
    out_preds[t] = preds;
    if (lo == 0 || lo == M) { out_status[t] = lo == 0 ? 1 : 2; for (int64_t r = 0; r < k; ++r) out_ids[t * k + r] = -1; continue; }
    int64_t m = lo - 1; double Z = B[m]; int64_t ns = int64_t(std::upper_bound(sRU.begin(), sRU.end(), Z) - sRU.begin()), w = 0;
    for (int64_t r = 0; r < ns && w < k; ++r) out_ids[t * k + w++] = sR[r];
    for (int64_t r = 0; r < L && w < k; ++r) {
      int64_t id = LS[m * L + r]; if (id < 0) break;
      bool dup = false; for (int64_t q = 0; q < ns; ++q) if (sR[q] == id) { dup = true; break; }
      if (!dup) out_ids[t * k + w++] = id;
    }
    for (; w < k; ++w) out_ids[t * k + w] = -1;
    out_status[t] = 0;
  }
}
}
