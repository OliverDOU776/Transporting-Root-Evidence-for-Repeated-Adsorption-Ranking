// Compiled CollapseIndex: certified build of the in-domain ordered top-L list of the curves v_j(z) = p_{j,b}(H_{j,a}(z))
// on (0, U_j] (PWL isotherm tables with an origin prefix), plus batched point top-k queries. Mirrors code/collapse/cindex.py
// (coarse log cells, sound monotone pruning, kinetic sorted list with certified pair certificates, cascade folding).
// Build: g++ -O3 -march=native -shared -fPIC -o libcindex.so cindex.cpp
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <queue>
#include <vector>

namespace {
const double INF = std::numeric_limits<double>::infinity();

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
  double fpi(int64_t c, double x) const {
    int64_t k = seg(c, x); const double* p = PK + c * KS; const double* q = QK + c * KS;
    if (k == 0) return q[1] / p[1] * x;
    double s = SK[c * KS + k];
    return PIK[c * KS + k] + (q[k] - s * p[k]) * std::log(x / p[k]) + s * (x - p[k]);
  }
  double fq(int64_t c, double x) const {
    int64_t k = seg(c, x); return QK[c * KS + k] + SK[c * KS + k] * (x - PK[c * KS + k]);
  }
  double inv(int64_t c, double pi) const {
    const double* p = PK + c * KS; const double* q = QK + c * KS; const double* P = PIK + c * KS; int64_t n = NK[c];
    if (pi >= P[n - 1]) return p[n - 1];
    int64_t k = int64_t(std::upper_bound(P + 1, P + n, pi) - (P + 1)); k = std::min<int64_t>(std::max<int64_t>(k, 0), n - 2);
    if (k == 0) return pi * p[1] / (q[1] > 0 ? q[1] : 1.0);
    double s = SK[c * KS + k], a = q[k] - s * p[k], lp0 = std::log(p[k]), lp1 = std::log(p[k + 1]), pi0 = P[k], pi1 = P[k + 1];
    double fr = std::min(1.0, std::max(0.0, (pi - pi0) / (pi1 - pi0))), u = lp0 + fr * (lp1 - lp0), lo = lp0, hi = lp1;
    for (int it = 0; it < 60; ++it) {  // safeguarded Newton in u = ln p (g increasing in u)
      double ex = std::exp(u), g = pi0 + a * (u - lp0) + s * (ex - p[k]) - pi, dg = a + s * ex;
      if (g > 0) hi = u; else lo = u;
      double un = dg > 0 ? u - g / dg : 0.5 * (lo + hi);
      if (!(un > lo && un < hi)) un = 0.5 * (lo + hi);
      if (std::fabs(un - u) <= 1e-16 * std::max(1.0, std::fabs(u))) { u = un; break; }
      u = un;
    }
    return std::exp(u);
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
  double v(int64_t j, double z) const { double h = std::min(T.fpi(A[j], z), T.pimax(B[j])); return T.inv(B[j], h); }
  std::pair<double, double> drange(int64_t j, double z0, double z1, double v0, double v1) const {
    auto a = T.qrange(A[j], z0, z1); auto b = T.qrange(B[j], v0, v1);
    return {b.second > 0 ? a.first / b.second : 0.0, b.first > 0 ? a.second / b.first : INF};
  }
  bool same(int64_t i, int64_t j) const {
    auto eq = [&](int64_t a, int64_t b) {
      if (a == b) return true;
      if (T.NK[a] != T.NK[b]) return false;
      for (int64_t m = 0; m < T.NK[a]; ++m)
        if (T.PK[a * T.KS + m] != T.PK[b * T.KS + m] || T.QK[a * T.KS + m] != T.QK[b * T.KS + m]) return false;
      return true;
    };
    return eq(A[i], A[j]) && eq(B[i], B[j]);
  }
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
  double cap(int64_t j) const { const double* q = Pm + 8 * j; return std::exp(q[0] - q[1] / (q[7] + q[2])); }
};

struct Ev { double z; int64_t seq; int kind; int64_t i, j; };  // kind 0 = death, 1 = swap
struct EvCmp { bool operator()(const Ev& a, const Ev& b) const { return a.z > b.z || (a.z == b.z && a.seq > b.seq); } };

struct IndexBase {  // build outputs shared by every curve family (the exported accessors work on this)
  int64_t N; int64_t K, L; double tol;
  std::vector<double> U, vU;
  std::vector<double> EB; std::vector<int64_t> ELS; std::vector<double> EVS; std::vector<int64_t> ECNT;  // events
  uint64_t evals = 0, splits = 0, near_tangent = 0, unresolved = 0; std::vector<int64_t> pool_sizes;
  std::vector<int64_t> rank_row, rank_val; std::vector<char> ranked;  // exact inclusive cap ranks (<= K) of rows dying in a pool
  std::vector<double> EVR;  // right-end values: v of LS[m] rows at B[m+1]
  std::vector<int64_t> pos;
  virtual ~IndexBase() {}
};

template <class CV> struct IndexT : IndexBase {
  CV C;

  double v(int64_t j, double z) { ++evals; return C.v(j, z); }
  double D(int64_t i, int64_t j, double z) { return std::log(v(i, z)) - std::log(v(j, z)); }
  static bool above(int64_t i, int64_t j, double d) { return d > 0 || (d == 0 && i < j); }
  bool same(int64_t i, int64_t j) const { return C.same(i, j); }
  std::pair<double, double> drange(int64_t j, double z0, double z1) { double v0 = v(j, z0), v1 = v(j, z1); return C.drange(j, z0, z1, v0, v1); }
  // earliest z in (z0, zend] where i (above at z0) falls below j, or -1
  double crossing(int64_t i, int64_t j, double z0, double zend) {
    if (zend <= z0) return -1;
    if (same(i, j)) return -1;
    struct Iv { double lo, hi, dlo, dhi; };
    std::vector<Iv> st; st.push_back({z0, zend, D(i, j, z0), D(i, j, zend)}); int64_t work = 0;
    while (!st.empty()) {
      Iv w = st.back(); st.pop_back();
      if (++work > 20000) { ++unresolved; return -1; }
      auto ri = drange(i, w.lo, w.hi), rj = drange(j, w.lo, w.hi);
      double rmin = ri.first - rj.second, rmax = ri.second - rj.first, du = std::log(w.hi / w.lo);
      if (rmin == 0 && rmax == 0 && w.dlo == 0 && w.dhi == 0) continue;
      bool alo = above(i, j, w.dlo), ahi = above(i, j, w.dhi);
      if (rmin >= 0 || rmax <= 0) {
        if (ahi) continue;
        double l = w.lo, h = w.hi;
        while (h / l - 1 > tol) { double m = std::sqrt(l * h); if (above(i, j, D(i, j, m))) l = m; else h = m; }
        return h;
      }
      if (ahi && alo && w.dlo > 0 && w.dhi > 0 && w.dlo + w.dhi > std::max(-rmin, rmax) * du) continue;
      if (w.hi / w.lo - 1 <= tol) { if (!ahi) return w.hi; ++near_tangent; continue; }
      double m = std::sqrt(w.lo * w.hi), dm = D(i, j, m); ++splits;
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
    for (int64_t j : pool) if (U[j] >= a) { al.push_back(j); va.push_back(v(j, a)); }
    std::vector<double> lbs; for (size_t t = 0; t < al.size(); ++t) if (U[al[t]] >= b) lbs.push_back(va[t]);
    double tau = -INF;
    if (int64_t(lbs.size()) >= L) { std::nth_element(lbs.begin(), lbs.begin() + (L - 1), lbs.end(), std::greater<double>()); tau = lbs[L - 1]; }
    std::vector<int64_t> rows; std::vector<double> vrow;
    for (size_t t = 0; t < al.size(); ++t) { double ub = v(al[t], std::min(b, U[al[t]])); if (ub >= tau) { rows.push_back(al[t]); vrow.push_back(va[t]); } }
    std::vector<int64_t> idx(rows.size()); for (size_t t = 0; t < idx.size(); ++t) idx[t] = int64_t(t);
    std::sort(idx.begin(), idx.end(), [&](int64_t x, int64_t y) { return vrow[x] > vrow[y] || (vrow[x] == vrow[y] && rows[x] < rows[y]); });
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
            double vx = v(x, U[e.i]); if (vx > vj || (vx == vj && x < e.i)) ++r;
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
    for (int64_t j : pool) if (U[j] >= z) t.push_back({-v(j, z), j});
    size_t n = std::min<size_t>(L, t.size()); std::partial_sort(t.begin(), t.begin() + n, t.end());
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
      for (int64_t j = 0; j < N; ++j) if (U[j] >= z0) { double ub = U[j] >= z1 ? V1[j] : vU[j]; if (ub >= tau) pool.push_back(j); }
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
  Index* ix = new Index(); ix->C.T = Tables{NC, KS, PK, QK, PIK, SK, NK}; ix->C.A = A; ix->C.B = B; ix->N = N; ix->K = K; ix->L = K + 1; ix->tol = tol;
  ix->build(zmin, zmax, Gc); return static_cast<void*>(static_cast<IndexBase*>(ix));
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

// batched point top-k on a built index given as arrays (works for an index built anywhere):
// B (M), VS (M x L, row-major), LS (M x L), R (nR relevant caps, sorted by RU ascending), RU, a1R, a2R.
// out_ids (nq x k), out_status (0 ok, 1 below range, 2 underfill/beyond), out_preds.
void ci_point(int64_t M, int64_t L, const double* B, const double* VS, const int64_t* LS, int64_t nR, const int64_t* R, const double* RU,
              const double* a1R, const double* a2R, int64_t nq, const double* F1, const double* F2, int64_t k, int64_t* out_ids,
              int64_t* out_status, int64_t* out_preds);
// same, plus the wall time inside C++ (microseconds) in *out_us: the sampler is charged like the window operator (core time only)
void ci_point_t(int64_t M, int64_t L, const double* B, const double* VS, const int64_t* LS, int64_t nR, const int64_t* R, const double* RU,
                const double* a1R, const double* a2R, int64_t nq, const double* F1, const double* F2, int64_t k, int64_t* out_ids,
                int64_t* out_status, int64_t* out_preds, double* out_us) {
  auto t0 = std::chrono::steady_clock::now();
  ci_point(M, L, B, VS, LS, nR, R, RU, a1R, a2R, nq, F1, F2, k, out_ids, out_status, out_preds);
  *out_us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count();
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
