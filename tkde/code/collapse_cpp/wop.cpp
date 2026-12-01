// Exact window operator v3 in C++ (mirrors code/collapse/wop_core.py; see its docstring for the algorithm and its proof
// obligations). Index given as flat arrays: B[M], LS/VS/VSR[M*L] (row ids / values at B[m] / values at B[m+1]), CNT[M];
// relevant rows Rk (rank <= k at their inclusive cap) with caps RU and normals A1, A2. Q = convex polygon (nq vertices).
// Output labels: concatenated, each prefixed by its length; an underfill label starts with -1.
// v4 (2026-11-27): optional exact areas per label (want_area): f-space area and (ln P, y) area, the latter by Green's theorem,
// dA_(lnP,y) = dA_f / (f1 + f2)^2, so the area of a polygon is |sum over edges of -dy * ln(s1/s0)/(s1 - s0)| with s = x + y.
// Labels, witnesses and stats are unchanged from v3 (wop_v3_noarea.cpp); wop_run = wop_run2 with want_area = 0.
// With want_area >= 1 also (wop_extra, 8 doubles): ambiguous support tests (a line whose vertex residuals change sign beyond
// 1e-14 but stay within eps on one side, so the face is NOT split: resolution-limited, GPT r6), their face area (ln P, y);
// area of pieces dropped by the area filter; area of tiny faces; faces with >= 2 distinct labels, their area, the number of
// labels occurring in such faces (cutoff-driven changes under fixed support signs); number of emitted pieces.
// With want_area == 2 the pieces themselves (f-space polygons with their label index) are kept (wop_polys). Build:
//   g++ -O3 -march=native -std=c++17 -shared -fPIC -o libwop.so wop.cpp
#include <algorithm>
#include <chrono>
#include <ctime>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <vector>

namespace {
struct Poly { std::vector<double> x, y; };

bool clip(const Poly& P, double a1, double a2, double side, Poly& out) {  // keep side*(a.f - 1) <= 0
  out.x.clear(); out.y.clear(); size_t n = P.x.size();
  for (size_t i = 0; i < n; ++i) {
    size_t j = (i + 1) % n;
    double gp = side * (a1 * P.x[i] + a2 * P.y[i] - 1), gq = side * (a1 * P.x[j] + a2 * P.y[j] - 1);
    if (gp <= 0) { out.x.push_back(P.x[i]); out.y.push_back(P.y[i]); }
    if (gp * gq < 0) { double t = gp / (gp - gq); out.x.push_back(P.x[i] + t * (P.x[j] - P.x[i])); out.y.push_back(P.y[i] + t * (P.y[j] - P.y[i])); }
  }
  return out.x.size() >= 3;
}

double area_ly(const Poly& P) {
  // area in (ln P, y) of a convex polygon in f-space, exact for straight edges: Green's theorem with the field -1/s + 1/s_ref
  // (s = x + y, s_ref = s at vertex 0; the constant integrates to zero around a closed polygon and removes the cancellation
  // for thin or small polygons): edge term = -dy * (1/s_ref) * int_0^1 (a - t ds)/(s0 + t ds) dt, a = s_ref - s0, ds = s1 - s0.
  double acc = 0; size_t n = P.x.size(); double sr = P.x[0] + P.y[0];
  for (size_t i = 0; i < n; ++i) {
    size_t j = (i + 1) % n; double s0 = P.x[i] + P.y[i], s1 = P.x[j] + P.y[j], dy = P.y[j] - P.y[i];
    double a = sr - s0, ds = s1 - s0, r = ds / s0, I;
    if (std::fabs(r) < 1e-5) I = (a - 0.5 * ds - r * (0.5 * a - ds / 3.0) + r * r * (a / 3.0 - 0.25 * ds)) / s0;
    else I = sr * std::log1p(r) / ds - 1.0;
    acc += -dy * I / sr;
  }
  return std::fabs(acc);
}

double area(const Poly& P) {  // shoelace relative to vertex 0 (translation-stable for small polygons far from the origin)
  double s = 0; size_t n = P.x.size(); double x0 = P.x[0], y0 = P.y[0];
  for (size_t i = 1; i + 1 < n; ++i) s += (P.x[i] - x0) * (P.y[i + 1] - y0) - (P.y[i] - y0) * (P.x[i + 1] - x0);
  return 0.5 * std::fabs(s);
}

struct Face { Poly p; std::vector<char> sup; };  // sup: support pattern of the crossing lines (indexed like Rk)
}  // namespace

struct WopOut {
  std::vector<int64_t> lab; std::vector<double> wit; int64_t stats[10]; std::vector<double> areas;  // 2 per label (f, lnP-y), then totals
  double extra[8] = {0, 0, 0, 0, 0, 0, 0, 0}; std::vector<double> polys;  // polys: [label index, nv, x1..xnv, y1..ynv] ...
};

// per-thread CPU time in microseconds (2026-11-28: the primary clock of every reported time; robust to time-slicing by other
// tenants of the shared host); wall time is reported beside it
static double thread_cpu_us() { timespec ts; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts); return double(ts.tv_sec) * 1e6 + double(ts.tv_nsec) * 1e-3; }
extern "C" {
int64_t wop_timing_fields() { return 2; }  // trailing timing values in wit: thread CPU us, wall us
void* wop_run2(int64_t M, int64_t L, const double* B, const int64_t* LS, const double* VS, const double* VSR, const int64_t* CNT,
              int64_t nR, const int64_t* Rk, const double* RU, const double* A1, const double* A2, int64_t N,
              int64_t nq, const double* QX, const double* QY, int64_t k, double eps, double area_rel, int64_t assume_filled,
              int64_t want_area) {
  auto t0 = std::chrono::steady_clock::now(); const double c0 = thread_cpu_us();
  WopOut* o = new WopOut(); std::memset(o->stats, 0, sizeof(o->stats));
  Poly Q; Q.x.assign(QX, QX + nq); Q.y.assign(QY, QY + nq); double amin = area_rel * area(Q);
  std::vector<char> always(nR, 0); std::vector<int64_t> lines;
  for (int64_t i = 0; i < nR; ++i) {
    double gmin = INFINITY, gmax = -INFINITY;
    for (int64_t v = 0; v < nq; ++v) { double g = A1[i] * QX[v] + A2[i] * QY[v]; gmin = std::min(gmin, g); gmax = std::max(gmax, g); }
    if (gmax <= 1) always[i] = 1; else if (gmin <= 1) lines.push_back(i);
  }
  // group lines with bitwise-equal normals (duplicated rows): cut once, same side
  std::map<std::pair<double, double>, std::vector<int64_t>> groups;
  for (int64_t li : lines) groups[{A1[li], A2[li]}].push_back(li);
  std::vector<Face> faces(1); faces[0].p = Q; faces[0].sup.assign(nR, 0);
  double amb_n = 0, amb_area = 0;
  std::vector<char> known(nR, 0);  // lines whose side is fixed in every face (set per group below)
  Poly a, b;
  for (auto& gr : groups) {
    int64_t li = gr.second[0]; std::vector<Face> nf; nf.reserve(faces.size() * 2);
    for (Face& F : faces) {
      double gmin = INFINITY, gmax = -INFINITY;
      for (size_t v = 0; v < F.p.x.size(); ++v) { double g = A1[li] * F.p.x[v] + A2[li] * F.p.y[v] - 1; gmin = std::min(gmin, g); gmax = std::max(gmax, g); }
      auto setside = [&](Face& G, char s) { for (int64_t m : gr.second) G.sup[m] = s; };
      if (want_area && ((gmax <= eps && gmax > 1e-14 && gmin < -1e-14) || (gmax > eps && gmin >= -eps && gmin < -1e-14))) { amb_n += 1; amb_area += area_ly(F.p); }
      if (gmax <= eps) { setside(F, 1); nf.push_back(std::move(F)); continue; }
      if (gmin >= -eps) { setside(F, 0); nf.push_back(std::move(F)); continue; }
      bool ha = clip(F.p, A1[li], A2[li], 1, a), hb = clip(F.p, A1[li], A2[li], -1, b);
      if (ha) { Face G; G.p = a; G.sup = F.sup; setside(G, 1); nf.push_back(std::move(G)); }
      if (hb) { Face G; G.p = b; G.sup = F.sup; setside(G, 0); nf.push_back(std::move(G)); }
    }
    faces.swap(nf);
  }
  o->stats[0] = int64_t(lines.size()); o->stats[1] = int64_t(faces.size());
  std::map<std::vector<int64_t>, std::pair<double, double>> labels;
  std::map<std::vector<int64_t>, std::pair<double, double>> lab_area;  // filled only when want_area
  double dropped_area = 0, tiny_area = 0, multi_faces = 0, multi_area = 0, npieces = 0;
  std::map<std::vector<int64_t>, char> in_multi; std::vector<std::pair<std::vector<int64_t>, Poly>> pieces;
  std::vector<char> unsupflag(N, 0); std::vector<double> supU; std::vector<int64_t> supIds, unsupIds;
  int64_t preds = 0, clipped = 0, dropped = 0, tiny = 0, under = 0;
  Poly r1, r2;
  for (Face& F : faces) {
    if (area(F.p) <= amin) { ++tiny; if (want_area) tiny_area += area_ly(F.p); continue; }
    supU.clear(); supIds.clear(); unsupIds.clear();
    for (int64_t i = 0; i < nR; ++i) {
      bool s = always[i] || F.sup[i];
      if (s) { supU.push_back(RU[i]); supIds.push_back(Rk[i]); } else { unsupIds.push_back(Rk[i]); unsupflag[Rk[i]] = 1; }
    }
    std::sort(supU.begin(), supU.end());
    if (!assume_filled && int64_t(supIds.size()) < k) {  // assume_filled: caller proved >= k rows supported on all of Q
      ++under; std::vector<int64_t> lab{-1}; std::vector<int64_t> s(supIds); std::sort(s.begin(), s.end()); lab.insert(lab.end(), s.begin(), s.end());
      if (!labels.count(lab)) {
        double cx = 0, cy = 0; for (size_t v = 0; v < F.p.x.size(); ++v) { cx += F.p.x[v]; cy += F.p.y[v]; }
        labels[lab] = {cx / F.p.x.size(), cy / F.p.x.size()};
      }
      if (want_area) { auto& A = lab_area[lab]; A.first += area(F.p); A.second += area_ly(F.p); npieces += 1; if (want_area == 2) pieces.push_back({lab, F.p}); }
      for (int64_t j : unsupIds) unsupflag[j] = 0;
      continue;
    }
    auto rk = [&](int64_t m) { return k - int64_t(std::upper_bound(supU.begin(), supU.end(), B[m]) - supU.begin()); };
    auto row_r = [&](int64_t m, int64_t r) -> int64_t {
      int64_t c = 0;
      for (int64_t p = 0; p < CNT[m]; ++p) { if (unsupflag[LS[m * L + p]]) continue; if (++c == r) return p; }
      return -1;
    };
    auto slab_of = [&](double f1, double f2) {
      int64_t lo = 0, hi = M;
      while (lo < hi) {
        int64_t mid = (lo + hi) / 2; ++preds; int64_t r = rk(mid); bool ok;
        if (r <= 0) ok = true; else { int64_t p = row_r(mid, r); ok = p >= 0 && f1 / B[mid] + f2 / VS[mid * L + p] <= 1.0; }
        if (ok) hi = mid; else lo = mid + 1;
      }
      if (lo == 0) ++o->stats[6];
      if (lo == M) ++o->stats[7];
      return lo - 1;
    };
    std::vector<std::vector<int64_t>> face_labs;  // distinct labels of this face (want_area only)
    int64_t mlo = INT64_MAX, mhi = INT64_MIN;
    for (size_t v = 0; v < F.p.x.size(); ++v) { int64_t m = slab_of(F.p.x[v], F.p.y[v]); mlo = std::min(mlo, m); mhi = std::max(mhi, m); }
    mlo = std::max<int64_t>(mlo - 1, 0); mhi = std::min<int64_t>(mhi + 1, M - 1);
    for (int64_t m = mlo; m <= mhi; ++m) {
      int64_t r = rk(m); if (r <= 0) continue;
      int64_t p = row_r(m, r); if (p < 0) continue;
      ++clipped;
      bool ok = clip(F.p, 1.0 / B[m], 1.0 / VS[m * L + p], -1, r1);
      const Poly* reg = &r1;
      if (ok && m + 1 < M) { ok = clip(r1, 1.0 / B[m + 1], 1.0 / VSR[m * L + p], 1, r2); reg = &r2; }
      if (!ok || area(*reg) <= amin) { ++dropped; if (want_area && ok) dropped_area += area_ly(*reg); continue; }
      std::vector<int64_t> lab;
      for (int64_t i = 0; i < nR; ++i) if ((always[i] || F.sup[i]) && RU[i] <= B[m]) lab.push_back(Rk[i]);
      int64_t c = 0;
      for (int64_t q = 0; q < CNT[m] && c < r; ++q) { int64_t j = LS[m * L + q]; if (unsupflag[j]) continue; lab.push_back(j); ++c; }
      std::sort(lab.begin(), lab.end()); lab.erase(std::unique(lab.begin(), lab.end()), lab.end());
      if (!labels.count(lab)) {
        double cx = 0, cy = 0; for (size_t v = 0; v < reg->x.size(); ++v) { cx += reg->x[v]; cy += reg->y[v]; }
        labels[lab] = {cx / reg->x.size(), cy / reg->x.size()};
      }
      if (want_area) {
        auto& A = lab_area[lab]; A.first += area(*reg); A.second += area_ly(*reg); npieces += 1;
        if (std::find(face_labs.begin(), face_labs.end(), lab) == face_labs.end()) face_labs.push_back(lab);
        if (want_area == 2) pieces.push_back({lab, *reg});
      }
    }
    if (want_area && face_labs.size() >= 2) { multi_faces += 1; multi_area += area_ly(F.p); for (auto& l : face_labs) in_multi[l] = 1; }
    for (int64_t j : unsupIds) unsupflag[j] = 0;
  }
  for (auto& kv : labels) {
    o->lab.push_back(int64_t(kv.first.size())); o->lab.insert(o->lab.end(), kv.first.begin(), kv.first.end());
    o->wit.push_back(kv.second.first); o->wit.push_back(kv.second.second);
    if (want_area) { auto& A = lab_area[kv.first]; o->areas.push_back(A.first); o->areas.push_back(A.second); }
  }
  if (want_area) {
    o->areas.push_back(area(Q)); o->areas.push_back(area_ly(Q));
    double ex[8] = {amb_n, amb_area, dropped_area, tiny_area, multi_faces, multi_area, double(in_multi.size()), npieces}; std::memcpy(o->extra, ex, sizeof(ex));
    if (want_area == 2) {
      std::map<std::vector<int64_t>, int64_t> idx; int64_t c = 0; for (auto& kv : labels) idx[kv.first] = c++;
      for (auto& pc : pieces) {
        o->polys.push_back(double(idx[pc.first])); o->polys.push_back(double(pc.second.x.size()));
        o->polys.insert(o->polys.end(), pc.second.x.begin(), pc.second.x.end()); o->polys.insert(o->polys.end(), pc.second.y.begin(), pc.second.y.end());
      }
    }
  }
  o->stats[2] = int64_t(labels.size()); o->stats[3] = preds; o->stats[4] = clipped; o->stats[5] = dropped; o->stats[8] = tiny; o->stats[9] = under;
  double us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count(), cus = thread_cpu_us() - c0;
  o->wit.push_back(cus); o->wit.push_back(us);
  return o;
}
void* wop_run(int64_t M, int64_t L, const double* B, const int64_t* LS, const double* VS, const double* VSR, const int64_t* CNT,
              int64_t nR, const int64_t* Rk, const double* RU, const double* A1, const double* A2, int64_t N,
              int64_t nq, const double* QX, const double* QY, int64_t k, double eps, double area_rel, int64_t assume_filled) {
  return wop_run2(M, L, B, LS, VS, VSR, CNT, nR, Rk, RU, A1, A2, N, nq, QX, QY, k, eps, area_rel, assume_filled, 0);
}
void wop_extra(void* h, double* out) { std::memcpy(out, static_cast<WopOut*>(h)->extra, 8 * sizeof(double)); }
int64_t wop_npolys(void* h) { return int64_t(static_cast<WopOut*>(h)->polys.size()); }
void wop_polys(void* h, double* out) { WopOut* o = static_cast<WopOut*>(h); std::memcpy(out, o->polys.data(), o->polys.size() * sizeof(double)); }
int64_t wop_nareas(void* h) { return int64_t(static_cast<WopOut*>(h)->areas.size()); }
void wop_areas(void* h, double* out) { WopOut* o = static_cast<WopOut*>(h); std::memcpy(out, o->areas.data(), o->areas.size() * sizeof(double)); }
void wop_sizes(void* h, int64_t* out) { WopOut* o = static_cast<WopOut*>(h); out[0] = int64_t(o->lab.size()); out[1] = int64_t(o->wit.size()); }
void wop_fill(void* h, int64_t* lab, double* wit, int64_t* stats) {
  WopOut* o = static_cast<WopOut*>(h);
  std::memcpy(lab, o->lab.data(), o->lab.size() * sizeof(int64_t)); std::memcpy(wit, o->wit.data(), o->wit.size() * sizeof(double));
  std::memcpy(stats, o->stats, sizeof(o->stats));
}
void wop_free(void* h) { delete static_cast<WopOut*>(h); }
}
