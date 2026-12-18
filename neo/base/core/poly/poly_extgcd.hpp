#pragma once
// 多項式の拡張 gcd (half-gcd)。f x + g y = gcd(f, g) の (d, x, y) を O(M(n) log n) で求める。
// 組み立ては Library Checker の inv_of_polynomials の最速の写し (submission 409589) と同じで、
// 次数 k の jump (商の行列をまとめて掛ける) を k の 6 割ずつに分けて再帰させ、下の段 (k <= 32) は余りを定数倍したまま
// 進める学校式の互除法にする。行列と多項式の積は、核が変換の口 (dft、idft) を持つときは巡回の積
// (x^L - 1 で折り返す) で取り、持たないときは範囲の積 (convolve_range) に回す。
// 最後の d は、余りの列の最後の c から取る (f x + g y の積み直しはしない)。
// K は体で、多項式は末尾の 0 を取り除いた係数の vector (0 は空)。
#include <algorithm>
#include <cassert>
#include <utility>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/has_transforms.hpp"
#include "neo/base/core/poly/poly_divmod_fast.hpp"
#include "neo/base/core/util/trim.hpp"

namespace poly_extgcd_internal {
template <class K> int deg(const std::vector<K>& p) { return int(p.size()) - 1; }
using trim_internal::trim;
template <class K> std::vector<K> add(const std::vector<K>& a, const std::vector<K>& b) {
 std::vector<K> r(std::max(a.size(), b.size()));
 for (size_t i= 0; i < r.size(); ++i) r[i]= (i < a.size() ? a[i] : K()) + (i < b.size() ? b[i] : K());
 trim(r);
 return r;
}
template <class K> std::vector<K> sub(const std::vector<K>& a, const std::vector<K>& b) {
 std::vector<K> r(std::max(a.size(), b.size()));
 for (size_t i= 0; i < r.size(); ++i) r[i]= (i < a.size() ? a[i] : K()) - (i < b.size() ? b[i] : K());
 trim(r);
 return r;
}
template <class Conv, class K> std::vector<K> mul(const std::vector<K>& a, const std::vector<K>& b) {
 std::vector<K> c= convolve<Conv>(a, b);
 trim(c);
 return c;
}
// 核 Conv が K の変換の口 (dft、idft、even_dft) を持つか。持たなければ範囲の積の道に回る。
// 使うのは dft と idft で、even_dft は compose と共通の判定に合わせて見る。
using has_transforms_internal::has_transforms;

// 2x2 の多項式行列 (行が係数の組)。v[0]、v[1] が 1 行目、v[2]、v[3] が 2 行目。
template <class K> struct Mat {
 std::vector<K> v[4];
 int progress= 0;
};

// 余りを定数倍したまま進める学校式の互除法。deg a = n > m = deg b で、n <= 2k。
// (c, d) を (a, b) の列の続きとし、deg d < n - k になるまで進める。progress は n - deg c。
// 行列の行 (u, v) は c = u a + v b の係数で、同じ alpha と tau で移す。
template <class K, int B> void euclid_block(const K* a, int n, const K* b, int m, int k, Mat<K>& out) {
 const int target= n - k;
 K c[B + 2], d[B + 2], e[B + 2];
 for (int i= 0; i <= n; ++i) c[i]= a[i];
 for (int i= 0; i <= m; ++i) d[i]= b[i];
 K r0a[B + 10], r0b[B + 10], r1a[B + 10], r1b[B + 10], r2a[B + 10], r2b[B + 10];
 K* cu= r0a, *cv= r0b, *du= r1a, *dv= r1b, *eu= r2a, *ev= r2b;
 std::fill(cu, cu + B + 10, K()), std::fill(cv, cv + B + 10, K());
 std::fill(du, du + B + 10, K()), std::fill(dv, dv + B + 10, K());
 cu[0]= K(1), dv[0]= K(1);
 int scu= 1, scv= 0, sdu= 0, sdv= 1;
 K* pc= c, *pd= d, *pe= e;
 int c_deg= n, d_deg= m;
 while (d_deg >= target) {
  const int delta= c_deg - d_deg;
  const K alpha= pd[d_deg];
  // e は c から始め、1 段ごとに e <- alpha e - tau x^t d とする (tau = e[d_deg + t] で、上の項が消える)。
  for (int j= 0; j <= c_deg; ++j) pe[j]= pc[j];
  std::fill(eu, eu + B + 10, K()), std::fill(ev, ev + B + 10, K());
  for (int j= 0; j < scu; ++j) eu[j]= cu[j];
  for (int j= 0; j < scv; ++j) ev[j]= cv[j];
  int seu= scu, sev= scv;
  for (int t= delta; t >= 0; --t) {
   const K tau= pe[d_deg + t];
   for (int j= 0; j <= d_deg + t; ++j) {
    const K dj= j >= t ? pd[j - t] : K();
    pe[j]= alpha * pe[j] - tau * dj;
   }
   for (int j= 0; j < seu; ++j) eu[j]*= alpha;
   for (int j= 0; j < sev; ++j) ev[j]*= alpha;
   if (tau != K()) {
    for (int j= 0; j < sdu; ++j) eu[j + t]-= tau * du[j];
    for (int j= 0; j < sdv; ++j) ev[j + t]-= tau * dv[j];
    seu= std::max(seu, sdu + t), sev= std::max(sev, sdv + t);
   }
  }
  std::swap(pc, pd), std::swap(pd, pe);
  std::swap(cu, du), std::swap(cv, dv), std::swap(du, eu), std::swap(dv, ev);
  std::swap(scu, sdu), std::swap(scv, sdv), std::swap(sdu, seu), std::swap(sdv, sev);
  c_deg= d_deg, d_deg= c_deg - 1;
  while (d_deg >= target && pd[d_deg] == K()) --d_deg;
 }
 out.progress= n - c_deg;
 out.v[0].assign(cu, cu + scu), out.v[1].assign(cv, cv + scv);
 out.v[2].assign(du, du + sdu), out.v[3].assign(dv, dv + sdv);
 for (int i= 0; i < 4; ++i) trim(out.v[i]);
}

// 商と余りを 1 段だけ取って、行列 [[0, 1], [1, -q]] を返す。q = a quo b。rest に余りを返す。
template <class Conv, class K> void divide_step(const std::vector<K>& a, const std::vector<K>& b, Mat<K>& out, std::vector<K>& rest_out) {
 const int n= deg(a), m= deg(b), delta= n - m;
 const std::size_t count= std::size_t(delta + 1) * std::size_t(m + 1);
 std::vector<K> q(delta + 1), r;
 if (count <= 8192) {  // 学校式の割り算
  std::vector<K> rest(a.begin(), a.end());
  const K lead= b[m].inv();
  for (int i= delta; i >= 0; --i) {
   const K qi= rest[m + i] * lead;
   q[i]= qi;
   if (qi != K())
    for (int t= 0; t <= m; ++t) rest[i + t]-= qi * b[t];
  }
  r.assign(rest.begin(), rest.begin() + m);
 } else {
  auto qr= poly_divmod_fast<Conv>(a, b);
  q= std::move(qr.first), r= std::move(qr.second);
 }
 trim(r);
 for (int i= 0; i <= delta; ++i) q[i]= -q[i];
 out.v[0]= {}, out.v[1]= {K(1)}, out.v[2]= {K(1)}, out.v[3]= std::move(q);
 trim(out.v[3]);
 out.progress= delta;
 rest_out= std::move(r);
}

// 次数 k の jump を回す道具。作業の配列は 1 本の領域から取って使い回す。
template <class Conv, class K> struct Engine {
 using Poly= std::vector<K>;
 using Krn= kernel_t<Conv, K>;
 static constexpr int kBlock= 32;
 static constexpr bool kTrans= has_transforms<Krn, K>;
 static constexpr int kLogMax= 20;
 static constexpr int kMinTrans= 256;
 static int length_for(int need) { int l= 16; while (l < need) l<<= 1; return l; }

 std::vector<K> arena_;
 std::size_t top_= 0;

 void init(int n) {
  const std::size_t size= std::size_t(32) * std::size_t(n + 1) + 16384;
  arena_.assign(size, K());
  top_= 0;
 }
 std::size_t mark() const { return top_; }
 void release(std::size_t m) { top_= m; }
 K* take(int n) {
  assert(top_ + std::size_t(n) <= arena_.size());
  K* p= arena_.data() + top_;
  top_+= std::size_t(n);
  return p;
 }
 // 多項式を x^L - 1 で折って変換する (L は 2 の冪)。
 void transform_folded(const K* p, int size, int l, K* out) const {
  std::fill(out, out + l, K());
  const int mask= l - 1;
  for (int i= 0; i < size; ++i) out[i & mask]+= p[i];
  Krn::dft(out, l);
 }
 // c、d = r (a, b) を、[s2, c_deg] の窓に入れる (c と d は添字が次数の配列で、[0, s2) は 0)。
 // c_deg は r を (a, b) に掛けた多項式の次数の見込み。
 void apply(const Mat<K>& r, const K* a, int n, const K* b, int m, int c_deg, int s2, Poly& c, Poly& d) {
  const int need= c_deg + 1;
  c.assign(need, K()), d.assign(need, K());
  if constexpr (kTrans) {
   if (need <= (1 << kLogMax) && length_for(need) >= kMinTrans) {
    const int l= length_for(need);
    const std::size_t mk= mark();
    K* ta= take(l), *tb= take(l);
    transform_folded(a, n + 1, l, ta), transform_folded(b, m + 1, l, tb);
    K* t[4];
    for (int i= 0; i < 4; ++i) t[i]= take(l), transform_folded(r.v[i].data(), int(r.v[i].size()), l, t[i]);
    K* oc= take(l), *od= take(l);
    for (int j= 0; j < l; ++j) oc[j]= t[0][j] * ta[j] + t[1][j] * tb[j], od[j]= t[2][j] * ta[j] + t[3][j] * tb[j];
    Krn::idft(oc, l), Krn::idft(od, l);
    std::copy(oc + s2, oc + c_deg + 1, c.begin() + s2);
    std::copy(od + s2, od + c_deg + 1, d.begin() + s2);
    release(mk);
    return;
   }
  }
  // 範囲の積の道。
  std::vector<K> ca(need - s2), cb(need - s2), da(need - s2), db(need - s2);
  convolve_range<Conv>(a, n + 1, r.v[0].data(), int(r.v[0].size()), s2, c_deg + 1, ca.data());
  convolve_range<Conv>(b, m + 1, r.v[1].data(), int(r.v[1].size()), s2, c_deg + 1, cb.data());
  convolve_range<Conv>(a, n + 1, r.v[2].data(), int(r.v[2].size()), s2, c_deg + 1, da.data());
  convolve_range<Conv>(b, m + 1, r.v[3].data(), int(r.v[3].size()), s2, c_deg + 1, db.data());
  for (int j= s2; j < need; ++j) c[j]= ca[j - s2] + cb[j - s2], d[j]= da[j - s2] + db[j - s2];
 }

 // out = r2 r1。progress は p1 + p2。mask の bit i が立つ行だけを求める (4 行は v[0..3])。
 void combine(const Mat<K>& r2, const Mat<K>& r1, Mat<K>& out, unsigned mask= 0xF) {
  const int p= r1.progress + r2.progress;
  const int need= p + 1;
  if constexpr (kTrans) {
   if (need <= (1 << kLogMax) && length_for(need) >= kMinTrans) {
    const int l= length_for(need);
    const std::size_t mk= mark();
    K* x[4]= {nullptr, nullptr, nullptr, nullptr};
    for (int i= 0; i < 2; ++i)
     if (mask & (3u << 2 * i))
      for (int j= 0; j < 2; ++j) x[2 * i + j]= take(l), transform_folded(r2.v[2 * i + j].data(), int(r2.v[2 * i + j].size()), l, x[2 * i + j]);
    K* y[4];
    for (int i= 0; i < 4; ++i) y[i]= take(l), transform_folded(r1.v[i].data(), int(r1.v[i].size()), l, y[i]);
    for (int i= 0; i < 2; ++i) {
     const unsigned row= mask >> 2 * i & 3;
     if (!row) continue;
     K* o[2];
     for (int j= 0; j < 2; ++j) o[j]= take(l);
     for (int j= 0; j < l; ++j) {
      o[0][j]= x[2 * i][j] * y[0][j] + x[2 * i + 1][j] * y[2][j];
      o[1][j]= x[2 * i][j] * y[1][j] + x[2 * i + 1][j] * y[3][j];
     }
     for (int j= 0; j < 2; ++j) {
      if (!(row >> j & 1)) continue;
      Krn::idft(o[j], l);
      out.v[2 * i + j].assign(o[j], o[j] + need);
      trim(out.v[2 * i + j]);
     }
    }
    release(mk);
    out.progress= p;
    return;
   }
  }
  for (int i= 0; i < 2; ++i) {
   if (!(mask >> 2 * i & 3)) continue;
   for (int j= 0; j < 2; ++j) out.v[2 * i + j]= add(mul<Conv>(r2.v[2 * i], r1.v[j]), mul<Conv>(r2.v[2 * i + 1], r1.v[2 + j]));
  }
  out.progress= p;
 }

 static int first_jump(int k) {
  const unsigned u= unsigned(k);
  return int(long(k) * 60 / 100);
 }

 // out = (a, b) の次数 k の jump。(a, b) は deg a = n > m = deg b で、a[n] != 0、b[m] != 0 (m = -1 は b = 0)。
 void jump(const K* a, int n, const K* b, int m, int k, Mat<K>& out, unsigned mask= 0xF) {
  const int target= n - k;
  if (m < target) return set_identity(out);
  if (n > 2 * k) {
   const int s= n - 2 * k;
   assert(m >= s);
   return jump(a + s, n - s, b + s, m - s, k, out);
  }
  if (k <= kBlock) return euclid_block<K, 8*kBlock>(a, n, b, m, k, out);
  const int k1= first_jump(k), s1= std::max(0, n - 2 * k1);
  Mat<K> r1;
  jump(a + s1, n - s1, b + s1, m - s1, k1, r1);
  Poly c, d;
  int c_est, s2;
  if (r1.progress == 0) {
   c.assign(b, b + m + 1), d.assign(m, K());
   std::vector<K> aa(a, a + n + 1), bb(b, b + m + 1), rest;
   Mat<K> r;
   divide_step<Conv>(aa, bb, r, rest);
   r1= std::move(r);
   std::copy(rest.begin(), rest.end(), d.begin());
   c_est= m, s2= 0;
  } else {
   c_est= n - r1.progress;
   s2= std::max(0, 2 * target - c_est);
   apply(r1, a, n, b, m, c_est, s2, c, d);
  }
  int c_deg= c_est, d_deg= c_est - 1;
  while (c_deg >= s2 && c[c_deg] == K()) --c_deg;
  while (d_deg >= 0 && d[d_deg] == K()) --d_deg;
  if (d_deg < target) {
   out= std::move(r1);
   return;
  }
  const int k2= c_deg - target, q2= std::max(0, c_deg - 2 * k2);
  Mat<K> r2;
  jump(c.data() + q2, c_deg - q2, d.data() + q2, d_deg - q2, k2, r2, (mask & 3 ? 3u : 0u) | (mask & 12 ? 12u : 0u));
  combine(r2, r1, out, mask);
 }

 static void set_identity(Mat<K>& out) {
  out.v[0]= {K(1)}, out.v[1]= {}, out.v[2]= {}, out.v[3]= {K(1)};
  out.progress= 0;
 }
};
}  // namespace poly_extgcd_internal

// f x + g y = gcd(f, g) を満たす (d, x, y) を求める。d は gcd を monic にしない形 (f と g の線形結合)。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> poly_extgcd(const std::vector<K>& f, const std::vector<K>& g, std::vector<K>& x, std::vector<K>& y) {
 using namespace poly_extgcd_internal;
 std::vector<K> a= f, b= g;
 trim(a), trim(b);
 assert(!a.empty() && !b.empty());
 const bool swapped= deg(a) < deg(b);
 if (swapped) std::swap(a, b);
 // 戻すときは x と y の役を入れ替える。
 const auto set_xy= [&](std::vector<K>&& xa, std::vector<K>&& yb) {
  if (!swapped) x= std::move(xa), y= std::move(yb);
  else x= std::move(yb), y= std::move(xa);
 };
 // deg a >= deg b >= 0。
 if (deg(b) == 0) {
  set_xy({}, {K(1)});
  return b;
 }
 auto qr= poly_divmod_fast<Conv>(a, b);
 if (qr.second.empty()) {
  set_xy({}, {K(1)});
  return b;
 }
 // (b, r) の Euclid の列を 1 回の jump で最後まで進める。
 Engine<Conv, K> eng;
 eng.init(deg(b));
 Mat<K> m;
 eng.jump(b.data(), deg(b), qr.second.data(), deg(qr.second), deg(b), m);
 // m の 1 行目 (u, v) が c = u b + v r = gcd の係数。c の次数は deg b - m.progress。
 const int c_deg= deg(b) - m.progress;
 std::vector<K> d;
 if (c_deg == 0) {
  const K c0= (m.v[0].empty() ? K() : m.v[0][0]) * b[0] + (m.v[1].empty() ? K() : m.v[1][0]) * qr.second[0];
  d= {c0};
 } else {
  d= add(mul<Conv>(m.v[0], b), mul<Conv>(m.v[1], qr.second));
 }
 // r = a - q b なので c = v a + (u - v q) b。
 std::vector<K> xa= m.v[1];
 std::vector<K> yb= sub(m.v[0], mul<Conv>(m.v[1], qr.first));
 set_xy(std::move(xa), std::move(yb));
 return d;
}
