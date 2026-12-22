#pragma once
// 多項式の拡張 gcd と、多項式を法とする逆元。どちらも half-gcd で O(M(n) log n)。K は体で、多項式は末尾の 0 を取り除いた係数の vector (0 は空)。
//   poly_extgcd(f, g, x, y): f x + g y = gcd(f, g) を満たす (d, x, y)。
//   poly_inv_mod(f, g): f h ≡ 1 (mod g)、deg h < deg g の h。無ければ nullopt。
// 組み立ては Library Checker の inv_of_polynomials の最速の写し (submission 409589) にならった。次数 k の jump (余りの列を k 次ぶん進める商の行列) を、2 冪の所で 2 つに分けて再帰させる。
// 核が変換の口を持つとき (convolve.hpp の has_transform) は、積の長さを 2 冪ちょうどに収め、折り返した所を分けて求める。行列の要素は変換を覚え、長さが倍になるときは後ろ半分だけを足す (ntt_tree.hpp)。
// そうでないときは範囲の積 (convolve_range) に回す。
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstddef>
#include <optional>
#include <utility>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/ntt_tree.hpp"
#include "neo/base/core/poly/poly_divmod_fast.hpp"
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/core/util/trim.hpp"

namespace poly_extgcd_internal {
using trim_internal::trim;

// out[j] = x u[j] + y v[j - 1] + z v[j] (lo <= j < hi)。u、v、out は前後に 8 個ずつの余りがあること。AVX2 の核では 8 個ずつ求め、u と v は P 未満の値であること。
template <class Kern, class K> void combine3(const K* u, const K* v, K* out, int lo, int hi, K x, K y, K z) {
 if constexpr (requires { requires Kern::LANES == 8; }) {
  [&]<unsigned P>(const ZMod<P>*) {
   using namespace neo_ntt_avx2_internal;
   using Impl= typename Kern::impl;
   const V xs= vsplat<P>(smont<P>(x.val())), ys= vsplat<P>(smont<P>(y.val())), zs= vsplat<P>(smont<P>(z.val())), pv= vsplat<P>(P), niv= vsplat<P>(mc<P>::ni);
   const auto sum= [&](V a, V b, V c) {
    const V s= _mm256_add_epi64(_mm256_add_epi64(_mm256_mul_epu32(a, xs), _mm256_mul_epu32(b, ys)), _mm256_mul_epu32(c, zs));
    return _mm256_add_epi64(s, _mm256_mul_epu32(_mm256_mul_epu32(s, niv), pv));
   };
   const auto odd= [](V a) { return _mm256_srli_epi64(a, 32); };
   for (int j= lo & ~7; j < hi; j+= 8) {
    const V a= vload<P>(Impl::words(u + j)), b= vload<P>(Impl::words(v + j - 1)), c= vload<P>(Impl::words(v + j));
    vstore<P>(Impl::words(out + j), vcanon<P>(_mm256_blend_epi32(odd(sum(a, b, c)), sum(odd(a), odd(b), odd(c)), 0xAA)));
   }
  }(u);
 } else
  for (int j= lo; j < hi; ++j) out[j]= x * u[j] + y * v[j - 1] + z * v[j];
}

template <class Conv, class K> class HalfGcd {
 using Kern= kernel_t<Conv, K>;
 static constexpr bool TRANS= convolve_internal::has_transform<Kern, K>;
 static constexpr int DIRECT= 64;  // この次数までの jump は互除法をそのまま回す
 std::vector<K, alloc_internal::AllocNoInit<K>> mem;
 std::size_t used= 0;
 // 作業の配列は 1 本の領域から順に取り、jump を抜けるときに戻す。
 K* take(int n) {
  K* p= mem.data() + used;
  used+= (n + 15) & ~15, assert(used <= mem.size());
  return p;
 }
 K* take_zero(int n) {  // 前後に 8 個ずつの 0 を付ける
  K* p= take(n + 16);
  return std::fill(p, p + n + 16, K()), p + 8;
 }
 static int length(int n) { return std::max(64, int(std::bit_ceil(unsigned(n)))); }
public:
 // 2 x 2 の多項式の行列。e[2 i + j] が i 行 j 列で、係数は size 個 (0 なら 0 個)。
 // t は変換の置き場 (room 個) で、len が正なら、その長さの変換が入っている。at0 は定数項で、jump が求めない要素にも入れる。
 // progress は、列の先頭の多項式の次数が下がった分で、要素の次数の上限になる。
 struct Matrix {
  K *e[4], *t[4], at0[4];
  int size[4], len[4]= {}, room, progress= 0;
 };
 explicit HalfGcd(int n): mem(std::size_t(48) * length(n) + (1 << 14)) {}
 Matrix matrix(int k, int room= 0) {
  Matrix r;
  r.room= room;
  for (int i= 0; i < 4; ++i) r.e[i]= take(k + 1), r.t[i]= take(room), r.e[i][0]= r.at0[i]= K(i % 3 == 0), r.size[i]= i % 3 == 0;
  return r;
 }
 // deg a = n > m = deg b、0 <= k <= n。out (a, b) = (c, d) が、deg c >= n - k > deg d となる余りの列の続いた 2 項になる行列を求める。
 // need の bit i が立つ要素だけを求める。out は、作ったままの matrix(k 以上)。
 void jump(const K* a, int n, const K* b, int m, int k, Matrix& out, unsigned need= 15) {
  const int target= n - k;
  if (m < target) return;
  if (const int s= n - 2 * k; s > 0) return jump(a + s, n - s, b + s, m - s, k, out, need);  // 下の方の係数は商に効かない
  if (k <= DIRECT) return euclid(a, n, b, m, k, out);
  const std::size_t mark= used;
  const int room= TRANS ? length(k) : 0, k1= std::has_single_bit(unsigned(k)) ? k / 2 : int(std::bit_floor(unsigned(k))), s1= std::max(0, n - 2 * k1);
  Matrix r1= matrix(k1, room);
  jump(a + s1, n - s1, b + s1, m - s1, k1, r1);
  const K *c= b, *d;
  int cd= m;
  if (r1.progress == 0) {  // 最初の商の次数が k1 を超える
   r1= matrix(n - m, room);
   d= divide(a, n, b, m, r1);
  } else {
   cd= n - r1.progress;
   K *p= take(cd + 1), *q= take(cd + 1);
   apply(r1, a, n, b, m, cd, std::max(0, 2 * target - cd), p, q), c= p, d= q;
  }
  int dd= cd - 1;
  while (dd >= target && d[dd] == K()) --dd;
  if (dd < target) {
   for (int i= 0; i < 4; ++i) std::copy(r1.e[i], r1.e[i] + r1.size[i], out.e[i]), out.size[i]= r1.size[i], out.at0[i]= r1.at0[i];
   out.progress= r1.progress;
  } else {
   const int k2= cd - target, s2= std::max(0, cd - 2 * k2);
   Matrix r2= matrix(k2, room);
   jump(c + s2, cd - s2, d + s2, dd - s2, k2, r2, (need & 3 ? 3 : 0) | (need & 12 ? 12 : 0));
   combine(r2, r1, out, need);
  }
  used= mark;
 }
private:
 // 余りと行列の行を定数倍したまま進める互除法。残りの商に効くのは、進むたびに上がる floor 次以上の係数だけなので、そこだけを求める。
 void euclid(const K* a, int n, const K* b, int m, int k, Matrix& out) {
  const std::size_t mark= used;
  const int target= n - k;
  int floor= n - 2 * k, cd= n, dd= m;
  K *c= take_zero(n + 1), *d= take_zero(n + 1), *e= take_zero(n + 1);
  for (int i= 0; i <= n; ++i) c[i]= K::raw(a[i].val());
  for (int i= 0; i <= m; ++i) d[i]= K::raw(b[i].val());
  K* r[3][2];
  int size[3][2]= {{1, 0}, {0, 1}, {0, 0}};
  for (auto& row : r)
   for (K*& x : row) x= take_zero(k + 8);
  r[0][0][0]= r[1][1][0]= K(1);
  while (dd >= target) {
   const int delta= cd - dd;
   const K alpha= d[dd];
   floor+= delta;
   const int lo= std::max(0, floor);
   if (delta == 1) {  // e = alpha^2 c - (alpha beta x + gamma) d。上の 2 つの係数が消える
    const K beta= c[cd], gamma= alpha * c[cd - 1] - beta * d[dd - 1], x= alpha * alpha, y= K() - alpha * beta, z= K() - gamma;
    combine3<Kern>(c, d, e, lo, dd, x, y, z);
    for (int i= 0; i < 2; ++i) {
     const int s= std::max(size[0][i], size[1][i] ? size[1][i] + 1 : 0);
     combine3<Kern>(r[0][i], r[1][i], r[2][i], 0, s, x, y, z);
     if (size[2][i] > s) std::fill(r[2][i] + s, r[2][i] + size[2][i], K());
     size[2][i]= s;
    }
   } else {  // e = c から始め、上の係数から順に e = alpha e - tau x^t d で消す
    std::copy(c + lo, c + cd + 1, e + lo);
    for (int i= 0; i < 2; ++i) std::fill(std::copy(r[0][i], r[0][i] + size[0][i], r[2][i]), r[2][i] + k + 8, K()), size[2][i]= size[0][i];
    for (int t= delta; t >= 0; --t) {
     const K tau= e[dd + t];
     const auto step= [&](K* u, const K* v, int from, int to) {
      for (int j= from; j < to; ++j) u[j]= K::raw((alpha * u[j] - (j >= t ? tau * v[j - t] : K())).val());
     };
     step(e, d, lo, dd + t + 1);
     for (int i= 0; i < 2; ++i) size[2][i]= std::max(size[2][i], size[1][i] ? size[1][i] + t : 0), step(r[2][i], r[1][i], 0, size[2][i]);
    }
   }
   std::swap(c, d), std::swap(d, e), std::swap(r[0], r[1]), std::swap(r[1], r[2]), std::swap(size[0], size[1]), std::swap(size[1], size[2]);
   cd= dd, dd= cd - 1;
   while (dd >= target && d[dd] == K()) --dd;
  }
  for (int i= 0; i < 4; ++i) {
   const K* x= r[i >> 1][i & 1];
   out.size[i]= size[i >> 1][i & 1], std::copy(x, x + out.size[i], out.e[i]), out.at0[i]= x[0];
  }
  out.progress= n - cd, used= mark;
 }
 // r = [[0, 1], [1, -q]] (q は a を b で割った商) にして、余りを返す。
 const K* divide(const K* a, int n, const K* b, int m, Matrix& r) {
  auto [q, rest]= poly_divmod_fast<Conv>(std::vector<K>(a, a + n + 1), std::vector<K>(b, b + m + 1));
  K* d= take(m + 1);
  std::fill(std::copy(rest.begin(), rest.end(), d), d + m + 1, K());
  for (int i= 0; i <= n - m; ++i) r.e[3][i]= K() - q[i];
  r.e[1][0]= r.e[2][0]= K(1), r.size[0]= 0, r.size[1]= r.size[2]= 1, r.size[3]= n - m + 1, r.progress= n - m;
  for (int i= 0; i < 4; ++i) r.at0[i]= r.size[i] ? r.e[i][0] : K();
  return d;
 }
 // c[0..size) を x^l - 1 で割った余りの変換を out に作る。
 static void transform(const K* c, int size, int l, K* out) {
  const int n= std::min(size, l), pad= n <= l / 2 ? l / 2 : 0;
  std::copy(c, c + n, out), std::fill(out + n, out + (pad ? pad : l), K());
  for (int i= l; i < size; ++i) out[i & (l - 1)]+= c[i];
  Kern::forward(out, l, pad);
 }
 // r の要素 i の変換を、長さ l の積に使えるようにする。半分の長さの変換を持っていれば、後ろ半分だけを足す。
 static void extend(Matrix& r, int i, int l) {
  if (r.len[i] >= l) return;  // 長い変換の先頭は、折った列の変換になっている
  const int h= l / 2, n= r.size[i];
  if (r.len[i] == h && n <= h + 1) {
   K* p= r.t[i] + h;
   std::fill(std::copy(r.e[i], r.e[i] + std::min(n, h), p), p + h, K());
   if (n > h) p[0]-= r.e[i][h];
   NttTree<Kern>::forward_upper(p, p, h);
  } else transform(r.e[i], n, l, r.t[i]);
  r.len[i]= l;
 }
 // out = u x + v y の係数。長さは l で、x^l - 1 で折り返す。
 static void product_sum(K* out, const K* u, const K* x, const K* v, const K* y, int l) { Kern::mul(out, u, x, l), Kern::template mul<true>(out, v, y, l), Kern::inverse(out, l); }
 // out[0..hi - lo) = (a[0..n) b[0..m) + c[0..s) d[0..t)) の [lo, hi) 次。
 static void range_sum(K* out, const K* a, int n, const K* b, int m, const K* c, int s, const K* d, int t, int lo, int hi) {
  std::vector<K> w(hi - lo);
  convolve_range<Conv>(a, n, b, m, lo, hi, out), convolve_range<Conv>(c, s, d, t, lo, hi, w.data());
  for (int i= 0; i < hi - lo; ++i) out[i]+= w[i];
 }
 // (c, d) = r (a, b) の [lo, cd] 次の係数を求める。cd = deg c > deg d。
 void apply(Matrix& r, const K* a, int n, const K* b, int m, int cd, int lo, K* c, K* d) {
  if constexpr (TRANS) {
   const std::size_t mark= used;
   const int l= length((n + 1) / 2), w= cd - l + 1;  // cd < 2 l なので、折り返すのは l 次からの w 個だけ
   K *ta= take(l), *tb= take(l), *all[2]= {take(l), take(l)}, *low[2]= {take(l), take(l)};
   for (int i= 0; i < 4; ++i) extend(r, i, l);
   transform(a, n + 1, l, ta), transform(b, m + 1, l, tb);
   for (int i : {0, 1}) product_sum(all[i], r.t[2 * i], ta, r.t[2 * i + 1], tb, l);
   if (w > 0) {
    // 先頭の w 個だけは、a と b (と r) を x^w で切って掛ければ、折り返しなしで求まる。w が小さければ短い長さで求める。
    const int s= std::min(l, length(2 * w - 1));
    const K* t[4];
    for (int i= 0; i < 4; ++i) {
     if (s == l) t[i]= r.t[i];
     else {
      K* p= take(s);
      transform(r.e[i], std::min(w, r.size[i]), s, p), t[i]= p;
     }
    }
    transform(a, w, s, ta), transform(b, std::min(w, m + 1), s, tb);
    // s = l のとき、l 次の項だけは x^0 に折り返すことがあるので、定数項は別に求める。
    for (int i : {0, 1}) product_sum(low[i], t[2 * i], ta, t[2 * i + 1], tb, s), low[i][0]= r.at0[2 * i] * a[0] + r.at0[2 * i + 1] * b[0];
   }
   for (int i : {0, 1}) {
    K* o= i ? d : c;
    for (int j= lo; j < std::min(w, cd + 1); ++j) o[j]= low[i][j];
    for (int j= std::max({lo, w, 0}); j <= std::min(l - 1, cd); ++j) o[j]= all[i][j];
    for (int j= std::max(lo, l); j <= cd; ++j) o[j]= all[i][j - l] - low[i][j - l];
   }
   used= mark;
  } else
   for (int i : {0, 1}) range_sum((i ? d : c) + lo, r.e[2 * i], r.size[2 * i], a, n + 1, r.e[2 * i + 1], r.size[2 * i + 1], b, m + 1, lo, cd + 1);
 }
 // out = r2 r1。
 void combine(Matrix& r2, Matrix& r1, Matrix& out, unsigned need) {
  const int p= r1.progress + r2.progress, l= length(p);
  K* w= nullptr;
  if constexpr (TRANS) {
   for (int i= 0; i < 4; ++i) {
    if (need >> (i & 2) & 3) extend(r2, i, l);
    if (need & 5u << (i & 1)) extend(r1, i, l);
   }
   w= take(l);
  }
  for (int i= 0; i < 4; ++i) {
   const int x= i & 2, y= i & 1;
   const K c0= out.at0[i]= r2.at0[x] * r1.at0[y] + r2.at0[x + 1] * r1.at0[y + 2];
   if (!(need >> i & 1)) continue;
   K* e= out.e[i];
   if constexpr (TRANS) {
    Kern::mul(w, r2.t[x], r1.t[y], l), Kern::template mul<true>(w, r2.t[x + 1], r1.t[y + 2], l);
    if (out.room >= l) NttTree<Kern>::lift(out.t[i], w, l), out.len[i]= l;
    Kern::inverse(w, l), std::copy(w, w + std::min(p + 1, l), e);
    if (p == l) e[l]= e[0] - c0, e[0]= c0;  // l 次の項が x^0 に折り返している
   } else range_sum(e, r2.e[x], r2.size[x], r1.e[y], r1.size[y], r2.e[x + 1], r2.size[x + 1], r1.e[y + 2], r1.size[y + 2], 0, p + 1);
   int s= p + 1;
   while (s && e[s - 1] == K()) --s;
   out.size[i]= s;
  }
  out.progress= p;
 }
};
}  // namespace poly_extgcd_internal

// f x + g y = gcd(f, g) を満たす (d, x, y) を求める。d は gcd を monic にしない形 (f と g の線形結合)。f と g は 0 でないこと。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> poly_extgcd(const std::vector<K>& f, const std::vector<K>& g, std::vector<K>& x, std::vector<K>& y) {
 using namespace poly_extgcd_internal;
 std::vector<K> a= f, b= g;
 trim(a), trim(b);
 assert(!a.empty() && !b.empty());
 std::vector<K> *xa= &x, *xb= &y;
 if (a.size() < b.size()) std::swap(a, b), std::swap(xa, xb);
 const auto [q, r]= poly_divmod_fast<Conv>(a, b);
 if (r.empty()) return xa->clear(), xb->assign(1, K(1)), b;
 // (b, r) の余りの列を最後まで進める。d = u b + v r で、r = a - q b なので d = v a + (u - v q) b。
 const int n= int(b.size()) - 1;
 HalfGcd<Conv, K> hg(n);
 auto m= hg.matrix(n);
 hg.jump(b.data(), n, r.data(), int(r.size()) - 1, n, m, 3);
 std::vector<K> u(m.e[0], m.e[0] + m.size[0]), v(m.e[1], m.e[1] + m.size[1]);
 std::vector<K> d= convolve_range<Conv>(u, b, 0, n - m.progress + 1), e= convolve_range<Conv>(v, r, 0, n - m.progress + 1);
 for (std::size_t i= 0; i < d.size(); ++i) d[i]+= e[i];
 e= convolve<Conv>(v, q), u.resize(std::max(u.size(), e.size()));
 for (std::size_t i= 0; i < e.size(); ++i) u[i]-= e[i];
 trim(u), *xa= std::move(v), *xb= std::move(u);
 return d;
}

// f h ≡ 1 (mod g)、deg h < deg g を満たす h。f と g が互いに素でなければ nullopt。g は 0 でないこと。g が定数なら、どの多項式も 0 と合同なので h = 0。
template <class Conv= convolve_internal::Auto, class K> std::optional<std::vector<K>> poly_inv_mod(const std::vector<K>& f, std::vector<K> g) {
 poly_extgcd_internal::trim(g);
 assert(!g.empty());
 const int n= int(g.size()) - 1;
 if (n == 0) return std::vector<K>();
 const std::vector<K> r= poly_divmod_fast<Conv>(f, g).second;
 if (r.empty()) return std::nullopt;
 poly_extgcd_internal::HalfGcd<Conv, K> hg(n);
 auto m= hg.matrix(n);
 hg.jump(g.data(), n, r.data(), int(r.size()) - 1, n, m, 2);
 if (m.progress != n) return std::nullopt;
 std::vector<K> h(m.e[1], m.e[1] + m.size[1]);
 const K c= K(1) / (m.at0[0] * g[0] + m.at0[1] * r[0]);
 for (K& x : h) x*= c;
 return h;
}
