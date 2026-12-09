#pragma once
#include <algorithm>
#include <cstdint>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/naive.hpp"
#include "neo/base/core/convolve/ntt_common.hpp"
#include "neo/base/core/poly/poly_divmod.hpp"
#include "neo/base/core/poly/taylor_shift.hpp"
// 素数 p を法とする多項式 f の根を、重複なしで求める (順は決めていない)。Z は ZMod (法は素数)。f が 0 なら空を返す。
// p - 1 = odd * 2^m の 2 の冪が足りる法 (NeoLibrary の NTT の核が使える法、998244353 など) で次数が小さければ、
// tangent Graeffe 変換で根を (p - 1)/2^k 次の部分群 H に落として H の上で拾う (Grenet、van der Hoeven、Lecerf)。
// そうでない法 (10^9 + 7 など p - 1 の 2 の冪が小さいもの、実行時の法 ZMod<0>、法 2) では、今の
// Cantor–Zassenhaus (FFT を使わない) に落とす。
// このヘッダは核を読まず、核は使う側が include する (fps と同じ)。既定の核は Kern の既定の引数で決まる。

namespace polyroots_internal {
using u32= unsigned;
using u64= unsigned long long;
using poly= std::vector<u32>;
inline void trim(poly& a) {
 while(!a.empty() && a.back() == 0) a.pop_back();
}
template <class Z> poly mul_low(const poly& a, const poly& b, int len) {
 const int n= int(a.size()), m= int(b.size());
 if(!n || !m || len <= 0) return {};
 len= std::min(len, n + m - 1);
 poly c(len);
 convolve_internal::conv<Z>(a.data(), n, b.data(), m, c.data(), len);
 return c;
}
// monic な f を法とする剰余。inv_rev = rev(f)^{-1} mod x^{N-1}。
template <class Z> struct ModF {
 poly f, inv_rev;
 int N;
 explicit ModF(const poly& f_): f(f_), N(int(f_.size()) - 1) {
  const int L= std::max(N - 1, 1);
  inv_rev.assign(L, 0), inv_rev[0]= Z(1).val();
  for(int k= 1; k < L; ++k) {
   u64 s= 0;
   Z acc(0);
   for(int j= 1, t= 0; j <= std::min(k, N); ++j) {
    s+= u64(f[N - j]) * inv_rev[k - j];
    if(++t == 15) acc+= Z(s), s= 0, t= 0;
   }
   inv_rev[k]= (-(acc + Z(s))).val();
  }
 }
 poly reduce(poly c) const {
  trim(c);
  if(int(c.size()) <= N) return c;
  const int dc= int(c.size()) - 1, L= dc - N + 1;
  poly cr(L);
  for(int i= 0; i < L; ++i) cr[i]= c[dc - i];
  poly qr= mul_low<Z>(cr, inv_rev, L);
  qr.resize(L);
  std::reverse(qr.begin(), qr.end());
  const poly qf= mul_low<Z>(qr, f, N);
  poly r(N);
  for(int k= 0; k < N; ++k) r[k]= (Z::raw(c[k]) - Z::raw(k < int(qf.size()) ? qf[k] : 0)).val();
  trim(r);
  return r;
 }
 // a (x + s) mod f
 poly mul_linear(const poly& a, u32 s) const {
  poly r(a.size() + 1);
  for(size_t i= 0; i < a.size(); ++i) r[i + 1]= (Z::raw(r[i + 1]) + Z::raw(a[i])).val(), r[i]= (Z::raw(r[i]) + Z::raw(a[i]) * Z::raw(s)).val();
  trim(r);
  if(int(r.size()) > N) {
   const Z lc= Z::raw(r[N]);
   for(int i= 0; i < N; ++i) r[i]= (Z::raw(r[i]) - lc * Z::raw(f[i])).val();
   r.resize(N), trim(r);
  }
  return r;
 }
 // (x + s)^e mod f
 poly pow_linear(u32 s, u64 e) const {
  poly r{Z(1).val()};
  for(int b= 63; b >= 0; --b) {
   if(r.size() > 1) {
    const int n= int(r.size());
    poly sq(2 * n - 1);
    convolve_internal::conv<Z>(r.data(), n, r.data(), n, sq.data(), 2 * n - 1);
    r= reduce(std::move(sq));
   } else if(r.size() == 1) r[0]= (Z::raw(r[0]) * Z::raw(r[0])).val();
   if(e >> b & 1) r= mul_linear(r, s);
  }
  return r;
 }
};
template <class Z> std::vector<Z> to_z(const poly& a) { return convolve_internal::from_u32<Z>(a); }
// h + d (d は定数)。空の vector に push_back しない形にする (gcc 15 が -Wfree-nonheap-object を誤って出すため)。
template <class Z> poly add_scalar(const poly& h, Z d) {
 poly r(std::max<std::size_t>(h.size(), 1), 0);
 std::copy(h.begin(), h.end(), r.begin());
 r[0]= (Z::raw(r[0]) + d).val();
 trim(r);
 return r;
}
template <class Z> poly gcd(const poly& a, const poly& b) { return convolve_internal::to_u32(poly_gcd(to_z<Z>(a), to_z<Z>(b))); }
template <class Z> poly divide(const poly& g, const poly& d) { return convolve_internal::to_u32(poly_divmod(to_z<Z>(g), to_z<Z>(d)).first); }
struct Rng {
 u64 x= 88172645463325252ull;
 u64 operator()() { return x^= x << 7, x^= x >> 9; }
};
template <class Z> void split(const poly& g, std::vector<Z>& roots, Rng& rng) {
 const int dg= int(g.size()) - 1;
 if(dg <= 0) return;
 if(dg == 1) return roots.push_back(-Z::raw(g[0])), void();  // x + g0 (monic)
 const ModF<Z> mf(g);
 const u32 M= Z::mod();
 while(true) {
  const u32 s= u32(rng() % M);
  const poly h= add_scalar<Z>(mf.pow_linear(s, (M - 1) / 2), -Z(1));
  const poly d= gcd<Z>(g, h);
  const int dd= int(d.size()) - 1;
  if(0 < dd && dd < dg) {
   split<Z>(d, roots, rng);
   split<Z>(divide<Z>(g, d), roots, rng);
   return;
  }
 }
}
}  // namespace polyroots_internal
namespace poly_roots_graeffe_internal {
using u32= unsigned;
using u64= unsigned long long;

template <class K> void trim(std::vector<K>& a) {
 while (!a.empty() && a.back() == K()) a.pop_back();
}

template <class K> K pow_mod(K a, u64 e) {
 K r= K(1);
 while (e) {
  if (e & 1) r*= a;
  a*= a, e>>= 1;
 }
 return r;
}

// 決まった種の乱択 (splitmix64)。
struct Rng {
 u64 x= 0x2545F4914F6CDD1Dull;
 u64 operator()() {
  x+= 0x9E3779B97F4A7C15ull;
  u64 z= x;
  z= (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
  z= (z ^ (z >> 27)) * 0x94D049BB133111EBull;
  return z ^ (z >> 31);
 }
};

// 1 段の Graeffe 変換。(a, b) -> (A, B) で A(x^2) = a(x) a(-x)、
// B(x^2) = (a(x) b(-x) + b(x) a(-x)) / 2。a = A_j、b = A_j' / 2^j のとき、
// 根 r で A_{j+1}(r^2) = 0、r = r^2 A_{j+1}'(r^2) / B_{j+1}(r^2)。
template <class K> void graeffe_step(const std::vector<K>& a, const std::vector<K>& b, std::vector<K>& an, std::vector<K>& bn) {
 const int d= int(a.size()) - 1;
 const int he= d / 2 + 1, ho= (d + 1) / 2;
 std::vector<K> E(he), O(ho), F(ho), G(ho);
 for (int i= 0; i <= d; ++i) (i & 1 ? O[i >> 1] : E[i >> 1])= a[i];
 for (int i= 0; i < int(b.size()); ++i) (i & 1 ? G[i >> 1] : F[i >> 1])= b[i];
 const std::vector<K> e2= convolve(E, E), o2= convolve(O, O), ef= convolve(E, F), og= convolve(O, G);
 an.assign(d + 1, K());
 for (int i= 0; i < int(e2.size()) && i <= d; ++i) an[i]+= e2[i];
 for (int i= 0; i < int(o2.size()) && i + 1 <= d; ++i) an[i + 1]-= o2[i];
 // EF - y OG はすでに (a b(-x) + b a(-x)) / 2 (1 段で 2 で割った形)。
 bn.assign(d, K());
 for (int i= 0; i < int(ef.size()) && i < d; ++i) bn[i]+= ef[i];
 for (int i= 0; i < int(og.size()) && i + 1 < d; ++i) bn[i + 1]-= og[i];
}

// 長さ n の変換の出力の点: q 番目の値が評価される点の値と、その指数 (w^sigma[q])。
// w は長さ n の原始根 (核の dft が使うものと同じ)。
template <class K> struct PointSet {
 int n= 0;
 std::vector<K> val;    // 点の値 w^sigma[q]
 std::vector<u32> sigma;
};

template <class Kern, class K> PointSet<K> make_points(K w, int n) {
 PointSet<K> ps;
 ps.n= n, ps.val.assign(n, K(1)), ps.sigma.assign(n, 0);
 if (n == 1) return ps;
 // 変換 x で点の値の並びを作る
 std::vector<K> x(n);
 x[1]= K(1);
 Kern::template dft<K::mod()>(x.data(), n);
 ps.val= std::move(x);
 // w^i と突き合わせて sigma を出す
 std::vector<std::pair<u32, int>> by_val(n), by_exp(n);
 K cur= K(1);
 for (int i= 0; i < n; ++i) by_exp[i]= {cur.val(), i}, cur*= w;
 for (int q= 0; q < n; ++q) by_val[q]= {ps.val[q].val(), q};
 std::sort(by_val.begin(), by_val.end());
 std::sort(by_exp.begin(), by_exp.end());
 for (int i= 0; i < n; ++i) ps.sigma[by_val[i].second]= u32(by_exp[i].second);
 return ps;
}

// 呼び出し側が条件を満たすときだけ使う (monic、deg >= 2、f(0) != 0、法が NTT の核向き)。
template <class Kern, class K> struct GraeffeSolver {
 using poly= std::vector<K>;
 static constexpr u32 P= K::mod();
 int d_= 0;
 int m_= 0;      // P - 1 = odd_ * 2^m_
 u32 odd_= 1;
 K root_{};      // 原始根 (核の dft と同じもの)
 int l_= 0;      // 部分群 H の 2 の側の指数 (|H| = odd * 2^l)
 int k_= 0;      // Graeffe の段数 (m - l)
 int climb_= 8;  // 1 回の climb でたどる段数
 std::vector<poly> lev_a_, lev_b_;  // 各段の A_j、B_j
 PointSet<K> pts_;                  // 長さ 2^l の点
 K shift_{};
 std::vector<K> roots_;
 std::vector<u64> tracked_;         // climb する零点の指数 (まだ 2 で割り切れる形)
 std::vector<PointSet<K>> stage_pts_;  // climb の段ごとの点 (長さ 2^s)

 void init() {
  u32 q= P - 1;
  m_= __builtin_ctz(q), odd_= q >> m_;
  root_= ntt_internal::primitive_root<P>();
 }

 // 部分群の指数を決める。|H| = odd * 2^l >= 4 (d + 1) を満たす最小の l (chi > 4 d)。
 void choose_levels() {
  l_= 0;
  while (l_ < m_ && (u64(odd_) << l_) < 4ull * u64(d_ + 1)) ++l_;
  if (l_ > 20) l_= 20;
  k_= m_ - l_;
 }

 // H の点 (v = u^c、u = g^{2^m}、c < odd) の評価。
 // 3 本の多項式 a、x a'、b を 1 つの coset で評価して rows に置く (n = 2^l)。
 void prepare3(const poly& a, const poly& xa, const poly& b, K v, int n, K* ra, K* rx, K* rb) const {
  const int n_terms= int(a.size()) + n - 1;
  const int terms= n_terms / n;
  const K V= pow_mod(v, n);
  std::vector<K> pw(size_t(terms + 1));
  pw[0]= K(1);
  for (int t= 1; t <= terms; ++t) pw[t]= pw[t - 1] * V;
  K vr= K(1);
  for (int r= 0; r < n; ++r) {
   K s0= K(0), s1= K(0), s2= K(0);
   for (int t= 0, idx= r; t < terms; ++t, idx+= n) {
    if (idx >= int(a.size())) break;
    s0+= a[idx] * pw[t];
    s1+= xa[idx] * pw[t];
    if (idx < int(b.size())) s2+= b[idx] * pw[t];
   }
   ra[r]= vr * s0, rx[r]= vr * s1, rb[r]= vr * s2;
   vr*= v;
  }
 }

 void evaluate_level() {
  const int n= 1 << l_;
  init_points();
  const K u= pow_mod(root_, u64(1) << m_);  // 位数 odd
  std::vector<K> xa(d_ + 1);
  for (int i= 1; i <= d_; ++i) xa[i]= lev_a_[k_][i] * K(u32(i));
  std::vector<K> ra(n), rx(n), rb(n);
  K vc= K(1);
  for (int c= 0; c < int(odd_); ++c, vc*= u) {
   prepare3(lev_a_[k_], xa, lev_b_[k_], vc, n, ra.data(), rx.data(), rb.data());
   std::vector<K> ta= ra, tx= rx, tb= rb;
   Kern::template dft<K::mod()>(ta.data(), n);
   bool any= false;
   for (int q= 0; q < n; ++q)
    if (ta[q] == K()) any= true;
   if (!any) continue;
   Kern::template dft<K::mod()>(tx.data(), n);
   Kern::template dft<K::mod()>(tb.data(), n);
   const u64 base= (u64(1) << m_) * u64(c);
   for (int q= 0; q < n; ++q) {
    if (!(ta[q] == K())) continue;
    const K z= vc * pts_.val[q];
    if (k_ == 0) {
     roots_.push_back(z + shift_);
     continue;
    }
    if (!(tb[q] == K())) {
     roots_.push_back(tx[q] * pow_mod(tb[q], P - 2) + shift_);
     continue;
    }
    const u64 e= base + u64(odd_) * (u64(1) << k_) * u64(pts_.sigma[q]);
    tracked_.push_back(e);
   }
  }
 }

 void init_points() {
  const K w= pow_mod(root_, (u64(P) - 1) / (u64(1) << l_));
  pts_= make_points<Kern>(w, 1 << l_);
 }

 const PointSet<K>& stage_points(int n) {
  for (auto& ps: stage_pts_)
   if (ps.n == n) return ps;
  const K w= pow_mod(root_, (u64(P) - 1) / u64(n));
  stage_pts_.push_back(make_points<Kern>(w, n));
  return stage_pts_.back();
 }

 // 1 本の多項式を coset (v * w^i, i < n) で評価する。
 void prepare1(const poly& a, K v, int n, K* out) const {
  const int terms= (int(a.size()) + n - 1) / n;
  const K V= pow_mod(v, n);
  std::vector<K> pw(size_t(terms + 1));
  pw[0]= K(1);
  for (int t= 1; t <= terms; ++t) pw[t]= pw[t - 1] * V;
  K vr= K(1);
  for (int r= 0; r < n; ++r) {
   K s= K(0);
   for (int t= 0, idx= r; t < terms; ++t, idx+= n)
    if (idx < int(a.size())) s+= a[idx] * pw[t];
   out[r]= vr * s;
   vr*= v;
  }
 }

 // tracked_ の点を、段 cur から段 j (n = 2^(cur-j) の coset) へたどる。
 // coset の零点が 1 つなら、その点は重根の像 (多重度は段で変わらない) なので、
 // B を評価せずに次の段へ送る。2 つ以上なら、B で単根を選り分けて記録する。
 void climb(int cur, int j) {
  const int n= 1 << (cur - j);
  const PointSet<K>& ps= stage_points(n);
  const u64 step_exp= u64(odd_) << (m_ - cur + j);
  std::vector<u64> next;
  std::vector<K> va(n), vb(n), vx(n);
  const poly& A= lev_a_[j];
  const poly& B= lev_b_[j];
  std::vector<K> xa;
  if (j > 0) {
   xa.assign(d_ + 1, K());
   for (int i= 1; i <= d_; ++i) xa[i]= A[i] * K(u32(i));
  }
  std::vector<int> zeros;
  for (u64 e: tracked_) {
   const u64 base= e >> (cur - j);
   const K v= pow_mod(root_, base);  // 2^(cur-j) 乗で元の点になる代表
   prepare1(A, v, n, va.data());
   Kern::template dft<K::mod()>(va.data(), n);
   zeros.clear();
   for (int q= 0; q < n; ++q)
    if (va[q] == K()) zeros.push_back(q);
   if (zeros.empty()) continue;  // F_p に根が無い (共役な根だけ) か、起きない
   if (j == 0) {
    for (int q: zeros) roots_.push_back(v * ps.val[q] + shift_);  // 段 0 では g の零点が根
    continue;
   }
   if (zeros.size() == 1) {  // 重根の像。B を評価せずに送る
    next.push_back(base + step_exp * u64(ps.sigma[zeros[0]]));
    continue;
   }
   prepare1(xa, v, n, vx.data());
   Kern::template dft<K::mod()>(vx.data(), n);
   prepare1(B, v, n, vb.data());
   Kern::template dft<K::mod()>(vb.data(), n);
   for (int q: zeros) {
    if (!(vb[q] == K())) {
     roots_.push_back(vx[q] * pow_mod(vb[q], P - 2) + shift_);
     continue;
    }
    next.push_back(base + step_exp * u64(ps.sigma[q]));
   }
  }
  tracked_.swap(next);
 }

 // monic、deg d_ >= 2、g(0) != 0 の g (f を shift_ だけずらしたもの) の根を roots_ に足す。
 void solve(poly g) {
  choose_levels();
  lev_a_.assign(k_ + 1, poly());
  lev_b_.assign(k_ + 1, poly());
  lev_a_[0]= std::move(g);
  lev_b_[0].assign(d_, K());
  for (int i= 1; i <= d_; ++i) lev_b_[0][i - 1]= lev_a_[0][i] * K(u32(i));
  for (int j = 1; j <= k_; ++j) graeffe_step(lev_a_[j - 1], lev_b_[j - 1], lev_a_[j], lev_b_[j]);
  evaluate_level();
  int cur= k_;
  while (!tracked_.empty() && cur > 0) {
   const int j= std::max(0, cur - climb_);
   climb(cur, j);
   cur= j;
  }
 }

};


// tangent Graeffe の道。f は monic、次数 >= 2、f(0) != 0。根を roots に足す。
// x + t でずらした f の根を求め、t 自体が根なら取り除いてやり直す。
template <class Kern, class Z> void graeffe_roots(std::vector<Z>& f, std::vector<Z>& roots) {
 using namespace poly_roots_graeffe_internal;
 GraeffeSolver<Kern, Z> solver;
 solver.init();
 Rng rng;
 const u32 P= Z::mod();
 while (true) {
  const u32 t= u32(rng() % (P - 1)) + 1;
  std::vector<Z> g= taylor_shift<convolve_internal::Auto>(f, Z(t));
  if (!(g[0] == Z())) {
   solver.d_= int(g.size()) - 1, solver.shift_= Z(t);
   solver.roots_.clear(), solver.tracked_.clear(), solver.stage_pts_.clear();
   solver.solve(std::move(g));
   for (auto& r: solver.roots_) roots.push_back(r);
   return;
  }
  // t が f の根: 重複度の分だけ取り除く
  roots.push_back(Z(t));
  while (f.size() >= 2) {
   Z s= Z(0);
   for (int i= int(f.size()) - 1; i >= 0; --i) s= s * Z(t) + f[i];
   if (!(s == Z())) break;
   for (int i= int(f.size()) - 1; i > 0; --i) f[i - 1]+= Z(t) * f[i];
   f.erase(f.begin());
  }
  poly_roots_graeffe_internal::trim(f);
  if (f.size() <= 1) return;
  if (f.size() == 2) {
   roots.push_back(-f[0]);
   return;
  }
  const Z il= f.back().inv();
  for (auto& x: f) x*= il;
 }
}
}  // namespace poly_roots_graeffe_internal

template <class Z, class Kern= typename ntt_internal::default_ntt<Z>::type> std::vector<Z> poly_roots(std::vector<Z> f) {
 using namespace polyroots_internal;
 polydiv_internal::trim(f);
 std::vector<Z> roots;
 if(f.size() <= 1) return roots;
 int z= 0;
 while(f[z] == Z()) ++z;
 if(z) roots.push_back(Z()), f.erase(f.begin(), f.begin() + z);
 if(f.size() <= 1) return roots;
 const u32 M= Z::mod();
 if(M == 2) {  // 残りの根は 1 だけがありうる
  Z s(0);
  for(auto& x: f) s+= x;
  if(s == Z()) roots.push_back(Z(1));
  return roots;
 }
 const Z il= f.back().inv();
 for(auto& x: f) x*= il;
 // 法の 2 の冪が足りて NTT の核が使えるときは tangent Graeffe に回す。
 // |H| = odd 2^l >= 4 (d + 1) を満たす最小の l が 20 以下で、Graeffe の段 k = m - l が 1 以上あること。
 if constexpr(ntt_internal::static_ntt_mod<Z>::value) {
  constexpr u32 Pc= ntt_internal::static_ntt_mod<Z>::mod;
  const int d= int(f.size()) - 1;
  const int m= __builtin_ctz(Pc - 1), odd= (Pc - 1) >> m;
  int l= 0;
  while(l < m && (u64(odd) << l) < 4ull * u64(d + 1)) ++l;
  if(l <= 20 && l < m && d + 1 <= (1 << 19)) {
   poly_roots_graeffe_internal::graeffe_roots<Kern>(f, roots);
   return roots;
  }
 }
 poly g= convolve_internal::to_u32(f);
 Rng rng;
 const ModF<Z> mf(g);
 const poly h= mf.pow_linear(0, (M - 1) / 2);  // x^{(p-1)/2} mod f
 split<Z>(gcd<Z>(g, add_scalar<Z>(h, -Z(1))), roots, rng);
 split<Z>(gcd<Z>(g, add_scalar<Z>(h, Z(1))), roots, rng);
 return roots;
}
