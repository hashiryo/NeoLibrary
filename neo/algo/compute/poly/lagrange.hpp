#pragma once
#include "neo/base/core/util/simd.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>
#include "neo/base/core/convolve/naive.hpp"
// 多項式の補間。K は体で、ZMod なら法は素数であること。
// - interpolate_iota(y, x): y_i = f(i) (0 ≤ i < n) を満たす n-1 次以下の f の f(x)。O(n)。
// - interpolate(x, y): 点 (x_i, y_i) を通る n-1 次以下の多項式の係数 (x_i は相異なる)。O(n^2)。ZMod は冪の和と畳み込みの形。
// - sum_exp_poly(y, r, n): y_i = f(i) (0 ≤ i ≤ d) の d 次以下の f について Σ_{i=0}^{n-1} r^i f(i)。O(d)。
// - sum_exp_poly_limit(y, r): Σ_{i=0}^{∞} r^i f(i) (r ≠ 1、和は分母 (1 - r)^{d+1} の有理式として定める)。O(d)。
// interpolate_iota は、ラグランジュの基底の比 L_k(x) / L_{k-1}(x) = -(d-k+1)(x-k+1) / (k(x-k)) の分子を acc に、分母を途中の和に掛けながら
// k の順に足す (Horner の形)。割り算は最後の 1 回だけで、x が 0..d の値を取っても式はそのまま成り立つ。
// sum_exp_poly は、S(x) = Σ_{i<x} r^i f(i) が c + r^x g(x) (g は d 次以下) と書けることを使う (min_25 の方法)。
// g の d+1 階差分が 0 なので c = r^{d+1} Σ_k C(d+1, k) (-1)^{d+1-k} r^{-k} S(k) / (1 - r)^{d+1}、g(k) = (S(k) - c) r^{-k}。
// s_k = S(k) r^{-k} は s_k = (s_{k-1} + y_{k-1}) / r で進むので、c の和と g(n) の補間を、y を 1 回なめる間に同じ形で求める。
// ZMod (法が奇数) では、列を 8 つの区間に分け、区間ごとの和を AVX2 の Montgomery の積で同時に進めてからつなぐ。作業の配列は要らない。
namespace lagrange_internal {
using u32= unsigned;
using u64= unsigned long long;
// x y 2^{-32} mod M を 8 個ずつ (M は奇数、x と y が 2M 未満なら結果も 2M 未満)。
[[gnu::always_inline]] inline __m256i mont8(__m256i x, __m256i y, __m256i mv, __m256i mi) {
 const __m256i te= _mm256_mul_epu32(x, y), to= _mm256_mul_epu32(_mm256_srli_epi64(x, 32), _mm256_srli_epi64(y, 32));
 const __m256i ue= _mm256_add_epi64(te, _mm256_mul_epu32(_mm256_mul_epu32(te, mi), mv));
 const __m256i uo= _mm256_add_epi64(to, _mm256_mul_epu32(_mm256_mul_epu32(to, mi), mv));
 return _mm256_blend_epi32(_mm256_srli_epi64(ue, 32), uo, 0b10101010);
}
// (a b + c d) 2^{-32} mod M を 8 個ずつ (a b + c d < 2^32 M なら 2M 未満)。
[[gnu::always_inline]] inline __m256i mont8(__m256i a, __m256i b, __m256i c, __m256i d, __m256i mv, __m256i mi) {
 const __m256i te= _mm256_add_epi64(_mm256_mul_epu32(a, b), _mm256_mul_epu32(c, d));
 const __m256i to= _mm256_add_epi64(_mm256_mul_epu32(_mm256_srli_epi64(a, 32), _mm256_srli_epi64(b, 32)), _mm256_mul_epu32(_mm256_srli_epi64(c, 32), _mm256_srli_epi64(d, 32)));
 const __m256i ue= _mm256_add_epi64(te, _mm256_mul_epu32(_mm256_mul_epu32(te, mi), mv));
 const __m256i uo= _mm256_add_epi64(to, _mm256_mul_epu32(_mm256_mul_epu32(to, mi), mv));
 return _mm256_blend_epi32(_mm256_srli_epi64(ue, 32), uo, 0b10101010);
}
// 法 M (奇数) の Montgomery の定数。R1 = 2^32 mod M (Montgomery の 1)、R2 = R1^2。
template <class Z> struct Mont {
 u32 M, R1, R2;
 __m256i mv, mi;
 Mont(): M(Z::mod()) {
  u32 x= M;
  for(int i= 0; i < 5; ++i) x*= 2 - M * x;
  mv= _mm256_set1_epi32(M), mi= _mm256_set1_epi32(-x);
  R1= Z(u64(1) << 32).val(), R2= (Z::raw(R1) * Z::raw(R1)).val();
 }
 [[gnu::always_inline]] __m256i mul(__m256i x, __m256i y) const { return mont8(x, y, mv, mi); }
 [[gnu::always_inline]] __m256i mul(__m256i a, __m256i b, __m256i c, __m256i d) const { return mont8(a, b, c, d, mv, mi); }
 [[gnu::always_inline]] __m256i red(__m256i x) const { return _mm256_min_epu32(x, _mm256_sub_epi32(x, mv)); }
 [[gnu::always_inline]] __m256i add(__m256i x, __m256i y) const { return red(_mm256_add_epi32(x, y)); }  // M 未満どうし
};
// p[j L + i] (j < 8) をレーン j に置いた 8 本 (i < 8)。8 x 8 の転置。
[[gnu::always_inline]] inline void load_t8(const u32* p, std::size_t L, __m256i* r) {
 __m256i a[8], b[8];
 for(int j= 0; j < 8; ++j) a[j]= _mm256_loadu_si256((const __m256i*)(p + j * L));
 for(int j= 0; j < 8; j+= 4) {
  const __m256i x0= _mm256_unpacklo_epi32(a[j], a[j + 1]), x1= _mm256_unpackhi_epi32(a[j], a[j + 1]);
  const __m256i x2= _mm256_unpacklo_epi32(a[j + 2], a[j + 3]), x3= _mm256_unpackhi_epi32(a[j + 2], a[j + 3]);
  b[j]= _mm256_unpacklo_epi64(x0, x2), b[j + 1]= _mm256_unpackhi_epi64(x0, x2), b[j + 2]= _mm256_unpacklo_epi64(x1, x3), b[j + 3]= _mm256_unpackhi_epi64(x1, x3);
 }
 for(int j= 0; j < 4; ++j) r[j]= _mm256_permute2x128_si256(b[j], b[j + 4], 0x20), r[j + 4]= _mm256_permute2x128_si256(b[j], b[j + 4], 0x31);
}
// 値の列を k = 1, 2, ... と 1 回なめて、割り算なしで次の和をためる。
//   LAG: 点 0..d での値 v_k の、x での補間。t2 = Σ_k v_k (Π_{i≤k} num_i) (Π_{i>k} den_i)、num_k = -(d-k+1)(x-k+1)、den_k = k(x-k) とすると、
//        k = d まで進めたとき f(x) = (-1)^d t2 / (d!)^2。u は v_k = q^k としたときの同じ和。
//   CON: t1 = Σ_{k≥1} v_k (Π_{i≤k} -(d+2-i)) (Π_{i>k} i)。k = d+1 まで進めると、Σ_k (-1)^{d+1-k} C(d+1, k) v_k = (-1)^{d+1} t1 / (d+1)!。
//   SUM: v_k は y_k でなく s_k (s_0 = 0、s_k = (s_{k-1} + y_{k-1}) q)。CON でなければ q = 1。
template <class Z, bool SUM, bool CON, bool LAG> struct Sweep {
 const Z* y;
 int d;
 Z q, x;
 Z s= Z(0), qk= Z(1), f= Z(1), a1= Z(1), t1= Z(0), a2= Z(1), t2, u= Z(1);  // f = k!
 Sweep(const Z* y, int d, Z q, Z x): y(y), d(d), q(q), x(x), t2(SUM ? Z(0) : y[0]) {}
 [[gnu::always_inline]] void step(int i) {
  const Z k(i);
  if constexpr(SUM) s= (s + y[i - 1]) * q, qk*= q;
  const Z v= SUM ? s : y[i];
  if constexpr(CON) a1*= k - Z(d + 2), t1= t1 * k + v * a1;
  if constexpr(LAG) {
   const Z den= k * (x - k);
   a2*= (k - Z(d + 1)) * (x + Z(1) - k), t2= t2 * den + v * a2;
   if constexpr(SUM && CON) u= u * den + qk * a2;
  }
  f*= k;
 }
 // k = 1, ..., 8L を、長さ L の 8 つの区間に分けて同時に進める。区間の中では s を 0 から始め、始まりの s の寄与は、s の分を
 // q^i に替えた和 b1、b2 に掛けて足す。a1、a2、e1、e2、b1、b2 と 1 次式、2 次式の値は Montgomery の形で、式の値は差分を足して進める。
 void lanes(int L) {
  const Mont<Z> mt;
  const auto cst= [&](Z v) { return _mm256_set1_epi32((v * Z::raw(mt.R1)).val()); };
  const auto sub= [&](__m256i a, __m256i b) { a= _mm256_sub_epi32(a, b); return _mm256_min_epu32(a, _mm256_add_epi32(a, mt.mv)); };  // M 未満どうし
  const auto mul= [&](__m256i a, __m256i b) { return mt.mul(a, b); };
  const auto mulr= [&](__m256i a, __m256i b) { return mt.red(mt.mul(a, b)); };
  const __m256i one= _mm256_set1_epi32(1), R= _mm256_set1_epi32(mt.R1), m2= _mm256_set1_epi32(2 * mt.M), zero= _mm256_setzero_si256();
  // a b + c を 2M 未満で返す。a b < 2^32 M、c < 2M。
  const auto muladd= [&](__m256i a, __m256i b, __m256i c) { const __m256i t= _mm256_add_epi32(mt.mul(a, b), c); return _mm256_min_epu32(t, _mm256_sub_epi32(t, m2)); };
  const __m256i Q= cst(q), two= cst(Z(2)), twoQ= cst(q + q);
  __m256i k= mulr(_mm256_setr_epi32(1, L + 1, 2 * L + 1, 3 * L + 1, 4 * L + 1, 5 * L + 1, 6 * L + 1, 7 * L + 1), _mm256_set1_epi32(mt.R2));
  __m256i n1= sub(k, cst(Z(d + 2))), n1q= mulr(n1, Q);
  __m256i d2= mulr(k, sub(cst(x), k)), dd2= sub(sub(cst(x - Z(1)), k), k);
  __m256i n2= mulr(sub(k, cst(Z(d + 1))), sub(cst(x + Z(1)), k)), dn2= sub(sub(cst(x + Z(d + 1)), k), k), n2q= mulr(n2, Q), dn2q= mulr(dn2, Q);
  __m256i S= zero, F= one, A1= R, T1= zero, E1= R, B1= zero, A2= R, T2= zero, E2= R, B2= zero, P2= one;
  const u32* const p= reinterpret_cast<const u32*>(y + !SUM);  // k = 1 で読む値の場所
  for(int i= 0; i < L; i+= 8) {
   __m256i v[8];
   const int m= std::min(8, L - i);
   if(m == 8) load_t8(p + i, L, v);
   else
    for(int j= 0; j < m; ++j) {
     const u32* c= p + i + j;
     v[j]= _mm256_setr_epi32(c[0], c[L], c[2 * std::size_t(L)], c[3 * std::size_t(L)], c[4 * std::size_t(L)], c[5 * std::size_t(L)], c[6 * std::size_t(L)], c[7 * std::size_t(L)]);
    }
   for(int j= 0; j < m; ++j) {
    __m256i w= v[j];
    if constexpr(SUM) w= S= mulr(_mm256_add_epi32(S, w), Q);
    else w= mt.red(w);
    if constexpr(CON) {
     A1= mul(A1, n1), T1= mt.mul(T1, k, w, A1), E1= mul(E1, n1q), B1= muladd(B1, k, E1);
     n1= mt.add(n1, R), n1q= mt.add(n1q, Q);
    }
    if constexpr(LAG) {
     A2= mul(A2, n2), T2= mt.mul(T2, d2, w, A2), P2= mul(P2, d2);
     n2= mt.add(n2, dn2), dn2= sub(dn2, two);
     if constexpr(SUM && CON) E2= mul(E2, n2q), B2= muladd(B2, d2, E2), n2q= mt.add(n2q, dn2q), dn2q= sub(dn2q, twoQ);
     else if constexpr(SUM) B2= muladd(B2, d2, A2);
     d2= mt.add(d2, dd2), dd2= sub(dd2, two);
    }
    F= mul(F, k), k= mt.add(k, R);
   }
  }
  // 区間を前からつなぐ。
  const auto out= [&](__m256i v) {
   std::array<u32, 8> a;
   _mm256_storeu_si256((__m256i*)a.data(), v);
   return a;
  };
  const auto sv= out(S), fv= out(F), a1v= out(mul(A1, one)), t1v= out(T1), b1v= out(mul(B1, one)), a2v= out(mul(A2, one)), t2v= out(T2), b2v= out(mul(B2, one)), pv= out(P2);
  const Z qL= q.pow(L);
  for(int j= 0; j < 8; ++j) {
   if constexpr(CON) t1= t1 * Z(fv[j]) + a1 * (Z(t1v[j]) + s * Z(b1v[j])), a1*= Z(a1v[j]);
   if constexpr(LAG) {
    t2= t2 * Z(pv[j]) + a2 * (Z(t2v[j]) + s * Z(b2v[j]));
    if constexpr(SUM && CON) u= u * Z(pv[j]) + a2 * qk * Z(b2v[j]);
    a2*= Z(a2v[j]);
   }
   if constexpr(SUM) s= Z(sv[j]) + s * qL, qk*= qL;
   f*= Z(fv[j]);
  }
 }
 // k = d まで進める。
 void run() {
  int k= 1;
  if(d >= 64) lanes(d / 8), k+= d / 8 * 8;
  for(; k <= d; ++k) step(k);
 }
};
// Σ_{i<m} r^i y_i。32 個ずつ、上から r^{32} を掛けて足す。
template <class Z> Z dot_pow(const Z* y, int m, Z r) {
 const Mont<Z> mt;
 alignas(32) u32 a[32]= {};
 const int e= m / 32 * 32;
 for(int i= e; i < m; ++i) a[i - e]= y[i].val();
 __m256i v[4];
 for(int t= 0; t < 4; ++t) v[t]= _mm256_load_si256((const __m256i*)(a + 8 * t));
 const __m256i r32= _mm256_set1_epi32((r.pow(32) * Z::raw(mt.R1)).val());
 for(int b= e - 32; b >= 0; b-= 32)
  for(int t= 0; t < 4; ++t) v[t]= _mm256_add_epi32(mt.mul(v[t], r32), _mm256_loadu_si256(reinterpret_cast<const __m256i*>(y + b + 8 * t)));
 for(int t= 0; t < 4; ++t) _mm256_store_si256((__m256i*)(a + 8 * t), v[t]);
 Z res(0);
 for(int j= 32; j--;) res= res * r + Z(a[j]);
 return res;
}
// S(x) = Σ_{i<x} r^i f(i) = c + r^x g(x) の c。w は k = d まで進めてあり、1 点だけ進める。g = Σ_k L_k(x) (S(k) - c) r^{-k} に要る 1/d! を fi に置く。
template <class Z, bool LAG> Z const_term(Sweep<Z, true, true, LAG>& w, Z r, Z& fi) {
 const int N= w.d + 1;
 const Z k(N);
 w.s= (w.s + w.y[N - 1]) * w.q, w.t1= w.t1 * k - w.s * w.a1, w.f*= k;  // 最後の重みは -(d+2-N) = -1
 const Z om= (Z(1) - r).pow(N), iv= (w.f * om).inv();
 fi= iv * om * k;
 const Z c= r.pow(N) * w.t1 * iv;
 return N & 1 ? -c : c;
}
template <class K> K iota_generic(const std::vector<K>& y, K x) {
 const int n= int(y.size());
 std::vector<K> suf(n + 1, K(1));
 for(int i= n - 1; i >= 0; --i) suf[i]= suf[i + 1] * (x - K(i));
 std::vector<K> fact(n, K(1));
 for(int i= 1; i < n; ++i) fact[i]= fact[i - 1] * K(i);
 K pre(1), res(0);
 for(int i= 0; i < n; ++i) {
  K t= y[i] * pre * suf[i + 1] / (fact[i] * fact[n - 1 - i]);
  res+= ((n - 1 - i) & 1) ? -t : t;
  pre*= x - K(i);
 }
 return res;
}
// a x mod M を 8 個ずつ (a < M、x < M、q = floor(x 2^32 / M))。M 未満で返す。
[[gnu::always_inline]] inline __m256i shoup8(__m256i a, __m256i x, __m256i q, __m256i p) {
 const __m256i ev= _mm256_srli_epi64(_mm256_mul_epu32(a, q), 32), od= _mm256_mul_epu32(_mm256_srli_epi64(a, 32), q);
 const __m256i r= _mm256_sub_epi32(_mm256_mullo_epi32(a, x), _mm256_mullo_epi32(_mm256_blend_epi32(ev, od, 0b10101010), p));
 return _mm256_min_epu32(r, _mm256_sub_epi32(r, p));
}
template <class Z> std::vector<Z> interp_zmod(const std::vector<Z>& X, const std::vector<Z>& Y) {
 const int n= int(X.size());
 const Mont<Z> mt;
 const u32 M= mt.M;
 auto red8= [&](__m256i v) { return _mm256_min_epu32(v, _mm256_sub_epi32(v, mt.mv)); };
 const u32 R1= Z(u64(1) << 32).val(), R2= (Z::raw(R1) * Z::raw(R1)).val();
 // 1. P (長さ n + 1)。P_new[k] = P[k-1] + c P[k] (c = -x_j) を上から 8 個ずつ (読みを先に済ませる)。
 std::vector<u32> P(n + 1 + 16, 0);
 P[0]= Z(1).val();
 for(int j= 0; j < n; ++j) {
  const u32 c= (-X[j]).val(), q= u32((u64(c) << 32) / M);
  const __m256i vc= _mm256_set1_epi32(c), vq= _mm256_set1_epi32(q);
  int k= j + 2;  // P_new の添字は 0..j+1
  for(; k - 8 >= 0; k-= 8) {
   const int lo= k - 8;
   const __m256i cur= _mm256_loadu_si256((const __m256i*)(P.data() + lo));
   const __m256i prev= lo ? _mm256_loadu_si256((const __m256i*)(P.data() + lo - 1)) : _mm256_permutevar8x32_epi32(_mm256_and_si256(cur, _mm256_setr_epi32(-1, -1, -1, -1, -1, -1, -1, 0)), _mm256_setr_epi32(7, 0, 1, 2, 3, 4, 5, 6));
   _mm256_storeu_si256((__m256i*)(P.data() + lo), red8(_mm256_add_epi32(prev, shoup8(cur, vc, vq, mt.mv))));
  }
  for(--k; k >= 0; --k) P[k]= ((k ? Z::raw(P[k - 1]) : Z(0)) + Z::raw(c) * Z::raw(P[k])).val();
 }
 // 2. P'(x_i) を Horner の方法で (係数と x は Montgomery の形)。
 std::vector<u32> dPm(n);
 for(int k= 0; k < n; ++k) dPm[k]= (Z(k + 1) * Z::raw(P[k + 1]) * Z::raw(R1)).val();
 const int ng= (n + 7) / 8;
 std::vector<u32> xs(8 * ng + 32, 0), ds(8 * ng + 32, 1);
 for(int i= 0; i < n; ++i) xs[i]= X[i].val();
 const __m256i r2= _mm256_set1_epi32(R2), one= _mm256_set1_epi32(1);
 for(int g= 0; g < ng; g+= 4) {
  __m256i xm[4], d[4];
  for(int t= 0; t < 4; ++t) xm[t]= mont8(_mm256_loadu_si256((const __m256i*)(xs.data() + 8 * (g + t))), r2, mt.mv, mt.mi), d[t]= _mm256_setzero_si256();
  for(int k= n - 1; k >= 0; --k) {
   const __m256i c= _mm256_set1_epi32(dPm[k]);
   for(int t= 0; t < 4; ++t) d[t]= red8(_mm256_add_epi32(red8(mont8(d[t], xm[t], mt.mv, mt.mi)), c));
  }
  for(int t= 0; t < 4; ++t) _mm256_storeu_si256((__m256i*)(ds.data() + 8 * (g + t)), red8(mont8(d[t], one, mt.mv, mt.mi)));
 }
 // 3. w_i = y_i / P'(x_i) (逆元はまとめて)
 std::vector<u32> w(8 * ng + 32, 0);
 {
  std::vector<Z> pre(n);
  Z acc(1);
  for(int i= 0; i < n; ++i) pre[i]= acc, acc*= Z::raw(ds[i]);
  Z iv= acc.inv();
  for(int i= n - 1; i >= 0; --i) w[i]= (iv * pre[i] * Y[i]).val(), iv*= Z::raw(ds[i]);
 }
 // 4. s_m = Σ_i w_i x_i^m (m < n)。点の組 4 つずつ、m ごとに 8 レーンの和を sv[m] に足す。
 std::vector<u32> sv(8 * std::size_t(n), 0);
 for(int g= 0; g < ng; g+= 4) {
  __m256i xm[4], v[4];
  for(int t= 0; t < 4; ++t) {
   xm[t]= mont8(_mm256_loadu_si256((const __m256i*)(xs.data() + 8 * (g + t))), r2, mt.mv, mt.mi);
   v[t]= _mm256_loadu_si256((const __m256i*)(w.data() + 8 * (g + t)));
  }
  for(int m= 0; m < n; ++m) {
   __m256i acc= _mm256_loadu_si256((const __m256i*)(sv.data() + 8 * m));
   for(int t= 0; t < 4; ++t) acc= red8(_mm256_add_epi32(acc, v[t])), v[t]= red8(mont8(v[t], xm[t], mt.mv, mt.mi));
   _mm256_storeu_si256((__m256i*)(sv.data() + 8 * m), acc);
  }
 }
 std::vector<u32> s(n);
 for(int m= 0; m < n; ++m) {
  u64 t= 0;
  for(int b= 0; b < 8; ++b) t+= sv[8 * m + b];
  s[m]= Z(t).val();
 }
 // 5. f_k = Σ_m P_{k+1+m} s_m。Prev[j] = P_{n-j} として f_k = (Prev s)[n-1-k]。
 std::vector<u32> Prev(n), c(n);
 for(int j= 0; j < n; ++j) Prev[j]= P[n - j];
 convolve_internal::conv<Z>(Prev.data(), n, s.data(), n, c.data(), n);
 std::vector<Z> f(n);
 for(int k= 0; k < n; ++k) f[k]= Z::raw(c[n - 1 - k]);
 return f;
}
}  // namespace lagrange_internal
// 小さい側の補間と和の道具 (namespace lagrange)。速い木の版は neo/base/core/poly/multipoint.hpp の interpolate。
namespace lagrange {
// y_i = f(i) (0 ≤ i < n) を満たす n-1 次以下の f の f(x)。
template <class K> K interpolate_iota(const std::vector<K>& y, unsigned long long x) {
 if(y.empty()) return K();
 if(x < y.size()) return y[x];
 if constexpr(convolve_internal::is_zmod_v<K>)
  if(K::mod() & 1) {
   lagrange_internal::Sweep<K, false, false, true> w(y.data(), int(y.size()) - 1, K(1), K(x));
   w.run();
   const K r= w.t2 * (w.f * w.f).inv();
   return w.d & 1 ? -r : r;
  }
 return lagrange_internal::iota_generic(y, K(x));
}
// 点 (x_i, y_i) を通る n-1 次以下の多項式の係数。f = Σ_i w_i P(X)/(X - x_i) (P = Π (X - x_j)、w_i = y_i / P'(x_i))。
// ZMod (法は 2 より大きい素数) では、P/(X - x_i) の k 次の係数が Σ_{t>k} P_t x_i^{t-k-1} なので
// f_k = Σ_m P_{k+1+m} s_m (s_m = Σ_i w_i x_i^m) と書き、P は Shoup の方法で 8 個ずつ、P'(x_i) と s_m は点を 8 個ずつ
// レーンに載せた Montgomery の積 (4 組を並べる) で作り、f は逆に並べた P と s の畳み込みの下半分を素朴な積の核で求める。
// ほかの型は、点ごとに組立除法で P/(X - x_i) を作って足す。
template <class K> std::vector<K> interpolate(const std::vector<K>& x, const std::vector<K>& y) {
 const int n= int(x.size());
 if(n == 0) return {};
 if constexpr(convolve_internal::is_zmod_v<K>) {
  if(n > 8 && (K::mod() & 1)) return lagrange_internal::interp_zmod(x, y);
 }
 std::vector<K> P(n + 1, K());
 P[0]= K(1);
 for(int j= 0; j < n; ++j) {
  for(int k= j + 1; k > 0; --k) P[k]= P[k - 1] - x[j] * P[k];
  P[0]= -x[j] * P[0];
 }
 std::vector<K> f(n, K()), q(n);
 for(int i= 0; i < n; ++i) {
  // q = P / (X - x_i)、q_{n-1} = 1、q_{k-1} = P_k + x_i q_k
  q[n - 1]= P[n];
  for(int k= n - 1; k > 0; --k) q[k - 1]= P[k] + x[i] * q[k];
  K d(0);
  for(int k= n - 1; k >= 0; --k) d= d * x[i] + q[k];  // P'(x_i) = q(x_i)
  const K w= y[i] / d;
  for(int k= 0; k < n; ++k) f[k]+= w * q[k];
 }
 return f;
}
// Σ_{i=0}^{n-1} r^i f(i) (y_i = f(i)、0 ≤ i ≤ d)。0^0 = 1。
template <class K> K sum_exp_poly(const std::vector<K>& y, K r, unsigned long long n) {
 using namespace lagrange_internal;
 using lagrange_internal::u64;  // 利用者が先に書いた同じ名前の別名と、あいまいにしない
 if(n == 0 || y.empty()) return K();
 if(r == K()) return y[0];
 const int D= int(y.size()) - 1;
 if constexpr(convolve_internal::is_zmod_v<K>)
  if(K::mod() & 1) {
   if(n <= u64(D) + 1) return dot_pow(y.data(), int(n), r);
   if(r == K(1)) {  // F(x) = Σ_{i<x} f(i) は d+1 次の多項式で、F(0..d+1) から補間する
    Sweep<K, true, false, true> w(y.data(), D + 1, r, K(n));
    w.run();
    const K v= w.t2 * (w.f * w.f).inv();
    return D & 1 ? v : -v;
   }
   Sweep<K, true, true, true> w(y.data(), D, r.inv(), K(n));
   w.run();
   K fi;
   const K c= const_term(w, r, fi), g= (w.t2 - c * w.u) * fi * fi;
   return c + r.pow(n) * (D & 1 ? -g : g);
  }
 if(r == K(1)) {
  std::vector<K> F(D + 2);
  F[0]= K();
  for(int k= 0; k <= D; ++k) F[k + 1]= F[k] + y[k];
  return interpolate_iota(F, n);
 }
 {  // 汎用の道 (ZMod で法が偶数のときも)
  std::vector<K> S(D + 2);
  S[0]= K();
  K q(1);
  for(int i= 0; i <= D; ++i) S[i + 1]= S[i] + q * y[i], q*= r;
  if(n <= u64(D) + 1) return S[n];
  // C(D+1, k) と r^{-k}
  std::vector<K> C(D + 2, K());
  C[0]= K(1);
  for(int k= 1; k <= D + 1; ++k) C[k]= C[k - 1] * K(D + 2 - k) / K(k);
  const K ir= K(1) / r;
  K num(0), rk(1);
  for(int k= 0; k <= D + 1; ++k) {
   const K w= C[k] * rk * S[k];
   num+= ((D + 1 - k) & 1) ? -w : w;
   rk*= ir;
  }
  K rd(1), om(1);
  for(int k= 0; k <= D; ++k) rd*= r, om*= K(1) - r;
  const K c= num * rd / om;
  std::vector<K> g(D + 1);
  rk= K(1);
  for(int k= 0; k <= D; ++k) g[k]= (S[k] - c) * rk, rk*= ir;
  K rn(1), b= r;
  for(auto e= n; e; e>>= 1, b*= b)
   if(e & 1) rn*= b;
  return c + rn * interpolate_iota(g, n);
 }
}
// Σ_{i=0}^{∞} r^i f(i) (r ≠ 1)。
template <class K> K sum_exp_poly_limit(const std::vector<K>& y, K r) {
 using namespace lagrange_internal;
 if(y.empty()) return K();
 if(r == K()) return y[0];
 const int D= int(y.size()) - 1;
 if constexpr(convolve_internal::is_zmod_v<K>)
  if(K::mod() & 1) {
   Sweep<K, true, true, false> w(y.data(), D, r.inv(), K());
   w.run();
   K fi;
   return const_term(w, r, fi);
  }
 {  // 汎用の道 (ZMod で法が偶数のときも)
  std::vector<K> S(D + 2);
  S[0]= K();
  K q(1);
  for(int i= 0; i <= D; ++i) S[i + 1]= S[i] + q * y[i], q*= r;
  std::vector<K> C(D + 2, K());
  C[0]= K(1);
  for(int k= 1; k <= D + 1; ++k) C[k]= C[k - 1] * K(D + 2 - k) / K(k);
  const K ir= K(1) / r;
  K num(0), rk(1);
  for(int k= 0; k <= D + 1; ++k) {
   const K w= C[k] * rk * S[k];
   num+= ((D + 1 - k) & 1) ? -w : w;
   rk*= ir;
  }
  K rd(1), om(1);
  for(int k= 0; k <= D; ++k) rd*= r, om*= K(1) - r;
  return num * rd / om;
 }
}
}  // namespace lagrange
