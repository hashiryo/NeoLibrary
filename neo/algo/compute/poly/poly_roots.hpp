#pragma once
#include <algorithm>
#include <cstdint>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/naive.hpp"
#include "neo/base/core/convolve/ntt_common.hpp"
#include "neo/base/core/convolve/ntt_double.hpp"
#include "neo/base/core/convolve/ntt_graeffe.hpp"
#include "neo/base/core/poly/poly_divmod.hpp"
#include "neo/base/core/poly/taylor_shift.hpp"
#include "neo/base/core/util/splitmix64.hpp"
#include "neo/base/core/util/simd.hpp"
#include "neo/base/core/util/trim.hpp"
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
using trim_internal::trim;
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
  trim_internal::trim(c);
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
  trim_internal::trim(r);
  return r;
 }
 // a (x + s) mod f
 poly mul_linear(const poly& a, u32 s) const {
  poly r(a.size() + 1);
  for(size_t i= 0; i < a.size(); ++i) r[i + 1]= (Z::raw(r[i + 1]) + Z::raw(a[i])).val(), r[i]= (Z::raw(r[i]) + Z::raw(a[i]) * Z::raw(s)).val();
  trim_internal::trim(r);
  if(int(r.size()) > N) {
   const Z lc= Z::raw(r[N]);
   for(int i= 0; i < N; ++i) r[i]= (Z::raw(r[i]) - lc * Z::raw(f[i])).val();
   r.resize(N), trim_internal::trim(r);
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
 trim_internal::trim(r);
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

using trim_internal::trim;

template <class K> K pow_mod(K a, u64 e) {
 K r= K(1);
 while (e) {
  if (e & 1) r*= a;
  a*= a, e>>= 1;
 }
 return r;
}

// 法 P の Montgomery 表現 (R = 2^32) の掛け算。u128 を使わないので、繰り返しをベクトルの命令にできる。
template <u32 P> struct Mont {
 static constexpr u32 ni= [] {
  u32 x= 1;
  for (int i= 0; i < 5; ++i) x*= 2 - P * x;
  return 0u - x;
 }();  // -P^{-1} mod 2^32
 static constexpr u32 r1= u32((u64(1) << 32) % P), r2= u32(u64(r1) * r1 % P);
 // a b / R mod P。a b < P 2^32 なら、結果は 2P 未満。
 static constexpr u32 mul(u32 a, u32 b) {
  const u64 t= u64(a) * b;
  return u32((t + u64(u32(t) * ni) * P) >> 32);
 }
 // x V mod P の 2P 未満の値 (Shoup の方法)。x < 2^32、V < P で、Vq = floor(V 2^32 / P)。
 static constexpr u32 shoup(u32 x, u32 V, u32 Vq) { return x * V - u32((u64(x) * Vq) >> 32) * P; }
 static constexpr u32 quot(u32 V) { return u32((u64(V) << 32) / P); }
 // a (2P 未満) の Montgomery 表現 (P 未満)。
 static constexpr u32 to(u32 a) {
  const u32 x= mul(a, r2);
  return x >= P ? x - P : x;
 }
};
// GCC の -O2 は長さが定数の繰り返しだけをベクトルにするので、BLOCK 個ずつ回す。
// それでも GCC の -O2 はこの繰り返しをベクトルにしないので、ここだけ O3 で組む (clang はこの pragma を知らず、-O2 でベクトルにする)。
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("O3")
#define NEO_POLY_ROOTS_PUSHED 1
#endif
constexpr int BLOCK= 64;
// out[r] = v^r Σ_t a[r + t n] V^t (r < n) の 2P 未満の値。a は len 個の 2P 未満の値、V は P 未満で Vq はその Shoup の商、vr[r] は v^r の Montgomery 表現 (P 未満)。
// Horner の途中の値は 4P 未満に保つ (4P < 2^32 なので、shoup と mul の条件を満たす)。
template <u32 P> void fold(const u32* a, int len, int n, u32 V, u32 Vq, const u32* vr, u32* out) {
 using M= Mont<P>;
 const int T= (len + n - 1) / n;
 for (int r= 0; r < n; ++r) {
  const int i= r + (T - 1) * n;
  out[r]= i < len ? a[i] : 0;
 }
 if (n % BLOCK == 0) {
  for (int t= T - 2; t >= 0; --t)
   for (int r0= 0; r0 < n; r0+= BLOCK) {
    const u32* row= a + t * n + r0;
    u32* x= out + r0;
    for (int r= 0; r < BLOCK; ++r) x[r]= M::shoup(x[r], V, Vq) + row[r];
   }
  for (int r0= 0; r0 < n; r0+= BLOCK)
   for (int r= 0; r < BLOCK; ++r) out[r0 + r]= M::mul(out[r0 + r], vr[r0 + r]);
 } else {
  for (int t= T - 2; t >= 0; --t)
   for (int r= 0; r < n; ++r) out[r]= M::shoup(out[r], V, Vq) + a[t * n + r];
  for (int r= 0; r < n; ++r) out[r]= M::mul(out[r], vr[r]);
 }
}
#if defined(NEO_POLY_ROOTS_PUSHED)
#pragma GCC pop_options
#undef NEO_POLY_ROOTS_PUSHED
#endif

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

// 8 つの coset v_i W (W は 1 の n 乗根、n は 2 以上の 2 冪) で、係数 c[0..len) (P 未満) の多項式を評価する。out[8 q + i] が v_i w^{rev(q)} での値 (2P 未満) になる。
// c_j = v^j Σ_t c[j + n t] V^t (V = v^n) の n 個を 8 つの coset ぶんレーンに並べると、8 レーンの核の変換が列ごとの長さ n の DFT になる (葉の 8 レーンが 8 本の列)。
// 和は剰余を取らずに 64 bit に貯める。積は P^2 未満なので、8 個までならそのまま、それより多ければ 16 個ずつ畳む。
// j は 4 つずつ進める。V^t の読み出しを 4 つで使い回し、v^j も 4 本の列に分けて進めるので、掛け算の待ちが重ならない。c の長さは n の倍数で、n は 4 以上。
template <class Kern, u32 P> void evaluate8(const std::vector<u32>& c, int n, const u32* v, u32* out, std::vector<u32>& pw) {
 using M= Mont<P>;
 using V= __m256i;
 const auto splat= [](u32 x) { return _mm256_set1_epi32(int(x)); };
 const V pv= splat(P), niv= splat(M::ni), rv= splat(M::r1), mask= _mm256_set1_epi64x(0xffffffff), zero= _mm256_setzero_si256();
 const auto redc= [&](V s) { return _mm256_add_epi64(s, _mm256_mul_epu32(_mm256_mul_epu32(s, niv), pv)); };
 const auto join= [&](V e, V o) { return _mm256_blend_epi32(_mm256_srli_epi64(redc(e), 32), redc(o), 0xAA); };
 const auto mul= [&](V a, V b) {  // a b / R の P 未満の値。a < 4P、b < P
  const V r= join(_mm256_mul_epu32(a, b), _mm256_mul_epu32(_mm256_srli_epi64(a, 32), _mm256_srli_epi64(b, 32)));
  return _mm256_min_epu32(r, _mm256_sub_epi32(r, pv));
 };
 const auto fold= [&](V s) { return _mm256_add_epi64(_mm256_mul_epu32(_mm256_srli_epi64(s, 32), rv), _mm256_and_si256(s, mask)); };
 alignas(32) u32 vm[8];
 for (int i= 0; i < 8; ++i) vm[i]= M::to(v[i]);
 const V x= _mm256_load_si256(reinterpret_cast<const V*>(vm));
 V big= x, y= splat(M::to(1)), f[4]= {y}, step= x;  // V、V^t、v^{j + b}、v^4 (どれも Montgomery の表現)
 for (int b= 1; b < 4; ++b) f[b]= mul(f[b - 1], x), step= mul(step, x);
 for (int m= 1; m < n; m*= 2) big= mul(big, big);
 const int T= int(c.size()) / n;
 pw.resize(16 * std::size_t(T));
 V* const p= reinterpret_cast<V*>(pw.data());  // V^t と、その奇数レーンを偶数レーンに寄せたものを交互に置く
 for (int t= 0; t < T; ++t) _mm256_storeu_si256(p + 2 * t, y), _mm256_storeu_si256(p + 2 * t + 1, _mm256_srli_epi64(y, 32)), y= mul(y, big);
 for (int j= 0; j < n; j+= 4) {
  V e[4]= {zero, zero, zero, zero}, o[4]= {zero, zero, zero, zero};
  for (int t0= 0; t0 < T; t0+= 16) {
   V se[4]= {zero, zero, zero, zero}, so[4]= {zero, zero, zero, zero};
   for (int t= t0, te= std::min(T, t0 + 16); t < te; ++t) {
    const V ye= _mm256_loadu_si256(p + 2 * t), yo= _mm256_loadu_si256(p + 2 * t + 1);
#pragma GCC unroll 4
    for (int b= 0; b < 4; ++b) {
     const V a= splat(c[j + b + n * t]);
     se[b]= _mm256_add_epi64(se[b], _mm256_mul_epu32(a, ye)), so[b]= _mm256_add_epi64(so[b], _mm256_mul_epu32(a, yo));
    }
   }
#pragma GCC unroll 4
   for (int b= 0; b < 4; ++b) {
    if (T > 8) se[b]= fold(_mm256_add_epi64(e[b], fold(se[b]))), so[b]= fold(_mm256_add_epi64(o[b], fold(so[b])));
    e[b]= se[b], o[b]= so[b];
   }
  }
#pragma GCC unroll 4
  for (int b= 0; b < 4; ++b) _mm256_storeu_si256(reinterpret_cast<V*>(out + 8 * (j + b)), mul(join(e[b], o[b]), f[b])), f[b]= mul(f[b], step);
 }
 Kern::forward(reinterpret_cast<ZMod<P>*>(out), 8 * n);
}

// evaluate8 の 2 本版。2 本の多項式 c0, c1 の評価を 1 つのループで回し、V^t の読み出しを共有する。j は 2 つずつ進める。
template <class Kern, u32 P> void evaluate8x2(const std::vector<u32>& c0, const std::vector<u32>& c1, int n, const u32* v, u32* out0, u32* out1, std::vector<u32>& pw) {
 using M= Mont<P>;
 using V= __m256i;
 const auto splat= [](u32 x) { return _mm256_set1_epi32(int(x)); };
 const V pv= splat(P), niv= splat(M::ni), rv= splat(M::r1), mask= _mm256_set1_epi64x(0xffffffff), zero= _mm256_setzero_si256();
 const auto redc= [&](V s) { return _mm256_add_epi64(s, _mm256_mul_epu32(_mm256_mul_epu32(s, niv), pv)); };
 const auto join= [&](V e, V o) { return _mm256_blend_epi32(_mm256_srli_epi64(redc(e), 32), redc(o), 0xAA); };
 const auto mul= [&](V a, V b) {  // a b / R の P 未満の値。a < 4P、b < P
  const V r= join(_mm256_mul_epu32(a, b), _mm256_mul_epu32(_mm256_srli_epi64(a, 32), _mm256_srli_epi64(b, 32)));
  return _mm256_min_epu32(r, _mm256_sub_epi32(r, pv));
 };
 const auto fold= [&](V s) { return _mm256_add_epi64(_mm256_mul_epu32(_mm256_srli_epi64(s, 32), rv), _mm256_and_si256(s, mask)); };
 alignas(32) u32 vm[8];
 for (int i= 0; i < 8; ++i) vm[i]= M::to(v[i]);
 const V x= _mm256_load_si256(reinterpret_cast<const V*>(vm));
 V big= x;
 for (int m= 1; m < n; m*= 2) big= mul(big, big);
 const int T= int(c0.size()) / n;
 pw.resize(16 * std::size_t(T));
 V* const p= reinterpret_cast<V*>(pw.data());  // V^t と、その奇数レーンを偶数レーンに寄せたものを交互に置く
 V y= splat(M::to(1));
 for (int t= 0; t < T; ++t) _mm256_storeu_si256(p + 2 * t, y), _mm256_storeu_si256(p + 2 * t + 1, _mm256_srli_epi64(y, 32)), y= mul(y, big);
 V fj0= splat(M::to(1)), fj1= x, step= mul(x, x);  // v^j, v^{j+1}, v^2
 for (int j= 0; j < n; j+= 2) {
  V e[4]= {zero, zero, zero, zero}, o[4]= {zero, zero, zero, zero};
  for (int t0= 0; t0 < T; t0+= 16) {
   V se[4]= {zero, zero, zero, zero}, so[4]= {zero, zero, zero, zero};
   for (int t= t0, te= std::min(T, t0 + 16); t < te; ++t) {
    const V ye= _mm256_loadu_si256(p + 2 * t), yo= _mm256_loadu_si256(p + 2 * t + 1);
    const V a0= splat(c0[j + n * t]), a1= splat(c0[j + 1 + n * t]), a2= splat(c1[j + n * t]), a3= splat(c1[j + 1 + n * t]);
    se[0]= _mm256_add_epi64(se[0], _mm256_mul_epu32(a0, ye)), so[0]= _mm256_add_epi64(so[0], _mm256_mul_epu32(a0, yo));
    se[1]= _mm256_add_epi64(se[1], _mm256_mul_epu32(a1, ye)), so[1]= _mm256_add_epi64(so[1], _mm256_mul_epu32(a1, yo));
    se[2]= _mm256_add_epi64(se[2], _mm256_mul_epu32(a2, ye)), so[2]= _mm256_add_epi64(so[2], _mm256_mul_epu32(a2, yo));
    se[3]= _mm256_add_epi64(se[3], _mm256_mul_epu32(a3, ye)), so[3]= _mm256_add_epi64(so[3], _mm256_mul_epu32(a3, yo));
   }
   if (T > 8)
    for (int i= 0; i < 4; ++i) se[i]= fold(_mm256_add_epi64(e[i], fold(se[i]))), so[i]= fold(_mm256_add_epi64(o[i], fold(so[i])));
   for (int i= 0; i < 4; ++i) e[i]= se[i], o[i]= so[i];
  }
  _mm256_storeu_si256(reinterpret_cast<V*>(out0 + 8 * j), mul(join(e[0], o[0]), fj0));
  _mm256_storeu_si256(reinterpret_cast<V*>(out0 + 8 * (j + 1)), mul(join(e[1], o[1]), fj1));
  _mm256_storeu_si256(reinterpret_cast<V*>(out1 + 8 * j), mul(join(e[2], o[2]), fj0));
  _mm256_storeu_si256(reinterpret_cast<V*>(out1 + 8 * (j + 1)), mul(join(e[3], o[3]), fj1));
  fj0= mul(fj0, step), fj1= mul(fj1, step);
 }
 Kern::forward(reinterpret_cast<ZMod<P>*>(out0), 8 * n), Kern::forward(reinterpret_cast<ZMod<P>*>(out1), 8 * n);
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
 static constexpr int CLIMB= 8;  // 1 回の climb でたどる段数の上限
 K shift_{};
 std::vector<K> roots_, num_, den_;  // 見つけた根と、根を num / den (を shift だけずらした値) で表すもの
 std::vector<u64> tracked_;         // climb する零点の指数 (まだ 2 で割り切れる形)
 std::vector<PointSet<K>> stage_pts_;  // 核の dft の点 (長さ 2^s)
 std::vector<std::vector<int>> perm_;  // perm_[s][q] は、核の dft の出力で w^{rev(q)} の点が来る位置 (s = log2 n)
 std::vector<u32> pw_;               // evaluate8 の作業の配列
 std::vector<u32> vr_, fo_;          // coset の v^r (Montgomery 表現) と、畳み込んだ値
 std::vector<u32> ca_, cx_, cb_, va_, vx_, vb_;  // 評価する多項式の係数と、8 つの coset での値
 u32 vn_= 0, vq_= 0;                 // coset の v^n と、その Shoup の商
 u32 root_m_[30]= {};                // root_^(2^i) の Montgomery 表現 (8 レーンでの base のべき)

 // 調べる段の A_j、x A_j'、B_j の係数。段 0 では A_0 = g だけ。長さは、その段で評価する点の数 n の倍数に、0 で延ばしておく (evaluate8 が使う)。
 struct Level {
  std::vector<u32> a, x, b;
 };
 // g と g' に Graeffe 変換を k 段かけ、stops の段の係数を残す。1 段は (A, B) -> (A(x) A(-x), (A(x) B(-x) + B(x) A(-x)) / 2) の偶数次で、x^2 を x に替える。
 // B_0 = g' から始めると、g の根 r と z = r^{2^j} で A_j(z) = 0、r = z A_j'(z) / B_j(z) になる。
 // 長さ l の変換から、核の graeffe で長さ l / 2 の変換を作る。次の段の長さ l の変換は、前半がそれと同じなので、後ろ半分だけを作る (ntt_double.hpp)。
 std::vector<Level> run_graeffe(const poly& g, const std::vector<int>& stops) {
  using G= NttGraeffe<Kern>;
  int l= 128;
  while (l < 2 * d_ + 2) l*= 2;
  std::vector<K> mem(3 * std::size_t(l));
  K *a= mem.data(), *b= a + l, *na= b + l, *nb= na + l / 2;
  std::copy(g.begin(), g.end(), a);
  for (int i= 1; i <= d_; ++i) b[i - 1]= g[i] * K(u32(i));
  std::vector<Level> res(stops.size());
  const auto save= [&](int j, const K* p, const K* q) {
   for (std::size_t t= 0; t < stops.size(); ++t)
    if (stops[t] == j) {
     Level& v= res[t];
     v.a.resize(d_ + 1);
     for (int i= 0; i <= d_; ++i) v.a[i]= p[i].val();
     if (j == 0) continue;
     v.x.resize(d_ + 1), v.b.resize(d_);
     for (int i= 0; i <= d_; ++i) v.x[i]= (p[i] * K(u32(i))).val();
     for (int i= 0; i < d_; ++i) v.b[i]= q[i].val();
    }
  };
  save(0, a, b), Kern::forward(a, l, l / 2), Kern::forward(b, l, l / 2);
  for (int j= 1; j <= k_; ++j) {
   G::template graeffe<0>(nb, a, b, l), G::template graeffe<0>(na, a, a, l);
   if (j < k_) NttDouble<Kern>::doubling(a, na, l / 2), NttDouble<Kern>::doubling(b, nb, l / 2);
   else Kern::inverse(na, l / 2), Kern::inverse(nb, l / 2);
   save(j, na, nb);
  }
  return res;
 }
 // coset v W (W は 1 の n 乗根の全体) を選ぶ。
 void twist(K v, int n) {
  using M= Mont<P>;
  const u32 m= M::to(v.val());
  vr_.resize(n), fo_.resize(n);
  vr_[0]= M::to(1);
  for (int r= 1; r < n; ++r) {
   const u32 x= M::mul(vr_[r - 1], m);
   vr_[r]= x >= P ? x - P : x;
  }
  vn_= pow_mod(v, n).val(), vq_= M::quot(vn_);
 }
 // 8 つの coset v[0..8) で、係数 c の多項式の値を out[8 q + i] (v_i w^{rev(q)} での値、w は 1 の原始 n 乗根) に置く。
 // 核が 8 レーンの変換を持てば (AVX2 の核) evaluate8 で、そうでなければ 1 つずつ fold と dft で求め、点の並びを合わせる。
 void evaluate(const std::vector<u32>& c, int n, const K* v, std::vector<u32>& out) {
  out.resize(8 * std::size_t(n));
  if constexpr (Kern::LANES == 8)
   if (n >= 4 && (P - 1) % (8u * unsigned(n)) == 0) {
    u32 w[8];
    for (int i= 0; i < 8; ++i) w[i]= v[i].val();
    return evaluate8<Kern, P>(c, n, w, out.data(), pw_);
   }
  const int s= __builtin_ctz(unsigned(n));
  if (int(perm_.size()) <= s) perm_.resize(s + 1);
  std::vector<int>& perm= perm_[s];
  if (perm.empty()) {
   const PointSet<K>& ps= stage_points(n);
   std::vector<int> at(n);
   for (int q= 0; q < n; ++q) at[ps.sigma[q]]= q;
   perm.resize(n);
   for (int q= 0; q < n; ++q) perm[q]= at[reverse(q, s)];
  }
  std::vector<K> t(n);
  for (int i= 0; i < 8; ++i) {
   twist(v[i], n), fold<P>(c.data(), int(c.size()), n, vn_, vq_, vr_.data(), fo_.data());
   for (int r= 0; r < n; ++r) t[r]= K::raw(fo_[r]);
   Kern::template dft<P>(t.data(), n);
   for (int q= 0; q < n; ++q) out[8 * q + i]= t[perm[q]].val();
  }
 }
 void base_powers(const u64* base, int cnt, K* v) const {
  if constexpr (Kern::LANES == 8) {
   using V= __m256i;
   alignas(32) u32 e_[8]= {};
   for (int i= 0; i < cnt; ++i) e_[i]= u32(base[i]);
   const V e= _mm256_load_si256(reinterpret_cast<const V*>(e_));
   const V pv= _mm256_set1_epi32(int(P)), niv= _mm256_set1_epi32(int(Mont<P>::ni)), one= _mm256_set1_epi32(1);
   const auto mul= [&](V a, V b) {
    const V s= _mm256_add_epi64(_mm256_mul_epu32(a, b), _mm256_mul_epu32(_mm256_mul_epu32(_mm256_mul_epu32(a, b), niv), pv));
    const V t= _mm256_add_epi64(_mm256_mul_epu32(_mm256_srli_epi64(a, 32), _mm256_srli_epi64(b, 32)),
                                _mm256_mul_epu32(_mm256_mul_epu32(_mm256_mul_epu32(_mm256_srli_epi64(a, 32), _mm256_srli_epi64(b, 32)), niv), pv));
    const V r= _mm256_blend_epi32(_mm256_srli_epi64(s, 32), t, 0xAA);
    return _mm256_min_epu32(r, _mm256_sub_epi32(r, pv));
   };
   V r= _mm256_set1_epi32(int(Mont<P>::to(1))), ee= e;
   for (int i= 0; i < 30; ++i) {
    const V bit= _mm256_cmpeq_epi32(_mm256_and_si256(ee, one), one);
    r= _mm256_blendv_epi8(r, mul(r, _mm256_set1_epi32(int(root_m_[i]))), bit);
    ee= _mm256_srli_epi32(ee, 1);
   }
   alignas(32) u32 out[8];
   _mm256_store_si256(reinterpret_cast<V*>(out), mul(r, one));
   for (int i= 0; i < cnt; ++i) v[i]= K::raw(out[i]);
   for (int i= cnt; i < 8; ++i) v[i]= K(1);
  } else {
   for (int i= 0; i < 8; ++i) v[i]= i < cnt ? pow_mod(root_, base[i]) : K(1);
  }
 }
 // 2 本の多項式 c0, c1 を同じ v の 8 つの coset で評価する (AVX2 のときは 1 つのループで回す)。
 void evaluate2(const std::vector<u32>& c0, const std::vector<u32>& c1, int n, const K* v, std::vector<u32>& out0, std::vector<u32>& out1) {
  out0.resize(8 * std::size_t(n)), out1.resize(8 * std::size_t(n));
  if constexpr (Kern::LANES == 8)
   if (n >= 4 && (P - 1) % (8u * unsigned(n)) == 0) {
    u32 w[8];
    for (int i= 0; i < 8; ++i) w[i]= v[i].val();
    return evaluate8x2<Kern, P>(c0, c1, n, w, out0.data(), out1.data(), pw_);
   }
  evaluate(c0, n, v, out0);
  evaluate(c1, n, v, out1);
 }
 static u32 reverse(u32 q, int s) {
  u32 r= 0;
  for (int i= 0; i < s; ++i) r= r << 1 | (q >> i & 1);
  return r;
 }
 static bool zero(u32 x) { return x % P == 0; }
 static K value(u32 x) { return K::raw(x % P); }

 void init() {
  u32 q= P - 1;
  m_= __builtin_ctz(q), odd_= q >> m_;
  root_= ntt_internal::primitive_root<P>();
  using M= Mont<P>;
  u32 rm= M::to(root_.val());
  for (int i= 0; i < 30; ++i) {
   root_m_[i]= rm >= P ? rm - P : rm;
   rm= M::mul(rm, rm);
  }
 }

 // 部分群の指数を決める。|H| = odd * 2^l >= 4 (d + 1) を満たす最小の l と、2^l >= (d + 1) / 8 ほどになる l (bit_width(d) - 3) の大きい方。
 // 根 1 つあたりの H の点を増やすと、根どうしが同じ点に落ちる (climb でたどる) ことが減る。後者は Library Checker の最速の提出 (409630) の選び方。
 void choose_levels() {
  l_= 0;
  while (l_ < m_ && (u64(odd_) << l_) < 4ull * u64(d_ + 1)) ++l_;
  l_= std::min(std::max(l_, 29 - __builtin_clz(unsigned(d_))), m_);
  if (l_ > 20) l_= 20;
  k_= m_ - l_;
 }

 // 指数 base[0..cnt) の点の 2^s 乗根を、段 j で調べる (s = log2 n)。指数 e の点は g^e で、step は w (1 の原始 n 乗根) の指数。
 // 零点が 1 つだけなら重根の像なので、B を評価せずに次の段へ送る。2 つ以上なら、B で単根を選り分ける。段 0 では零点がそのまま根。
 // first は H の上の最初の評価で、零点が 1 つでも B で調べる。
 void search(const Level& lv, bool top, int n, const u64* base, int cnt, u64 step, bool first, std::vector<u64>& next) {
  const int s= __builtin_ctz(unsigned(n));
  K v[8];
  base_powers(base, cnt, v);
  evaluate(lv.a, n, v, va_);
  int need= 0;
  std::vector<int> zs[8];
  if constexpr (Kern::LANES == 8) {
   const __m256i z= _mm256_setzero_si256(), vp= _mm256_set1_epi32(int(P)), vp2= _mm256_set1_epi32(int(P) * 2);
   const unsigned valid= (1u << cnt) - 1;
   for (int q= 0; q < n; ++q) {
    const __m256i w= _mm256_loadu_si256(reinterpret_cast<const __m256i*>(va_.data() + 8 * q));
    const __m256i eq= _mm256_or_si256(_mm256_or_si256(_mm256_cmpeq_epi32(w, z), _mm256_cmpeq_epi32(w, vp)), _mm256_cmpeq_epi32(w, vp2));
    unsigned m= unsigned(_mm256_movemask_ps(_mm256_castsi256_ps(eq))) & valid;
    for (; m; m&= m - 1) zs[__builtin_ctz(m)].push_back(q);
   }
  } else {
   for (int i= 0; i < cnt; ++i)
    for (int q= 0; q < n; ++q)
     if (zero(va_[8 * q + i])) zs[i].push_back(q);
  }
  for (int i= 0; i < cnt; ++i) need+= top && (zs[i].size() >= 2 || (first && !zs[i].empty()));
  if (need) evaluate2(lv.x, lv.b, n, v, vx_, vb_);
  const K w= pow_mod(root_, step);
  for (int i= 0; i < cnt; ++i) {
   if (zs[i].empty()) continue;  // F_p に根が無い (共役な根だけ) か、起きない
   if (top && zs[i].size() == 1 && !first) {
    next.push_back(base[i] + step * reverse(zs[i][0], s));
    continue;
   }
   for (int q: zs[i]) {
    const u32 e= reverse(q, s);
    if (!top) roots_.push_back(v[i] * pow_mod(w, e) + shift_);
    else if (!zero(vb_[8 * q + i])) num_.push_back(value(vx_[8 * q + i])), den_.push_back(value(vb_[8 * q + i]));
    else next.push_back(base[i] + step * e);
   }
  }
 }
 // H の点 (u^c w^e、u = g^{2^m} の位数は odd、c < odd) で A_k の零点を拾う。
 void evaluate_level(const Level& lv) {
  u64 base[8];
  for (u32 c0= 0; c0 < odd_; c0+= 8) {
   const int cnt= int(std::min<u32>(8, odd_ - c0));
   for (int i= 0; i < cnt; ++i) base[i]= (u64(1) << m_) * (c0 + i);
   search(lv, true, 1 << l_, base, cnt, u64(odd_) << k_, true, tracked_);
  }
 }

 const PointSet<K>& stage_points(int n) {
  for (auto& ps: stage_pts_)
   if (ps.n == n) return ps;
  const K w= pow_mod(root_, (u64(P) - 1) / u64(n));
  stage_pts_.push_back(make_points<Kern>(w, n));
  return stage_pts_.back();
 }

 // tracked_ の点を、段 cur から段 j (n = 2^(cur-j) の coset) へたどる。
 void climb(const Level& lv, int cur, int j) {
  std::vector<u64> next;
  for (std::size_t g= 0; g < tracked_.size(); g+= 8) {
   const int cnt= int(std::min<std::size_t>(8, tracked_.size() - g));
   u64 base[8];
   for (int i= 0; i < cnt; ++i) base[i]= tracked_[g + i] >> (cur - j);  // 2^(cur-j) 乗で元の点になる代表
   search(lv, j > 0, 1 << (cur - j), base, cnt, u64(odd_) << (m_ - cur + j), false, next);
  }
  tracked_.swap(next);
 }

 // monic、deg d_ >= 2、g(0) != 0 の g (f を shift_ だけずらしたもの) の根を roots_ に足す。
 void solve(const poly& g) {
  choose_levels();
  // たどる段は、k から 0 まで、長い方から CLIMB 段以下ずつ (409630 と同じ分け方)。
  const int stages= (k_ + CLIMB - 1) / CLIMB;
  std::vector<int> stops{k_};
  for (int s= 1; s <= stages; ++s) stops.push_back(stops.back() - (stops.back() + stages - s) / (stages - s + 1));
  std::vector<Level> lv= run_graeffe(g, stops);
  for (std::size_t s= 0; s < lv.size(); ++s) {
   const std::size_t n= std::size_t(1) << (s ? stops[s - 1] - stops[s] : l_);
   const std::size_t len= (std::size_t(d_) + n) / n * n;
   for (std::vector<u32>* c : {&lv[s].a, &lv[s].x, &lv[s].b}) c->resize(len);
  }
  evaluate_level(lv[0]);
  for (int s= 1; s <= stages && !tracked_.empty(); ++s) climb(lv[s], stops[s - 1], stops[s]);
  // 単根から戻す num / den の逆元は、まとめて 1 回で求める。
  const std::size_t c= num_.size();
  if (!c) return;
  std::vector<K> pre(c + 1, K(1));
  for (std::size_t i= 0; i < c; ++i) pre[i + 1]= pre[i] * den_[i];
  K inv= pre[c].inv();
  for (std::size_t i= c; i--;) roots_.push_back(num_[i] * pre[i] * inv + shift_), inv*= den_[i];
 }
};


// tangent Graeffe の道。f は monic、次数 >= 2、f(0) != 0。根を roots に足す。
// x + t でずらした f の根を求め、t 自体が根なら取り除いてやり直す。
template <class Kern, class Z> void graeffe_roots(std::vector<Z>& f, std::vector<Z>& roots) {
 using namespace poly_roots_graeffe_internal;
 using poly_roots_graeffe_internal::u32;  // 利用者が先に書いた同じ名前の別名と、あいまいにしない
 GraeffeSolver<Kern, Z> solver;
 solver.init();
 // 決まった種の乱択。
 splitmix64_internal::SplitMix64 rng(0x2545F4914F6CDD1Dull);
 const u32 P= Z::mod();
 while (true) {
  const u32 t= u32(rng.next() % (P - 1)) + 1;
  std::vector<Z> g= taylor_shift<convolve_internal::Auto>(f, Z(t));
  if (!(g[0] == Z())) {
   solver.d_= int(g.size()) - 1, solver.shift_= Z(t);
   solver.roots_.clear(), solver.num_.clear(), solver.den_.clear(), solver.tracked_.clear(), solver.stage_pts_.clear();
   solver.solve(g);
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
 using polyroots_internal::u32, polyroots_internal::u64;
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
 split<Z>(polyroots_internal::gcd<Z>(g, add_scalar<Z>(h, -Z(1))), roots, rng);
 split<Z>(polyroots_internal::gcd<Z>(g, add_scalar<Z>(h, Z(1))), roots, rng);
 return roots;
}
