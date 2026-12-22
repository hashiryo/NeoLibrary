#pragma once
// 倍精度の複素 FFT で畳み込みを求める核 (Fft)。
// 考え方の出どころ: yosupo judge の最速提出 (https://judge.yosupo.jp/submission/338813, 337130) と、その元になった
// cp-algorithms-aux (https://github.com/cp-algorithms/cp-algorithms-aux)。コードは写さず、次の 5 つの話だけを取り入れた:
//   - 入力を乱数の等比数列 r^{i+1} でひねり、最悪の入力でも桁が乱数のように散る (r は固定の種から作り、法と互いに素)
//   - 値を符号つきの桁に分け、実数列を複素半分に詰める (x^N - i の剰余環の積で、実数の側は x^{2N} + 1 の積)
//   - 変換を 4 係数のかたまりで止め、点ごとの積を x^4 - w の剰余環で行う (並べ替えが要らない)
//   - 基数 4 の段を葉の順 (深さ優先) に回し、ひねりを共有する
//   - 同じ長さの変換をいくつも同時に回す (2 本ずつ、u64 では桁の本数だけ)
// 口は convolve_range(a, n, b, m, lo, hi, out)。K は ZMod (1 <= M < 2^30、偶奇も素数かどうかも問わない。ZMod<0> の
// 実行時の法も) と unsigned long long (法 2^64)。結果の長さ n + m - 1 は 2^21 まで受け、それを超えると assert で止まる。
// ZMod は実数の長さ R <= 2^20 を 1 本の変換で受ける (15 bit ほどの符号つきの桁 2 つ)。R > 2^20 は入力を半分に割る
// Karatsuba で R <= 2^20 の積 3 つに直す (x^{2k} - 1 を x^k ± 1 に割る形は、偶数の法で 2 で割れないので使わない)。
// unsigned long long は R <= 2^17 を 16 bit の符号つきの桁 4 つで、R > 2^17 を 13 bit の桁 5 つで受ける。
// 桁の本数と長さの上限は、md/base/core/convolve/fft.md の誤差の測定で 0.125 以下に収まる範囲から決めた。
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/naive.hpp"
#include "neo/base/core/nt/inv64.hpp"
#include "neo/base/core/nt/inv_gcd.hpp"
#include "neo/base/core/util/mmap_alloc.hpp"
#include "neo/base/core/util/simd.hpp"
#include "neo/base/core/util/splitmix64.hpp"

// GCC の -O2 は段の内側の組み方が甘いので、O3 と unroll-loops をこのヘッダの中だけに掛ける。
// 浮動小数の結合則は崩さない (Ofast は使わない)。clang はこの pragma を知らない。
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("O3,unroll-loops")
#define NEO_FFT_GCC_OPTS_PUSHED 1
#endif

namespace fft_internal {
using u32= unsigned;
using u64= unsigned long long;
using i64= long long;
using vd= __m256d;

constexpr int MAX_BITS= 20;          // 複素数 2^20 個 (実数 2^21 個) まで
constexpr int MAX_LEN= 1 << 21;      // 結果の長さの上限
constexpr int MOD_SINGLE= 1 << 20;   // ZMod を 1 本の変換で受ける実数の長さ
constexpr int U64_SINGLE= 1 << 17;   // u64 を 16 bit の桁 4 つで受ける実数の長さ
constexpr int NAIVE_MIN= 200;        // 短い側がこれより短く、かつ積の項が NAIVE_TERMS 以下なら素朴な積
constexpr long long NAIVE_TERMS= 1 << 22;

struct cf { double re, im; };
struct cv { vd re, im; };

[[gnu::always_inline]] inline cf cmul_c(cf a, cf b) { return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re}; }
[[gnu::always_inline]] inline cf cconj(cf a) { return {a.re, -a.im}; }

[[gnu::always_inline]] inline vd vzero() { return _mm256_setzero_pd(); }
[[gnu::always_inline]] inline cv cadd(cv a, cv b) { return {_mm256_add_pd(a.re, b.re), _mm256_add_pd(a.im, b.im)}; }
[[gnu::always_inline]] inline cv csub(cv a, cv b) { return {_mm256_sub_pd(a.re, b.re), _mm256_sub_pd(a.im, b.im)}; }
[[gnu::always_inline]] inline cv csplat(cf s) { return {_mm256_set1_pd(s.re), _mm256_set1_pd(s.im)}; }
// (a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re)。FMA を 2 本使う。
[[gnu::always_inline]] inline cv cmul(cv a, cv b) {
 return {_mm256_fmsub_pd(a.re, b.re, _mm256_mul_pd(a.im, b.im)), _mm256_fmadd_pd(a.re, b.im, _mm256_mul_pd(a.im, b.re))};
}
[[gnu::always_inline]] inline cv cmuls(cv a, cf s) { return cmul(a, csplat(s)); }
[[gnu::always_inline]] inline cv cmuli(cv a) { return {_mm256_sub_pd(vzero(), a.im), a.re}; }
[[gnu::always_inline]] inline vd vrot1(vd a) {
 return _mm256_castsi256_pd(_mm256_permute4x64_epi64(_mm256_castpd_si256(a), 0x93));
}
[[gnu::always_inline]] inline cv crot1(cv a) { return {vrot1(a.re), vrot1(a.im)}; }
template <int I> [[gnu::always_inline]] inline vd vbcast(vd a) {
 return _mm256_castsi256_pd(_mm256_permute4x64_epi64(_mm256_castpd_si256(a), 0x55 * I));
}
template <int I> [[gnu::always_inline]] inline cv cbcast(cv a) { return {vbcast<I>(a.re), vbcast<I>(a.im)}; }

// exp(2πi e / 2^bits)。2 <= bits <= 20、0 <= e < 2^bits。細かい角度 (< 2π/1024) はテイラー展開で求め、
// 表は 2^20 分の 1024*1024 ごとの 1024 個だけ持つ (2^20 分の指数 k = 1024 a + b として ω = ROOT[a] * exp(i 2πb/2^20))。
constexpr int ROOT_N= 1024;
struct RootTable {
 cf w[ROOT_N];
};
inline RootTable make_root_table() {
 RootTable t{};
 for (int i= 0; i < ROOT_N; ++i) {
  const double a= 2.0 * std::numbers::pi * i / ROOT_N;
  t.w[i]= {std::cos(a), std::sin(a)};
 }
 return t;
}
inline const RootTable ROOT_TABLE= make_root_table();

[[gnu::always_inline]] inline cf root_pow(int bits, u32 e) {
 const u32 k= e << (MAX_BITS - bits);
 const cf t= ROOT_TABLE.w[k >> 10];
 const double x= double(k & 1023u) * (2.0 * std::numbers::pi / double(1 << MAX_BITS));
 const double x2= x * x;
 const double cr= 1.0 + x2 * (-0.5 + x2 * (1.0 / 24.0));
 const double ci= x * (1.0 + x2 * (-1.0 / 6.0 + x2 * (1.0 / 120.0)));
 return {t.re * cr - t.im * ci, t.re * ci + t.im * cr};
}

// 同じ長さの変換 NB 本を同時に回す。x[n] は L 個のかたまり (1 かたまり 4 個の複素数) の配列で、off から幅 L を使う。
// bits = log2(4 L_top)。e は根 ω_{2^bits}^e。出力 x[n][off+s] は Σ_b x[n][off+b] ω^b を x^4 - w_s で割ったあまりで、
// w_s = ω^{e_s} (e_s は葉の添字の桁を逆にしたもの)。段は基数 4 (log2 L が奇数のとき先頭に基数 2) で、
// 葉の順 (深さ優先) に回すので、大きな添字でもキャッシュに残った部分を続けて触る。
template <int NB>
void fwd_rec_b(cv* const* x, int off, int L, int bits, u32 e) {
 if (L == 1) return;
 const int p= __builtin_ctz(unsigned(L));
 const u32 mask= (u32(1) << bits) - 1;
 const u32 step= u32(1) << (bits - p);  // ω_L の ω_N の指数
 if (p & 1) {
  const int m= L >> 1;
  const cf v= root_pow(bits, u32((u64(e) * m) & mask));
  for (int n= 0; n < NB; ++n) {
   cv* q= x[n] + off;
   for (int j= 0; j < m; ++j) {
    const cv A= q[j];
    const cv B= cmuls(q[j + m], v);
    q[j]= cadd(A, B);
    q[j + m]= csub(A, B);
   }
  }
  fwd_rec_b<NB>(x, off, m, bits, e);
  fwd_rec_b<NB>(x, off + m, m, bits, (e + step) & mask);
 } else {
  const int m= L >> 2;
  const cf v1= root_pow(bits, u32((u64(e) * m) & mask));
  const cf v2= cmul_c(v1, v1);
  const cf v3= cmul_c(v2, v1);
  for (int n= 0; n < NB; ++n) {
   cv* q= x[n] + off;
   for (int j= 0; j < m; ++j) {
    const cv A= q[j];
    const cv B= cmuls(q[j + m], v1);
    const cv C= cmuls(q[j + 2 * m], v2);
    const cv D= cmuls(q[j + 3 * m], v3);
    const cv AC= cadd(A, C), BD= cadd(B, D);
    const cv Am= csub(A, C), Bm= csub(B, D);
    q[j]= cadd(AC, BD);
    q[j + m]= cadd(Am, cmuli(Bm));
    q[j + 2 * m]= csub(AC, BD);
    q[j + 3 * m]= csub(Am, cmuli(Bm));
   }
  }
  fwd_rec_b<NB>(x, off, m, bits, e);
  fwd_rec_b<NB>(x, off + m, m, bits, (e + step) & mask);
  fwd_rec_b<NB>(x, off + 2 * m, m, bits, (e + 2 * step) & mask);
  fwd_rec_b<NB>(x, off + 3 * m, m, bits, (e + 3 * step) & mask);
 }
}

// 逆の変換 (正規化はしない)。結果は先頭の L 倍になるので、戻すときに 1/L を掛ける。
template <int NB>
void inv_rec_b(cv* const* x, int off, int L, int bits, u32 e) {
 if (L == 1) return;
 const int p= __builtin_ctz(unsigned(L));
 const u32 mask= (u32(1) << bits) - 1;
 const u32 step= u32(1) << (bits - p);
 if (p & 1) {
  const int m= L >> 1;
  inv_rec_b<NB>(x, off, m, bits, e);
  inv_rec_b<NB>(x, off + m, m, bits, (e + step) & mask);
  const cf iv= cconj(root_pow(bits, u32((u64(e) * m) & mask)));
  for (int n= 0; n < NB; ++n) {
   cv* q= x[n] + off;
   for (int j= 0; j < m; ++j) {
    const cv q0= q[j], q1= q[j + m];
    q[j]= cadd(q0, q1);
    q[j + m]= cmuls(csub(q0, q1), iv);
   }
  }
 } else {
  const int m= L >> 2;
  inv_rec_b<NB>(x, off, m, bits, e);
  inv_rec_b<NB>(x, off + m, m, bits, (e + step) & mask);
  inv_rec_b<NB>(x, off + 2 * m, m, bits, (e + 2 * step) & mask);
  inv_rec_b<NB>(x, off + 3 * m, m, bits, (e + 3 * step) & mask);
  const cf v1= root_pow(bits, u32((u64(e) * m) & mask));
  const cf v2= cmul_c(v1, v1);
  const cf v3= cmul_c(v2, v1);
  const cf iv1= cconj(v1), iv2= cconj(v2), iv3= cconj(v3);
  for (int n= 0; n < NB; ++n) {
   cv* q= x[n] + off;
   for (int j= 0; j < m; ++j) {
    const cv q0= q[j], q1= q[j + m], q2= q[j + 2 * m], q3= q[j + 3 * m];
    const cv s02= cadd(q0, q2), d02= csub(q0, q2);
    const cv s13= cadd(q1, q3), d13= csub(q1, q3);
    const cv id13= cmuli(d13);
    q[j]= cadd(s02, s13);
    q[j + 2 * m]= cmuls(csub(s02, s13), iv2);
    q[j + m]= cmuls(csub(d02, id13), iv1);
    q[j + 3 * m]= cmuls(cadd(d02, id13), iv3);
   }
  }
 }
}

// (a * b) mod (x^4 - w)。4 レーンが多項式の係数 (x^0..x^3)。w はレーン 0 に当て、ほかのレーンは 1 を掛ける
// (rot1 でレーン 0 に来たものだけ w を掛ける)。
[[gnu::always_inline]] inline cv ring_mul(cv a, cv b, cf w) {
 const cv wm= {_mm256_setr_pd(w.re, 1.0, 1.0, 1.0), _mm256_setr_pd(w.im, 0.0, 0.0, 0.0)};
 cv res= cmul(cbcast<0>(a), b);
 cv cur= cmul(crot1(b), wm);
 res= cadd(res, cmul(cbcast<1>(a), cur));
 cur= cmul(crot1(cur), wm);
 res= cadd(res, cmul(cbcast<2>(a), cur));
 cur= cmul(crot1(cur), wm);
 res= cadd(res, cmul(cbcast<3>(a), cur));
 return res;
}

// 葉 (スロット) を順に訪ね、(スロットの添字, その根の指数) を返す。fwd_rec_b と同じ順序。
template <class F> void for_each_slot(int L, int bits, u32 e, int off, F& f) {
 if (L == 1) {
  f(off, e);
  return;
 }
 const int p= __builtin_ctz(unsigned(L));
 const u32 mask= (u32(1) << bits) - 1;
 const u32 step= u32(1) << (bits - p);
 if (p & 1) {
  const int m= L >> 1;
  for_each_slot(m, bits, e, off, f);
  for_each_slot(m, bits, (e + step) & mask, off + m, f);
 } else {
  const int m= L >> 2;
  for_each_slot(m, bits, e, off, f);
  for_each_slot(m, bits, (e + step) & mask, off + m, f);
  for_each_slot(m, bits, (e + 2 * step) & mask, off + 2 * m, f);
  for_each_slot(m, bits, (e + 3 * step) & mask, off + 3 * m, f);
 }
}

// 作業の配列は 1 MB 以上なら 2 MB 境界の mmap に置いて huge page を頼む (alloc_internal::MmapAlloc)。
using Work= std::vector<cv, alloc_internal::MmapAllocNoInit<cv, std::size_t(1) << 20>>;

inline void make_work(Work& w, int nblocks) { w.resize(std::size_t(nblocks)); }
[[gnu::always_inline]] inline cv load4(const double* r, const double* i) {
 return {_mm256_loadu_pd(r), _mm256_loadu_pd(i)};
}
inline void store4(double* r, double* i, cv v) {
 _mm256_storeu_pd(r, v.re), _mm256_storeu_pd(i, v.im);
}
[[gnu::always_inline]] inline __m256i load4_u32u64(const u32* p) {
 return _mm256_cvtepu32_epi64(_mm_loadu_si128(reinterpret_cast<const __m128i*>(p)));
}
// 64 bit レーン (値は 32 bit の符号つき) を 4 つの double にする。
[[gnu::always_inline]] inline vd u32low_to_pd4(__m256i v) {
 const __m256i idx= _mm256_setr_epi32(0, 2, 4, 6, 0, 0, 0, 0);
 return _mm256_cvtepi32_pd(_mm256_castsi256_si128(_mm256_permutevar8x32_epi32(v, idx)));
}
// 64 bit レーンどうしの積の下位 64 bit (レーンごとに c は違ってよい)。
[[gnu::always_inline]] inline __m256i mul64_lo(__m256i x, __m256i c) {
 const __m256i lo= _mm256_mul_epu32(x, c);
 const __m256i mid= _mm256_add_epi64(_mm256_mul_epu32(x, _mm256_srli_epi64(c, 32)),
                                     _mm256_mul_epu32(_mm256_srli_epi64(x, 32), c));
 return _mm256_add_epi64(lo, _mm256_slli_epi64(mid, 32));
}
inline int ceil_pow2(int need) {
 int r= 8;
 while (r < need) r<<= 1;
 return r;
}

// 法 M の畳み込み 1 本。R <= 2^20 を前提とする (呼ぶ側が確かめる)。
template <class K> void single_mod(const K* a, int n, const K* b, int m, int lo, int hi, K* out, int R, bool same) {
 using Z= K;
 const u32 M= Z::mod();
 if (M == 1) {
  for (int k= lo; k < hi; ++k) out[k - lo]= K();
  return;
 }
 static_assert(std::is_standard_layout_v<K> && sizeof(K) == 4);
 const int N= R >> 1, bits= __builtin_ctz(unsigned(N)), L= N >> 2;
 splitmix64_internal::SplitMix64 rng(0x243f6a8885a308d3ull ^ (u64(M) * 0x9e3779b97f4a7c15ull));
 u32 r= 1;
 for (;;) {
  r= u32(rng.next() % M);
  if (r != 0 && inv_gcd(r, M).first == 1) break;
 }
 const u32 ir= inv_mod(r, M);
 const u32 split= u32(std::sqrt(double(M))) + 1;
 const u32 splitspl= u32(u64(split) * split % M);
 const u32 half= M >> 1;
 auto mpow= [&](u32 base, int e) {
  u64 t= 1, bx= base;
  for (; e; e>>= 1, bx= bx * bx % M)
   if (e & 1) t= t * bx % M;
  return u32(t);
 };
 const u32 rN= mpow(r, N), irN= mpow(ir, N);
 const u32 ir2= u32(u64(ir) * ir % M), ir4= u32(u64(ir2) * ir2 % M);

 Work xlo, xhi, ylo, yhi;
 make_work(xlo, L), make_work(xhi, L), make_work(ylo, L);
 if (!same) make_work(yhi, L);

 // 入力を r^{i+1} でひねり、符号つきの桁 (lo, hi) に分けて (lo[j], lo[N+j]) を複素に詰める。
 auto pack= [&](const K* src, int len, Work& wlo, Work& whi) {
  if (M & 1) {
   // 奇数の法は Montgomery (R = 2^32) で 4 レーンずつ回す。
   u32 invm= 1;
   for (int i= 0; i < 5; ++i) invm*= 2 - M * invm;  // M^{-1} mod 2^32
   const u32 imod= u32(0 - invm);
   const __m256i Mv= _mm256_set1_epi64x(i64(M)), Imv= _mm256_set1_epi64x(i64(imod));
   const __m256i mask32= _mm256_set1_epi64x(0xffffffffll), neg1= _mm256_set1_epi64x(-1);
   auto mmul= [&](__m256i x, __m256i y) {
    __m256i pr= _mm256_mul_epu32(x, y);
    const __m256i mm= _mm256_and_si256(_mm256_mul_epu32(pr, Imv), mask32);
    pr= _mm256_add_epi64(pr, _mm256_mul_epu32(mm, Mv));
    const __m256i t= _mm256_srli_epi64(pr, 32);
    const __m256i t2= _mm256_sub_epi64(t, Mv);
    return _mm256_blendv_epi8(t, t2, _mm256_cmpgt_epi64(t2, neg1));
   };
   const u32 Rmod= mpow(2, 32), r4= mpow(r, 4);
   const u32 r4R= u32(u64(r4) * Rmod % M), rNR= u32(u64(rN) * Rmod % M);
   // P のレーン t は r^{4b+1+t} * R (Montgomery の掛け算をそのまま使える形)。PN は r^{N+4b+1+t} * R。
   const u32 p1= u32(u64(r) * Rmod % M), p2= u32(u64(p1) * r % M), p3= u32(u64(p2) * r % M),
             p4= u32(u64(p3) * r % M);
   __m256i P= _mm256_set_epi64x(i64(p4), i64(p3), i64(p2), i64(p1));
   const __m256i r4Rv= _mm256_set1_epi64x(i64(r4R));
   __m256i PN= mmul(P, _mm256_set1_epi64x(i64(rNR)));
   const vd half_dv= _mm256_set1_pd(double(half)), Mdv= _mm256_set1_pd(double(M));
   const vd sp_dv= _mm256_set1_pd(double(split)), invsp_dv= _mm256_set1_pd(1.0 / double(split));
   const vd magic= _mm256_set1_pd(3.0 * double(1ll << 51));
   const u32* rawp= reinterpret_cast<const u32*>(src);
   auto norm= [&](__m256i x) {
    const __m256i t= _mm256_sub_epi64(x, Mv);
    return _mm256_blendv_epi8(x, t, _mm256_cmpgt_epi64(t, neg1));
   };
   auto split_pair= [&](__m256i x, vd& lo_d, vd& hi_d) {
    vd xd= u32low_to_pd4(x);
    const vd m= _mm256_cmp_pd(xd, half_dv, _CMP_GE_OQ);
    xd= _mm256_sub_pd(xd, _mm256_and_pd(m, Mdv));
    const vd q= _mm256_sub_pd(_mm256_add_pd(_mm256_mul_pd(xd, invsp_dv), magic), magic);
    hi_d= q;
    lo_d= _mm256_fnmadd_pd(q, sp_dv, xd);
   };
   const __m256i zero= _mm256_setzero_si256();
   for (int blk= 0; blk < L; ++blk) {
    const bool f_none= 4 * blk >= len, s_none= N + 4 * blk >= len;
    if (f_none && s_none) {
     for (int b2= blk; b2 < L; ++b2) wlo[b2]= {vzero(), vzero()}, whi[b2]= {vzero(), vzero()};
     break;
    }
    u32 tmp[4];
    __m256i x1;
    if (4 * blk + 4 <= len) x1= load4_u32u64(rawp + 4 * blk);
    else if (f_none) x1= zero;
    else {
     for (int t= 0; t < 4; ++t) tmp[t]= 4 * blk + t < len ? src[4 * blk + t].val() : 0;
     x1= load4_u32u64(tmp);
    }
    __m256i x2;
    if (N + 4 * blk + 4 <= len) x2= load4_u32u64(rawp + N + 4 * blk);
    else if (s_none) x2= zero;
    else {
     for (int t= 0; t < 4; ++t) tmp[t]= N + 4 * blk + t < len ? src[N + 4 * blk + t].val() : 0;
     x2= load4_u32u64(tmp);
    }
    x1= mmul(norm(x1), P);
    x2= mmul(norm(x2), PN);
    vd lor, lii, hir, hii;
    split_pair(x1, lor, hir);
    split_pair(x2, lii, hii);
    wlo[blk]= {lor, lii};
    whi[blk]= {hir, hii};
    P= mmul(P, r4Rv);
    PN= mmul(PN, r4Rv);
   }
   return;
  }
  u32 cur= r, cur1= u32(u64(r) * rN % M);  // r^{j+1}, r^{N+j+1}
  for (int blk= 0; blk < L; ++blk) {
   double lor[4], lii[4], hir[4], hii[4];
   for (int t= 0; t < 4; ++t) {
    const int j= blk * 4 + t;
    auto one= [&](int idx, u32& c) {
     double lv= 0.0, hv= 0.0;
     if (idx < len) {
      const u32 v= u32(u64(src[idx].val()) * c % M);
      const i64 s= v >= half ? i64(v) - i64(M) : i64(v);
      const double q= std::nearbyint(double(s) / double(split));
      lv= double(s) - q * double(split), hv= q;
     }
     c= u32(u64(c) * r % M);
     return std::pair<double, double>{lv, hv};
    };
    const auto [l0, h0]= one(j, cur);
    const auto [l1, h1]= one(N + j, cur1);
    lor[t]= l0, lii[t]= l1, hir[t]= h0, hii[t]= h1;
   }
   wlo[blk]= load4(lor, lii);
   whi[blk]= load4(hir, hii);
  }
 };
 pack(a, n, xlo, xhi);
 if (!same) pack(b, m, ylo, yhi);

 if (same) {
  cv* fx[2]= {xlo.data(), xhi.data()};
  fwd_rec_b<2>(fx, 0, L, bits, 1);
 } else {
  cv* fx[4]= {xlo.data(), xhi.data(), ylo.data(), yhi.data()};
  fwd_rec_b<4>(fx, 0, L, bits, 1);
 }

 if (same) {
  // xlo <- lo*lo、xhi <- hi*hi、ylo <- 2 lo hi。
  auto dot_slot= [&](int s, u32 e) {
   const cf w= root_pow(bits, e);
   const cv A= xlo[s], B= xhi[s];
   xlo[s]= ring_mul(A, A, w);
   xhi[s]= ring_mul(B, B, w);
   const cv t= ring_mul(A, B, w);
   ylo[s]= cadd(t, t);
  };
  for_each_slot(L, bits, 1, 0, dot_slot);
 } else {
  // xlo <- lo_a*lo_b、xhi <- hi_a*hi_b、ylo <- lo_a*hi_b + hi_a*lo_b。
  // 掛け算は Karatsuba の 3 本 ((A+C)(B+D) - AC - BD)。
  auto dot_slot= [&](int s, u32 e) {
   const cf w= root_pow(bits, e);
   const cv A= xlo[s], B= xhi[s], C= ylo[s], D= yhi[s];
   const cv ac= ring_mul(A, C, w), bd= ring_mul(B, D, w);
   const cv mix= ring_mul(cadd(A, B), cadd(C, D), w);
   xlo[s]= ac;
   xhi[s]= bd;
   ylo[s]= csub(csub(mix, ac), bd);
  };
  for_each_slot(L, bits, 1, 0, dot_slot);
 }

 {
  cv* fx[3]= {xlo.data(), xhi.data(), ylo.data()};
  inv_rec_b<3>(fx, 0, L, bits, 1);
 }

 // 戻す。逆変換の結果は L 倍されているので、丸める前に 1/L を掛ける。整数 A0, A1, A2 から
 // Ai = A0 + A1*split + A2*(split^2 mod M) を作り、ifactor^{k+2} を掛けて法 M に戻す。
 const double invL= 1.0 / double(L);
 u32 cur= ir2, curN= u32(u64(cur) * irN % M);  // ir^{4*blk+2}, ir^{N+4*blk+2}
 for (int blk= 0; blk < L; ++blk) {
  const int k0= blk * 4;
  if ((k0 + 3 >= lo && k0 < hi) || (k0 + N + 3 >= lo && k0 + N < hi)) {
   alignas(32) double ar[4], ai[4], cr[4], ci[4], br[4], bi[4];
   store4(ar, ai, xlo[blk]), store4(br, bi, xhi[blk]), store4(cr, ci, ylo[blk]);
   auto emit= [&](int k, double va, double vc, double vb, u32 mul) {
    if (k < lo || k >= hi) return;
    const i64 A0= std::llround(va * invL), A1= std::llround(vc * invL), A2= std::llround(vb * invL);
    const i64 Ai= i64(u64(A0) + u64(A1) * u64(split) + u64(A2) * u64(splitspl));
    out[k - lo]= Z::raw((Z(i64(Ai)) * Z::raw(mul)).val());
   };
   u32 lm= cur;
   for (int t= 0; t < 4; ++t) emit(k0 + t, ar[t], cr[t], br[t], lm), lm= u32(u64(lm) * ir % M);
   lm= curN;
   for (int t= 0; t < 4; ++t) emit(k0 + N + t, ai[t], ci[t], bi[t], lm), lm= u32(u64(lm) * ir % M);
  }
  cur= u32(u64(cur) * ir4 % M), curN= u32(u64(curN) * ir4 % M);
 }
}

template <class K> void convolve_dispatch(const K* a, int n, const K* b, int m, int lo, int hi, K* out);

// 入力を半分に割る Karatsuba。R > 2^20 (2^21) のとき使う。a = a0 + x^h a1、b = b0 + x^h b1 として
// ab = a0 b0 + x^h ((a0+a1)(b0+b1) - a0b0 - a1b1) + x^{2h} a1 b1。
template <class K> void split_mod(const K* a, int n, const K* b, int m, int lo, int hi, K* out, int R) {
 const int h= std::max(1, R >> 2);
 const int n0= std::min(n, h), n1= std::max(0, n - h);
 const int m0= std::min(m, h), m1= std::max(0, m - h);
 auto run= [&](const K* x, int nx, const K* y, int ny) {
  std::vector<K> res(std::size_t(nx + ny - 1));
  convolve_dispatch<K>(x, nx, y, ny, 0, nx + ny - 1, res.data());
  return res;
 };
 std::vector<K> p0= run(a, n0, b, m0);
 std::vector<K> p2;
 if (n1 > 0 && m1 > 0) p2= run(a + h, n1, b + h, m1);
 const int ns= std::max(n0, n1), ms= std::max(m0, m1);
 std::vector<K> sa= std::vector<K>(std::size_t(ns)), sb= std::vector<K>(std::size_t(ms));
 std::copy(a, a + n0, sa.begin());
 for (int i= 0; i < n1; ++i) sa[i]+= a[h + i];
 std::copy(b, b + m0, sb.begin());
 for (int i= 0; i < m1; ++i) sb[i]+= b[h + i];
 std::vector<K> ps= run(sa.data(), ns, sb.data(), ms);
 for (int k= lo; k < hi; ++k) {
  K v= K();
  if (k < int(p0.size())) v+= p0[k];
  if (k >= 2 * h && k - 2 * h < int(p2.size())) v+= p2[k - 2 * h];
  if (k >= h) {
   const int j= k - h;
   if (j < int(ps.size())) v+= ps[j];
   if (j < int(p0.size())) v-= p0[j];
   if (j < int(p2.size())) v-= p2[j];
  }
  out[k - lo]= v;
 }
}

// 2^64 の畳み込み 1 本。ND 桁 (WB bit ずつ、符号つき) に分ける。ND*WB >= 64 なら 64 bit のすべての値を表せる。
// R <= 2^17 は (4, 16) を、R > 2^17 は (5, 13) を使う。
template <int ND, int WB>
void single_u64(const u64* a, int n, const u64* b, int m, int lo, int hi, u64* out, int R, bool same) {
 static_assert(ND * WB >= 64);
 const int N= R >> 1, bits= __builtin_ctz(unsigned(N)), L= N >> 2;
 constexpr u64 LOWMASK= (u64(1) << WB) - 1;
 constexpr u64 NEGB= u64(1) << WB;
 constexpr u64 SIGNB= u64(1) << (WB - 1);
 splitmix64_internal::SplitMix64 rng(0x13198a2e03707344ull);
 const u64 r= rng.next() | 1ull;
 const u64 ir= inv64_internal::inv64(r);
 u64 rN= 1, irN= 1;
 {
  u64 bx= r, bi= ir;
  for (int e= N; e; e>>= 1, bx*= bx, bi*= bi)
   if (e & 1) rN*= bx, irN*= bi;
 }
 const u64 ir2= ir * ir, ir4= ir2 * ir2;

 Work x[ND], y[ND];
 for (int z= 0; z < ND; ++z) make_work(x[z], L);
 if (!same)
  for (int z= 0; z < ND; ++z) make_work(y[z], L);

 // 入力を r^{i+1} でひねり、符号つきの WB bit の桁 ND 個に分けて詰める。
 auto pack= [&](const u64* src, int len, Work* dst) {
  const __m256i maskv= _mm256_set1_epi64x(i64(LOWMASK));
  const __m256i signv= _mm256_set1_epi64x(i64(SIGNB));
  const __m256i onev= _mm256_set1_epi64x(1);
  const __m256i r4v= _mm256_set1_epi64x(i64(r * r * r * r));  // r^4
  __m256i P= _mm256_set_epi64x(i64(r * r * r * r), i64(r * r * r), i64(r * r), i64(r));  // r^{4b+1+t}
  __m256i PN= mul64_lo(P, _mm256_set1_epi64x(i64(rN)));
  const __m256i zero= _mm256_setzero_si256();
  for (int blk= 0; blk < L; ++blk) {
   const bool f_none= 4 * blk >= len, s_none= N + 4 * blk >= len;
   if (f_none && s_none) {
    for (int b2= blk; b2 < L; ++b2)
     for (int z= 0; z < ND; ++z) dst[z][b2]= {vzero(), vzero()};
    break;
   }
   if (4 * blk + 4 <= len && (N + 4 * blk + 4 <= len || s_none)) {
    __m256i v1= mul64_lo(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + 4 * blk)), P);
    __m256i v2= s_none ? zero : mul64_lo(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + N + 4 * blk)), PN);
    for (int z= 0; z < ND; ++z) {
     const __m256i l1= _mm256_and_si256(v1, maskv);
     const vd d1= u32low_to_pd4(_mm256_sub_epi64(_mm256_xor_si256(l1, signv), signv));
     v1= _mm256_add_epi64(_mm256_srli_epi64(v1, WB),
                          _mm256_and_si256(_mm256_srli_epi64(v1, WB - 1), onev));
     const __m256i l2= _mm256_and_si256(v2, maskv);
     const vd d2= u32low_to_pd4(_mm256_sub_epi64(_mm256_xor_si256(l2, signv), signv));
     v2= _mm256_add_epi64(_mm256_srli_epi64(v2, WB),
                          _mm256_and_si256(_mm256_srli_epi64(v2, WB - 1), onev));
     dst[z][blk]= {d1, d2};
    }
    P= mul64_lo(P, r4v);
    PN= mul64_lo(PN, r4v);
   } else {
    // 端のかたまりは 1 個ずつ計算する (P と PN を展開してそのまま使う)。
    alignas(32) u64 pw1[4], pw2[4];
    _mm256_store_si256(reinterpret_cast<__m256i*>(pw1), P);
    _mm256_store_si256(reinterpret_cast<__m256i*>(pw2), PN);
    double dr[4][ND], di[4][ND];
    for (int t= 0; t < 4; ++t) {
     const int j= blk * 4 + t;
     auto one= [&](int idx, u64 c, double* d) {
      u64 v= idx < len ? src[idx] * c : 0;
      for (int z= 0; z < ND; ++z) {
       const u64 low= v & LOWMASK;
       const i64 dz= low >= SIGNB ? i64(low) - i64(NEGB) : i64(low);
       v= (v >> WB) + u64(dz < 0);
       d[z]= double(dz);
      }
     };
     one(j, pw1[t], dr[t]);
     one(N + j, pw2[t], di[t]);
    }
    for (int z= 0; z < ND; ++z) {
     double tr[4], ti[4];
     for (int t= 0; t < 4; ++t) tr[t]= dr[t][z], ti[t]= di[t][z];
     dst[z][blk]= load4(tr, ti);
    }
    P= mul64_lo(P, r4v);
    PN= mul64_lo(PN, r4v);
   }
  }
 };
 pack(a, n, x);
 if (!same) pack(b, m, y);

 if (same) {
  cv* fx[ND];
  for (int z= 0; z < ND; ++z) fx[z]= x[z].data();
  fwd_rec_b<ND>(fx, 0, L, bits, 1);
 } else {
  cv* fx[2 * ND];
  for (int z= 0; z < ND; ++z) fx[z]= x[z].data(), fx[ND + z]= y[z].data();
  fwd_rec_b<2 * ND>(fx, 0, L, bits, 1);
 }

 // 点ごとの積。2^64 の下の ND 桁だけを残す (C_z = Σ_{i+j=z} a_i b_j、z < ND)。
 if (same) {
  auto dot_slot= [&](int s, u32 e) {
   const cf w= root_pow(bits, e);
   cv C[ND];
   for (int z= 0; z < ND; ++z) {
    cv acc= {vzero(), vzero()};
    for (int i= 0; i <= z; ++i) {
     const int j= z - i;
     if (i > j) continue;
     const cv p= ring_mul(x[i][s], x[j][s], w);
     acc= cadd(acc, i == j ? p : cadd(p, p));
    }
    C[z]= acc;
   }
   for (int z= 0; z < ND; ++z) x[z][s]= C[z];
  };
  for_each_slot(L, bits, 1, 0, dot_slot);
 } else {
  auto dot_slot= [&](int s, u32 e) {
   const cf w= root_pow(bits, e);
   cv C[ND];
   for (int z= 0; z < ND; ++z) {
    cv acc= {vzero(), vzero()};
    for (int i= 0; i <= z; ++i) acc= cadd(acc, ring_mul(x[i][s], y[z - i][s], w));
    C[z]= acc;
   }
   for (int z= 0; z < ND; ++z) x[z][s]= C[z];
  };
  for_each_slot(L, bits, 1, 0, dot_slot);
 }

 {
  cv* fx[ND];
  for (int z= 0; z < ND; ++z) fx[z]= x[z].data();
  inv_rec_b<ND>(fx, 0, L, bits, 1);
 }

 // 戻す。逆変換の結果は L 倍されているので、丸める前に 1/L を掛ける。
 const double invL= 1.0 / double(L);
 u64 cur= ir2, curN= cur * irN;  // ir^{4*blk+2}, ir^{N+4*blk+2}
 for (int blk= 0; blk < L; ++blk) {
  const int k0= blk * 4;
  if ((k0 + 3 >= lo && k0 < hi) || (k0 + N + 3 >= lo && k0 + N < hi)) {
   alignas(32) double dr[ND][4], di[ND][4];
   for (int z= 0; z < ND; ++z) store4(dr[z], di[z], x[z][blk]);
   auto emit= [&](int k, double (*d)[4], int t, u64 mul) {
    if (k < lo || k >= hi) return;
    u64 v= 0;
    for (int z= 0; z < ND; ++z) v+= u64(i64(std::llround(d[z][t] * invL))) << (WB * z);
    out[k - lo]= v * mul;
   };
   u64 lm= cur;
   for (int t= 0; t < 4; ++t) emit(k0 + t, dr, t, lm), lm*= ir;
   lm= curN;
   for (int t= 0; t < 4; ++t) emit(k0 + N + t, di, t, lm), lm*= ir;
  }
  cur*= ir4, curN*= ir4;
 }
}

// 中身の入口。短いほう (NAIVE_MIN と NAIVE_TERMS) は Naive。長いほうは、ZMod が 1 本の変換か Karatsuba、
// u64 が長さで桁の本数を選んだ 1 本の変換。
template <class K> void convolve_dispatch(const K* a, int n, const K* b, int m, int lo, int hi, K* out) {
 if (lo >= hi) return;
 if (std::min(n, m) < NAIVE_MIN && (long long)n * m <= NAIVE_TERMS) {
  Naive::convolve_range(a, n, b, m, lo, hi, out);
  return;
 }
 assert(n + m - 1 <= MAX_LEN);
 // 必要なのは [lo, hi) と、x^{2N} + 1 で折り返して [lo, hi) に入らない範囲だけ。折り返した項が
 // lo より下にしか来なければ、変換の実数の長さは max(hi, n + m - 1 - lo) 以上で足りる。
 const int need= std::max(hi, n + m - 1 - lo);
 const int R= ceil_pow2(need);
 const bool same= a == b && n == m;
 if constexpr (is_zmod_v<K>) {
  if (R <= MOD_SINGLE) single_mod<K>(a, n, b, m, lo, hi, out, R, same);
  else split_mod<K>(a, n, b, m, lo, hi, out, R);
 } else {
  static_assert(std::is_same_v<K, unsigned long long>, "Fft の係数は ZMod か unsigned long long");
  if (R <= U64_SINGLE) single_u64<4, 16>(a, n, b, m, lo, hi, out, R, same);
  else single_u64<5, 13>(a, n, b, m, lo, hi, out, R, same);
 }
}
}  // namespace fft_internal

struct Fft {
 // out[k - lo] = Σ_{i+j=k} a[i] b[j] (lo <= k < hi)。n >= 1、m >= 1、0 <= lo < hi <= n + m - 1。
 // out は a、b と重ならないこと。a と b が同じ配列 (a == b かつ n == m) のこともある。
 template <class K> static void convolve_range(const K* a, int n, const K* b, int m, int lo, int hi, K* out) {
  fft_internal::convolve_dispatch<K>(a, n, b, m, lo, hi, out);
 }
};

#ifdef NEO_FFT_GCC_OPTS_PUSHED
#pragma GCC pop_options
#undef NEO_FFT_GCC_OPTS_PUSHED
#endif
