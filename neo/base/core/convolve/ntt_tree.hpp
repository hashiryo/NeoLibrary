#pragma once
// 積の結果をまた掛けていく計算 (部分積の木など) のために、単独の NTT の核 (ntt_common.hpp の Kernel) に足す関数。核の変換を外から使うので、どちらの核でも同じ口になる。
//   doubling (ntt_double.hpp) は長さ l の積の結果から長さ 2 l の変換を作り、halving はその転置で、長さ 2 l の積の結果から、上半分の係数の変換を作る。
//   mul と range の W: 核の LANES (AVX2 なら 8) 本の多項式を並べて (i 次の係数を LANES 個続けて) 置いた列は、核のどの変換でも LANES 本を同時に変換できる。長さ l は、係数の数の LANES 倍で渡す。
//   積だけは並べ方で変わるので、並べたときは W を LANES に、ふつうの列なら 1 にする。
#include <algorithm>
#include <cassert>
#include "neo/base/core/convolve/ntt_avx2_tools.hpp"
#include "neo/base/core/convolve/ntt_common.hpp"
#include "neo/base/core/convolve/ntt_double.hpp"

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("O3,unroll-loops")
#endif

namespace ntt_tree_internal {
using namespace neo_ntt_avx2_internal;
// 以下、AVX2 の核の実装。Impl は核の中身で、長さは 8 語のベクトルの数で受ける。
// 長さ 2 nv ベクトルの逆変換の、いちばん上の基数 4 の段のうち、後ろ半分に関わる所だけ。d の前半と後半の nv / 2 ベクトルずつは、下の段の逆変換を済ませておく。
template <class Impl, unsigned P> void lower_stage(u32* d, int nv) {
 const int h= nv >> 1;
 const u32* t= h > 1 ? Impl::template stage_table<P>(2 * nv, true) : nullptr;
 const factor im= splat<P>(Impl::template unity_root<P>(4, true));
#pragma GCC unroll 2
 for (int j= 0; j < h; ++j) {
  const auto twist= [&](V x, int k) { return h > 1 ? vscale<P>(x, splat<P>(t[(k - 1) * h + j], t[(k + 2) * h + j])) : vlow<P>(x); };
  u32 *p= d + 8 * j, *q= p + 8 * h;
  const V a= twist(vload<P>(p), 2), b= twist(vload<P>(q), 3);
  vstore<P>(p, vlow<P>(vplus<P>(a, b))), vstore<P>(q, vscale<P>(vdiff<P>(a, b), im));
 }
}
// dst = src c - sub。
template <unsigned P> void scale_sub(u32* dst, const u32* src, u32 c, const u32* sub, int nv) {
 const factor f= splat<P>(c);
 for (int i= 0; i < 8 * nv; i+= 8) vstore<P>(dst + i, vlow<P>(vdiff<P>(vscale<P>(vload<P>(src + i), f), vload<P>(sub + i))));
}
// dst = a b / nv。add なら足す。積は Montgomery で落とすので、R を掛けて戻す。
template <unsigned P, bool add> void lane_mul(u32* dst, const u32* a, const u32* b, int nv) {
 const factor c= splat<P>(u32(u64(mc<P>::r) * inv_n_scalar<P>(nv) % P));
 for (int i= 0; i < 8 * nv; i+= 8) {
  V r= vscale<P>(vmul<P>(vload<P>(a + i), vcanon<P>(vload<P>(b + i))), c);
  if constexpr (add) r= vlow<P>(vplus<P>(vload<P>(dst + i), r));
  vstore<P>(dst + i, r);
 }
}
// 係数どうしの積の lo 次から hi - 1 次を、学校式で求める。n と m は lane_max 以下。
// 出力 4 個ずつを、偶数レーンと奇数レーンに分けた 64 bit の 8 本に貯める。8 項ごとに 2^32 の位を畳めば溢れない。
constexpr int lane_max= 64;
template <unsigned P> void lane_range(const u32* a, int n, const u32* b, int m, int lo, int hi, u32* out) {
 V x[2 * lane_max], y[2 * lane_max + 12];  // 奇数レーンは、前もって偶数レーンに寄せておく
 const V zero= _mm256_setzero_si256(), pv= vsplat<P>(P), niv= vsplat<P>(mc<P>::ni), rv= vsplat<P>(mc<P>::r);
 const factor c= splat<P>(mc<P>::r);
 for (int i= 0; i < n; ++i) x[2 * i]= vcanon<P>(vload<P>(a + 8 * i)), x[2 * i + 1]= _mm256_srli_epi64(x[2 * i], 32);
 for (int i= 0; i < 6; ++i) y[i]= y[2 * m + 6 + i]= zero;  // 前後の 0 で、4 個の出力の端の添字を調べずに済ませる
 for (int i= 0; i < m; ++i) y[2 * i + 6]= vcanon<P>(vload<P>(b + 8 * i)), y[2 * i + 7]= _mm256_srli_epi64(y[2 * i + 6], 32);
 for (int k= lo; k < hi; k+= 4) {
  V s[8]= {zero, zero, zero, zero, zero, zero, zero, zero};
  const int last= std::min(n - 1, k + 3);
  for (int i= std::max(0, k - m + 1); i <= last;) {
   for (const int e= std::min(last + 1, i + 8); i < e; ++i) {
    const V *p= y + 6 + 2 * (k - i), u= x[2 * i], v= x[2 * i + 1];
#pragma GCC unroll 4
    for (int j= 0; j < 4; ++j) s[2 * j]= _mm256_add_epi64(s[2 * j], _mm256_mul_epu32(u, p[2 * j])), s[2 * j + 1]= _mm256_add_epi64(s[2 * j + 1], _mm256_mul_epu32(v, p[2 * j + 1]));
   }
   if (i <= last)
#pragma GCC unroll 8
    for (V& z : s) z= _mm256_add_epi64(_mm256_mul_epu32(_mm256_srli_epi64(z, 32), rv), _mm256_blend_epi32(z, zero, 0xAA));
  }
#pragma GCC unroll 8
  for (V& z : s) z= _mm256_add_epi64(z, _mm256_mul_epu32(_mm256_mul_epu32(z, niv), pv));
  for (int j= 0; j < std::min(4, hi - k); ++j) vstore<P>(out + 8 * (k - lo + j), vscale<P>(_mm256_blend_epi32(_mm256_srli_epi64(s[2 * j], 32), s[2 * j + 1], 0xAA), c));
 }
}
}  // namespace ntt_tree_internal

template <class Kern> struct NttTree: NttDouble<Kern> {
 using Impl= typename Kern::impl;
 static constexpr int LANES= Kern::LANES;
 // dst = a b。add なら dst += a b。dst は a や b と同じでもよい。
 template <int W= 1, bool add= false, unsigned P> static void mul(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l) {
  static_assert(W == 1 || W == LANES);
  if constexpr (W == 1) Kern::template mul<add>(dst, a, b, l);
  else ntt_tree_internal::lane_mul<P, add>(Impl::words(dst), Impl::words(a), Impl::words(b), l / 8);
 }
 // 係数どうしの積の lo 次から hi - 1 次 (0 <= lo < hi <= n + m - 1)。W が 1 なら Kern::convolve_range と同じ。
 // LANES なら LANES 本それぞれの積で、学校式なので短い多項式に使う。a は n 項、b は m 項で、どちらも 64 項以下。out は a や b と重ならないこと。
 template <int W, unsigned P> static void range(const ZMod<P>* a, int n, const ZMod<P>* b, int m, int lo, int hi, ZMod<P>* out) {
  static_assert(W == 1 || W == LANES);
  if constexpr (W == 1) Kern::convolve_range(a, n, b, m, lo, hi, out);
  else assert(n <= 64 && m <= 64), ntt_tree_internal::lane_range<P>(Impl::words(a), n, Impl::words(b), m, lo, hi, Impl::words(out));
 }
 // doubling の転置。長さ 2 l の積の結果 c の、l 次から 2 l - 1 次の係数を 0 次から詰めた多項式の、長さ l の変換を作って out[0..l) に置く。c は壊れる。out は c と同じでもよい。
 template <unsigned P> static void halving(ZMod<P>* out, ZMod<P>* c, int l) {
  assert(l >= 16 && (l & (l - 1)) == 0 && (P - 1) % unsigned(2 * l) == 0);
  const int h= l / 2;
  ZMod<P>* d= c + l;
  Impl::template walk<true>(d, h, 0), Impl::template walk<true>(d + h, h, 0);
  if constexpr (LANES == 8) ntt_tree_internal::lower_stage<Impl, P>(Impl::words(d), l / 8);
  else {
   const ZMod<P>* t= Impl::template twiddles<P>(h, true);
   static const auto im= Impl::template unity_root<P>(4, true).fixed();
   for (int j= 0; j < h; ++j) {
    const ZMod<P> u= d[j] * t[j], v= d[j + h] * t[2 * h + j];
    d[j]= u + v, d[j + h]= (u - v) * im;
   }
  }
  Kern::forward(d, l);
  if constexpr (LANES == 8) ntt_tree_internal::scale_sub<P>(Impl::words(out), Impl::words(c), unsigned(l / 8), Impl::words(d), l / 8);
  else {
   const auto s= ZMod<P>(l).fixed();
   for (int i= 0; i < l; ++i) out[i]= c[i] * s - d[i];
  }
 }
};

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif
