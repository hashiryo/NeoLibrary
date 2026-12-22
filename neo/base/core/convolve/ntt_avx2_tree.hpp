#pragma once
// 木のための変換 (ntt_tree.hpp) の AVX2 の実装。Impl は核の中身で、長さは 8 語のベクトルの数で受ける。
#include <algorithm>
#include <type_traits>
#include <utility>
#include "neo/base/core/convolve/ntt_avx2_tools.hpp"

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("O3,unroll-loops")
#endif

namespace ntt_tree_internal {
// f(0), ..., f(n - 1) を、添字を翻訳時の定数にして並べる。
// GCC は、ループを展開しても、ベクトルの配列をメモリに置いたままにすることがある。レジスタに載せたい配列は、どこからもこの添字で触る。
template <int n, class F> [[gnu::always_inline]] inline void repeat(const F& f) {
 [&]<int... i>(std::integer_sequence<int, i...>) __attribute__((always_inline)) { (f(std::integral_constant<int, i>()), ...); }(std::make_integer_sequence<int, n>());
}
}  // namespace ntt_tree_internal

template <class Impl> struct NttTreeAvx2 {
 using V= neo_ntt_avx2_internal::V;
 using u32= unsigned;
 // 長さ 2 nv ベクトルの逆変換の、いちばん上の基数 4 の段のうち、後ろ半分に関わる所だけ。d の前半と後半の nv / 2 ベクトルずつは、下の段の逆変換を済ませておく。
 template <unsigned P> static void lower_stage(u32* d, int nv) {
  using namespace neo_ntt_avx2_internal;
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
 template <unsigned P> static void scale_sub(u32* dst, const u32* src, u32 c, const u32* sub, int nv) {
  using namespace neo_ntt_avx2_internal;
  const factor f= splat<P>(c);
  for (int i= 0; i < 8 * nv; i+= 8) vstore<P>(dst + i, vlow<P>(vdiff<P>(vscale<P>(vload<P>(src + i), f), vload<P>(sub + i))));
 }
 // dst = a b / nv。add なら足す。積は Montgomery で落とすので、R を掛けて戻す。
 template <unsigned P, bool add> static void lane_mul(u32* dst, const u32* a, const u32* b, int nv) {
  using namespace neo_ntt_avx2_internal;
  const factor c= splat<P>(product_scale<P>(nv));
  for (int i= 0; i < 8 * nv; i+= 8) {
   V r= vscale<P>(vmul<P>(vload<P>(a + i), vcanon<P>(vload<P>(b + i))), c);
   if constexpr (add) r= vlow<P>(vplus<P>(vload<P>(dst + i), r));
   vstore<P>(dst + i, r);
  }
 }
 // 係数どうしの積の lo 次から hi - 1 次を、学校式で求める。n と m は lane_max 以下。
 // 出力 4 個ずつを、偶数レーンと奇数レーンに分けた 64 bit の 8 本に貯める。8 項ごとに 2^32 の位を畳めば溢れない。
 static constexpr int lane_max= 64;
 template <unsigned P> static void lane_range(const u32* a, int n, const u32* b, int m, int lo, int hi, u32* out) {
  using namespace neo_ntt_avx2_internal;
  using ntt_tree_internal::repeat;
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
     repeat<8>([&](auto j) __attribute__((always_inline)) { s[j]= _mm256_add_epi64(s[j], _mm256_mul_epu32(j % 2 ? v : u, p[j])), keep_order(s[j]); });
    }
    if (i <= last) repeat<8>([&](auto j) __attribute__((always_inline)) { s[j]= _mm256_add_epi64(_mm256_mul_epu32(_mm256_srli_epi64(s[j], 32), rv), _mm256_blend_epi32(s[j], zero, 0xAA)); });
   }
   const int left= hi - k;
   repeat<4>([&](auto j) __attribute__((always_inline)) {
    if (j >= left) return;
    const auto drop= [&](V z) { return _mm256_add_epi64(z, _mm256_mul_epu32(_mm256_mul_epu32(z, niv), pv)); };
    vstore<P>(out + 8 * (k - lo + j), vscale<P>(_mm256_blend_epi32(_mm256_srli_epi64(drop(s[2 * j]), 32), drop(s[2 * j + 1]), 0xAA), c));
   });
  }
 }
};

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif
