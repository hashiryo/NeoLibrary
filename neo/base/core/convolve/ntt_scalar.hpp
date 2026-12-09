#pragma once
// 単独の NTT の核 (スカラー、基数 4)。ベクトルを使わないので、どの処理系でも同じソースがそのまま通る。
// AVX2 の核 (ntt_simd.hpp) より遅いが、閉包が小さく、Codeforces の 64 KB に収めたい提出で使う。
// このヘッダを include すると、その翻訳単位の既定の核 (convolve や fps の Conv) が NttScalar になる。
// 1 つの翻訳単位に include する核は 1 本だけ (2 本目は ntt_common.hpp の印の検査でエラーになる)。
#include "neo/base/core/convolve/ntt_common.hpp"
#if NEO_NTT_KERNEL != NEO_NTT_KERNEL_NONE && NEO_NTT_KERNEL != NEO_NTT_KERNEL_SCALAR
#error "NTT の核は 1 つの翻訳単位に 1 本だけ include してください"
#endif
#undef NEO_NTT_KERNEL
#define NEO_NTT_KERNEL NEO_NTT_KERNEL_SCALAR
#include "neo/base/core/convolve/ntt_scalar_impl.hpp"

struct NttScalar {
 // 変換した値の型。核が transform の口を持つかを、使う側 (relaxed など) が判定するのに使う。
 template <class K> using Transform= ntt_internal::NttTransform<K>;
 // out[k - lo] = Σ_{i+j=k} a[i] b[j] (lo <= k < hi)。n >= 1、m >= 1、0 <= lo < hi <= n + m - 1。
 template <class K> static void convolve_range(const K* a, int n, const K* b, int m, int lo, int hi, K* out) {
  if constexpr (ntt_internal::static_ntt_mod<K>::value) {
   constexpr unsigned P= ntt_internal::static_ntt_mod<K>::mod;
   // 巡回の長さは L >= max(hi, n + m - 1 - lo) でよい (折り返した項が [lo, hi) に入らない)。
   const int need= std::max(hi, n + m - 1 - lo);
   int l= 1;
   while (l < need) l<<= 1;
   if (std::min(n, m) >= 60 && (P - 1) % unsigned(l) == 0) {
    ntt_internal::conv_kernel<P>(a, n, b, m, lo, hi, out);
    return;
   }
  }
  Naive::convolve_range(a, n, b, m, lo, hi, out);
 }

 template <unsigned P> requires ntt_internal::ntt_friendly<P> static void dft(ZMod<P>* a, int n) { ntt_internal::dft_impl<P>(a, n); }
 template <unsigned P> requires ntt_internal::ntt_friendly<P> static void idft(ZMod<P>* a, int n) { ntt_internal::idft_impl<P>(a, n); }
 template <unsigned P> requires ntt_internal::ntt_friendly<P> static void dft_doubling(ZMod<P>* a, int n) { ntt_internal::dft_doubling_impl<P>(a, n); }
 template <unsigned P> requires ntt_internal::ntt_friendly<P> static void even_dft(ZMod<P>* a, int n) { ntt_internal::even_dft_impl<P>(a, n); }
 template <unsigned P> requires ntt_internal::ntt_friendly<P> static void odd_dft(ZMod<P>* a, int n) { ntt_internal::odd_dft_impl<P>(a, n); }

 // 長さ l の変換を t に作る。a[0..n) を 0 で l まで埋めて変換する。1 <= n <= l、l は 2 の冪で 128 <= l <= 2^20、
 // l は P - 1 を割ること。t の作業の配列は、足りなければ伸ばして使い回す (同じ長さなら確保しない)。
 template <unsigned P> requires ntt_internal::ntt_friendly<P> static void forward(const ZMod<P>* a, int n, int l, ntt_internal::NttTransform<ZMod<P>>& t) { ntt_internal::forward_impl<P>(a, n, l, t); }
 // dst = a * b。評価点ごとの積で、dst は a や b と同じものでもよい。3 つとも同じ長さであること。
 template <unsigned P> requires ntt_internal::ntt_friendly<P> static void pointwise_mul(ntt_internal::NttTransform<ZMod<P>>& dst, const ntt_internal::NttTransform<ZMod<P>>& a, const ntt_internal::NttTransform<ZMod<P>>& b) { ntt_internal::pointwise_mul_impl<P>(dst, a, b); }
 // dst += a * b。dst は a や b と同じものでもよい。
 template <unsigned P> requires ntt_internal::ntt_friendly<P> static void pointwise_mul_add(ntt_internal::NttTransform<ZMod<P>>& dst, const ntt_internal::NttTransform<ZMod<P>>& a, const ntt_internal::NttTransform<ZMod<P>>& b) { ntt_internal::pointwise_mul_add_impl<P>(dst, a, b); }
 // dst += a。長さは同じであること。
 template <unsigned P> requires ntt_internal::ntt_friendly<P> static void pointwise_add(ntt_internal::NttTransform<ZMod<P>>& dst, const ntt_internal::NttTransform<ZMod<P>>& a) { ntt_internal::pointwise_add_impl<P>(dst, a); }
 // t を係数に戻して out[0..len) に書く。out は t と重ならないこと。
 template <unsigned P> requires ntt_internal::ntt_friendly<P> static void inverse(const ntt_internal::NttTransform<ZMod<P>>& t, ZMod<P>* out) { ntt_internal::inverse_impl<P>(t, out); }
};

namespace ntt_internal {
// 既定の核の型 (poly_roots などがテンプレート引数の既定に使う)。ntt_friendly でない法 (ZMod<0>、ZMod<2>) も
// 型だけは引けるようにしておく (Graeffe の道に入る前に static_ntt_mod で弾くので、dft は使われない)。
template <unsigned P> struct default_ntt<ZMod<P>> {
 using type= NttScalar;
};
}  // namespace ntt_internal

// 既定の核。ntt_friendly な素数だけを受け持つ (この宣言が無いと、核を include し忘れたときに黙って Naive で動く)。
template <unsigned P> requires ntt_internal::ntt_friendly<P> NttScalar default_kernel(const ZMod<P>*);
