#pragma once
// 積の結果をまた掛けていく計算 (部分積の木など) のために、単独の NTT の核 (ntt_common.hpp の Kernel) に足す関数。核の変換を外から使うので、どちらの核でも同じ口になる。
//   doubling (ntt_double.hpp) は長さ l の積の結果から長さ 2 l の変換を作り、halving はその転置で、長さ 2 l の積の結果から、上半分の係数の変換を作る。
//   mul と range の W: 核の LANES (AVX2 なら 8) 本の多項式を並べて (i 次の係数を LANES 個続けて) 置いた列は、核のどの変換でも LANES 本を同時に変換できる。長さ l は、係数の数の LANES 倍で渡す。
//   積だけは並べ方で変わるので、並べたときは W を LANES に、ふつうの列なら 1 にする。
#include <algorithm>
#include <cassert>
#include "neo/base/core/convolve/ntt_common.hpp"
#include "neo/base/core/convolve/ntt_double.hpp"

// AVX2 の実装は別のファイルに置き、スカラーの核を先に選んだときは読まない (提出用の展開で、使わない分を外せるように)。
template <class Impl> struct NttTreeAvx2;
#if NEO_NTT_KERNEL != NEO_NTT_KERNEL_SCALAR
#include "neo/base/core/convolve/ntt_avx2_tree.hpp"
#endif

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("O3,unroll-loops")
#endif

template <class Kern> struct NttTree: NttDouble<Kern> {
 using Impl= typename Kern::impl;
 static constexpr int LANES= Kern::LANES;
 // dst = a b。add なら dst += a b。dst は a や b と同じでもよい。
 template <int W= 1, bool add= false, unsigned P> static void mul(ZMod<P>* dst, const ZMod<P>* a, const ZMod<P>* b, int l) {
  static_assert(W == 1 || W == LANES);
  if constexpr (W == 1) Kern::template mul<add>(dst, a, b, l);
  else NttTreeAvx2<Impl>::template lane_mul<P, add>(Impl::words(dst), Impl::words(a), Impl::words(b), l / 8);
 }
 // 係数どうしの積の lo 次から hi - 1 次 (0 <= lo < hi <= n + m - 1)。W が 1 なら Kern::convolve_range と同じ。
 // LANES なら LANES 本それぞれの積で、学校式なので短い多項式に使う。a は n 項、b は m 項で、どちらも 64 項以下。out は a や b と重ならないこと。
 template <int W, unsigned P> static void range(const ZMod<P>* a, int n, const ZMod<P>* b, int m, int lo, int hi, ZMod<P>* out) {
  static_assert(W == 1 || W == LANES);
  if constexpr (W == 1) Kern::convolve_range(a, n, b, m, lo, hi, out);
  else assert(n <= 64 && m <= 64), NttTreeAvx2<Impl>::template lane_range<P>(Impl::words(a), n, Impl::words(b), m, lo, hi, Impl::words(out));
 }
 // doubling の転置。長さ 2 l の積の結果 c の、l 次から 2 l - 1 次の係数を 0 次から詰めた多項式の、長さ l の変換を作って out[0..l) に置く。c は壊れる。out は c と同じでもよい。
 template <unsigned P> static void halving(ZMod<P>* out, ZMod<P>* c, int l) {
  assert(l >= 16 && (l & (l - 1)) == 0 && (P - 1) % unsigned(2 * l) == 0);
  const int h= l / 2;
  ZMod<P>* d= c + l;
  Impl::template walk<true>(d, h, 0), Impl::template walk<true>(d + h, h, 0);
  if constexpr (LANES == 8) NttTreeAvx2<Impl>::template lower_stage<P>(Impl::words(d), l / 8);
  else {
   const ZMod<P>* t= Impl::template twiddles<P>(h, true);
   static const auto im= Impl::template unity_root<P>(4, true).fixed();
   for (int j= 0; j < h; ++j) {
    const ZMod<P> u= d[j] * t[j], v= d[j + h] * t[2 * h + j];
    d[j]= u + v, d[j + h]= (u - v) * im;
   }
  }
  Kern::forward(d, l);
  if constexpr (LANES == 8) NttTreeAvx2<Impl>::template scale_sub<P>(Impl::words(out), Impl::words(c), unsigned(l / 8), Impl::words(d), l / 8);
  else {
   const auto s= ZMod<P>(l).fixed();
   for (int i= 0; i < l; ++i) out[i]= c[i] * s - d[i];
  }
 }
};

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif
