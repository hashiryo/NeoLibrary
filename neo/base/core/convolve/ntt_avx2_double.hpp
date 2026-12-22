#pragma once
// 長さを倍にする変換 (ntt_double.hpp) の AVX2 の実装。Impl は核の中身で、長さは 8 語のベクトルの数で受ける。
#include "neo/base/core/convolve/ntt_avx2_tools.hpp"

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("O3,unroll-loops")
#endif

template <class Impl> struct NttDoubleAvx2 {
 using V= neo_ntt_avx2_internal::V;
 using u32= unsigned;
 // dst = src nv。
 template <unsigned P> static void lift(u32* dst, const u32* src, int nv) {
  using namespace neo_ntt_avx2_internal;
  const factor f= splat<P>(u32(nv));
  for (int i= 0; i < 8 * nv; i+= 8) vstore<P>(dst + i, vscale<P>(vload<P>(src + i), f));
 }
 // 長さ 2 nv ベクトルの順変換の、いちばん上の基数 4 の段のうち、出力の後ろ半分だけ。後ろ半分が 0 の列 src を読む。残りは、dst の前半と後半の nv / 2 ベクトルずつの変換になる。
 template <unsigned P> static void upper_stage(u32* dst, const u32* src, int nv) {
  using namespace neo_ntt_avx2_internal;
  const int h= nv >> 1;
  const u32* t= h > 1 ? Impl::template stage_table<P>(2 * nv, false) : nullptr;
  const factor im= splat<P>(Impl::template unity_root<P>(4, false));
#pragma GCC unroll 2
  for (int j= 0; j < h; ++j) {
   const auto twist= [&](V x, int k) { return h > 1 ? vscale<P>(x, splat<P>(t[(k - 1) * h + j], t[(k + 2) * h + j])) : vlow<P>(x); };
   const V x= vload<P>(src + 8 * j), e= vscale<P>(vload<P>(src + 8 * (j + h)), im);
   vstore<P>(dst + 8 * j, twist(vplus<P>(x, e), 2)), vstore<P>(dst + 8 * (j + h), twist(vdiff<P>(x, e), 3));
  }
 }
};

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif
