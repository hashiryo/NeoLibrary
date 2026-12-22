#pragma once
// 積の結果をまた掛ける計算のために、単独の NTT の核 (ntt_common.hpp の Kernel) に足す変換。核の変換を外から使うので、どちらの核でも同じ口になる。
// 長さ 2 l の変換は、前半が x^l - 1 で、後半が x^l + 1 で割った余りの変換になっている。長さ l の積の結果から長さ 2 l の変換を作るときは、
// 係数に戻して作り直すのは後ろ半分だけでよく、変換の計算が inverse と forward を続けるときの 2/3 で済む。
// 核に入れないのは、使わない道具の、1 ファイルに展開した大きさを増やさないため。
#include <cassert>
#include "neo/base/core/convolve/ntt_avx2_tools.hpp"
#include "neo/base/core/convolve/ntt_common.hpp"

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("O3,unroll-loops")
#endif

namespace ntt_double_internal {
using namespace neo_ntt_avx2_internal;
// 長さ 2 nv ベクトルの順変換の、いちばん上の基数 4 の段のうち、出力の後ろ半分だけ。後ろ半分が 0 の列 src を読む。残りは、dst の前半と後半の nv / 2 ベクトルずつの変換になる。
template <class Impl, unsigned P> void upper_stage(u32* dst, const u32* src, int nv) {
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
}  // namespace ntt_double_internal

template <class Kern> struct NttDouble {
 using Impl= typename Kern::impl;
 static constexpr int LANES= Kern::LANES;
 // 積の結果 src を、forward の結果と同じ倍率に直して dst に置く。dst は src と同じでもよい。
 template <unsigned P> static void lift(ZMod<P>* dst, const ZMod<P>* src, int l) {
  if constexpr (LANES == 8) {
   using namespace neo_ntt_avx2_internal;
   const factor f= splat<P>(unsigned(l / 8));
   for (int i= 0; i < l; i+= 8) vstore<P>(Impl::words(dst) + i, vscale<P>(vload<P>(Impl::words(src) + i), f));
  } else {
   const auto c= ZMod<P>(l).fixed();
   for (int i= 0; i < l; ++i) dst[i]= src[i] * c;
  }
 }
 // 係数 src[0..l) から、長さ 2 l の変換の後ろ半分を作って dst[0..l) に置く。dst は src と同じでもよい。
 template <unsigned P> static void forward_upper(ZMod<P>* dst, const ZMod<P>* src, int l) {
  assert(l >= 16 && (l & (l - 1)) == 0 && (P - 1) % unsigned(2 * l) == 0);
  const int h= l / 2;
  if constexpr (LANES == 8) ntt_double_internal::upper_stage<Impl, P>(Impl::words(dst), Impl::words(src), l / 8);
  else {
   const ZMod<P>* t= Impl::template twiddles<P>(h, false);
   static const auto im= Impl::template unity_root<P>(4, false).fixed();
   for (int j= 0; j < h; ++j) {
    const ZMod<P> u= src[j], v= src[j + h] * im;
    dst[j]= (u + v) * t[j], dst[j + h]= (u - v) * t[2 * h + j];
   }
  }
  Impl::template walk<false>(dst, h, 0), Impl::template walk<false>(dst + h, h, 0);
 }
 // 長さ l の積の結果 c から、その多項式の長さ 2 l の変換を作って out[0..2l) に置く。多項式の x^l の係数は top (W 個。null なら 0) で、それより上は 0 であること。
 // c は l 次未満の係数になる。c は out + l でもよく、そのときは残らない。
 template <int W= 1, unsigned P> static void doubling(ZMod<P>* out, ZMod<P>* c, int l, const ZMod<P>* top= nullptr) {
  lift(out, c, l), Kern::inverse(c, l);
  for (int i= 0; top && i < W; ++i) c[i]-= top[i] + top[i];
  forward_upper(out + l, c, l);
  for (int i= 0; top && c != out + l && i < W; ++i) c[i]+= top[i];
 }
};

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif
