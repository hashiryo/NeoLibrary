#pragma once
// 積の結果をまた掛ける計算のために、単独の NTT の核 (ntt_common.hpp の Kernel) に足す変換。核の変換を外から使うので、どちらの核でも同じ口になる。
// 長さ 2 l の変換は、前半が x^l - 1 で、後半が x^l + 1 で割った余りの変換になっている。長さ l の積の結果から長さ 2 l の変換を作るときは、
// 係数に戻して作り直すのは後ろ半分だけでよく、変換の計算が inverse と forward を続けるときの 2/3 で済む。
// 核に入れないのは、使わない道具の、1 ファイルに展開した大きさを増やさないため。
#include <cassert>
#include "neo/base/core/convolve/ntt_common.hpp"

// AVX2 の実装は別のファイルに置き、スカラーの核を先に選んだときは読まない (提出用の展開で、使わない分を外せるように)。
template <class Impl> struct NttDoubleAvx2;
#if NEO_NTT_KERNEL != NEO_NTT_KERNEL_SCALAR
#include "neo/base/core/convolve/ntt_avx2_double.hpp"
#endif

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("O3,unroll-loops")
#endif

template <class Kern> struct NttDouble {
 using Impl= typename Kern::impl;
 static constexpr int LANES= Kern::LANES;
 // 積の結果 src を、forward の結果と同じ倍率に直して dst に置く。dst は src と同じでもよい。
 template <unsigned P> static void lift(ZMod<P>* dst, const ZMod<P>* src, int l) {
  if constexpr (LANES == 8) NttDoubleAvx2<Impl>::template lift<P>(Impl::words(dst), Impl::words(src), l / 8);
  else {
   const auto c= ZMod<P>(l).fixed();
   for (int i= 0; i < l; ++i) dst[i]= src[i] * c;
  }
 }
 // 係数 src[0..l) から、長さ 2 l の変換の後ろ半分を作って dst[0..l) に置く。dst は src と同じでもよい。
 template <unsigned P> static void forward_upper(ZMod<P>* dst, const ZMod<P>* src, int l) {
  assert(l >= 16 && (l & (l - 1)) == 0 && (P - 1) % unsigned(2 * l) == 0);
  const int h= l / 2;
  if constexpr (LANES == 8) NttDoubleAvx2<Impl>::template upper_stage<P>(Impl::words(dst), Impl::words(src), l / 8);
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
